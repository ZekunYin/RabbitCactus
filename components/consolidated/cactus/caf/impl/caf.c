#include "cactus.h"
#include "sonLib.h"
#include "stCaf.h"
#include "stPinchGraphs.h"
#include "stPinchIterator.h"
#include "stGiantComponent.h"
#include "stCafPhylogeny.h"
#include <string.h>
#include <time.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

static void (*g_leaseRefreshHook)(void) = NULL;

void stCaf_setLeaseRefreshHook(void (*hook)(void)) {
    g_leaseRefreshHook = hook;
}

static inline void stCaf_refreshLease(void) {
    if (g_leaseRefreshHook != NULL) {
        g_leaseRefreshHook();
    }
}

void stCaf_refreshLiveLease(void) {
    stCaf_refreshLease();
}

double stCaf_now(void) {
#if defined(_OPENMP)
    return omp_get_wtime();
#else
    return ((double) clock()) / CLOCKS_PER_SEC;
#endif
}

static bool blockFilterFn(stPinchBlock *pinchBlock, void *extraArg) {
    FilterArgs *f = extraArg;
    if (!stCaf_containsRequiredSpecies(pinchBlock, f->flower, f->minimumIngroupDegree,
                                       f->minimumOutgroupDegree, f->minimumDegree,
                                       f->minimumNumberOfSpecies)) {
        return 1;
    }
    if (f->minimumTreeCoverage > 0.0 && stCaf_treeCoverage(pinchBlock, f->flower) < f->minimumTreeCoverage) { //Tree coverage
        return 1;
    }
    return 0;
}

static uint64_t choose2(uint64_t n) {
    return n <= 1 ? 0 : n * (n - 1) / 2;
}

static uint64_t numPossibleSupportingHomologiesFast(stPinchBlock *block, const uint8_t *threadIsOutgroup) {
    uint64_t outgroupDegree = 0, ingroupDegree = 0;
    stPinchBlockIt segIt = stPinchBlock_getSegmentIterator(block);
    stPinchSegment *segment;
    while ((segment = stPinchBlockIt_getNext(&segIt)) != NULL) {
        if (threadIsOutgroup[stPinchThread_getIndex(stPinchSegment_getThread(segment))]) {
            outgroupDegree++;
        } else {
            ingroupDegree++;
        }
    }
    assert(outgroupDegree + ingroupDegree == stPinchBlock_getDegree(block));
    return choose2(ingroupDegree) * 2 + ingroupDegree * outgroupDegree;
}

static uint8_t *buildThreadIsOutgroupMap(stPinchThreadSet *threadSet, Flower *flower) {
    int64_t nThreads = stPinchThreadSet_getSize(threadSet);
    uint8_t *map = nThreads > 0 ? st_calloc((size_t)nThreads, sizeof(uint8_t)) : NULL;
    stPinchThreadSetIt it = stPinchThreadSet_getIt(threadSet);
    stPinchThread *th;
    while ((th = stPinchThreadSetIt_getNext(&it)) != NULL) {
        Cap *cap = (Cap *)stPinchThread_getUserData(th);
        if (cap == NULL) {
            cap = flower_getCap(flower, stPinchThread_getName(th));
        }
        assert(cap != NULL);
        Event *ev = cap_getEvent(cap);
        assert(ev != NULL);
        map[stPinchThread_getIndex(th)] = event_isOutgroup(ev) ? 1 : 0;
    }
    return map;
}

/*
 * The k-th smallest (counting from 0) of n doubles, i.e. what an ascending sort would leave at index k,
 * found by quickselect in expected O(n). The array is reordered.
 */
static double selectKthSmallest(double *a, int64_t n, int64_t k) {
    int64_t left = 0, right = n - 1;
    while (right > left) {
        int64_t mid = left + (right - left) / 2;
        double t;
        if (a[mid] < a[left]) { t = a[mid]; a[mid] = a[left]; a[left] = t; }
        if (a[right] < a[left]) { t = a[right]; a[right] = a[left]; a[left] = t; }
        if (a[right] < a[mid]) { t = a[right]; a[right] = a[mid]; a[mid] = t; }
        double pivot = a[mid];
        int64_t i = left, j = right;
        while (i <= j) {
            while (a[i] < pivot) {
                i++;
            }
            while (a[j] > pivot) {
                j--;
            }
            if (i <= j) {
                t = a[i]; a[i] = a[j]; a[j] = t;
                i++;
                j--;
            }
        }
        if (k <= j) {
            right = j;
        } else if (k >= i) {
            left = i;
        } else {
            return a[k]; //everything between j and i equals the pivot
        }
    }
    return a[k];
}

// Print a set of statistics (avg, median, max, min) for degree and
// support percentage in the pinch graph.
static void printThreadSetStatistics(stPinchThreadSet *threadSet, Flower *flower, FILE *f)
{
    uint64_t numBlocks = 0;
    double totalDegree = 0.0, totalSupport = 0.0;
    uint64_t totalAlignedBases = 0;
    uint64_t minDegree = UINT64_MAX, maxDegree = 0;
    double minSupport = 0.0, maxSupport = 0.0;
    uint64_t *degreeHistogram = NULL;
    uint64_t degreeHistogramSize = 0;

    stPinchThreadSet_attachEnds(threadSet);

    uint64_t capBlocks = 1024;
    stPinchBlock **blocks = st_malloc(capBlocks * sizeof(stPinchBlock *));
    stPinchThreadSetAttachedBlockIt it = stPinchThreadSet_getAttachedBlockIt(threadSet);
    stPinchBlock *block;
    while ((block = stPinchThreadSetAttachedBlockIt_getNext(&it)) != NULL) {
        if (numBlocks == capBlocks) {
            capBlocks *= 2;
            blocks = st_realloc(blocks, capBlocks * sizeof(stPinchBlock *));
        }
        blocks[numBlocks++] = block;
    }

    double   *supports = numBlocks > 0 ? st_malloc(numBlocks * sizeof(double))   : NULL;
    uint64_t *degrees  = numBlocks > 0 ? st_malloc(numBlocks * sizeof(uint64_t)) : NULL;

    if (numBlocks > 0) {
        uint8_t *threadIsOutgroup = buildThreadIsOutgroupMap(threadSet, flower);
#if defined(_OPENMP)
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:totalAlignedBases) if(numBlocks >= 256 && !omp_in_parallel() && omp_get_max_threads() > 1)
#endif
        for (int64_t bi = 0; bi < (int64_t)numBlocks; bi++) {
            stPinchBlock *blk = blocks[bi];
            uint64_t degree = stPinchBlock_getDegree(blk);
            degrees[bi] = degree;
            uint64_t supportingHomologies = stPinchBlock_getNumSupportingHomologies(blk);
            uint64_t possibleSupportingHomologies = numPossibleSupportingHomologiesFast(blk, threadIsOutgroup);
            double support = 0.0;
            if (possibleSupportingHomologies != 0) {
                support = ((double) supportingHomologies) / possibleSupportingHomologies;
            }
            supports[bi] = support;
            totalAlignedBases += stPinchBlock_getLength(blk) * degree;
        }
        free(threadIsOutgroup);

        for (uint64_t bi = 0; bi < numBlocks; bi++) {
            uint64_t degree = degrees[bi];
            double support  = supports[bi];
            totalDegree  += degree;
            totalSupport += support;
            if (degree > maxDegree) maxDegree = degree;
            if (degree < minDegree) minDegree = degree;
            if (bi == 0 || support < minSupport) minSupport = support;
            if (bi == 0 || support > maxSupport) maxSupport = support;
        }
        degreeHistogramSize = maxDegree + 1;
        degreeHistogram = st_calloc(degreeHistogramSize, sizeof(uint64_t));
        for (uint64_t bi = 0; bi < numBlocks; bi++) {
            degreeHistogram[degrees[bi]]++;
        }
    }
    free(blocks);
    free(degrees);

    fprintf(f, "There were %" PRIu64 " blocks in the sequence graph, representing %" PRIi64
    " total aligned bases\n", numBlocks, totalAlignedBases);

    if (numBlocks > 0) {
        // The medians are what the ascending sorts used to leave at index (numBlocks - 1) / 2
        uint64_t medianIndex = (numBlocks - 1) / 2, seen = 0, medianDegree = 0;
        for (uint64_t degree = 0; degree < degreeHistogramSize; degree++) {
            seen += degreeHistogram[degree];
            if (seen > medianIndex) {
                medianDegree = degree;
                break;
            }
        }
        double medianSupport = selectKthSmallest(supports, numBlocks, medianIndex);
        fprintf(f, "Block degree stats: min %" PRIu64 ", avg %lf, median %" PRIu64 ", max %" PRIu64 "\n",
                minDegree, totalDegree/numBlocks, medianDegree, maxDegree);
        fprintf(f, "Block support stats: min %lf, avg %lf, median %lf, max %lf\n",
               minSupport, totalSupport/numBlocks, medianSupport, maxSupport);
    }
    free(degreeHistogram);
    free(supports);
}

static void caf_impl(Flower *flower, CactusParams *params,
                     char *alignmentsFile, char *secondaryAlignmentsFile, char *constraintsFile,
                     const RcPafDataset *alignmentsDs, const RcPafDataset *secondaryDs, const RcPafDataset *constraintsDs,
                     Event *referenceEvent) {
    //////////////////////////////////////////////
    //Parse the many, many necessary parameters from the params file
    //////////////////////////////////////////////

    // Fixed
    bool breakChainsAtReverseTandems = 1;

    // These are all variables used by the filter fns
    FilterArgs *fa = st_malloc(sizeof(FilterArgs));
    fa->flower = flower;
    fa->minimumIngroupDegree = cactusParams_get_int(params, 2, "caf", "minimumIngroupDegree");
    fa->minimumOutgroupDegree = cactusParams_get_int(params, 2, "caf", "minimumOutgroupDegree");
    fa->minimumDegree = cactusParams_get_int(params, 2, "caf", "minimumBlockDegree");
    fa->minimumNumberOfSpecies = cactusParams_get_int(params, 2, "caf", "minimumNumberOfSpecies");
    fa->minimumTreeCoverage = cactusParams_get_float(params, 2, "caf", "minimumTreeCoverage");

    //Parameters for annealing/melting rounds

    // As these parameters depend on the ingroup subtree we parse it here
    stTree *tree = event_getStTree(referenceEvent);
    double max_path_distance = stTree_getLongestPathLength(tree); // This is the longest path distance between ingroups, we use
    // this distance to choose the min chain length (the annealingRounds parameter)
    stTree_destruct(tree); // Cleanup the tree

    // Pick the annealing round parameter based on the distance
    int64_t annealingRoundsLength;
    int64_t *annealingRounds = NULL;
    if (cactusParams_get_float(params, 3, "constants", "divergences", "useDefault") == 0) {
        if(max_path_distance < cactusParams_get_float(params, 3, "constants", "divergences", "one")) {
            annealingRounds = cactusParams_get_ints(params, &annealingRoundsLength, 3, "caf", "annealingRounds", "one");
        } else if(max_path_distance < cactusParams_get_float(params, 3, "constants", "divergences", "two")) {
            annealingRounds = cactusParams_get_ints(params, &annealingRoundsLength, 3, "caf", "annealingRounds", "two");
        } else if(max_path_distance < cactusParams_get_float(params, 3, "constants", "divergences", "three")) {
            annealingRounds = cactusParams_get_ints(params, &annealingRoundsLength, 3, "caf", "annealingRounds", "three");
        } else if(max_path_distance < cactusParams_get_float(params, 3, "constants", "divergences", "four")) {
            annealingRounds = cactusParams_get_ints(params, &annealingRoundsLength, 3, "caf", "annealingRounds", "four");
        } else if(max_path_distance < cactusParams_get_float(params, 3, "constants", "divergences", "five")) {
            annealingRounds = cactusParams_get_ints(params, &annealingRoundsLength, 3, "caf", "annealingRounds", "five");
        }
    }
    if (annealingRounds == NULL) {
        annealingRounds = cactusParams_get_ints(params, &annealingRoundsLength, 3, "caf", "annealingRounds", "default");
    }

    // Log the annealing round parameters
    char *tree_string = eventTree_makeNewickString(flower_getEventTree(flower));
    st_logInfo("We found a max path distance between ingroups in the tree (%s) of %f, giving us and min final chain length of: %" PRIi64 "\n",
               tree_string, max_path_distance, annealingRounds[annealingRoundsLength-1]);
    free(tree_string);

    int64_t meltingRoundsLength;
    int64_t *meltingRounds = cactusParams_get_ints(params, &meltingRoundsLength, 2, "caf", "deannealingRounds");

    //Parameters for melting
    float maximumAdjacencyComponentSizeRatio = cactusParams_get_int(params, 2, "caf", "maxAdjacencyComponentSizeRatio");
    int64_t blockTrim = cactusParams_get_int(params, 2, "caf", "blockTrim");

    int64_t alignmentTrimLength = 0;
    int64_t *alignmentTrims = cactusParams_get_ints(params, &alignmentTrimLength, 2, "caf", "trim");

    int64_t minLengthForChromosome = cactusParams_get_int(params, 2, "caf", "minLengthForChromosome");
    float proportionOfUnalignedBasesForNewChromosome = cactusParams_get_float(params, 2, "caf", "proportionOfUnalignedBasesForNewChromosome");
    int64_t maximumMedianSequenceLengthBetweenLinkedEnds = cactusParams_get_int(params, 2, "caf", "maximumMedianSequenceLengthBetweenLinkedEnds");

    char *removeRecoverableChainsStr = (char *)cactusParams_get_string(params, 2, "caf", "removeRecoverableChains");
    bool removeRecoverableChains = false;
    bool (*recoverableChainsFilter)(stCactusEdgeEnd *, Flower *) = NULL;
    if (strcmp(removeRecoverableChainsStr, "1") == 0) {
        removeRecoverableChains = true;
        recoverableChainsFilter = NULL;
    } else if (strcmp(removeRecoverableChainsStr, "unequalNumberOfIngroupCopies") == 0) {
        removeRecoverableChains = true;
        recoverableChainsFilter = stCaf_chainHasUnequalNumberOfIngroupCopies;
    } else if (strcmp(removeRecoverableChainsStr, "unequalNumberOfIngroupCopiesOrNoOutgroup") == 0) {
        removeRecoverableChains = true;
        recoverableChainsFilter = stCaf_chainHasUnequalNumberOfIngroupCopiesOrNoOutgroup;
    } else if (strcmp(removeRecoverableChainsStr, "0") == 0) {
        removeRecoverableChains = false;
    } else {
        st_errAbort("Could not parse removeRecoverableChains argument");
    }
    free(removeRecoverableChainsStr);

    int64_t maxRecoverableChainsIterations = cactusParams_get_int(params, 2, "caf", "maxRecoverableChainsIterations");
    int64_t maxRecoverableChainLength = cactusParams_get_int(params, 2, "caf", "maxRecoverableChainLength");

    int64_t minimumBlockDegreeToCheckSupport = cactusParams_get_int(params, 2, "caf", "minimumBlockDegreeToCheckSupport");
    double minimumBlockHomologySupport = cactusParams_get_float(params, 2, "caf", "minimumBlockHomologySupport");

    // Setting the alignment filters
    char *alignmentFilter = (char *)cactusParams_get_string(params, 2, "caf", "alignmentFilter");
    bool sortAlignments = false;
    bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *) = NULL;
    bool (*secondaryFilterFn)(stPinchSegment *, stPinchSegment *, Flower *) = NULL;
    char * singleCopyEventName = NULL;
    bool sortSecondaryAlignments = false;
    char *hgvmEventName = NULL;
    if (strcmp(alignmentFilter, "singleCopyOutgroup") == 0) {
        sortAlignments = true;
        filterFn = stCaf_filterByOutgroup;
    } else if (strcmp(alignmentFilter, "filterSecondariesByMultipleSpecies") == 0) {
        sortAlignments = false;
        filterFn = NULL;
        secondaryFilterFn = stCaf_filterByMultipleSpecies;
    } else if (strcmp(alignmentFilter, "filterSecondariesByMultipleSequences") == 0) {
        sortAlignments = false;
        filterFn = NULL;
        secondaryFilterFn = stCaf_filterByMultipleSequences;
    } else if (strcmp(alignmentFilter, "relaxedSingleCopyOutgroup") == 0) {
        sortAlignments = true;
        filterFn = stCaf_relaxedFilterByOutgroup;
    } else if (strcmp(alignmentFilter, "singleCopy") == 0) {
        sortAlignments = true;
        filterFn = stCaf_filterByRepeatSpecies;
    } else if (strcmp(alignmentFilter, "relaxedSingleCopy") == 0) {
        sortAlignments = true;
        filterFn = stCaf_relaxedFilterByRepeatSpecies;
    } else if (strncmp(alignmentFilter, "singleCopyEvent:", 16) == 0) {
        singleCopyEventName = stString_copy(alignmentFilter + 16);
        filterFn = stCaf_filterBySingleCopyEvent;
    } else if (strcmp(alignmentFilter, "singleCopyChr") == 0) {
        sortAlignments = true;
        filterFn = stCaf_singleCopyChr;
    } else if (strcmp(alignmentFilter, "singleCopyIngroup") == 0) {
        sortAlignments = true;
        filterFn = stCaf_singleCopyIngroup;
    } else if (strcmp(alignmentFilter, "relaxedSingleCopyIngroup") == 0) {
        sortAlignments = true;
        filterFn = stCaf_relaxedSingleCopyIngroup;
    } else if (strncmp(alignmentFilter, "hgvm:", 5) == 0) {
        sortAlignments = true;
        size_t argLen = strlen(alignmentFilter);
        if (argLen < 6) {
            st_errAbort("alignmentFilter option \"hgvm\" needs an additional argument: "
                        "the event name to filter on. E.g. \"hgvm:human\"");
        }
        hgvmEventName = stString_copy(alignmentFilter + 5);
        filterFn = stCaf_filterToEnsureCycleFreeIsolatedComponents;
    } else if (strcmp(alignmentFilter, "none") == 0) {
        sortAlignments = false;
        filterFn = NULL;
    } else {
        st_errAbort("Could not recognize alignmentFilter option %s", alignmentFilter);
    }
    free(alignmentFilter);
    // by default we apply all primary filtering to secondary alignments too
    if (secondaryFilterFn == NULL && filterFn != NULL) {
        secondaryFilterFn = filterFn;
        sortSecondaryAlignments = sortAlignments;
    }
    // optionally override the filter for the secondary alignments alone. "sharedSpecies" never joins two
    // segments or blocks that have a species in common: it is used for multifurcations, whose secondaries are the
    // alignments of each pair of ingroups, to join the groups of ingroups that the primaries left apart. The
    // secondaries are then annealed in the order they are in the file
    if (cactusParams_has(params, 2, "caf", "secondaryAlignmentFilter")) {
        char *secondaryAlignmentFilter = cactusParams_get_string(params, 2, "caf", "secondaryAlignmentFilter");
        if (secondaryAlignmentFilter[0] != '\0') {
            if (strcmp(secondaryAlignmentFilter, "sharedSpecies") == 0) {
                secondaryFilterFn = stCaf_filterByRepeatSpecies;
            } else if (strcmp(secondaryAlignmentFilter, "multipleSequences") == 0) {
                secondaryFilterFn = stCaf_filterByMultipleSequences;
            } else if (strcmp(secondaryAlignmentFilter, "none") == 0) {
                secondaryFilterFn = NULL;
            } else {
                st_errAbort("Could not recognize secondaryAlignmentFilter option %s", secondaryAlignmentFilter);
            }
            sortSecondaryAlignments = false;
        }
        free(secondaryAlignmentFilter);
    }

    ///////////////////////////////////////////////////////////////////////////
    // (0) Check the inputs.
    ///////////////////////////////////////////////////////////////////////////

    //TODO: Add more here.
    assert(fa->minimumTreeCoverage >= 0.0);
    assert(fa->minimumTreeCoverage <= 1.0);
    assert(blockTrim >= 0);
    assert(annealingRoundsLength >= 0);
    for (int64_t i = 0; i < annealingRoundsLength; i++) {
        assert(annealingRounds[i] >= 0);
    }
    assert(meltingRoundsLength >= 0);
    for (int64_t i = 1; i < meltingRoundsLength; i++) {
        assert(meltingRounds[i - 1] < meltingRounds[i]);
        assert(meltingRounds[i - 1] >= 1);
    }
    assert(alignmentTrimLength >= 0);
    for (int64_t i = 0; i < alignmentTrimLength; i++) {
        assert(alignmentTrims[i] >= 0);
    }
    assert(fa->minimumOutgroupDegree >= 0);
    assert(fa->minimumIngroupDegree >= 0);

    ///////////////////////////////////////////////////////////////////////////
    // Get the constraints
    ///////////////////////////////////////////////////////////////////////////

    stPinchIterator *pinchIteratorForConstraints = NULL;
    if (constraintsDs != NULL) {
        pinchIteratorForConstraints = rcPinchIterator_constructFromDataset(constraintsDs, false);
    } else if (constraintsFile != NULL) {
        pinchIteratorForConstraints = stPinchIterator_constructFromFile(constraintsFile);
        st_logDebug("Created an iterator for the alignment constaints from file: %s\n", constraintsFile);
    }

    ///////////////////////////////////////////////////////////////////////////
    // Do the alignment
    ///////////////////////////////////////////////////////////////////////////

    char *tempFile1 = NULL;
    char *tempFile2 = NULL;

    if (!flower_builtBlocks(flower)) { // Do nothing if the flower already has defined blocks
        st_logDebug("Processing flower: %lli\n", flower_getName(flower));
        double cafStartTime = stCaf_now(), t = cafStartTime;

        //Set up the graph and add the initial alignments
        stPinchThreadSet *threadSet = stCaf_setup(flower);

        //Build the set of outgroup threads
        stSet *outgroupThreads = stCaf_getOutgroupThreads(flower, threadSet);
        st_logInfo("caf-timing: setup %.3fs\n", stCaf_now() - t);

        // Set the single copy event
        if (singleCopyEventName != NULL) {
            stCaf_setSingleCopyEvent(flower, singleCopyEventName);
        }

        if (filterFn == stCaf_filterToEnsureCycleFreeIsolatedComponents) {
            stCaf_setupHGVMFiltering(flower, threadSet, hgvmEventName);
        }

        //Setup the alignments
        stPinchIterator *pinchIterator = NULL;
        stPinchIterator *secondaryPinchIterator = NULL;
        stList *alignmentsList = NULL;
        assert(alignmentsFile != NULL || alignmentsDs != NULL);

        if (alignmentsDs != NULL) {
            pinchIterator = rcPinchIterator_constructFromDataset(alignmentsDs, sortAlignments);
        } else if (sortAlignments) {
            tempFile1 = getTempFile();
            stPinchIterator_sortFileByScoreInDescendingOrder(alignmentsFile, tempFile1);
            pinchIterator = stPinchIterator_constructFromFile(tempFile1);
        } else {
            pinchIterator = stPinchIterator_constructFromFile(alignmentsFile);
        }

        if (secondaryDs != NULL) {
            secondaryPinchIterator = rcPinchIterator_constructFromDataset(secondaryDs, sortSecondaryAlignments);
        } else if(secondaryAlignmentsFile != NULL) {
            if (sortSecondaryAlignments) {
                tempFile2 = getTempFile();
                stPinchIterator_sortFileByScoreInDescendingOrder(secondaryAlignmentsFile, tempFile2);
                secondaryPinchIterator = stPinchIterator_constructFromFile(tempFile2);
            } else {
                secondaryPinchIterator = stPinchIterator_constructFromFile(secondaryAlignmentsFile);
            }
        }

        for (int64_t annealingRound = 0; annealingRound < annealingRoundsLength; annealingRound++) {
            stCaf_refreshLease();
            int64_t minimumChainLength = annealingRounds[annealingRound];
            int64_t alignmentTrim = annealingRound < alignmentTrimLength ? alignmentTrims[annealingRound] : 0;
            st_logInfo("Starting annealing round with a minimum chain length of %" PRIi64 " and an alignment trim of %" PRIi64 "\n", minimumChainLength, alignmentTrim);

            stPinchIterator_setTrim(pinchIterator, alignmentTrim);
            if(secondaryPinchIterator != NULL) {
                stPinchIterator_setTrim(secondaryPinchIterator, alignmentTrim);
            }

            //Add back in the constraints
            if (pinchIteratorForConstraints != NULL) {
                stCaf_anneal(threadSet, pinchIteratorForConstraints, NULL, flower);
            }

            //Do the annealing
            stCaf_refreshLease();
            t = stCaf_now();
            if (annealingRound == 0) {
                stCaf_anneal(threadSet, pinchIterator, filterFn, flower);
            } else {
                stCaf_annealBetweenAdjacencyComponents(threadSet, pinchIterator, filterFn, flower);
            }
            double primaryAnnealTime = stCaf_now() - t;

            // Do the secondary annealing
            t = stCaf_now();
            if(secondaryPinchIterator != NULL) {
                if (annealingRound == 0) {
                    stCaf_anneal(threadSet, secondaryPinchIterator, secondaryFilterFn, flower);
                } else {
                    stCaf_annealBetweenAdjacencyComponents(threadSet, secondaryPinchIterator, secondaryFilterFn, flower);
                }
            }
            double secondaryAnnealTime = stCaf_now() - t;
            // free what stCaf_filterByRepeatSpecies keeps of the blocks, as melting leaves some of it to dead blocks
            stCaf_clearRepeatSpeciesCache();

            t = stCaf_now();
            st_logInfo("Sequence graph statistics after annealing:\n");
            printThreadSetStatistics(threadSet, flower, stderr);
            double statsTime = stCaf_now() - t;
            t = stCaf_now();

            // The support test below is only ever true for blocks with a degree above
            // minimumBlockDegreeToCheckSupport, so with that unset there is nothing to look for
            if (minimumBlockHomologySupport > 0 && minimumBlockDegreeToCheckSupport > 0) {
                // Check for poorly-supported blocks--those that have
                // been transitively aligned together but with very
                // few homologies supporting the transitive
                // alignment. These "megablocks" can snarl up the
                // graph so that a lot of extra gets thrown away in
                // the first melting step.
                // printThreadSetStatistics just called stPinchThreadSet_attachEnds(threadSet), so endChunks
                // enumerates all live blocks contiguously in exact block-iterator order!
                stPinchThreadSetAttachedBlockIt blockIt = stPinchThreadSet_getAttachedBlockIt(threadSet);
                stPinchBlock *block;
                int64_t num_megablocks_destroyed = 0;
                int64_t num_homologies_destroyed = 0;
                uint8_t *threadIsOutgroup = buildThreadIsOutgroupMap(threadSet, flower);
                while ((block = stPinchThreadSetAttachedBlockIt_getNext(&blockIt)) != NULL) {
                    if (minimumBlockDegreeToCheckSupport > 0 && stPinchBlock_getDegree(block) > minimumBlockDegreeToCheckSupport) {
                        uint64_t supportingHomologies = stPinchBlock_getNumSupportingHomologies(block);
                        uint64_t possibleSupportingHomologies = numPossibleSupportingHomologiesFast(block, threadIsOutgroup);
                        double support = ((double) supportingHomologies) / possibleSupportingHomologies;
                        if (support < minimumBlockHomologySupport) {
                            st_logDebug("Destroyed a megablock with degree %" PRIi64
                            " and %" PRIi64 " supporting homologies out of a maximum "
                                            "of %" PRIi64 " (%lf%%).\n", stPinchBlock_getDegree(block),
                                    supportingHomologies, possibleSupportingHomologies, support);
                            stPinchBlock_destruct(block);
                            ++num_megablocks_destroyed;
                            num_homologies_destroyed += supportingHomologies;
                        }
                    }
                }
                free(threadIsOutgroup);
                if (num_megablocks_destroyed > 0) {
                  st_logInfo("Destroyed %" PRIi64 " megablocks with a total of %" PRIi64 " supporting homologies\n",
                             num_megablocks_destroyed, num_homologies_destroyed);
                  // The melting rounds below join boundaries only where their own deletions reach, so the
                  // graph has to be at a join fixpoint when they start
                  stCaf_joinTrivialBoundaries(threadSet);
                }
            }
            st_logInfo("caf-timing: anneal round %" PRIi64 " minChain=%" PRIi64 " primary %.3fs secondary %.3fs stats %.3fs megablocks %.3fs\n",
                       annealingRound, minimumChainLength, primaryAnnealTime, secondaryAnnealTime, statsTime, stCaf_now() - t);

            //Do the melting rounds
            for (int64_t meltingRound = 0; meltingRound < meltingRoundsLength; meltingRound++) {
                stCaf_refreshLease();
                int64_t minimumChainLengthForMeltingRound = meltingRounds[meltingRound];
                st_logInfo("Starting melting round with a minimum chain length of %" PRIi64 " \n", minimumChainLengthForMeltingRound);
                if (minimumChainLengthForMeltingRound >= minimumChainLength) {
                    break;
                }
                stCaf_meltChains(flower, threadSet, minimumChainLengthForMeltingRound, 0, INT64_MAX);
                cactus_retentionGuard();
            } st_logDebug("Last melting round of cycle with a minimum chain length of %" PRIi64 " \n", minimumChainLength);
            stCaf_refreshLease();
            stCaf_meltChains(flower, threadSet, minimumChainLength, breakChainsAtReverseTandems, maximumMedianSequenceLengthBetweenLinkedEnds);
            stCaf_refreshLease();
            //This does the filtering of blocks that do not have the required species/tree-coverage/degree.
            stCaf_melt(flower, threadSet, blockFilterFn, fa, blockTrim, 0, 0, INT64_MAX);
            cactus_retentionGuard();
        }

        if (removeRecoverableChains) {
            stCaf_refreshLease();
            t = stCaf_now();
            stCaf_meltRecoverableChains(flower, threadSet, breakChainsAtReverseTandems, maximumMedianSequenceLengthBetweenLinkedEnds, recoverableChainsFilter, maxRecoverableChainsIterations, maxRecoverableChainLength);
            st_logInfo("caf-timing: recoverable total %.3fs\n", stCaf_now() - t);
            cactus_retentionGuard();
        }

        t = stCaf_now();
        st_logInfo("Sequence graph statistics after melting:\n");
        printThreadSetStatistics(threadSet, flower, stderr);
        st_logInfo("caf-timing: stats %.3fs\n", stCaf_now() - t);

        //Sort out case when we allow blocks of degree 1
        t = stCaf_now();
        if (fa->minimumDegree < 2) {
            st_logDebug("Creating degree 1 blocks\n");
            stCaf_makeDegreeOneBlocks(threadSet);
            stCaf_melt(flower, threadSet, blockFilterFn, fa, blockTrim, 0, 0, INT64_MAX);
            st_logInfo("caf-timing: degree-one %.3fs\n", stCaf_now() - t);
        } else if (maximumAdjacencyComponentSizeRatio < INT64_MAX) { //Deal with giant components
            st_logDebug("Breaking up components greedily\n");
            stCaf_breakupComponentsGreedily(threadSet, maximumAdjacencyComponentSizeRatio);
            st_logInfo("caf-timing: breakup-components %.3fs\n", stCaf_now() - t);
        }

        //The constraints are annealed at the start of each round, but the melting that follows can take them out
        //again: anneal them once more, so a constraint is kept whatever the length of the chain it ends up in
        if (pinchIteratorForConstraints != NULL) {
            t = stCaf_now();
            stCaf_anneal(threadSet, pinchIteratorForConstraints, NULL, flower);
            st_logInfo("caf-timing: constraints %.3fs\n", stCaf_now() - t);
        }

        //Lay the blocks out in an order of their own (stCaf_finish does it too, for bar, and here finds it done)
        t = stCaf_now();
        int64_t reorderedBlocks = stPinchThreadSet_sortBlockSegments(threadSet);
        double sortTime = stCaf_now() - t;
        st_logInfo("caf-timing: sort-blocks %.3fs, %" PRIi64 " of %" PRIi64 " blocks reordered\n", sortTime,
                   reorderedBlocks, stPinchThreadSet_getTotalBlockNumber(threadSet));

        //Finish up
        stCaf_refreshLease();
        t = stCaf_now();
        stCaf_finish(flower, threadSet, minLengthForChromosome, proportionOfUnalignedBasesForNewChromosome);
        st_logInfo("caf-timing: finish %.3fs\n", stCaf_now() - t);
        st_logInfo("caf-timing: caf total %.3fs\n", stCaf_now() - cafStartTime);
        st_logDebug("Ran the cactus core script\n");

        //Cleanup
        stPinchThreadSet_destruct(threadSet);
        stPinchIterator_destruct(pinchIterator);
        if(secondaryPinchIterator != NULL) {
            stPinchIterator_destruct(secondaryPinchIterator);
        }
        stSet_destruct(outgroupThreads);

        if (alignmentsList != NULL) {
            stList_destruct(alignmentsList);
        }
        st_logDebug("Cleaned up from main loop\n");
    } else {
        st_logDebug("We've already built blocks / alignments for this flower\n");
    }

    // Cleanup
    free(annealingRounds);
    free(meltingRounds);
    free(alignmentTrims);
    free(fa);

    if (pinchIteratorForConstraints != NULL) {
        stPinchIterator_destruct(pinchIteratorForConstraints);
    }

    if (tempFile1 != NULL) {
        st_system("rm %s", tempFile1);
    }
    if (tempFile2 != NULL) {
        st_system("rm %s", tempFile2);
    }
}

void caf(Flower *flower, CactusParams *params, char *alignmentsFile, char *secondaryAlignmentsFile, char *constraintsFile,
         Event *referenceEvent) {
    caf_impl(flower, params, alignmentsFile, secondaryAlignmentsFile, constraintsFile, NULL, NULL, NULL, referenceEvent);
}

void caf_fromDatasets(Flower *flower, CactusParams *params,
                      const RcPafDataset *alignmentsDs,
                      const RcPafDataset *secondaryDs,
                      const RcPafDataset *constraintsDs,
                      Event *referenceEvent) {
    caf_impl(flower, params, NULL, NULL, NULL, alignmentsDs, secondaryDs, constraintsDs, referenceEvent);
}
