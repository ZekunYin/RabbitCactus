/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include <assert.h>
#include <ctype.h>
#include <string.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "cactus.h"
#include "sonLib.h"
#include "recursiveThreadBuilder.h"
#include "blockMLString.h"

Cap *getCapForReferenceEvent(End *end, Name referenceEventName) {
    /*
     * Get the cap for a given event.
     */
    End_InstanceIterator *it = end_getInstanceIterator(end);
    Cap *cap;
    while ((cap = end_getNext(it)) != NULL) {
        if (event_getName(cap_getEvent(cap)) == referenceEventName) {
            end_destructInstanceIterator(it);
            return cap;
        }
    }
    end_destructInstanceIterator(it);
    //assert(0);
    return NULL;
}

static int64_t traceThreadLength(Cap *cap, Cap **terminatingCap) {
    /*
     * Gets the length in bases of the thread in the flower, starting from a given attached stub cap.
     * The thread length includes the lengths of adjacencies that it contains.
     *
     * Terminating cap is initialised with the final cap on the thread from cap.
     */
    assert(end_isStubEnd(cap_getEnd(cap)));
    int64_t threadLength = 0;
    cap = cap_getStrand(cap) ? cap : cap_getReverse(cap);
    while (1) {
        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(cap_getSide(cap) != cap_getSide(adjacentCap));
        assert(cap_getStrand(cap));
        assert(cap_getStrand(adjacentCap));
        int64_t adjacencyLength = cap_getCoordinate(cap_getSide(cap) ? adjacentCap : cap);
        assert(adjacencyLength != INT64_MAX);
        threadLength += adjacencyLength;

        assert(adjacentCap != NULL);
        //assert(adjacencyLength == cap_getCoordinate(adjacentCap));
        //Traverse any block..
        if (cap_getSegment(adjacentCap) != NULL) {
            threadLength += segment_getLength(cap_getSegment(adjacentCap));
            cap = cap_getOtherSegmentCap(adjacentCap);
            assert(cap != NULL);
        } else {
            assert(end_isStubEnd(cap_getEnd(adjacentCap)));
            *terminatingCap = adjacentCap;
            return threadLength;
        }
    }
    return 1;
}

static Cap *copyCapToParent(Cap *cap, stList *recoveredCaps) {
    /*
     * Get the adjacent stub end by looking at the reference adjacency in the parent.
     */
    End *end = cap_getEnd(cap);
    assert(end != NULL);
    Group *parentGroup = flower_getParentGroup(end_getFlower(end));
    assert(parentGroup != NULL);
    End *copiedEnd = end_copyConstruct(end, group_getFlower(parentGroup));
    end_setGroup(copiedEnd, parentGroup); //Set group
    Cap *copiedCap = end_getInstance(copiedEnd, cap_getName(cap));
    assert(copiedCap != NULL);
    copiedCap = cap_getStrand(copiedCap) ? copiedCap : cap_getReverse(copiedCap);
    if (!cap_getSide(copiedCap)) {
        stList_append(recoveredCaps, copiedCap);
    }
    return copiedCap;
}

static void setAdjacencyLength(Cap *cap, Cap *adjacentCap, int64_t adjacencyLength) {
    //Set the coordinates of the caps to the adjacency size
    if(!cap_getStrand(cap)) {
        cap = cap_getReverse(cap);
        adjacentCap = cap_getReverse(adjacentCap);
    }
    assert(cap_getStrand(cap));
    assert(cap_getStrand(adjacentCap));
    assert(cap_getSide(cap) != cap_getSide(adjacentCap));
    if(cap_getSide(cap)) {
        cap_setCoordinates(adjacentCap, adjacencyLength, cap_getStrand(adjacentCap), NULL);
    }
    else {
        cap_setCoordinates(cap, adjacencyLength, cap_getStrand(cap), NULL);
    }
}

static void setAdjacencyLengthsAndRecoverNewCapsAndBrokenAdjacencies(Cap *cap, stList *recoveredCaps) {
    /*
     * Sets the coordinates of the caps to be equal to the length of the adjacency sequence between them.
     * Used to build the reference sequence bottom up.
     *
     * One complexity is that a reference thread between the two caps
     * in each flower f may be broken into two in the children of f.
     * Therefore, for each flower f first identify attached stub ends present in the children of f that are
     * not present in f and copy them into f, reattaching the reference caps as needed.
     */
    cap = cap_getStrand(cap) ? cap : cap_getReverse(cap);
    while (1) {
        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(adjacentCap != NULL);
        //assert(cap_getCoordinate(cap) == INT64_MAX);
        //assert(cap_getCoordinate(adjacentCap) == INT64_MAX);
        assert(cap_getStrand(cap));
        assert(cap_getStrand(adjacentCap));
        assert(cap_getSide(cap) != cap_getSide(adjacentCap));
        Group *group = end_getGroup(cap_getEnd(cap));
        assert(group != NULL);
        if (!group_isLeaf(group)) { //Adjacency is not terminal, so establish its sequence.
            Flower *nestedFlower = group_getNestedFlower(group);
            Cap *nestedCap = flower_getCap(nestedFlower, cap_getName(cap));
            assert(nestedCap != NULL);
            Cap *nestedAdjacentCap = flower_getCap(nestedFlower, cap_getName(adjacentCap));
            assert(nestedAdjacentCap != NULL);
            Cap *breakerCap;
            int64_t adjacencyLength = traceThreadLength(nestedCap, &breakerCap);
            assert(cap_getOrientation(nestedAdjacentCap));
            if (cap_getPositiveOrientation(breakerCap) != nestedAdjacentCap) { //The thread is broken at the lower level.
                //Copy cap into higher level graph.
                breakerCap = copyCapToParent(breakerCap, recoveredCaps);
                assert(cap_getSide(breakerCap));
                cap_makeAdjacent(cap, breakerCap);
                setAdjacencyLength(cap, breakerCap, adjacencyLength);
                adjacencyLength = traceThreadLength(nestedAdjacentCap, &breakerCap);
                assert(cap_getPositiveOrientation(breakerCap) != cap);
                breakerCap = copyCapToParent(breakerCap, recoveredCaps);
                assert(!cap_getSide(breakerCap));
                cap_makeAdjacent(breakerCap, adjacentCap);
                setAdjacencyLength(adjacentCap, breakerCap, adjacencyLength);
            } else { //The thread is not broken at the lower level
                setAdjacencyLength(cap, adjacentCap, adjacencyLength);
            }
        } else {
            //Set the coordinates of the caps to the adjacency size
            setAdjacencyLength(cap, adjacentCap, 0);
        }
        if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
            break;
        }
    }
}

typedef struct {
    Cap *childCap;
    Cap *adjacentChildCap;
    int64_t adjacencyLength;
} RecoveredBrokenItem;

typedef struct {
    RecoveredBrokenItem *items;
    int64_t count;
    int64_t cap;
} RecoveredBrokenVec;

static void recoverBrokenAdjacencies(Flower *flower, stList *recoveredCaps, Name referenceEventName) {
    /*
     * Find reference intervals that are book-ended by stubs created in a child flower.
     * P2 Optimization: when called on a large flower (e.g. Layer-0 root flower with millions of
     * child nestedFlowers), scan all nestedFlowers read-only in parallel across OpenMP threads,
     * then apply the tiny set of mutations sequentially in exact group+end order (100% bit-exact!).
     */
    int64_t numGroups = flower_getGroupNumber(flower);
#if defined(_OPENMP)
    if (!omp_in_parallel() && omp_get_max_threads() > 1 && numGroups >= 64) {
        Flower **nestedFlowers = st_malloc((size_t) numGroups * sizeof(Flower *));
        int64_t nNested = 0;
        Flower_GroupIterator *groupIt = flower_getGroupIterator(flower);
        Group *group;
        while ((group = flower_getNextGroup(groupIt)) != NULL) {
            Flower *nf = group_getNestedFlower(group);
            if (nf != NULL) {
                nestedFlowers[nNested++] = nf;
            }
        }
        flower_destructGroupIterator(groupIt);

        if (nNested >= 64) {
            RecoveredBrokenVec *vecs = st_calloc((size_t) nNested, sizeof(RecoveredBrokenVec));
            #pragma omp parallel for schedule(dynamic, 64)
            for (int64_t gi = 0; gi < nNested; gi++) {
                Flower *nestedFlower = nestedFlowers[gi];
                Flower_EndIterator *endIt = flower_getEndIterator(nestedFlower);
                End *childEnd;
                while ((childEnd = flower_getNextEnd(endIt)) != NULL) {
                    if (!end_isAttached(childEnd) && end_isStubEnd(childEnd) &&
                        flower_getEnd(flower, end_getName(childEnd)) == NULL) {
                        Cap *childCap = getCapForReferenceEvent(childEnd, referenceEventName);
                        assert(childCap != NULL);
                        childCap = cap_getStrand(childCap) ? childCap : cap_getReverse(childCap);
                        if (!cap_getSide(childCap)) {
                            Cap *adjacentChildCap = NULL;
                            int64_t adjacencyLength = traceThreadLength(childCap, &adjacentChildCap);
                            assert(adjacentChildCap != NULL);
                            assert(!end_isAttached(cap_getEnd(adjacentChildCap)));
                            RecoveredBrokenVec *v = &vecs[gi];
                            if (v->count == v->cap) {
                                v->cap = v->cap == 0 ? 4 : v->cap * 2;
                                v->items = st_realloc(v->items, (size_t) v->cap * sizeof(RecoveredBrokenItem));
                            }
                            v->items[v->count].childCap = childCap;
                            v->items[v->count].adjacentChildCap = adjacentChildCap;
                            v->items[v->count].adjacencyLength = adjacencyLength;
                            v->count++;
                        }
                    }
                }
                flower_destructEndIterator(endIt);
            }

            for (int64_t gi = 0; gi < nNested; gi++) {
                RecoveredBrokenVec *v = &vecs[gi];
                for (int64_t k = 0; k < v->count; k++) {
                    Cap *childCap = v->items[k].childCap;
                    if (flower_getEnd(flower, end_getName(cap_getEnd(childCap))) != NULL) continue;
                    Cap *cap = copyCapToParent(childCap, recoveredCaps);
                    assert(!cap_getSide(cap));
                    Cap *adjacentCap = copyCapToParent(v->items[k].adjacentChildCap, recoveredCaps);
                    cap_makeAdjacent(cap, adjacentCap);
                    setAdjacencyLength(cap, adjacentCap, v->items[k].adjacencyLength);
                }
                free(v->items);
            }
            free(vecs);
            free(nestedFlowers);
            return;
        }
        free(nestedFlowers);
    }
#endif
    (void) numGroups;
    Flower_GroupIterator *groupIt = flower_getGroupIterator(flower);
    Group *group;
    while((group = flower_getNextGroup(groupIt)) != NULL) {
        Flower *nestedFlower;
        if((nestedFlower = group_getNestedFlower(group)) != NULL) {
            Flower_EndIterator *endIt = flower_getEndIterator(nestedFlower);
            End *childEnd;
            while((childEnd = flower_getNextEnd(endIt)) != NULL) {
                if(!end_isAttached(childEnd) && end_isStubEnd(childEnd) && flower_getEnd(flower, end_getName(childEnd)) == NULL) { //We have a thread we need to promote
                    Cap *childCap = getCapForReferenceEvent(childEnd, referenceEventName); //The cap in the reference
                    assert(childCap != NULL);
                    assert(!end_isAttached(childEnd));
                    childCap = cap_getStrand(childCap) ? childCap : cap_getReverse(childCap);
                    if (!cap_getSide(childCap)) {
                        Cap *adjacentChildCap = NULL;
                        int64_t adjacencyLength = traceThreadLength(childCap, &adjacentChildCap);
                        Cap *cap = copyCapToParent(childCap, recoveredCaps);
                        assert(adjacentChildCap != NULL);
                        assert(!end_isAttached(cap_getEnd(adjacentChildCap)));
                        assert(!cap_getSide(cap));
                        Cap *adjacentCap = copyCapToParent(adjacentChildCap, recoveredCaps);
                        cap_makeAdjacent(cap, adjacentCap);
                        setAdjacencyLength(cap, adjacentCap, adjacencyLength);
                    }
                }
            }
            flower_destructEndIterator(endIt);
        }
    }
    flower_destructGroupIterator(groupIt);
}

static char *terminalAdjacencyWriteFn(Cap *cap, void *extraArg) {
    return stString_copy("");
}

static char *segmentWriteFn(Segment *segment, void *extraArg) {
    stTree *phylogeneticTree = extraArg;
    Block *block = segment_getBlock(segment);
    int64_t L = block_getLength(block);
    char *appended = st_malloc((size_t)L + 3);
    computeBlockMLIntoBufferParallel(phylogeneticTree, block, appended, NULL);
    appended[L] = (block_getInstanceNumber(block) == 1) ? '0' : '1';
    appended[L + 1] = ' ';
    appended[L + 2] = '\0';
    return appended;
}

/*
 * A thread is trivial if all the segments it contains come from blocks containing only a reference segment.
 * These reference only segments represent scaffold gaps. At the same time, it processes the thread string
 * to remove the boolean values use to indicate if a thread is trivial or not.
 */
static bool isTrivialString(char **threadString) {
    stList *strings = stString_split(*threadString); //Split splits into individual segments.
    bool trivialString = 1;
    for(int64_t i=0; i<stList_length(strings); i++) {
        char *segmentString = stList_get(strings, i);
        int64_t j = strlen(segmentString)-1; //Location of the boolean value within a segment.
        assert(j > 0);
        assert(segmentString[j] == '0' || segmentString[j] == '1');
        if(segmentString[j] == '1') { //Found a non-trivial segment, hence the thread is non-trivial.
            trivialString = 0;
        }
        segmentString[j] = '\0';
    }
    free(*threadString); //Free old thread string. Doing it this way is a bit more memory efficient, as we don't keep two copies of the string around.
    *threadString = stString_join2("", strings); //Concatenation makes one sequence, now without the booleans.
    stList_destruct(strings);
    return trivialString;
}

static Sequence *addSequence(Flower *flower, Cap *cap, int64_t index, char *string, bool trivialString) {
    /*
     * Adds a meta sequence representing a top level thread to the cactus disk.
     * The sequence is all 'N's at this stage.
     */
    Event *referenceEvent = cap_getEvent(cap);
    assert(referenceEvent != NULL);
    char *sequenceName = stString_print("%srefChr%" PRIi64 "", event_getHeader(referenceEvent), index);
    //char *sequenceName = stString_print("refChr%" PRIi64 "", index);
    Sequence *sequence = sequence_construct3(1, strlen(string), string, sequenceName,
            referenceEvent, trivialString, flower_getCactusDisk(flower));
    free(sequenceName);
    return sequence;
}

static int64_t setCoordinatesChainOnly(Sequence *sequence, Cap *cap, int64_t coordinate) {
    assert(cap_getStrand(cap));
    assert(!cap_getSide(cap));
    int64_t adjacencyLength = cap_getCoordinate(cap);
    while (1) {
        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(adjacentCap != NULL);
        assert(cap_getStrand(adjacentCap));
        assert(cap_getSide(adjacentCap));
        assert(adjacencyLength != INT64_MAX);
        assert(adjacencyLength >= 0);
        cap_setCoordinates(cap, coordinate, 1, sequence);
        coordinate += adjacencyLength + 1;
        //Traverse any block..
        if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
            cap_setCoordinates(adjacentCap, coordinate, 1, sequence);
            break;
        }
        cap = cap_getOtherSegmentCap(adjacentCap);
        assert(cap_getStrand(cap));
        assert(!cap_getSide(cap));
        adjacencyLength = cap_getCoordinate(cap);
        cap_setCoordinates(adjacentCap, coordinate, 1, sequence);
        coordinate += segment_getLength(cap_getSegment(adjacentCap)) - 1;
    }
    return coordinate;
}

static int64_t setCoordinates(Flower *flower, Sequence *sequence, Cap *cap, int64_t coordinate) {
    /*
     * Sets the coordinates of the reference thread and sets the bases of the actual sequence
     * that of the consensus.
     */
    if (flower_getSequence(flower, sequence_getName(sequence)) == NULL) {
        flower_addSequence(flower, sequence);
    }
    return setCoordinatesChainOnly(sequence, cap, coordinate);
}

static stList *getCaps(Flower *flower, Name referenceEventName) {
    stList *caps = stList_construct();
    //Get list of caps
    Flower_EndIterator *endIt = flower_getEndIterator(flower);
    End *end;
    while ((end = flower_getNextEnd(endIt)) != NULL) {
        if (end_isStubEnd(end)) {
            Cap *cap = getCapForReferenceEvent(end, referenceEventName); //The cap in the reference
            if(cap != NULL) {
                cap = cap_getStrand(cap) ? cap : cap_getReverse(cap);
                if (!cap_getSide(cap)) {
                    stList_append(caps, cap);
                }
            }
        }
    }
    flower_destructEndIterator(endIt);
    return caps;
}

static stList *bottomUp1(Flower *flower, Name referenceEventName, stMatrix *(*generateSubstitutionMatrix)(double)) {
    stList *caps = getCaps(flower, referenceEventName);
    flower_setFastCapsAndEnds(flower, true);
    for (int64_t i = stList_length(caps) - 1; i >= 0; i--) { //Start from end, as we add to this list.
        setAdjacencyLengthsAndRecoverNewCapsAndBrokenAdjacencies(stList_get(caps, i), caps);
    }
    recoverBrokenAdjacencies(flower, caps, referenceEventName);
    flower_setFastCapsAndEnds(flower, false);

    return caps;
}

static void bottomUp2(stList *threadStrings, stList *caps) {
    assert(stList_length(threadStrings) == stList_length(caps));
    int64_t nonTrivialSeqIndex = 0, trivialSeqIndex = stList_length(threadStrings); //These are used as indices for the names of trivial and non-trivial sequences.
    for (int64_t i = 0; i < stList_length(threadStrings); i++) {
        Cap *cap = stList_get(caps, i);
        assert(cap_getStrand(cap));
        assert(!cap_getSide(cap));
        Flower *flower = end_getFlower(cap_getEnd(cap));
        char *threadString = stList_get(threadStrings, i);
        bool trivialString = isTrivialString(&threadString); //This alters the original string
        Sequence *sequence = addSequence(flower, cap, trivialString ? trivialSeqIndex++ : nonTrivialSeqIndex++,
                                                     threadString, trivialString);
        free(threadString);
        int64_t endCoordinate = setCoordinates(flower, sequence, cap, sequence_getStart(sequence) - 1);
        (void) endCoordinate;
        assert(endCoordinate == sequence_getLength(sequence) + sequence_getStart(sequence));
    }
    stList_setDestructor(threadStrings, NULL); //The strings are already cleaned up by the above loop
    stList_destruct(threadStrings);
}

void bottomUp(Flower *flower, stKVDatabase *sequenceDatabase, Name referenceEventName,
              bool isTop, stMatrix *(*generateSubstitutionMatrix)(double)) {
    /*
     * A reference thread between the two caps
     * in each flower f may be broken into two in the children of f.
     * Therefore, for each flower f first identify attached stub ends present in the children of f that are
     * not present in f and copy them into f, reattaching the reference caps as needed.
     */
    stList *caps = bottomUp1(flower, referenceEventName, generateSubstitutionMatrix);

    //Get the phylogenetic event trees for base calling.
    stTree *phylogeneticTree =
            getPhylogeneticTreeRootedAtGivenEvent(eventTree_getEvent(flower_getEventTree(flower), referenceEventName),
                                                  generateSubstitutionMatrix);

    if (isTop) {
        stList *threadStrings = buildRecursiveThreadsInList(sequenceDatabase, caps, segmentWriteFn,
                terminalAdjacencyWriteFn, phylogeneticTree);
        bottomUp2(threadStrings, caps);
    } else {
        buildRecursiveThreads(sequenceDatabase, caps, segmentWriteFn, terminalAdjacencyWriteFn, phylogeneticTree);
    }
    cleanupPhylogeneticTree(phylogeneticTree);
    stList_destruct(caps);
}

typedef struct {
    Segment *segment;
    int64_t colOffset;
    int64_t sliceLen;
    char *dst;
} RootSegTask;

typedef struct {
    char  *dst;
    char  *src;
    size_t len;
} RootNestedCopyTask;

typedef struct {
    bool isNestedStr;
    char *nestedStr;
    size_t len;
    Segment *segment;
} ThreadPieceTmp;

static size_t stripNestedThreadInPlace(char *s, bool *outHasNonTrivial) {
    size_t r = 0, w = 0;
    while (s[r] != '\0') {
        while (s[r] != '\0' && isspace((unsigned char)s[r])) {
            r++;
        }
        if (s[r] == '\0') {
            break;
        }
        size_t tokStart = r;
        while (s[r] != '\0' && !isspace((unsigned char)s[r])) {
            r++;
        }
        size_t tokLen = r - tokStart;
        assert(tokLen > 1);
        char flag = s[r - 1];
        assert(flag == '0' || flag == '1');
        if (flag == '1') {
            *outHasNonTrivial = true;
        }
        size_t seqLen = tokLen - 1;
        if (w != tokStart) {
            memmove(s + w, s + tokStart, seqLen);
        }
        w += seqLen;
    }
    s[w] = '\0';
    return w;
}

typedef struct {
    RootSegTask *tasks;
    size_t       numTasks;
    size_t       capTasks;
} RootCapTaskVec;

static void bottomUpRootParallel(Flower *flower, RecordHolder *rh, stList *caps, stTree *phylogeneticTree) {
    int64_t numCaps = stList_length(caps);
    char **finalStrings = st_calloc((size_t)(numCaps > 0 ? numCaps : 1), sizeof(char *));
    int64_t *finalLens = st_calloc((size_t)(numCaps > 0 ? numCaps : 1), sizeof(int64_t));
    bool *trivialFlags = st_calloc((size_t)(numCaps > 0 ? numCaps : 1), sizeof(bool));
    RootCapTaskVec *capVecs = st_calloc((size_t)(numCaps > 0 ? numCaps : 1), sizeof(RootCapTaskVec));

    /* Parallel walk across disjoint root chromosome cap chains + nested subsequence strip & copy! */
#if defined(_OPENMP)
#pragma omp parallel
#endif
    {
        size_t capPieces = 256;
        ThreadPieceTmp *pieces = st_malloc(capPieces * sizeof(ThreadPieceTmp));

#if defined(_OPENMP)
#pragma omp for schedule(dynamic, 1)
#endif
        for (int64_t t = 0; t < numCaps; t++) {
            Cap *cap = stList_get(caps, t);
            assert(cap_getStrand(cap));
            assert(!cap_getSide(cap));
            bool hasNonTrivial = false;
            size_t numPieces = 0;
            size_t totalLen = 0;

            while (1) {
                Cap *adjacentCap = cap_getAdjacency(cap);
                assert(adjacentCap != NULL);
                Group *group = end_getGroup(cap_getEnd(cap));
                assert(group != NULL);
                if (!group_isLeaf(group)) {
                    char *nested = recordHolder_take(rh, cap_getName(cap));
                    assert(nested != NULL);
                    size_t nl = stripNestedThreadInPlace(nested, &hasNonTrivial);
                    if (nl > 0) {
                        if (numPieces == capPieces) {
                            capPieces *= 2;
                            pieces = st_realloc(pieces, capPieces * sizeof(ThreadPieceTmp));
                        }
                        pieces[numPieces].isNestedStr = true;
                        pieces[numPieces].nestedStr = nested;
                        pieces[numPieces].len = nl;
                        pieces[numPieces].segment = NULL;
                        numPieces++;
                        totalLen += nl;
                    } else {
                        free(nested);
                    }
                }
                if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
                    break;
                }
                Segment *seg = cap_getSegment(adjacentCap);
                Block *blk = segment_getBlock(seg);
                size_t sl = (size_t)block_getLength(blk);
                if (block_getInstanceNumber(blk) != 1) {
                    hasNonTrivial = true;
                }
                if (numPieces == capPieces) {
                    capPieces *= 2;
                    pieces = st_realloc(pieces, capPieces * sizeof(ThreadPieceTmp));
                }
                pieces[numPieces].isNestedStr = false;
                pieces[numPieces].nestedStr = NULL;
                pieces[numPieces].len = sl;
                pieces[numPieces].segment = seg;
                numPieces++;
                totalLen += sl;
            }

            char *buf = st_malloc(totalLen + 1);
            buf[totalLen] = '\0';
            size_t off = 0;
            RootCapTaskVec *tv = &capVecs[t];
            for (size_t p = 0; p < numPieces; p++) {
                if (pieces[p].isNestedStr) {
                    memcpy(buf + off, pieces[p].nestedStr, pieces[p].len);
                    free(pieces[p].nestedStr);
                    off += pieces[p].len;
                } else {
                    enum { ROOT_ML_TILE = 16384 };
                    size_t rem = pieces[p].len;
                    size_t subOff = 0;
                    while (rem > 0) {
                        size_t chunk = rem > ROOT_ML_TILE ? ROOT_ML_TILE : rem;
                        if (tv->numTasks == tv->capTasks) {
                            tv->capTasks = tv->capTasks ? tv->capTasks * 2 : 64;
                            tv->tasks = st_realloc(tv->tasks, tv->capTasks * sizeof(RootSegTask));
                        }
                        tv->tasks[tv->numTasks].segment = pieces[p].segment;
                        tv->tasks[tv->numTasks].colOffset = (int64_t)subOff;
                        tv->tasks[tv->numTasks].sliceLen = (int64_t)chunk;
                        tv->tasks[tv->numTasks].dst = buf + off + subOff;
                        tv->numTasks++;
                        subOff += chunk;
                        rem -= chunk;
                    }
                    off += pieces[p].len;
                }
            }
            assert(off == totalLen);
            finalStrings[t] = buf;
            finalLens[t] = (int64_t)totalLen;
            trivialFlags[t] = !hasNonTrivial;
        }
        free(pieces);
    }

    /* Flatten RootSegTask vectors in exact t=0..numCaps-1 order for deterministic st_random() ML tie replay! */
    size_t numTasks = 0;
    for (int64_t t = 0; t < numCaps; t++) {
        numTasks += capVecs[t].numTasks;
    }
    RootSegTask *tasks = numTasks > 0 ? st_malloc(numTasks * sizeof(RootSegTask)) : NULL;
    size_t taskOff = 0;
    for (int64_t t = 0; t < numCaps; t++) {
        if (capVecs[t].numTasks > 0) {
            memcpy(tasks + taskOff, capVecs[t].tasks, capVecs[t].numTasks * sizeof(RootSegTask));
            taskOff += capVecs[t].numTasks;
        }
        free(capVecs[t].tasks);
    }
    free(capVecs);

    /* Parallel Felsenstein ML across all root segment tiles! */
    if (numTasks > 0) {
        MlBlockTies *tiesArr = st_calloc(numTasks, sizeof(MlBlockTies));
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 256)
#endif
        for (int64_t m = 0; m < (int64_t)numTasks; m++) {
            computeBlockMLSliceIntoBufferParallel(phylogeneticTree,
                    segment_getBlock(tasks[m].segment),
                    tasks[m].colOffset, tasks[m].sliceLen,
                    tasks[m].dst, &tiesArr[m]);
        }
        /* Exact deterministic sequential st_random() tie replay! */
        for (size_t m = 0; m < numTasks; m++) {
            if (tiesArr[m].numSites > 0 || tiesArr[m].trailingSkips > 0) {
                resolveBlockMLTiesSequential(tasks[m].dst, &tiesArr[m]);
            }
            mlBlockTies_cleanup(&tiesArr[m]);
        }
        free(tiesArr);
    }
    free(tasks);

    /* Pack all final reference sequences into 2-bit PackedStrings in parallel! */
    void **packedArr = st_calloc((size_t)(numCaps > 0 ? numCaps : 1), sizeof(void *));
    if (numCaps == 1) {
        packedArr[0] = cactusDisk_packStringRaw(finalStrings[0], finalLens[0]);
    } else if (numCaps > 1) {
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int64_t t = 0; t < numCaps; t++) {
            packedArr[t] = cactusDisk_packStringRaw(finalStrings[t], finalLens[t]);
        }
    }

    /* Register Sequences in exact deterministic order, then assign disjoint cap-chain coordinates in parallel! */
    CactusDisk *cactusDisk = flower_getCactusDisk(flower);
    Sequence **sequences = st_calloc((size_t)(numCaps > 0 ? numCaps : 1), sizeof(Sequence *));
    int64_t nonTrivialSeqIndex = 0, trivialSeqIndex = numCaps;
    for (int64_t t = 0; t < numCaps; t++) {
        Cap *cap = stList_get(caps, t);
        Event *referenceEvent = cap_getEvent(cap);
        assert(referenceEvent != NULL);
        int64_t seqIdx = trivialFlags[t] ? trivialSeqIndex++ : nonTrivialSeqIndex++;
        char *sequenceName = stString_print("%srefChr%" PRIi64 "", event_getHeader(referenceEvent), seqIdx);
        Sequence *sequence = sequence_constructFromPacked(1, finalLens[t], packedArr[t], sequenceName,
                referenceEvent, trivialFlags[t], cactusDisk);
        free(sequenceName);
        free(finalStrings[t]);
        if (flower_getSequence(flower, sequence_getName(sequence)) == NULL) {
            flower_addSequence(flower, sequence);
        }
        sequences[t] = sequence;
    }
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int64_t t = 0; t < numCaps; t++) {
        Cap *cap = stList_get(caps, t);
        Sequence *sequence = sequences[t];
        int64_t endCoordinate = setCoordinatesChainOnly(sequence, cap, sequence_getStart(sequence) - 1);
        (void)endCoordinate;
        assert(endCoordinate == sequence_getLength(sequence) + sequence_getStart(sequence));
    }
    free(sequences);

    free(packedArr);
    free(finalStrings);
    free(finalLens);
    free(trivialFlags);
}

void bottomUpNoDb(Flower *flower, RecordHolder *rh, Name referenceEventName,
              bool isTop, stMatrix *(*generateSubstitutionMatrix)(double)) {
    stList *caps = bottomUp1(flower, referenceEventName, generateSubstitutionMatrix);

    //Get the phylogenetic event trees for base calling.
    stTree *phylogeneticTree =
            getPhylogeneticTreeRootedAtGivenEvent(eventTree_getEvent(flower_getEventTree(flower), referenceEventName),
                                                  generateSubstitutionMatrix);

    if (isTop) {
        bottomUpRootParallel(flower, rh, caps, phylogeneticTree);
    } else {
        buildRecursiveThreadsNoDb(rh, caps, segmentWriteFn, terminalAdjacencyWriteFn, phylogeneticTree);
    }
    cleanupPhylogeneticTree(phylogeneticTree);
    stList_destruct(caps);
}

static void topDownOneGroup(Group *group, Name referenceEventName) {
    Flower *nestedFlower = group_getNestedFlower(group);
    Group_EndIterator *endIt = group_getEndIterator(group);
    End *end;
    while ((end = group_getNextEnd(endIt)) != NULL) {
        Cap *cap = getCapForReferenceEvent(end, referenceEventName);
        if (cap != NULL) {
            cap = cap_getStrand(cap) ? cap : cap_getReverse(cap);
            if (!cap_getSide(cap)) {
                assert(cap_getCoordinate(cap) != INT64_MAX);
                Sequence *sequence = cap_getSequence(cap);
                assert(sequence != NULL);
                Cap *nestedCap = flower_getCap(nestedFlower, cap_getName(cap));
                assert(nestedCap != NULL);
                nestedCap = cap_getStrand(nestedCap) ? nestedCap : cap_getReverse(nestedCap);
                assert(cap_getStrand(nestedCap));
                assert(!cap_getSide(nestedCap));
                int64_t endCoordinate = setCoordinates(nestedFlower, sequence,
                                                       nestedCap, cap_getCoordinate(cap));
                (void) endCoordinate;
                assert(endCoordinate == cap_getCoordinate(cap_getAdjacency(cap)));
                assert(endCoordinate
                       == cap_getCoordinate(
                           flower_getCap(nestedFlower, cap_getName(cap_getAdjacency(cap)))));
            }
        }
    }
    group_destructEndIterator(endIt);
}

void topDown(Flower *flower, Name referenceEventName) {
    /*
     * Run on each flower, top down. Sets the coordinates of each reference cap to the correct
     * sequence, and sets the bases of the reference sequence to be consensus bases.
     * P2 Optimization: when invoked on a single giant flower (e.g. Layer-0 root flower),
     * every non-leaf Group owns a 100% disjoint nestedFlower, so dispatch across all OpenMP threads!
     */
    int64_t numGroups = flower_getGroupNumber(flower);
#if defined(_OPENMP)
    if (!omp_in_parallel() && omp_get_max_threads() > 1 && numGroups >= 64) {
        Group **nonLeafGroups = st_malloc((size_t) numGroups * sizeof(Group *));
        int64_t nNonLeaf = 0;
        Flower_GroupIterator *gIt = flower_getGroupIterator(flower);
        Group *group;
        while ((group = flower_getNextGroup(gIt)) != NULL) {
            if (!group_isLeaf(group)) {
                nonLeafGroups[nNonLeaf++] = group;
            }
        }
        flower_destructGroupIterator(gIt);
        #pragma omp parallel for schedule(dynamic, 64) if(nNonLeaf >= 64)
        for (int64_t gi = 0; gi < nNonLeaf; gi++) {
            topDownOneGroup(nonLeafGroups[gi], referenceEventName);
        }
        free(nonLeafGroups);
        return;
    }
#endif
    (void) numGroups;
    Flower_EndIterator *endIt = flower_getEndIterator(flower);
    End *end;
    while ((end = flower_getNextEnd(endIt)) != NULL) {
        Cap *cap = getCapForReferenceEvent(end, referenceEventName); //The cap in the reference
        if (cap != NULL) {
            cap = cap_getStrand(cap) ? cap : cap_getReverse(cap);
            if (!cap_getSide(cap)) {
                assert(cap_getCoordinate(cap) != INT64_MAX);
                Sequence *sequence = cap_getSequence(cap);
                assert(sequence != NULL);
                Group *group = end_getGroup(end);
                if (!group_isLeaf(group)) {
                    Flower *nestedFlower = group_getNestedFlower(group);
                    Cap *nestedCap = flower_getCap(nestedFlower, cap_getName(cap));
                    assert(nestedCap != NULL);
                    nestedCap = cap_getStrand(nestedCap) ? nestedCap : cap_getReverse(nestedCap);
                    assert(cap_getStrand(nestedCap));
                    assert(!cap_getSide(nestedCap));
                    int64_t endCoordinate = setCoordinates(nestedFlower, sequence,
                                                           nestedCap, cap_getCoordinate(cap));
                    (void) endCoordinate;
                    assert(endCoordinate == cap_getCoordinate(cap_getAdjacency(cap)));
                    assert(endCoordinate
                           == cap_getCoordinate(
                               flower_getCap(nestedFlower, cap_getName(cap_getAdjacency(cap)))));
                }
            }
        }
    }
    flower_destructEndIterator(endIt);
}
