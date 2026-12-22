#include <stdlib.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "sonLib.h"
#include "cactus.h"
#include "stPinchGraphs.h"
#include "stCactusGraphs.h"
#include "stCaf.h"

///////////////////////////////////////////////////////////////////////////
// Core functions for melting
///////////////////////////////////////////////////////////////////////////

static bool isThreadEnd(stPinchBlock *pinchBlock) {
    stPinchSegment *pinchSegment = stPinchBlock_getFirst(pinchBlock);
    bool threadEnd = pinchSegment != NULL && (stPinchSegment_get3Prime(pinchSegment) == NULL || stPinchSegment_get5Prime(pinchSegment)
            == NULL);
    if (threadEnd) {
        assert(stPinchBlock_getLength(pinchBlock) == 1);
    }
    return threadEnd;
} //Adding dummy comment

static void processChain(stCactusEdgeEnd *cactusEdgeEnd, void(*edgeEndFn)(stPinchBlock *, void *), void *extraArg, bool recursive) {
    while (1) {
        stPinchEnd *pinchEnd = stCactusEdgeEnd_getObject(cactusEdgeEnd);
        assert(pinchEnd != NULL);
        stPinchBlock *pinchBlock = stPinchEnd_getBlock(pinchEnd);
        assert(pinchBlock != NULL);
        edgeEndFn(pinchBlock, extraArg);
        assert(stCactusEdgeEnd_getOtherEdgeEnd(stCactusEdgeEnd_getOtherEdgeEnd(cactusEdgeEnd)) == cactusEdgeEnd);
        cactusEdgeEnd = stCactusEdgeEnd_getOtherEdgeEnd(cactusEdgeEnd);
        if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd)) {
            break;
        }
        if (recursive) {
            stCactusNode *node = stCactusEdgeEnd_getNode(cactusEdgeEnd);
            stCactusNodeEdgeEndIt it = stCactusNode_getEdgeEndIt(node);
            stCactusEdgeEnd *cactusEdgeEnd2;
            while ((cactusEdgeEnd2 = stCactusNodeEdgeEndIt_getNext(&it)) != NULL) {
                if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd2) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd2)) {
                    processChain(cactusEdgeEnd2, edgeEndFn, extraArg, 1);
                }
            }
        }
        assert(stCactusEdgeEnd_getLink(stCactusEdgeEnd_getLink(cactusEdgeEnd)) == cactusEdgeEnd);
        cactusEdgeEnd = stCactusEdgeEnd_getLink(cactusEdgeEnd);
    }
}

static void addBlock(stPinchBlock *block, void *extraArg) {
    if (!isThreadEnd(block)) {
        stList_append(extraArg, block);
    }
}

static void addChainBlocksToBlocksToDelete(stCactusEdgeEnd *cactusEdgeEnd, stList *blocksToDelete) {
    processChain(cactusEdgeEnd, addBlock, blocksToDelete, 0);
}

static void addLength(stPinchBlock *block, void *extraArg) {
    *((int64_t *) extraArg) += stPinchBlock_getLength(block);
}

static int64_t getChainLength(stCactusEdgeEnd *cactusEdgeEnd) {
    int64_t length = 0;
    processChain(cactusEdgeEnd, addLength, &length, 0);
    return length;
}

typedef struct _blockPtrBuf {
    stPinchBlock **items;
    int64_t len, cap;
} BlockPtrBuf;

static void addBlockToBuf(stPinchBlock *block, void *extraArg) {
    if (!isThreadEnd(block)) {
        BlockPtrBuf *b = (BlockPtrBuf *)extraArg;
        if (b->len == b->cap) {
            b->cap = b->cap == 0 ? 256 : b->cap * 2;
            b->items = st_realloc(b->items, (size_t)b->cap * sizeof(stPinchBlock *));
        }
        b->items[b->len++] = block;
    }
}

static stList *stCaf_getBlocksInChainsLessThanGivenLength(stCactusGraph *cactusGraph, int64_t minimumChainLength) {
    const int64_t nNodes = stCactusGraph_getNodeNumber(cactusGraph);
#if defined(_OPENMP)
    if (nNodes >= 256 && omp_get_max_threads() > 1 && !omp_in_parallel()) {
        stCactusNode **nodes = st_malloc((size_t)nNodes * sizeof(stCactusNode *));
        stCactusGraphNodeIt *nodeIt = stCactusGraphNodeIterator_construct(cactusGraph);
        int64_t idx = 0;
        stCactusNode *cn;
        while ((cn = stCactusGraphNodeIterator_getNext(nodeIt)) != NULL) {
            nodes[idx++] = cn;
        }
        stCactusGraphNodeIterator_destruct(nodeIt);
        assert(idx == nNodes);

        const int nWorkers = omp_get_max_threads();
        BlockPtrBuf *bufs = st_calloc((size_t)nWorkers, sizeof(BlockPtrBuf));
        #pragma omp parallel num_threads(nWorkers)
        {
            int tid = omp_get_thread_num();
            BlockPtrBuf *myBuf = &bufs[tid];
            #pragma omp for schedule(dynamic, 1024)
            for (int64_t ni = 0; ni < nNodes; ni++) {
                stCactusNodeEdgeEndIt it = stCactusNode_getEdgeEndIt(nodes[ni]);
                stCactusEdgeEnd *ee;
                while ((ee = stCactusNodeEdgeEndIt_getNext(&it)) != NULL) {
                    if (stCactusEdgeEnd_isChainEnd(ee) && stCactusEdgeEnd_getLinkOrientation(ee)) {
                        if (getChainLength(ee) < minimumChainLength) {
                            processChain(ee, addBlockToBuf, myBuf, 0);
                        }
                    }
                }
            }
        }
        free(nodes);
        int64_t total = 0;
        for (int t = 0; t < nWorkers; t++) total += bufs[t].len;
        stList *blocksToDelete = stList_constructWithCapacity(total > 0 ? total : 1, (void(*)(void *)) stPinchBlock_destruct);
        for (int t = 0; t < nWorkers; t++) {
            for (int64_t k = 0; k < bufs[t].len; k++) {
                stList_append(blocksToDelete, bufs[t].items[k]);
            }
            free(bufs[t].items);
        }
        free(bufs);
        return blocksToDelete;
    }
#endif
    stList *blocksToDelete = stList_construct3(0, (void(*)(void *)) stPinchBlock_destruct);
    stCactusGraphNodeIt *nodeIt = stCactusGraphNodeIterator_construct(cactusGraph);
    stCactusNode *cactusNode;
    while ((cactusNode = stCactusGraphNodeIterator_getNext(nodeIt)) != NULL) {
        stCactusNodeEdgeEndIt cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
        stCactusEdgeEnd *cactusEdgeEnd;
        while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt)) != NULL) {
            if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)) {
                if (getChainLength(cactusEdgeEnd) < minimumChainLength) {
                    addChainBlocksToBlocksToDelete(cactusEdgeEnd, blocksToDelete);
                }
            }
        }
    }
    stCactusGraphNodeIterator_destruct(nodeIt);
    return blocksToDelete;
}

static void trimAlignments(stPinchThreadSet *threadSet, int64_t blockEndTrim) {
    stPinchThreadSet_trimNonEndBlocksInPlace(threadSet, blockEndTrim);
}

static void filterAlignments(stPinchThreadSet *threadSet, bool(*blockFilterFn)(stPinchBlock *, void *extraArg),
                             void *extraArg) {
    int64_t cap = 256, nBlocks = 0;
    stPinchBlock **blocks = NULL;
    if (stPinchThreadSet_endsAttachedAndCurrent(threadSet)) {
        int64_t nRecs = stPinchThreadSet_getAttachedRecordCount(threadSet);
        blocks = st_malloc((size_t)(nRecs > 0 ? nRecs : 1) * sizeof(stPinchBlock *));
        for (int64_t i = 0; i < nRecs; i++) {
            stPinchBlock *block = stPinchThreadSet_getAttachedRecordBlock(threadSet, i);
            if (block != NULL && !isThreadEnd(block)) {
                blocks[nBlocks++] = block;
            }
        }
    } else {
        blocks = st_malloc((size_t)cap * sizeof(stPinchBlock *));
        stPinchThreadSetBlockIt blockIt = stPinchThreadSet_getBlockIt(threadSet);
        stPinchBlock *block;
        while ((block = stPinchThreadSetBlockIt_getNext(&blockIt)) != NULL) {
            if (!isThreadEnd(block)) {
                if (nBlocks == cap) {
                    cap *= 2;
                    blocks = st_realloc(blocks, (size_t)cap * sizeof(stPinchBlock *));
                }
                blocks[nBlocks++] = block;
            }
        }
    }
    if (nBlocks > 0) {
        uint8_t *killMask = st_calloc((size_t)nBlocks, sizeof(uint8_t));
#if defined(_OPENMP)
        #pragma omp parallel for schedule(dynamic, 64) if(nBlocks >= 256 && !omp_in_parallel() && omp_get_max_threads() > 1)
#endif
        for (int64_t bi = 0; bi < nBlocks; bi++) {
            if (blockFilterFn(blocks[bi], extraArg)) {
                killMask[bi] = 1;
            }
        }
        int64_t nKilled = 0;
        for (int64_t bi = 0; bi < nBlocks; bi++) {
            if (killMask[bi]) {
                blocks[nKilled++] = blocks[bi];
            }
        }
        if (nKilled > 0) {
            stPinchThreadSet_destroyBlocksJoiningRunsParallel(threadSet, blocks, nKilled);
        }
        free(killMask);
    }
    free(blocks);
}

int64_t stCaf_melt(Flower *flower, stPinchThreadSet *threadSet, bool blockFilterfn(stPinchBlock *, void *extraArg),
                void *extraArg, int64_t blockEndTrim, int64_t minimumChainLength,
                bool breakChainsAtReverseTandems, int64_t maximumMedianSpacingBetweenLinkedEnds) {
    double t = stCaf_now(), trimTime = 0.0, filterTime = 0.0, graphTime = 0.0, scanTime = 0.0, deleteTime = 0.0;
    int64_t blocksDestroyed = 0;

    //First trim
    if (blockEndTrim > 0) {
        trimAlignments(threadSet, blockEndTrim);
        trimTime = stCaf_now() - t;
        t = stCaf_now();
    }

    //Then filter blocks
    if (blockFilterfn != NULL) {
        filterAlignments(threadSet, blockFilterfn, extraArg);
        filterTime = stCaf_now() - t;
        t = stCaf_now();
    }

    //Now apply the minimum chain length filter
    if (minimumChainLength > 1) {
        stCactusNode *startCactusNode;
        stPinchComponent *deadEndComponent;
        stCactusGraph *cactusGraph = stCaf_getCactusGraphForThreadSet(flower, threadSet, &startCactusNode, &deadEndComponent, 0, INT64_MAX,
                0.0, breakChainsAtReverseTandems, maximumMedianSpacingBetweenLinkedEnds);
        graphTime = stCaf_now() - t;
        t = stCaf_now();
        stList *blocksToDelete = stCaf_getBlocksInChainsLessThanGivenLength(cactusGraph, minimumChainLength);
        scanTime = stCaf_now() - t;
        t = stCaf_now();
        blocksDestroyed = stList_length(blocksToDelete);

        st_logInfo("A melting round is destroying %" PRIi64 " blocks with an average degree "
               "of %lf from chains with length less than %" PRIi64 ". Total aligned bases"
               " lost: %" PRIu64 "\n",
               stList_length(blocksToDelete), stCaf_averageBlockDegree(blocksToDelete),
               minimumChainLength, stCaf_totalAlignedBases(blocksToDelete));

        //Cleanup cactus
        stCaf_destructCactusGraph(cactusGraph, threadSet);
        stList_destruct(blocksToDelete); //This will destroy the blocks
        deleteTime = stCaf_now() - t;
        t = stCaf_now();
    }
    //Now heal up the trivial boundaries
    stCaf_joinTrivialBoundaries(threadSet);
    double joinTime = stCaf_now() - t;
    if (getenv("RC_CONS_TIMING") != NULL && flower_getName(flower) == 0) {
        st_logInfo("caf-timing: melt minChain=%" PRIi64 " trim %.3fs filter %.3fs graph %.3fs scan %.3fs delete %.3fs join %.3fs destroyed %" PRIi64 "\n",
                   minimumChainLength, trimTime, filterTime, graphTime, scanTime, deleteTime, joinTime, blocksDestroyed);
    } else {
        st_logDebug("caf-timing: melt minChain=%" PRIi64 " trim %.3fs filter %.3fs graph %.3fs scan %.3fs delete %.3fs join %.3fs destroyed %" PRIi64 "\n",
                    minimumChainLength, trimTime, filterTime, graphTime, scanTime, deleteTime, joinTime, blocksDestroyed);
    }
    return blocksDestroyed;
}

///////////////////////////////////////////////////////////////////////////
// Melting by chain length alone, with a join confined to what the deletions touched
///////////////////////////////////////////////////////////////////////////

/*
 * A deleted block's segment with the coordinates it had, so that a segment already absorbed into a
 * merged run (and freed) can be recognised and skipped without being read.
 */
typedef struct _deletedSegment {
    stPinchSegment *segment;
    int64_t threadIndex, start;
} DeletedSegment;

static int deletedSegment_cmp(const void *a, const void *b) {
    const DeletedSegment *x = a, *y = b;
    if (x->threadIndex != y->threadIndex) {
        return x->threadIndex < y->threadIndex ? -1 : 1;
    }
    return x->start < y->start ? -1 : (x->start > y->start ? 1 : 0);
}

/*
 * Destroys the blocks and merges every run of block-less segments the deletions created or extended,
 * leaving the graph as the per-thread pass of stPinchThreadSet_joinTrivialBoundaries would: each run
 * merged into its leftmost segment. Only the deleted segments and their runs are touched.
 */
static void destroyOneBlockJoiningRuns(stPinchBlock *block) {
    DeletedSegment stackSegments[64];
    int64_t degree = stPinchBlock_getDegree(block);
    DeletedSegment *segments = degree <= 64 ? stackSegments : st_malloc((size_t)degree * sizeof(DeletedSegment));
    int64_t n = 0;
    stPinchBlockIt segmentIt = stPinchBlock_getSegmentIterator(block);
    stPinchSegment *segment;
    while ((segment = stPinchBlockIt_getNext(&segmentIt)) != NULL) {
        segments[n].segment = segment;
        segments[n].threadIndex = stPinchThread_getIndex(stPinchSegment_getThread(segment));
        segments[n].start = stPinchSegment_getStart(segment);
        n++;
    }
    assert(n == degree);
    // In thread order, so that a segment absorbed into the run of an earlier one is recognised by
    // lying inside that run's extent
    qsort(segments, (size_t)n, sizeof(DeletedSegment), deletedSegment_cmp);
    stPinchBlock_destruct(block);
    int64_t survivorThread = -1, survivorEnd = 0;
    for (int64_t j = 0; j < n; j++) {
        if (segments[j].threadIndex == survivorThread && segments[j].start < survivorEnd) {
            continue; //absorbed into the previous run, and freed
        }
        stPinchSegment *survivor = stPinchSegment_joinTrivialBoundaries(segments[j].segment);
        survivorThread = segments[j].threadIndex;
        survivorEnd = stPinchSegment_getStart(survivor) + stPinchSegment_getLength(survivor);
    }
    if (segments != stackSegments) {
        free(segments);
    }
}

static void destroyBlocksJoiningRuns(stPinchThreadSet *threadSet, stList *blocksToDelete) {
    const int64_t nBlocks = stList_length(blocksToDelete);
    if (nBlocks > 0) {
        stPinchBlock **arr = st_malloc((size_t)nBlocks * sizeof(stPinchBlock *));
        for (int64_t i = 0; i < nBlocks; i++) {
            arr[i] = stList_get(blocksToDelete, i);
        }
        stPinchThreadSet_destroyBlocksJoiningRunsParallel(threadSet, arr, nBlocks);
        free(arr);
    }
    stList_setDestructor(blocksToDelete, NULL); //the blocks are gone
}

/*
 * The block-end pass of stPinchThreadSet_joinTrivialBoundaries, restricted to the blocks at the ends
 * of threads. After a melt those are the only blocks whose boundaries can be trivial: a boundary is
 * trivial only where two blocks meet with no segment between them, deleting blocks only ever puts
 * block-less segments between blocks, and the graph was at a join fixpoint before the melt except for
 * the thread-end splits stCaf_ensureEndsAreDistinct made after the previous join. Each block is
 * visited once, when its head segment is reached, as the full pass would visit it.
 */
static int64_t joinTrivialBoundariesAtThreadEnds(stPinchThreadSet *threadSet) {
    int64_t joins = 0;
    stPinchThreadSetIt threadIt = stPinchThreadSet_getIt(threadSet);
    stPinchThread *thread;
    while ((thread = stPinchThreadSetIt_getNext(&threadIt)) != NULL) {
        stPinchSegment *first = stPinchThread_getFirst(thread);
        stPinchBlock *block = stPinchSegment_getBlock(first);
        if (block != NULL && stPinchBlock_getFirst(block) == first) {
            joins += stPinchBlock_joinTrivialBoundaries(block);
        }
        stPinchSegment *last = stPinchThread_getLast(thread); //read after the join above, which may have changed it
        block = stPinchSegment_getBlock(last);
        if (block != NULL && stPinchBlock_getFirst(block) == last) {
            joins += stPinchBlock_joinTrivialBoundaries(block);
        }
    }
    return joins;
}

static int64_t totalSegmentCount(stPinchThreadSet *threadSet) {
    int64_t count = 0;
    stPinchThreadSetIt threadIt = stPinchThreadSet_getIt(threadSet);
    stPinchThread *thread;
    while ((thread = stPinchThreadSetIt_getNext(&threadIt)) != NULL) {
        count += stPinchThread_getSegmentCount(thread);
    }
    return count;
}

int64_t stCaf_meltChains(Flower *flower, stPinchThreadSet *threadSet, int64_t minimumChainLength,
                bool breakChainsAtReverseTandems, int64_t maximumMedianSpacingBetweenLinkedEnds) {
    assert(minimumChainLength > 1);
    double t = stCaf_now();
    stCafComponentGraphs *cg = stCaf_buildComponentCactusGraphs(flower, threadSet, 0, INT64_MAX,
            0.0, breakChainsAtReverseTandems, maximumMedianSpacingBetweenLinkedEnds);
    stCactusNode *startCactusNode = NULL;
    stPinchComponent *deadEndComponent = NULL;
    stCactusGraph *cactusGraph = NULL;
    if (cg == NULL) {
        cactusGraph = stCaf_getCactusGraphForThreadSet(flower, threadSet, &startCactusNode, &deadEndComponent, 0, INT64_MAX,
                0.0, breakChainsAtReverseTandems, maximumMedianSpacingBetweenLinkedEnds);
    }
    double graphTime = stCaf_now() - t;
    t = stCaf_now();
    stList *blocksToDelete = NULL;
    if (cg != NULL) {
        stList **perCompBlocks = st_calloc((size_t)cg->nComps, sizeof(stList *));
#if defined(_OPENMP)
        #pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int64_t tc = 0; tc < cg->nComps; tc++) {
            perCompBlocks[tc] = stCaf_getBlocksInChainsLessThanGivenLength(cg->graphs[tc], minimumChainLength);
            stList_setDestructor(perCompBlocks[tc], NULL);
        }
        blocksToDelete = stList_construct3(0, (void(*)(void *)) stPinchBlock_destruct);
        for (int64_t tc = 0; tc < cg->nComps; tc++) {
            stList_appendAll(blocksToDelete, perCompBlocks[tc]);
            stList_destruct(perCompBlocks[tc]);
        }
        free(perCompBlocks);
    } else {
        blocksToDelete = stCaf_getBlocksInChainsLessThanGivenLength(cactusGraph, minimumChainLength);
    }
    double scanTime = stCaf_now() - t;
    t = stCaf_now();
    int64_t blocksDestroyed = stList_length(blocksToDelete);

    st_logInfo("A melting round is destroying %" PRIi64 " blocks with an average degree "
           "of %lf from chains with length less than %" PRIi64 ". Total aligned bases"
           " lost: %" PRIu64 "\n",
           stList_length(blocksToDelete), stCaf_averageBlockDegree(blocksToDelete),
           minimumChainLength, stCaf_totalAlignedBases(blocksToDelete));

    if (cg != NULL) {
        stCaf_destructComponentCactusGraphs(cg);
    } else {
        stCaf_destructCactusGraph(cactusGraph, threadSet);
    }
    destroyBlocksJoiningRuns(threadSet, blocksToDelete);
    stList_destruct(blocksToDelete);
    double deleteTime = stCaf_now() - t;
    t = stCaf_now();
    int64_t joins = joinTrivialBoundariesAtThreadEnds(threadSet);
    stCaf_ensureEndsAreDistinct(threadSet);
    double joinTime = stCaf_now() - t;
    st_logInfo("caf-timing: melt minChain=%" PRIi64 " trim 0.000s filter 0.000s graph %.3fs scan %.3fs delete %.3fs join %.3fs destroyed %" PRIi64 " end-joins %" PRIi64 "\n",
               minimumChainLength, graphTime, scanTime, deleteTime, joinTime, blocksDestroyed, joins);

    if (getenv("CACTUS_CAF_CHECK_JOIN") != NULL) {
        // The full join must now find nothing to do
        int64_t segmentsBefore = totalSegmentCount(threadSet);
        int64_t changes = stPinchThreadSet_joinTrivialBoundaries(threadSet);
        stCaf_ensureEndsAreDistinct(threadSet);
        int64_t segmentsAfter = totalSegmentCount(threadSet);
        if (changes != 0 || segmentsAfter != segmentsBefore) {
            st_errAbort("CACTUS_CAF_CHECK_JOIN: the full join after the melt with minimum chain length %" PRIi64
                        " made %" PRIi64 " changes and took the segment count from %" PRIi64 " to %" PRIi64 "\n",
                        minimumChainLength, changes, segmentsBefore, segmentsAfter);
        }
        st_logInfo("caf-timing: check-join ok\n");
    }
    return blocksDestroyed;
}

static bool isTelomere(stPinchEnd *end, stPinchComponent *deadEndComponent) {
    stPinchSegment *segment = stPinchBlock_getFirst(end->block);
    bool atEndOfThread = stPinchThread_getFirst(stPinchSegment_getThread(segment)) == segment || stPinchThread_getLast(stPinchSegment_getThread(segment)) == segment;
    bool inDeadEndComponent = stPinchEnd_getComponent(end) == deadEndComponent;
    return atEndOfThread || inDeadEndComponent;
}

static int cmp_int64_asc(const void *a, const void *b) {
    int64_t x = *(const int64_t *)a, y = *(const int64_t *)b;
    return x < y ? -1 : (x > y ? 1 : 0);
}

static int64_t sortAndDedupInt64(int64_t *arr, int64_t n) {
    if (n <= 1) return n;
    if (n <= 32) {
        for (int64_t i = 1; i < n; i++) {
            int64_t v = arr[i];
            int64_t j = i;
            while (j > 0 && arr[j - 1] > v) {
                arr[j] = arr[j - 1];
                j--;
            }
            arr[j] = v;
        }
    } else {
        qsort(arr, (size_t)n, sizeof(int64_t), cmp_int64_asc);
    }
    int64_t w = 1;
    for (int64_t i = 1; i < n; i++) {
        if (arr[i] != arr[w - 1]) arr[w++] = arr[i];
    }
    return w;
}

static bool endsDoNotHaveSameThreadComposition(stPinchEnd *end1, stPinchEnd *end2) {
    int64_t deg1 = (int64_t)stPinchBlock_getDegree(end1->block);
    int64_t deg2 = (int64_t)stPinchBlock_getDegree(end2->block);
    if (deg1 != deg2) {
        return true;
    }
    int64_t s1[64], s2[64];
    int64_t *t1 = deg1 <= 64 ? s1 : st_malloc((size_t)deg1 * sizeof(int64_t));
    int64_t *t2 = deg2 <= 64 ? s2 : st_malloc((size_t)deg2 * sizeof(int64_t));
    int64_t n1 = 0, n2 = 0;
    stPinchBlockIt it1 = stPinchBlock_getSegmentIterator(end1->block);
    stPinchSegment *segment;
    while ((segment = stPinchBlockIt_getNext(&it1)) != NULL) {
        t1[n1++] = stPinchThread_getIndex(stPinchSegment_getThread(segment));
    }
    stPinchBlockIt it2 = stPinchBlock_getSegmentIterator(end2->block);
    while ((segment = stPinchBlockIt_getNext(&it2)) != NULL) {
        t2[n2++] = stPinchThread_getIndex(stPinchSegment_getThread(segment));
    }
    int64_t u1 = sortAndDedupInt64(t1, n1);
    int64_t u2 = sortAndDedupInt64(t2, n2);
    bool diff = (u1 != u2);
    if (!diff) {
        for (int64_t i = 0; i < u1; i++) {
            if (t1[i] != t2[i]) {
                diff = true;
                break;
            }
        }
    }
    if (t1 != s1) free(t1);
    if (t2 != s2) free(t2);
    return diff;
}

typedef struct _connectedEndsFlat {
    stPinchEnd *stackBuf[64];
    stPinchEnd **items;
    int64_t count;
} ConnectedEndsFlat;

static int cmp_ptr_asc(const void *a, const void *b) {
    uintptr_t x = (uintptr_t)(*(void * const *)a);
    uintptr_t y = (uintptr_t)(*(void * const *)b);
    return x < y ? -1 : (x > y ? 1 : 0);
}

static void getConnectedPinchEndsFlat(stPinchThreadSet *threadSet, stPinchEnd *end, ConnectedEndsFlat *out) {
    end = stPinchEnd_getCanonical(end);
    const uint32_t *targets = NULL;
    int64_t len = 0;
    if (threadSet != NULL && stPinchThreadSet_getEndCSRSlice(threadSet, end, &targets, &len)) {
        out->items = len <= 64 ? out->stackBuf : st_malloc((size_t)len * sizeof(stPinchEnd *));
        int64_t n = 0;
        for (int64_t i = 0; i < len; i++) {
            if (targets[i] != ST_PINCH_CSR_NONE) {
                out->items[n++] = stPinchThreadSet_getEndById(threadSet, targets[i]);
            }
        }
        if (n > 1) {
            if (n <= 32) {
                for (int64_t i = 1; i < n; i++) {
                    stPinchEnd *v = out->items[i];
                    int64_t j = i;
                    while (j > 0 && (uintptr_t)out->items[j - 1] > (uintptr_t)v) {
                        out->items[j] = out->items[j - 1];
                        j--;
                    }
                    out->items[j] = v;
                }
            } else {
                qsort(out->items, (size_t)n, sizeof(stPinchEnd *), cmp_ptr_asc);
            }
            int64_t w = 1;
            for (int64_t i = 1; i < n; i++) {
                if (out->items[i] != out->items[w - 1]) {
                    out->items[w++] = out->items[i];
                }
            }
            n = w;
        }
        out->count = n;
        return;
    }

    int64_t deg = (int64_t)stPinchBlock_getDegree(end->block);
    out->items = deg <= 64 ? out->stackBuf : st_malloc((size_t)(deg > 0 ? deg : 1) * sizeof(stPinchEnd *));
    int64_t n = 0;
    stPinchBlockIt blockIt = stPinchBlock_getSegmentIterator(end->block);
    stPinchSegment *segment;
    while ((segment = stPinchBlockIt_getNext(&blockIt)) != NULL) {
        bool _5PrimeTraversal = stPinchEnd_traverse5Prime(end->orientation, segment);
        while (1) {
            segment = _5PrimeTraversal ? stPinchSegment_get5Prime(segment) : stPinchSegment_get3Prime(segment);
            if (segment == NULL) break;
            stPinchBlock *block = stPinchSegment_getBlock(segment);
            if (block != NULL) {
                stPinchEnd *end2 = stPinchBlock_getEnd(block, stPinchEnd_endOrientation(_5PrimeTraversal, segment));
                assert(end2 != NULL);
                out->items[n++] = end2;
                break;
            }
        }
    }
    if (n > 1) {
        if (n <= 32) {
            for (int64_t i = 1; i < n; i++) {
                stPinchEnd *v = out->items[i];
                int64_t j = i;
                while (j > 0 && (uintptr_t)out->items[j - 1] > (uintptr_t)v) {
                    out->items[j] = out->items[j - 1];
                    j--;
                }
                out->items[j] = v;
            }
        } else {
            qsort(out->items, (size_t)n, sizeof(stPinchEnd *), cmp_ptr_asc);
        }
        int64_t w = 1;
        for (int64_t i = 1; i < n; i++) {
            if (out->items[i] != out->items[w - 1]) {
                out->items[w++] = out->items[i];
            }
        }
        n = w;
    }
    out->count = n;
}

static inline void freeConnectedPinchEndsFlat(ConnectedEndsFlat *c) {
    if (c->items != c->stackBuf) {
        free(c->items);
    }
}

static bool connectedEndsFlatContainsTelomere(const ConnectedEndsFlat *c, stPinchComponent *deadEndComponent) {
    for (int64_t i = 0; i < c->count; i++) {
        if (isTelomere(c->items[i], deadEndComponent)) {
            return true;
        }
    }
    return false;
}

static bool connectedEndsFlatIntersect(const ConnectedEndsFlat *a, const ConnectedEndsFlat *b) {
    int64_t i = 0, j = 0;
    while (i < a->count && j < b->count) {
        uintptr_t pa = (uintptr_t)a->items[i], pb = (uintptr_t)b->items[j];
        if (pa == pb) return true;
        if (pa < pb) i++;
        else j++;
    }
    return false;
}

static bool connectedEndsFlatContains(const ConnectedEndsFlat *c, const stPinchEnd *target) {
    const stPinchEnd *canon = stPinchEnd_getCanonical(target);
    for (int64_t i = 0; i < c->count; i++) {
        if (c->items[i] == canon) return true;
    }
    return false;
}

static bool chainConnectsToTelomereFlat(stPinchThreadSet *threadSet, stCactusEdgeEnd *chainEnd,
                                        const ConnectedEndsFlat *c1, const ConnectedEndsFlat *c2,
                                        stPinchComponent *deadEndComponent) {
    (void)threadSet;
    stPinchEnd *end1 = stCactusEdgeEnd_getObject(chainEnd);
    stPinchEnd *end2 = stCactusEdgeEnd_getObject(stCactusEdgeEnd_getLink(chainEnd));

    if (endsDoNotHaveSameThreadComposition(end1, end2)) {
        return true;
    }
    return connectedEndsFlatContainsTelomere(c1, deadEndComponent) ||
           connectedEndsFlatContainsTelomere(c2, deadEndComponent);
}

static bool chainIsRecoverableFlat(stCactusEdgeEnd *chainEnd,
                                   const ConnectedEndsFlat *c1, const ConnectedEndsFlat *c2,
                                   stPinchComponent *deadEndComponent) {
    stPinchEnd *end1 = stCactusEdgeEnd_getObject(chainEnd);
    stPinchEnd *end2 = stCactusEdgeEnd_getObject(stCactusEdgeEnd_getLink(chainEnd));

    if (isTelomere(end1, deadEndComponent) || isTelomere(end2, deadEndComponent)) {
        return false;
    }
    if (connectedEndsFlatIntersect(c1, c2)) {
        return false;
    }
    if (c1->count != 1 && c2->count != 1) {
        return false;
    }
    if (connectedEndsFlatContains(c1, end2)) {
        assert(connectedEndsFlatContains(c2, end1));
        return false;
    }
    return true;
}

static stCactusEdgeEnd *getChainEndFromSingletonFlat(const ConnectedEndsFlat *c) {
    assert(c->count == 1);
    stCactusEdgeEnd *chainEnd = stPinchEnd_getData(c->items[0]);
    assert(chainEnd != NULL);
    if (!stCactusEdgeEnd_getLinkOrientation(chainEnd)) {
        chainEnd = stCactusEdgeEnd_getLink(chainEnd);
    }
    return chainEnd;
}

static void markRecoverableAdjacenciesFlat(stCactusEdgeEnd *recoverableChainEnd,
                                           const ConnectedEndsFlat *c1, const ConnectedEndsFlat *c2,
                                           stHash *chainToRecoverableAdjacencies) {
    stList *recoverableAdjacencies = stList_construct();
    if (c1->count == 1) {
        stList_append(recoverableAdjacencies, getChainEndFromSingletonFlat(c1));
    }
    if (c2->count == 1) {
        stList_append(recoverableAdjacencies, getChainEndFromSingletonFlat(c2));
    }
    stHash_insert(chainToRecoverableAdjacencies, recoverableChainEnd, recoverableAdjacencies);
}

/*
 * Record on each pinch end (in its data slot) the canonical chain end for its chain.
 */

static void setPinchEndToChainEnd(stCactusGraph *cactusGraph, stPinchThreadSet *threadSet, bool clearEndDataFirst) {
    if (clearEndDataFirst && threadSet != NULL) {
        stPinchThreadSet_clearEndData(threadSet); //the slots held the cactus nodes while the graph was built
    }
    stCactusGraphNodeIt *nodeIt = stCactusGraphNodeIterator_construct(cactusGraph);
    stCactusNode *cactusNode;
    while ((cactusNode = stCactusGraphNodeIterator_getNext(nodeIt)) != NULL) {
        stCactusNodeEdgeEndIt cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
        stCactusEdgeEnd *cactusEdgeEnd;
        while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt)) != NULL) {
            if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)) {
                stCactusEdgeEnd *chainEnd = cactusEdgeEnd;
                stCactusEdgeEnd *curEnd = cactusEdgeEnd;
                do {
                    stPinchEnd *pinchEnd = stCactusEdgeEnd_getObject(curEnd);
                    stPinchEnd_setData(pinchEnd, chainEnd);
                    if (stCactusEdgeEnd_getLinkOrientation(curEnd)) {
                        curEnd = stCactusEdgeEnd_getLink(curEnd);
                    } else {
                        curEnd = stCactusEdgeEnd_getOtherEdgeEnd(curEnd);
                    }
                } while (curEnd != chainEnd);
            }
        }
    }
    stCactusGraphNodeIterator_destruct(nodeIt);
}

// For a given cactus node, recurse through all nodes below it and
// find recoverable chains below them. Then find recoverable chains
// below the current node given its parent chain.
static void getRecoverableChains_R(stPinchThreadSet *threadSet, stCactusNode *cactusNode, stCactusEdgeEnd *parentChain,
                                   stPinchComponent *deadEndComponent, Flower *flower,
                                   bool (*recoverabilityFilter)(stCactusEdgeEnd *, Flower *),
                                   stSet *recoverableChains, stList *telomereAdjacentChains,
                                   stHash *chainToRecoverableAdjacencies) {
    while(1) {
        stCactusNodeEdgeEndIt cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
        stCactusEdgeEnd *cactusEdgeEnd;
        while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt)) != NULL) {
            if ((parentChain == NULL
                 || (cactusEdgeEnd != parentChain
                     && cactusEdgeEnd != stCactusEdgeEnd_getLink(parentChain)))
                && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)
                && stCactusEdgeEnd_getOtherNode(cactusEdgeEnd) != cactusNode) {
                assert(stCactusEdgeEnd_isChainEnd(cactusEdgeEnd));
                getRecoverableChains_R(threadSet,
                                       stCactusEdgeEnd_getOtherNode(cactusEdgeEnd),
                                       stCactusEdgeEnd_getOtherEdgeEnd(cactusEdgeEnd),
                                       deadEndComponent,
                                       flower,
                                       recoverabilityFilter,
                                       recoverableChains,
                                       telomereAdjacentChains,
                                       chainToRecoverableAdjacencies);
            }
        }

        cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
        while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt)) != NULL) {
            if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)) {
                if (recoverabilityFilter == NULL || recoverabilityFilter(cactusEdgeEnd, flower)) {
                    stPinchEnd *end1 = stCactusEdgeEnd_getObject(cactusEdgeEnd);
                    stPinchEnd *end2 = stCactusEdgeEnd_getObject(stCactusEdgeEnd_getLink(cactusEdgeEnd));
                    ConnectedEndsFlat c1, c2;
                    getConnectedPinchEndsFlat(threadSet, end1, &c1);
                    getConnectedPinchEndsFlat(threadSet, end2, &c2);
                    if (chainIsRecoverableFlat(cactusEdgeEnd, &c1, &c2, deadEndComponent)) {
                        stSet_insert(recoverableChains, cactusEdgeEnd);
                        markRecoverableAdjacenciesFlat(cactusEdgeEnd, &c1, &c2, chainToRecoverableAdjacencies);
                        if (chainConnectsToTelomereFlat(threadSet, cactusEdgeEnd, &c1, &c2, deadEndComponent)) {
                            stList_append(telomereAdjacentChains, cactusEdgeEnd);
                        }
                    }
                    freeConnectedPinchEndsFlat(&c1);
                    freeConnectedPinchEndsFlat(&c2);
                }
            }
        }

        if (parentChain == NULL) { // If we're not traversing a chain, we're done
            break;
        }
        stCactusEdgeEnd *nextEdgeEnd = stCactusEdgeEnd_getOtherEdgeEnd(stCactusEdgeEnd_getLink(parentChain));
        if (stCactusEdgeEnd_isChainEnd(nextEdgeEnd)) { // If at the end, stop
            break;
        }
        assert(cactusNode != stCactusEdgeEnd_getNode(nextEdgeEnd));
        cactusNode = stCactusEdgeEnd_getNode(nextEdgeEnd);
        parentChain = nextEdgeEnd;
    }
}

static stList *getRecoverableChains(stCactusGraph *cactusGraph, stCactusNode *startCactusNode,
                                    stPinchComponent *deadEndComponent, Flower *flower,
                                    bool (*recoverabilityFilter)(stCactusEdgeEnd *, Flower *),
                                    stPinchThreadSet *threadSet, bool clearEndDataFirst) {
    setPinchEndToChainEnd(cactusGraph, threadSet, clearEndDataFirst);

    stSet *recoverableChainSet = stSet_construct();
    stList *telomereAdjacentChains = stList_construct();
    stHash *chainToRecoverableAdjacencies = stHash_construct2(NULL, (void (*)(void *)) stList_destruct);
    getRecoverableChains_R(threadSet, startCactusNode, NULL, deadEndComponent, flower, recoverabilityFilter,
                           recoverableChainSet, telomereAdjacentChains, chainToRecoverableAdjacencies);

    // Remove anchors that are connected to telomeres and are not
    // transitively connected to an unrecoverable chain. This ensures
    // that we don't lose alignment by deeming all chains recoverable
    // and not keeping any anchors to recover them.
    for (int64_t i = 0; i < stList_length(telomereAdjacentChains); i++) {
        stCactusEdgeEnd *telomereAdjacentChain = stList_get(telomereAdjacentChains, i);
        stCactusEdgeEnd *curChain = telomereAdjacentChain;
        stCactusEdgeEnd *prevChain = NULL;
        bool neededAsAnchor = false;
        while (stSet_search(recoverableChainSet, curChain)) {
            stList *recoverableAdjacencies = stHash_search(chainToRecoverableAdjacencies, curChain);
            assert(stList_length(recoverableAdjacencies) > 0);
            assert(stList_length(recoverableAdjacencies) <= 2);
            bool foundValidAdjacency = false;
            for (int64_t j = 0; j < stList_length(recoverableAdjacencies); j++) {
                stCactusEdgeEnd *recoverableAdjacency = stList_get(recoverableAdjacencies, j);
                stPinchEnd *adjacencyEnd1 = stCactusEdgeEnd_getObject(recoverableAdjacency);
                stPinchEnd *adjacencyEnd2 = stCactusEdgeEnd_getObject(stCactusEdgeEnd_getLink(recoverableAdjacency));
                if (recoverableAdjacency != prevChain &&
                    !isTelomere(adjacencyEnd1, deadEndComponent) &&
                    !isTelomere(adjacencyEnd2, deadEndComponent)) {
                    prevChain = curChain;
                    curChain = recoverableAdjacency;
                    foundValidAdjacency = true;
                    break;
                }
            }
            if (!foundValidAdjacency) {
                neededAsAnchor = true;
                break;
            }
        }
        if (neededAsAnchor) {
            stSet_remove(recoverableChainSet, telomereAdjacentChain);
        }
    }
    stList_destruct(telomereAdjacentChains);
    stHash_destruct(chainToRecoverableAdjacencies);

    // Convert the recoverable chains set into a list.
    stList *recoverableChains = stList_construct();
    stSetIterator *it = stSet_getIterator(recoverableChainSet);
    stCactusEdgeEnd *chainEnd;
    while ((chainEnd = stSet_getNext(it)) != NULL) {
        stList_append(recoverableChains, chainEnd);
    }
    stSet_destructIterator(it);
    stSet_destruct(recoverableChainSet);
    return recoverableChains;
}

static int64_t numColumns(stList *blocks) {
    int64_t total = 0;
    for (int64_t i = 0; i < stList_length(blocks); i++) {
        stPinchBlock *block = stList_get(blocks, i);
        total += stPinchBlock_getLength(block);
    }
    return total;
}

static int64_t totalAlignedBases(stList *blocks) {
    int64_t total = 0;
    for (int64_t i = 0; i < stList_length(blocks); i++) {
        stPinchBlock *block = stList_get(blocks, i);
        total += stPinchBlock_getLength(block) * stPinchBlock_getDegree(block);
    }
    return total;
}

int64_t stCaf_meltRecoverableChains(Flower *flower, stPinchThreadSet *threadSet, bool breakChainsAtReverseTandems, int64_t maximumMedianSpacingBetweenLinkedEnds, bool (*recoverabilityFilter)(stCactusEdgeEnd *, Flower *), int64_t maxNumIterations, int64_t maxRecoverableChainLength) {
    int64_t iteration = 0, totalBlocksDestroyed = 0;
    const int64_t nThreads = stPinchThreadSet_getSize(threadSet);
    uint8_t *dirtyThreads = NULL;
    while (maxNumIterations-- > 0) {
        stCaf_refreshLiveLease();
        double t = stCaf_now();
        stCafComponentGraphs *cg = stCaf_buildComponentCactusGraphsFiltered(flower, threadSet, 0, 0,
                                                                      0.0, breakChainsAtReverseTandems, maximumMedianSpacingBetweenLinkedEnds,
                                                                      dirtyThreads, nThreads);
        stCactusNode *startCactusNode = NULL;
        stPinchComponent *deadEndComponent = NULL;
        stCactusGraph *cactusGraph = NULL;
        if (cg == NULL) {
            cactusGraph = stCaf_getCactusGraphForThreadSet(flower, threadSet, &startCactusNode, &deadEndComponent, 0, 0,
                                                           0.0, breakChainsAtReverseTandems, maximumMedianSpacingBetweenLinkedEnds);
        }
        double graphTime = stCaf_now() - t;
        t = stCaf_now();
        double endSetTime = 0.0; //dead end membership is now read off the block end records

        stList *blocksToDelete = stList_construct3(0, (void(*)(void *)) stPinchBlock_destruct);
        if (cg != NULL) {
            stPinchThreadSet_clearEndData(threadSet);
            stList **perCompBlocks = st_calloc((size_t)cg->nComps, sizeof(stList *));
#if defined(_OPENMP)
            #pragma omp parallel for schedule(dynamic, 1)
#endif
            for (int64_t tc = 0; tc < cg->nComps; tc++) {
                if (cg->graphs[tc] == NULL) continue;
                stList *rc = getRecoverableChains(cg->graphs[tc], cg->startNodes[tc], &cg->deadEnds[tc],
                                                  flower, recoverabilityFilter, threadSet, false);
                stList *del = stList_construct();
                for (int64_t i = 0; i < stList_length(rc); i++) {
                    stCactusEdgeEnd *chainEnd = stList_get(rc, i);
                    if (getChainLength(chainEnd) <= maxRecoverableChainLength) {
                        addChainBlocksToBlocksToDelete(chainEnd, del);
                    }
                }
                stList_destruct(rc);
                perCompBlocks[tc] = del;
            }
            for (int64_t tc = 0; tc < cg->nComps; tc++) {
                if (perCompBlocks[tc] == NULL) continue;
                stList_appendAll(blocksToDelete, perCompBlocks[tc]);
                stList_destruct(perCompBlocks[tc]);
            }
            free(perCompBlocks);
        } else {
            stList *recoverableChains = getRecoverableChains(cactusGraph, startCactusNode, deadEndComponent, flower, recoverabilityFilter, threadSet, true);
            for (int64_t i = 0; i < stList_length(recoverableChains); i++) {
                stCactusEdgeEnd *chainEnd = stList_get(recoverableChains, i);
                if (getChainLength(chainEnd) <= maxRecoverableChainLength) {
                    addChainBlocksToBlocksToDelete(chainEnd, blocksToDelete);
                }
            }
            stList_destruct(recoverableChains);
        }
        double findTime = stCaf_now() - t;
        t = stCaf_now();
        int64_t numRecoverableBlocks = stList_length(blocksToDelete);
        st_logInfo("Destroying %" PRIi64 " recoverable blocks\n", numRecoverableBlocks);
        st_logInfo("The blocks covered %" PRIi64 " columns for a total of %" PRIi64 " aligned bases\n", numColumns(blocksToDelete), totalAlignedBases(blocksToDelete));

        /* Mark threads incident to deleted blocks so next iteration skips 100% untouched components! */
        if (cg != NULL && numRecoverableBlocks > 0 && maxNumIterations > 0 && nThreads > 0) {
            if (dirtyThreads == NULL) {
                dirtyThreads = st_calloc((size_t)nThreads, sizeof(uint8_t));
            } else {
                memset(dirtyThreads, 0, (size_t)nThreads);
            }
            for (int64_t bi = 0; bi < numRecoverableBlocks; bi++) {
                stPinchBlock *blk = stList_get(blocksToDelete, bi);
                stPinchBlockIt bit = stPinchBlock_getSegmentIterator(blk);
                stPinchSegment *seg;
                while ((seg = stPinchBlockIt_getNext(&bit)) != NULL) {
                    int64_t ti = stPinchThread_getIndex(stPinchSegment_getThread(seg));
                    if (ti >= 0 && ti < nThreads) {
                        dirtyThreads[ti] = 1;
                    }
                }
            }
        }

        stList_destruct(blocksToDelete);

        if (cg != NULL) {
            stCaf_destructComponentCactusGraphs(cg);
        } else {
            stCaf_destructCactusGraph(cactusGraph, threadSet);
        }
        st_logInfo("caf-timing: recoverable iter %" PRIi64 " graph %.3fs endset %.3fs find %.3fs delete %.3fs destroyed %" PRIi64 "\n",
                   iteration++, graphTime, endSetTime, findTime, stCaf_now() - t, numRecoverableBlocks);
        totalBlocksDestroyed += numRecoverableBlocks;

        if (numRecoverableBlocks == 0) {
            // We didn't delete anything this round; we can safely
            // stop since we haven't changed the graph at all.
            break;
        }
    }
    free(dirtyThreads);
    return totalBlocksDestroyed;
}

///////////////////////////////////////////////////////////////////////////
// Misc. functions
///////////////////////////////////////////////////////////////////////////

double stCaf_averageBlockDegree(stList *blocks) {
    if (stList_length(blocks) == 0) {
        return 0.0;
    }
    uint64_t total = 0;
    for (int64_t i = 0; i < stList_length(blocks); i++) {
        total += stPinchBlock_getDegree(stList_get(blocks, i));
    }
    return ((double) total) / stList_length(blocks);
}

uint64_t stCaf_totalAlignedBases(stList *blocks) {
    uint64_t ret = 0;
    for (int64_t i = 0; i < stList_length(blocks); i++) {
        stPinchBlock *block = stList_get(blocks, i);
        ret += stPinchBlock_getDegree(block) * stPinchBlock_getLength(block);
    }
    return ret;
}
