#include <stdlib.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "sonLib.h"
#include "cactus.h"
#include "stPinchGraphs.h"
#include "stPinchIterator.h"
#include "stCactusGraphs.h"
#include "stCaf.h"
#include "rc_paf_mem.h"

///////////////////////////////////////////////////////////////////////////
// Code to safely join all the trivial boundaries in the pinch graph, while
// respecting end blocks.
///////////////////////////////////////////////////////////////////////////

static int64_t ufFindCompress(int64_t *parent, int64_t x) {
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static void ensureEndsDistinctForThread(stPinchThread *thread) {
    int64_t start = stPinchThread_getStart(thread), length = stPinchThread_getLength(thread);
    assert(length > 1);
    stPinchSegment_split(stPinchThread_getFirst(thread), start); //the first segment holds the first base
    stPinchSegment *last = stPinchThread_getLast(thread);
    //the second to last base is in the last segment unless that is the last base alone
    stPinchSegment *segment = stPinchSegment_getStart(last) <= start + length - 2 ? last : stPinchSegment_get5Prime(last);
    assert(segment != NULL && stPinchSegment_getStart(segment) <= start + length - 2);
    stPinchSegment_split(segment, start + length - 2);
}

void stCaf_ensureEndsAreDistinct(stPinchThreadSet *threadSet) {
    /*
     * Ensures the blocks at the ends of threads are distinct, by splitting off the first and last base
     * of every thread. The two segments are reached from the thread's ends rather than through the
     * coordinate index, which is stale after a boundary join and would be rebuilt by a walk over the
     * whole thread.
     */
    const int64_t nThreads = stPinchThreadSet_getSize(threadSet);
#if defined(_OPENMP)
    if (nThreads >= 64 && !omp_in_parallel() && omp_get_max_threads() > 1) {
        stPinchThread **allThreads = st_malloc((size_t)nThreads * sizeof(stPinchThread *));
        uint8_t *hasBlock = st_calloc((size_t)nThreads, sizeof(uint8_t));
        stPinchThreadSetIt threadIt = stPinchThreadSet_getIt(threadSet);
        for (int64_t ti = 0; ti < nThreads; ti++) {
            allThreads[ti] = stPinchThreadSetIt_getNext(&threadIt);
        }
        // Any thread whose first AND last segments are block-less mutates ONLY its own segment list.
        #pragma omp parallel for schedule(static)
        for (int64_t ti = 0; ti < nThreads; ti++) {
            stPinchThread *th = allThreads[ti];
            if (stPinchSegment_getBlock(stPinchThread_getFirst(th)) == NULL &&
                stPinchSegment_getBlock(stPinchThread_getLast(th)) == NULL) {
                ensureEndsDistinctForThread(th);
            } else {
                hasBlock[ti] = 1;
            }
        }
        for (int64_t ti = 0; ti < nThreads; ti++) {
            if (hasBlock[ti]) {
                ensureEndsDistinctForThread(allThreads[ti]);
            }
        }
        free(hasBlock);
        free(allThreads);
        return;
    }
#endif
    stPinchThread *thread;
    stPinchThreadSetIt threadIt = stPinchThreadSet_getIt(threadSet);
    while ((thread = stPinchThreadSetIt_getNext(&threadIt)) != NULL) {
        ensureEndsDistinctForThread(thread);
    }
}

void stCaf_joinTrivialBoundaries(stPinchThreadSet *threadSet) {
    stPinchThreadSet_joinTrivialBoundaries(threadSet);
    stCaf_ensureEndsAreDistinct(threadSet);
}

///////////////////////////////////////////////////////////////////////////
// Basic annealing function
///////////////////////////////////////////////////////////////////////////

/*
 * The pinches of one alignment all name the same two threads, so the thread found for the previous
 * pinch is kept and reused while the name is unchanged, which spares the two hash lookups per pinch.
 */
static stPinchThread *getThreadCached(stPinchThreadSet *threadSet, int64_t name, int64_t *cachedName, stPinchThread **cachedThread) {
    if (*cachedThread == NULL || *cachedName != name) {
        *cachedThread = stPinchThreadSet_getThread(threadSet, name);
        *cachedName = name;
    }
    return *cachedThread;
}

static bool filterIsComponentLocal(bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *)) {
    return filterFn == NULL ||
           filterFn == stCaf_filterByMultipleSequences ||
           filterFn == stCaf_filterByOutgroup;
}

static void applyRecPinches(const RcPafRec *rec,
                            const RcPinchRun *runs,
                            stPinchThread *t1,
                            stPinchThread *t2,
                            int64_t trim,
                            bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *),
                            Flower *flower) {
    const bool strand = rec->sameStrand != 0;
    const uint32_t rc = rec->runCount;
    const RcPinchRun *recRuns = runs + rec->runOffset;
    if (filterFn != NULL) {
        for (uint32_t u = 0; u < rc; u++) {
            int64_t s1 = rec->qstart + (int64_t)recRuns[u].dx;
            int64_t s2 = rec->tstart + (int64_t)recRuns[u].dy;
            int64_t len = (int64_t)recRuns[u].len;
            if (trim > 0) {
                s1 += trim;
                s2 += trim;
                len -= 2 * trim;
                if (len <= 0) continue;
            }
            stPinchThread_filterPinch(t1, t2, s1, s2, len, strand,
                                      (bool(*)(stPinchSegment *, stPinchSegment *, void *))filterFn, flower);
        }
    } else {
        for (uint32_t u = 0; u < rc; u++) {
            int64_t s1 = rec->qstart + (int64_t)recRuns[u].dx;
            int64_t s2 = rec->tstart + (int64_t)recRuns[u].dy;
            int64_t len = (int64_t)recRuns[u].len;
            if (trim > 0) {
                s1 += trim;
                s2 += trim;
                len -= 2 * trim;
                if (len <= 0) continue;
            }
            stPinchThread_pinch(t1, t2, s1, s2, len, strand);
        }
    }
}

void stCaf_anneal2(stPinchThreadSet *threadSet, stPinch *(*pinchIterator)(void *, stPinch *), void *extraArg) {
    stPinch *pinch, pinchToFillOut;
    int64_t name1 = 0, name2 = 0;
    stPinchThread *thread1 = NULL, *thread2 = NULL;
    while ((pinch = pinchIterator(extraArg, &pinchToFillOut)) != NULL) {
        thread1 = getThreadCached(threadSet, pinch->name1, &name1, &thread1);
        thread2 = getThreadCached(threadSet, pinch->name2, &name2, &thread2);
        assert(thread1 != NULL && thread2 != NULL);
        stPinchThread_pinch(thread1, thread2, pinch->start1, pinch->start2, pinch->length, pinch->strand);
    }
}

static void stCaf_annealWithFilter2(stPinchThreadSet *threadSet, stPinch *(*pinchIterator)(void *, stPinch *), void *extraArg,
                                    bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *), Flower *flower) {
    stPinch *pinch, pinchToFillOut;
    int64_t name1 = 0, name2 = 0;
    stPinchThread *thread1 = NULL, *thread2 = NULL;
    while ((pinch = pinchIterator(extraArg, &pinchToFillOut)) != NULL) {
        thread1 = getThreadCached(threadSet, pinch->name1, &name1, &thread1);
        thread2 = getThreadCached(threadSet, pinch->name2, &name2, &thread2);
        assert(thread1 != NULL && thread2 != NULL);
        stPinchThread_filterPinch(thread1, thread2, pinch->start1, pinch->start2, pinch->length, pinch->strand,
                                  (bool(*)(stPinchSegment *, stPinchSegment *, void *))filterFn, flower);
    }
}

void stCaf_anneal(stPinchThreadSet *threadSet, stPinchIterator *pinchIterator,
                  bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *), Flower *flower) {
    stPinchIterator_reset(pinchIterator);
#if defined(_OPENMP)
    const RcPafDataset *ds = NULL;
    const int64_t *order = NULL;
    int64_t trim = 0;
    const int64_t nThreads = stPinchThreadSet_getSize(threadSet);
    if (rcPinchIterator_getDataset(pinchIterator, &ds, &order, &trim) &&
        ds->numRecs >= 64 && nThreads >= 2 && !omp_in_parallel() && omp_get_max_threads() > 1 &&
        filterIsComponentLocal(filterFn)) {
        const int64_t numRecs = ds->numRecs;
        stPinchThread **t1Arr = st_malloc((size_t)numRecs * sizeof(stPinchThread *));
        stPinchThread **t2Arr = st_malloc((size_t)numRecs * sizeof(stPinchThread *));
        #pragma omp parallel for schedule(static) if(numRecs >= 4096)
        for (int64_t i = 0; i < numRecs; i++) {
            int64_t rIdx = order != NULL ? order[i] : i;
            t1Arr[i] = stPinchThreadSet_getThread(threadSet, ds->recs[rIdx].name1);
            t2Arr[i] = stPinchThreadSet_getThread(threadSet, ds->recs[rIdx].name2);
        }
        const int64_t *existingParent = stPinchThreadSet_getThreadComponentParent(threadSet);
        int64_t *uf = st_malloc((size_t)nThreads * sizeof(int64_t));
        for (int64_t ti = 0; ti < nThreads; ti++) uf[ti] = existingParent[ti];
        for (int64_t i = 0; i < numRecs; i++) {
            int64_t rIdx = order != NULL ? order[i] : i;
            if (ds->recs[rIdx].runCount == 0 || t1Arr[i] == NULL || t2Arr[i] == NULL) continue;
            int64_t r1 = ufFindCompress(uf, stPinchThread_getIndex(t1Arr[i]));
            int64_t r2 = ufFindCompress(uf, stPinchThread_getIndex(t2Arr[i]));
            if (r1 != r2) uf[r2] = r1;
        }
        int64_t *rootToComp = st_malloc((size_t)nThreads * sizeof(int64_t));
        for (int64_t i = 0; i < nThreads; i++) rootToComp[i] = -1;
        int64_t nComps = 0;
        int64_t *recComp = st_malloc((size_t)numRecs * sizeof(int64_t));
        int64_t *compCounts = st_calloc((size_t)nThreads, sizeof(int64_t));
        for (int64_t i = 0; i < numRecs; i++) {
            assert(t1Arr[i] != NULL && t2Arr[i] != NULL);
            int64_t r = ufFindCompress(uf, stPinchThread_getIndex(t1Arr[i]));
            if (rootToComp[r] < 0) rootToComp[r] = nComps++;
            int64_t c = rootToComp[r];
            recComp[i] = c;
            compCounts[c]++;
        }
        if (nComps >= 2) {
            int64_t *compOffsets = st_malloc((size_t)(nComps + 1) * sizeof(int64_t));
            int64_t pos = 0;
            for (int64_t c = 0; c < nComps; c++) {
                compOffsets[c] = pos;
                pos += compCounts[c];
                compCounts[c] = compOffsets[c];
            }
            compOffsets[nComps] = pos;
            int64_t *compItems = st_malloc((size_t)numRecs * sizeof(int64_t));
            for (int64_t i = 0; i < numRecs; i++) {
                compItems[compCounts[recComp[i]]++] = i;
            }
            stPinchThreadSet_setSuppressGlobalInvalidation(threadSet, 1);
            #pragma omp parallel for schedule(dynamic, 1)
            for (int64_t c = 0; c < nComps; c++) {
                for (int64_t k = compOffsets[c]; k < compOffsets[c + 1]; k++) {
                    int64_t i = compItems[k];
                    int64_t rIdx = order != NULL ? order[i] : i;
                    applyRecPinches(&ds->recs[rIdx], ds->runs, t1Arr[i], t2Arr[i], trim, filterFn, flower);
                }
            }
            stPinchThreadSet_setSuppressGlobalInvalidation(threadSet, 0);
            free(compOffsets);
            free(compItems);
        } else {
            for (int64_t i = 0; i < numRecs; i++) {
                int64_t rIdx = order != NULL ? order[i] : i;
                applyRecPinches(&ds->recs[rIdx], ds->runs, t1Arr[i], t2Arr[i], trim, filterFn, flower);
            }
        }
        free(t1Arr);
        free(t2Arr);
        free(uf);
        free(rootToComp);
        free(recComp);
        free(compCounts);
        stCaf_joinTrivialBoundaries(threadSet);
        return;
    }
#endif
    if(filterFn != NULL) {
        stCaf_annealWithFilter2(threadSet, (stPinch *(*)(void *, stPinch *)) stPinchIterator_getNext, pinchIterator, filterFn, flower);
    }
    else {
        stCaf_anneal2(threadSet, (stPinch *(*)(void *, stPinch *)) stPinchIterator_getNext, pinchIterator);
    }
    stCaf_joinTrivialBoundaries(threadSet);
}

///////////////////////////////////////////////////////////////////////////
// Annealing function that ignores homologies between bases not in the same adjacency component.
///////////////////////////////////////////////////////////////////////////

static int64_t getIntersectionLengthFlat(int64_t start1, int64_t start2,
        const stPinchFlatInterval *pinchInterval1,
        const stPinchFlatInterval *pinchInterval2) {
    int64_t length1 = pinchInterval1->length + pinchInterval1->start - start1;
    int64_t length2 = pinchInterval2->length + pinchInterval2->start - start2;
    assert(length1 > 0 && length2 > 0);
    return length1 > length2 ? length2 : length1;
}

static int64_t getIntersectionLengthReverseFlat(int64_t start1, int64_t end2,
        const stPinchFlatInterval *pinchInterval1,
        const stPinchFlatInterval *pinchInterval2) {
    int64_t length1 = pinchInterval1->length + pinchInterval1->start - start1;
    int64_t length2 = end2 - pinchInterval2->start + 1;
    assert(length1 > 0 && length2 > 0);
    return length1 > length2 ? length2 : length1;
}

static inline const stPinchFlatInterval *updateFlatInterval(int64_t start,
        const stPinchFlatInterval *iv,
        const stPinchFlatIntervals *intervals,
        int64_t threadIndex) {
    return start < iv->start + iv->length ? iv : stPinchFlatIntervals_getInterval(intervals, threadIndex, start);
}

static inline const stPinchFlatInterval *updateFlatIntervalReverse(int64_t end,
        const stPinchFlatInterval *iv,
        const stPinchFlatIntervals *intervals,
        int64_t threadIndex) {
    return end >= iv->start ? iv : stPinchFlatIntervals_getInterval(intervals, threadIndex, end);
}

static int64_t min64(int64_t i, int64_t j) {
    return i < j ? i : j;
}

static void alignSameComponentsFlat(stPinchThread *thread1, stPinchThread *thread2,
        int64_t start1, int64_t start2, int64_t pinchLen, bool strand,
        const stPinchFlatIntervals *intervals,
        bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *), Flower *flower) {
    int64_t ti1 = stPinchThread_getIndex(thread1);
    int64_t ti2 = stPinchThread_getIndex(thread2);
    const stPinchFlatInterval *iv1 = stPinchFlatIntervals_getInterval(intervals, ti1, start1);
    int64_t offset = 0;
    if (strand) {
        const stPinchFlatInterval *iv2 = stPinchFlatIntervals_getInterval(intervals, ti2, start2);
        while (offset < pinchLen) {
            assert(iv1 != NULL && iv2 != NULL);
            int64_t length = min64(getIntersectionLengthFlat(start1 + offset, start2 + offset, iv1, iv2), pinchLen - offset);
            if (iv1->label == iv2->label) {
                if (filterFn != NULL) {
                    stPinchThread_filterPinch(thread1, thread2, start1 + offset, start2 + offset, length, 1,
                                              (bool(*)(stPinchSegment *, stPinchSegment *, void *))filterFn, flower);
                } else {
                    stPinchThread_pinch(thread1, thread2, start1 + offset, start2 + offset, length, 1);
                }
            }
            offset += length;
            if (offset < pinchLen) {
                iv1 = updateFlatInterval(start1 + offset, iv1, intervals, ti1);
                iv2 = updateFlatInterval(start2 + offset, iv2, intervals, ti2);
            }
        }
    } else {
        int64_t end2 = start2 + pinchLen - 1;
        const stPinchFlatInterval *iv2 = stPinchFlatIntervals_getInterval(intervals, ti2, end2);
        while (offset < pinchLen) {
            assert(iv1 != NULL && iv2 != NULL);
            int64_t length = min64(getIntersectionLengthReverseFlat(start1 + offset, end2 - offset, iv1, iv2), pinchLen - offset);
            if (iv1->label == iv2->label) {
                if (filterFn != NULL) {
                    stPinchThread_filterPinch(thread1, thread2, start1 + offset, end2 - offset - length + 1, length, 0,
                                              (bool(*)(stPinchSegment *, stPinchSegment *, void *))filterFn, flower);
                } else {
                    stPinchThread_pinch(thread1, thread2, start1 + offset, end2 - offset - length + 1, length, 0);
                }
            }
            offset += length;
            if (offset < pinchLen) {
                iv1 = updateFlatInterval(start1 + offset, iv1, intervals, ti1);
                iv2 = updateFlatIntervalReverse(end2 - offset, iv2, intervals, ti2);
            }
        }
    }
}

static stPinchFlatIntervals *getFlatAdjacencyComponentIntervals(stPinchThreadSet *threadSet) {
    stPinchThreadSet_attachEnds(threadSet);
    (void)stPinchThreadSet_getFlatAdjacencyComponents(threadSet);
    stPinchFlatIntervals *intervals = stPinchThreadSet_constructFlatLabelIntervals(threadSet);
    // Labels are stPinchComponent pointers; we only ever compare them by address, never dereference them.
    stPinchThreadSet_detachEnds(threadSet);
    return intervals;
}

void stCaf_annealBetweenAdjacencyComponents2(stPinchThreadSet *threadSet, stPinch *(*pinchIterator)(void *, stPinch *),
        void *extraArg, bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *), Flower *flower) {
    stPinchFlatIntervals *intervals = getFlatAdjacencyComponentIntervals(threadSet);
    stPinch *pinch, pinchToFillOut;
    int64_t name1 = 0, name2 = 0;
    stPinchThread *thread1 = NULL, *thread2 = NULL;
    while ((pinch = pinchIterator(extraArg, &pinchToFillOut)) != NULL) {
        thread1 = getThreadCached(threadSet, pinch->name1, &name1, &thread1);
        thread2 = getThreadCached(threadSet, pinch->name2, &name2, &thread2);
        assert(thread1 != NULL && thread2 != NULL);
        alignSameComponentsFlat(thread1, thread2, pinch->start1, pinch->start2, pinch->length, pinch->strand,
                                intervals, filterFn, flower);
    }
    stPinchFlatIntervals_destruct(intervals);
}

void stCaf_annealBetweenAdjacencyComponents(stPinchThreadSet *threadSet, stPinchIterator *pinchIterator,
                                            bool (*filterFn)(stPinchSegment *, stPinchSegment *, Flower *), Flower *flower) {
    stPinchIterator_reset(pinchIterator);
#if defined(_OPENMP)
    const RcPafDataset *ds = NULL;
    const int64_t *order = NULL;
    int64_t trim = 0;
    const int64_t nThreads = stPinchThreadSet_getSize(threadSet);
    if (rcPinchIterator_getDataset(pinchIterator, &ds, &order, &trim) &&
        ds->numRecs >= 64 && nThreads >= 2 && !omp_in_parallel() && omp_get_max_threads() > 1 &&
        filterIsComponentLocal(filterFn)) {
        stPinchFlatIntervals *intervals = getFlatAdjacencyComponentIntervals(threadSet);
        const int64_t numRecs = ds->numRecs;
        stPinchThread **t1Arr = st_malloc((size_t)numRecs * sizeof(stPinchThread *));
        stPinchThread **t2Arr = st_malloc((size_t)numRecs * sizeof(stPinchThread *));
        #pragma omp parallel for schedule(static) if(numRecs >= 4096)
        for (int64_t i = 0; i < numRecs; i++) {
            int64_t rIdx = order != NULL ? order[i] : i;
            t1Arr[i] = stPinchThreadSet_getThread(threadSet, ds->recs[rIdx].name1);
            t2Arr[i] = stPinchThreadSet_getThread(threadSet, ds->recs[rIdx].name2);
        }
        const int64_t *existingParent = stPinchThreadSet_getThreadComponentParent(threadSet);
        int64_t *uf = st_malloc((size_t)nThreads * sizeof(int64_t));
        for (int64_t ti = 0; ti < nThreads; ti++) uf[ti] = existingParent[ti];
        for (int64_t i = 0; i < numRecs; i++) {
            int64_t rIdx = order != NULL ? order[i] : i;
            if (ds->recs[rIdx].runCount == 0 || t1Arr[i] == NULL || t2Arr[i] == NULL) continue;
            int64_t r1 = ufFindCompress(uf, stPinchThread_getIndex(t1Arr[i]));
            int64_t r2 = ufFindCompress(uf, stPinchThread_getIndex(t2Arr[i]));
            if (r1 != r2) uf[r2] = r1;
        }
        int64_t *rootToComp = st_malloc((size_t)nThreads * sizeof(int64_t));
        for (int64_t i = 0; i < nThreads; i++) rootToComp[i] = -1;
        int64_t nComps = 0;
        int64_t *recComp = st_malloc((size_t)numRecs * sizeof(int64_t));
        int64_t *compCounts = st_calloc((size_t)nThreads, sizeof(int64_t));
        for (int64_t i = 0; i < numRecs; i++) {
            assert(t1Arr[i] != NULL && t2Arr[i] != NULL);
            int64_t r = ufFindCompress(uf, stPinchThread_getIndex(t1Arr[i]));
            if (rootToComp[r] < 0) rootToComp[r] = nComps++;
            int64_t c = rootToComp[r];
            recComp[i] = c;
            compCounts[c]++;
        }
        if (nComps >= 2) {
            int64_t *compOffsets = st_malloc((size_t)(nComps + 1) * sizeof(int64_t));
            int64_t pos = 0;
            for (int64_t c = 0; c < nComps; c++) {
                compOffsets[c] = pos;
                pos += compCounts[c];
                compCounts[c] = compOffsets[c];
            }
            compOffsets[nComps] = pos;
            int64_t *compItems = st_malloc((size_t)numRecs * sizeof(int64_t));
            for (int64_t i = 0; i < numRecs; i++) {
                compItems[compCounts[recComp[i]]++] = i;
            }
            stPinchThreadSet_setSuppressGlobalInvalidation(threadSet, 1);
            #pragma omp parallel for schedule(dynamic, 1)
            for (int64_t c = 0; c < nComps; c++) {
                for (int64_t k = compOffsets[c]; k < compOffsets[c + 1]; k++) {
                    int64_t i = compItems[k];
                    int64_t rIdx = order != NULL ? order[i] : i;
                    const RcPafRec *rec = &ds->recs[rIdx];
                    const RcPinchRun *recRuns = ds->runs + rec->runOffset;
                    const uint32_t rc = rec->runCount;
                    const bool strand = rec->sameStrand != 0;
                    for (uint32_t u = 0; u < rc; u++) {
                        int64_t s1 = rec->qstart + (int64_t)recRuns[u].dx;
                        int64_t s2 = rec->tstart + (int64_t)recRuns[u].dy;
                        int64_t len = (int64_t)recRuns[u].len;
                        if (trim > 0) {
                            s1 += trim;
                            s2 += trim;
                            len -= 2 * trim;
                            if (len <= 0) continue;
                        }
                        alignSameComponentsFlat(t1Arr[i], t2Arr[i], s1, s2, len, strand, intervals, filterFn, flower);
                    }
                }
            }
            stPinchThreadSet_setSuppressGlobalInvalidation(threadSet, 0);
            free(compOffsets);
            free(compItems);
        } else {
            for (int64_t i = 0; i < numRecs; i++) {
                int64_t rIdx = order != NULL ? order[i] : i;
                const RcPafRec *rec = &ds->recs[rIdx];
                const RcPinchRun *recRuns = ds->runs + rec->runOffset;
                const uint32_t rc = rec->runCount;
                const bool strand = rec->sameStrand != 0;
                for (uint32_t u = 0; u < rc; u++) {
                    int64_t s1 = rec->qstart + (int64_t)recRuns[u].dx;
                    int64_t s2 = rec->tstart + (int64_t)recRuns[u].dy;
                    int64_t len = (int64_t)recRuns[u].len;
                    if (trim > 0) {
                        s1 += trim;
                        s2 += trim;
                        len -= 2 * trim;
                        if (len <= 0) continue;
                    }
                    alignSameComponentsFlat(t1Arr[i], t2Arr[i], s1, s2, len, strand, intervals, filterFn, flower);
                }
            }
        }
        free(t1Arr);
        free(t2Arr);
        free(uf);
        free(rootToComp);
        free(recComp);
        free(compCounts);
        stPinchFlatIntervals_destruct(intervals);
        stCaf_joinTrivialBoundaries(threadSet);
        return;
    }
#endif
    stCaf_annealBetweenAdjacencyComponents2(threadSet, (stPinch *(*)(void *, stPinch *)) stPinchIterator_getNext, pinchIterator, filterFn, flower);
    stCaf_joinTrivialBoundaries(threadSet);
}
