#include <stdlib.h>
#include <string.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "cactus.h"
#include "sonLib.h"

/*
 * A cap with its sort key pulled out once: the comparison below is run O(n log n) times per flower and
 * the cap accessors it replaced are not cheap, so the key is computed once per cap instead.
 */
typedef struct _capWithKey {
    Name sequenceName;
    int64_t coordinate;
    bool side;
    Cap *cap;
} CapWithKey;

static int addAdjacenciesPP(const void *a, const void *b) {
    const CapWithKey *cap1 = a, *cap2 = b;
    int64_t i = cactusMisc_nameCompare(cap1->sequenceName, cap2->sequenceName);
    if (i == 0) {
        int64_t j = cap1->coordinate;
        int64_t k = cap2->coordinate;
        i = j > k ? 1 : (j < k ? -1 : 0);
        if (i == 0) {
            assert(cap_getSegment(cap1->cap) == cap_getSegment(cap2->cap));
            j = cap1->side;
            k = cap2->side;
            assert((j && !k) || (!j && k));
            i = j ? -1 : 1;
        }
    }
    return i;
}

void stCaf_addAdjacenciesWithScratch(Flower *flower, void **scratchBuf, int64_t *scratchCap) {
    const int64_t capNumber = flower_getCapNumber(flower);
    assert(capNumber % 2 == 0);
    if (capNumber == 0) {
        return;
    }
    if (capNumber > *scratchCap) {
        int64_t newCap = *scratchCap < 64 ? 64 : *scratchCap;
        while (newCap < capNumber) newCap *= 2;
        *scratchBuf = st_realloc(*scratchBuf, (size_t)newCap * sizeof(CapWithKey));
        *scratchCap = newCap;
    }
    CapWithKey *caps = (CapWithKey *)(*scratchBuf);
    for (int64_t ci = 0; ci < capNumber; ci++) {
        Cap *cap = flower_getCapAt(flower, ci);
        if (!cap_getStrand(cap)) {
            cap = cap_getReverse(cap);
        }
        caps[ci].sequenceName = sequence_getName(cap_getSequence(cap));
        caps[ci].coordinate = cap_getCoordinate(cap);
        caps[ci].side = cap_getSide(cap);
        caps[ci].cap = cap;
    }
    //Sort the caps (the key is a total order over the caps of a flower, so the sort algorithm does not matter).
    //Most flowers are small nested ones with a few caps, where qsort's overhead dominated the sort.
    if (capNumber <= 32) {
        for (int64_t i = 1; i < capNumber; i++) {
            CapWithKey cap = caps[i];
            int64_t j = i;
            while (j > 0 && addAdjacenciesPP(&caps[j - 1], &cap) > 0) {
                caps[j] = caps[j - 1];
                j--;
            }
            caps[j] = cap;
        }
    } else {
        qsort(caps, (size_t)capNumber, sizeof(CapWithKey), addAdjacenciesPP);
    }
    //Now make the adjacencies.
    for (int64_t i = 1; i < capNumber; i += 2) {
        cap_makeAdjacent(caps[i - 1].cap, caps[i].cap);
    }
}

void stCaf_addAdjacencies(Flower *flower) {
    void *scratch = NULL;
    int64_t cap = 0;
    stCaf_addAdjacenciesWithScratch(flower, &scratch, &cap);
    free(scratch);
}

static inline int64_t capMergePathSplit(const CapWithKey *A, int64_t nA,
                                        const CapWithKey *B, int64_t nB,
                                        int64_t k) {
    int64_t lo = (k > nB) ? (k - nB) : 0;
    int64_t hi = (k < nA) ? k : nA;
    while (lo < hi) {
        int64_t mid = lo + ((hi - lo) >> 1);
        if (addAdjacenciesPP(&A[mid], &B[k - mid - 1]) <= 0) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static inline void capMergeSeqSlice(const CapWithKey *A, int64_t i0, int64_t i1,
                                    const CapWithKey *B, int64_t j0, int64_t j1,
                                    CapWithKey *dst) {
    int64_t i = i0, j = j0, out = 0;
    while (i < i1 && j < j1) {
        if (addAdjacenciesPP(&A[i], &B[j]) <= 0) {
            dst[out++] = A[i++];
        } else {
            dst[out++] = B[j++];
        }
    }
    if (i < i1) {
        memcpy(&dst[out], &A[i], (size_t)(i1 - i) * sizeof(CapWithKey));
    } else if (j < j1) {
        memcpy(&dst[out], &B[j], (size_t)(j1 - j) * sizeof(CapWithKey));
    }
}

void stCaf_addAdjacenciesParallel(Flower *flower) {
#if !defined(_OPENMP)
    stCaf_addAdjacencies(flower);
#else
    const int64_t capNumber = flower_getCapNumber(flower);
    assert(capNumber % 2 == 0);
    if (capNumber == 0) {
        return;
    }
    const int maxThreads = omp_get_max_threads();
    int64_t minParCaps = 16384;
    const char *htEnv = getenv("RC_CAF_HEAVY_THRESH");
    if (htEnv != NULL) {
        int64_t ht = atoll(htEnv);
        if (ht > 0 && ht * 2 < minParCaps) minParCaps = ht * 2;
    }
    if (capNumber < minParCaps || maxThreads <= 1 || omp_in_parallel()) {
        stCaf_addAdjacencies(flower);
        return;
    }
    int64_t minChunkItems = minParCaps < 4096 ? (minParCaps > 4 ? minParCaps / 4 : 1) : 4096;

    CapWithKey *bufA = st_malloc((size_t)capNumber * sizeof(CapWithKey));
    CapWithKey *bufB = st_malloc((size_t)capNumber * sizeof(CapWithKey));

    #pragma omp parallel for schedule(static)
    for (int64_t ci = 0; ci < capNumber; ci++) {
        Cap *cap = flower_getCapAt(flower, ci);
        if (!cap_getStrand(cap)) {
            cap = cap_getReverse(cap);
        }
        cap_clearAdjacencySlot(cap);
        bufA[ci].sequenceName = sequence_getName(cap_getSequence(cap));
        bufA[ci].coordinate = cap_getCoordinate(cap);
        bufA[ci].side = cap_getSide(cap);
        bufA[ci].cap = cap;
    }

    int64_t numChunks = 1;
    while (numChunks < (int64_t)maxThreads && (capNumber / (numChunks * 2)) >= minChunkItems) {
        numChunks *= 2;
    }
    int64_t *bounds = st_malloc((size_t)(numChunks + 1) * sizeof(int64_t));
    for (int64_t c = 0; c <= numChunks; c++) {
        bounds[c] = (int64_t)((__int128)c * (__int128)capNumber / (__int128)numChunks);
    }

    #pragma omp parallel for schedule(dynamic, 1)
    for (int64_t c = 0; c < numChunks; c++) {
        int64_t s = bounds[c], e = bounds[c + 1];
        if (e - s > 1) {
            qsort(&bufA[s], (size_t)(e - s), sizeof(CapWithKey), addAdjacenciesPP);
        }
    }

    CapWithKey *src = bufA;
    CapWithKey *dst = bufB;
    for (int64_t step = 1; step < numChunks; step *= 2) {
        const int64_t numPairs = numChunks / (2 * step);
        const int64_t slicesPerPair = ((int64_t)maxThreads * 2 + numPairs - 1) / numPairs;
        const int64_t totalTasks = numPairs * slicesPerPair;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int64_t task = 0; task < totalTasks; task++) {
            const int64_t p = task / slicesPerPair;
            const int64_t sl = task % slicesPerPair;
            const int64_t c0 = p * 2 * step;
            const int64_t sA = bounds[c0];
            const int64_t eA = bounds[c0 + step];
            const int64_t eB = bounds[c0 + 2 * step];
            const int64_t nA = eA - sA;
            const int64_t nB = eB - eA;
            const int64_t tot = nA + nB;
            const int64_t k0 = (int64_t)((__int128)sl * (__int128)tot / (__int128)slicesPerPair);
            const int64_t k1 = (int64_t)((__int128)(sl + 1) * (__int128)tot / (__int128)slicesPerPair);
            if (k1 <= k0) continue;
            const int64_t i0 = capMergePathSplit(&src[sA], nA, &src[eA], nB, k0);
            const int64_t i1 = capMergePathSplit(&src[sA], nA, &src[eA], nB, k1);
            capMergeSeqSlice(&src[sA], i0, i1, &src[eA], k0 - i0, k1 - i1, &dst[sA + k0]);
        }

        CapWithKey *tmp = src;
        src = dst;
        dst = tmp;
    }
    free(bounds);
    free(dst);

    const int64_t numAdjPairs = capNumber / 2;
    #pragma omp parallel for schedule(static)
    for (int64_t p = 0; p < numAdjPairs; p++) {
        cap_linkAdjacentAssumedClear(src[2 * p].cap, src[2 * p + 1].cap);
    }
    free(src);
#endif
}
