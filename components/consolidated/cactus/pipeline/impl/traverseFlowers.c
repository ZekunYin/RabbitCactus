#include "traverseFlowers.h"
#if defined(_OPENMP)
#include <omp.h>
#endif

void extendFlowers(Flower *flower, stList *extendedFlowers, int64_t minFlowerSize) {
    Flower_GroupIterator *groupIterator = flower_getGroupIterator(flower);
    Group *group;
    assert(flower_builtBlocks(
            flower)); //This recursion depends on the block structure having been properly defined for all nodes.
    while ((group = flower_getNextGroup(groupIterator)) != NULL) {
        if (group_isLeaf(group)) { // Has no nested flower
            int64_t size = group_getTotalBaseLength(group);
            assert(size >= 0);
            if (size >= minFlowerSize) {
                Flower *nestedFlower = group_makeNestedFlower(group);
                stList_append(extendedFlowers, nestedFlower);
            }
        }
        else { // Recursively search for more nested flowers to exnted
            Flower *nestedFlower = group_getNestedFlower(group);
            assert(nestedFlower != NULL);
            extendFlowers(nestedFlower, extendedFlowers, minFlowerSize);
        }
    }
    flower_destructGroupIterator(groupIterator);
}

static void collectLeafGroups(Flower *flower, stList *leafGroups) {
    assert(flower_builtBlocks(flower));
    Flower_GroupIterator *groupIterator = flower_getGroupIterator(flower);
    Group *group;
    while ((group = flower_getNextGroup(groupIterator)) != NULL) {
        if (group_isLeaf(group)) {
            stList_append(leafGroups, group);
        } else {
            Flower *nestedFlower = group_getNestedFlower(group);
            assert(nestedFlower != NULL);
            collectLeafGroups(nestedFlower, leafGroups);
        }
    }
    flower_destructGroupIterator(groupIterator);
}

typedef struct {
    Flower *flower;
    int64_t length;
    Name name;
} FlowerLenEntry;

static int cmpFlowerLenDesc(const void *a, const void *b) {
    const FlowerLenEntry *fa = (const FlowerLenEntry *)a;
    const FlowerLenEntry *fb = (const FlowerLenEntry *)b;
    if (fa->length != fb->length) {
        return (fa->length < fb->length) ? 1 : -1;
    }
    return cactusMisc_nameCompare(fa->name, fb->name);
}

stList *extendFlowersAndSortParallel(Flower *flower, int64_t minFlowerSize) {
    stList *leafGroups = stList_construct();
    collectLeafGroups(flower, leafGroups);
    int64_t n = stList_length(leafGroups);
    if (n == 0) {
        stList_destruct(leafGroups);
        return stList_construct();
    }

    int64_t *sizes = st_malloc((size_t)n * sizeof(int64_t));
    int32_t *idCosts = st_malloc((size_t)n * sizeof(int32_t));

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (int64_t i = 0; i < n; i++) {
        Group *group = stList_get(leafGroups, i);
        int64_t sz = group_getTotalBaseLength(group);
        sizes[i] = sz;
        if (sz >= minFlowerSize) {
            /* group_makeNestedFlower allocates 1 ID for nestedGroup + 1 ID for chain iff nonFreeEnds == 2 */
            Group_EndIterator *endIt = group_getEndIterator(group);
            End *end;
            int64_t nonFree = 0;
            while ((end = group_getNextEnd(endIt)) != NULL) {
                if (end_isBlockEnd(end) || end_isAttached(end)) {
                    nonFree++;
                }
            }
            group_destructEndIterator(endIt);
            idCosts[i] = (nonFree == 2) ? 2 : 1;
        } else {
            idCosts[i] = 0;
        }
    }

    int64_t *idOffsets = st_malloc((size_t)n * sizeof(int64_t));
    int64_t *outIdx = st_malloc((size_t)n * sizeof(int64_t));
    int64_t totalIds = 0;
    int64_t numOut = 0;
    for (int64_t i = 0; i < n; i++) {
        if (sizes[i] >= minFlowerSize) {
            idOffsets[i] = totalIds;
            totalIds += idCosts[i];
            outIdx[i] = numOut++;
        } else {
            idOffsets[i] = -1;
            outIdx[i] = -1;
        }
    }

    CactusDisk *cactusDisk = flower_getCactusDisk(flower);
    Name nameBase = cactusDisk_reserveNames(cactusDisk, totalIds);
    FlowerLenEntry *entries = st_malloc((size_t)(numOut > 0 ? numOut : 1) * sizeof(FlowerLenEntry));

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (int64_t i = 0; i < n; i++) {
        if (outIdx[i] >= 0) {
            Group *group = stList_get(leafGroups, i);
            cactusDisk_pushNameInterval(cactusDisk, nameBase + idOffsets[i], idCosts[i]);
            Flower *nestedFlower = group_makeNestedFlower(group);
            cactusDisk_popNameInterval(cactusDisk);
            int64_t k = outIdx[i];
            entries[k].flower = nestedFlower;
            entries[k].length = sizes[i];
            entries[k].name = flower_getName(nestedFlower);
        }
    }

    free(sizes);
    free(idCosts);
    free(idOffsets);
    free(outIdx);
    stList_destruct(leafGroups);

    if (numOut > 1) {
        qsort(entries, (size_t)numOut, sizeof(FlowerLenEntry), cmpFlowerLenDesc);
    }

    stList *extendedFlowers = stList_construct2(numOut);
    for (int64_t k = 0; k < numOut; k++) {
        stList_set(extendedFlowers, k, entries[k].flower);
    }
    free(entries);
    return extendedFlowers;
}

/*
 * Get all the child flowers of a given flower.
 */
void getChildFlowers(Flower *flower, stList *children) {
    if (!flower_isLeaf(flower)) {
        assert(flower_builtBlocks(
                flower)); //This recursion depends on the block structure having been properly defined for all nodes.
        Flower_GroupIterator *groupIterator = flower_getGroupIterator(flower);
        Group *group;
        while ((group = flower_getNextGroup(groupIterator)) != NULL) {
            if (!group_isLeaf(group)) {
                Flower *nestedFlower = group_getNestedFlower(group);
                assert(nestedFlower != NULL);
                stList_append(children, nestedFlower);
            }
        }
        flower_destructGroupIterator(groupIterator);
    }
}

stList *getFlowerHierarchyInLayers(Flower *rootFlower) {
    stList *flowers = stList_construct();
    stList_append(flowers, rootFlower);
    stList *flowerLayers = stList_construct3(0, (void (*)(void *)) stList_destruct);
    while (stList_length(flowers) > 0) {
        int64_t n = stList_length(flowers);
        stList *childFlowers = stList_construct();
#if defined(_OPENMP)
        if (n >= 512 && !omp_in_parallel()) {
            int nT = omp_get_max_threads();
            if (nT < 1) nT = 1;
            if ((int64_t)nT > n / 256) nT = (int)(n / 256);
            if (nT < 1) nT = 1;
            stList **subLists = st_calloc((size_t)nT, sizeof(stList *));
            #pragma omp parallel num_threads(nT)
            {
                int tid = omp_get_thread_num();
                int64_t beg = (n * tid) / nT;
                int64_t end = (n * (tid + 1)) / nT;
                stList *loc = stList_construct();
                for (int64_t i = beg; i < end; i++) {
                    getChildFlowers(stList_get(flowers, i), loc);
                }
                subLists[tid] = loc;
            }
            for (int t = 0; t < nT; t++) {
                stList *loc = subLists[t];
                int64_t ln = stList_length(loc);
                for (int64_t k = 0; k < ln; k++) {
                    stList_append(childFlowers, stList_get(loc, k));
                }
                stList_destruct(loc);
            }
            free(subLists);
        } else
#endif
        {
            for (int64_t i = 0; i < n; i++) {
                getChildFlowers(stList_get(flowers, i), childFlowers);
            }
        }
        stList_append(flowerLayers, flowers);
        flowers = childFlowers;
    }
    stList_destruct(flowers);
    return flowerLayers;
}

static void mergeFlowerLenRuns(const FlowerLenEntry *src, FlowerLenEntry *dst,
                               size_t left, size_t mid, size_t right) {
    size_t i = left, j = mid, k = left;
    while (i < mid && j < right) {
        if (cmpFlowerLenDesc(&src[i], &src[j]) <= 0) {
            dst[k++] = src[i++];
        } else {
            dst[k++] = src[j++];
        }
    }
    while (i < mid) dst[k++] = src[i++];
    while (j < right) dst[k++] = src[j++];
}

void sortFlowerLayerByCapSizeParallel(stList *flowerLayer) {
    int64_t n = stList_length(flowerLayer);
    if (n <= 1) return;

    FlowerLenEntry *entries = st_malloc((size_t)n * sizeof(FlowerLenEntry));
#if defined(_OPENMP)
    #pragma omp parallel for schedule(static, 256) if(n >= 1024)
#endif
    for (int64_t i = 0; i < n; i++) {
        Flower *f = stList_get(flowerLayer, i);
        entries[i].flower = f;
        entries[i].length = flower_getCapNumber(f);
        entries[i].name   = flower_getName(f);
    }

#if defined(_OPENMP)
    if (n >= 32768 && !omp_in_parallel() && omp_get_max_threads() >= 2) {
        int chunks = 1;
        int maxT = omp_get_max_threads();
        while (chunks * 2 <= maxT && chunks < 16) chunks *= 2;
        size_t bounds[17];
        for (int c = 0; c <= chunks; c++) {
            bounds[c] = ((size_t)n * (size_t)c) / (size_t)chunks;
        }
        #pragma omp parallel for schedule(static, 1) num_threads(chunks)
        for (int c = 0; c < chunks; c++) {
            size_t len = bounds[c + 1] - bounds[c];
            if (len > 1) {
                qsort(entries + bounds[c], len, sizeof(FlowerLenEntry), cmpFlowerLenDesc);
            }
        }
        FlowerLenEntry *tmp = st_malloc((size_t)n * sizeof(FlowerLenEntry));
        FlowerLenEntry *src = entries;
        FlowerLenEntry *dst = tmp;
        for (int step = 1; step < chunks; step *= 2) {
            #pragma omp parallel for schedule(static, 1)
            for (int c = 0; c < chunks; c += 2 * step) {
                mergeFlowerLenRuns(src, dst, bounds[c], bounds[c + step], bounds[c + 2 * step]);
            }
            FlowerLenEntry *sw = src; src = dst; dst = sw;
        }
        if (src != entries) {
            for (int64_t i = 0; i < n; i++) stList_set(flowerLayer, i, src[i].flower);
        } else {
            for (int64_t i = 0; i < n; i++) stList_set(flowerLayer, i, entries[i].flower);
        }
        free(tmp);
        free(entries);
        return;
    }
#endif
    qsort(entries, (size_t)n, sizeof(FlowerLenEntry), cmpFlowerLenDesc);
    for (int64_t i = 0; i < n; i++) {
        stList_set(flowerLayer, i, entries[i].flower);
    }
    free(entries);
}
