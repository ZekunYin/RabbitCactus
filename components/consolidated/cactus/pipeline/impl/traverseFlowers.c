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
        stList *childFlowers = stList_construct();
        for(int64_t i=0; i<stList_length(flowers); i++) {
            getChildFlowers(stList_get(flowers, i), childFlowers);
        }
        stList_append(flowerLayers, flowers);
        flowers = childFlowers;
    }
    stList_destruct(flowers);
    return flowerLayers;
}
