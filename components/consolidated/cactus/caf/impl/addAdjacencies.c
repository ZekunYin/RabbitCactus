#include <stdlib.h>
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
