/*
 * Copyright (C) 2013 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include "multipleAligner.h"
#include "sonLib.h"
#include "stPosetAlignment.h"
#include "pairwiseAligner.h"
#include <stdlib.h>
#include <math.h>
#include "stGraph.h"
#include <inttypes.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

///////////////////////////////
///////////////////////////////
///////////////////////////////
//Stuff to represent a sequence, allowing for uncertainty at each end.
///////////////////////////////
///////////////////////////////
///////////////////////////////

SeqFrag *seqFrag_construct(const char *seq, int64_t leftEndId, int64_t rightEndId) {
    SeqFrag *seqFrag = st_malloc(sizeof(SeqFrag));
    seqFrag->seq = stString_copy(seq);
    seqFrag->length = strlen(seq);
    seqFrag->leftEndId = leftEndId;
    seqFrag->rightEndId = rightEndId;
    return seqFrag;
}

void seqFrag_destruct(SeqFrag *seqFrag) {
    free(seqFrag->seq);
    free(seqFrag);
}

///////////////////////////////
///////////////////////////////
///////////////////////////////
//Stuff to represent the multiple alignment columns and pairwise weights between the columns
///////////////////////////////
///////////////////////////////
///////////////////////////////

/*
 * Structure represents an alignment of sequence positions.
 */

void column_destruct(Column *c) {
    while (c->nColumn != NULL) {
        Column *c2 = c->nColumn;
        free(c);
        c = c2;
    }
    free(c);
}

int column_cmp(Column *c, Column *c2) {
    //compare by sequence, then position
    return c->seqName > c2->seqName ? 1 : (c->seqName < c2->seqName ? -1 : (c->position > c2->position ? 1
            : (c->position < c2->position ? -1 : 0)));
}

/*
 * Deterministic stand-ins for the random numbers this file used to draw from sonLib's global generator.
 * Those made an alignment depend on that generator's state -- so on whatever had run before it, and in a
 * multithreaded caller on thread timing -- and pointer comparisons made it depend on where things had been
 * allocated.  Now the same sequences give the same alignment.
 */
static uint64_t mix64(uint64_t h) {
    h ^= h >> 30;
    h *= 0xBF58476D1CE4E5B9ULL;
    h ^= h >> 27;
    h *= 0x94D049BB133111EBULL;
    return h ^ (h >> 31);
}

static uint64_t pairHash(int64_t seq1, int64_t pos1, int64_t seq2, int64_t pos2) {
    // the same either way round
    if (seq1 > seq2 || (seq1 == seq2 && pos1 > pos2)) {
        int64_t s = seq1, p = pos1;
        seq1 = seq2, pos1 = pos2, seq2 = s, pos2 = p;
    }
    return mix64(mix64((uint64_t) seq1 * 0x9E3779B97F4A7C15ULL ^ (uint64_t) pos1) ^ ((uint64_t) seq2 * 0xC2B2AE3D27D4EB4FULL + (uint64_t) pos2));
}

/*
 * The tie-breaking jitter added to an aligned pair's weight, in [0, 0.00001) like the random one it
 * replaces (which kept the merge order from degenerating into badly unbalanced trees, without affecting
 * accuracy).  Both directions of the pair get the same value.
 */
static double weightJitter(int64_t seq1, int64_t pos1, int64_t seq2, int64_t pos2) {
    return (double) (pairHash(seq1, pos1, seq2, pos2) >> 11) / 9007199254740992.0 * 0.00001;
}

uint64_t column_hashFn(Column *c) {
    // Mixed, not summed: seqName + position put every sequence's positions on top of one another,
    // so each bucket held a position from every sequence, and lookups here were a fifth of the
    // runtime of a multiple alignment.
    uint64_t h = (uint64_t) c->seqName * 0x9E3779B97F4A7C15ULL ^ (uint64_t) c->position;
    h ^= h >> 31;
    h *= 0xBF58476D1CE4E5B9ULL;
    return h ^ (h >> 29);
}

int column_equalsFn(Column *c, Column *c2) {
    return column_cmp(c, c2) == 0;
}

stSet *makeColumns(stList *seqFrags) {
    /*
     * Makes a set of columns, each containing one sequence position. Represents
     * initially unaligned state of sequence positions.
     */
    stSet *columns = stSet_construct3((uint64_t(*)(const void *)) column_hashFn, (int(*)(const void *, const void *)) column_equalsFn,
            (void(*)(void *)) column_destruct);
    for (int64_t seq = 0; seq < stList_length(seqFrags); seq++) {
        int64_t seqLength = ((SeqFrag *) (stList_get(seqFrags, seq)))->length;
        for (int64_t pos = 0; pos < seqLength; pos++) {
            Column *c = st_malloc(sizeof(Column));
            c->seqName = seq;
            c->position = pos;
            c->nColumn = NULL;
            stSet_insert(columns, c);
        }
    }
    return columns;
}

/*
 * Structure represents pairwise alignment matches between positions in two columns.
 */
typedef struct _alignmentWeight AlignmentWeight;
struct _alignmentWeight {
    Column *column;
    double avgWeight;
    double numberOfWeights;
    AlignmentWeight *rWeight;
};

int alignmentWeight_cmpByPosition(AlignmentWeight *aW, AlignmentWeight *aW2) {
    /*
     * Cmp by position only
     */
    return column_cmp(aW->column, aW2->column);
}

int alignmentWeight_cmpByWeight(AlignmentWeight *aW, AlignmentWeight *aW2) {
    /*
     * Cmp primarily by weight, then by the columns the weights join (not by address, which would make
     * the order depend on where the weights were allocated).
     */
    if (aW->avgWeight == aW2->avgWeight) {
        int i = column_cmp(aW->column, aW2->column);
        return i != 0 ? i : column_cmp(aW->rWeight->column, aW2->rWeight->column);
    }
    return aW->avgWeight > aW2->avgWeight ? 1 : -1;
}

/*
 * Of a weight and its reverse, the one kept in the set ordered by weight: the one from the lesser column.
 */
static bool alignmentWeight_isCanonical(AlignmentWeight *aW) {
    return column_cmp(aW->column, aW->rWeight->column) < 0;
}

void insertWeight(AlignmentWeight *aW, stHash *alignmentWeightAdjLists) {
    /*
     * Inserts an alignment weight to an adjacency list.
     */
    stSortedSet *aWs = stHash_search(alignmentWeightAdjLists, aW->rWeight->column);
    if (aWs == NULL) {
        aWs = stSortedSet_construct3((int(*)(const void *, const void *)) alignmentWeight_cmpByPosition, free);
        stHash_insert(alignmentWeightAdjLists, aW->rWeight->column, aWs);
    }
    stSortedSet_insert(aWs, aW);
}

static Column *getColumn(stSet *columns, int64_t seqName, int64_t position) {
    Column c;
    c.seqName = seqName;
    c.position = position;
    return stSet_search(columns, &c);
}

static AlignmentWeight *makeAlignmentWeight(stSet *columns, double weight, int64_t seqName, int64_t position) {
    AlignmentWeight *aW = st_malloc(sizeof(AlignmentWeight));
    aW->column = getColumn(columns, seqName, position);
    assert(aW->column != NULL);
    aW->numberOfWeights = 1;
    aW->avgWeight = weight;
    return aW;
}

stHash *makeAlignmentWeightAdjacencyLists(stSet *columns, stList *multipleAlignedPairs) {
    /*
     * Make set of adjacency lists for the trivial columns and the weights linking them.
     */
    stHash *alignmentWeightAdjLists = stHash_construct2(NULL, (void(*)(void *)) stSortedSet_destruct);
    for (int64_t i = 0; i < stList_length(multipleAlignedPairs); i++) {
        /*Tuple of score, seq1, pos1, seq2, pos2 */
        stIntTuple *aP = stList_get(multipleAlignedPairs, i);
        assert(stIntTuple_length(aP) == 5);
        double weight = ((double) stIntTuple_get(aP, 0)) / PAIR_ALIGNMENT_PROB_1 +
                        weightJitter(stIntTuple_get(aP, 1), stIntTuple_get(aP, 2), stIntTuple_get(aP, 3), stIntTuple_get(aP, 4));
        AlignmentWeight *aW = makeAlignmentWeight(columns, weight, stIntTuple_get(aP, 1), stIntTuple_get(aP, 2));
        aW->rWeight = makeAlignmentWeight(columns, weight, stIntTuple_get(aP, 3), stIntTuple_get(aP, 4));
        aW->rWeight->rWeight = aW;
        insertWeight(aW, alignmentWeightAdjLists);
        insertWeight(aW->rWeight, alignmentWeightAdjLists);
    }
    return alignmentWeightAdjLists;
}

stSortedSet *makeOrderedSetOfAlignmentWeights(stHash *alignmentWeightAdjLists) {
    /*
     * Convert the adjacency lists into an ordered set, ordered by weight.
     */
    stHashIterator *it = stHash_getIterator(alignmentWeightAdjLists);
    stSortedSet *alignmentWeightsOrderedByWeight = stSortedSet_construct3((int(*)(const void *, const void *)) alignmentWeight_cmpByWeight,
            NULL);
    Column *c;
    while ((c = stHash_getNext(it)) != NULL) {
        stSortedSet *aWs = stHash_search(alignmentWeightAdjLists, c);
        stSortedSetIterator *aWIt = stSortedSet_getIterator(aWs);
        AlignmentWeight *aW;
        while ((aW = stSortedSet_getNext(aWIt)) != NULL) {
            assert(aW->column != aW->rWeight->column);
            if (alignmentWeight_isCanonical(aW)) {
                stSortedSet_insert(alignmentWeightsOrderedByWeight, aW);
            }
        }
        stSortedSet_destructIterator(aWIt);
    }
    stHash_destructIterator(it);
    return alignmentWeightsOrderedByWeight;
}

static void removeAlignmentFromSortedAlignmentWeights(AlignmentWeight *aW, stSortedSet *alignmentWeightsOrderedByWeight) {
    /*
     * Removes the weight from the ordered set, if one is being kept (the progressive merge does not need it).
     */
    if (alignmentWeightsOrderedByWeight != NULL) {
        stSortedSet_remove(alignmentWeightsOrderedByWeight, alignmentWeight_isCanonical(aW) ? aW : aW->rWeight);
    }
}

static void insertAlignmentIntoSortedAlignmentWeights(AlignmentWeight *aW, stSortedSet *alignmentWeightsOrderedByWeight) {
    /*
     * Adds weight to the ordered set, if one is being kept.
     */
    if (alignmentWeightsOrderedByWeight != NULL) {
        stSortedSet_insert(alignmentWeightsOrderedByWeight, alignmentWeight_isCanonical(aW) ? aW : aW->rWeight);
    }
}

static void alignmentWeight_destruct(AlignmentWeight *aW) {
    /*
     * Cleans up a weight and its reverse.
     */
    free(aW->rWeight);
    free(aW);
}

static Column *mergeColumnsP(AlignmentWeight *aW, stSet *columns, stHash *alignmentWeightAdjLists,
        stSortedSet *alignmentWeightsOrderedByWeight) {
    Column *c1 = aW->column, *c2 = aW->rWeight->column;
    assert(c1 != c2);
    stSortedSet *aWs1 = stHash_search(alignmentWeightAdjLists, c1);
    stSortedSet *aWs2 = stHash_remove(alignmentWeightAdjLists, c2);
    assert(stSortedSet_size(aWs1) >= stSortedSet_size(aWs2));
    //Merge the columns
    Column *c = c1;
    while (c->nColumn != NULL) {
        c = c->nColumn;
    }
    c->nColumn = c2;
    stSet_remove(columns, c2);
    //Cleanup the merging weight
    stSortedSet_remove(aWs1, aW->rWeight);
    stSortedSet_remove(aWs2, aW);
    removeAlignmentFromSortedAlignmentWeights(aW, alignmentWeightsOrderedByWeight);
    alignmentWeight_destruct(aW);
    //Now merge the remaining weights
    while (stSortedSet_size(aWs2) > 0) {
        AlignmentWeight *aW2 = stSortedSet_getFirst(aWs2);
        stSortedSet_remove(aWs2, aW2);
        stSortedSet *aWs3 = stHash_search(alignmentWeightAdjLists, aW2->column);
        stSortedSet_remove(aWs3, aW2->rWeight); //Remember to remove it from the other list!
        aW = stSortedSet_search(aWs1, aW2);
        removeAlignmentFromSortedAlignmentWeights(aW2, alignmentWeightsOrderedByWeight); //Remove old weights from alignmentWeights ordered, must do this for this weight, as we'll be altering it's column, which is used for search
        if (aW != NULL) { //Merge the weight
            removeAlignmentFromSortedAlignmentWeights(aW, alignmentWeightsOrderedByWeight); //Remove old weights from alignmentWeights ordered
            aW->avgWeight = ((aW->avgWeight * aW->numberOfWeights) + (aW2->avgWeight * aW2->numberOfWeights)) / (aW->numberOfWeights
                    + aW2->numberOfWeights);
            aW->numberOfWeights += aW2->numberOfWeights;
            aW->rWeight->avgWeight = aW->avgWeight;
            aW->rWeight->numberOfWeights = aW->numberOfWeights;
            alignmentWeight_destruct(aW2); //The old weight can now be disposed of.
            insertAlignmentIntoSortedAlignmentWeights(aW, alignmentWeightsOrderedByWeight);
        } else { //Transferring an edge across to the new vertex.
            aW2->rWeight->column = c1;
            stSortedSet_insert(aWs1, aW2);
            stSortedSet_insert(aWs3, aW2->rWeight);
            insertAlignmentIntoSortedAlignmentWeights(aW2, alignmentWeightsOrderedByWeight);
        }
    }
    assert(stSortedSet_size(aWs2) == 0);
    stSortedSet_destruct(aWs2);
    return c1;
}

Column *mergeColumns(AlignmentWeight *aW, stSet *columns, stHash *alignmentWeightAdjLists, stSortedSet *alignmentWeightsOrderedByWeight) {
    /*
     * Merges two columns together, modifying all the associate data structures, including edge weights, to reflect the merge.
     */
    if (stSortedSet_size(stHash_search(alignmentWeightAdjLists, aW->column)) < stSortedSet_size(
            stHash_search(alignmentWeightAdjLists, aW->rWeight->column))) {
        aW = aW->rWeight;
    }
    return mergeColumnsP(aW, columns, alignmentWeightAdjLists, alignmentWeightsOrderedByWeight);
}

stSet *getMultipleSequenceAlignment(stList *seqFrags, stList *multipleAlignedPairs, double matchGamma) {
    stSet *columns = makeColumns(seqFrags);
    stHash *alignmentWeightAdjLists = makeAlignmentWeightAdjacencyLists(columns, multipleAlignedPairs);
    stSortedSet *alignmentWeightsOrderedByWeight = makeOrderedSetOfAlignmentWeights(alignmentWeightAdjLists);
    stPosetAlignment *posetAlignment = stPosetAlignment_construct(stList_length(seqFrags));
    while (stSortedSet_size(alignmentWeightsOrderedByWeight) > 0) {
        AlignmentWeight *aW = stSortedSet_getLast(alignmentWeightsOrderedByWeight);
        if (aW->avgWeight < matchGamma) {
            break;
        }
        removeAlignmentFromSortedAlignmentWeights(aW, alignmentWeightsOrderedByWeight);
        Column *c = aW->column, *c2 = aW->rWeight->column;
        if (c->seqName != c2->seqName && stPosetAlignment_add(posetAlignment, c->seqName, c->position, c2->seqName,
                c2->position)) {
            mergeColumns(aW, columns, alignmentWeightAdjLists, alignmentWeightsOrderedByWeight);
        } else {
            stSortedSet_remove(stHash_search(alignmentWeightAdjLists, aW->rWeight->column), aW);
            stSortedSet_remove(stHash_search(alignmentWeightAdjLists, aW->column), aW->rWeight);
            alignmentWeight_destruct(aW);
        }
    }
    stSortedSet_destruct(alignmentWeightsOrderedByWeight);
    stHash_destruct(alignmentWeightAdjLists);
    stPosetAlignment_destruct(posetAlignment);
    return columns;
}

/*
 * Alternative way to build a multiple alignment, by progressive alignment. Scales linearly with number
 * of sequences.
 */

typedef struct _columnPair ColumnPair;
struct _columnPair {
    int64_t xIndex, yIndex;
    double score;
    ColumnPair *pPair;
    AlignmentWeight *aW;
    int64_t refCount;
};

static ColumnPair *columnPair_construct(int64_t xIndex, int64_t yIndex, double score, ColumnPair *pPair, AlignmentWeight *aW) {
    ColumnPair *cP = st_malloc(sizeof(ColumnPair));
    cP->xIndex = xIndex;
    cP->yIndex = yIndex;
    cP->score = score;
    cP->pPair = pPair;
    cP->aW = aW;
    cP->refCount = 1;
    if(pPair != NULL) {
        pPair->refCount++;
    }
    return cP;
}

static void columnPair_destruct(ColumnPair *cP) {
    ColumnPair *pPair = NULL;
    for (; cP != NULL; cP = pPair) {
        pPair = cP->pPair;
        cP->refCount--;
        assert(cP->refCount >= 0);
        if(cP->refCount == 0) {
        	free(cP);
        } else {
            break;
        }
    }
}

static int columnPair_cmpByYIndex(const void *c1, const void *c2) {
    int64_t i = ((ColumnPair *) c1)->yIndex;
    int64_t j = ((ColumnPair *) c2)->yIndex;
    return i > j ? 1 : (i < j ? -1 : 0);
}

int64_t getTotalWeights(stList *seqColumns, stHash *alignmentWeightAdjLists) {
    int64_t totalWeights = 0;
    for(int64_t i=0; i<stList_length(seqColumns); i++) {
        stSortedSet *aWs = stHash_search(alignmentWeightAdjLists, stList_get(seqColumns, i));
        if(aWs != NULL) {
            totalWeights += stSortedSet_size(aWs);
        }
    }
    return totalWeights;
}

stList *pairwiseAlignColumns(stList *seqXColumns, stList *seqYColumns, stHash *alignmentWeightAdjLists, stSet *columns,
        stSortedSet *alignmentWeightsOrderedByWeight, double matchGamma) {
    //Switch seqX and seqY if seqX has more alignment weights associated with it. This is critical to ensure linear scaling,
    //else worse case performance is quadratic
    int64_t totalXWeights = getTotalWeights(seqXColumns, alignmentWeightAdjLists);
    int64_t totalYWeights = getTotalWeights(seqYColumns, alignmentWeightAdjLists);
    if(totalXWeights > totalYWeights) {
        stList *l = seqYColumns;
        seqYColumns = seqXColumns;
        seqXColumns = l;
    }

    //Use indices of columns in list, have index --> column (obviously), but need to build column --> index.
    stHash *columnToIndexHash = stHash_construct2(NULL, (void(*)(void *)) stIntTuple_destruct);
    for (int64_t i = 0; i < stList_length(seqYColumns); i++) {
        stHash_insert(columnToIndexHash, stList_get(seqYColumns, i), stIntTuple_construct1(i));
    }

    //Best scoring pairs
    stSortedSet *bestScoringAlignments = stSortedSet_construct3(columnPair_cmpByYIndex, (void(*)(void *)) columnPair_destruct);
    //Add in buffering first and last pairs
    ColumnPair *minPair = columnPair_construct(-1, -1, 0, NULL, NULL);
    stSortedSet_insert(bestScoringAlignments, minPair);
    stSortedSet_insert(bestScoringAlignments, columnPair_construct(stList_length(seqXColumns), stList_length(seqYColumns), INT64_MAX, minPair, NULL));

    //For each column in X.
    for (int64_t i = 0; i < stList_length(seqXColumns); i++) {
        Column *cX = stList_get(seqXColumns, i);
        //For each weight involving column X.
        stSortedSet *aWsX = stHash_search(alignmentWeightAdjLists, cX);
        if(aWsX != NULL) {
            //We first get all the valid new column pairs.
            stList *l = stList_construct();
            stSortedSetIterator *aWXIt = stSortedSet_getIterator(aWsX);
            AlignmentWeight *aWX;
            while ((aWX = stSortedSet_getPrevious(aWXIt)) != NULL) {
                //Add pair if exceeds the gap gamma.
                if(aWX->avgWeight >= matchGamma && aWX->avgWeight > 0.0) { //Must be greater than zero else screws up dynamic programming assumptions
                    //Locate index of other column
                    //The column weight may point to a column not in the Y column sequence, if so ignore.
                    if(stHash_search(columnToIndexHash, aWX->column) != NULL) {
                        ColumnPair cP;
                        cP.yIndex = stIntTuple_get(stHash_search(columnToIndexHash, aWX->column), 0);
                        //Search for highest scoring point up to but less than that index.
                        ColumnPair *cPP = stSortedSet_searchLessThan(bestScoringAlignments, &cP);
                        assert(cPP != NULL);
                        assert(i - cPP->xIndex > 0);
                        assert(cP.yIndex - cPP->yIndex > 0);
                        assert(cPP->score + aWX->avgWeight * aWX->numberOfWeights > cPP->score);
                        stList_append(l, columnPair_construct(i, cP.yIndex, /*new score */ cPP->score + aWX->avgWeight * aWX->numberOfWeights, cPP, aWX)); //Make first to increase ref-count of previous position.
                    }
                }
            }
            stSortedSet_destructIterator(aWXIt);
            //We now work through the new column pairs, from right-to-left along Y.
            stList_sort(l, columnPair_cmpByYIndex);
            while(stList_length(l) > 0) {
                ColumnPair *cP = stList_pop(l);
                //Find point that is equal or to the right of cP->yIndex
                ColumnPair *cPN = stSortedSet_searchGreaterThanOrEqual(bestScoringAlignments, cP);
                assert(cPN != NULL);
                if (cP->score >= cPN->score || cPN->yIndex > cP->yIndex) {
                    //Remove points that overlap or are to the right that score more poorly and clean them up.
                    while (cP->score >= cPN->score) {
                        ColumnPair *cPNN = stSortedSet_searchGreaterThan(bestScoringAlignments, cPN);
                        assert(cPNN != NULL);
                        stSortedSet_remove(bestScoringAlignments, cPN);
                        columnPair_destruct(cPN);
                        cPN = cPNN;
                    }
                    //Insert new point.
                    assert(stSortedSet_search(bestScoringAlignments, cP) == NULL);
                    stSortedSet_insert(bestScoringAlignments, cP);
                }
                else { //The new cP is redundant.
                    columnPair_destruct(cP);
                }
            }
            stList_destruct(l);
        }
    }

    //Link the right-most Y pair to the next-right most.
    ColumnPair *maxPair = stSortedSet_getLast(bestScoringAlignments);
    assert(maxPair != NULL);
    stSortedSet_remove(bestScoringAlignments, maxPair);
    assert(stSortedSet_getLast(bestScoringAlignments) != NULL);
    maxPair->pPair = stSortedSet_getLast(bestScoringAlignments);
    maxPair->pPair->refCount++;

    //Now traceback from highest scoring point to generate the alignment
    ColumnPair *cP = maxPair;
    stList *alignment = stList_construct();
    //For each alignment pair
    int64_t merges = 0;
    while (1) {
        assert(cP->pPair != NULL);
        //Add any unaligned Y columns
        assert(cP->yIndex > cP->pPair->yIndex);
        while (--cP->yIndex > cP->pPair->yIndex) {
            stList_append(alignment, stList_get(seqYColumns, cP->yIndex));
        }
        //Add any unaligned X columns
        assert(cP->xIndex > cP->pPair->xIndex);
        while (--cP->xIndex > cP->pPair->xIndex) {
            stList_append(alignment, stList_get(seqXColumns, cP->xIndex));
        }
        //Now move to previous pair
        cP = cP->pPair;
        //If this is the final pair we're done
        if (cP == minPair) {
            break;
        }
        //Merge two columns.
        Column *mergedColumn = mergeColumns(cP->aW, columns, alignmentWeightAdjLists, alignmentWeightsOrderedByWeight);
        merges++;
        //Add to array.
        stList_append(alignment, mergedColumn);
    }
    assert(stList_length(alignment) + merges == stList_length(seqXColumns) + stList_length(seqYColumns));
    //Make the list of columns left-to-right
    stList_reverse(alignment);

    //Cleanup
    assert(maxPair->refCount == 1);
    columnPair_destruct(maxPair);
    stSortedSet_destruct(bestScoringAlignments);
    assert(minPair->refCount == 1);
    columnPair_destruct(minPair);
    stHash_destruct(columnToIndexHash);
    stList_destruct(seqXColumns);
    stList_destruct(seqYColumns);

    return alignment;
}

stList *makeColumnSequences(stList *seqFrags, stSet *columns) {
    /*
     * Converts each seqFrag into a sequence of columns.
     */
    stList *columnSequences = stList_construct();
    for (int64_t seq = 0; seq < stList_length(seqFrags); seq++) {
        int64_t seqLength = ((SeqFrag *) (stList_get(seqFrags, seq)))->length;
        assert(seqLength >= 0);
        stList *columnSequence = stList_construct();
        for (int64_t pos = 0; pos < seqLength; pos++) {
            assert(getColumn(columns, seq, pos) != NULL);
            stList_append(columnSequence, getColumn(columns, seq, pos));
        }
        stList_append(columnSequences, columnSequence);
    }
    return columnSequences;
}

/*
 * The progressive merge, over arrays.
 *
 * The functions above keep a column's alignment weights in an AVL tree, find a column's tree
 * through a hash, and find a column from its sequence position through another; the merge
 * below spent most of its time in those lookups, and most of its memory -- over 200 bytes for
 * each aligned pair -- on the trees' nodes and the weights' own allocations.  Here every column
 * position has an id, (sequence, position) numbered in order, and the columns, their weights
 * and the scratch the merge needs are arrays indexed by it.  The weights, two per aligned pair,
 * sit in one block.  The merge makes the same choices in the same order with the same arithmetic
 * as the functions above, which remain for the greedy method and the tests, and gives the same
 * alignment.
 */

typedef struct _weightList { // a column's weights, in no particular order
    AlignmentWeight **items;
    int64_t length, capacity;
    bool owned; // items was allocated for this list, rather than being its slice of the shared block
} WeightList;

typedef struct _progressiveMsa {
    int64_t *seqOffsets; // the id of (seq, pos) is seqOffsets[seq] + pos
    int64_t columnNumber;
    Column *columnPool; // contiguous Column objects [0..columnNumber), zero per-Column malloc/free!
    bool *isHead; // by id: is the column's first position, and so the column, in the alignment
    WeightList *weights; // by id, the weights of the column headed there
    AlignmentWeight *weightPool; // the weights, two per aligned pair
    AlignmentWeight **itemBlock; // the weight lists' first slices
    AlignmentWeight **mark; // by id, scratch for merging: the weight to the column headed there, if any; else NULL
    int64_t *yIndex, *yTag, tag; // by id, scratch for aligning two column-sequences: the index of the column in Y, if yTag is tag
} ProgressiveMsa;

static inline int64_t progressiveMsa_id(ProgressiveMsa *m, Column *c) {
    return m->seqOffsets[c->seqName] + c->position;
}

static inline WeightList *progressiveMsa_weights(ProgressiveMsa *m, Column *c) {
    return &m->weights[progressiveMsa_id(m, c)];
}

static void weightList_append(WeightList *l, AlignmentWeight *aW) {
    if (l->length == l->capacity) {
        int64_t capacity = l->capacity * 2 + 4;
        AlignmentWeight **items = st_malloc(sizeof(AlignmentWeight *) * capacity);
        memcpy(items, l->items, sizeof(AlignmentWeight *) * l->length);
        if (l->owned) {
            free(l->items);
        }
        l->items = items;
        l->capacity = capacity;
        l->owned = 1;
    }
    l->items[l->length++] = aW;
}

static void weightList_remove(WeightList *l, AlignmentWeight *aW) {
    for (int64_t i = 0; i < l->length; i++) {
        if (l->items[i] == aW) {
            l->items[i] = l->items[--l->length];
            return;
        }
    }
    assert(0);
}

static ProgressiveMsa *progressiveMsa_construct(stList *seqFrags, stList *multipleAlignedPairs) {
    ProgressiveMsa *m = st_calloc(1, sizeof(ProgressiveMsa));
    int64_t seqNumber = stList_length(seqFrags);
    m->seqOffsets = st_malloc(sizeof(int64_t) * (seqNumber + 1));
    m->columnNumber = 0;
    for (int64_t seq = 0; seq < seqNumber; seq++) {
        m->seqOffsets[seq] = m->columnNumber;
        m->columnNumber += ((SeqFrag *) stList_get(seqFrags, seq))->length;
    }
    m->seqOffsets[seqNumber] = m->columnNumber;
    int64_t n = m->columnNumber;
    // All Column structs allocated in one contiguous pool
    m->columnPool = st_malloc(sizeof(Column) * (n + 1));
    m->isHead = st_malloc(sizeof(bool) * (n + 1));
    for (int64_t seq = 0; seq < seqNumber; seq++) {
        int64_t base = m->seqOffsets[seq];
        int64_t len = m->seqOffsets[seq + 1] - base;
        for (int64_t pos = 0; pos < len; pos++) {
            Column *c = &m->columnPool[base + pos];
            c->seqName = seq;
            c->position = pos;
            c->nColumn = NULL;
            m->isHead[base + pos] = 1;
        }
    }
    // The weights, made in the order, and with the tie-breaking jitter, that makeAlignmentWeightAdjacencyLists uses
    int64_t pairNumber = stList_length(multipleAlignedPairs);
    m->weights = st_calloc(n + 1, sizeof(WeightList));
    for (int64_t i = 0; i < pairNumber; i++) { // each list's size, so each can have its own slice of one block
        stIntTuple *aP = stList_get(multipleAlignedPairs, i);
        m->weights[m->seqOffsets[stIntTuple_get(aP, 1)] + stIntTuple_get(aP, 2)].capacity++;
        m->weights[m->seqOffsets[stIntTuple_get(aP, 3)] + stIntTuple_get(aP, 4)].capacity++;
    }
    m->itemBlock = st_malloc(sizeof(AlignmentWeight *) * (2 * pairNumber + 1));
    for (int64_t i = 0, offset = 0; i < n; i++) {
        m->weights[i].items = m->itemBlock + offset;
        offset += m->weights[i].capacity;
    }
    m->weightPool = st_malloc(sizeof(AlignmentWeight) * (2 * pairNumber + 1));
    for (int64_t i = 0; i < pairNumber; i++) {
        /*Tuple of score, seq1, pos1, seq2, pos2 */
        stIntTuple *aP = stList_get(multipleAlignedPairs, i);
        assert(stIntTuple_length(aP) == 5);
        int64_t score = stIntTuple_get(aP, 0);
        int64_t id1 = m->seqOffsets[stIntTuple_get(aP, 1)] + stIntTuple_get(aP, 2);
        int64_t id2 = m->seqOffsets[stIntTuple_get(aP, 3)] + stIntTuple_get(aP, 4);
        AlignmentWeight *aW = &m->weightPool[2 * i], *rW = &m->weightPool[2 * i + 1];
        double weight = ((double) score) / PAIR_ALIGNMENT_PROB_1 +
                        weightJitter(stIntTuple_get(aP, 1), stIntTuple_get(aP, 2), stIntTuple_get(aP, 3), stIntTuple_get(aP, 4));
        aW->column = &m->columnPool[id1];
        aW->numberOfWeights = 1;
        aW->avgWeight = weight;
        rW->column = &m->columnPool[id2];
        rW->numberOfWeights = 1;
        rW->avgWeight = weight;
        aW->rWeight = rW;
        rW->rWeight = aW;
        // A weight lives in the list of the column at the other end of it, as insertWeight puts it
        m->weights[id2].items[m->weights[id2].length++] = aW;
        m->weights[id1].items[m->weights[id1].length++] = rW;
    }
    m->mark = st_calloc(n + 1, sizeof(AlignmentWeight *));
    m->yIndex = st_malloc(sizeof(int64_t) * (n + 1));
    m->yTag = st_calloc(n + 1, sizeof(int64_t));
    m->tag = 0;
    return m;
}

static void progressiveMsa_destruct(ProgressiveMsa *m) {
    for (int64_t i = 0; i < m->columnNumber; i++) {
        if (m->weights[i].owned) {
            free(m->weights[i].items);
        }
    }
    free(m->weights);
    free(m->itemBlock);
    free(m->weightPool);
    free(m->seqOffsets);
    free(m->columnPool);
    free(m->isHead);
    free(m->mark);
    free(m->yIndex);
    free(m->yTag);
    free(m);
}

/*
 * As mergeColumns.
 */
static Column *progressiveMsa_merge(ProgressiveMsa *m, AlignmentWeight *aW) {
    if (progressiveMsa_weights(m, aW->column)->length < progressiveMsa_weights(m, aW->rWeight->column)->length) {
        aW = aW->rWeight;
    }
    Column *c1 = aW->column, *c2 = aW->rWeight->column;
    assert(c1 != c2);
    WeightList *l1 = progressiveMsa_weights(m, c1), *l2 = progressiveMsa_weights(m, c2);
    assert(l1->length >= l2->length);
    // Merge the columns
    Column *c = c1;
    while (c->nColumn != NULL) {
        c = c->nColumn;
    }
    c->nColumn = c2;
    m->isHead[progressiveMsa_id(m, c2)] = 0;
    // Drop the merging weight
    weightList_remove(l1, aW->rWeight);
    weightList_remove(l2, aW);
    // Merge each of c2's remaining weights into c1's to the same column, or move it across if c1 has none
    for (int64_t i = 0; i < l1->length; i++) {
        m->mark[progressiveMsa_id(m, l1->items[i]->column)] = l1->items[i];
    }
    for (int64_t i = 0; i < l2->length; i++) {
        AlignmentWeight *aW2 = l2->items[i];
        AlignmentWeight *aW1 = m->mark[progressiveMsa_id(m, aW2->column)];
        if (aW1 != NULL) {
            weightList_remove(progressiveMsa_weights(m, aW2->column), aW2->rWeight);
            aW1->avgWeight = ((aW1->avgWeight * aW1->numberOfWeights) + (aW2->avgWeight * aW2->numberOfWeights)) /
                             (aW1->numberOfWeights + aW2->numberOfWeights);
            aW1->numberOfWeights += aW2->numberOfWeights;
            aW1->rWeight->avgWeight = aW1->avgWeight;
            aW1->rWeight->numberOfWeights = aW1->numberOfWeights;
        } else {
            aW2->rWeight->column = c1;
            weightList_append(l1, aW2);
        }
    }
    for (int64_t i = 0; i < l1->length; i++) {
        m->mark[progressiveMsa_id(m, l1->items[i]->column)] = NULL;
    }
    if (l2->owned) {
        free(l2->items);
    }
    l2->items = NULL;
    l2->length = 0;
    l2->capacity = 0;
    l2->owned = 0;
    return c1;
}

static int64_t progressiveMsa_totalWeights(ProgressiveMsa *m, stList *seqColumns) {
    int64_t totalWeights = 0;
    for (int64_t i = 0; i < stList_length(seqColumns); i++) {
        totalWeights += progressiveMsa_weights(m, stList_get(seqColumns, i))->length;
    }
    return totalWeights;
}

typedef struct _cpSlabBlock {
    struct _cpSlabBlock *next;
    int64_t used, cap;
    ColumnPair items[];
} CpSlabBlock;

static inline ColumnPair *cpSlab_alloc(CpSlabBlock **head, int64_t xIndex, int64_t yIndex, double score,
                                       ColumnPair *pPair, AlignmentWeight *aW) {
    CpSlabBlock *b = *head;
    if (b == NULL || b->used == b->cap) {
        int64_t cap = (b == NULL) ? 256 : (b->cap < 16384 ? b->cap * 2 : 16384);
        CpSlabBlock *nb = st_malloc(sizeof(CpSlabBlock) + (size_t)cap * sizeof(ColumnPair));
        nb->next = b;
        nb->used = 0;
        nb->cap = cap;
        *head = nb;
        b = nb;
    }
    ColumnPair *cP = &b->items[b->used++];
    cP->xIndex = xIndex;
    cP->yIndex = yIndex;
    cP->score = score;
    cP->pPair = pPair;
    cP->aW = aW;
    cP->refCount = 1;
    return cP;
}

static inline void cpSlab_freeAll(CpSlabBlock *b) {
    while (b != NULL) {
        CpSlabBlock *n = b->next;
        free(b);
        b = n;
    }
}

/*
 * As pairwiseAlignColumns.
 */
static stList *progressiveMsa_alignColumns(ProgressiveMsa *m, stList *seqXColumns, stList *seqYColumns, double matchGamma) {
    if (progressiveMsa_totalWeights(m, seqXColumns) > progressiveMsa_totalWeights(m, seqYColumns)) {
        stList *l = seqYColumns;
        seqYColumns = seqXColumns;
        seqXColumns = l;
    }

    m->tag++;
    for (int64_t i = 0; i < stList_length(seqYColumns); i++) {
        int64_t id = progressiveMsa_id(m, stList_get(seqYColumns, i));
        m->yIndex[id] = i;
        m->yTag[id] = m->tag;
    }

    CpSlabBlock *cpSlab = NULL;
    stSortedSet *bestScoringAlignments = stSortedSet_construct3(columnPair_cmpByYIndex, NULL);
    ColumnPair *minPair = cpSlab_alloc(&cpSlab, -1, -1, 0, NULL, NULL);
    stSortedSet_insert(bestScoringAlignments, minPair);
    stSortedSet_insert(bestScoringAlignments, cpSlab_alloc(&cpSlab, stList_length(seqXColumns), stList_length(seqYColumns), INT64_MAX, minPair, NULL));

    stList *l = stList_construct();
    for (int64_t i = 0; i < stList_length(seqXColumns); i++) {
        WeightList *aWsX = progressiveMsa_weights(m, stList_get(seqXColumns, i));
        for (int64_t k = 0; k < aWsX->length; k++) {
            AlignmentWeight *aWX = aWsX->items[k];
            if (aWX->avgWeight >= matchGamma && aWX->avgWeight > 0.0) {
                int64_t id = progressiveMsa_id(m, aWX->column);
                if (m->yTag[id] == m->tag) {
                    ColumnPair cP;
                    cP.yIndex = m->yIndex[id];
                    ColumnPair *cPP = stSortedSet_searchLessThan(bestScoringAlignments, &cP);
                    assert(cPP != NULL);
                    stList_append(l, cpSlab_alloc(&cpSlab, i, cP.yIndex, cPP->score + aWX->avgWeight * aWX->numberOfWeights, cPP, aWX));
                }
            }
        }
        stList_sort(l, columnPair_cmpByYIndex);
        while(stList_length(l) > 0) {
            ColumnPair *cP = stList_pop(l);
            ColumnPair *cPN = stSortedSet_searchGreaterThanOrEqual(bestScoringAlignments, cP);
            assert(cPN != NULL);
            if (cP->score >= cPN->score || cPN->yIndex > cP->yIndex) {
                while (cP->score >= cPN->score) {
                    ColumnPair *cPNN = stSortedSet_searchGreaterThan(bestScoringAlignments, cPN);
                    assert(cPNN != NULL);
                    stSortedSet_remove(bestScoringAlignments, cPN);
                    cPN = cPNN;
                }
                stSortedSet_insert(bestScoringAlignments, cP);
            }
        }
    }
    stList_destruct(l);

    ColumnPair *maxPair = stSortedSet_getLast(bestScoringAlignments);
    assert(maxPair != NULL);
    stSortedSet_remove(bestScoringAlignments, maxPair);
    assert(stSortedSet_getLast(bestScoringAlignments) != NULL);
    maxPair->pPair = stSortedSet_getLast(bestScoringAlignments);

    ColumnPair *cP = maxPair;
    stList *alignment = stList_construct();
    int64_t merges = 0;
    while (1) {
        assert(cP->pPair != NULL);
        while (--cP->yIndex > cP->pPair->yIndex) {
            stList_append(alignment, stList_get(seqYColumns, cP->yIndex));
        }
        while (--cP->xIndex > cP->pPair->xIndex) {
            stList_append(alignment, stList_get(seqXColumns, cP->xIndex));
        }
        cP = cP->pPair;
        if (cP == minPair) {
            break;
        }
        stList_append(alignment, progressiveMsa_merge(m, cP->aW));
        merges++;
    }
    (void)merges;
    stList_reverse(alignment);

    stSortedSet_destruct(bestScoringAlignments);
    cpSlab_freeAll(cpSlab);
    stList_destruct(seqXColumns);
    stList_destruct(seqYColumns);

    return alignment;
}

static ProgressiveMsa *progressiveMsa_run(stList *seqFrags, stList *multipleAlignedPairs, double matchGamma, stList *seqPairSimilarityScores) {
    ProgressiveMsa *m = progressiveMsa_construct(seqFrags, multipleAlignedPairs);

    seqPairSimilarityScores = stList_copy(seqPairSimilarityScores, NULL);
    stList_sort(seqPairSimilarityScores, (int(*)(const void *, const void *)) stIntTuple_cmpFn);

    stList *columnSequences = stList_construct();
    for (int64_t seq = 0; seq < stList_length(seqFrags); seq++) {
        int64_t len = m->seqOffsets[seq + 1] - m->seqOffsets[seq];
        stList *columnSequence = stList_construct2(len);
        int64_t base = m->seqOffsets[seq];
        for (int64_t pos = 0; pos < len; pos++) {
            stList_set(columnSequence, pos, &m->columnPool[base + pos]);
        }
        stList_append(columnSequences, columnSequence);
    }

    while (stList_length(seqPairSimilarityScores) > 0) {
        stIntTuple *seqPair = stList_pop(seqPairSimilarityScores);
        int64_t seqX = stIntTuple_get(seqPair, 1);
        int64_t seqY = stIntTuple_get(seqPair, 2);
        stList *seqXColumns = stList_get(columnSequences, seqX);
        stList *seqYColumns = stList_get(columnSequences, seqY);
        if (seqXColumns != seqYColumns) {
            stList *seqColumns = progressiveMsa_alignColumns(m, seqXColumns, seqYColumns, matchGamma);
            for(int64_t i=0; i<stList_length(columnSequences); i++) {
                stList *j = stList_get(columnSequences, i);
                if(j == seqXColumns || j == seqYColumns) {
                    stList_set(columnSequences, i, seqColumns);
                }
            }
        }
    }

    if(stList_length(columnSequences) > 0) {
        stList_destruct(stList_peek(columnSequences));
    }
    stList_destruct(columnSequences);
    stList_destruct(seqPairSimilarityScores);
    return m;
}

static stSet *progressiveMsa_toColumnSet(ProgressiveMsa *m) {
    stSet *columns = stSet_construct3((uint64_t(*)(const void *)) column_hashFn, (int(*)(const void *, const void *)) column_equalsFn,
                                      (void(*)(void *)) column_destruct);
    for (int64_t id = 0; id < m->columnNumber; id++) {
        if (m->isHead[id]) {
            /* Clone linked list of Column structs so stSet owns standalone heap nodes */
            Column *headClone = NULL, **tail = &headClone;
            for (Column *src = &m->columnPool[id]; src != NULL; src = src->nColumn) {
                Column * dst = st_malloc(sizeof(Column));
                dst->seqName = src->seqName;
                dst->position = src->position;
                dst->nColumn = NULL;
                *tail = dst;
                tail = &dst->nColumn;
            }
            stSet_insert(columns, headClone);
        }
    }
    return columns;
}

static stList *progressiveMsa_filterAlignedPairs(ProgressiveMsa *m, stList *multipleAlignedPairs) {
    int64_t n = m->columnNumber;
    int64_t *headId = st_malloc(sizeof(int64_t) * (size_t)(n + 1));
    for (int64_t id = 0; id < n; id++) {
        if (m->isHead[id]) {
            for (Column *c = &m->columnPool[id]; c != NULL; c = c->nColumn) {
                headId[progressiveMsa_id(m, c)] = id;
            }
        }
    }
    stList *filtered = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    while (stList_length(multipleAlignedPairs) > 0) {
        stIntTuple *mAP = stList_pop(multipleAlignedPairs);
        int64_t id1 = m->seqOffsets[stIntTuple_get(mAP, 1)] + stIntTuple_get(mAP, 2);
        int64_t id2 = m->seqOffsets[stIntTuple_get(mAP, 3)] + stIntTuple_get(mAP, 4);
        if (headId[id1] == headId[id2]) {
            stList_append(filtered, mAP);
        } else {
            stIntTuple_destruct(mAP);
        }
    }
    free(headId);
    stList_destruct(multipleAlignedPairs);
    return filtered;
}

static int64_t *progressiveMsa_getDistanceMatrix(ProgressiveMsa *m, stList *seqFrags, int64_t maxPairsToConsider) {
    /* Count total column-pairs; if <= maxPairsToConsider (virtually always true for 1e8), order does not affect counts! */
    int64_t totalPairs = 0;
    for (int64_t id = 0; id < m->columnNumber; id++) {
        if (m->isHead[id]) {
            int64_t deg = 0;
            for (Column *c = &m->columnPool[id]; c != NULL; c = c->nColumn) {
                deg++;
            }
            totalPairs += (deg * (deg - 1)) / 2;
            if (totalPairs > maxPairsToConsider) {
                break;
            }
        }
    }
    if (totalPairs > maxPairsToConsider) {
        stSet *set = progressiveMsa_toColumnSet(m);
        int64_t *dc = getDistanceMatrix(set, seqFrags, maxPairsToConsider);
        stSet_destruct(set);
        return dc;
    }
    int64_t seqNo = stList_length(seqFrags);
    int64_t *distanceCounts = st_calloc((size_t)(seqNo * seqNo), sizeof(int64_t));
    for (int64_t id = 0; id < m->columnNumber; id++) {
        if (!m->isHead[id]) continue;
        for (Column *c1 = &m->columnPool[id]; c1 != NULL; c1 = c1->nColumn) {
            int64_t seq1 = c1->seqName;
            char base1 = ((SeqFrag *) stList_get(seqFrags, seq1))->seq[c1->position];
            for (Column *c2 = c1->nColumn; c2 != NULL; c2 = c2->nColumn) {
                int64_t seq2 = c2->seqName;
                char base2 = ((SeqFrag *) stList_get(seqFrags, seq2))->seq[c2->position];
                if (base1 == base2) {
                    int64_t a = seq1 < seq2 ? seq1 : seq2, b = seq1 < seq2 ? seq2 : seq1;
                    distanceCounts[a * seqNo + b]++;
                } else {
                    int64_t a = seq1 > seq2 ? seq1 : seq2, b = seq1 > seq2 ? seq2 : seq1;
                    distanceCounts[a * seqNo + b]++;
                }
            }
        }
    }
    return distanceCounts;
}

stSet *getMultipleSequenceAlignmentProgressive(stList *seqFrags, stList *multipleAlignedPairs, double matchGamma, stList *seqPairSimilarityScores) {
    ProgressiveMsa *m = progressiveMsa_run(seqFrags, multipleAlignedPairs, matchGamma, seqPairSimilarityScores);
    stSet *columns = progressiveMsa_toColumnSet(m);
    progressiveMsa_destruct(m);
    return columns;
}

/*
 * Methods to extract consistent pairs.
 */

stList *filterMultipleAlignedPairs(stSet *columns, stList *multipleAlignedPairs) {
    /*
     * Processes the list of multipleAlignedPairs and places those that align pairs within the same column in a list which is
     * returned. Pairs that do not make the list are cleaned up, as is the input list.
     *
     * Positions are numbered as in the progressive merge, from the columns themselves, so the column each is in is an array lookup.
     */
    int64_t seqNumber = 0;
    stSetIterator *it = stSet_getIterator(columns);
    Column *c;
    while ((c = stSet_getNext(it)) != NULL) {
        for (Column *c2 = c; c2 != NULL; c2 = c2->nColumn) {
            seqNumber = c2->seqName + 1 > seqNumber ? c2->seqName + 1 : seqNumber;
        }
    }
    stSet_destructIterator(it);
    int64_t *seqOffsets = st_calloc(seqNumber + 1, sizeof(int64_t)); // first the length of each sequence, then the offsets
    it = stSet_getIterator(columns);
    while ((c = stSet_getNext(it)) != NULL) {
        for (Column *c2 = c; c2 != NULL; c2 = c2->nColumn) {
            seqOffsets[c2->seqName] = c2->position + 1 > seqOffsets[c2->seqName] ? c2->position + 1 : seqOffsets[c2->seqName];
        }
    }
    stSet_destructIterator(it);
    int64_t total = 0;
    for (int64_t seq = 0; seq <= seqNumber; seq++) {
        int64_t length = seqOffsets[seq];
        seqOffsets[seq] = total;
        total += length;
    }
    Column **positionsToColumns = st_calloc(total + 1, sizeof(Column *));
    it = stSet_getIterator(columns);
    while ((c = stSet_getNext(it)) != NULL) {
        for (Column *c2 = c; c2 != NULL; c2 = c2->nColumn) {
            positionsToColumns[seqOffsets[c2->seqName] + c2->position] = c;
        }
    }
    stSet_destructIterator(it);
    //Now walk through pairs
    stList *filteredMultipleAlignedPairs = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    while (stList_length(multipleAlignedPairs) > 0) {
        stIntTuple *mAP = stList_pop(multipleAlignedPairs);
        int64_t seq1 = stIntTuple_get(mAP, 1), pos1 = stIntTuple_get(mAP, 2);
        int64_t seq2 = stIntTuple_get(mAP, 3), pos2 = stIntTuple_get(mAP, 4);
        Column *c1 = seq1 < seqNumber && pos1 < seqOffsets[seq1 + 1] - seqOffsets[seq1] ? positionsToColumns[seqOffsets[seq1] + pos1] : NULL;
        Column *c2 = seq2 < seqNumber && pos2 < seqOffsets[seq2 + 1] - seqOffsets[seq2] ? positionsToColumns[seqOffsets[seq2] + pos2] : NULL;
        if (c1 == c2) {
            stList_append(filteredMultipleAlignedPairs, mAP);
        } else {
            stIntTuple_destruct(mAP);
        }
    }
    //Cleanup
    free(positionsToColumns);
    free(seqOffsets);
    stList_destruct(multipleAlignedPairs);
    return filteredMultipleAlignedPairs;
}

static int64_t getAlignmentScore(stList *alignedPairs, int64_t seqLength1, int64_t seqLength2) {
    /*
     * Gets the normalised average posterior probability that a position in the shorter of the two sequences is aligned to a match.
     */
    int64_t alignmentScore = 0;
    for (int64_t i = 0; i < stList_length(alignedPairs); i++) {
        stIntTuple *alignedPair = stList_get(alignedPairs, i);
        alignmentScore += stIntTuple_get(alignedPair, 0);
    }
    int64_t j = seqLength1 < seqLength2 ? seqLength1 : seqLength2;
    j = j == 0 ? 1 : j;
    double d = (double) alignmentScore / (j * PAIR_ALIGNMENT_PROB_1);
    d = d > 1.0 ? 1.0 : d;
    d = d < 0.0 ? 0.0 : d;
    return d * PAIR_ALIGNMENT_PROB_1;
}

static void convertAlignedPairsToMultipleAlignedPairs(stList *alignedPairs, stList *multipleAlignedPairs, int64_t sequence1, int64_t sequence2) {
    /*
     * Converts pairwise alignment matches to pairs with sequence indices, destroying the old pairs in the process.
     */
    while (stList_length(alignedPairs) > 0) {
        stIntTuple *alignedPair = (stIntTuple *) stList_pop(alignedPairs);
        stList_append(multipleAlignedPairs, stIntTuple_construct5(
        /* score */stIntTuple_get(alignedPair, 0), //(int64_t)(stIntTuple_getPosition(alignedPair, 0) * alignmentScore),
                /* seq 1 */sequence1, stIntTuple_get(alignedPair, 1),
                /* seq 2 */sequence2, stIntTuple_get(alignedPair, 2)));
        stIntTuple_destruct(alignedPair);
    }
    stList_destruct(alignedPairs);
}

static stList *convertMultipleAlignedPairsToAlignedPairs(stList *multipleAlignedPairs) {
    /*
     * Converts multiple alignment matches to pairs without sequence indices, destroying the old multiple pairs in the process.
     */
    stList *alignedPairs = stList_construct3(0, (void (*)(void *))stIntTuple_destruct);
    while (stList_length(multipleAlignedPairs) > 0) {
        stIntTuple *multipleAlignedPair = (stIntTuple *) stList_pop(multipleAlignedPairs);
        stList_append(alignedPairs, stIntTuple_construct3(
        /* score */stIntTuple_get(multipleAlignedPair, 0),
                stIntTuple_get(multipleAlignedPair, 2),
                stIntTuple_get(multipleAlignedPair, 4)));
        stIntTuple_destruct(multipleAlignedPair);
    }
    stList_destruct(multipleAlignedPairs);
    return alignedPairs;
}

static int64_t addMultipleAlignedPairs(StateMachine *sM, int64_t sequence1, int64_t sequence2, stList *seqFrags, stList *multipleAlignedPairs,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    /*
     * Computes a pairwise alignment and returns the pairwise match probabilities as tuples of (score, seq1, pos1, seq2, pos2).
     */
    SeqFrag *seqFrag1 = stList_get(seqFrags, sequence1);
    SeqFrag *seqFrag2 = stList_get(seqFrags, sequence2);
    stList *alignedPairs = getAlignedPairs(sM, seqFrag1->seq, seqFrag2->seq, pairwiseAlignmentBandingParameters,
            seqFrag1->leftEndId != seqFrag2->leftEndId, seqFrag1->rightEndId != seqFrag2->rightEndId);
    alignedPairs = reweightAlignedPairs2(alignedPairs, seqFrag1->length, seqFrag2->length, pairwiseAlignmentBandingParameters->gapGamma);
    int64_t distance = getAlignmentScore(alignedPairs, seqFrag1->length, seqFrag2->length);
    convertAlignedPairsToMultipleAlignedPairs(alignedPairs, multipleAlignedPairs, sequence1, sequence2);
    return distance;
}

typedef struct {
    int64_t seq1;
    int64_t seq2;
    int64_t distance;
    stList *alignedPairs;
} PairwiseAlignTaskItem;

static void computePairwiseAlignTaskItem(StateMachine *sM, stList *seqFrags,
        PairwiseAlignmentParameters *p, PairwiseAlignTaskItem *item) {
    SeqFrag *seqFrag1 = stList_get(seqFrags, item->seq1);
    SeqFrag *seqFrag2 = stList_get(seqFrags, item->seq2);
    stList *alignedPairs = getAlignedPairs(sM, seqFrag1->seq, seqFrag2->seq, p,
            seqFrag1->leftEndId != seqFrag2->leftEndId, seqFrag1->rightEndId != seqFrag2->rightEndId);
    alignedPairs = reweightAlignedPairs2(alignedPairs, seqFrag1->length, seqFrag2->length, p->gapGamma);
    item->distance = getAlignmentScore(alignedPairs, seqFrag1->length, seqFrag2->length);
    item->alignedPairs = alignedPairs;
}

static int g_cpecan_allow_inner_tasks = 1;

void cpecan_set_allow_inner_tasks(int allow) {
    g_cpecan_allow_inner_tasks = allow ? 1 : 0;
}

static void runPairwiseAlignTaskBatch(StateMachine *sM, stList *seqFrags,
        PairwiseAlignmentParameters *p, PairwiseAlignTaskItem *items, int64_t nItems,
        stList *chosenPairwiseAlignments, stList *multipleAlignedPairs) {
    if (nItems <= 0) {
        return;
    }
#if defined(_OPENMP)
    int64_t minTaskLen = g_cpecan_allow_inner_tasks ? 2048 : 16384;
    bool anyBig = false;
    if (nItems >= 2 && omp_in_parallel()) {
        for (int64_t i = 0; i < nItems; i++) {
            SeqFrag *sf1 = stList_get(seqFrags, items[i].seq1);
            SeqFrag *sf2 = stList_get(seqFrags, items[i].seq2);
            if ((sf1->length + sf2->length) >= minTaskLen) {
                anyBig = true;
                break;
            }
        }
    }
    if (anyBig) {
        for (int64_t i = 0; i < nItems; i++) {
            SeqFrag *sf1 = stList_get(seqFrags, items[i].seq1);
            SeqFrag *sf2 = stList_get(seqFrags, items[i].seq2);
            bool bigEnough = (sf1->length + sf2->length) >= minTaskLen;
            #pragma omp task firstprivate(i, sM, seqFrags, p, items) if(bigEnough)
            {
                computePairwiseAlignTaskItem(sM, seqFrags, p, &items[i]);
            }
        }
        #pragma omp taskwait
    } else
#endif
    {
        for (int64_t i = 0; i < nItems; i++) {
            computePairwiseAlignTaskItem(sM, seqFrags, p, &items[i]);
        }
    }
    for (int64_t i = 0; i < nItems; i++) {
        stList_append(chosenPairwiseAlignments,
                stIntTuple_construct3(items[i].distance, items[i].seq1, items[i].seq2));
        convertAlignedPairsToMultipleAlignedPairs(items[i].alignedPairs, multipleAlignedPairs,
                items[i].seq1, items[i].seq2);
    }
}

stList *makeAllPairwiseAlignments(StateMachine *sM, stList *seqFrags, PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters, stList **seqPairSimilarityScores) {
    /*
     * Generate the set of pairwise alignments between the sequences.
     */
    *seqPairSimilarityScores = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    stList *multipleAlignedPairs = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    int64_t seqNo = stList_length(seqFrags);
    int64_t totalPairs = (seqNo * (seqNo - 1)) / 2;
    if (totalPairs <= 0) {
        return multipleAlignedPairs;
    }
    PairwiseAlignTaskItem stackItems[64];
    PairwiseAlignTaskItem *items = totalPairs <= 64 ? stackItems : st_malloc(sizeof(PairwiseAlignTaskItem) * totalPairs);
    int64_t nItems = 0;
    for (int64_t seq1 = 0; seq1 < seqNo; seq1++) {
        for (int64_t seq2 = seq1 + 1; seq2 < seqNo; seq2++) {
            items[nItems].seq1 = seq1;
            items[nItems].seq2 = seq2;
            items[nItems].distance = 0;
            items[nItems].alignedPairs = NULL;
            nItems++;
        }
    }
    runPairwiseAlignTaskBatch(sM, seqFrags, pairwiseAlignmentBandingParameters,
            items, nItems, *seqPairSimilarityScores, multipleAlignedPairs);
    if (items != stackItems) {
        free(items);
    }
    return multipleAlignedPairs;
}

MultipleAlignment *makeAlignmentUsingAllPairs(StateMachine *sM, stList *seqFrags,
        bool useProgressiveMerging, float matchGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    /*
     * Generate a multiple alignment considering all pairs of sequences.
     */
    MultipleAlignment *mA = st_calloc(1, sizeof(MultipleAlignment));
    mA->alignedPairs = makeAllPairwiseAlignments(sM, seqFrags, pairwiseAlignmentBandingParameters, &mA->chosenPairwiseAlignments);
    if(stList_length(seqFrags) == 2 || useProgressiveMerging) { //Compute an optimum exactly without stSet hashtable!
        ProgressiveMsa *m = progressiveMsa_run(seqFrags, mA->alignedPairs, matchGamma, mA->chosenPairwiseAlignments);
        mA->alignedPairs = progressiveMsa_filterAlignedPairs(m, mA->alignedPairs);
        progressiveMsa_destruct(m);
        mA->columns = NULL;
    }
    else {
        mA->columns = getMultipleSequenceAlignment(seqFrags, mA->alignedPairs, matchGamma);
        mA->alignedPairs = filterMultipleAlignedPairs(mA->columns, mA->alignedPairs);
    }
    return mA;
}

void multipleAlignment_destruct(MultipleAlignment *mA) {
    stList_destruct(mA->alignedPairs);
    if (mA->columns != NULL) {
        stSet_destruct(mA->columns);
    }
    stList_destruct(mA->chosenPairwiseAlignments);
    free(mA);
}

///////////////////////////////
///////////////////////////////
///////////////////////////////
//Functions used for selecting which pairwise alignments to compute, so that fewer than n choose 2 pairs need
//be calculated to create a good alignment.
///////////////////////////////
///////////////////////////////
///////////////////////////////

static stIntTuple *makePairToAlign(int64_t seq1, int64_t seq2) {
    assert(seq1 != seq2);
    return seq1 < seq2 ? stIntTuple_construct2(seq1, seq2) : stIntTuple_construct2(seq2, seq1);
}

stIntTuple *getReferencePairwiseAlignmentsP(stList *l, int64_t i, int64_t j,
        stList *chosenPairsOfSequencesToAlign) {
    stIntTuple *seq = stList_get(l, (i + j)/2);
    int64_t k = stIntTuple_get(seq, 2);
    while(i < j) {
        int64_t m = stIntTuple_get(stList_get(l, i++), 2);
        if(m != k) {
            stList_append(chosenPairsOfSequencesToAlign, makePairToAlign(k, m));
        }
    }
    return seq;
}

stList *getReferencePairwiseAlignments(stList *seqFrags) {
    /*
     * Picks a set of pairwise alignments so that the resulting graph in which the sequences are the vertices
     * and the edges are the pairwise alignments is a single connected component.
     */
    stList *chosenPairsOfSequencesToAlign = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    if(stList_length(seqFrags) == 0) {
        return chosenPairsOfSequencesToAlign;
    }
    //Build list of sequences ordered by right end, then length.
    stList *l = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    for (int64_t i = 0; i < stList_length(seqFrags); i++) {
        SeqFrag *seqFrag = stList_get(seqFrags, i);
        stList_append(l, stIntTuple_construct3(seqFrag->rightEndId, seqFrag->length, i));
    }
    stList_sort(l, (int(*)(const void *, const void *)) stIntTuple_cmpFn);
    //Now pick a reference sequence for each common end-id and ensure every sequence with that id is aligned.
    int64_t endId = stIntTuple_get(stList_get(l, 0), 0);
    int64_t i=0;
    stList *l2 = stList_construct();
    for(int64_t j=1; j<stList_length(l); j++) {
        int64_t endId2 = stIntTuple_get(stList_get(l, j), 0);
        if(endId != endId2) {
            stList_append(l2, getReferencePairwiseAlignmentsP(l, i, j, chosenPairsOfSequencesToAlign));
            i = j;
            endId = endId2;
        }
    }
    stList_append(l2, getReferencePairwiseAlignmentsP(l, i, stList_length(l), chosenPairsOfSequencesToAlign));
    //Finally pick a reference from the set of reference sequences align the other reference sequences to it.
    getReferencePairwiseAlignmentsP(l2, 0, stList_length(l2), chosenPairsOfSequencesToAlign);
    stList_destruct(l2);
    stList_destruct(l);
    assert(stList_length(chosenPairsOfSequencesToAlign) == stList_length(seqFrags)-1);
    return chosenPairsOfSequencesToAlign;
}

stSortedSet *getReferencePairwiseAlignments2(stList *seqFrags) {
    /*
     * Same as above, but returns sorted set.
     */
    stList *l = getReferencePairwiseAlignments(seqFrags);
    stSortedSet *s = stList_getSortedSet(l, (int(*)(const void *, const void *)) stIntTuple_cmpFn);
    stList_setDestructor(l, NULL);
    stList_destruct(l);
    stSortedSet_setDestructor(s, (void(*)(void *)) stIntTuple_destruct);
    return s;
}

/*
 * Following functions used to for distance matrix calculated from MSA, represented as a set of columns.
 */

int64_t *getValue(int64_t seq1, int64_t seq2, int64_t *distanceCounts, int64_t seqNo) {
    return &distanceCounts[seq1 * seqNo + seq2];
}

int64_t *getSubs(int64_t seq1, int64_t seq2, int64_t *distanceCounts, int64_t seqNo) {
    return seq1 > seq2 ? getValue(seq1, seq2, distanceCounts, seqNo) : getValue(seq2, seq1, distanceCounts, seqNo);
}

int64_t *getNonSubs(int64_t seq1, int64_t seq2, int64_t *distanceCounts, int64_t seqNo) {
    return seq1 < seq2 ? getValue(seq1, seq2, distanceCounts, seqNo) : getValue(seq2, seq1, distanceCounts, seqNo);
}

double subsPerSite(int64_t seq1, int64_t seq2, int64_t *distanceCounts, int64_t seqNo) {
    /*
     * Returns subs/(subs + identity sites).
     */
    int64_t subs = *getSubs(seq1, seq2, distanceCounts, seqNo);
    int64_t identities = *getNonSubs(seq1, seq2, distanceCounts, seqNo);
    return (subs + identities == 0) ? 0.0 : subs / ((double) subs + identities);
}

int64_t *getDistanceMatrix(stSet *columns, stList *seqFrags, int64_t maxPairsToConsider) {
    /*
     * Builds a distance matrix from the deepest 'columnsToConsider' columns.
     * Return matrix has for each pair of seqs number of substitutions observed in the alignment
     * and number of identity sights, i.e. sights that have remained the same.
     * Stops calculating pairs when number of pairs of sequence positions compared exceeds maxPairsToConsider
     */
    int64_t *distanceCounts = st_calloc((int64_t) stList_length(seqFrags) * stList_length(seqFrags), sizeof(int64_t));
    stSetIterator *setIt = stSet_getIterator(columns);
    Column *c;
    int64_t seqNo = stList_length(seqFrags);
    int64_t pairsConsidered = 0;
    while ((c = stSet_getNext(setIt)) != NULL && pairsConsidered < maxPairsToConsider) {
        Column *c1 = c;
        do {
            int64_t seq1 = c1->seqName;
            char base1 = ((SeqFrag *) stList_get(seqFrags, seq1))->seq[c1->position];
            Column *c2 = c1->nColumn;
            while (c2 != NULL) {
                int64_t seq2 = c2->seqName;
                char base2 = ((SeqFrag *) stList_get(seqFrags, seq2))->seq[c2->position];
                (*(int64_t *) (base1 == base2 ? getNonSubs : getSubs)(seq1, seq2, distanceCounts, seqNo))++;
                c2 = c2->nColumn;
                pairsConsidered++;
            }
            c1 = c1->nColumn;
        } while (c1 != NULL);
    }
    stSet_destructIterator(setIt);
    return distanceCounts;
}

stGraph *makeAdjacencyList(int64_t *distanceCounts, int64_t seqNo, stSortedSet *chosenPairsOfSequencesToAlign) {
    /*
     * Creates a graph in which the seqs are the vertices and the edges are the chosen pairwise alignments, with
     * weights that are equal to the number of subs per site.
     */
    stGraph *g = stGraph_construct(seqNo);
    stSortedSetIterator *pairIt = stSortedSet_getIterator(chosenPairsOfSequencesToAlign);
    stIntTuple *pairToAlign;
    while ((pairToAlign = stSortedSet_getNext(pairIt)) != NULL) {
        int64_t seq1 = stIntTuple_get(pairToAlign, 0);
        int64_t seq2 = stIntTuple_get(pairToAlign, 1);
        stGraph_addEdge(g, seq1, seq2, subsPerSite(seq1, seq2, distanceCounts, seqNo));
    }
    stSortedSet_destructIterator(pairIt);
    return g;
}

int64_t getNextBestPair(int64_t seq1, int64_t *distanceCounts, int64_t seqNo,
        stSortedSet *chosenPairsOfSequencesToAlign) {
    /*
     * Selects the best next pairwise alignment for seq1 to compute, which we define as the alignment where the difference
     * between the current path of alignments and the predicted pairwise alignment distance is greatest.
     */
    //Do dijkstra's first
    stGraph *graph = makeAdjacencyList(distanceCounts, seqNo, chosenPairsOfSequencesToAlign);
    double *distances = stGraph_shortestPaths(graph, seq1);
    double maxGain = INT64_MIN;
    int64_t maxGainSeq = INT64_MAX;
    for (int64_t seq2 = 0; seq2 < seqNo; seq2++) {
        if (seq1 != seq2) {
            double gain = distances[seq2] - subsPerSite(seq1, seq2, distanceCounts, seqNo);
            // ties go by a hash of the pair, which spreads the choice over the sequences (the point of the coin
            // flip this replaces) without making it differ from one run to the next
            if (gain > maxGain || (gain == maxGain && pairHash(seq1, 0, seq2, 0) > pairHash(seq1, 0, maxGainSeq, 0))) {
                stIntTuple *pairToAlign = makePairToAlign(seq1, seq2);
                if (stSortedSet_search(chosenPairsOfSequencesToAlign, pairToAlign) == NULL) { //So that any pair is unique
                    maxGain = gain;
                    maxGainSeq = seq2;
                }
                stIntTuple_destruct(pairToAlign);
            }
        }
    }
    stGraph_destruct(graph);
    free(distances);
    return maxGainSeq;
}

MultipleAlignment *makeAlignment(StateMachine *sM, stList *seqFrags, int64_t spanningTrees, int64_t maxPairsToConsider,
        bool useProgressiveMerging, float matchGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    /*
     * Computes an MSA, making up to "spanningTrees"*no of seqs pairwise alignments.
     */
    int64_t seqNo = stList_length(seqFrags);
    if (spanningTrees * (seqNo - 1) >= (seqNo * (seqNo - 1)) / 2) { //Do all pairs if we can
        return makeAlignmentUsingAllPairs(sM, seqFrags, useProgressiveMerging, matchGamma, pairwiseAlignmentBandingParameters);
    }
    MultipleAlignment *mA = st_calloc(1, sizeof(MultipleAlignment));
    mA->alignedPairs = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct); //pairwise alignment pairs, with sequence indices
    stSortedSet *chosenPairwiseAlignmentsSet = getReferencePairwiseAlignments2(seqFrags);
    stSortedSetIterator *pairIt = stSortedSet_getIterator(chosenPairwiseAlignmentsSet);
    stIntTuple *pairToAlign;
    mA->chosenPairwiseAlignments = stList_construct3(0, (void (*)(void *))stIntTuple_destruct);
    {
        int64_t initCount = stSortedSet_size(chosenPairwiseAlignmentsSet);
        PairwiseAlignTaskItem stackInit[64];
        PairwiseAlignTaskItem *initItems = initCount <= 64 ? stackInit : st_malloc(sizeof(PairwiseAlignTaskItem) * initCount);
        int64_t nInit = 0;
        while ((pairToAlign = stSortedSet_getNext(pairIt)) != NULL) {
            initItems[nInit].seq1 = stIntTuple_get(pairToAlign, 0);
            initItems[nInit].seq2 = stIntTuple_get(pairToAlign, 1);
            initItems[nInit].distance = 0;
            initItems[nInit].alignedPairs = NULL;
            nInit++;
        }
        stSortedSet_destructIterator(pairIt);
        runPairwiseAlignTaskBatch(sM, seqFrags, pairwiseAlignmentBandingParameters,
                initItems, nInit, mA->chosenPairwiseAlignments, mA->alignedPairs);
        if (initItems != stackInit) {
            free(initItems);
        }
    }

    int64_t iteration = 0;
    //The first alignment of multiple aligned pairs is already consistent
    while (1) {
        if (stList_length(seqFrags) == 2 || useProgressiveMerging) {
            ProgressiveMsa *m = progressiveMsa_run(seqFrags, mA->alignedPairs, matchGamma, mA->chosenPairwiseAlignments);
            if (++iteration >= spanningTrees) {
                stSortedSet_destruct(chosenPairwiseAlignmentsSet);
                mA->alignedPairs = progressiveMsa_filterAlignedPairs(m, mA->alignedPairs);
                progressiveMsa_destruct(m);
                mA->columns = NULL;
                return mA;
            }
            int64_t *distanceCounts = progressiveMsa_getDistanceMatrix(m, seqFrags, maxPairsToConsider);
            progressiveMsa_destruct(m);
            {
                PairwiseAlignTaskItem stackIter[64];
                PairwiseAlignTaskItem *iterItems = seqNo <= 64 ? stackIter : st_malloc(sizeof(PairwiseAlignTaskItem) * (seqNo > 0 ? seqNo : 1));
                int64_t nIter = 0;
                for (int64_t seq = 0; seq < stList_length(seqFrags); seq++) {
                    int64_t otherSeq = getNextBestPair(seq, distanceCounts, seqNo, chosenPairwiseAlignmentsSet);
                    if (otherSeq != INT64_MAX) {
                        assert(seq != otherSeq);
                        stIntTuple *pairToAlign = makePairToAlign(seq, otherSeq);
                        assert(stSortedSet_search(chosenPairwiseAlignmentsSet, pairToAlign) == NULL);
                        stSortedSet_insert(chosenPairwiseAlignmentsSet, pairToAlign);
                        iterItems[nIter].seq1 = seq;
                        iterItems[nIter].seq2 = otherSeq;
                        iterItems[nIter].distance = 0;
                        iterItems[nIter].alignedPairs = NULL;
                        nIter++;
                    }
                }
                runPairwiseAlignTaskBatch(sM, seqFrags, pairwiseAlignmentBandingParameters,
                        iterItems, nIter, mA->chosenPairwiseAlignments, mA->alignedPairs);
                if (iterItems != stackIter) {
                    free(iterItems);
                }
            }
            free(distanceCounts);
        } else {
            mA->columns = getMultipleSequenceAlignment(seqFrags, mA->alignedPairs, matchGamma);
            if (++iteration >= spanningTrees) {
                stSortedSet_destruct(chosenPairwiseAlignmentsSet);
                mA->alignedPairs = filterMultipleAlignedPairs(mA->columns, mA->alignedPairs);
                return mA;
            }
            int64_t *distanceCounts = getDistanceMatrix(mA->columns, seqFrags, maxPairsToConsider);
            stSet_destruct(mA->columns);
            {
                PairwiseAlignTaskItem stackIter[64];
                PairwiseAlignTaskItem *iterItems = seqNo <= 64 ? stackIter : st_malloc(sizeof(PairwiseAlignTaskItem) * (seqNo > 0 ? seqNo : 1));
                int64_t nIter = 0;
                for (int64_t seq = 0; seq < stList_length(seqFrags); seq++) {
                    int64_t otherSeq = getNextBestPair(seq, distanceCounts, seqNo, chosenPairwiseAlignmentsSet);
                    if (otherSeq != INT64_MAX) {
                        assert(seq != otherSeq);
                        stIntTuple *pairToAlign = makePairToAlign(seq, otherSeq);
                        assert(stSortedSet_search(chosenPairwiseAlignmentsSet, pairToAlign) == NULL);
                        stSortedSet_insert(chosenPairwiseAlignmentsSet, pairToAlign);
                        iterItems[nIter].seq1 = seq;
                        iterItems[nIter].seq2 = otherSeq;
                        iterItems[nIter].distance = 0;
                        iterItems[nIter].alignedPairs = NULL;
                        nIter++;
                    }
                }
                runPairwiseAlignTaskBatch(sM, seqFrags, pairwiseAlignmentBandingParameters,
                        iterItems, nIter, mA->chosenPairwiseAlignments, mA->alignedPairs);
                if (iterItems != stackIter) {
                    free(iterItems);
                }
            }
            free(distanceCounts);
        }
    }
    return NULL;
}

/*
 * This is a pairwise expected accuracy alignment function that uses the multiple alignment code, kind of odd.
 * Destroys input list of aligned pairs in process.
 */
stList *filterPairwiseAlignmentToMakePairsOrdered(stList *alignedPairs, const char *seqX, const char *seqY, float matchGamma) {
    //Convert to multiple alignment pairs
    stList *multipleAlignedPairs = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    convertAlignedPairsToMultipleAlignedPairs(alignedPairs, multipleAlignedPairs, 0, 1);

    //Calculate optimum alignment
    stList *seqFrags = stList_construct3(0, (void(*)(void *)) seqFrag_destruct);
    stList_append(seqFrags, seqFrag_construct(seqX, 0, 0));
    stList_append(seqFrags, seqFrag_construct(seqY, 0, 0));
    stList *seqPairSimilarityScores = stList_construct3(0, (void(*)(void *)) stIntTuple_destruct);
    stList_append(seqPairSimilarityScores, stIntTuple_construct3(0.0, 0, 1));
    //stSet *columns = getMultipleSequenceAlignment(seqFrags, multipleAlignedPairs, matchGamma);
    stSet *columns = getMultipleSequenceAlignmentProgressive(seqFrags, multipleAlignedPairs, matchGamma, seqPairSimilarityScores);

    //Now filter multiple align pairs to get those consistent with the alignment
    multipleAlignedPairs = filterMultipleAlignedPairs(columns, multipleAlignedPairs);

    //Now finally walk back to aligned pairs format.
    alignedPairs = convertMultipleAlignedPairsToAlignedPairs(multipleAlignedPairs);

    //Cleanup
    stSet_destruct(columns);
    stList_destruct(seqFrags);
    stList_destruct(seqPairSimilarityScores);

    return alignedPairs;
}

