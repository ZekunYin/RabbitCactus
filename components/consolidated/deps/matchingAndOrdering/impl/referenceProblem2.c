/*
 * referenceProblem2.c
 *
 *  Created on: 15 Jan 2013
 *      Author: benedictpaten
 */

#include "stReferenceProblem2.h"
#include "sonLib.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/*
 * Adjacency list structure/edge structure
 */

refEdge refEdge_construct(int64_t to, double weight) {
    refEdge e;
    e.to = to;
    e.weight = weight;
    return e;
}

int64_t refEdge_to(refEdge *e) {
    return e->to;
}

double refEdge_weight(refEdge *e) {
    return e->weight;
}

static refEdge *refEdge_copy(refEdge *e) {
    refEdge *e2 = st_malloc(sizeof(refEdge));
    *e2 = *e;
    return e2;
}

static int refEdge_cmpByNode(refEdge *e1, refEdge *e2) {
    return e1->to > e2->to ? 1 : (e1->to < e2->to ? -1 : 0);
}

static int refEdge_cmpByWeight(refEdge *e1, refEdge *e2) {
    return e1->weight > e2->weight ? 1 : (e1->weight < e2->weight ? -1 : refEdge_cmpByNode(e1, e2));
}

static int refEdge_cmpByReferencePosition(refEdge *e1, refEdge *e2, refOrdering *ref) {
    return reference_cmp(ref, refEdge_to(e1), refEdge_to(e2));
}

typedef struct {
    refEdge  *data;     /* Contiguous edges (to, weight) */
    int32_t  *ht;       /* Flat open-addressing hash table (index in data[], -1=empty) when len > 32 */
    uint32_t  len;
    uint32_t  cap;
    uint32_t  htMask;   /* (htSize - 1) if ht != NULL, else 0 */
} RefEdgeVec;

struct _refAdjList {
    RefEdgeVec *vecs;
    int64_t     nodeNumber;
};

static inline uint32_t refEdgeVec_hash(int64_t k) {
    uint64_t x = (uint64_t) k * 11400714819323198485ULL;
    return (uint32_t) (x ^ (x >> 32));
}

static inline int32_t refEdgeVec_find(const RefEdgeVec *v, int64_t to) {
    if (v->ht == NULL) {
        const refEdge *d = v->data;
        const uint32_t n = v->len;
        for (uint32_t i = 0; i < n; i++) {
            if (d[i].to == to) return (int32_t) i;
        }
        return -1;
    }
    const uint32_t mask = v->htMask;
    uint32_t slot = refEdgeVec_hash(to) & mask;
    const int32_t *ht = v->ht;
    const refEdge *d = v->data;
    for (;;) {
        int32_t idx = ht[slot];
        if (idx < 0) return -1;
        if (d[idx].to == to) return idx;
        slot = (slot + 1u) & mask;
    }
}

static void refEdgeVec_rebuildHt(RefEdgeVec *v) {
    uint32_t htSize = 64u;
    const uint32_t minNeed = (v->cap > v->len ? v->cap : v->len) * 2u;
    while (htSize < minNeed) htSize <<= 1;
    int32_t *ht = (int32_t *) st_malloc((size_t) htSize * sizeof(int32_t));
    memset(ht, 0xFF, (size_t) htSize * sizeof(int32_t));
    const uint32_t mask = htSize - 1u;
    const refEdge *d = v->data;
    const uint32_t n = v->len;
    for (uint32_t i = 0; i < n; i++) {
        uint32_t slot = refEdgeVec_hash(d[i].to) & mask;
        while (ht[slot] >= 0) slot = (slot + 1u) & mask;
        ht[slot] = (int32_t) i;
    }
    free(v->ht);
    v->ht = ht;
    v->htMask = mask;
}

refAdjList *refAdjList_construct(int64_t nodeNumber) {
    refAdjList *aL = st_malloc(sizeof(refAdjList));
    aL->nodeNumber = nodeNumber;
    aL->vecs = st_calloc((size_t) (nodeNumber * 2), sizeof(RefEdgeVec));
    return aL;
}

void refAdjList_destruct(refAdjList *aL) {
    const int64_t total = 2 * aL->nodeNumber;
    for (int64_t i = 0; i < total; i++) {
        free(aL->vecs[i].data);
        free(aL->vecs[i].ht);
    }
    free(aL->vecs);
    free(aL);
}

int64_t refAdjList_getNodeNumber(refAdjList *aL) {
    return aL->nodeNumber;
}

static inline void checkN(int64_t n, int64_t nodeNumber) {
    assert(n <= nodeNumber);
    assert(n != 0);
    assert(n >= -nodeNumber);
    (void) nodeNumber;
}

static inline int64_t convertN(refAdjList *aL, int64_t n) {
    checkN(n, aL->nodeNumber);
    int64_t i = (n < 0 ? -n : n + aL->nodeNumber) - 1;
    assert(i >= 0);
    assert(i < 2 * aL->nodeNumber);
    return i;
}

double refAdjList_getWeight(refAdjList *aL, int64_t n1, int64_t n2) {
    checkN(n2, aL->nodeNumber);
    const RefEdgeVec *v = &aL->vecs[convertN(aL, n1)];
    int32_t idx = refEdgeVec_find(v, n2);
    return idx < 0 ? 0.0 : v->data[idx].weight;
}

static void refAdjList_setWeightP(refAdjList *aL, int64_t n1, int64_t n2, double weight, bool addToWeight) {
    RefEdgeVec *v = &aL->vecs[convertN(aL, n1)];
    checkN(n2, aL->nodeNumber);
    int32_t idx = refEdgeVec_find(v, n2);
    if (idx >= 0) {
        v->data[idx].weight = addToWeight ? (v->data[idx].weight + weight) : weight;
        return;
    }
    if (v->len == v->cap) {
        uint32_t newCap = v->cap ? (v->cap * 2u) : 4u;
        v->data = (refEdge *) st_realloc(v->data, (size_t) newCap * sizeof(refEdge));
        v->cap = newCap;
    }
    uint32_t newIdx = v->len++;
    v->data[newIdx].to = n2;
    v->data[newIdx].weight = weight;
    if (v->len > 32u) {
        if (v->ht == NULL || (v->len * 2u) > (v->htMask + 1u)) {
            refEdgeVec_rebuildHt(v);
        } else {
            uint32_t slot = refEdgeVec_hash(n2) & v->htMask;
            while (v->ht[slot] >= 0) slot = (slot + 1u) & v->htMask;
            v->ht[slot] = (int32_t) newIdx;
        }
    }
}

void refAdjList_setWeight(refAdjList *aL, int64_t n1, int64_t n2, double weight) {
    refAdjList_setWeightP(aL, n1, n2, weight, 0);
    refAdjList_setWeightP(aL, n2, n1, weight, 0);
}

void refAdjList_addToWeight(refAdjList *aL, int64_t n1, int64_t n2, double weight) {
    refAdjList_setWeightP(aL, n1, n2, weight, 1);
    refAdjList_setWeightP(aL, n2, n1, weight, 1);
}

refAdjListIt adjList_getEdgeIt(refAdjList *aL, int64_t node) {
    const RefEdgeVec *v = &aL->vecs[convertN(aL, node)];
    refAdjListIt it;
    it.edges = v->data;
    it.idx = 0u;
    it.len = v->len;
    return it;
}

refEdge refAdjListIt_getNext(refAdjListIt *it) {
    if (it->idx < it->len) {
        return it->edges[it->idx++];
    }
    refEdge e;
    e.to = INT64_MAX;
    e.weight = INT64_MAX;
    return e;
}

void refAdjListIt_destruct(refAdjListIt *it) {
    (void) it;
}

long double refAdjList_getWeightOfIncidentEdges(refAdjList *aL, int64_t n) {
    long double score = 0.0;
    const RefEdgeVec *v = &aL->vecs[convertN(aL, n)];
    const refEdge *d = v->data;
    const uint32_t len = v->len;
    for (uint32_t k = 0; k < len; k++) {
        score += (d[k].to == n ? 2 : 1) * d[k].weight; //Doubles weight of self edges.
    }
    return score;
}

long double refAdjList_getMaxPossibleScore(refAdjList *aL) {
    long double score = 0.0;
    for (int64_t n = 1; n <= refAdjList_getNodeNumber(aL); n++) {
        score += refAdjList_getWeightOfIncidentEdges(aL, n);
        score += refAdjList_getWeightOfIncidentEdges(aL, -n);
    }
    return score / 2.0;
}

int64_t refAdjList_getNumberOfIncidentEdges(refAdjList *aL, int64_t n) {
    return (int64_t) aL->vecs[convertN(aL, n)].len;
}

int64_t refAdjList_getNumberOfWeights(refAdjList *aL) {
    int64_t weights = 0;
    for (int64_t n = 1; n <= refAdjList_getNodeNumber(aL); n++) {
        weights += refAdjList_getNumberOfIncidentEdges(aL, n);
        weights += refAdjList_getNumberOfIncidentEdges(aL, -n);
    }
    return weights / 2.0;
}

/*double calculateZScore(int64_t n, int64_t m, int64_t k, double theta) {
 assert(theta <= 1.0);
 assert(theta >= 0.0);
 if (theta == 0.0) {
 return ((double) n) * m;
 }
 double beta = 1.0 - theta;
 return ((1.0 - pow(beta, n)) / theta) * pow(beta, k) * ((1.0 - pow(beta, m)) / theta);
 }*/

/*
 * Insertion point
 */

typedef struct _insertPoint insertPoint;

struct _insertPoint {
    int64_t node;
    int64_t adjNode;
    bool previous;
    long double score;
    bool equivalentInsertPoints;
};

static insertPoint *insertPoint_construct(int64_t node, int64_t adjNode, bool previous, long double score,
        bool equivalentInsertPoints) {
    insertPoint *iP = st_malloc(sizeof(insertPoint));
    iP->node = node;
    iP->adjNode = adjNode;
    iP->score = score;
    iP->previous = previous;
    iP->equivalentInsertPoints = equivalentInsertPoints;
    return iP;
}

static int64_t insertPoint_node(insertPoint *iP) {
    return iP->node;
}

static int64_t insertPoint_adjNode(insertPoint *iP) {
    return iP->adjNode;
}

static long double insertPoint_score(insertPoint *iP) {
    return iP->score;
}

static double insertPoint_previous(insertPoint *iP) {
    return iP->previous;
}

static int insertPoint_cmp(insertPoint *iP1, insertPoint *iP2, refOrdering *ref) {
    return reference_cmp(ref, insertPoint_adjNode(iP1), insertPoint_adjNode(iP2));
}

/*
 * Reference structure
 */

typedef struct _referenceTerm referenceTerm;

struct _referenceTerm {
    referenceTerm *first, *pTerm, *nTerm;
    int64_t node;
    int64_t index;
};

struct _reference {
    int64_t nodeNumber;
    referenceTerm **nodesInGraph;
    stList *referenceIntervals;
};

refOrdering *reference_construct(int64_t estimatedNodeNumber) {
    refOrdering *ref = st_malloc(sizeof(refOrdering));
    ref->nodeNumber = estimatedNodeNumber;
    ref->nodesInGraph = st_calloc(estimatedNodeNumber, sizeof(referenceTerm *));
    ref->referenceIntervals = stList_construct();
    return ref;
}

void reference_destruct(refOrdering *ref) {
    for(int64_t i=0; i<ref->nodeNumber; i++) {
        if(ref->nodesInGraph[i] != NULL) {
            free(ref->nodesInGraph[i]);
        }
    }
    free(ref->nodesInGraph);
    stList_destruct(ref->referenceIntervals);
    free(ref);
}

static referenceTerm *reference_getTerm(refOrdering *ref, int64_t n) {
    assert(llabs(n) <= ref->nodeNumber);
    assert(llabs(n)-1 >= 0);
    return ref->nodesInGraph[llabs(n)-1]; 
}

void reference_insertNodeP(refOrdering *ref, referenceTerm *rT) {
    while(llabs(rT->node) > ref->nodeNumber) { //Expand array if necessary.
        int64_t newNodeNumber = 2 * ref->nodeNumber + 1;
        ref->nodesInGraph = st_realloc(ref->nodesInGraph, newNodeNumber * sizeof(referenceTerm *));
        for(int64_t i=ref->nodeNumber; i<newNodeNumber; i++) {
            ref->nodesInGraph[i] = NULL;
        }
        ref->nodeNumber = newNodeNumber;
    }
    assert(reference_getTerm(ref, rT->node) == NULL);
    ref->nodesInGraph[llabs(rT->node)-1] = rT;
}

void reference_makeNewInterval(refOrdering *ref, int64_t firstNode, int64_t lastNode) {
    assert(!reference_inGraph(ref, firstNode));
    assert(!reference_inGraph(ref, lastNode));
    referenceTerm *rTF = st_malloc(sizeof(referenceTerm)), *rTL = st_malloc(sizeof(referenceTerm));
    rTF->node = firstNode;
    rTL->node = lastNode;
    rTF->nTerm = rTL;
    rTL->pTerm = rTF;
    rTF->pTerm = NULL;
    rTL->nTerm = NULL;
    rTF->first = rTF;
    rTL->first = rTF;
    rTF->index = 0;
    rTL->index = INT64_MAX; //This forces the rebalancing code to be exercised.
    reference_insertNodeP(ref, rTF);
    reference_insertNodeP(ref, rTL);
    stList_append(ref->referenceIntervals, rTF);
}

void reference_removeIntervals(refOrdering *ref, stSortedSet *firstNodesOfIntervalsToRemove) {
    stList *updatedReferenceIntervals = stList_construct();
    for(int64_t i=0;i<stList_length(ref->referenceIntervals); i++) {
        int64_t node = reference_getFirstOfInterval(ref, i);
        referenceTerm *rT = reference_getTerm(ref, node);
        assert(rT != NULL);
        stIntTuple *j = stIntTuple_construct1(node);
        if(stSortedSet_search(firstNodesOfIntervalsToRemove, j) == NULL) { //It is not in the list of intervals to delete,
            //so we add it to the list of intervals to keep
            stList_append(updatedReferenceIntervals, reference_getTerm(ref, node));
        }
        else {
            //Release the term from the node array
            assert(rT->pTerm == NULL);
            while(rT != NULL) {
                ref->nodesInGraph[llabs(rT->node)-1] = NULL;
                referenceTerm *rTP = rT;
                rT = rT->nTerm;
                assert(rT == NULL || rT->pTerm == rTP);
                free(rTP);
           }
        }
        stIntTuple_destruct(j);
    }
    stList_destruct(ref->referenceIntervals);
    ref->referenceIntervals = updatedReferenceIntervals;
}

void reference_insertNode(refOrdering *ref, int64_t pNode, int64_t node) {
    referenceTerm *rT = st_malloc(sizeof(referenceTerm)), *rTP;
    rT->node = node;
    rTP = reference_getTerm(ref, pNode);
    assert(rTP != NULL);
    rT->nTerm = rTP->nTerm;
    assert(rT->nTerm != NULL);
    rT->pTerm = rTP;
    rTP->nTerm = rT;
    rT->nTerm->pTerm = rT;
    rT->first = rTP->first;
    reference_insertNodeP(ref, rT);
    //Deal with indices
    assert(rT->nTerm->index - rTP->index >= 1);
    if (rT->nTerm->index - rTP->index == 1) { //Need to rebalance
        //Work out the length of the chain
        referenceTerm *rT2 = rTP->first;
        int64_t length = 0;
        while (rT2 != NULL) {
            length++;
            rT2 = rT2->nTerm;
        }
        //Now give every one equi-distant labels.
        assert(length > 1);
        st_logDebug("Rebalancing a reference string with %" PRIi64 " elements\n", length);
        int64_t spacer = INT64_MAX / (length - 1);
        assert(spacer > 0);
        rT2 = rTP->first;
        rT2->index = 0;
        while (rT2->nTerm != NULL) {
            rT2->nTerm->index = rT2->index + spacer;
            rT2 = rT2->nTerm;
        }
    }
    assert(rT->nTerm->index - rTP->index > 1);
    rT->index = rTP->index + (rT->nTerm->index - rTP->index) / 2;
}

static void reference_insertNode2(refOrdering *ref, insertPoint *iP) {
    reference_insertNode(ref,
            insertPoint_previous(iP) ? insertPoint_adjNode(iP) : reference_getPrevious(ref, insertPoint_adjNode(iP)),
            insertPoint_node(iP));
}

static void reference_removeNode(refOrdering *ref, int64_t n) {
    referenceTerm *rT = reference_getTerm(ref, n);
    assert(rT != NULL);
    if (rT->pTerm == NULL || rT->nTerm == NULL) {
        return;
    }
    ref->nodesInGraph[llabs(n)-1] = NULL;
    rT->nTerm->pTerm = rT->pTerm;
    rT->pTerm->nTerm = rT->nTerm;
    free(rT);
}

bool reference_inGraph(refOrdering *ref, int64_t n) {
    return llabs(n) <= ref->nodeNumber && reference_getTerm(ref, n) != NULL;
}

int64_t reference_getFirstOfInterval(refOrdering *ref, int64_t interval) {
    return ((referenceTerm *) stList_get(ref->referenceIntervals, interval))->node;
}

int64_t reference_getIntervalNumber(refOrdering *ref) {
    return stList_length(ref->referenceIntervals);
}

int64_t reference_getFirst(refOrdering *ref, int64_t n) {
    assert(reference_inGraph(ref, n));
    return reference_getTerm(ref, n)->first->node;
}

int64_t reference_getPrevious(refOrdering *ref, int64_t n) {
    assert(reference_inGraph(ref, n));
    referenceTerm *rT = reference_getTerm(ref, n);
    return rT->pTerm != NULL ? rT->pTerm->node : INT64_MAX;
}

bool reference_getOrientation(refOrdering *ref, int64_t n) {
    assert(reference_inGraph(ref, n));
    return reference_getTerm(ref, n)->node == n;
}

int64_t reference_getNext(refOrdering *ref, int64_t n) {
    assert(reference_inGraph(ref, n));
    referenceTerm *rT = reference_getTerm(ref, n);
    return rT->nTerm != NULL ? rT->nTerm->node : INT64_MAX;
}

int64_t reference_getLast(refOrdering *ref, int64_t n) {
    assert(reference_inGraph(ref, n));
    while (reference_getNext(ref, n) != INT64_MAX) {
        n = reference_getNext(ref, n);
    }
    return n;
}

bool reference_isConsistent(refOrdering *ref, int64_t m, int64_t n) {
    if(reference_getFirst(ref, m) == reference_getFirst(ref,
            n)) {
        if(!reference_getOrientation(ref, m)) {
            return reference_getOrientation(ref, n) && reference_cmp(ref, m, n) == -1;
        }
        return !reference_getOrientation(ref, n) && reference_cmp(ref, n, m) == -1;
    }
    return 0;
}

int reference_cmp(refOrdering *ref, int64_t n1, int64_t n2) {
    referenceTerm *rT1 = reference_getTerm(ref, n1), *rT2 = reference_getTerm(ref, n2);
    assert(rT1 != NULL);
    assert(rT2 != NULL);
    if (rT1->first != rT2->first) {
        return rT1->first > rT2->first ? 1 : -1;
    }
    return rT1->index > rT2->index ? 1 : rT1->index < rT2->index ? -1 : 0;
}

int64_t reference_getRemainingIntervalLength(refOrdering *ref, int64_t n) {
    int64_t j=0;
    while(n != INT64_MAX) {
        j++;
        n = reference_getNext(ref, n);
    }
    return j;
}

void reference_log(refOrdering *ref) {
    st_logInfo("Logging reference with %" PRIi64 " intervals\n", reference_getIntervalNumber(ref));
    for (int64_t i = 0; i < reference_getIntervalNumber(ref); i++) {
        st_logInfo("Interval %" PRIi64 ", nodes:", i);
        int64_t n = reference_getFirstOfInterval(ref, i);
        while (n != INT64_MAX) {
            st_logInfo(" %" PRIi64 ", ", n);
            n = reference_getNext(ref, n);
        }
        st_logInfo("\n");
    }
}

static void setFirstPointer(referenceTerm *term, referenceTerm *firstTerm) {
    assert(firstTerm->pTerm == NULL);
    assert(firstTerm->first == firstTerm);
    do {
        term->first = firstTerm;
        term = term->nTerm;
    } while(term != NULL);
}

void reference_translocateIntervals(refOrdering *ref, int64_t pNode1, int64_t nNode2) {
    referenceTerm *pNode1Term = reference_getTerm(ref, pNode1);
    assert(pNode1Term != NULL);
    referenceTerm *nNode1Term = pNode1Term->nTerm;
    assert(nNode1Term != NULL); //pNode1 is not a stub end.
    referenceTerm *nNode2Term = reference_getTerm(ref, nNode2);
    referenceTerm *pNode2Term = nNode2Term->pTerm;
    assert(pNode2Term != NULL); //nNode2 is not a stub end.
    //The critical translocation lines
    pNode1Term->nTerm = nNode2Term;
    nNode2Term->pTerm = pNode1Term;
    pNode2Term->nTerm = nNode1Term;
    nNode1Term->pTerm = pNode2Term;
    //Correct the "first" pointers.
    assert(nNode1Term->first == pNode1Term->first);
    assert(nNode2Term->first == pNode2Term->first);
    setFirstPointer(nNode1Term, pNode2Term->first);
    setFirstPointer(nNode2Term, pNode1Term->first);
}

void reference_splitInterval(refOrdering *ref, int64_t pNode, int64_t stub1, int64_t stub2) {
    assert(reference_getNext(ref, pNode) != INT64_MAX);
    assert(!reference_inGraph(ref, stub1));
    assert(!reference_inGraph(ref, stub2));
    assert(stub1 != stub2);
    reference_makeNewInterval(ref, stub2, stub1);
    reference_translocateIntervals(ref, pNode, stub1);
}

/*
 * Returns the integer value of the absolute highest valued node in the reference.
 */
int64_t reference_getMaximumNode(refOrdering *ref) {
	int64_t maxNode = INT64_MIN;
	for(int64_t interval=0; interval<reference_getIntervalNumber(ref); interval++) {
		int64_t node = reference_getFirstOfInterval(ref, interval);
		while(node != INT64_MAX) {
			if(llabs(node) > maxNode) {
				maxNode = llabs(node);
			}
			node = reference_getNext(ref, node);
		}
	}
	assert(maxNode != INT64_MAX);
	return maxNode;
}

/*
 * Reference algorithm (Mode 1A byte-exact flat zero-malloc fast path)
 */

typedef struct {
    referenceTerm *first;
    int64_t        index;
    referenceTerm *term;
    int64_t        to;
    double         weight;
} FlatRelEdge;

typedef struct {
    referenceTerm *first;
    int64_t        index;
    referenceTerm *term;
    int64_t        adjNode;
    double         edgeWeight;
    long double    score;
    bool           previous;
    bool           equivalentInsertPoints;
} FlatInsertPoint;

static inline bool flatRelEdgeLess(const FlatRelEdge *a, const FlatRelEdge *b) {
    if (a->first != b->first) return a->first < b->first;
    return a->index < b->index;
}

static void sortFlatRelEdges(FlatRelEdge *arr, size_t n) {
    if (n <= 1) return;
    if (n <= 24) {
        for (size_t i = 1; i < n; i++) {
            FlatRelEdge key = arr[i];
            size_t j = i;
            while (j > 0 && flatRelEdgeLess(&key, &arr[j - 1])) {
                arr[j] = arr[j - 1];
                j--;
            }
            arr[j] = key;
        }
        return;
    }
    /* Iterative quicksort with median-of-3 pivot + insertion sort cutoff (zero heap allocation!) */
    size_t loStack[64], hiStack[64];
    int sp = 0;
    loStack[0] = 0;
    hiStack[0] = n;
    while (sp >= 0) {
        size_t lo = loStack[sp];
        size_t hi = hiStack[sp];
        sp--;
        while (hi - lo > 24) {
            size_t mid = lo + ((hi - lo) >> 1);
            size_t last = hi - 1;
            if (flatRelEdgeLess(&arr[mid], &arr[lo]))   { FlatRelEdge t = arr[lo];   arr[lo]   = arr[mid];  arr[mid]  = t; }
            if (flatRelEdgeLess(&arr[last], &arr[lo]))  { FlatRelEdge t = arr[lo];   arr[lo]   = arr[last]; arr[last] = t; }
            if (flatRelEdgeLess(&arr[last], &arr[mid])) { FlatRelEdge t = arr[mid];  arr[mid]  = arr[last]; arr[last] = t; }
            FlatRelEdge pivot = arr[mid];
            /* Move pivot to hi-2 */
            arr[mid] = arr[hi - 2];
            arr[hi - 2] = pivot;
            size_t i = lo;
            size_t j = hi - 2;
            for (;;) {
                while (flatRelEdgeLess(&arr[++i], &pivot)) {}
                while (j > lo && flatRelEdgeLess(&pivot, &arr[--j])) {}
                if (i >= j) break;
                FlatRelEdge t = arr[i]; arr[i] = arr[j]; arr[j] = t;
            }
            arr[hi - 2] = arr[i];
            arr[i] = pivot;
            size_t leftLen = i - lo;
            size_t rightLen = hi - (i + 1);
            /* Push larger partition first so stack depth <= log2(n) */
            if (leftLen > rightLen) {
                if (leftLen > 1) { sp++; loStack[sp] = lo; hiStack[sp] = i; }
                lo = i + 1;
            } else {
                if (rightLen > 1) { sp++; loStack[sp] = i + 1; hiStack[sp] = hi; }
                hi = i;
            }
        }
        for (size_t i = lo + 1; i < hi; i++) {
            FlatRelEdge key = arr[i];
            size_t j = i;
            while (j > lo && flatRelEdgeLess(&key, &arr[j - 1])) {
                arr[j] = arr[j - 1];
                j--;
            }
            arr[j] = key;
        }
    }
}

static size_t collectRelevantEdgesFlat(refAdjList *aL, refOrdering *ref, int64_t n,
                                       FlatRelEdge *stackBuf, size_t stackCap,
                                       FlatRelEdge **outPtr, bool *outHeap) {
    const RefEdgeVec *v = &aL->vecs[convertN(aL, n)];
    const uint32_t deg = v->len;
    if (deg == 0) {
        *outPtr = stackBuf;
        *outHeap = false;
        return 0;
    }
    FlatRelEdge *buf = stackBuf;
    bool heap = false;
    if (deg > stackCap) {
        buf = (FlatRelEdge *) st_malloc((size_t) deg * sizeof(FlatRelEdge));
        heap = true;
    }
    const refEdge *d = v->data;
    const int64_t refNodeNum = ref->nodeNumber;
    referenceTerm * const *nodes = ref->nodesInGraph;
    size_t cnt = 0;
    for (uint32_t k = 0; k < deg; k++) {
        int64_t to = d[k].to;
        int64_t absTo = llabs(to);
        if (absTo <= refNodeNum) {
            referenceTerm *rT = nodes[absTo - 1];
            if (rT != NULL) {
                buf[cnt].first  = rT->first;
                buf[cnt].index  = rT->index;
                buf[cnt].term   = rT;
                buf[cnt].to     = to;
                buf[cnt].weight = d[k].weight;
                cnt++;
            }
        }
    }
    if (cnt > 1) sortFlatRelEdges(buf, cnt);
    *outPtr = buf;
    *outHeap = heap;
    return cnt;
}

static inline void considerBestIP(bool *hasBest, insertPoint *best,
                                  int64_t node, int64_t adjNode, bool previous,
                                  long double score, bool equivalentInsertPoints) {
    if (!(*hasBest) || score > best->score || (score == best->score && !equivalentInsertPoints)) {
        *hasBest = true;
        best->node = node;
        best->adjNode = adjNode;
        best->previous = previous;
        best->score = score;
        best->equivalentInsertPoints = equivalentInsertPoints;
    }
}

static void evalInsertionPointsHalf(int64_t n,
                                    const FlatRelEdge *prevEdges, size_t nPrev,
                                    const FlatRelEdge *nextEdges, size_t nNext,
                                    refAdjList *dAL,
                                    FlatInsertPoint *prevIPs, FlatInsertPoint *nextIPs,
                                    bool *hasBest, insertPoint *best) {
    /* 1. Previous insert points (already in strictly ascending (first, index) order — zero sort!) */
    long double f = 0.0L;
    referenceTerm *intervalFirst = NULL;
    size_t nPrevIP = 0;
    for (size_t i = 0; i < nPrev; i++) {
        const FlatRelEdge *e = &prevEdges[i];
        if (e->first != intervalFirst) {
            f = 0.0L;
            intervalFirst = e->first;
        }
        referenceTerm *rT = e->term;
        if (rT->node != e->to && rT->nTerm != NULL) {
            f += e->weight;
            bool eqIP = (rT->nTerm->nTerm != NULL);
            prevIPs[nPrevIP].first = e->first;
            prevIPs[nPrevIP].index = e->index;
            prevIPs[nPrevIP].term = rT;
            prevIPs[nPrevIP].adjNode = e->to;
            prevIPs[nPrevIP].edgeWeight = e->weight;
            prevIPs[nPrevIP].score = f;
            prevIPs[nPrevIP].previous = true;
            prevIPs[nPrevIP].equivalentInsertPoints = eqIP;
            nPrevIP++;
            considerBestIP(hasBest, best, n, e->to, true, f, eqIP);
        }
    }

    /* 2. Next insert points (walk backward, reverse in-place -> exact ascending order — zero sort!) */
    f = 0.0L;
    intervalFirst = NULL;
    size_t nNextIP = 0;
    for (size_t i = nNext; i-- > 0;) {
        const FlatRelEdge *e = &nextEdges[i];
        if (e->first != intervalFirst) {
            f = 0.0L;
            intervalFirst = e->first;
        }
        referenceTerm *rT = e->term;
        if (rT->node == e->to && rT->pTerm != NULL) {
            f += e->weight;
            bool eqIP = (rT->pTerm->pTerm != NULL);
            nextIPs[nNextIP].first = e->first;
            nextIPs[nNextIP].index = e->index;
            nextIPs[nNextIP].term = rT;
            nextIPs[nNextIP].adjNode = e->to;
            nextIPs[nNextIP].edgeWeight = e->weight;
            nextIPs[nNextIP].score = f;
            nextIPs[nNextIP].previous = false;
            nextIPs[nNextIP].equivalentInsertPoints = eqIP;
            nNextIP++;
        }
    }
    for (size_t l = 0, r = nNextIP; l + 1 < r; l++, r--) {
        FlatInsertPoint tmp = nextIPs[l];
        nextIPs[l] = nextIPs[r - 1];
        nextIPs[r - 1] = tmp;
    }
    for (size_t i = 0; i < nNextIP; i++) {
        considerBestIP(hasBest, best, n, nextIPs[i].adjNode, false,
                       nextIPs[i].score, nextIPs[i].equivalentInsertPoints);
    }

    /* 3. Two-pointer merge of ascending prevIPs & nextIPs (exact match to original lines 618-667) */
    size_t pi = 0, ni = 0;
    while (pi < nPrevIP && ni < nNextIP) {
        const FlatInsertPoint *iPP = &prevIPs[pi];
        const FlatInsertPoint *iPN = &nextIPs[ni];
        int cmp = (iPP->first != iPN->first)
                      ? (iPP->first > iPN->first ? 1 : -1)
                      : (iPP->index > iPN->index ? 1 : (iPP->index < iPN->index ? -1 : 0));
        if (cmp < 0) {
            while (pi + 1 < nPrevIP) {
                const FlatInsertPoint *iPPN = &prevIPs[pi + 1];
                int c2 = (iPPN->first != iPN->first)
                             ? (iPPN->first > iPN->first ? 1 : -1)
                             : (iPPN->index > iPN->index ? 1 : (iPPN->index < iPN->index ? -1 : 0));
                if (c2 < 0) {
                    pi++;
                    iPP = iPPN;
                } else {
                    break;
                }
            }
            if (iPP->first == iPN->first) {
                bool eqIP = (llabs(iPP->term->nTerm->node) == llabs(iPN->adjNode)) ? 0 : 1;
                double nWL = iPP->edgeWeight; /* == refAdjList_getWeight(aL, iPP->adjNode, n) */
                double nWR = iPN->edgeWeight; /* == refAdjList_getWeight(aL, -n, iPN->adjNode) */
                bool left = nWL > nWR;
                if (eqIP) {
                    assert(iPP->term->nTerm != NULL);
                    assert(iPN->term->pTerm != NULL);
                    double eWL = refAdjList_getWeight(dAL, iPP->adjNode, iPP->term->nTerm->node);
                    double eWR = refAdjList_getWeight(dAL, -iPN->term->pTerm->node, iPN->adjNode);
                    if (eWL == 0) {
                        left = eWR > 0 || nWL > nWR;
                    } else {
                        left = !(nWR == 0 || nWR > nWL);
                    }
                }
                long double totScore = iPP->score + iPN->score;
                if (left) {
                    considerBestIP(hasBest, best, n, iPP->adjNode, true, totScore, eqIP);
                } else {
                    considerBestIP(hasBest, best, n, iPN->adjNode, false, totScore, eqIP);
                }
            }
            pi++;
            ni++;
        } else {
            ni++;
        }
    }
}

static bool getABestInsertNodeFlat(int64_t n, refAdjList *aL, refAdjList *dAL, refOrdering *ref, insertPoint *outBest) {
    assert(!reference_inGraph(ref, n));
    FlatRelEdge prevStack[256], nextStack[256];
    FlatRelEdge *prevEdges = NULL, *nextEdges = NULL;
    bool prevHeap = false, nextHeap = false;
    size_t nPrev = collectRelevantEdgesFlat(aL, ref, n, prevStack, 256, &prevEdges, &prevHeap);
    size_t nNext = collectRelevantEdgesFlat(aL, ref, -n, nextStack, 256, &nextEdges, &nextHeap);
    if (nPrev == 0 && nNext == 0) {
        if (prevHeap) free(prevEdges);
        if (nextHeap) free(nextEdges);
        return false;
    }

    size_t maxSide = nPrev > nNext ? nPrev : nNext;
    FlatInsertPoint ipStackA[256], ipStackB[256];
    FlatInsertPoint *ipA = ipStackA, *ipB = ipStackB;
    bool ipHeap = false;
    if (maxSide > 256) {
        ipA = (FlatInsertPoint *) st_malloc(maxSide * sizeof(FlatInsertPoint));
        ipB = (FlatInsertPoint *) st_malloc(maxSide * sizeof(FlatInsertPoint));
        ipHeap = true;
    }

    bool hasBest = false;
    evalInsertionPointsHalf(n, prevEdges, nPrev, nextEdges, nNext, dAL, ipA, ipB, &hasBest, outBest);
    evalInsertionPointsHalf(-n, nextEdges, nNext, prevEdges, nPrev, dAL, ipA, ipB, &hasBest, outBest);

    if (ipHeap) { free(ipA); free(ipB); }
    if (prevHeap) free(prevEdges);
    if (nextHeap) free(nextEdges);
    return hasBest;
}

static insertPoint *getABestInsertNode(int64_t n, refAdjList *aL, refAdjList *dAL, refOrdering *ref) {
    insertPoint best;
    if (!getABestInsertNodeFlat(n, aL, dAL, ref, &best)) {
        return NULL;
    }
    return insertPoint_construct(best.node, best.adjNode, best.previous, best.score, best.equivalentInsertPoints);
}

static void insertNode(int64_t n, refAdjList *aL, refAdjList *dAL, refOrdering *ref) {
    if (!reference_inGraph(ref, n)) { //Have a node to add
        insertPoint best;
        if (!getABestInsertNodeFlat(n, aL, dAL, ref, &best)) { //Make up a location
            st_logDebug("Got a node with no edges linking it into the graph\n");
            reference_insertNode(ref, reference_getFirstOfInterval(ref, 0), n);
        } else {
            reference_insertNode2(ref, &best);
        }
    }
}

/*
 * Structure for recording segments connected to segments in the reference but not actually in the reference.
 * P2 Optimization: dense direct-indexed slot array + flat binary max-heap replacing both stSortedSet RB-trees
 * (`byNode` + `byWeight`) and eliminating per-node calloc/free and per-pop insertPoint malloc/free while
 * preserving the EXACT same total order (`weight` DESC, `node` ID DESC) as `refEdge_cmpByWeight`.
 */

typedef struct {
    double weight;
    double maxWeight;
    double weightOfEdgesInGraph;
    double inconsistentAdjacencyWeight;
    int32_t heapPos; /* -1 if not currently in heap */
} ConnectedNodeSlot;

struct _connectedNodes {
    ConnectedNodeSlot *slots; /* 1-indexed [1..maxNode] */
    int64_t *heap;            /* binary max-heap of node IDs */
    int64_t maxNode;
    int64_t heapSize;
    refAdjList *aL;
    refOrdering *ref;
    int64_t misses;
};

typedef struct _connectedNodes connectedNodes;

static inline bool cN_greater(const ConnectedNodeSlot *slots, int64_t nodeA, int64_t nodeB) {
    double wa = slots[nodeA].weight;
    double wb = slots[nodeB].weight;
    return (wa != wb) ? (wa > wb) : (nodeA > nodeB);
}

static inline void cN_siftUp(connectedNodes *cN, int64_t idx) {
    int64_t *heap = cN->heap;
    ConnectedNodeSlot *slots = cN->slots;
    int64_t node = heap[idx];
    while (idx > 0) {
        int64_t parent = (idx - 1) >> 1;
        int64_t pNode = heap[parent];
        if (!cN_greater(slots, node, pNode)) break;
        heap[idx] = pNode;
        slots[pNode].heapPos = (int32_t)idx;
        idx = parent;
    }
    heap[idx] = node;
    slots[node].heapPos = (int32_t)idx;
}

static inline void cN_siftDown(connectedNodes *cN, int64_t idx) {
    int64_t *heap = cN->heap;
    ConnectedNodeSlot *slots = cN->slots;
    const int64_t sz = cN->heapSize;
    int64_t node = heap[idx];
    for (;;) {
        int64_t left = (idx << 1) + 1;
        if (left >= sz) break;
        int64_t best = left;
        int64_t right = left + 1;
        if (right < sz && cN_greater(slots, heap[right], heap[left])) {
            best = right;
        }
        int64_t bNode = heap[best];
        if (!cN_greater(slots, bNode, node)) break;
        heap[idx] = bNode;
        slots[bNode].heapPos = (int32_t)idx;
        idx = best;
    }
    heap[idx] = node;
    slots[node].heapPos = (int32_t)idx;
}

static inline double connectedNodeSlot_calculateWeight(const ConnectedNodeSlot *s) {
    assert(s->weightOfEdgesInGraph == 0.0 || s->inconsistentAdjacencyWeight / s->weightOfEdgesInGraph <= 1.001);
    assert(s->weightOfEdgesInGraph / s->maxWeight <= 1.0001);
    long double i = (s->weightOfEdgesInGraph - s->inconsistentAdjacencyWeight) / s->maxWeight;
    return (double)i;
}

static void connectedNodes_addNode(connectedNodes *cN, int64_t n) {
    /*
     * Adds nodes not in reference to set of connected nodes.
     */
    const RefEdgeVec *v = &cN->aL->vecs[convertN(cN->aL, n)];
    const uint32_t len = v->len;
    const refEdge *edges = v->data;
    ConnectedNodeSlot *slots = cN->slots;
    for (uint32_t i = 0; i < len; i++) {
        int64_t target = llabs(edges[i].to);
        if (!reference_inGraph(cN->ref, target)) {
            ConnectedNodeSlot *s = &slots[target];
            if (s->heapPos < 0) {
                s->maxWeight = refAdjList_getWeightOfIncidentEdges(cN->aL, target) +
                               refAdjList_getWeightOfIncidentEdges(cN->aL, -target);
                s->weightOfEdgesInGraph = edges[i].weight;
                s->inconsistentAdjacencyWeight = 0.0;
                assert((s->weightOfEdgesInGraph / s->maxWeight) <= 1.00001);
                s->weight = connectedNodeSlot_calculateWeight(s);
                int64_t pos = cN->heapSize++;
                cN->heap[pos] = target;
                s->heapPos = (int32_t)pos;
                cN_siftUp(cN, pos);
            } else {
                double oldW = s->weight;
                s->weightOfEdgesInGraph += edges[i].weight;
                assert((s->weightOfEdgesInGraph / s->maxWeight) <= 1.00001);
                s->weight = connectedNodeSlot_calculateWeight(s);
                int64_t pos = (int64_t)s->heapPos;
                if (s->weight > oldW) {
                    cN_siftUp(cN, pos);
                } else if (s->weight < oldW) {
                    cN_siftDown(cN, pos);
                }
            }
        }
    }
}

static connectedNodes *connectedNodes_construct(refAdjList *aL, refOrdering *ref) {
    /*
     * Builds the set of nodes connected to nodes in the reference but not currently in the reference.
     */
    connectedNodes *cN = st_malloc(sizeof(connectedNodes));
    int64_t maxNode = refAdjList_getNodeNumber(aL);
    cN->maxNode = maxNode;
    cN->heapSize = 0;
    cN->slots = st_malloc((size_t)(maxNode + 1) * sizeof(ConnectedNodeSlot));
    for (int64_t i = 0; i <= maxNode; i++) {
        cN->slots[i].heapPos = -1;
    }
    cN->heap = st_malloc((size_t)(maxNode > 0 ? maxNode : 1) * sizeof(int64_t));
    cN->aL = aL;
    cN->ref = ref;
    cN->misses = 0;
    for (int64_t i = 0; i < reference_getIntervalNumber(ref); i++) {
        int64_t n = reference_getFirstOfInterval(ref, i);
        connectedNodes_addNode(cN, -n);
        n = reference_getNext(ref, n);
        assert(n != INT64_MAX);
        while (reference_getNext(ref, n) != INT64_MAX) {
            connectedNodes_addNode(cN, n);
            connectedNodes_addNode(cN, -n);
            n = reference_getNext(ref, n);
        }
        connectedNodes_addNode(cN, n);
    }
    return cN;
}

static void connectedNodes_destruct(connectedNodes *cN) {
    free(cN->slots);
    free(cN->heap);
    free(cN);
}

static inline bool connectedNodes_empty(connectedNodes *cN) {
    return cN->heapSize == 0;
}

static void connectedNodes_popBestInsertFlat(connectedNodes *cN, refAdjList *aL, refAdjList *dAL, refOrdering *ref, double wiggle, insertPoint *outBest) {
    assert(wiggle <= 1.0);
    int64_t i = 0;
    while (1) {
        int64_t topNode = cN->heap[0];
        ConnectedNodeSlot *s = &cN->slots[topNode];
        /* Pop max temporarily so heap[0] becomes the next-best node (matching stSortedSet_getLast after remove). */
        int64_t lastNode = cN->heap[--cN->heapSize];
        s->heapPos = -1;
        if (cN->heapSize > 0) {
            cN->heap[0] = lastNode;
            cN->slots[lastNode].heapPos = 0;
            cN_siftDown(cN, 0);
        }

        bool ok = getABestInsertNodeFlat(topNode, aL, dAL, ref, outBest);
        assert(ok);
        (void)ok;
        s->inconsistentAdjacencyWeight = s->weightOfEdgesInGraph - insertPoint_score(outBest);
        assert(insertPoint_score(outBest) / s->weightOfEdgesInGraph <= 1.0001);
        s->weight = connectedNodeSlot_calculateWeight(s);
        if (cN->heapSize == 0 || cN->slots[cN->heap[0]].weight * wiggle <= s->weight || i++ >= cN->heapSize) {
            return;
        }
        /* Reinsert with updated weight */
        int64_t pos = cN->heapSize++;
        cN->heap[pos] = topNode;
        s->heapPos = (int32_t)pos;
        cN_siftUp(cN, pos);
        cN->misses++;
    }
}

/*
 * Actual algorithms to make the reference.
 */

void makeReferenceGreedily2(refAdjList *aL, refAdjList *dAL, refOrdering *ref, double wiggle) {
    assert(reference_getIntervalNumber(ref) > 0 || refAdjList_getNodeNumber(aL) == 0);
    connectedNodes *cN = connectedNodes_construct(aL, ref);
    //Iterate over the nodes to check any nodes that are not in the reference
    int64_t i = 0;
    for (int64_t n = 1; n <= refAdjList_getNodeNumber(aL); n++) {
        while (!connectedNodes_empty(cN)) {
            insertPoint best;
            connectedNodes_popBestInsertFlat(cN, aL, dAL, ref, wiggle, &best);
            reference_insertNode2(ref, &best);
            connectedNodes_addNode(cN, insertPoint_node(&best));
            connectedNodes_addNode(cN, -insertPoint_node(&best));
        }
        if(!reference_inGraph(ref, n)) {
            i++;
            insertNode(n, aL, dAL, ref);
            connectedNodes_addNode(cN, n);
            connectedNodes_addNode(cN, -n);
        }
    }
    st_logDebug("We added %" PRIi64 " unconnected nodes to the reference of %" PRIi64 " nodes\n", i, refAdjList_getNodeNumber(aL));
    st_logDebug("We had %" PRIi64 " connected node misses of %" PRIi64 " nodes\n", cN->misses, refAdjList_getNodeNumber(aL));
    connectedNodes_destruct(cN);
}

void updateReferenceGreedily(refAdjList *aL, refAdjList *dAL, refOrdering *ref, int64_t permutations) {
    for (int64_t i = 0; i < permutations; i++) {
        for (int64_t j = 1; j <= refAdjList_getNodeNumber(aL); j++) {
            int64_t n = st_randomInt(1, refAdjList_getNodeNumber(aL) + 1);
            assert(reference_inGraph(ref, n));
            reference_removeNode(ref, n);
            if (!reference_inGraph(ref, n)) {
                insertNode(n, aL, dAL, ref);
                assert(reference_inGraph(ref, n));
            }
        }
    }
}

static bool nudge(int64_t n, refAdjList *dAL, refAdjList *aL, refOrdering *ref, int64_t maxNudge) {
    //Setup the best insertion spot
    int64_t bestInsert = INT64_MAX;
    int64_t k = reference_getPrevious(ref, n);
    int64_t m = reference_getNext(ref, n);
    assert(k != INT64_MAX && m != INT64_MAX);
    double existingAdjacency1 = refAdjList_getWeight(dAL, -k, n) + refAdjList_getWeight(dAL, -n, m);
    double newAdjacency1 = refAdjList_getWeight(dAL, -k, m);
    double bestScore = existingAdjacency1 - newAdjacency1;

    //Traverse left
    m = k;
    k = reference_getPrevious(ref, m);
    int64_t i = 0;
    while (k != INT64_MAX && refAdjList_getWeight(aL, -m, n) == 0 && i < maxNudge) { //There is a legitimate place to insert, and we are not contradicting any existing weights.
        double existingAdjacency2 = refAdjList_getWeight(dAL, -k, m); //Existing weight at insert point
        double newAdjacency2 = refAdjList_getWeight(dAL, -k, n) + refAdjList_getWeight(dAL, -n, m);
        double newScore = newAdjacency2 - existingAdjacency2;
        if (newScore > bestScore) {
            bestScore = newScore;
            bestInsert = k;
        }
        m = k;
        k = reference_getPrevious(ref, k);
        i++;
    }

    //Traverse right
    k = reference_getNext(ref, n);
    m = reference_getNext(ref, k);
    i = 0;
    while (m != INT64_MAX && refAdjList_getWeight(aL, -n, k) == 0 && i < maxNudge) { //There is a legitimate place to insert, and we are not contradicting any existing weights.
        double existingAdjacency2 = refAdjList_getWeight(dAL, -k, m); //Existing weight at insert point
        double newAdjacency2 = refAdjList_getWeight(dAL, -k, n) + refAdjList_getWeight(dAL, -n, m);
        double newScore = newAdjacency2 - existingAdjacency2;
        if (newScore > bestScore) {
            bestScore = newScore;
            bestInsert = k;
        }
        k = m;
        m = reference_getNext(ref, m);
        i++;
    }

    if (bestInsert != INT64_MAX) {
        reference_removeNode(ref, n);
        reference_insertNode(ref, bestInsert, n);
        return 1;
    }
    return 0;
}

void nudgeGreedily(refAdjList *dAL, refAdjList *aL, refOrdering *ref, int64_t permutations, int64_t maxNudge) {
    for (int64_t i = 0; i < permutations; i++) {
        bool madeNudge = 0;
        for (int64_t j = 0; j < reference_getIntervalNumber(ref); j++) {
            int64_t n = reference_getNext(ref, reference_getFirstOfInterval(ref, j));
            assert(n != INT64_MAX);
            int64_t m;
            while ((m = reference_getNext(ref, n)) != INT64_MAX) {
                madeNudge = madeNudge || nudge(n, dAL, aL, ref, maxNudge);
                n = m;
            }
        }
        if(!madeNudge) {
            st_logDebug("Ran out of nudges after %i iterations\n", i);
            break;
        }
    }
}

static long double getSumOfConsistentAdjacenciesScore(int64_t n, refAdjList *aL, refOrdering *ref) {
    long double score = 0.0;
    refAdjListIt it = adjList_getEdgeIt(aL, n);
    refEdge e = refAdjListIt_getNext(&it);
    while (refEdge_to(&e) != INT64_MAX) {
        if (reference_cmp(ref, n, refEdge_to(&e)) == -1 && reference_getFirst(ref, n) == reference_getFirst(ref,
                refEdge_to(&e)) && !reference_getOrientation(ref, n) && reference_getOrientation(ref, refEdge_to(&e))) {
            score += refEdge_weight(&e);
        }
        e = refAdjListIt_getNext(&it);
    }
    refAdjListIt_destruct(&it);
    return score;
}

long double getReferenceScore(refAdjList *aL, refOrdering *ref) {
    long double score = 0.0;
    for (int64_t n = 1; n <= refAdjList_getNodeNumber(aL); n++) {
        score += getSumOfConsistentAdjacenciesScore(n, aL, ref);
        score += getSumOfConsistentAdjacenciesScore(-n, aL, ref);
    }
    return score;
}

int64_t getBadAdjacencyCount(refAdjList *aL, refOrdering *ref) {
    int64_t badAdjacencies = 0;
    for (int64_t i = 0; i < reference_getIntervalNumber(ref); i++) {
        int64_t n = reference_getFirstOfInterval(ref, i);
        while (n != INT64_MAX) {
            int64_t m = reference_getNext(ref, n);
            if (m != INT64_MAX && refAdjList_getWeight(aL, -n, m) == 0.0) {
                badAdjacencies++;
            }
            n = m;
        }
    }
    return badAdjacencies;
}

static stList *getValidEdges(int64_t n, refAdjList *aL, refOrdering *ref) {
    /*
     * Get edges from n that are consistent with the reference ordering.
     */
    assert(!reference_getOrientation(ref, n));
    stList *validEdges = stList_construct();
    refAdjListIt it = adjList_getEdgeIt(aL, n);
    refEdge e = refAdjListIt_getNext(&it);
    while (refEdge_to(&e) != INT64_MAX) {
        if(reference_isConsistent(ref, n, refEdge_to(&e))) {
        //if (reference_cmp(ref, n, refEdge_to(&e)) == -1 && reference_getFirst(ref, n) == reference_getFirst(ref,
        //        refEdge_to(&e)) && reference_getOrientation(ref, refEdge_to(&e))) {
            //Is a valid edge
            stList_append(validEdges, refEdge_copy(&e));
        }
        e = refAdjListIt_getNext(&it);
    }
    refAdjListIt_destruct(&it);
    return validEdges;
}

static bool visitP(int64_t n, stSortedSet *visited, stSortedSet *visiting, refAdjList *aL, refOrdering *ref,
        stList *ordering, stList *stack) {
    assert(reference_inGraph(ref, n));
    stIntTuple *i = stIntTuple_construct1(n);
    if (stSortedSet_search(visited, i) == NULL) {
        assert(stSortedSet_search(visiting, i) == NULL); //otherwise we have detected a cycle
        stSortedSet_insert(visiting, i);
        stList *validEdges = getValidEdges(-n, aL, ref); //The minus sign is because we seek edges incident with the righthand side of the segment.
        stList_sort(validEdges, (int(*)(const void *, const void *)) refEdge_cmpByWeight);
        stList_reverse(validEdges); //Traverse edges in reverse order of weight. This should be better, as it will ensure the highest weight adjacency appears in the reference, providing that it can be included in the DFS tree.
        stList_append(stack, i);
        stList_append(stack, validEdges);
        return 1;
    } else {
        assert(stSortedSet_search(visiting, i) != NULL);
        stIntTuple_destruct(i);
        return 0;
    }
}

static void visit(int64_t n, stSortedSet *visited, stSortedSet *visiting, refAdjList *aL, refOrdering *ref,
        stList *ordering, stList *stack) {
    /*
     * Do DFS of nodes using edges that are consistent with the graph.
     */
    if (visitP(n, visited, visiting, aL, ref, ordering, stack)) {
        while (1) {
            stList *edges = stList_peek(stack);
            while (stList_length(edges) > 0) {
                refEdge *e = stList_pop(edges);
                int64_t m = e->to;
                free(e);
                if (visitP(m, visited, visiting, aL, ref, ordering, stack)) {
                    goto top;
                }
            }
            stList_destruct(stList_pop(stack));
            stIntTuple *i = stList_pop(stack);
            stSortedSet_insert(visited, i);
            stList_append(ordering, i);
            if (stList_length(stack) == 0) {
                break;
            }
            top: ;
        }
    }
}

static void reorderReferenceIntervalToAvoidBreakpoints(int64_t startNode, refAdjList *aL, refOrdering *ref) {
    /*
     * Create a topological sort of the nodes in the reference interval, choosing to traverse more highly weighted edges first,
     * with the aim of creating fewer edges that are inconsistent.
     */
    stList *stack = stList_construct();
    stSortedSet *visited = stSortedSet_construct3((int(*)(const void *, const void *)) stIntTuple_cmpFn, NULL);
    stSortedSet *visiting = stSortedSet_construct3((int(*)(const void *, const void *)) stIntTuple_cmpFn, NULL);
    stList *ordering = stList_construct();
    visit(reference_getLast(ref, startNode), visited, visiting, aL, ref, ordering, stack); //Add last node first, as constructed in reverse order.
    visit(startNode, visited, visiting, aL, ref, ordering, stack); //Visit the start node first
    stIntTuple *i = stList_pop(ordering); //Remove the first node, as it must appear first
    int64_t n = startNode;
    while (reference_getNext(ref, n) != INT64_MAX) { //add any other nodes to the ordering that are not on a path from the start node
        visit(n, visited, visiting, aL, ref, ordering, stack);
        n = reference_getNext(ref, n);
    }
    stSortedSet_destruct(visited);
    stSortedSet_destruct(visiting);
    stIntTuple_destruct(i);
    //Now rebuild the reference
    n = reference_getNext(ref, startNode); //Remove the old nodes (this doesn't mess with the first and last nodes).
    while (reference_getNext(ref, n) != INT64_MAX) {
        int64_t m = reference_getNext(ref, n);
        reference_removeNode(ref, n);
        n = m;
    }
    n = startNode; //Now add back the nodes in the new order
    assert(reference_getLast(ref, startNode) != INT64_MAX);
    assert(reference_getLast(ref, startNode) != startNode);
    assert(reference_getNext(ref, startNode) == reference_getLast(ref, startNode));
    i = stList_pop(ordering);
    while (stList_length(ordering) >= 1) {
        int64_t m = stIntTuple_get(i, 0);
        assert(!reference_inGraph(ref, m));
        reference_insertNode(ref, n, m);
        n = m;
        stIntTuple_destruct(i);
        i = stList_pop(ordering);
    }
    stIntTuple_destruct(i);
    stList_destruct(ordering);
}

void reorderReferenceToAvoidBreakpoints(refAdjList *aL, refOrdering *ref) {
    for (int64_t i = 0; i < reference_getIntervalNumber(ref); i++) {
        reorderReferenceIntervalToAvoidBreakpoints(reference_getFirstOfInterval(ref, i), aL, ref);
    }
}

stList *splitReferenceAtIndicatedLocations(refOrdering *ref, bool (*refSplitFn)(int64_t, refOrdering *, void *), void *extraArgs) {
	int64_t indexOfFirstNewStub = reference_getMaximumNode(ref)+1; //The new stubs need to be unique in the reference
	assert(indexOfFirstNewStub < INT64_MAX);
	assert(!reference_inGraph(ref, indexOfFirstNewStub));
	stList *newStubs = stList_construct3(0, (void (*)(void *))stIntTuple_destruct);
	for(int64_t interval=reference_getIntervalNumber(ref)-1; interval>=0; interval--) { //Iterate over only the old intervals, not those involving new stubs.
		int64_t pNode = reference_getFirstOfInterval(ref, interval);
		int64_t node = reference_getNext(ref, pNode);
		while(node != INT64_MAX) {
			if(refSplitFn(pNode, ref, extraArgs)) { //Determine if a split is needed.
				int64_t newStub1 = indexOfFirstNewStub++;
				int64_t newStub2 = indexOfFirstNewStub++;
				stList_append(newStubs, stIntTuple_construct1(newStub1));
				stList_append(newStubs, stIntTuple_construct1(-newStub2)); //Invert the sign, because we use signs to refer to sides of a node
				reference_splitInterval(ref, pNode, newStub1, newStub2);
			}
			pNode = node;
			node = reference_getNext(ref, pNode);
		}
	}
	return newStubs;
}

static void removeStub(stSortedSet *extraStubNodesSet, int64_t node) {
    stIntTuple *stub = stIntTuple_construct1(node);
    assert(stSortedSet_search(extraStubNodesSet, stub) != NULL);
    stSortedSet_remove(extraStubNodesSet, stub);
    stIntTuple_destruct(stub);
}

stList *remakeReferenceIntervals(refOrdering *ref, stList *referenceIntervalsToPreserve, stList *extraStubNodes) {
    stSortedSet *extraStubNodesSet = stList_getSortedSet(extraStubNodes, (int (*)(const void *, const void *))stIntTuple_cmpFn);
    stSortedSet *firstNodesOfIntervalsToRemove = stSortedSet_construct3((int (*)(const void *, const void *))stIntTuple_cmpFn, (void (*)(void *))stIntTuple_destruct);
    for(int64_t i=0; i<stList_length(referenceIntervalsToPreserve); i++) {
        stIntTuple *intervalToPreserve = stList_get(referenceIntervalsToPreserve, i);
        int64_t startNode = stIntTuple_get(intervalToPreserve, 0);
        assert(reference_getFirst(ref, startNode) == startNode);
        int64_t endNode = stIntTuple_get(intervalToPreserve, 1);
        assert(reference_getLast(ref, endNode) == endNode);
        int64_t nodeAdjacentStartNode = reference_getLast(ref, startNode);
        int64_t nodeAdjacentEndNode = reference_getFirst(ref, endNode);
        if(nodeAdjacentStartNode != endNode) { //We have identified a case where we need to scaffold across a break.
            assert(llabs(nodeAdjacentStartNode) != llabs(endNode));
            //void reference_translocateIntervals(refOrdering *ref, int64_t pNode1, int64_t nNode2)
            reference_translocateIntervals(ref, reference_getPrevious(ref, nodeAdjacentStartNode), reference_getNext(ref, nodeAdjacentEndNode));
            //Check we have the correct connectivity
            assert(reference_getLast(ref, startNode) == endNode);
            assert(reference_getFirst(ref, endNode) == startNode);
            assert(reference_getLast(ref, nodeAdjacentEndNode) == nodeAdjacentStartNode);
            assert(reference_getNext(ref, nodeAdjacentEndNode) == nodeAdjacentStartNode);
            assert(reference_getFirst(ref, nodeAdjacentStartNode) == nodeAdjacentEndNode);
            assert(reference_getPrevious(ref, nodeAdjacentStartNode) == nodeAdjacentEndNode);
            //Append to list of stub intervals to delete.
            assert(reference_getFirst(ref, nodeAdjacentEndNode) == nodeAdjacentEndNode);
            stSortedSet_insert(firstNodesOfIntervalsToRemove, stIntTuple_construct1(nodeAdjacentEndNode));
            //Delete the stubs
            removeStub(extraStubNodesSet, nodeAdjacentStartNode);
            removeStub(extraStubNodesSet, -nodeAdjacentEndNode); //The minus sign is to refer to the 3' end of the node.
        }
        else {
            assert(nodeAdjacentEndNode == startNode);
        }
    }
    //Remove the old stub intervals
    reference_removeIntervals(ref, firstNodesOfIntervalsToRemove);
    stSortedSet_destruct(firstNodesOfIntervalsToRemove);
    //Revise list of extra stub nodes.
    extraStubNodes = stSortedSet_getList(extraStubNodesSet);
    stSortedSet_destruct(extraStubNodesSet);
    return extraStubNodes;
}

long double calculateZScore(int64_t n, int64_t m, int64_t k, long double theta) {
    assert(theta <= 1.0);
    assert(theta >= 0.0);
    if (theta == 0.0) {
        return ((long double) n) * ((long double) m);
    }
    long double beta = 1.0 - theta;
    return ((1.0 - pow(beta, (long double)n)) / theta) * pow(beta, (long double)k) * ((1.0 - pow(beta, (long double)m)) / theta);
}

double exponentiallyDecreasingTemperatureFn(double d) {
    return 1000 * pow(100000, -d);
}

double constantTemperatureFn(double d) {
    return 1;
}
