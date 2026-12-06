#include <stdio.h>
#include <ctype.h>
#include <string.h>
#include "cactus.h"
#include "sonLib.h"
#include "blockMLString.h"

#if defined(__AVX2__)
#include <immintrin.h>
#endif

// OpenMP
#if defined(_OPENMP)
#include <omp.h>
#endif

typedef struct {
    double col[4][4];      /* col[j][i] = M[i*4 + j] */
    double leafLut[16][4]; /* indexed by PackedString 4-bit nibble 1..10 */
    int32_t subtreeDepth;
} PhyloNodeFast;

static PhyloNodeFast *phyloNodeFast_construct(stMatrix *matrix) {
    PhyloNodeFast *fast = st_calloc(1, sizeof(PhyloNodeFast));
    assert(stMatrix_n(matrix) == 4 && stMatrix_m(matrix) == 4);
    for (int j = 0; j < 4; j++) {
        for (int i = 0; i < 4; i++) {
            fast->col[j][i] = *stMatrix_getCell(matrix, i, j);
        }
    }
    static const double unitVec[5][4] = {
        { 1.0, 0.0, 0.0, 0.0 }, /* A */
        { 0.0, 1.0, 0.0, 0.0 }, /* C */
        { 0.0, 0.0, 1.0, 0.0 }, /* G */
        { 0.0, 0.0, 0.0, 1.0 }, /* T */
        { 1.0, 1.0, 1.0, 1.0 }  /* N */
    };
    double out[5][4];
    for (int u = 0; u < 5; u++) {
        stMatrix_multiplySquareMatrixAndColumnVector2(matrix, (double *)unitVec[u], out[u]);
    }
    /* PackedString nibble codes: 1..5 = A,C,G,T,N; 6..10 = a,c,g,t,n */
    for (int u = 0; u < 5; u++) {
        memcpy(fast->leafLut[u + 1], out[u], 4 * sizeof(double));
        memcpy(fast->leafLut[u + 6], out[u], 4 * sizeof(double));
    }
    fast->subtreeDepth = 1;
    return fast;
}

static inline PhyloNodeFast *getFastNode(stTree *tree) {
    return (PhyloNodeFast *)(((void **)stTree_getClientData(tree))[2]);
}

static int32_t updateSubtreeDepths(stTree *tree) {
    int32_t maxChild = 0;
    int64_t n = stTree_getChildNumber(tree);
    for (int64_t i = 0; i < n; i++) {
        int32_t d = updateSubtreeDepths(stTree_getChild(tree, i));
        if (d > maxChild) {
            maxChild = d;
        }
    }
    PhyloNodeFast *fast = getFastNode(tree);
    fast->subtreeDepth = maxChild + 1;
    return fast->subtreeDepth;
}

/*
 * Code to calculate a maximum likelihood (ML) string for a block using Felsenstein's pruning algorithm.
 */

/////
// Code to for creating a phylogenetic model of a given event tree with associated substitution matrices.
////
stMatrix *getSubMatrix(stTree *tree) {
    /*
     * Gets back the substitution matrix for the parent branch of a given node.
     */
    return ((void **) stTree_getClientData(tree))[0];
}

Event *getEvent(stTree *tree) {
    /*
     * Gets the event of the event tree that this node maps to.
     */
    return ((void **) stTree_getClientData(tree))[1];
}

// The whole alignment's tree, with the branch lengths reconstruction should use (see setReconstructionTree),
// and its nodes by name.  Set once, before any reconstruction, and only read after that.
static stTree *reconstructionTree = NULL;
static stHash *reconstructionNodes = NULL;

static void addReconstructionNodes(stTree *tree) {
    if (stTree_getLabel(tree) != NULL) {
        stHash_insert(reconstructionNodes, (void *)stTree_getLabel(tree), tree);
    }
    for (int64_t i = 0; i < stTree_getChildNumber(tree); i++) {
        addReconstructionNodes(stTree_getChild(tree, i));
    }
}

void setReconstructionTree(const char *newick) {
    reconstructionTree = stTree_parseNewickString(newick);
    reconstructionNodes = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, NULL, NULL);
    addReconstructionNodes(reconstructionTree);
}

double getReconstructionBranchLength(Event *event) {
    /*
     * The event tree is the part of the whole tree that spans this alignment's genomes, with each
     * ancestor that is left with a single child removed and its branch added to the child's.  So the
     * branch above an event is the path from its node up to its parent's in the whole tree.
     */
    Event *parent = event_getParent(event);
    stTree *node = reconstructionNodes == NULL ? NULL : stHash_search(reconstructionNodes, (void *)event_getHeader(event));
    stTree *parentNode = node == NULL || parent == NULL ? NULL
                         : stHash_search(reconstructionNodes, (void *)event_getHeader(parent));
    if (parentNode != NULL) {
        double length = 0.0;
        for (; node != NULL && node != parentNode; node = stTree_getParent(node)) {
            length += stTree_getBranchLength(node); // INFINITY where the tree gives no length
        }
        if (node == parentNode && length != INFINITY) {
            return length;
        }
    }
    return event_getBranchLength(event);
}

static stTree *getPhylogeneticTree(Event *event, Event *eventToTreatAsParent,
        stMatrix *(*generateSubstitutionMatrix)(double)) {
    stTree *tree = stTree_construct();
    stMatrix *matrix = generateSubstitutionMatrix(
            getReconstructionBranchLength(eventToTreatAsParent == NULL ? event : eventToTreatAsParent));
    void **attributes = st_malloc(sizeof(void *) * 3);
    attributes[0] = matrix;
    attributes[1] = event;
    attributes[2] = phyloNodeFast_construct(matrix);
    stTree_setClientData(tree, attributes);
    for (int64_t i = 0; i < event_getChildNumber(event); i++) {
        if (eventToTreatAsParent != event_getChild(event, i)) {
            stTree_setParent(getPhylogeneticTree(event_getChild(event, i), NULL, generateSubstitutionMatrix), tree);
        }
    }
    return tree;
}

stTree *getPhylogeneticTreeRootedAtGivenEvent(Event *event, stMatrix *(*generateSubstitutionMatrix)(double)) {
    /*
     * Creates a stTree isomorphic to the eventTree that 'event' is part of, but rooted at 'event'.
     * Each node is the returned tree has two attributes, arranged in an array (see getSubMatrix and getEvent above).
     * The first is a substitution matrix giving substitution probabilities for bases along the incident parent branch of
     * the re-rooted tree.
     * The second is the event that it maps to in the original event tree.
     */
    stTree *tree = getPhylogeneticTree(event, NULL, generateSubstitutionMatrix); //This builds the subtree rooted at the given event
    stMatrix_destruct(getSubMatrix(tree)); //This cleans up the substitution matrix for the root of the remodeled tree.
    free(((void **) stTree_getClientData(tree))[2]);
    stMatrix *rootMat = generateSubstitutionMatrix(0.0);
    ((void **) stTree_getClientData(tree))[0] = rootMat; //And this parameterizes the substitution matrix of
    ((void **) stTree_getClientData(tree))[2] = phyloNodeFast_construct(rootMat);
    //the parent branch of the root to have zero length.

    //The following builds out the subtree of the eventTree not represented by tree
    Event *pEvent = NULL;
    stTree *tree2 = tree;
    while ((pEvent = event_getParent(event)) != NULL) {
        stTree *tree3 = getPhylogeneticTree(pEvent, event, generateSubstitutionMatrix);
        stTree_setParent(tree3, tree2);
        tree2 = tree3;
        event = pEvent;
    }
    updateSubtreeDepths(tree);
    return tree;
}

void cleanupPhylogeneticTreeP(stTree *tree) {
    for(int64_t i=0; i<stTree_getChildNumber(tree); i++) {
        cleanupPhylogeneticTreeP(stTree_getChild(tree, i));
    }
    stMatrix_destruct(getSubMatrix(tree));
    free(((void **)stTree_getClientData(tree))[2]);
    free(stTree_getClientData(tree));
}

void cleanupPhylogeneticTree(stTree *tree) {
    /*
     * Frees the phylogenetic tree created by getPhylogeneticTreeRootedAtGivenEvent, including the associated substitution matrices.
     */
    cleanupPhylogeneticTreeP(tree);
    stTree_destruct(tree);
}

stMatrix *generateJukesCantorMatrix(double distance) {
    /*
     * Generator function to make substitution matrices for the Jukes-Cantor model.
     */
    return stMatrix_jukesCantor(distance, 4);
}

/////
// The following calls the ML string for a block from a set of base probabilities.
/////

char indexToChar(int64_t i) {
    switch (i) {
    case 0:
        return 'A';
    case 1:
        return 'C';
    case 2:
        return 'G';
    case 3:
        return 'T';
    default:
        assert(0); //This should not happen
        return 'N';
    }
}

static char *getMaxLikelihoodString(double *baseProbs, int64_t length) {
    /*
     * For the "baseProbs" 2d array of base probabilities generates a ML string of bases.
     * The baseProbs array is organised as
     * [ Prob of A at position 0, Prob of C at position 0, Prob of G at position 0, Prob of T at position 0,
     *   Prob of A at position 1, Prob of C at position 1, Prob of G at position 1, Prob of T at position 1,
     *   ...
     *  etc.
     *  The returned string is a an upper case string of A, C, G and T.
     *  Length is the length of the string.
     *  In case of bases at a position with equal probability a (somewhat) random base is chosen.
     */
    char *mlString = st_malloc(sizeof(char) * (length+1));
    for (int64_t i = 0; i < length; i++) {
        int64_t k = 0;
        double m = baseProbs[i * 4];
        for (int64_t j = 1; j < 4; j++) {
            double n = baseProbs[i * 4 + j];
            if (n > m || (n == m && st_random() > 0.5)) {
                k = j;
                m = n;
            }
        }
        mlString[i] = indexToChar(k); //Convert the index of the ML base to a A,C,G,T character.
    }
    mlString[length] = '\0';
    return mlString;
}

///
// The following functions are the meat of the Felsenstein's algorithm implementation.
///

static double *transformBaseProbsBySubstitutionMatrix(double *baseProbs, int64_t length, stMatrix *substitutionMatrix) {
    /*
     * Updates the array of base probs, as described in getMaxLikelihoodString by multiplying the vector of base
     * probabilities at each position by the given substitution matrix.
     * Returns the input array.
     */
    assert(stMatrix_n(substitutionMatrix) == 4);
    double v[4];
    for (int64_t i = 0; i < length; i++) {
        stMatrix_multiplySquareMatrixAndColumnVector2(substitutionMatrix, &(baseProbs[i * 4]), v);
        memcpy(&(baseProbs[i * 4]), v, sizeof(double) * 4);
    }
    return baseProbs;
}

double *getEmptyBaseProbsString(int64_t length) {
    /*
     * Gets an array of base probs, as described in getMaxLikelihoodString,
     * for a block of 'length' positions, in which each position is initialised to 1.0.
     */
    double *baseProbs = st_malloc(length * 4 * sizeof(double));
    for (int64_t i = 0; i < length * 4; i++) {
        baseProbs[i] = 1.0;
    }
    return baseProbs;
}

double *getBaseProbsString(Segment *segment) {
    /*
     * Gets an array of base probs, as described in getMaxLikelihoodString, representing
     * the input string.
     */
    char *string = segment_getString(segment);
    int64_t length = segment_getLength(segment);
    double *baseProbs = st_calloc(length * 4, sizeof(double)); //Gets the initial array initialised to 0.0 values
    for (int64_t i = 0; i < length; i++) {
        switch (toupper(string[i])) {
        case 'A':
            assert(baseProbs[i * 4] == 0.0);
            baseProbs[i * 4] = 1.0;
            break;
        case 'C':
            baseProbs[i * 4 + 1] = 1.0;
            break;
        case 'G':
            baseProbs[i * 4 + 2] = 1.0;
            break;
        case 'T':
            baseProbs[i * 4 + 3] = 1.0;
            break;
        default: //If N we treat marginalise over all possibilities.
            baseProbs[i * 4] = 1.0;
            baseProbs[i * 4 + 1] = 1.0;
            baseProbs[i * 4 + 2] = 1.0;
            baseProbs[i * 4 + 3] = 1.0;
            break;
        }
    }
    free(string);
    return baseProbs;
}

static void multiply(double *baseProbs1, double *baseProbs2, int64_t blockLength) {
    /*
     * Convenience function.
     * Updates baseProbs1, so that at each position i, baseProbs1[i] = baseProbs1[i] * baseProbs2[i], each
     * being the probability of a given base at a given position whose probability if the product of the initial probabilities.
     * Frees base probs2.
     */
    for (int64_t j = 0; j < blockLength * 4; j++) {
        baseProbs1[j] *= baseProbs2[j];
    }
    free(baseProbs2);
}

static int getFirstSegmentMatchingEvent(const void *a, const void *b) {
    Event *e1 = (Event *)a, *e2 = segment_getEvent((Segment *)b);
    assert(e1 != NULL && e2 != NULL);
    // Must order events the same way sortByEvent does, as this searches the list
    // it produced
    return cactusMisc_nameCompare(event_getName(e1), event_getName(e2));
}

static double *computeBaseProbs(stTree *tree, stList *eventSortedSegments, int64_t blockLength) {
    /*
     * This is the Felsenstein's function to compute the probabilities of each base at each position of the block for the given root node of tree
     * (which is a phylogenetic tree and attached substitution matrices created by getSubstitutionTreeRootedAtGivenEvent).
     */
    //The code is recursive.
    if (stTree_getChildNumber(tree) > 0) { //Case root is an internal node.
        double *baseProbs = computeBaseProbs(stTree_getChild(tree, 0), eventSortedSegments, blockLength);
        int64_t i=1;
        // While there are no base probs, cos the subtree is empty replace base probs with those from another branch
        while(baseProbs == NULL && i < stTree_getChildNumber(tree)) {
            baseProbs = computeBaseProbs(stTree_getChild(tree, i++), eventSortedSegments, blockLength);
        }
        // Now that we have base probs combine the remaining branches
        while(i < stTree_getChildNumber(tree)) {
            double *baseProbs2 = computeBaseProbs(stTree_getChild(tree, i++), eventSortedSegments, blockLength);
            if(baseProbs2 != NULL) {
                multiply(baseProbs, baseProbs2, blockLength);
            }
        }
        return baseProbs == NULL ? NULL : transformBaseProbsBySubstitutionMatrix(baseProbs, blockLength, getSubMatrix(tree));
    } else { //Case root is a leaf
        Event *event = getEvent(tree);
        int64_t i = stList_binarySearchFirstIndex(eventSortedSegments, event, getFirstSegmentMatchingEvent);
        if(i == -1) {
            return NULL;
        }
        double *baseProbs = transformBaseProbsBySubstitutionMatrix(getBaseProbsString(stList_get(eventSortedSegments, i)),
                                                                   blockLength, getSubMatrix(tree));
        while(++i < stList_length(eventSortedSegments)) {
            Segment *segment = stList_get(eventSortedSegments, i);
            if(segment_getEvent(segment) != event) {
                break;
            }
            multiply(baseProbs, transformBaseProbsBySubstitutionMatrix(getBaseProbsString(segment), blockLength, getSubMatrix(tree)), blockLength);
        }
        return baseProbs;
    }
}

////
// The following is used to soft-mask (make lower case) bases deemed to be repetitive in the source genomes.
////

void maskAncestralRepeatBases(Block *block, stList *segments, char *mlString) {
    /*
     * Soft masks the positions in the mlString that are deemed to be repetitive. A position is repetitive
     * if greater than 50% of the bases from which it is derived are not upper case.
     */
    //assert(block_getInstanceNumber(block) == stList_length(segments));

    int64_t l = block_getLength(block), j = stList_length(segments);
    int64_t *upperCounts = st_calloc(l, sizeof(int64_t)); //Counts of upper case bases at each position of the block.
    int64_t *nCounts = st_calloc(l, sizeof(int64_t)); //Counts of Ns at each position of the block.

    //Iterate through the sequences of the segments of a block and collate the number of upper case bases.
    for(int64_t i=0; i<j; i++) {
        Segment *segment = stList_get(segments, i);
        assert(segment_getSequence(segment) != NULL);
        char *string = segment_getString(segment);
        for (int64_t k = 0; k < l; k++) {
            char uC = toupper(string[k]);
            upperCounts[k] += uC == string[k] ? 1 : 0;
            nCounts[k] += (uC != 'A' && uC != 'C' && uC != 'G' && uC != 'T' ? 1 : 0);
        }
        free(string);
    }

    //Convert any upper case character to lower case if the majority of bases
    //from which it is derived are not upper case.
    for (int64_t i = 0; i < l; i++) {
        if (nCounts[i] == j) {
            mlString[i] = 'N';
        }
        if (upperCounts[i] <= j / 2) {
            mlString[i] = tolower(mlString[i]);
        }
    }

    //Cleanup
    free(upperCounts);
    free(nCounts);
}

static int sortByEvent(const void *a, const void *b) {
    Event *e1 = segment_getEvent((Segment *)a), *e2 = segment_getEvent((Segment *)b);
    assert(e1 != NULL && e2 != NULL);
    // By name rather than by address: the addresses order the events differently
    // from one run to the next, and the order the segments are summed in decides
    // the ancestral bases.  Segment name breaks ties, so the order is total.
    int i = cactusMisc_nameCompare(event_getName(e1), event_getName(e2));
    if (i != 0) {
        return i;
    }
    return cactusMisc_nameCompare(segment_getName((Segment *)a), segment_getName((Segment *)b));
}

static stList *segmentsSortedByEvent(Block *block) {
    /*
     * Returns a list of segments in the block sorted by event
     */

    // Get the list of segments
    stList *segments = stList_construct();
    Block_InstanceIterator *segmentIt = block_getInstanceIterator(block);
    Segment *segment;
    while ((segment = block_getNext(segmentIt)) != NULL) {
        if (segment_getSequence(segment) != NULL) {
            stList_append(segments, segment);
        }
    }
    block_destructInstanceIterator(segmentIt);

    // Sort the segments by event
    stList_sort(segments, sortByEvent);

    return segments;
}

static int sortByEventPtr(const void *a, const void *b) {
    Segment *s1 = *(Segment * const *)a;
    Segment *s2 = *(Segment * const *)b;
    return sortByEvent(s1, s2);
}

#if !defined(__AVX2__) && defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
static double *transformBaseProbsFast(double *baseProbs, int64_t length, const PhyloNodeFast *fast) {
#if defined(__AVX2__)
    __m256d c0 = _mm256_loadu_pd(fast->col[0]);
    __m256d c1 = _mm256_loadu_pd(fast->col[1]);
    __m256d c2 = _mm256_loadu_pd(fast->col[2]);
    __m256d c3 = _mm256_loadu_pd(fast->col[3]);
    for (int64_t i = 0; i < length; i++) {
        double *p = baseProbs + i * 4;
        /* Separate vmulpd + vaddpd matches stMatrix.c (vmulsd + vaddsd) bit-for-bit in IEEE-754! */
        __m256d acc = _mm256_setzero_pd();
        acc = _mm256_add_pd(acc, _mm256_mul_pd(c0, _mm256_set1_pd(p[0])));
        acc = _mm256_add_pd(acc, _mm256_mul_pd(c1, _mm256_set1_pd(p[1])));
        acc = _mm256_add_pd(acc, _mm256_mul_pd(c2, _mm256_set1_pd(p[2])));
        acc = _mm256_add_pd(acc, _mm256_mul_pd(c3, _mm256_set1_pd(p[3])));
        _mm256_storeu_pd(p, acc);
    }
#else
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif
    for (int64_t i = 0; i < length; i++) {
        double *p = baseProbs + i * 4;
        double v0 = p[0], v1 = p[1], v2 = p[2], v3 = p[3];
        for (int r = 0; r < 4; r++) {
            double acc = 0.0;
            acc = acc + fast->col[0][r] * v0;
            acc = acc + fast->col[1][r] * v1;
            acc = acc + fast->col[2][r] * v2;
            acc = acc + fast->col[3][r] * v3;
            p[r] = acc;
        }
    }
#endif
    return baseProbs;
}

static inline void multiplyFast(double * restrict dst, const double * restrict src, int64_t blockLength) {
    int64_t total = blockLength * 4;
#if defined(__AVX2__)
    int64_t j = 0;
    for (; j + 4 <= total; j += 4) {
        __m256d a = _mm256_loadu_pd(dst + j);
        __m256d b = _mm256_loadu_pd(src + j);
        _mm256_storeu_pd(dst + j, _mm256_mul_pd(a, b));
    }
#else
    for (int64_t j = 0; j < total; j++) {
        dst[j] *= src[j];
    }
#endif
}

static int64_t findFirstSegmentForEvent(Segment * const *segs, int64_t numSegs, Event *event) {
    Name targetName = event_getName(event);
    int64_t lo = 0, hi = numSegs;
    while (lo < hi) {
        int64_t mid = lo + ((hi - lo) >> 1);
        Name midName = event_getName(segment_getEvent(segs[mid]));
        if (cactusMisc_nameCompare(midName, targetName) < 0) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo < numSegs && segment_getEvent(segs[lo]) == event) {
        return lo;
    }
    return -1;
}

static double *computeBaseProbsFast(stTree *tree, Segment * const *segs, int64_t numSegs,
        const uint8_t *segCodes, int64_t blockLength, double *dpBase) {
    int64_t nChildren = stTree_getChildNumber(tree);
    const PhyloNodeFast *fast = getFastNode(tree);
    if (nChildren > 0) {
        double *baseProbs = computeBaseProbsFast(stTree_getChild(tree, 0), segs, numSegs, segCodes, blockLength, dpBase);
        int64_t i = 1;
        while (baseProbs == NULL && i < nChildren) {
            baseProbs = computeBaseProbsFast(stTree_getChild(tree, i++), segs, numSegs, segCodes, blockLength, dpBase);
        }
        double *childScratch = dpBase + blockLength * 4;
        while (i < nChildren) {
            double *bp2 = computeBaseProbsFast(stTree_getChild(tree, i++), segs, numSegs, segCodes, blockLength, childScratch);
            if (bp2 != NULL) {
                multiplyFast(baseProbs, bp2, blockLength);
            }
        }
        return baseProbs == NULL ? NULL : transformBaseProbsFast(baseProbs, blockLength, fast);
    } else {
        Event *event = getEvent(tree);
        int64_t idx = findFirstSegmentForEvent(segs, numSegs, event);
        if (idx < 0) {
            return NULL;
        }
        const uint8_t *codes = segCodes + idx * blockLength;
        double *out = dpBase;
#if defined(__AVX2__)
        for (int64_t k = 0; k < blockLength; k++) {
            _mm256_storeu_pd(out + k * 4, _mm256_loadu_pd(fast->leafLut[codes[k]]));
        }
#else
        for (int64_t k = 0; k < blockLength; k++) {
            memcpy(out + k * 4, fast->leafLut[codes[k]], 4 * sizeof(double));
        }
#endif
        while (++idx < numSegs && segment_getEvent(segs[idx]) == event) {
            const uint8_t *codes2 = segCodes + idx * blockLength;
#if defined(__AVX2__)
            for (int64_t k = 0; k < blockLength; k++) {
                __m256d cur = _mm256_loadu_pd(out + k * 4);
                __m256d lv = _mm256_loadu_pd(fast->leafLut[codes2[k]]);
                _mm256_storeu_pd(out + k * 4, _mm256_mul_pd(cur, lv));
            }
#else
            for (int64_t k = 0; k < blockLength; k++) {
                const double *lv = fast->leafLut[codes2[k]];
                double *p = out + k * 4;
                p[0] *= lv[0];
                p[1] *= lv[1];
                p[2] *= lv[2];
                p[3] *= lv[3];
            }
#endif
        }
        return out;
    }
}

typedef struct {
    Segment **segs;
    size_t capSegs;
    uint8_t *segCodes;
    size_t capCodes;
    int32_t *countsBuf; /* upperCounts[L] followed by nCounts[L] */
    size_t capCounts;
    double *dpPool;
    size_t capDpDoubles;
} TlMlArena;

#if defined(__GNUC__) || defined(__clang__)
static __thread TlMlArena tlMlArena = {0};
#else
static TlMlArena tlMlArena = {0};
#endif

static void tlMlArena_ensure(TlMlArena *a, size_t nSegs, size_t blockLen, size_t maxDepth) {
    if (nSegs > a->capSegs) {
        size_t nc = a->capSegs ? a->capSegs * 2 : 32;
        while (nc < nSegs) nc *= 2;
        free(a->segs);
        a->segs = st_malloc(nc * sizeof(Segment *));
        a->capSegs = nc;
    }
    size_t needCodes = nSegs * blockLen;
    if (needCodes > a->capCodes) {
        size_t nc = a->capCodes ? a->capCodes * 2 : 65536;
        while (nc < needCodes) nc *= 2;
        free(a->segCodes);
        a->segCodes = st_malloc(nc);
        a->capCodes = nc;
    }
    size_t needCounts = blockLen * 2;
    if (needCounts > a->capCounts) {
        size_t nc = a->capCounts ? a->capCounts * 2 : 32768;
        while (nc < needCounts) nc *= 2;
        free(a->countsBuf);
        a->countsBuf = st_malloc(nc * sizeof(int32_t));
        a->capCounts = nc;
    }
    size_t needDp = (maxDepth + 2) * blockLen * 4;
    if (needDp > a->capDpDoubles) {
        size_t nc = a->capDpDoubles ? a->capDpDoubles * 2 : 131072;
        while (nc < needDp) nc *= 2;
        free(a->dpPool);
        a->dpPool = st_malloc(nc * sizeof(double));
        a->capDpDoubles = nc;
    }
}

static void tlMlArena_trimIfHuge(TlMlArena *a) {
    enum { MAX_RETAIN_BYTES = 32 * 1024 * 1024 };
    if (a->capDpDoubles * sizeof(double) > MAX_RETAIN_BYTES) {
        free(a->dpPool);
        a->dpPool = NULL;
        a->capDpDoubles = 0;
    }
    if (a->capCodes > MAX_RETAIN_BYTES) {
        free(a->segCodes);
        a->segCodes = NULL;
        a->capCodes = 0;
    }
    if (a->capCounts * sizeof(int32_t) > MAX_RETAIN_BYTES) {
        free(a->countsBuf);
        a->countsBuf = NULL;
        a->capCounts = 0;
    }
}

static void mlBlockTies_append(MlBlockTies *ties, int64_t skipsBefore, int64_t pos, const double probs[4], uint8_t makeLower) {
    if (ties->numSites == ties->capSites) {
        int64_t nc = ties->capSites ? ties->capSites * 2 : 8;
        ties->sites = st_realloc(ties->sites, (size_t)nc * sizeof(MlTieSite));
        ties->capSites = nc;
    }
    MlTieSite *s = &ties->sites[ties->numSites++];
    s->skipsBefore = skipsBefore;
    s->pos = pos;
    memcpy(s->probs, probs, 4 * sizeof(double));
    s->makeLower = makeLower;
}

void mlBlockTies_cleanup(MlBlockTies *ties) {
    if (ties->sites != NULL) {
        free(ties->sites);
        ties->sites = NULL;
    }
    ties->numSites = 0;
    ties->capSites = 0;
    ties->trailingSkips = 0;
}

void resolveBlockMLTiesSequential(char *dst, const MlBlockTies *ties) {
    static const char idx2base[4] = { 'A', 'C', 'G', 'T' };
    for (int64_t s = 0; s < ties->numSites; s++) {
        const MlTieSite *site = &ties->sites[s];
        for (int64_t r = 0; r < site->skipsBefore; r++) {
            (void)st_random();
        }
        int k = 0;
        double m = site->probs[0];
        for (int j = 1; j < 4; j++) {
            double n = site->probs[j];
            if (n > m || (n == m && st_random() > 0.5)) {
                k = j;
                m = n;
            }
        }
        char c = idx2base[k];
        if (site->makeLower) {
            c = (char)(c + ('a' - 'A'));
        }
        dst[site->pos] = c;
    }
    for (int64_t r = 0; r < ties->trailingSkips; r++) {
        (void)st_random();
    }
}

enum { ML_STRIPE_COLS = 2048 };

void computeBlockMLSliceIntoBufferParallel(stTree *tree, Block *block, int64_t colOffset, int64_t sliceLen,
        char *dst, MlBlockTies *outTies) {
    if (outTies != NULL) {
        outTies->sites = NULL;
        outTies->numSites = 0;
        outTies->capSites = 0;
        outTies->trailingSkips = 0;
    }
    if (sliceLen <= 0) {
        return;
    }
    if (block_getInstanceNumber(block) == 1 && segment_getEvent(block_getFirst(block)) == getEvent(tree)) {
        memset(dst, 'N', (size_t)sliceLen);
        return;
    }

    TlMlArena *a = &tlMlArena;
    int64_t instBound = block_getInstanceNumber(block);
    int32_t maxDepth = getFastNode(tree)->subtreeDepth;
    size_t stripeCap = (size_t)(sliceLen < ML_STRIPE_COLS ? sliceLen : ML_STRIPE_COLS);
    tlMlArena_ensure(a, (size_t)(instBound > 0 ? instBound : 1), stripeCap, (size_t)maxDepth);

    int64_t numSegs = 0;
    Block_InstanceIterator *segmentIt = block_getInstanceIterator(block);
    Segment *segment;
    while ((segment = block_getNext(segmentIt)) != NULL) {
        if (segment_getSequence(segment) != NULL) {
            if ((size_t)numSegs == a->capSegs) {
                tlMlArena_ensure(a, a->capSegs * 2, stripeCap, (size_t)maxDepth);
            }
            a->segs[numSegs++] = segment;
        }
    }
    block_destructInstanceIterator(segmentIt);
    tlMlArena_ensure(a, (size_t)(numSegs > 0 ? numSegs : 1), stripeCap, (size_t)maxDepth);

    if (numSegs > 1) {
        if (numSegs <= 16) {
            for (int64_t i = 1; i < numSegs; i++) {
                Segment *cur = a->segs[i];
                int64_t j = i;
                while (j > 0 && sortByEvent(a->segs[j - 1], cur) > 0) {
                    a->segs[j] = a->segs[j - 1];
                    j--;
                }
                a->segs[j] = cur;
            }
        } else {
            qsort(a->segs, (size_t)numSegs, sizeof(Segment *), sortByEventPtr);
        }
    }

    static const char idx2base[4] = { 'A', 'C', 'G', 'T' };
    int64_t halfSegs = numSegs / 2;
    int64_t pendingSkips = 0;

    for (int64_t relOff = 0; relOff < sliceLen; relOff += ML_STRIPE_COLS) {
        int64_t curL = sliceLen - relOff;
        if (curL > ML_STRIPE_COLS) {
            curL = ML_STRIPE_COLS;
        }
        int32_t *upperCounts = a->countsBuf;
        int32_t *nCounts = a->countsBuf + curL;
        memset(a->countsBuf, 0, (size_t)(2 * curL) * sizeof(int32_t));
        for (int64_t s = 0; s < numSegs; s++) {
            segment_unpackCodesAndMaskCounts(a->segs[s], colOffset + relOff, curL,
                    a->segCodes + s * curL, upperCounts, nCounts);
        }

        double *baseProbs = computeBaseProbsFast(tree, a->segs, numSegs, a->segCodes, curL, a->dpPool);
        if (baseProbs == NULL) {
            baseProbs = a->dpPool;
            for (int64_t i = 0; i < curL * 4; i++) {
                baseProbs[i] = 1.0;
            }
        }

        char *subDst = dst + relOff;
        if (outTies == NULL) {
            for (int64_t i = 0; i < curL; i++) {
                const double *bp = baseProbs + i * 4;
                int k = 0;
                double m = bp[0];
                for (int j = 1; j < 4; j++) {
                    double n = bp[j];
                    if (n > m || (n == m && st_random() > 0.5)) {
                        k = j;
                        m = n;
                    }
                }
                char c = (nCounts[i] == numSegs) ? 'N' : idx2base[k];
                if (upperCounts[i] <= halfSegs) {
                    c = (char)(c + ('a' - 'A'));
                }
                subDst[i] = c;
            }
        } else {
            for (int64_t i = 0; i < curL; i++) {
                const double *bp = baseProbs + i * 4;
                int k = 0;
                double m = bp[0];
                int tiesAtPos = 0;
                for (int j = 1; j < 4; j++) {
                    double n = bp[j];
                    if (n > m) {
                        k = j;
                        m = n;
                    } else if (n == m) {
                        tiesAtPos++;
                    }
                }
                bool allN = (nCounts[i] == numSegs);
                uint8_t makeLower = (uint8_t)(upperCounts[i] <= halfSegs);
                if (tiesAtPos == 0) {
                    char c = allN ? 'N' : idx2base[k];
                    if (makeLower) {
                        c = (char)(c + ('a' - 'A'));
                    }
                    subDst[i] = c;
                } else if (allN) {
                    pendingSkips += tiesAtPos;
                    subDst[i] = makeLower ? 'n' : 'N';
                } else {
                    mlBlockTies_append(outTies, pendingSkips, relOff + i, bp, makeLower);
                    pendingSkips = 0;
                }
            }
        }
    }

    if (outTies != NULL) {
        outTies->trailingSkips = pendingSkips;
    }
}

void computeBlockMLIntoBufferParallel(stTree *tree, Block *block, char *dst, MlBlockTies *outTies) {
    computeBlockMLSliceIntoBufferParallel(tree, block, 0, block_getLength(block), dst, outTies);
}

char *getMaximumLikelihoodString(stTree *tree, Block *block) {
    /*
     * Computes a maximum likelihood (ML) string for a given block.
     */
    int64_t L = block_getLength(block);
    char *mlString = st_malloc((size_t)(L + 1));
    computeBlockMLIntoBufferParallel(tree, block, mlString, NULL);
    mlString[L] = '\0';
    return mlString;
}
