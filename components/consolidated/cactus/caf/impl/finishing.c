#include <stdlib.h>
#include <string.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "sonLib.h"
#include "cactus.h"
#include "stPinchGraphs.h"
#include "stCactusGraphs.h"
#include "stCaf.h"

///////////////////////////////////////////////////////////////////////////
// Convert the complete cactus graph/pinch graph into filled out set of flowers
///////////////////////////////////////////////////////////////////////////

typedef struct _cafPendingBlock {
    Block *block;
    stPinchBlock *pinchBlock;
    Name segBaseName;
    int64_t flowerIdx;
    bool pinchEndOrient;
} CafPendingBlock;

typedef struct _cafPendingEndCopy {
    End *dstEnd;
    End *originEnd;
    int64_t flowerIdx;
} CafPendingEndCopy;

typedef struct _cafFinishState {
    Flower *parentFlower;
    Flower **nodeFlowers;
    Group **nodeGroups;
    uint8_t *flowerAlive;
    int64_t numNodes;
    CafPendingBlock *blocks;
    int64_t numBlocks, capBlocks;
    CafPendingEndCopy *endCopies;
    int64_t numEndCopies, capEndCopies;
} CafFinishState;

static inline void cafFinishState_addBlock(CafFinishState *s, Block *block, stPinchBlock *pinchBlock,
                                           Name segBaseName, int64_t flowerIdx, bool pinchEndOrient) {
    if (s->numBlocks == s->capBlocks) {
        s->capBlocks = s->capBlocks == 0 ? 4096 : s->capBlocks * 2;
        s->blocks = st_realloc(s->blocks, (size_t)s->capBlocks * sizeof(CafPendingBlock));
    }
    CafPendingBlock *pb = &s->blocks[s->numBlocks++];
    pb->block = block;
    pb->pinchBlock = pinchBlock;
    pb->segBaseName = segBaseName;
    pb->flowerIdx = flowerIdx;
    pb->pinchEndOrient = pinchEndOrient;
}

static inline void cafFinishState_addEndCopy(CafFinishState *s, End *dstEnd, End *originEnd, int64_t flowerIdx) {
    if (s->numEndCopies == s->capEndCopies) {
        s->capEndCopies = s->capEndCopies == 0 ? 4096 : s->capEndCopies * 2;
        s->endCopies = st_realloc(s->endCopies, (size_t)s->capEndCopies * sizeof(CafPendingEndCopy));
    }
    CafPendingEndCopy *pe = &s->endCopies[s->numEndCopies++];
    pe->dstEnd = dstEnd;
    pe->originEnd = originEnd;
    pe->flowerIdx = flowerIdx;
}

// Functions used to record the flower ends on the pinch ends. Every pinch end's data slot holds the End (of
// some flower) it corresponds to, or NULL where that end's block has not yet been made into a flower block.

static void setPinchBlockEndsToEndsPP(stPinchBlock *pinchBlock, bool orientation, End *end) {
    stPinchEnd *pinchEnd = stPinchBlock_getEnd(pinchBlock, orientation);
    assert(pinchEnd != NULL);
    if (stPinchEnd_getData(pinchEnd) == NULL) {
        stPinchEnd_setData(pinchEnd, end);
    } else {
        assert(stPinchEnd_getData(pinchEnd) == end);
    }
}

static void setPinchBlockEndsToEndsP(stPinchSegment *pinchSegment, bool endOrientation, Cap *cap) {
    stPinchBlock *pinchBlock = stPinchSegment_getBlock(pinchSegment);
    assert(pinchBlock != NULL);
    assert(cap != NULL);
    End *end = end_getPositiveOrientation(cap_getEnd(cap));
    assert(end != NULL);
    assert(!end_isBlockEnd(end));
    assert(end_getOrientation(end));
    assert(!end_getOrientation(end_getReverse(end)));
    setPinchBlockEndsToEndsPP(pinchBlock, endOrientation, end_getReverse(end));
    setPinchBlockEndsToEndsPP(pinchBlock, !endOrientation, end);
}

static void setPinchEndsToEnds(stPinchThreadSet *threadSet, Flower *parentFlower) {
    stPinchThreadSet_clearEndData(threadSet); //the slots held the cactus nodes while the graph was built
    stPinchThreadSetIt pinchThreadIt = stPinchThreadSet_getIt(threadSet);
    stPinchThread *pinchThread;
    while ((pinchThread = stPinchThreadSetIt_getNext(&pinchThreadIt))) {
        Cap *cap = flower_getCap(parentFlower, stPinchThread_getName(pinchThread));
        assert(cap != NULL);
        stPinchSegment *pinchSegment = stPinchThread_getFirst(pinchThread);
        setPinchBlockEndsToEndsP(pinchSegment, stPinchSegment_getBlockOrientation(pinchSegment), cap);
        pinchSegment = stPinchThread_getLast(pinchThread);
        setPinchBlockEndsToEndsP(pinchSegment, !stPinchSegment_getBlockOrientation(pinchSegment), cap_getAdjacency(cap));
    }
}

// Functions used to build the empty flower hierarchy

static inline bool isPureDegree2BlockLinkNode(stCactusNode *cactusNode,
                                              stCactusEdgeEnd *ee1,
                                              stCactusEdgeEnd *ee2,
                                              stPinchComponent *deadEndComponent) {
    if (stCactusEdgeEnd_isChainEnd(ee1) || stCactusEdgeEnd_isChainEnd(ee2)) {
        return false;
    }
    stCactusNodeEdgeEndIt it = stCactusNode_getEdgeEndIt(cactusNode);
    stCactusEdgeEnd *a = stCactusNodeEdgeEndIt_getNext(&it);
    stCactusEdgeEnd *b = stCactusNodeEdgeEndIt_getNext(&it);
    if (a == NULL || b == NULL || stCactusNodeEdgeEndIt_getNext(&it) != NULL) {
        return false;
    }
    if (!((a == ee1 && b == ee2) || (a == ee2 && b == ee1))) {
        return false;
    }
    stPinchComponent *comp = stCactusNode_getObject(cactusNode);
    if (comp == NULL || comp->next != NULL || comp == deadEndComponent || comp->length != 2) {
        return false;
    }
    stPinchEnd *pe0 = comp->ends[0];
    stPinchEnd *pe1 = comp->ends[1];
    if (pe0 == pe1) {
        return false;
    }
    if (stPinchEnd_getData(pe0) != NULL || stPinchEnd_getData(pe1) != NULL) {
        return false;
    }
    stPinchEnd *eObj1 = stCactusEdgeEnd_getObject(ee1);
    stPinchEnd *eObj2 = stCactusEdgeEnd_getObject(ee2);
    return (eObj1 == pe0 && eObj2 == pe1) || (eObj1 == pe1 && eObj2 == pe0);
}

static stList *makeEmptyFlowers(stCactusNode *cactusNode, Flower *flower, stPinchThreadSet *threadSet,
                                stPinchComponent *deadEndComponent, CafFinishState *state, bool isRoot);

static void makeEmptyFlowers2(stCactusEdgeEnd *cactusEdgeEnd, Flower *flower, stPinchThreadSet *threadSet,
                              stPinchComponent *deadEndComponent, CafFinishState *state, stList *containedStubEnds) {
    // Iterate around a chain in the flower creating the nested flowers
    cactusEdgeEnd = stCactusEdgeEnd_getOtherEdgeEnd(cactusEdgeEnd);
    if (!stCactusEdgeEnd_isChainEnd(cactusEdgeEnd)) { //We have a non-trivial chain
        do {
            stCactusEdgeEnd *linkedCactusEdgeEnd = stCactusEdgeEnd_getLink(cactusEdgeEnd);

            // Get the cactus node for the link in the chain
            stCactusNode *cactusNode = stCactusEdgeEnd_getNode(cactusEdgeEnd);
            assert(cactusNode == stCactusEdgeEnd_getNode(linkedCactusEdgeEnd));

            // Make a new group
            Group *group = group_construct2(flower);
            int64_t childIdx = stCactusNode_getIndex(cactusNode);
            assert(state->nodeFlowers[childIdx] == NULL && state->nodeGroups[childIdx] == NULL);

            if (isPureDegree2BlockLinkNode(cactusNode, cactusEdgeEnd, linkedCactusEdgeEnd, deadEndComponent)) {
                // Pure degree-2 block-link leaf node: nestedFlower has 0 sub-chains, 0 blocks, and 0 parent stub ends,
                // so fillOutFlowers would create 1 inner Group + 1 inner Chain (2 unique IDs) and immediately destruct
                // nestedFlower back into a leaf group. Record group directly and reserve those 2 IDs at fillOutChain time.
                state->nodeGroups[childIdx] = group;
            } else {
                //Make a nested flower
                Flower *nestedFlower = group_makeEmptyNestedFlower(group);
                state->nodeFlowers[childIdx] = nestedFlower;

                //Fill out stack
                stList *nestedStubEnds =
                        makeEmptyFlowers(cactusNode, nestedFlower, threadSet, deadEndComponent, state, 0);
                assert(nestedStubEnds != NULL);

                // Add all the stub ends in the nested flower
                stList_appendAll(containedStubEnds, nestedStubEnds);
                stList_destruct(nestedStubEnds);
            }

            // Move to the next link in the chain
            cactusEdgeEnd = stCactusEdgeEnd_getOtherEdgeEnd(linkedCactusEdgeEnd);
        } while (!stCactusEdgeEnd_isChainEnd(cactusEdgeEnd));
    }
}

static int sort_pinch_ends(const void *a, const void *b) {
    End *end1 = stPinchEnd_getData((const stPinchEnd *)a);
    End *end2 = stPinchEnd_getData((const stPinchEnd *)b);
    assert(end1 != NULL && end2 != NULL);
    return (int)cactusMisc_nameCompare(end_getName(end1), end_getName(end2));
}

static stList *makeEmptyFlowers(stCactusNode *cactusNode, Flower *flower, stPinchThreadSet *threadSet,
                                stPinchComponent *deadEndComponent, CafFinishState *state, bool isRoot) {
    stList *containedStubEnds = stList_construct(); // The stub ends that are contained in this flower or nested
    // versions of it

    // Iterate through each incident chain
    stCactusNodeEdgeEndIt cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
    stCactusEdgeEnd *cactusEdgeEnd;
    while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt))) { // For each end
        // If is a chain end and in the right orientation
        if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)) {
            makeEmptyFlowers2(cactusEdgeEnd, flower, threadSet, deadEndComponent,
                              state, containedStubEnds); // Make the empty flowers
        }
    }

    if(!isRoot) {
        assert(flower_getEndNumber(flower) == 0);
        const int64_t nodeIdx = stCactusNode_getIndex(cactusNode);

        // Add in the stub ends that are contained in this flower
        for (stPinchComponent *adjacencyComponent = stCactusNode_getObject(cactusNode); adjacencyComponent != NULL; adjacencyComponent = adjacencyComponent->next) {
            for(int64_t j=0; j<adjacencyComponent->length; j++) {
                stPinchEnd *pinchEnd = adjacencyComponent->ends[j];
                End *end = stPinchEnd_getData(pinchEnd);
                if(end != NULL) {
                    // Deal with components for dead ends of free stubs
                    if (adjacencyComponent->length == 1 && !end_getOrientation(end)) {
                        continue;
                    }
                    stList_append(containedStubEnds, pinchEnd);
                }
            }
        }

        // Sort the stub ends so they are added in order
        stList_sort(containedStubEnds, sort_pinch_ends);

        // Add stub end shells into the flower (caps populated in Parallel Pass B)
        for (int64_t i = 0; i < stList_length(containedStubEnds); i++) {
            stPinchEnd *pinchEnd = stList_get(containedStubEnds, i);
            End *end = stPinchEnd_getData(pinchEnd);
            assert(end != NULL);
            assert(flower_getEnd(flower, end_getName(end)) == NULL);
            End *originEnd = flower_getEnd(state->parentFlower, end_getName(end));
            assert(originEnd != NULL);
            End *end2 = end_copyConstructShell(end_getPositiveOrientation(end), flower);
            cafFinishState_addEndCopy(state, end2, originEnd, nodeIdx);

            // The end now maps to its copy in this flower
            stPinchEnd_setData(pinchEnd, end2);

            // Set the group
            assert(end_getFlower(end) != NULL);
            Group *group = flower_getParentGroup(end_getFlower(end));
            if(group != NULL && group_getFlower(group) == flower) {
                end_setGroup(end2, group);
            }
        }

        return containedStubEnds;
    }
    else { // At the root of this hierarchy, so stub ends are already present
        for (int64_t i = 0; i < stList_length(containedStubEnds); i++) {
            stPinchEnd *pinchEnd = stList_get(containedStubEnds, i);
            End *end = stPinchEnd_getData(pinchEnd);
            assert(end != NULL);
            End *end2 = flower_getEnd(flower, end_getName(end));
            assert(end2 != NULL);

            // Set the group
            assert(end_getFlower(end) != NULL);
            Group *group = flower_getParentGroup(end_getFlower(end));
            if(group != NULL && group_getFlower(group) == flower) {
                end_setGroup(end2, group);
            }
        }

        stList_destruct(containedStubEnds);
        return NULL;
    }
}

//Functions for going from cactus/pinch ends to flower ends and updating flower structure as necessary

static End *convertPinchBlockEndToEnd(stPinchEnd *pinchEnd, Flower *flower) {
    End *end = stPinchEnd_getData(pinchEnd);
    if (end == NULL) { //Happens if pinch end represents end of a block in flower that has not yet been defined.
        return NULL;
    }
    // The recorded end is the one in the flower that made the block, so most of the time it is the end
    // wanted and the lookup by name in the flower can be skipped
    End *end2 = end_getFlower(end) == flower ? end_getPositiveOrientation(end) : flower_getEnd(flower, end_getName(end));
    assert(end2 != NULL);
    assert(end_getOrientation(end2));
    return end_getOrientation(end) ? end2 : end_getReverse(end2);
}

static End *convertCactusEdgeEndToEnd(stCactusEdgeEnd *cactusEdgeEnd, Flower *flower) {
    return convertPinchBlockEndToEnd(stCactusEdgeEnd_getObject(cactusEdgeEnd), flower);
}

//Functions to create blocks

static void makeBlockP(stPinchEnd *pinchEnd, End *end) {
    assert(stPinchEnd_getData(pinchEnd) == NULL);
    stPinchEnd_setData(pinchEnd, end);
}

static void makeBlock(stCactusEdgeEnd *cactusEdgeEnd, Flower *flower, int64_t flowerIdx, CafFinishState *state) {
    stPinchEnd *pinchEnd = stCactusEdgeEnd_getObject(cactusEdgeEnd);
    assert(pinchEnd != NULL);
    stPinchBlock *pinchBlock = stPinchEnd_getBlock(pinchEnd);
    int64_t degree = (int64_t)stPinchBlock_getDegree(pinchBlock);
    Name baseName = cactusDisk_getUniqueIDInterval(flower_getCactusDisk(flower), 3 + 3 * degree);
    Block *block = block_constructWithName(baseName, stPinchBlock_getLength(pinchBlock), flower);
    cafFinishState_addBlock(state, block, pinchBlock, baseName + 3, flowerIdx, stPinchEnd_getOrientation(pinchEnd));
    makeBlockP(pinchEnd, block_get5End(block));
    stPinchEnd *otherPinchBlockEnd = stCactusEdgeEnd_getObject(stCactusEdgeEnd_getOtherEdgeEnd(cactusEdgeEnd));
    makeBlockP(otherPinchBlockEnd, block_get3End(block));
}

//Functions to generate the chains of a flower

static void fillOutFlowers(stCactusNode *cactusNode, Flower *flower, bool orientation, stPinchThreadSet *threadSet,
                           Flower *parentFlower, stPinchComponent *deadEndComponent,
                           CafFinishState *state);

static void fillOutChain(stCactusEdgeEnd *cactusEdgeEnd, Flower *flower, int64_t flowerIdx, bool orientation,
                         stPinchThreadSet *threadSet, Flower *parentFlower, stPinchComponent *deadEndComponent,
                         CafFinishState *state, bool fillOutNestedFlowers) {
    cactusEdgeEnd = stCactusEdgeEnd_getOtherEdgeEnd(cactusEdgeEnd);
    if (!stCactusEdgeEnd_isChainEnd(cactusEdgeEnd)) { //We have a non-trivial chain
        Chain *chain = fillOutNestedFlowers ? chain_construct(flower) : NULL;
        do {
            stCactusEdgeEnd *linkedCactusEdgeEnd = stCactusEdgeEnd_getLink(cactusEdgeEnd);
            if (convertCactusEdgeEndToEnd(linkedCactusEdgeEnd, flower) == NULL) { //Make subsequent block
                makeBlock(linkedCactusEdgeEnd, flower, flowerIdx, state);
            }

            if(fillOutNestedFlowers) {
                stCactusNode *cactusNode = stCactusEdgeEnd_getNode(cactusEdgeEnd);
                assert(cactusNode == stCactusEdgeEnd_getNode(linkedCactusEdgeEnd));
                int64_t childIdx = stCactusNode_getIndex(cactusNode);
                Flower *nestedFlower = state->nodeFlowers[childIdx];
                Group *group = nestedFlower != NULL ? flower_getParentGroup(nestedFlower) : state->nodeGroups[childIdx];
                assert(group != NULL);
                End *end1 = convertCactusEdgeEndToEnd(cactusEdgeEnd, flower);
                End *end2 = convertCactusEdgeEndToEnd(linkedCactusEdgeEnd, flower);
                assert(end1 != NULL);
                assert(end2 != NULL);
                assert(end_getOrientation(end1));
                assert(end_getOrientation(end2));
                assert(!end_getSide(end1));
                assert(end_getSide(end2));
                assert(end_isBlockEnd(end1) || end_isAttached(end1));
                assert(end_isBlockEnd(end2) || end_isAttached(end2));
                if (end_getGroup(end1) == NULL) {
                    end_setGroup(end1, group);
                }
                assert(end_getGroup(end1) == group);
                if (end_getGroup(end2) == NULL) {
                    end_setGroup(end2, group);
                }
                assert(end_getGroup(end2) == group);
                link_construct(end1, end2, group, chain);

                if (nestedFlower == NULL) {
                    // Exact 2 unique IDs that makeTangles (1 inner Group + 1 inner Chain) consumed before flower_destruct.
                    (void)cactusDisk_getUniqueIDInterval(flower_getCactusDisk(flower), 2);
                } else {
                    stPinchEnd *pe1 = stCactusEdgeEnd_getObject(cactusEdgeEnd);
                    stPinchEnd *pe2 = stCactusEdgeEnd_getObject(linkedCactusEdgeEnd);

                    //Add ends to nested flower in ascending Name order
                    if (end_getName(end1) > end_getName(end2)) {
                        End *e = end1;
                        end1 = end2;
                        end2 = e;
                        stPinchEnd *pe = pe1;
                        pe1 = pe2;
                        pe2 = pe;
                    }
                    if (flower_getEnd(nestedFlower, end_getName(end1)) == NULL) {
                        End *d1 = stPinchEnd_getData(pe1);
                        End *orig1 = end_partOfBlock(d1) ? end_getPositiveOrientation(d1) : flower_getEnd(parentFlower, end_getName(end1));
                        assert(orig1 != NULL);
                        End *ec1 = end_copyConstructShell(end1, nestedFlower);
                        cafFinishState_addEndCopy(state, ec1, orig1, childIdx);
                    }
                    if (flower_getEnd(nestedFlower, end_getName(end2)) == NULL) {
                        End *d2 = stPinchEnd_getData(pe2);
                        End *orig2 = end_partOfBlock(d2) ? end_getPositiveOrientation(d2) : flower_getEnd(parentFlower, end_getName(end2));
                        assert(orig2 != NULL);
                        End *ec2 = end_copyConstructShell(end2, nestedFlower);
                        cafFinishState_addEndCopy(state, ec2, orig2, childIdx);
                    }

                    //Fill out stack
                    fillOutFlowers(cactusNode, nestedFlower, orientation, threadSet,
                                   parentFlower, deadEndComponent, state);
                }
            }

            cactusEdgeEnd = stCactusEdgeEnd_getOtherEdgeEnd(linkedCactusEdgeEnd);
        } while (!stCactusEdgeEnd_isChainEnd(cactusEdgeEnd));
    }
}

static void fillOutChains(stCactusNode *cactusNode, Flower *flower, int64_t flowerIdx, bool orientation,
                          stPinchThreadSet *threadSet, Flower *parentFlower,
                          stPinchComponent *deadEndComponent, CafFinishState *state, bool fillOutNestedFlowers) {
    stCactusNodeEdgeEndIt cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
    stCactusEdgeEnd *cactusEdgeEnd;
    while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt))) {
        if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)) { //We have some sort of chain
            End *end = convertCactusEdgeEndToEnd(cactusEdgeEnd, flower);
            stCactusEdgeEnd *linkedCactusEdgeEnd = stCactusEdgeEnd_getLink(cactusEdgeEnd), *startCactusEdgeEnd = NULL;
            assert(linkedCactusEdgeEnd != NULL);
            bool orientation2;
            if (end != NULL) {
#ifndef NDEBUG
                End *end2;
                if ((end2 = convertCactusEdgeEndToEnd(linkedCactusEdgeEnd, flower)) != NULL) {
                    assert(end_getSide(end) != end_getSide(end2));
                }
#endif
                startCactusEdgeEnd = end_getSide(end) ? cactusEdgeEnd : linkedCactusEdgeEnd;
                orientation2 = end_getSide(end);
            } else {
                end = convertCactusEdgeEndToEnd(linkedCactusEdgeEnd, flower);
                if (end != NULL) {
                    if (end_getSide(end)) {
                        startCactusEdgeEnd = linkedCactusEdgeEnd;
                    } else {
                        makeBlock(cactusEdgeEnd, flower, flowerIdx, state);
                        startCactusEdgeEnd = cactusEdgeEnd;
                    }
                    orientation2 = !end_getSide(end);
                } else {
                    if(orientation) {
                        makeBlock(cactusEdgeEnd, flower, flowerIdx, state);
                        startCactusEdgeEnd = cactusEdgeEnd;
                    }
                    else {
                        makeBlock(linkedCactusEdgeEnd, flower, flowerIdx, state);
                        startCactusEdgeEnd = linkedCactusEdgeEnd;
                    }
                    orientation2 = orientation;
                }
            }
            assert(startCactusEdgeEnd != NULL);
            fillOutChain(startCactusEdgeEnd, flower, flowerIdx, orientation2, threadSet, parentFlower,
                         deadEndComponent, state, fillOutNestedFlowers);
        }
    }
}

/*
 * Adds in groups for the tangles (groups not contained as a link in a chain) in the flower.
 */
static void makeTangles(stCactusNode *cactusNode, Flower *flower, stPinchComponent *deadEndComponent) {
    for (stPinchComponent *adjacencyComponent = stCactusNode_getObject(cactusNode); adjacencyComponent != NULL; adjacencyComponent = adjacencyComponent->next) {
        if (adjacencyComponent != deadEndComponent) {
            if (adjacencyComponent->length == 1) { //Deal with components for dead ends of free stubs
                End *end = convertPinchBlockEndToEnd(adjacencyComponent->ends[0], flower);
                assert(end != NULL);
                if (!end_getOrientation(end)) {
                    continue;
                }
            }
            Group *group = group_construct2(flower);
            for (int64_t j = 0; j < adjacencyComponent->length; j++) {
                End *end = convertPinchBlockEndToEnd(adjacencyComponent->ends[j], flower);
                assert(end != NULL);
                assert(end_getOrientation(end));
                assert(end_getGroup(end) == NULL);
                end_setGroup(end, group);
            }
        }
    }
    Flower_GroupIterator *groupIt = flower_getGroupIterator(flower);
    Group *group;
    while((group = flower_getNextGroup(groupIt)) != NULL) {
        group_constructChainForLink(group);
    }
    flower_destructGroupIterator(groupIt);
}

/*
 * Adds in the chains and completes the groups for the flower and its nested flowers, recursively.
 */
static void fillOutFlowers(stCactusNode *cactusNode, Flower *flower, bool orientation, stPinchThreadSet *threadSet,
                           Flower *parentFlower, stPinchComponent *deadEndComponent,
                           CafFinishState *state) {
    assert(flower_getAttachedStubEndNumber(flower) > 0);
    const int64_t flowerIdx = stCactusNode_getIndex(cactusNode);
    fillOutChains(cactusNode, flower, flowerIdx, orientation, threadSet, parentFlower, deadEndComponent,
                  state, 0);
    fillOutChains(cactusNode, flower, flowerIdx, orientation, threadSet, parentFlower, deadEndComponent,
                  state, 1); //This call is recursive
    makeTangles(cactusNode, flower, deadEndComponent);
    if(flower_isLeaf(flower) && flower_getBlockNumber(flower) == 0 && flower != parentFlower) { //We have a leaf with no blocks - it's effectively empty and can be removed.
        flower_destruct(flower, 1, 1); //This removes the flower completely from the database.
    }
    else {
        flower_setBuiltBlocks(flower, 1);
        state->flowerAlive[flowerIdx] = 1;
    }
}

//Main function

static int cmpCapPtrByName(const void *a, const void *b) {
    return cactusMisc_nameCompare(cap_getName(*(Cap * const *)a), cap_getName(*(Cap * const *)b));
}

static int cmpSeqPtrByName(const void *a, const void *b) {
    return cactusMisc_nameCompare(sequence_getName(*(Sequence * const *)a), sequence_getName(*(Sequence * const *)b));
}

#if defined(_OPENMP)
static inline int64_t capPtrMergePathSplit(Cap * const *A, int64_t nA,
                                           Cap * const *B, int64_t nB,
                                           int64_t k) {
    int64_t lo = (k > nB) ? (k - nB) : 0;
    int64_t hi = (k < nA) ? k : nA;
    while (lo < hi) {
        int64_t mid = lo + ((hi - lo) >> 1);
        if (cap_getName(A[mid]) <= cap_getName(B[k - mid - 1])) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static void parallelSortCapPtrs(Cap **arr, int64_t n, int maxThreads) {
    if (n <= 1) return;
    int64_t minPar = 16384;
    const char *htEnv = getenv("RC_CAF_HEAVY_THRESH");
    if (htEnv != NULL) {
        int64_t ht = atoll(htEnv);
        if (ht > 0 && ht < minPar) minPar = ht;
    }
    if (n < minPar || maxThreads <= 1) {
        qsort(arr, (size_t)n, sizeof(Cap *), cmpCapPtrByName);
        return;
    }
    int64_t minChunk = minPar < 4096 ? (minPar > 4 ? minPar / 4 : 1) : 4096;
    int64_t numChunks = 1;
    while (numChunks < (int64_t)maxThreads && (n / (numChunks * 2)) >= minChunk) {
        numChunks *= 2;
    }
    int64_t *bounds = st_malloc((size_t)(numChunks + 1) * sizeof(int64_t));
    for (int64_t c = 0; c <= numChunks; c++) {
        bounds[c] = (int64_t)((__int128)c * (__int128)n / (__int128)numChunks);
    }
    #pragma omp parallel for schedule(dynamic, 1)
    for (int64_t c = 0; c < numChunks; c++) {
        int64_t s = bounds[c], e = bounds[c + 1];
        if (e - s > 1) {
            qsort(&arr[s], (size_t)(e - s), sizeof(Cap *), cmpCapPtrByName);
        }
    }
    Cap **tmpBuf = st_malloc((size_t)n * sizeof(Cap *));
    Cap **src = arr;
    Cap **dst = tmpBuf;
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
            const int64_t nA = eA - sA, nB = eB - eA, tot = nA + nB;
            const int64_t k0 = (int64_t)((__int128)sl * (__int128)tot / (__int128)slicesPerPair);
            const int64_t k1 = (int64_t)((__int128)(sl + 1) * (__int128)tot / (__int128)slicesPerPair);
            if (k1 <= k0) continue;
            int64_t i = capPtrMergePathSplit(&src[sA], nA, &src[eA], nB, k0);
            const int64_t i1 = capPtrMergePathSplit(&src[sA], nA, &src[eA], nB, k1);
            int64_t j = k0 - i;
            const int64_t j1 = k1 - i1;
            int64_t out = sA + k0;
            while (i < i1 && j < j1) {
                if (cap_getName(src[sA + i]) <= cap_getName(src[eA + j])) {
                    dst[out++] = src[sA + i++];
                } else {
                    dst[out++] = src[eA + j++];
                }
            }
            if (i < i1) memcpy(&dst[out], &src[sA + i], (size_t)(i1 - i) * sizeof(Cap *));
            else if (j < j1) memcpy(&dst[out], &src[eA + j], (size_t)(j1 - j) * sizeof(Cap *));
        }
        Cap **sw = src; src = dst; dst = sw;
    }
    if (src != arr) {
        memcpy(arr, src, (size_t)n * sizeof(Cap *));
    }
    free(tmpBuf);
    free(bounds);
}

static void finalizeHeavyFlowerParallel(Flower *F,
                                        const CafPendingEndCopy *pEnds, const int64_t *ecOrder,
                                        int64_t ecStart, int64_t ecEnd,
                                        const CafPendingBlock *pBlocks, const int64_t *blkOrder,
                                        int64_t blkStart, int64_t blkEnd) {
    const int maxThreads = omp_in_parallel() ? 1 : omp_get_max_threads();
    Cap **ecCaps = NULL;
    int64_t ecCapCnt = 0, ecCapCap = 0;
    Sequence **ecSeqs = NULL;
    int64_t ecSeqCnt = 0, ecSeqCap = 0;
    for (int64_t k = ecStart; k < ecEnd; k++) {
        const CafPendingEndCopy *ec = &pEnds[ecOrder[k]];
        end_populateCopiedCapsDeferred(ec->dstEnd, ec->originEnd,
                                       &ecCaps, &ecCapCnt, &ecCapCap,
                                       &ecSeqs, &ecSeqCnt, &ecSeqCap);
    }

    const int64_t existCapCnt = flower_getCapNumber(F);
    const int64_t prefixCapCnt = existCapCnt + ecCapCnt;
    Cap **prefixCaps = NULL;
    if (prefixCapCnt > 0) {
        prefixCaps = st_malloc((size_t)prefixCapCnt * sizeof(Cap *));
        for (int64_t i = 0; i < existCapCnt; i++) {
            prefixCaps[i] = flower_getCapAt(F, i);
        }
        if (ecCapCnt > 0) {
            memcpy(&prefixCaps[existCapCnt], ecCaps, (size_t)ecCapCnt * sizeof(Cap *));
        }
        if (prefixCapCnt > 1) {
            parallelSortCapPtrs(prefixCaps, prefixCapCnt, maxThreads);
        }
    }
    free(ecCaps);

    const int64_t nBlk = blkEnd - blkStart;
    int64_t *segOff = st_malloc((size_t)(nBlk + 1) * sizeof(int64_t));
    #pragma omp parallel for schedule(static)
    for (int64_t b = 0; b < nBlk; b++) {
        segOff[b] = (int64_t)stPinchBlock_getDegree(pBlocks[blkOrder[blkStart + b]].pinchBlock);
    }
    int64_t totalSegs = 0;
    for (int64_t b = 0; b < nBlk; b++) {
        int64_t d = segOff[b];
        segOff[b] = totalSegs;
        totalSegs += d;
    }
    segOff[nBlk] = totalSegs;
    const int64_t totalBlkCaps = 2 * totalSegs;

    Cap **blkCaps = totalBlkCaps > 0 ? st_malloc((size_t)totalBlkCaps * sizeof(Cap *)) : NULL;
    Sequence ***thrSeqBuf = st_calloc((size_t)maxThreads, sizeof(Sequence **));
    int64_t *thrSeqCnt = st_calloc((size_t)maxThreads, sizeof(int64_t));
    int64_t *thrSeqCap = st_calloc((size_t)maxThreads, sizeof(int64_t));

    if (nBlk > 0) {
        #pragma omp parallel num_threads(maxThreads)
        {
            const int tid = omp_get_thread_num();
            Sequence **seqFilter = st_calloc(8192, sizeof(Sequence *));
            #pragma omp for schedule(static)
            for (int64_t b = 0; b < nBlk; b++) {
                const CafPendingBlock *pb = &pBlocks[blkOrder[blkStart + b]];
                const int64_t deg = segOff[b + 1] - segOff[b];
                if (deg > 0) {
                    block_writeCapsAscendingFilteredSeqs(pb->block, &blkCaps[2 * segOff[b]], deg,
                                                         seqFilter, &thrSeqBuf[tid], &thrSeqCnt[tid], &thrSeqCap[tid]);
                }
            }
            free(seqFilter);
        }
    }
    free(segOff);

    if (totalBlkCaps > 1) {
        int unordered = 0;
        #pragma omp parallel for schedule(static) reduction(|:unordered)
        for (int64_t i = 1; i < totalBlkCaps; i++) {
            if (cap_getName(blkCaps[i - 1]) > cap_getName(blkCaps[i])) {
                unordered = 1;
            }
        }
        if (unordered) {
            parallelSortCapPtrs(blkCaps, totalBlkCaps, maxThreads);
        }
    }

    const int64_t finalCapCnt = prefixCapCnt + totalBlkCaps;
    Cap **finalCaps = NULL;
    if (prefixCapCnt == 0) {
        finalCaps = blkCaps;
        blkCaps = NULL;
    } else if (totalBlkCaps == 0) {
        finalCaps = prefixCaps;
        prefixCaps = NULL;
    } else if (cap_getName(prefixCaps[prefixCapCnt - 1]) <= cap_getName(blkCaps[0])) {
        finalCaps = st_malloc((size_t)finalCapCnt * sizeof(Cap *));
        memcpy(finalCaps, prefixCaps, (size_t)prefixCapCnt * sizeof(Cap *));
        #pragma omp parallel for schedule(static)
        for (int64_t i = 0; i < totalBlkCaps; i++) {
            finalCaps[prefixCapCnt + i] = blkCaps[i];
        }
    } else {
        finalCaps = st_malloc((size_t)finalCapCnt * sizeof(Cap *));
        int64_t i = 0, j = 0, out = 0;
        while (i < prefixCapCnt && j < totalBlkCaps) {
            if (cap_getName(prefixCaps[i]) <= cap_getName(blkCaps[j])) {
                finalCaps[out++] = prefixCaps[i++];
            } else {
                finalCaps[out++] = blkCaps[j++];
            }
        }
        if (i < prefixCapCnt) memcpy(&finalCaps[out], &prefixCaps[i], (size_t)(prefixCapCnt - i) * sizeof(Cap *));
        if (j < totalBlkCaps) memcpy(&finalCaps[out], &blkCaps[j], (size_t)(totalBlkCaps - j) * sizeof(Cap *));
    }
    free(prefixCaps);
    free(blkCaps);

    const int64_t existSeqCnt = flower_getSequenceNumber(F);
    int64_t rawSeqTotal = existSeqCnt + ecSeqCnt;
    for (int t = 0; t < maxThreads; t++) rawSeqTotal += thrSeqCnt[t];
    Sequence **allSeqs = rawSeqTotal > 0 ? st_malloc((size_t)rawSeqTotal * sizeof(Sequence *)) : NULL;
    int64_t sPos = 0;
    if (existSeqCnt > 0) {
        Flower_SequenceIterator *sIt = flower_getSequenceIterator(F);
        Sequence *sq;
        while ((sq = flower_getNextSequence(sIt)) != NULL) {
            allSeqs[sPos++] = sq;
        }
        flower_destructSequenceIterator(sIt);
    }
    if (ecSeqCnt > 0) {
        memcpy(&allSeqs[sPos], ecSeqs, (size_t)ecSeqCnt * sizeof(Sequence *));
        sPos += ecSeqCnt;
    }
    free(ecSeqs);
    for (int t = 0; t < maxThreads; t++) {
        if (thrSeqCnt[t] > 0) {
            memcpy(&allSeqs[sPos], thrSeqBuf[t], (size_t)thrSeqCnt[t] * sizeof(Sequence *));
            sPos += thrSeqCnt[t];
        }
        free(thrSeqBuf[t]);
    }
    free(thrSeqBuf);
    free(thrSeqCnt);
    free(thrSeqCap);

    int64_t uniqSeqCnt = 0;
    if (sPos > 0) {
        qsort(allSeqs, (size_t)sPos, sizeof(Sequence *), cmpSeqPtrByName);
        uniqSeqCnt = 1;
        for (int64_t i = 1; i < sPos; i++) {
            if (sequence_getName(allSeqs[i]) != sequence_getName(allSeqs[uniqSeqCnt - 1])) {
                allSeqs[uniqSeqCnt++] = allSeqs[i];
            }
        }
    }

    flower_replaceCapsAndSequencesSorted(F,
                                         finalCapCnt > 0 ? finalCaps : NULL, finalCapCnt,
                                         uniqSeqCnt > 0 ? allSeqs : NULL, uniqSeqCnt);
    free(finalCaps);
    free(allSeqs);

    stCaf_addAdjacenciesParallel(F);
}
#endif

static void stCaf_convertCactusGraphToFlowers(stCactusGraph *cactusGraph, stPinchThreadSet *threadSet,
                                              stCactusNode *startCactusNode, Flower *parentFlower,
                                              stPinchComponent *deadEndComponent) {
    double t = stCaf_now();
    setPinchEndsToEnds(threadSet, parentFlower);

    const int64_t numNodes = stCactusGraph_getNodeNumber(cactusGraph);
    stCactusGraphNodeIt *nodeIt = stCactusGraphNodeIterator_construct(cactusGraph);
    stCactusNode *cn;
    int64_t idx = 0;
    while ((cn = stCactusGraphNodeIterator_getNext(nodeIt)) != NULL) {
        stCactusNode_setIndex(cn, idx++);
    }
    stCactusGraphNodeIterator_destruct(nodeIt);
    assert(idx == numNodes);

    Flower *stackNodeFlowers[64];
    Group *stackNodeGroups[64];
    uint8_t stackFlowerAlive[64];
    const bool useStackNodes = (numNodes <= 64);

    CafFinishState state;
    state.parentFlower = parentFlower;
    if (useStackNodes) {
        memset(stackNodeFlowers, 0, sizeof(stackNodeFlowers));
        memset(stackNodeGroups, 0, sizeof(stackNodeGroups));
        memset(stackFlowerAlive, 0, sizeof(stackFlowerAlive));
        state.nodeFlowers = stackNodeFlowers;
        state.nodeGroups = stackNodeGroups;
        state.flowerAlive = stackFlowerAlive;
    } else {
        state.nodeFlowers = st_calloc((size_t)numNodes, sizeof(Flower *));
        state.nodeGroups = st_calloc((size_t)numNodes, sizeof(Group *));
        state.flowerAlive = st_calloc((size_t)numNodes, sizeof(uint8_t));
    }
    state.numNodes = numNodes;
    state.blocks = NULL;
    state.numBlocks = 0;
    state.capBlocks = 0;
    state.endCopies = NULL;
    state.numEndCopies = 0;
    state.capEndCopies = 0;
    state.nodeFlowers[stCactusNode_getIndex(startCactusNode)] = parentFlower;

    double endsHashTime = stCaf_now() - t;
    t = stCaf_now();
    makeEmptyFlowers(startCactusNode, parentFlower, threadSet, deadEndComponent, &state, 1);
    double emptyFlowersTime = stCaf_now() - t;
    t = stCaf_now();
    fillOutFlowers(startCactusNode, parentFlower, 1, threadSet, parentFlower, deadEndComponent, &state);
    double skeletonTime = stCaf_now() - t;
    t = stCaf_now();

    // Parallel Pass A: Construct all Segments across all Blocks with pre-reserved deterministic Names
    const int64_t numBlocks = state.numBlocks;
    CafPendingBlock *pBlocks = state.blocks;
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 4096) if(numBlocks >= 1024 && !omp_in_parallel() && omp_get_max_threads() > 1)
#endif
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        const CafPendingBlock *pb = &pBlocks[bi];
        stPinchBlockIt segIt = stPinchBlock_getSegmentIterator(pb->pinchBlock);
        stPinchSegment *pinchSegment;
        Name segInst = pb->segBaseName;
        while ((pinchSegment = stPinchBlockIt_getNext(&segIt)) != NULL) {
            Cap *parentCap = stCaf_getThreadCap(pinchSegment, parentFlower);
            assert(parentCap != NULL);
            Sequence *parentSequence = cap_getSequence(parentCap);
            assert(parentSequence != NULL);
            Block *bTarget = (pb->pinchEndOrient ^ stPinchSegment_getBlockOrientation(pinchSegment))
                    ? block_getReverse(pb->block) : pb->block;
            segment_constructWithInstanceDeferred(bTarget, segInst, stPinchSegment_getStart(pinchSegment), 1, parentSequence);
            segInst += 3;
        }
    }
    double passATime = stCaf_now() - t;
    t = stCaf_now();

    // Build per-flower CSR over PendingBlocks and live PendingEndCopies
    int64_t stackBlkCounts[65], stackBlkCursor[65], stackEcCounts[65], stackEcCursor[65];
    int64_t *blkCounts = useStackNodes ? stackBlkCounts : st_calloc((size_t)(numNodes + 1), sizeof(int64_t));
    if (useStackNodes) memset(stackBlkCounts, 0, (size_t)(numNodes + 1) * sizeof(int64_t));
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        blkCounts[pBlocks[bi].flowerIdx + 1]++;
    }
    for (int64_t fi = 0; fi < numNodes; fi++) {
        blkCounts[fi + 1] += blkCounts[fi];
    }
    int64_t *blkCursor = useStackNodes ? stackBlkCursor : st_malloc((size_t)(numNodes + 1) * sizeof(int64_t));
    for (int64_t fi = 0; fi <= numNodes; fi++) blkCursor[fi] = blkCounts[fi];
    int64_t stackBlkOrder[64];
    const bool useStackBlkOrder = (numBlocks <= 64);
    int64_t *blkOrder = useStackBlkOrder ? stackBlkOrder : st_malloc((size_t)numBlocks * sizeof(int64_t));
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        blkOrder[blkCursor[pBlocks[bi].flowerIdx]++] = bi;
    }
    if (!useStackNodes) free(blkCursor);

    const int64_t numEndCopies = state.numEndCopies;
    CafPendingEndCopy *pEnds = state.endCopies;
    int64_t *ecCounts = useStackNodes ? stackEcCounts : st_calloc((size_t)(numNodes + 1), sizeof(int64_t));
    if (useStackNodes) memset(stackEcCounts, 0, (size_t)(numNodes + 1) * sizeof(int64_t));
    for (int64_t ei = 0; ei < numEndCopies; ei++) {
        int64_t fi = pEnds[ei].flowerIdx;
        if (state.flowerAlive[fi]) {
            ecCounts[fi + 1]++;
        }
    }
    for (int64_t fi = 0; fi < numNodes; fi++) {
        ecCounts[fi + 1] += ecCounts[fi];
    }
    int64_t *ecCursor = useStackNodes ? stackEcCursor : st_malloc((size_t)(numNodes + 1) * sizeof(int64_t));
    for (int64_t fi = 0; fi <= numNodes; fi++) ecCursor[fi] = ecCounts[fi];
    int64_t totalLiveEC = ecCounts[numNodes];
    int64_t stackEcOrder[64];
    const bool useStackEcOrder = (totalLiveEC <= 64);
    int64_t *ecOrder = useStackEcOrder ? stackEcOrder : st_malloc((size_t)totalLiveEC * sizeof(int64_t));
    for (int64_t ei = 0; ei < numEndCopies; ei++) {
        int64_t fi = pEnds[ei].flowerIdx;
        if (state.flowerAlive[fi]) {
            ecOrder[ecCursor[fi]++] = ei;
        }
    }
    if (!useStackNodes) free(ecCursor);

    // Parallel Pass B:
    // 1. Light flowers run concurrently across OpenMP threads.
    // 2. Heavy flowers (>= 4096 blocks + endCopies, e.g. parentFlower) run intra-flower parallel across all threads.
    const int maxThreads =
#if defined(_OPENMP)
        omp_in_parallel() ? 1 : omp_get_max_threads();
#else
        1;
#endif
    int64_t heavyThreshold = 4096;
    const char *htEnv = getenv("RC_CAF_HEAVY_THRESH");
    if (htEnv != NULL) {
        int64_t ht = atoll(htEnv);
        if (ht > 0) heavyThreshold = ht;
    }
    int64_t *heavyIdx = NULL;
    int64_t numHeavy = 0, capHeavy = 0;
    if (maxThreads > 1) {
        for (int64_t fi = 0; fi < numNodes; fi++) {
            if (!state.flowerAlive[fi]) continue;
            int64_t items = (ecCounts[fi + 1] - ecCounts[fi]) + (blkCounts[fi + 1] - blkCounts[fi]);
            if (items >= heavyThreshold) {
                if (numHeavy == capHeavy) {
                    capHeavy = capHeavy == 0 ? 16 : capHeavy * 2;
                    heavyIdx = st_realloc(heavyIdx, (size_t)capHeavy * sizeof(int64_t));
                }
                heavyIdx[numHeavy++] = fi;
            }
        }
    }

#if defined(_OPENMP)
    #pragma omp parallel if(numNodes >= 256 && maxThreads > 1)
#endif
    {
        Cap **capBuf = NULL;
        int64_t capCap = 0;
        Sequence **seqBuf = NULL;
        int64_t seqCap = 0;
        void *adjScratch = NULL;
        int64_t adjCap = 0;
#if defined(_OPENMP)
        #pragma omp for schedule(dynamic, 256)
#endif
        for (int64_t fi = 0; fi < numNodes; fi++) {
            if (!state.flowerAlive[fi]) continue;
            if (maxThreads > 1) {
                int64_t items = (ecCounts[fi + 1] - ecCounts[fi]) + (blkCounts[fi + 1] - blkCounts[fi]);
                if (items >= heavyThreshold) continue;
            }
            Flower *F = state.nodeFlowers[fi];
            assert(F != NULL);
            int64_t nCaps = 0, nSeqs = 0;
            for (int64_t k = ecCounts[fi]; k < ecCounts[fi + 1]; k++) {
                const CafPendingEndCopy *ec = &pEnds[ecOrder[k]];
                end_populateCopiedCapsDeferred(ec->dstEnd, ec->originEnd,
                                               &capBuf, &nCaps, &capCap,
                                               &seqBuf, &nSeqs, &seqCap);
            }
            for (int64_t k = blkCounts[fi]; k < blkCounts[fi + 1]; k++) {
                const CafPendingBlock *pb = &pBlocks[blkOrder[k]];
                block_appendCapsAndSequencesToBuffers(pb->block,
                                                      &capBuf, &nCaps, &capCap,
                                                      &seqBuf, &nSeqs, &seqCap);
            }
            flower_finalizeDeferredCapsAndSequences(F, capBuf, nCaps, seqBuf, nSeqs);
            stCaf_addAdjacenciesWithScratch(F, &adjScratch, &adjCap);
        }
        free(capBuf);
        free(seqBuf);
        free(adjScratch);
    }

#if defined(_OPENMP)
    for (int64_t hi = 0; hi < numHeavy; hi++) {
        const int64_t fi = heavyIdx[hi];
        finalizeHeavyFlowerParallel(state.nodeFlowers[fi],
                                    pEnds, ecOrder, ecCounts[fi], ecCounts[fi + 1],
                                    pBlocks, blkOrder, blkCounts[fi], blkCounts[fi + 1]);
    }
#endif
    free(heavyIdx);

    double passBTime = stCaf_now() - t;
    t = stCaf_now();

    if (!useStackNodes) {
        free(blkCounts);
        free(ecCounts);
        free(state.nodeFlowers);
        free(state.nodeGroups);
        free(state.flowerAlive);
    }
    if (!useStackBlkOrder) free(blkOrder);
    if (!useStackEcOrder) free(ecOrder);
    free(state.blocks);
    free(state.endCopies);
    double cleanupTime = stCaf_now() - t;
    if (getenv("RC_CONS_TIMING") != NULL && flower_getName(parentFlower) == 0) {
        st_logInfo("caf-timing: convert endsHash %.3fs emptyFlowers %.3fs skeleton %.3fs passA %.3fs passB %.3fs cleanup %.3fs\n",
                   endsHashTime, emptyFlowersTime, skeletonTime, passATime, passBTime, cleanupTime);
    } else {
        st_logDebug("caf-timing: convert endsHash %.3fs emptyFlowers %.3fs skeleton %.3fs passA %.3fs passB %.3fs cleanup %.3fs\n",
                    endsHashTime, emptyFlowersTime, skeletonTime, passATime, passBTime, cleanupTime);
    }
}

///////////////////////////////////////////////////////////////////////////
// Functions to ensure every segment has a block
///////////////////////////////////////////////////////////////////////////

void stCaf_makeDegreeOneBlocks(stPinchThreadSet *threadSet) {
    stPinchThreadSetSegmentIt segmentIt = stPinchThreadSet_getSegmentIt(threadSet);
    stPinchSegment *segment;
    while ((segment = stPinchThreadSetSegmentIt_getNext(&segmentIt)) != NULL) {
        if (stPinchSegment_getBlock(segment) == NULL) {
            stPinchBlock_construct2(segment);
        }
    }
}

///////////////////////////////////////////////////////////////////////////
// Functions for actually filling out cactus
///////////////////////////////////////////////////////////////////////////


void stCaf_finish(Flower *flower, stPinchThreadSet *threadSet, int64_t minLengthForChromosome,
                  double proportionOfUnalignedBasesForNewChromosome) {
    stCactusNode *startCactusNode;
    stPinchComponent *deadEndComponent;
    //The order the cactus graph's nodes and edges are made in, and so every name in the output, follows how the
    //blocks list their segments, which comes from the order the alignments were pinched in.  Sort them first, so that
    //the flowers come out the same whatever that order was
    stPinchThreadSet_sortBlockSegments(threadSet);
    double t = stCaf_now();
    stCactusGraph *cactusGraph = stCaf_getCactusGraphForThreadSet(flower, threadSet, &startCactusNode, &deadEndComponent, 1, minLengthForChromosome,
                                                                  proportionOfUnalignedBasesForNewChromosome, 0, INT64_MAX);
    double graphTime = stCaf_now() - t;
    stPinchThreadSet_dropAdjacencyCSR(threadSet);
    t = stCaf_now();

    //Convert cactus graph/pinch graph to API
    stCaf_convertCactusGraphToFlowers(cactusGraph, threadSet, startCactusNode, flower, deadEndComponent);
    double convertTime = stCaf_now() - t;
    t = stCaf_now();

    //Cleanup
    stCaf_destructCactusGraph(cactusGraph, threadSet);
    if (getenv("RC_CONS_TIMING") != NULL && flower_getName(flower) == 0) {
        st_logInfo("caf-timing: finish graph %.3fs convert %.3fs destruct %.3fs\n", graphTime, convertTime, stCaf_now() - t);
    } else {
        st_logDebug("caf-timing: finish graph %.3fs convert %.3fs destruct %.3fs\n", graphTime, convertTime, stCaf_now() - t);
    }
}
