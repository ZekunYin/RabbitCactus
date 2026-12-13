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

static stList *makeEmptyFlowers(stCactusNode *cactusNode, Flower *flower, stPinchThreadSet *threadSet,
                                CafFinishState *state, bool isRoot);

static void makeEmptyFlowers2(stCactusEdgeEnd *cactusEdgeEnd, Flower *flower, stPinchThreadSet *threadSet,
                              CafFinishState *state, stList *containedStubEnds) {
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

            //Make a nested flower
            Flower *nestedFlower = group_makeEmptyNestedFlower(group);

            int64_t childIdx = stCactusNode_getIndex(cactusNode);
            assert(state->nodeFlowers[childIdx] == NULL);
            state->nodeFlowers[childIdx] = nestedFlower;

            //Fill out stack
            stList *nestedStubEnds =
                    makeEmptyFlowers(cactusNode, nestedFlower, threadSet, state, 0);
            assert(nestedStubEnds != NULL);

            // Add all the stub ends in the nested flower
            stList_appendAll(containedStubEnds, nestedStubEnds);
            stList_destruct(nestedStubEnds);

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
                                CafFinishState *state, bool isRoot) {
    stList *containedStubEnds = stList_construct(); // The stub ends that are contained in this flower or nested
    // versions of it

    // Iterate through each incident chain
    stCactusNodeEdgeEndIt cactusEdgeEndIt = stCactusNode_getEdgeEndIt(cactusNode);
    stCactusEdgeEnd *cactusEdgeEnd;
    while ((cactusEdgeEnd = stCactusNodeEdgeEndIt_getNext(&cactusEdgeEndIt))) { // For each end
        // If is a chain end and in the right orientation
        if (stCactusEdgeEnd_isChainEnd(cactusEdgeEnd) && stCactusEdgeEnd_getLinkOrientation(cactusEdgeEnd)) {
            makeEmptyFlowers2(cactusEdgeEnd, flower, threadSet,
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
                int64_t childIdx = stCactusNode_getIndex(cactusNode);
                Flower *nestedFlower = state->nodeFlowers[childIdx];
                assert(nestedFlower != NULL);

                assert(cactusNode == stCactusEdgeEnd_getNode(linkedCactusEdgeEnd));
                Group *group = flower_getParentGroup(nestedFlower);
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

    CafFinishState state;
    state.parentFlower = parentFlower;
    state.nodeFlowers = st_calloc((size_t)(numNodes > 0 ? numNodes : 1), sizeof(Flower *));
    state.flowerAlive = st_calloc((size_t)(numNodes > 0 ? numNodes : 1), sizeof(uint8_t));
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
    makeEmptyFlowers(startCactusNode, parentFlower, threadSet, &state, 1);
    double emptyFlowersTime = stCaf_now() - t;
    t = stCaf_now();
    fillOutFlowers(startCactusNode, parentFlower, 1, threadSet, parentFlower, deadEndComponent, &state);
    double skeletonTime = stCaf_now() - t;
    t = stCaf_now();

    // Parallel Pass A: Construct all Segments across all Blocks with pre-reserved deterministic Names
    const int64_t numBlocks = state.numBlocks;
    CafPendingBlock *pBlocks = state.blocks;
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 4096) if(numBlocks >= 1024 && omp_get_max_threads() > 1)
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
    int64_t *blkCounts = st_calloc((size_t)(numNodes + 1), sizeof(int64_t));
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        blkCounts[pBlocks[bi].flowerIdx + 1]++;
    }
    for (int64_t fi = 0; fi < numNodes; fi++) {
        blkCounts[fi + 1] += blkCounts[fi];
    }
    int64_t *blkCursor = st_malloc((size_t)(numNodes + 1) * sizeof(int64_t));
    for (int64_t fi = 0; fi <= numNodes; fi++) blkCursor[fi] = blkCounts[fi];
    int64_t *blkOrder = st_malloc((size_t)(numBlocks > 0 ? numBlocks : 1) * sizeof(int64_t));
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        blkOrder[blkCursor[pBlocks[bi].flowerIdx]++] = bi;
    }
    free(blkCursor);

    const int64_t numEndCopies = state.numEndCopies;
    CafPendingEndCopy *pEnds = state.endCopies;
    int64_t *ecCounts = st_calloc((size_t)(numNodes + 1), sizeof(int64_t));
    for (int64_t ei = 0; ei < numEndCopies; ei++) {
        int64_t fi = pEnds[ei].flowerIdx;
        if (state.flowerAlive[fi]) {
            ecCounts[fi + 1]++;
        }
    }
    for (int64_t fi = 0; fi < numNodes; fi++) {
        ecCounts[fi + 1] += ecCounts[fi];
    }
    int64_t *ecCursor = st_malloc((size_t)(numNodes + 1) * sizeof(int64_t));
    for (int64_t fi = 0; fi <= numNodes; fi++) ecCursor[fi] = ecCounts[fi];
    int64_t totalLiveEC = ecCounts[numNodes];
    int64_t *ecOrder = st_malloc((size_t)(totalLiveEC > 0 ? totalLiveEC : 1) * sizeof(int64_t));
    for (int64_t ei = 0; ei < numEndCopies; ei++) {
        int64_t fi = pEnds[ei].flowerIdx;
        if (state.flowerAlive[fi]) {
            ecOrder[ecCursor[fi]++] = ei;
        }
    }
    free(ecCursor);

    // Parallel Pass B: Populate copied stub End Caps, sort Flower caps/sequences, and build Adjacencies per Flower
#if defined(_OPENMP)
    #pragma omp parallel if(numNodes >= 256 && omp_get_max_threads() > 1)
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
    double passBTime = stCaf_now() - t;
    t = stCaf_now();

    free(blkCounts);
    free(blkOrder);
    free(ecCounts);
    free(ecOrder);
    free(state.blocks);
    free(state.endCopies);
    free(state.nodeFlowers);
    free(state.flowerAlive);
    double cleanupTime = stCaf_now() - t;
    if (getenv("RC_CONS_TIMING") != NULL) {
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
    if (getenv("RC_CONS_TIMING") != NULL) {
        st_logInfo("caf-timing: finish graph %.3fs convert %.3fs destruct %.3fs\n", graphTime, convertTime, stCaf_now() - t);
    } else {
        st_logDebug("caf-timing: finish graph %.3fs convert %.3fs destruct %.3fs\n", graphTime, convertTime, stCaf_now() - t);
    }
}
