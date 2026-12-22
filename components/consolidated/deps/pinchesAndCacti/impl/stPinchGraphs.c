/*
 * stPinchGraphs.c
 *
 *  Created on: 11 Apr 2012
 *      Author: benedictpaten
 */

//Basic data structures
//

#include <stdlib.h>
#include <string.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "sonLib.h"
#include "stPinchGraphs.h"

#if defined(_OPENMP)
static inline bool stPinch_canParallel(void) {
    return !omp_in_parallel() && omp_get_max_threads() > 1;
}
static inline int stPinch_availThreads(void) {
    return omp_in_parallel() ? 1 : omp_get_max_threads();
}
#endif

/*
 * The per-end records (see stPinchBlockEnds below) are handed out from chunks of this many
 * records, so attaching costs one allocation per chunk rather than one per block, and
 * detaching is one free per chunk.
 */
#define ST_PINCH_END_CHUNK_SIZE 4096

typedef struct _stPinchBlockEnds stPinchBlockEnds;

struct _stPinchThreadSet {
    stList *threads;
    stHash *threadsHash;
    stPinchBlockEnds *endRecords; //flat contiguous array of endRecordsCount records, NULL when ends are not attached
    int64_t endRecordsCount;
    int64_t blockEpoch; //bumped whenever a block is made or a block's first segment changes, i.e. whenever
                        //the order the block iterator visits the blocks in may no longer be the records' order
    int64_t attachedEpoch; //the blockEpoch the records were made at
    uint64_t mutationEpoch; //bumped whenever any block or adjacency in the graph changes
    bool blocksSorted; //every live block's segments are sorted by (thread->name, start) with positive head
    int64_t *threadComponentParent; //union-find over thread indices, filled by the adjacency component search
    int64_t threadComponentParentLength;
    bool threadComponentsValid; //the parent array describes the current graph; cleared when a block changes
    stPinchAdjacencyComponents *adjacencyComponents; //the last flat components made, or NULL
    int64_t *csrOffsets; //cached CSR offsets [0 .. 2*csrRecordCount]
    uint32_t *csrTargets; //cached CSR targets (endId = (recIdx << 1) | orient, or ST_PINCH_CSR_NONE)
    int64_t csrRecordCount;
    uint64_t csrMutationEpoch;
    int64_t csrAttachedEpoch;
    bool suppressGlobalInvalidation; //set during parallel regions so workers don't race on threadSet metadata
    bool deferJoinBlockFree; //set during Pass 2 candidate replay so absorbed blocks aren't freed mid-scan
    stPinchBlock **deferredDeadBlocks;
    int64_t deferredDeadCount, deferredDeadCap;
};

#define ST_PINCH_COMPONENT_CHUNK_SIZE 65536

struct _stPinchAdjacencyComponents {
    stPinchEnd **ends; //every end of a view component, grouped by component
    int64_t numEnds, endsCapacity;
    stList *chunks; //arrays of ST_PINCH_COMPONENT_CHUNK_SIZE stPinchComponent
    int64_t numComponents;
};

static stPinchAdjacencyComponents *stPinchAdjacencyComponents_construct(int64_t endsCapacity) {
    stPinchAdjacencyComponents *components = st_malloc(sizeof(stPinchAdjacencyComponents));
    components->ends = st_malloc((endsCapacity > 0 ? endsCapacity : 1) * sizeof(stPinchEnd *));
    components->numEnds = 0;
    components->endsCapacity = endsCapacity;
    components->chunks = stList_construct3(0, free);
    components->numComponents = 0;
    return components;
}

static void stPinchAdjacencyComponents_destruct(stPinchAdjacencyComponents *components) {
    for (int64_t i = 0; i < components->numComponents; i++) {
        stPinchComponent *component = stPinchAdjacencyComponents_get(components, i);
        if (component->capacity >= 0) {
            free(component->ends);
        }
    }
    stList_destruct(components->chunks);
    free(components->ends);
    free(components);
}

int64_t stPinchAdjacencyComponents_getNumber(stPinchAdjacencyComponents *components) {
    return components->numComponents;
}

stPinchComponent *stPinchAdjacencyComponents_get(stPinchAdjacencyComponents *components, int64_t i) {
    assert(i >= 0 && i < components->numComponents);
    return &((stPinchComponent *) stList_get(components->chunks, i / ST_PINCH_COMPONENT_CHUNK_SIZE))[i % ST_PINCH_COMPONENT_CHUNK_SIZE];
}

static stPinchComponent *stPinchAdjacencyComponents_newComponent(stPinchAdjacencyComponents *components) {
    if (components->numComponents % ST_PINCH_COMPONENT_CHUNK_SIZE == 0) {
        stList_append(components->chunks, st_malloc(ST_PINCH_COMPONENT_CHUNK_SIZE * sizeof(stPinchComponent)));
    }
    stPinchComponent *component = stPinchAdjacencyComponents_get(components, components->numComponents++);
    component->length = 0;
    component->next = NULL;
    component->tail = NULL;
    return component;
}

stPinchComponent *stPinchAdjacencyComponents_addComponent(stPinchAdjacencyComponents *components) {
    stPinchComponent *component = stPinchAdjacencyComponents_newComponent(components);
    component->capacity = 16;
    component->ends = st_malloc(component->capacity * sizeof(stPinchEnd *));
    return component;
}

void stPinchComponent_append(stPinchComponent *component, stPinchEnd *end) {
    assert(component->capacity >= 0); //a view into the shared array cannot grow
    if (component->length == component->capacity) {
        component->capacity *= 2;
        component->ends = st_realloc(component->ends, component->capacity * sizeof(stPinchEnd *));
    }
    component->ends[component->length++] = end;
}

static void stPinchThreadSet_forgetCSR(stPinchThreadSet *threadSet) {
    free(threadSet->csrOffsets);
    free(threadSet->csrTargets);
    threadSet->csrOffsets = NULL;
    threadSet->csrTargets = NULL;
    threadSet->csrRecordCount = 0;
}

void stPinchThreadSet_dropAdjacencyCSR(stPinchThreadSet *threadSet) {
    stPinchThreadSet_forgetCSR(threadSet);
}

/*
 * Forget the flat components: called whenever the records they point into are about to go.
 */
static void stPinchThreadSet_forgetAdjacencyComponents(stPinchThreadSet *threadSet) {
    if (threadSet->adjacencyComponents != NULL) {
        stPinchAdjacencyComponents_destruct(threadSet->adjacencyComponents);
        threadSet->adjacencyComponents = NULL;
    }
}

/*
 * Segments of a thread are kept in a doubly-linked list ordered by start coordinate.
 * Random access by coordinate used to go through a per-thread AVL tree holding every
 * segment, which cost ~48 bytes of heap per segment (a 32 byte avl_node plus malloc
 * overhead) and dominated memory in segment-rich graphs.  It is replaced here by a
 * coarse index: one segment pointer per ST_PINCH_INDEX_BUCKET bases of thread, which
 * costs a fixed 8 bytes per bucket regardless of how many segments there are.
 *
 * Index invariant: if index[k] is not NULL then index[k]->start <= the first
 * coordinate of bucket k.  So a lookup can always start at index[k] (or at the
 * nearest non-NULL entry at or before k) and walk 3' to reach the target.  Entries
 * are filled in and tightened as lookups walk over them, so the walks stay short
 * without any index maintenance being needed on a split.
 */
//Buckets are sized so that each spans roughly this many segments.  Sizing them by how
//finely the thread is actually broken up, rather than by a fixed number of bases, is what
//keeps lookups cheap on a highly shattered graph: a fixed bucket that holds a handful of
//segments in a pangenome holds hundreds of them at high divergence.  It also means the
//index costs memory in proportion to segments rather than to thread length, so a long
//barely-pinched thread pays almost nothing.
#define ST_PINCH_INDEX_SEGMENTS_PER_BUCKET 4
//How far a lookup walks from the previous lookup's segment before giving up on it and
//using the index instead; a few times the bucket size, so a walk is never much worse than
//the index path it replaces.
#define ST_PINCH_LOOKUP_CURSOR_STEPS 16

struct _stPinchThread {
    int64_t name;
    int64_t start;
    int64_t length;
    stPinchSegment *firstSegment;
    stPinchSegment **index;
    int64_t indexLength;
    int64_t segmentCount;
    int64_t indexResizeAt; //resize once the thread has this many segments
    int32_t indexShift; //bucket k spans [start + (k << indexShift), start + ((k+1) << indexShift))
    bool indexStale; //set when a merge frees a segment the index may still point at
    stPinchSegment *terminatorSegment; //the sentinel after the last segment; never merged away, so its pSegment is always the last segment
    stPinchSegment *lastLookup; //the segment the last coordinate lookup returned, or NULL; cleared when a merge frees a segment of the thread
    stPinchThreadSet *threadSet; //the set the thread was added to
    void *userData; //owned by the caller, NULL until set (caf stores the thread's event here)
    int64_t threadIndex; //position in the thread set, so callers can keep per-thread arrays
};

/*
 * The block pointer and the block orientation share a word: blocks come from malloc so
 * they are at least 16 byte aligned, leaving the low bit free for the orientation.  This
 * keeps the segment at 48 bytes rather than 56, which matters because there is one segment
 * per alignment breakpoint per thread and they dominate memory in a large pinch graph.
 */
struct _stPinchSegment {
    stPinchThread *thread;
    int64_t start;
    stPinchSegment *pSegment;
    stPinchSegment *nSegment;
    uintptr_t blockAndOrientation;
    stPinchSegment *nBlockSegment;
};

//48 bytes is the next size class down from 64 in jemalloc, so letting the segment grow
//past it costs 16 bytes each.  fail the build rather than quietly hand that back
typedef char stPinchSegment_isSmall[(sizeof(struct _stPinchSegment) <= 48) ? 1 : -1];

#define stPinchSegment_block(segment) ((stPinchBlock *)((segment)->blockAndOrientation & ~(uintptr_t)1))
#define stPinchSegment_orientation(segment) ((bool)((segment)->blockAndOrientation & (uintptr_t)1))

static inline void stPinchSegment_setBlockAndOrientation(stPinchSegment *segment, stPinchBlock *block, bool orientation) {
    assert(((uintptr_t)block & (uintptr_t)1) == 0);
    segment->blockAndOrientation = (uintptr_t)block | (orientation ? (uintptr_t)1 : (uintptr_t)0);
}

/*
 * Per-end scratch attached to a block only while a caller (the cactus graph construction in caf)
 * needs to look things up by block end. It replaces hashes keyed by heap-allocated stPinchEnds:
 * the two canonical stPinchEnd objects for the block live here, so an end found by walking the
 * graph maps to its component or to the caller's data with two loads instead of a hash probe.
 */
typedef struct _stPinchBlockEnds {
    stPinchEnd ends[2]; //ends[o] is the canonical {block, o}; block is set to NULL when the block dies
    void *component[2]; //the adjacency component (an stList of ends), NULL until the end is visited
    void *data[2]; //owned by the caller: a cactus node, a chain end, a flower end, ...
} stPinchBlockEnds;

struct _stPinchBlock {
    uint32_t degree;
    uint16_t visited[2]; //the adjacency component search (epoch on the thread set) that last reached each end
    uint64_t numSupportingHomologies : 62;
    uint64_t flags : 2; // From least significant bit to highest: modified flag, filter flag
    int64_t length; //of every segment in the block; kept here so that chain scans need not read the segments
    stPinchSegment *headSegment;
    stPinchSegment *tailSegment;
    stPinchBlockEnds *ends; //NULL unless stPinchThreadSet_attachEnds is live and the block existed when it was called
};

//48 bytes is the jemalloc size class the block lands in; fail the build if it ever creeps past it
typedef char stPinchBlock_isSmall[(sizeof(struct _stPinchBlock) <= 48) ? 1 : -1];

/*
 * A block that dies while its record is attached leaves the record behind (the arena owns it);
 * marking the record lets a stale reference fail loudly rather than read freed memory.
 */
static inline void stPinchBlock_killEnds(stPinchBlock *block) {
    if (block->ends != NULL) {
        block->ends->ends[0].block = NULL;
        block->ends->ends[1].block = NULL;
        block->ends = NULL;
    }
}

//Blocks

static void connectBlockToSegment(stPinchSegment *segment, bool orientation, stPinchBlock *block, stPinchSegment *nBlockSegment) {
    if(block != NULL) { // This makes sure  the modified flag is set when the block is altered
        stPinchBlock_setModifiedFlag(block, true);
    }
    stPinchSegment_setBlockAndOrientation(segment, block, orientation);
    segment->nBlockSegment = nBlockSegment;
}

/*
 * A new block, or a block whose first segment changes, can change where the block iterator visits it
 * relative to the others, so any records attached before then may enumerate the blocks in another order.
 */
static inline void stPinchThreadSet_noteBlockOrderChange(stPinchSegment *segment) {
    stPinchThreadSet *ts = segment->thread->threadSet;
    if (!ts->suppressGlobalInvalidation) {
        ts->blockEpoch++;
        ts->mutationEpoch++;
        ts->blocksSorted = 0;
        ts->threadComponentsValid = 0;
    }
}

/*
 * A segment joining or leaving a block can merge or split the components of threads joined by blocks.
 */
static inline void stPinchThreadSet_noteThreadComponentChange(stPinchSegment *segment) {
    stPinchThreadSet *ts = segment->thread->threadSet;
    if (!ts->suppressGlobalInvalidation) {
        ts->mutationEpoch++;
        ts->threadComponentsValid = 0;
    }
}

stPinchBlock *stPinchBlock_construct3(stPinchSegment *segment, bool orientation) {
    stPinchBlock *block = st_calloc(1, sizeof(stPinchBlock)); // note, calloc will set flags and numSupportingHomologies to be 0
    stPinchThreadSet_noteBlockOrderChange(segment);
    block->headSegment = segment;
    block->tailSegment = segment;
    block->length = stPinchSegment_getLength(segment);
    connectBlockToSegment(segment, orientation, block, NULL); // this will set the modified flag
    block->degree = 1;
    return block;
}

stPinchBlock *stPinchBlock_construct2(stPinchSegment *segment) {
    return stPinchBlock_construct3(segment, 1);
}

stPinchBlock *stPinchBlock_construct(stPinchSegment *segment1, bool orientation1, stPinchSegment *segment2, bool orientation2) {
    assert(stPinchSegment_getLength(segment1) == stPinchSegment_getLength(segment2));
    stPinchBlock *block = st_calloc(1, sizeof(stPinchBlock)); // note, calloc will set flags and numSupportingHomologies to be 0
    stPinchThreadSet_noteBlockOrderChange(segment1);
    block->headSegment = segment1;
    block->tailSegment = segment2;
    block->length = stPinchSegment_getLength(segment1);
    connectBlockToSegment(segment1, orientation1, block, segment2);  // this will set the modified flag
    connectBlockToSegment(segment2, orientation2, block, NULL);
    block->degree = 2;
    block->numSupportingHomologies = 1;
    return block;
}

void stPinchBlock_destruct(stPinchBlock *block) {
    stPinchBlockIt blockIt = stPinchBlock_getSegmentIterator(block);
    stPinchSegment *segment = stPinchBlockIt_getNext(&blockIt);
    if (segment != NULL) {
        stPinchThreadSet_noteThreadComponentChange(segment);
    }
    while (segment != NULL) {
        stPinchSegment *nSegment = stPinchBlockIt_getNext(&blockIt);
        connectBlockToSegment(segment, 0, NULL, NULL);
        segment = nSegment;
    }
    stPinchBlock_killEnds(block);
    free(block);
}

// Same as stPinchBlock_pinch2, but doesn't increase the support value.
stPinchBlock *stPinchBlock_pinch2_noSupport(stPinchBlock *block, stPinchSegment *segment, bool orientation) {
    stPinchBlock *ret = stPinchBlock_pinch2(block, segment, orientation);
    ret->numSupportingHomologies--;
    return ret;
}

stPinchBlock *stPinchBlock_pinch(stPinchBlock *block1, stPinchBlock *block2, bool orientation) {
    if (block1 == block2) { // in this case we don't modify the block
        block1->numSupportingHomologies++;
        return block1; //Already joined
    }
    if (stPinchBlock_getDegree(block1) < stPinchBlock_getDegree(block2)) { //Avoid merging large blocks into small blocks
        return stPinchBlock_pinch(block2, block1, orientation);
    }
    assert(stPinchBlock_getLength(block1) == stPinchBlock_getLength(block2));
    stPinchBlockIt blockIt = stPinchBlock_getSegmentIterator(block2);
    stPinchSegment *segment = stPinchBlockIt_getNext(&blockIt);
    while (segment != NULL) {
        stPinchSegment *nSegment = stPinchBlockIt_getNext(&blockIt);
        bool segmentOrientation = stPinchSegment_getBlockOrientation(segment);
        // It's essential that we don't increase the support while
        // adding segments, since we will be doing that later on in
        // the function.
        stPinchBlock_pinch2_noSupport(block1, segment, (segmentOrientation && orientation) || (!segmentOrientation && !orientation));
        segment = nSegment;
    }
    block1->numSupportingHomologies += block2->numSupportingHomologies + 1;
    stPinchBlock_killEnds(block2);
    free(block2);
    return block1;
}

stPinchBlock *stPinchBlock_pinch2(stPinchBlock *block, stPinchSegment *segment, bool orientation) {
    assert(block->tailSegment != NULL);
    assert(block->tailSegment->nBlockSegment == NULL);
    stPinchThreadSet_noteThreadComponentChange(segment);
    if (!segment->thread->threadSet->suppressGlobalInvalidation) {
        segment->thread->threadSet->blocksSorted = 0;
    }
    assert(stPinchSegment_getLength(segment) == block->length);
    block->tailSegment->nBlockSegment = segment;
    connectBlockToSegment(segment, orientation, block, NULL); // sets the modified flag
    block->tailSegment = segment;
    block->degree++;
    block->numSupportingHomologies++;
    return block;
}

stPinchBlockIt stPinchBlock_getSegmentIterator(stPinchBlock *block) {
    stPinchBlockIt blockIt;
    blockIt.segment = block->headSegment;
    return blockIt;
}

stPinchSegment *stPinchBlockIt_getNext(stPinchBlockIt *blockIt) {
    stPinchSegment *segment = blockIt->segment;
    if (segment != NULL) {
        blockIt->segment = segment->nBlockSegment;
    }
    return segment;
}

uint64_t stPinchBlock_getDegree(stPinchBlock *block) {
    return block->degree;
}

stPinchSegment *stPinchBlock_getFirst(stPinchBlock *block) {
    assert(block->headSegment != NULL);
    return block->headSegment;
}

int64_t stPinchBlock_getLength(stPinchBlock *block) {
    assert(block->length == stPinchSegment_getLength(stPinchBlock_getFirst(block)));
    return block->length;
}

uint64_t stPinchBlock_getNumSupportingHomologies(stPinchBlock *block) {
    return block->numSupportingHomologies;
}

void stPinchBlock_setNumSupportingHomologies(stPinchBlock *block, uint64_t numSupportingHomologies) {
    assert(numSupportingHomologies < (UINT64_C(1) << 62));
    block->numSupportingHomologies = numSupportingHomologies;
}

/*
 * Sets a bit of a chosen flag
 */
static void setFlag(stPinchBlock* block, int64_t bit, bool flag) {
    block->flags &= ~(1UL << bit); // first clear the existing value
    if(flag) { // now set the new value
        block->flags |= 1UL << bit;
    }
}

/*
 * Gets a chosen flag
 */
static bool getFlag(stPinchBlock* block, int64_t bit) {
    return (block->flags >> bit) & 1;
}

bool stPinchBlock_getModifiedFlag(stPinchBlock* block) {
    return getFlag(block, 0);
}

void stPinchBlock_setModifiedFlag(stPinchBlock* block, bool flag) {
    setFlag(block, 0, flag);
}

bool stPinchBlock_getFilterFlag(stPinchBlock* block) {
    return getFlag(block, 1);
}

void stPinchBlock_setFilterFlag(stPinchBlock* block, bool flag) {
    setFlag(block, 1, flag);
}

void stPinchBlock_trim(stPinchBlock *block, int64_t blockEndTrim) {
    if (blockEndTrim <= 0) {
        return;
    }
    if (stPinchBlock_getLength(block) > 2 * blockEndTrim) {
        stPinchSegment *segment = stPinchBlock_getFirst(block);
        stPinchSegment_split(segment, stPinchSegment_getStart(segment) + blockEndTrim - 1);
        block = stPinchSegment_getBlock(segment);
        assert(block != NULL);
        stPinchBlock_destruct(block);
        segment = stPinchSegment_get3Prime(segment);
        assert(segment != NULL);
        assert(stPinchSegment_getBlock(segment) != NULL);
        stPinchSegment_split(segment, stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) - 1 - blockEndTrim);
        segment = stPinchSegment_get3Prime(segment);
        assert(segment != NULL);
        block = stPinchSegment_getBlock(segment);
        assert(block != NULL);
        stPinchBlock_destruct(block);
    } else { //Too short, so we just destroy it
        stPinchBlock_destruct(block);
    }
}

//Segments

int64_t stPinchSegment_getStart(stPinchSegment *segment) {
    return segment->start;
}

int64_t stPinchSegment_getLength(stPinchSegment *segment) {
    assert(segment->nSegment != NULL);
    return segment->nSegment->start - segment->start;
}

stPinchBlock *stPinchSegment_getBlock(stPinchSegment *segment) {
    return stPinchSegment_block(segment);
}

bool stPinchSegment_getBlockOrientation(stPinchSegment *segment) {
    return stPinchSegment_orientation(segment);
}

void stPinchSegment_setBlockOrientation(stPinchSegment *segment, bool orientation) {
    stPinchThreadSet *ts = segment->thread->threadSet;
    if (!ts->suppressGlobalInvalidation) {
        ts->mutationEpoch++;
        ts->blocksSorted = 0;
    }
    stPinchSegment_setBlockAndOrientation(segment, stPinchSegment_block(segment), orientation);
}

stPinchSegment *stPinchSegment_get5Prime(stPinchSegment *segment) {
    return segment->pSegment;
}

stPinchSegment *stPinchSegment_get3Prime(stPinchSegment *segment) {
    return segment->nSegment->nSegment != NULL ? segment->nSegment : NULL;
}

int64_t stPinchSegment_getName(stPinchSegment *segment) {
    return stPinchThread_getName(segment->thread);
}

stPinchThread *stPinchSegment_getThread(stPinchSegment *segment) {
    return segment->thread;
}

//Private segment functions

void stPinchSegment_destruct(stPinchSegment *segment) {
    if (stPinchSegment_getBlock(segment) != NULL) {
        stPinchBlock_destruct(stPinchSegment_getBlock(segment));
    }
    free(segment);
}

/*
 * Rebuild the index at a bucket size suited to how many segments the thread now has.
 * Called whenever the segment count doubles, so the work is geometric and amortizes to
 * O(1) per split.  Entries are left empty; lookups fill them back in as they walk.
 */
static void stPinchThread_indexResize(stPinchThread *thread) {
    int64_t targetBuckets = thread->segmentCount / ST_PINCH_INDEX_SEGMENTS_PER_BUCKET + 1;
    int32_t shift = 0;
    while (shift < 62 && (thread->length >> shift) > targetBuckets) {
        shift++;
    }
    free(thread->index);
    thread->indexShift = shift;
    thread->indexLength = (thread->length >> shift) + 1;
    thread->index = st_calloc(thread->indexLength, sizeof(stPinchSegment *));
    thread->indexStale = 0;
    thread->indexResizeAt = thread->segmentCount * 2;
}

/*
 * Point the one index bucket that starts at or after the new segment at it, if that
 * is tighter than what is already there.  Only a single bucket is touched, so a split
 * stays O(1); the rest of the index is brought up to date lazily by later lookups.
 */
static void stPinchThread_indexTighten(stPinchThread *thread, stPinchSegment *segment) {
    if (thread->indexStale) {
        //A merge has freed segments this index still points at, and only a lookup or a resize
        //clears them out, so reading a bucket here would dereference freed memory.  The index
        //is a hint, so skipping the tighten costs nothing: the next lookup rebuilds it.
        //Splits reach threads that have had no lookup since the merge, because
        //stPinchSegment_split splits every segment in the block and a block spans threads,
        //and because callers split segments they hold rather than look up (stCaf_ensureEndsAreDistinct).
        return;
    }
    int64_t offset = segment->start - thread->start;
    //round the offset up to a bucket boundary without risking overflow on huge threads
    int64_t bucket = (offset >> thread->indexShift) + ((offset & ((INT64_C(1) << thread->indexShift) - 1)) != 0);
    if (bucket < thread->indexLength) {
        stPinchSegment *cur = thread->index[bucket];
        if (cur == NULL || cur->start < segment->start) {
            thread->index[bucket] = segment;
        }
    }
}

/*
 * Called when a merge is about to free a segment.  The index may point at it from
 * buckets we cannot cheaply enumerate, so the whole index is dropped and rebuilt by
 * subsequent lookups.  Merging is done in bulk passes (stPinchThreadSet_joinTrivialBoundaries),
 * so in practice this costs one memset per thread rather than one per merge.  The lookup
 * cursor may be the segment too.  It is dropped here, not at the next lookup, because a split
 * made without a lookup on this thread (see stPinchThread_indexTighten) can resize the index,
 * and so clear the stale flag, before then.
 */
static void stPinchThread_indexInvalidate(stPinchThread *thread) {
    thread->segmentCount--;
    thread->indexStale = 1;
    thread->lastLookup = NULL;
}

int stPinchSegment_compareBySequencePosition(const stPinchSegment *segment1, const stPinchSegment *segment2) {
    return segment1->start < segment2->start ? -1 : (segment1->start > segment2->start ? 1 : 0);
}

int stPinchSegment_compare(const stPinchSegment *segment1, const stPinchSegment *segment2) {
    if(segment1->thread->name != segment2->thread->name) {
        return segment1->thread->name > segment2->thread->name ? 1 : -1;
    }
    return stPinchSegment_compareBySequencePosition(segment1, segment2);
}

static stPinchSegment *stPinchSegment_construct(int64_t start, stPinchThread *thread) {
    stPinchSegment *segment = st_calloc(1, sizeof(stPinchSegment));
    segment->start = start;
    segment->thread = thread;
    return segment;
}

static stPinchSegment *stPinchSegment_splitP(stPinchSegment *segment, int64_t leftBlockLength) {
    stPinchSegment *nSegment = segment->nSegment;
    assert(nSegment != NULL);
    stPinchSegment *rightSegment = stPinchSegment_construct(stPinchSegment_getStart(segment) + leftBlockLength, segment->thread);
    segment->nSegment = rightSegment;
    rightSegment->pSegment = segment;
    rightSegment->nSegment = nSegment;
    nSegment->pSegment = rightSegment;
    stPinchThread *thread = segment->thread;
    thread->segmentCount++;
    if (thread->segmentCount >= thread->indexResizeAt) {
        stPinchThread_indexResize(thread);
    } else {
        stPinchThread_indexTighten(thread, rightSegment);
    }
    return rightSegment;
}

void stPinchSegment_split(stPinchSegment *segment, int64_t leftSideOfSplitPoint) {
    if (leftSideOfSplitPoint == stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) - 1) { //There is already a break
        return;
    }
    int64_t leftSegmentLength = leftSideOfSplitPoint - stPinchSegment_getStart(segment) + 1;
    assert(leftSegmentLength > 0);
    stPinchBlock *block;
    if ((block = stPinchSegment_getBlock(segment)) != NULL) {
        int64_t rightSegmentLength = stPinchBlock_getLength(block) - leftSegmentLength;
        assert(rightSegmentLength > 0);
        if (!stPinchSegment_getBlockOrientation(segment)) {
            int64_t i = rightSegmentLength;
            rightSegmentLength = leftSegmentLength;
            leftSegmentLength = i;
        }
        stPinchBlockIt blockIt = stPinchBlock_getSegmentIterator(block);
        segment = stPinchBlockIt_getNext(&blockIt);
        assert(segment != NULL);
        stPinchSegment *pSegment = NULL;
        stPinchBlock *block2;
        if (stPinchSegment_getBlockOrientation(segment)) {
            stPinchSegment *segment2 = stPinchSegment_splitP(segment, leftSegmentLength);
            block2 = stPinchBlock_construct2(segment2);
            pSegment = segment;
        } else {
            stPinchSegment *segment2 = stPinchSegment_splitP(segment, rightSegmentLength);
            block->headSegment = segment2;
            connectBlockToSegment(segment2, 0, block, segment->nBlockSegment);
            if (segment2->nBlockSegment == NULL) {
                block->tailSegment = segment2;
            }
            block2 = stPinchBlock_construct2(segment);
            stPinchSegment_setBlockOrientation(segment, 0); //This gets sets positive by default.
            pSegment = segment2;
        }
        while ((segment = stPinchBlockIt_getNext(&blockIt)) != NULL) {
            if (stPinchSegment_getBlockOrientation(segment)) {
                stPinchSegment *segment2 = stPinchSegment_splitP(segment, leftSegmentLength);
                stPinchBlock_pinch2_noSupport(block2, segment2, 1);
                pSegment = segment;
            } else {
                stPinchSegment *segment2 = stPinchSegment_splitP(segment, rightSegmentLength);
                pSegment->nBlockSegment = segment2;
                connectBlockToSegment(segment2, 0, block, segment->nBlockSegment);
                if (segment2->nBlockSegment == NULL) {
                    block->tailSegment = segment2;
                }
                stPinchBlock_pinch2_noSupport(block2, segment, 0);
                pSegment = segment2;
            }
            block2->numSupportingHomologies = block->numSupportingHomologies;
        }
        block->length = stPinchSegment_getLength(block->headSegment);
        block2->length = stPinchSegment_getLength(block2->headSegment);
    } else {
        stPinchSegment_splitP(segment, leftSegmentLength);
    }
}

void stPinchSegment_putSegmentFirstInBlock(stPinchSegment *segment) {
    stPinchBlock *block = stPinchSegment_block(segment);
    if(block != NULL) {
        if(block->headSegment != segment) {
            stPinchThreadSet_noteBlockOrderChange(segment);
            stPinchSegment *pBlockSegment = block->headSegment;
            while(pBlockSegment->nBlockSegment != segment) {
                pBlockSegment = pBlockSegment->nBlockSegment;
                assert(pBlockSegment != NULL);
            }
            pBlockSegment->nBlockSegment = segment->nBlockSegment;
            if(segment->nBlockSegment == NULL) {
                assert(block->tailSegment == segment);
                block->tailSegment = pBlockSegment;
            }
            segment->nBlockSegment = block->headSegment;
            block->headSegment = segment;
        }
    }
}

//Thread

int64_t stPinchThread_getName(stPinchThread *thread) {
    return thread->name;
}

int64_t stPinchThread_getStart(stPinchThread *thread) {
    return thread->start;
}

int64_t stPinchThread_getLength(stPinchThread *thread) {
    return thread->length;
}

stPinchSegment *stPinchThread_getSegment(stPinchThread *thread, int64_t coordinate) {
    int64_t offset = coordinate - thread->start;
    if (offset < 0 || offset >= thread->length) {
        return NULL;
    }
    if (thread->indexStale) {
        memset(thread->index, 0, sizeof(stPinchSegment *) * thread->indexLength);
        thread->indexStale = 0;
    }
    //Lookups come in runs along a thread (the pinches of one alignment are consecutive on both
    //of its threads), so the segment found last time is usually within a few segments of the
    //target; a short walk from it in either direction is then cheaper than going through the
    //index, which starts at a bucket boundary and has to be scanned back to a filled entry.
    //Splits never free a segment and every merge clears the cursor (stPinchThread_indexInvalidate),
    //so the cursor is always live here.
    stPinchSegment *cursor = thread->lastLookup;
    if (cursor != NULL) {
        int64_t steps = 0;
        if (cursor->start <= coordinate) {
            //the terminator starts past every coordinate accepted above, so it is never stepped onto
            while (cursor->nSegment->start <= coordinate) {
                cursor = cursor->nSegment;
                if (++steps > ST_PINCH_LOOKUP_CURSOR_STEPS) {
                    cursor = NULL;
                    break;
                }
            }
        } else {
            do {
                cursor = cursor->pSegment;
                if (cursor == NULL || ++steps > ST_PINCH_LOOKUP_CURSOR_STEPS) {
                    cursor = NULL;
                    break;
                }
            } while (cursor->start > coordinate);
        }
        if (cursor != NULL) {
            assert(cursor->start <= coordinate && cursor->nSegment->start > coordinate);
            thread->lastLookup = cursor;
            return cursor;
        }
    }
    int64_t target = offset >> thread->indexShift;
    assert(target < thread->indexLength);
    //back up to the nearest bucket we have an entry for; every bucket we walk over
    //below gets filled in, so this scan is short except on the very first lookups
    int64_t bucket = target;
    while (bucket > 0 && thread->index[bucket] == NULL) {
        bucket--;
    }
    stPinchSegment *segment = thread->index[bucket];
    if (segment == NULL) {
        segment = thread->firstSegment;
    }
    assert(segment->start <= thread->start + (bucket << thread->indexShift));
    while (1) {
        //the terminator segment starts at thread->start + thread->length, so it always
        //compares greater than a coordinate we accepted above and is never stepped onto
        int64_t end = segment->nSegment->start;
        while (bucket <= target && thread->start + (bucket << thread->indexShift) < end) {
            thread->index[bucket] = segment;
            bucket++;
        }
        if (end > coordinate) {
            break;
        }
        segment = segment->nSegment;
    }
    assert(segment->start <= coordinate);
    thread->lastLookup = segment;
    return segment;
}

stPinchSegment *stPinchThread_getFirst(stPinchThread *thread) {
    return thread->firstSegment;
}

stPinchSegment *stPinchThread_getLast(stPinchThread *thread) {
    //Reading the terminator is O(1); going through the coordinate index would walk the whole
    //thread whenever the index is stale, which it is after every joinTrivialBoundaries
    assert(thread->terminatorSegment->pSegment != NULL);
    return thread->terminatorSegment->pSegment;
}

void *stPinchThread_getUserData(stPinchThread *thread) {
    return thread->userData;
}

int64_t stPinchThread_getIndex(stPinchThread *thread) {
    return thread->threadIndex;
}

void stPinchThread_setUserData(stPinchThread *thread, void *userData) {
    thread->userData = userData;
}

void stPinchThread_split(stPinchThread *thread, int64_t leftSideOfSplitPoint) {
    stPinchSegment *segment = stPinchThread_getSegment(thread, leftSideOfSplitPoint);
    if (segment == NULL) {
        return;
    }
    stPinchSegment_split(segment, leftSideOfSplitPoint);
}

/*
 * Absorbs the block-less segments that follow the given block-less segment into it, and returns
 * the number absorbed.
 */
static int64_t stPinchSegment_absorbFollowingBlocklessSegments(stPinchSegment *segment) {
    assert(stPinchSegment_block(segment) == NULL);
    int64_t merges = 0;
    while (1) {
        stPinchSegment *nSegment = stPinchSegment_get3Prime(segment);
        if (nSegment != NULL) {
            stPinchBlock *nBlock = stPinchSegment_getBlock(nSegment);
            if (nBlock == NULL) {
                //Trivial join
                segment->nSegment = nSegment->nSegment;
                assert(nSegment->nSegment != NULL);
                nSegment->nSegment->pSegment = segment;
                stPinchThread_indexInvalidate(segment->thread);
                stPinchSegment_destruct(nSegment);
                merges++;
                continue;
            }
        }
        break;
    }
    return merges;
}

int64_t stPinchThread_joinTrivialBoundaries(stPinchThread *thread) {
    int64_t merges = 0;
    stPinchSegment *segment = stPinchThread_getFirst(thread);
    do {
        if (stPinchSegment_getBlock(segment) == NULL) {
            merges += stPinchSegment_absorbFollowingBlocklessSegments(segment);
        }
    } while ((segment = stPinchSegment_get3Prime(segment)) != NULL);
    return merges;
}

stPinchSegment *stPinchSegment_joinTrivialBoundaries(stPinchSegment *segment) {
    assert(stPinchSegment_block(segment) == NULL);
    //The run merges into its leftmost segment, as the per-thread pass would leave it
    while (segment->pSegment != NULL && stPinchSegment_block(segment->pSegment) == NULL) {
        segment = segment->pSegment;
    }
    stPinchSegment_absorbFollowingBlocklessSegments(segment);
    return segment;
}

int64_t stPinchThread_getSegmentCount(stPinchThread *thread) {
    return thread->segmentCount;
}

stPinchSegment *stPinchThread_pinchP(stPinchSegment *segment1, int64_t start) {
    assert(segment1 != NULL);
    if (stPinchSegment_getStart(segment1) != start) {
        stPinchSegment_split(segment1, start - 1);
        segment1 = stPinchSegment_get3Prime(segment1);
    }
    return segment1;
}

stPinchSegment *stPinchThread_pinchTrimPositive(stPinchSegment *segment, int64_t length) {
    assert(length > 0);
    if (stPinchSegment_getLength(segment) <= length) {
        return segment;
    }
    stPinchSegment_split(segment, stPinchSegment_getStart(segment) + length - 1);
    return segment;
}

void stPinchThread_pinchPositiveP(stPinchSegment *segment1, stPinchSegment *segment2, int64_t start1, int64_t start2, int64_t length) {
    while (length > 0) {
        if (segment1 == segment2) {
            return; //This is a trivial alignment
        }
        do {
            int64_t i = stPinchSegment_getLength(segment1);
            segment2 = stPinchThread_pinchTrimPositive(segment2, length > i ? i : length);
            i = stPinchSegment_getLength(segment2);
            stPinchThread_pinchTrimPositive(segment1, length > i ? i : length);
        } while (stPinchSegment_getLength(segment1) != stPinchSegment_getLength(segment2));
        stPinchBlock *block1, *block2;
        if ((block1 = stPinchSegment_getBlock(segment1)) == NULL) {
            block1 = stPinchBlock_construct2(segment1);
        }
        if ((block2 = stPinchSegment_getBlock(segment2)) == NULL) {
            block2 = stPinchBlock_construct2(segment2);
        }
        bool bO1 = stPinchSegment_getBlockOrientation(segment1);
        bool bO2 = stPinchSegment_getBlockOrientation(segment2);
        bool alignmentOrientation = bO1 == bO2;
        if (block1 == block2) {
            if (stPinchSegment_getLength(segment1) > 1 && !alignmentOrientation) {
                segment2 = stPinchThread_pinchTrimPositive(segment2, stPinchSegment_getLength(segment2) / 2);
                continue;
            }
        }
        block1 = stPinchBlock_pinch(block1, block2, alignmentOrientation);
        length -= stPinchSegment_getLength(segment1);
        segment1 = stPinchSegment_get3Prime(segment1);
        segment2 = stPinchSegment_get3Prime(segment2);
    }
}

void stPinchThread_pinchPositive(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2, int64_t length) {
    stPinchSegment *segment1 = stPinchThread_pinchP(stPinchThread_getSegment(thread1, start1), start1);
    stPinchSegment *segment2 = stPinchThread_pinchP(stPinchThread_getSegment(thread2, start2), start2);
    stPinchThread_pinchPositiveP(segment1, segment2, start1, start2, length);
}

void stPinchThread_pinchPositive2(stPinchSegment *segment1, stPinchThread *thread2, int64_t start1, int64_t start2, int64_t length) {
    segment1 = stPinchThread_pinchP(segment1, start1);
    stPinchSegment *segment2 = stPinchThread_pinchP(stPinchThread_getSegment(thread2, start2), start2);
    stPinchThread_pinchPositiveP(segment1, segment2, start1, start2, length);
}

stPinchSegment *stPinchThread_pinchTrimNegative(stPinchSegment *segment, int64_t length) {
    assert(length > 0);
    if (stPinchSegment_getLength(segment) <= length) {
        return segment;
    }
    stPinchSegment_split(segment, stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) - 1 - length);
    return stPinchSegment_get3Prime(segment);
}

void stPinchThread_pinchNegativeP(stPinchSegment *segment1, stPinchSegment *segment2, int64_t start1, int64_t start2, int64_t length) {
    while (length > 0) {
        if (segment1 == segment2) {
            if (stPinchSegment_getLength(segment1) > 1) { //Split the block in two
                segment2 = stPinchThread_pinchTrimNegative(segment2, stPinchSegment_getLength(segment1) / 2);
            }
        }
        do {
            int64_t i = stPinchSegment_getLength(segment1);
            segment2 = stPinchThread_pinchTrimNegative(segment2, length > i ? i : length);
            i = stPinchSegment_getLength(segment2);
            stPinchThread_pinchTrimPositive(segment1, length > i ? i : length);
        } while (stPinchSegment_getLength(segment1) != stPinchSegment_getLength(segment2));
        stPinchBlock *block1, *block2;
        if ((block1 = stPinchSegment_getBlock(segment1)) == NULL) {
            block1 = stPinchBlock_construct2(segment1);
        }
        if ((block2 = stPinchSegment_getBlock(segment2)) == NULL) {
            block2 = stPinchBlock_construct2(segment2);
        }
        bool bO1 = stPinchSegment_getBlockOrientation(segment1);
        bool bO2 = stPinchSegment_getBlockOrientation(segment2);
        bool alignmentOrientation = bO1 != bO2;
        if (block1 == block2) {
            if (stPinchSegment_getLength(segment1) > 1 && !alignmentOrientation) {
                segment2 = stPinchThread_pinchTrimNegative(segment2, stPinchSegment_getLength(segment2) / 2);
                continue;
            }
        }
        block1 = stPinchBlock_pinch(block1, block2, alignmentOrientation);
        length -= stPinchSegment_getLength(segment1);
        segment1 = stPinchSegment_get3Prime(segment1);
        segment2 = stPinchSegment_get5Prime(segment2);
    }
}

void stPinchThread_pinchNegative(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2, int64_t length) {
    stPinchSegment *segment1 = stPinchThread_pinchP(stPinchThread_getSegment(thread1, start1), start1);
    stPinchSegment *segment2 = stPinchThread_getSegment(thread2, start2 + length - 1);
    stPinchSegment_split(segment2, start2 + length - 1);
    stPinchThread_pinchNegativeP(segment1, segment2, start1, start2, length);
}

void stPinchThread_pinchNegative2(stPinchSegment *segment1, stPinchThread *thread2, int64_t start1, int64_t start2, int64_t length) {
    segment1 = stPinchThread_pinchP(segment1, start1);
    stPinchSegment *segment2 = stPinchThread_getSegment(thread2, start2 + length - 1);
    stPinchSegment_split(segment2, start2 + length - 1);
    stPinchThread_pinchNegativeP(segment1, segment2, start1, start2, length);
}

void stPinchThread_pinch(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2, int64_t length, bool strand2) {
    assert(length >= 0);
    if (length == 0) {
        return;
    }
    assert(stPinchThread_getStart(thread1) <= start1);
    assert(stPinchThread_getStart(thread1) + stPinchThread_getLength(thread1) >= start1 + length);
    assert(stPinchThread_getStart(thread2) <= start2);
    assert(stPinchThread_getStart(thread2) + stPinchThread_getLength(thread2) >= start2 + length);
    if(strand2) {
        stPinchThread_pinchPositive(thread1, thread2, start1, start2, length);
    }
    else {
        stPinchThread_pinchNegative(thread1, thread2, start1, start2, length);
    }
}


//Private functions

static stPinchThread *stPinchThread_construct(int64_t name, int64_t start, int64_t length) {
    stPinchThread *thread = st_malloc(sizeof(stPinchThread));
    thread->name = name;
    thread->start = start;
    thread->length = length;
    thread->index = NULL;
    thread->segmentCount = 1;
    stPinchThread_indexResize(thread);
    stPinchSegment *segment = stPinchSegment_construct(start, thread);
    stPinchSegment *terminatorSegment = stPinchSegment_construct(start + length, thread);
    segment->nSegment = terminatorSegment;
    terminatorSegment->pSegment = segment;
    thread->firstSegment = segment;
    thread->terminatorSegment = terminatorSegment;
    thread->lastLookup = NULL;
    thread->userData = NULL;
    return thread;
}

static void stPinchThread_destruct(stPinchThread *thread) {
    stPinchSegment *segment = thread->firstSegment;
    while (segment != NULL) {
        stPinchSegment *nSegment = segment->nSegment;
        stPinchSegment_destruct(segment); //also tears down the segment's block, if any
        segment = nSegment;
    }
    free(thread->index);
    free(thread);
}

static uint64_t stPinchThread_hashKey(const stPinchThread *thread) {
    return thread->name;
}

static int stPinchThread_equals(const stPinchThread *thread1, const stPinchThread *thread2) {
    return thread1->name == thread2->name;
}

//Thread set

stPinchThreadSet *stPinchThreadSet_construct() {
    stPinchThreadSet *threadSet = st_calloc(1, sizeof(stPinchThreadSet));
    threadSet->threads = stList_construct3(0, (void(*)(void *)) stPinchThread_destruct);
    threadSet->threadsHash = stHash_construct3((uint64_t(*)(const void *)) stPinchThread_hashKey,
            (int(*)(const void *, const void *)) stPinchThread_equals, NULL, NULL);
    return threadSet;
}

void stPinchThreadSet_destruct(stPinchThreadSet *threadSet) {
    stPinchThreadSet_forgetAdjacencyComponents(threadSet);
    stPinchThreadSet_forgetCSR(threadSet);
    //The threads go first: tearing them down destructs their blocks, and a block clears the
    //record it points at as it goes, so the records have to outlive them
    stList_destruct(threadSet->threads);
    free(threadSet->endRecords);
    stHash_destruct(threadSet->threadsHash);
    free(threadSet->threadComponentParent);
    free(threadSet->deferredDeadBlocks);
    free(threadSet);
}

//Block end records

bool stPinchThreadSet_endsAttached(stPinchThreadSet *threadSet) {
    return threadSet->endRecords != NULL;
}

bool stPinchThreadSet_endsAttachedAndCurrent(stPinchThreadSet *threadSet) {
    return threadSet->endRecords != NULL && threadSet->attachedEpoch == threadSet->blockEpoch;
}

int64_t stPinchThreadSet_getAttachedRecordCount(stPinchThreadSet *threadSet) {
    return threadSet->endRecords != NULL ? threadSet->endRecordsCount : 0;
}

stPinchBlock *stPinchThreadSet_getAttachedRecordBlock(stPinchThreadSet *threadSet, int64_t recordIdx) {
    assert(threadSet->endRecords != NULL && recordIdx >= 0 && recordIdx < threadSet->endRecordsCount);
    return threadSet->endRecords[recordIdx].ends[0].block;
}

void stPinchThreadSet_attachEnds(stPinchThreadSet *threadSet) {
    stPinchThreadSet_forgetAdjacencyComponents(threadSet); //they hold the previous search's components
    if (threadSet->endRecords != NULL) {
        if (threadSet->attachedEpoch == threadSet->blockEpoch) {
            const int64_t nRecs = threadSet->endRecordsCount;
            stPinchBlockEnds *recs = threadSet->endRecords;
#if defined(_OPENMP)
            #pragma omp parallel for schedule(static) if(nRecs >= 4096 && stPinch_canParallel())
#endif
            for (int64_t i = 0; i < nRecs; i++) {
                recs[i].component[0] = NULL;
                recs[i].component[1] = NULL;
                recs[i].data[0] = NULL;
                recs[i].data[1] = NULL;
            }
            return;
        }
        stPinchThreadSet_detachEnds(threadSet);
    }
    stPinchThreadSet_forgetCSR(threadSet);
    const int64_t nThreads = stList_length(threadSet->threads);
    int64_t *counts = st_calloc((size_t)(nThreads > 0 ? nThreads : 1), sizeof(int64_t));
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
    for (int64_t ti = 0; ti < nThreads; ti++) {
        stPinchThread *th = stList_get(threadSet->threads, ti);
        int64_t cnt = 0;
        for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
            stPinchBlock *blk = stPinchSegment_block(seg);
            if (blk != NULL && blk->headSegment == seg) {
                cnt++;
            }
        }
        counts[ti] = cnt;
    }
    int64_t *offsets = st_malloc((size_t)(nThreads > 0 ? nThreads : 1) * sizeof(int64_t));
    int64_t totalBlocks = 0;
    for (int64_t ti = 0; ti < nThreads; ti++) {
        offsets[ti] = totalBlocks;
        totalBlocks += counts[ti];
    }
    stPinchBlockEnds *recs = st_malloc((size_t)(totalBlocks > 0 ? totalBlocks : 1) * sizeof(stPinchBlockEnds));
    threadSet->endRecords = recs;
    threadSet->endRecordsCount = totalBlocks;
    if (totalBlocks > 0) {
#if defined(_OPENMP)
        #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
        for (int64_t ti = 0; ti < nThreads; ti++) {
            if (counts[ti] == 0) continue;
            stPinchThread *th = stList_get(threadSet->threads, ti);
            int64_t idx = offsets[ti];
            for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
                stPinchBlock *blk = stPinchSegment_block(seg);
                if (blk != NULL && blk->headSegment == seg) {
                    stPinchBlockEnds *ends = &recs[idx++];
                    ends->ends[0].block = blk;
                    ends->ends[0].orientation = 0;
                    ends->component[0] = NULL;
                    ends->data[0] = NULL;
                    ends->ends[1].block = blk;
                    ends->ends[1].orientation = 1;
                    ends->component[1] = NULL;
                    ends->data[1] = NULL;
                    blk->ends = ends;
                }
            }
        }
    }
    free(counts);
    free(offsets);
    threadSet->attachedEpoch = threadSet->blockEpoch;
}

void stPinchThreadSet_detachEnds(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    stPinchThreadSet_forgetAdjacencyComponents(threadSet);
    stPinchThreadSet_forgetCSR(threadSet);
    const int64_t nRecs = threadSet->endRecordsCount;
    stPinchBlockEnds *recs = threadSet->endRecords;
#if defined(_OPENMP)
    #pragma omp parallel for schedule(static) if(nRecs >= 4096 && stPinch_canParallel())
#endif
    for (int64_t i = 0; i < nRecs; i++) {
        stPinchBlock *blk = recs[i].ends[0].block;
        if (blk != NULL) {
            assert(blk->ends == &recs[i]);
            blk->ends = NULL;
        }
    }
    free(recs);
    threadSet->endRecords = NULL;
    threadSet->endRecordsCount = 0;
}

void stPinchThreadSet_clearEndData(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    const int64_t nRecs = threadSet->endRecordsCount;
    stPinchBlockEnds *recs = threadSet->endRecords;
#if defined(_OPENMP)
    #pragma omp parallel for schedule(static) if(nRecs >= 4096 && stPinch_canParallel())
#endif
    for (int64_t i = 0; i < nRecs; i++) {
        recs[i].data[0] = NULL;
        recs[i].data[1] = NULL;
    }
}

static int compareSegmentsByThreadAndStart(const void *a, const void *b) {
    const stPinchSegment *segment1 = *(stPinchSegment * const *) a, *segment2 = *(stPinchSegment * const *) b;
    if (segment1->thread->name != segment2->thread->name) {
        return segment1->thread->name < segment2->thread->name ? -1 : 1;
    }
    //two segments of one block cannot start at the same place on one thread
    return segment1->start < segment2->start ? -1 : (segment1->start > segment2->start ? 1 : 0);
}

static bool stPinchBlock_segmentsSorted(stPinchBlock *block) {
    if (!stPinchSegment_orientation(block->headSegment)) {
        return 0;
    }
    for (stPinchSegment *segment = block->headSegment; segment->nBlockSegment != NULL; segment = segment->nBlockSegment) {
        if (compareSegmentsByThreadAndStart(&segment, &segment->nBlockSegment) > 0) {
            return 0;
        }
    }
    return 1;
}

static inline int64_t sortOnePinchBlockSegments(stPinchBlock *block, stPinchSegment ***p_segments, int64_t *p_cap) {
    if (block == NULL || stPinchBlock_segmentsSorted(block)) {
        return 0;
    }
    if ((int64_t)block->degree > *p_cap) {
        *p_cap = 2 * (int64_t)block->degree;
        *p_segments = st_realloc(*p_segments, (size_t)(*p_cap) * sizeof(stPinchSegment *));
    }
    stPinchSegment **segments = *p_segments;
    int64_t n = 0;
    for (stPinchSegment *segment = block->headSegment; segment != NULL; segment = segment->nBlockSegment) {
        segments[n++] = segment;
    }
    assert(n == block->degree);
    qsort(segments, (size_t)n, sizeof(stPinchSegment *), compareSegmentsByThreadAndStart);
    //a segment's orientation is relative to its block's, so turning the block round flips every one of them
    bool turn = !stPinchSegment_orientation(segments[0]);
    for (int64_t i = 0; i < n; i++) {
        segments[i]->nBlockSegment = i + 1 < n ? segments[i + 1] : NULL;
        if (turn) {
            segments[i]->blockAndOrientation ^= (uintptr_t) 1;
        }
    }
    block->headSegment = segments[0];
    block->tailSegment = segments[n - 1];
    return 1;
}

int64_t stPinchThreadSet_sortBlockSegments(stPinchThreadSet *threadSet) {
    if (threadSet->blocksSorted) {
        return 0;
    }
    int64_t changed = 0;
    if (threadSet->endRecords != NULL && threadSet->attachedEpoch == threadSet->blockEpoch) {
        const int64_t nRecs = threadSet->endRecordsCount;
        stPinchBlockEnds *recs = threadSet->endRecords;
#if defined(_OPENMP)
        #pragma omp parallel reduction(+:changed) if(nRecs >= 1024 && stPinch_canParallel())
#endif
        {
            stPinchSegment **segments = NULL;
            int64_t capacity = 0;
#if defined(_OPENMP)
            #pragma omp for schedule(dynamic, 4096)
#endif
            for (int64_t i = 0; i < nRecs; i++) {
                changed += sortOnePinchBlockSegments(recs[i].ends[0].block, &segments, &capacity);
            }
            free(segments);
        }
    } else {
        const int64_t nThreads = stList_length(threadSet->threads);
        int64_t *counts = st_calloc((size_t)(nThreads > 0 ? nThreads : 1), sizeof(int64_t));
#if defined(_OPENMP)
        #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
        for (int64_t ti = 0; ti < nThreads; ti++) {
            stPinchThread *th = stList_get(threadSet->threads, ti);
            int64_t cnt = 0;
            for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
                stPinchBlock *blk = stPinchSegment_getBlock(seg);
                if (blk != NULL && blk->headSegment == seg) {
                    cnt++;
                }
            }
            counts[ti] = cnt;
        }
        int64_t *offsets = st_malloc((size_t)(nThreads > 0 ? nThreads : 1) * sizeof(int64_t));
        int64_t numBlocks = 0;
        for (int64_t ti = 0; ti < nThreads; ti++) {
            offsets[ti] = numBlocks;
            numBlocks += counts[ti];
        }
        stPinchBlock **blocks = st_malloc((size_t)(numBlocks > 0 ? numBlocks : 1) * sizeof(stPinchBlock *));
        if (numBlocks > 0) {
#if defined(_OPENMP)
            #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
            for (int64_t ti = 0; ti < nThreads; ti++) {
                if (counts[ti] == 0) continue;
                stPinchThread *th = stList_get(threadSet->threads, ti);
                int64_t idx = offsets[ti];
                for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
                    stPinchBlock *blk = stPinchSegment_getBlock(seg);
                    if (blk != NULL && blk->headSegment == seg) {
                        blocks[idx++] = blk;
                    }
                }
            }
#if defined(_OPENMP)
            #pragma omp parallel reduction(+:changed) if(numBlocks >= 1024 && stPinch_canParallel())
#endif
            {
                stPinchSegment **segments = NULL;
                int64_t capacity = 0;
#if defined(_OPENMP)
                #pragma omp for schedule(dynamic, 4096)
#endif
                for (int64_t bi = 0; bi < numBlocks; bi++) {
                    changed += sortOnePinchBlockSegments(blocks[bi], &segments, &capacity);
                }
                free(segments);
            }
        }
        free(counts);
        free(offsets);
        free(blocks);
    }
    if (changed > 0) {
        //first segments have moved, and blocks turned round have their ends the other way, so any records are stale
        threadSet->blockEpoch++;
        threadSet->mutationEpoch++;
        if (threadSet->endRecords != NULL) {
            stPinchThreadSet_detachEnds(threadSet);
        }
    }
    threadSet->blocksSorted = 1;
    return changed;
}

stPinchEnd *stPinchBlock_getEnd(stPinchBlock *block, bool orientation) {
    return block->ends == NULL ? NULL : &block->ends->ends[orientation ? 1 : 0];
}

stPinchEnd *stPinchEnd_getCanonical(const stPinchEnd *end) {
    assert(end->block != NULL && end->block->ends != NULL);
    return &end->block->ends->ends[end->orientation ? 1 : 0];
}

stPinchEnd *stPinchEnd_getOtherEnd(const stPinchEnd *end) {
    assert(end->block != NULL && end->block->ends != NULL);
    return &end->block->ends->ends[end->orientation ? 0 : 1];
}

void *stPinchEnd_getComponent(const stPinchEnd *end) {
    assert(end->block != NULL && end->block->ends != NULL);
    return end->block->ends->component[end->orientation ? 1 : 0];
}

void stPinchEnd_setComponent(const stPinchEnd *end, void *component) {
    assert(end->block != NULL && end->block->ends != NULL);
    end->block->ends->component[end->orientation ? 1 : 0] = component;
}

void *stPinchEnd_getData(const stPinchEnd *end) {
    assert(end->block != NULL && end->block->ends != NULL);
    return end->block->ends->data[end->orientation ? 1 : 0];
}

void stPinchEnd_setData(const stPinchEnd *end, void *data) {
    assert(end->block != NULL && end->block->ends != NULL);
    end->block->ends->data[end->orientation ? 1 : 0] = data;
}

stPinchThread *stPinchThreadSet_addThread(stPinchThreadSet *threadSet, int64_t name, int64_t start, int64_t length) {
    stPinchThread *thread = stPinchThread_construct(name, start, length);
    assert(stPinchThreadSet_getThread(threadSet, name) == NULL);
    stHash_insert(threadSet->threadsHash, thread, thread);
    thread->threadSet = threadSet;
    thread->threadIndex = stList_length(threadSet->threads);
    stList_append(threadSet->threads, thread);
    threadSet->threadComponentsValid = 0;
    return thread;
}

stPinchThread *stPinchThreadSet_getThread(stPinchThreadSet *threadSet, int64_t name) {
    stPinchThread thread;
    thread.name = name;
    return stHash_search(threadSet->threadsHash, &thread);
}

int64_t stPinchThreadSet_getSize(stPinchThreadSet *threadSet) {
    return stList_length(threadSet->threads);
}

stPinchThreadSetIt stPinchThreadSet_getIt(stPinchThreadSet *threadSet) {
    stPinchThreadSetIt threadIt;
    threadIt.threadSet = threadSet;
    threadIt.index = 0;
    return threadIt;
}

stPinchThread *stPinchThreadSetIt_getNext(stPinchThreadSetIt *threadIt) {
    if (threadIt->index < stPinchThreadSet_getSize(threadIt->threadSet)) {
        return stList_get(threadIt->threadSet->threads, threadIt->index++);
    }
    return NULL;
}

int64_t stPinchBlock_joinTrivialBoundaries(stPinchBlock *block) {
    int64_t joins = 0;
    stPinchEnd end = stPinchEnd_constructStatic(block, 0);
    if (stPinchEnd_boundaryIsTrivial(end)) {
        stPinchEnd_joinTrivialBoundary(end);
        joins++;
    }
    end.orientation = 1;
    if (stPinchEnd_boundaryIsTrivial(end)) {
        stPinchEnd_joinTrivialBoundary(end);
        joins++;
    }
    return joins;
}

int64_t stPinchThreadSet_joinTrivialBoundaries(stPinchThreadSet *threadSet) {
    int64_t changes = 0;
    const int64_t nThreads = stList_length(threadSet->threads);
#if defined(_OPENMP)
    if (nThreads >= 2 && stPinch_canParallel()) {
        // Pass 1: thread-local blockless segment absorption (strictly per-thread, no shared blocks touched)
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:changes)
        for (int64_t ti = 0; ti < nThreads; ti++) {
            stPinchThread *thread = stList_get(threadSet->threads, ti);
            stPinchSegment *segment = stPinchThread_getFirst(thread);
            do {
                if (stPinchSegment_block(segment) == NULL) {
                    changes += stPinchSegment_absorbFollowingBlocklessSegments(segment);
                }
            } while ((segment = stPinchSegment_get3Prime(segment)) != NULL);
        }
        // Pass 2: 36-core read-only pre-filter across all threads (works even inside a single giant component!),
        // followed by deterministic (threadIndex, start)-order replay of only the candidate trivial-boundary blocks.
        stPinchBlock ***perThreadCands = st_calloc((size_t)nThreads, sizeof(stPinchBlock **));
        int64_t *perThreadCounts = st_calloc((size_t)nThreads, sizeof(int64_t));
        #pragma omp parallel for schedule(dynamic, 1)
        for (int64_t ti = 0; ti < nThreads; ti++) {
            stPinchThread *thread = stList_get(threadSet->threads, ti);
            stPinchBlock **cands = NULL;
            int64_t cnt = 0, cap = 0;
            for (stPinchSegment *segment = thread->firstSegment; segment != thread->terminatorSegment; segment = segment->nSegment) {
                stPinchBlock *block = stPinchSegment_block(segment);
                if (block != NULL && block->headSegment == segment) {
                    stPinchEnd e0 = { block, 0 }, e1 = { block, 1 };
                    if (stPinchEnd_boundaryIsTrivial(e0) || stPinchEnd_boundaryIsTrivial(e1)) {
                        if (cnt == cap) {
                            cap = cap == 0 ? 16 : cap * 2;
                            cands = st_realloc(cands, (size_t)cap * sizeof(stPinchBlock *));
                        }
                        cands[cnt++] = block;
                    }
                }
            }
            perThreadCands[ti] = cands;
            perThreadCounts[ti] = cnt;
        }
        threadSet->deferJoinBlockFree = 1;
        threadSet->deferredDeadCount = 0;
        for (int64_t ti = 0; ti < nThreads; ti++) {
            stPinchBlock **cands = perThreadCands[ti];
            int64_t cnt = perThreadCounts[ti];
            for (int64_t k = 0; k < cnt; k++) {
                if (cands[k]->degree > 0) {
                    changes += stPinchBlock_joinTrivialBoundaries(cands[k]);
                }
            }
            free(cands);
        }
        threadSet->deferJoinBlockFree = 0;
        for (int64_t i = 0; i < threadSet->deferredDeadCount; i++) {
            free(threadSet->deferredDeadBlocks[i]);
        }
        threadSet->deferredDeadCount = 0;
        free(perThreadCands);
        free(perThreadCounts);
        return changes;
    }
#endif
    stPinchThreadSetIt threadIt = stPinchThreadSet_getIt(threadSet);
    stPinchThread *thread;
    while ((thread = stPinchThreadSetIt_getNext(&threadIt)) != NULL) {
        stPinchSegment *segment = stPinchThread_getFirst(thread);
        do {
            stPinchBlock *block = stPinchSegment_block(segment);
            if (block == NULL) {
                changes += stPinchSegment_absorbFollowingBlocklessSegments(segment);
            } else if (stPinchBlock_getFirst(block) == segment) {
                changes += stPinchBlock_joinTrivialBoundaries(block);
            }
        } while ((segment = stPinchSegment_get3Prime(segment)) != NULL);
    }
    return changes;
}

stPinchSegment *stPinchThreadSet_getSegment(stPinchThreadSet *threadSet, int64_t name, int64_t coordinate) {
    stPinchThread *thread = stPinchThreadSet_getThread(threadSet, name);
    if (thread == NULL) {
        return NULL;
    }
    return stPinchThread_getSegment(thread, coordinate);
}

//convenience functions

stPinchThreadSetSegmentIt stPinchThreadSet_getSegmentIt(stPinchThreadSet *threadSet) {
    stPinchThreadSetSegmentIt segmentIt;
    segmentIt.threadIt = stPinchThreadSet_getIt(threadSet);
    segmentIt.segment = NULL;
    return segmentIt;
}

stPinchSegment *stPinchThreadSetSegmentIt_getNext(stPinchThreadSetSegmentIt *segmentIt) {
    if (segmentIt->segment != NULL) {
        segmentIt->segment = stPinchSegment_get3Prime(segmentIt->segment);
    }
    while (segmentIt->segment == NULL) {
        stPinchThread *thread = stPinchThreadSetIt_getNext(&segmentIt->threadIt);
        if (thread == NULL) {
            return NULL;
        }
        segmentIt->segment = stPinchThread_getFirst(thread);
    }
    return segmentIt->segment;
}

stPinchThreadSetBlockIt stPinchThreadSet_getBlockIt(stPinchThreadSet *threadSet) {
    stPinchThreadSetBlockIt blockIt;
    blockIt.segmentIt = stPinchThreadSet_getSegmentIt(threadSet);
    return blockIt;
}

stPinchBlock *stPinchThreadSetBlockIt_getNext(stPinchThreadSetBlockIt *blockIt) {
    while (1) {
        stPinchSegment *segment = stPinchThreadSetSegmentIt_getNext(&(blockIt->segmentIt));
        if (segment == NULL) {
            return NULL;
        }
        stPinchBlock *block;
        if ((block = stPinchSegment_getBlock(segment)) != NULL && stPinchBlock_getFirst(block) == segment) {
            return block;
        }
    }
    return NULL;
}

int64_t stPinchThreadSet_getTotalBlockNumber(stPinchThreadSet *threadSet) {
    int64_t blockCount = 0;
    if (threadSet->endRecords != NULL && threadSet->attachedEpoch == threadSet->blockEpoch) {
        //every live block has a record, so the records can be counted instead of walking every segment
        const int64_t nRecs = threadSet->endRecordsCount;
        const stPinchBlockEnds *recs = threadSet->endRecords;
#if defined(_OPENMP)
        #pragma omp parallel for schedule(static) reduction(+:blockCount) if(nRecs >= 4096 && stPinch_canParallel())
#endif
        for (int64_t i = 0; i < nRecs; i++) {
            if (recs[i].ends[0].block != NULL) {
                blockCount++;
            }
        }
        return blockCount;
    }
    stPinchThreadSetBlockIt blockIt = stPinchThreadSet_getBlockIt(threadSet);
    while (stPinchThreadSetBlockIt_getNext(&blockIt) != NULL) {
        blockCount++;
    }
    return blockCount;
}

static int64_t threadComponentFind(int64_t *parent, int64_t i) {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]]; //path halving
        i = parent[i];
    }
    return i;
}

/*
 * Start a union-find over the thread indices with every thread on its own.
 */
static int64_t *stPinchThreadSet_resetThreadComponentParent(stPinchThreadSet *threadSet) {
    int64_t threadNumber = stPinchThreadSet_getSize(threadSet);
    if (threadSet->threadComponentParent == NULL || threadSet->threadComponentParentLength != threadNumber) {
        free(threadSet->threadComponentParent);
        threadSet->threadComponentParent = st_malloc((threadNumber > 0 ? threadNumber : 1) * sizeof(int64_t));
        threadSet->threadComponentParentLength = threadNumber;
    }
    for (int64_t i = 0; i < threadNumber; i++) {
        threadSet->threadComponentParent[i] = i;
    }
    threadSet->threadComponentsValid = 0;
    return threadSet->threadComponentParent;
}

/*
 * Depth first search from one canonical end, marking every end reached through an adjacency with
 * the component. Ends are appended in discovery order, which is what the cactus graph construction
 * in caf keys its own ordering (and hence the names in its output) on, so this order must not change.
 * The search reads every segment of every block anyway, so it also joins the threads of each block
 * in the union-find, which spares stPinchThreadSet_getThreadComponents a second pass over them.
 */
static inline void threadComponentUnionAtomic(int64_t *parent, int64_t a, int64_t b) {
    int64_t pa = __atomic_load_n(&parent[a], __ATOMIC_RELAXED);
    int64_t pb = __atomic_load_n(&parent[b], __ATOMIC_RELAXED);
    if (pa == pb) {
        return;
    }
    while (1) {
        pa = __atomic_load_n(&parent[a], __ATOMIC_RELAXED);
        while (pa != a) {
            int64_t gpa = __atomic_load_n(&parent[pa], __ATOMIC_RELAXED);
            if (gpa != pa) {
                __atomic_store_n(&parent[a], gpa, __ATOMIC_RELAXED);
            }
            a = gpa;
            pa = __atomic_load_n(&parent[a], __ATOMIC_RELAXED);
        }
        pb = __atomic_load_n(&parent[b], __ATOMIC_RELAXED);
        while (pb != b) {
            int64_t gpb = __atomic_load_n(&parent[pb], __ATOMIC_RELAXED);
            if (gpb != pb) {
                __atomic_store_n(&parent[b], gpb, __ATOMIC_RELAXED);
            }
            b = gpb;
            pb = __atomic_load_n(&parent[b], __ATOMIC_RELAXED);
        }
        if (a == b) {
            return;
        }
        if (a > b) {
            int64_t tmp = a;
            a = b;
            b = tmp;
        }
        int64_t expected = b;
        if (__atomic_compare_exchange_n(&parent[b], &expected, a, 0, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
            return;
        }
    }
}

static inline void stPinchAdjacencyComponents_appendEnd(stPinchAdjacencyComponents *components, stPinchComponent *component, stPinchEnd *end) {
    assert(components->numEnds < components->endsCapacity);
    assert(component->ends + component->length == components->ends + components->numEnds); //the component being built is the last
    components->ends[components->numEnds++] = end;
    component->length++;
}

stPinchThreadSetAttachedBlockIt stPinchThreadSet_getAttachedBlockIt(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    stPinchThreadSetAttachedBlockIt it;
    it.threadSet = threadSet;
    it.chunk = 0;
    it.i = 0;
    return it;
}

stPinchBlock *stPinchThreadSetAttachedBlockIt_getNext(stPinchThreadSetAttachedBlockIt *it) {
    stPinchBlockEnds *recs = it->threadSet->endRecords;
    const int64_t nRecs = it->threadSet->endRecordsCount;
    while (it->i < nRecs) {
        stPinchBlock *blk = recs[it->i++].ends[0].block;
        if (blk != NULL) {
            return blk;
        }
    }
    return NULL;
}

static int64_t stPinchThreadSet_ensureAdjacencyCSR(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    const int64_t nRecs = threadSet->endRecordsCount;
    assert((uint64_t)nRecs * 2ULL < (uint64_t)ST_PINCH_CSR_NONE);
    stPinchBlockEnds *recs = threadSet->endRecords;
    if (threadSet->csrOffsets != NULL &&
        threadSet->csrRecordCount == nRecs &&
        threadSet->csrMutationEpoch == threadSet->mutationEpoch &&
        threadSet->csrAttachedEpoch == threadSet->attachedEpoch) {
        int64_t liveBlocks = 0;
#if defined(_OPENMP)
        #pragma omp parallel for schedule(static) reduction(+:liveBlocks) if(nRecs >= 4096 && stPinch_canParallel())
#endif
        for (int64_t i = 0; i < nRecs; i++) {
            if (recs[i].ends[0].block != NULL) liveBlocks++;
        }
        return liveBlocks;
    }

    stPinchThreadSet_forgetCSR(threadSet);
    int64_t *csrOffsets = st_malloc((size_t)(2 * nRecs + 1) * sizeof(int64_t));
    int64_t liveBlocks = 0;

#if defined(_OPENMP)
    int nWorkers = (nRecs >= 4096 && stPinch_canParallel()) ? stPinch_availThreads() : 1;
#else
    int nWorkers = 1;
#endif
    if (nWorkers > 1) {
        int64_t *partSums = st_calloc((size_t)(nWorkers + 1), sizeof(int64_t));
        int64_t chunk = (nRecs + nWorkers - 1) / nWorkers;
#if defined(_OPENMP)
        #pragma omp parallel num_threads(nWorkers) reduction(+:liveBlocks)
#endif
        {
#if defined(_OPENMP)
            int tid = omp_get_thread_num();
#else
            int tid = 0;
#endif
            int64_t s = (int64_t)tid * chunk;
            int64_t e = s + chunk;
            if (e > nRecs) e = nRecs;
            int64_t acc = 0;
            for (int64_t bid = s; bid < e; bid++) {
                stPinchBlock *blk = recs[bid].ends[0].block;
                int64_t deg = blk != NULL ? (int64_t)blk->degree : 0;
                if (blk != NULL) liveBlocks++;
                csrOffsets[2 * bid] = acc;
                acc += deg;
                csrOffsets[2 * bid + 1] = acc;
                acc += deg;
            }
            partSums[tid + 1] = acc;
        }
        for (int t = 0; t < nWorkers; t++) {
            partSums[t + 1] += partSums[t];
        }
#if defined(_OPENMP)
        #pragma omp parallel num_threads(nWorkers)
#endif
        {
#if defined(_OPENMP)
            int tid = omp_get_thread_num();
#else
            int tid = 0;
#endif
            int64_t s = (int64_t)tid * chunk;
            int64_t e = s + chunk;
            if (e > nRecs) e = nRecs;
            int64_t base = partSums[tid];
            if (base != 0) {
                for (int64_t k = 2 * s; k < 2 * e; k++) {
                    csrOffsets[k] += base;
                }
            }
        }
        csrOffsets[2 * nRecs] = partSums[nWorkers];
        free(partSums);
    } else {
        int64_t acc = 0;
        for (int64_t bid = 0; bid < nRecs; bid++) {
            stPinchBlock *blk = recs[bid].ends[0].block;
            int64_t deg = blk != NULL ? (int64_t)blk->degree : 0;
            if (blk != NULL) liveBlocks++;
            csrOffsets[2 * bid] = acc;
            acc += deg;
            csrOffsets[2 * bid + 1] = acc;
            acc += deg;
        }
        csrOffsets[2 * nRecs] = acc;
    }

    const int64_t totalEdges = csrOffsets[2 * nRecs];
    uint32_t *csrTargets = st_malloc((size_t)(totalEdges > 0 ? totalEdges : 1) * sizeof(uint32_t));
    int64_t *threadParent = stPinchThreadSet_resetThreadComponentParent(threadSet);

#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 4096) if(nRecs >= 4096 && stPinch_canParallel())
#endif
    for (int64_t bid = 0; bid < nRecs; bid++) {
        stPinchBlock *blk = recs[bid].ends[0].block;
        if (blk == NULL) continue;
        int64_t off0 = csrOffsets[2 * bid];
        int64_t off1 = csrOffsets[2 * bid + 1];
        int64_t firstTi = -1;
        int64_t k = 0;
        for (stPinchSegment *seg = blk->headSegment; seg != NULL; seg = seg->nBlockSegment, k++) {
            int64_t ti = seg->thread->threadIndex;
            if (firstTi < 0) {
                firstTi = ti;
            } else if (ti != firstTi) {
                threadComponentUnionAtomic(threadParent, firstTi, ti);
            }
            uint32_t n5 = ST_PINCH_CSR_NONE;
            for (stPinchSegment *s5 = seg->pSegment; s5 != NULL; s5 = s5->pSegment) {
                stPinchBlock *b5 = stPinchSegment_block(s5);
                if (b5 != NULL) {
                    assert(b5->ends != NULL);
                    uint32_t o5 = (uint32_t)(1 ^ stPinchSegment_orientation(s5));
                    n5 = ((uint32_t)(b5->ends - recs) << 1) | o5;
                    break;
                }
            }
            uint32_t n3 = ST_PINCH_CSR_NONE;
            for (stPinchSegment *s3 = seg->nSegment; s3->nSegment != NULL; s3 = s3->nSegment) {
                stPinchBlock *b3 = stPinchSegment_block(s3);
                if (b3 != NULL) {
                    assert(b3->ends != NULL);
                    uint32_t o3 = (uint32_t)stPinchSegment_orientation(s3);
                    n3 = ((uint32_t)(b3->ends - recs) << 1) | o3;
                    break;
                }
            }
            bool segOrient = stPinchSegment_orientation(seg);
            csrTargets[off0 + k] = segOrient ? n3 : n5;
            csrTargets[off1 + k] = segOrient ? n5 : n3;
        }
    }

    threadSet->threadComponentsValid = 1;
    threadSet->csrOffsets = csrOffsets;
    threadSet->csrTargets = csrTargets;
    threadSet->csrRecordCount = nRecs;
    threadSet->csrMutationEpoch = threadSet->mutationEpoch;
    threadSet->csrAttachedEpoch = threadSet->attachedEpoch;
    return liveBlocks;
}

bool stPinchThreadSet_getEndCSRSlice(stPinchThreadSet *threadSet, const stPinchEnd *end,
                                     const uint32_t **targetsOut, int64_t *lenOut) {
    if (threadSet == NULL || threadSet->endRecords == NULL || threadSet->csrOffsets == NULL ||
        threadSet->csrMutationEpoch != threadSet->mutationEpoch ||
        threadSet->csrAttachedEpoch != threadSet->attachedEpoch ||
        end == NULL || end->block == NULL || end->block->ends == NULL) {
        return 0;
    }
    int64_t recIdx = (int64_t)(end->block->ends - threadSet->endRecords);
    assert(recIdx >= 0 && recIdx < threadSet->csrRecordCount);
    int64_t eid = (recIdx << 1) | (end->orientation ? 1 : 0);
    int64_t s = threadSet->csrOffsets[eid];
    int64_t e = threadSet->csrOffsets[eid + 1];
    *targetsOut = threadSet->csrTargets + s;
    *lenOut = e - s;
    return 1;
}

stPinchEnd *stPinchThreadSet_getEndById(stPinchThreadSet *threadSet, uint32_t endId) {
    assert(threadSet != NULL && threadSet->endRecords != NULL);
    int64_t recIdx = (int64_t)(endId >> 1);
    assert(recIdx >= 0 && recIdx < threadSet->endRecordsCount);
    return &threadSet->endRecords[recIdx].ends[endId & 1U];
}

stPinchAdjacencyComponents *stPinchThreadSet_getFlatAdjacencyComponents(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    stPinchThreadSet_forgetAdjacencyComponents(threadSet);
    const int64_t liveBlocks = stPinchThreadSet_ensureAdjacencyCSR(threadSet);
    const int64_t nRecs = threadSet->endRecordsCount;
    stPinchBlockEnds *recs = threadSet->endRecords;
    const int64_t *csrOffsets = threadSet->csrOffsets;
    const uint32_t *csrTargets = threadSet->csrTargets;

    stPinchAdjacencyComponents *adjacencyComponents = stPinchAdjacencyComponents_construct(2 * liveBlocks);
    threadSet->adjacencyComponents = adjacencyComponents;
    if (liveBlocks == 0) {
        return adjacencyComponents;
    }

    uint8_t *vis = st_calloc((size_t)(2 * nRecs), sizeof(uint8_t));
    uint32_t *stack = st_malloc((size_t)(2 * liveBlocks) * sizeof(uint32_t));
    for (int64_t bid = 0; bid < nRecs; bid++) {
        if (recs[bid].ends[0].block == NULL) continue;
        for (uint32_t o = 0; o < 2; o++) {
            uint32_t rootEid = ((uint32_t)bid << 1) | o;
            if (vis[rootEid]) continue;
            vis[rootEid] = 1;
            stPinchComponent *comp = stPinchAdjacencyComponents_newComponent(adjacencyComponents);
            comp->ends = adjacencyComponents->ends + adjacencyComponents->numEnds;
            comp->capacity = -1;
            stPinchEnd *rootEnd = &recs[bid].ends[o];
            stPinchAdjacencyComponents_appendEnd(adjacencyComponents, comp, rootEnd);
            recs[bid].component[o] = comp;
            int64_t sp = 0;
            stack[sp++] = rootEid;
            while (sp > 0) {
                uint32_t u = stack[--sp];
                int64_t eStart = csrOffsets[u], eEnd = csrOffsets[u + 1];
                for (int64_t e = eStart; e < eEnd; e++) {
                    uint32_t v = csrTargets[e];
                    if (v != ST_PINCH_CSR_NONE && !vis[v]) {
                        vis[v] = 1;
                        stPinchBlockEnds *recV = &recs[v >> 1];
                        uint32_t ov = v & 1U;
                        stPinchAdjacencyComponents_appendEnd(adjacencyComponents, comp, &recV->ends[ov]);
                        recV->component[ov] = comp;
                        stack[sp++] = v;
                    }
                }
            }
        }
    }
    free(stack);
    free(vis);
    assert(adjacencyComponents->numEnds == 2 * liveBlocks);
    return adjacencyComponents;
}

stList *stPinchThreadSet_getAdjacencyComponents(stPinchThreadSet *threadSet) {
    //The list form, built from the flat one: a list per component, in the same order, with each end's
    //component slot pointing at its list. The flat form is dropped, since the slots no longer refer to it.
    stPinchAdjacencyComponents *flat = stPinchThreadSet_getFlatAdjacencyComponents(threadSet);
    stList *adjacencyComponents = stList_construct3(0, (void(*)(void *)) stList_destruct);
    for (int64_t i = 0; i < flat->numComponents; i++) {
        stPinchComponent *component = stPinchAdjacencyComponents_get(flat, i);
        stList *adjacencyComponent = stList_constructWithCapacity(component->length > 0 ? component->length : 1, NULL);
        for (int64_t j = 0; j < component->length; j++) {
            stList_append(adjacencyComponent, component->ends[j]);
            stPinchEnd_setComponent(component->ends[j], adjacencyComponent);
        }
        stList_append(adjacencyComponents, adjacencyComponent);
    }
    stPinchThreadSet_forgetAdjacencyComponents(threadSet);
    return adjacencyComponents;
}

stSortedSet *stPinchThreadSet_getThreadComponents(stPinchThreadSet *threadSet) {
    int64_t threadNumber = stPinchThreadSet_getSize(threadSet);
    (void)stPinchThreadSet_getThreadComponentParent(threadSet);
    int64_t *parent = threadSet->threadComponentParent;

    //Get a list of the components, each holding its threads in thread set order
    stSortedSet *threadComponentsSet = stSortedSet_construct2((void(*)(void *)) stList_destruct);
    stList **componentLists = st_calloc(threadNumber > 0 ? threadNumber : 1, sizeof(stList *));
    for (int64_t i = 0; i < threadNumber; i++) {
        int64_t root = threadComponentFind(parent, i);
        if (componentLists[root] == NULL) {
            componentLists[root] = stList_construct();
            stSortedSet_insert(threadComponentsSet, componentLists[root]);
        }
        stList_append(componentLists[root], stList_get(threadSet->threads, i));
    }

    //Cleanup; the parent array stays with the thread set for the next call
    free(componentLists);
    return threadComponentsSet;
}

int64_t stPinchThreadSet_findThreadComponentRoot(const int64_t *parent, int64_t idx) {
    while (parent[idx] != idx) {
        idx = parent[idx];
    }
    return idx;
}

const int64_t *stPinchThreadSet_getThreadComponentParent(stPinchThreadSet *threadSet) {
    int64_t *parent = threadSet->threadComponentParent;
    if (!threadSet->threadComponentsValid) {
        parent = stPinchThreadSet_resetThreadComponentParent(threadSet);
        if (threadSet->endRecords != NULL && threadSet->attachedEpoch == threadSet->blockEpoch) {
            const int64_t nRecs = threadSet->endRecordsCount;
            stPinchBlockEnds *recs = threadSet->endRecords;
#if defined(_OPENMP)
            #pragma omp parallel for schedule(dynamic, 4096) if(nRecs >= 4096 && stPinch_canParallel())
#endif
            for (int64_t i = 0; i < nRecs; i++) {
                stPinchBlock *block = recs[i].ends[0].block;
                if (block == NULL) continue;
                int64_t firstTi = -1;
                for (stPinchSegment *seg = block->headSegment; seg != NULL; seg = seg->nBlockSegment) {
                    int64_t ti = seg->thread->threadIndex;
                    if (firstTi < 0) firstTi = ti;
                    else if (ti != firstTi) threadComponentUnionAtomic(parent, firstTi, ti);
                }
            }
        } else {
            const int64_t nThreads = stList_length(threadSet->threads);
#if defined(_OPENMP)
            #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
            for (int64_t ti = 0; ti < nThreads; ti++) {
                stPinchThread *th = stList_get(threadSet->threads, ti);
                for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
                    stPinchBlock *block = stPinchSegment_block(seg);
                    if (block != NULL && block->headSegment == seg) {
                        for (stPinchSegment *s2 = seg->nBlockSegment; s2 != NULL; s2 = s2->nBlockSegment) {
                            int64_t ti2 = s2->thread->threadIndex;
                            if (ti2 != ti) threadComponentUnionAtomic(parent, ti, ti2);
                        }
                    }
                }
            }
        }
        threadSet->threadComponentsValid = 1;
    }
    return parent;
}

void stPinchThreadSet_setSuppressGlobalInvalidation2(stPinchThreadSet *threadSet, bool suppress, bool bumpBlockOrder) {
    threadSet->suppressGlobalInvalidation = suppress ? 1 : 0;
    if (!suppress) {
        threadSet->mutationEpoch++;
        threadSet->threadComponentsValid = 0;
        if (bumpBlockOrder) {
            threadSet->blockEpoch++;
            threadSet->blocksSorted = 0;
        }
    }
}

void stPinchThreadSet_setSuppressGlobalInvalidation(stPinchThreadSet *threadSet, bool suppress) {
    stPinchThreadSet_setSuppressGlobalInvalidation2(threadSet, suppress, 1);
}

void stPinchThreadSet_destroyBlocksJoiningRunsParallel(stPinchThreadSet *threadSet, stPinchBlock **blocks, int64_t nBlocks) {
    if (nBlocks <= 0) {
        return;
    }
    const int64_t nThreads = stList_length(threadSet->threads);
    uint8_t *dirtyThreads = st_calloc((size_t)(nThreads > 0 ? nThreads : 1), sizeof(uint8_t));
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 1024) if(nBlocks >= 256 && stPinch_canParallel())
#endif
    for (int64_t i = 0; i < nBlocks; i++) {
        stPinchBlock *blk = blocks[i];
        if (blk == NULL) continue;
        stPinchSegment *seg = blk->headSegment;
        while (seg != NULL) {
            stPinchSegment *next = seg->nBlockSegment;
            int64_t ti = seg->thread->threadIndex;
            if (!__atomic_load_n(&dirtyThreads[ti], __ATOMIC_RELAXED)) {
                __atomic_store_n(&dirtyThreads[ti], 1, __ATOMIC_RELAXED);
            }
            stPinchSegment_setBlockAndOrientation(seg, NULL, 0);
            seg->nBlockSegment = NULL;
            seg = next;
        }
        stPinchBlock_killEnds(blk);
        free(blk);
    }
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
    for (int64_t ti = 0; ti < nThreads; ti++) {
        if (dirtyThreads[ti]) {
            stPinchThread_joinTrivialBoundaries(stList_get(threadSet->threads, ti));
        }
    }
    free(dirtyThreads);
    threadSet->mutationEpoch++;
    threadSet->threadComponentsValid = 0;
}

void stPinchThreadSet_trimNonEndBlocksInPlace(stPinchThreadSet *threadSet, int64_t blockEndTrim) {
    if (blockEndTrim <= 0) {
        return;
    }
    const int64_t nThreads = stList_length(threadSet->threads);
    if (nThreads == 0) {
        return;
    }
    stPinchBlock **blocks = NULL;
    int64_t numBlocks = 0;
    if (threadSet->endRecords != NULL && threadSet->attachedEpoch == threadSet->blockEpoch) {
        const int64_t nRecs = threadSet->endRecordsCount;
        blocks = st_malloc((size_t)(nRecs > 0 ? nRecs : 1) * sizeof(stPinchBlock *));
        for (int64_t i = 0; i < nRecs; i++) {
            stPinchBlock *b = threadSet->endRecords[i].ends[0].block;
            if (b != NULL) {
                blocks[numBlocks++] = b;
            }
        }
    } else {
        int64_t *counts = st_calloc((size_t)nThreads, sizeof(int64_t));
#if defined(_OPENMP)
        #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
        for (int64_t ti = 0; ti < nThreads; ti++) {
            stPinchThread *th = stList_get(threadSet->threads, ti);
            int64_t cnt = 0;
            for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
                stPinchBlock *blk = stPinchSegment_block(seg);
                if (blk != NULL && blk->headSegment == seg) cnt++;
            }
            counts[ti] = cnt;
        }
        int64_t *offsets = st_malloc((size_t)nThreads * sizeof(int64_t));
        for (int64_t ti = 0; ti < nThreads; ti++) {
            offsets[ti] = numBlocks;
            numBlocks += counts[ti];
        }
        blocks = st_malloc((size_t)(numBlocks > 0 ? numBlocks : 1) * sizeof(stPinchBlock *));
        if (numBlocks > 0) {
#if defined(_OPENMP)
            #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
            for (int64_t ti = 0; ti < nThreads; ti++) {
                if (counts[ti] == 0) continue;
                stPinchThread *th = stList_get(threadSet->threads, ti);
                int64_t idx = offsets[ti];
                for (stPinchSegment *seg = th->firstSegment; seg != th->terminatorSegment; seg = seg->nSegment) {
                    stPinchBlock *blk = stPinchSegment_block(seg);
                    if (blk != NULL && blk->headSegment == seg) blocks[idx++] = blk;
                }
            }
        }
        free(counts);
        free(offsets);
    }

    if (numBlocks == 0) {
        free(blocks);
        return;
    }

#if defined(_OPENMP)
    #pragma omp parallel for schedule(static, 4096) if(numBlocks >= 4096 && stPinch_canParallel())
#endif
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        stPinchBlock *blk = blocks[bi];
        stPinchSegment *hs = blk->headSegment;
        bool isEnd = (hs != NULL) && (stPinchSegment_get3Prime(hs) == NULL || stPinchSegment_get5Prime(hs) == NULL);
        if (isEnd) {
            blk->visited[0] = 0;
        } else if (blk->length <= 2 * blockEndTrim) {
            blk->visited[0] = 2;
        } else {
            blk->visited[0] = 1;
            blk->length -= 2 * blockEndTrim;
            stPinchBlock_setModifiedFlag(blk, 1);
            stPinchBlock_setFilterFlag(blk, 0);
        }
    }

#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
    for (int64_t ti = 0; ti < nThreads; ti++) {
        stPinchThread *th = stList_get(threadSet->threads, ti);
        stPinchSegment *term = th->terminatorSegment;
        bool modified = 0;
        for (stPinchSegment *seg = th->firstSegment; seg != term; ) {
            stPinchSegment *nextSeg = seg->nSegment;
            stPinchBlock *blk = stPinchSegment_block(seg);
            if (blk != NULL) {
                uint16_t act = blk->visited[0];
                if (act == 2) {
                    stPinchSegment_setBlockAndOrientation(seg, NULL, 0);
                    seg->nBlockSegment = NULL;
                    modified = 1;
                } else if (act == 1) {
                    int64_t origStart = seg->start;
                    int64_t origEnd = nextSeg->start;
                    stPinchSegment *prev = seg->pSegment;
                    if (prev != NULL && stPinchSegment_block(prev) == NULL) {
                        seg->start = origStart + blockEndTrim;
                    } else {
                        stPinchSegment *leftGap = stPinchSegment_construct(origStart, th);
                        leftGap->pSegment = prev;
                        leftGap->nSegment = seg;
                        if (prev != NULL) prev->nSegment = leftGap;
                        else th->firstSegment = leftGap;
                        seg->pSegment = leftGap;
                        seg->start = origStart + blockEndTrim;
                        th->segmentCount++;
                    }
                    if (nextSeg != term && stPinchSegment_block(nextSeg) == NULL) {
                        nextSeg->start = origEnd - blockEndTrim;
                    } else {
                        stPinchSegment *rightGap = stPinchSegment_construct(origEnd - blockEndTrim, th);
                        rightGap->pSegment = seg;
                        rightGap->nSegment = nextSeg;
                        seg->nSegment = rightGap;
                        nextSeg->pSegment = rightGap;
                        th->segmentCount++;
                    }
                    assert(seg->nSegment->start - seg->start == blk->length);
                    modified = 1;
                }
            }
            seg = nextSeg;
        }
        if (modified) {
            th->indexStale = 1;
            th->lastLookup = NULL;
            if (th->segmentCount >= th->indexResizeAt) {
                stPinchThread_indexResize(th);
            }
        }
    }

#if defined(_OPENMP)
    #pragma omp parallel for schedule(static, 4096) if(numBlocks >= 4096 && stPinch_canParallel())
#endif
    for (int64_t bi = 0; bi < numBlocks; bi++) {
        stPinchBlock *blk = blocks[bi];
        if (blk->visited[0] == 2) {
            stPinchBlock_killEnds(blk);
            free(blk);
        } else {
            blk->visited[0] = 0;
        }
    }

    free(blocks);
    threadSet->mutationEpoch++;
    threadSet->threadComponentsValid = 0;
}

//stPinchEnd

//Block ends

void stPinchEnd_fillOut(stPinchEnd *end, stPinchBlock *block, bool orientation) {
    end->block = block;
    end->orientation = orientation;
}

stPinchEnd *stPinchEnd_construct(stPinchBlock *block, bool orientation) {
    stPinchEnd *end = st_malloc(sizeof(stPinchEnd));
    stPinchEnd_fillOut(end, block, orientation);
    return end;
}

stPinchEnd stPinchEnd_constructStatic(stPinchBlock *block, bool orientation) {
    stPinchEnd end;
    stPinchEnd_fillOut(&end, block, orientation);
    return end;
}

void stPinchEnd_destruct(stPinchEnd *end) {
    free(end);
}

stPinchBlock *stPinchEnd_getBlock(stPinchEnd *end) {
    return end->block;
}

bool stPinchEnd_getOrientation(stPinchEnd *end) {
    return end->orientation;
}

int stPinchEnd_equalsFn(const void *a, const void *b) {
    const stPinchEnd *end1 = a, *end2 = b;
    return end1->block == end2->block && end1->orientation == end2->orientation;
}

uint64_t stPinchEnd_hashFn(const void *a) {
    const stPinchEnd *end1 = a;
    return stHash_pointer(end1->block) + end1->orientation;
}

bool stPinchEnd_traverse5Prime(bool endOrientation, stPinchSegment *segment) {
    return !(stPinchSegment_getBlockOrientation(segment) ^ endOrientation);
}

bool stPinchEnd_endOrientation(bool _5PrimeTraversal, stPinchSegment *segment) {
    return _5PrimeTraversal ^ stPinchSegment_getBlockOrientation(segment);
}

bool stPinchEnd_boundaryIsTrivial(stPinchEnd end) {
    stPinchBlockIt segmentIt = stPinchBlock_getSegmentIterator(end.block);
    stPinchSegment *segment = stPinchBlockIt_getNext(&segmentIt);
    bool _5PrimeTraversal = stPinchEnd_traverse5Prime(end.orientation, segment);
    segment = _5PrimeTraversal ? stPinchSegment_get5Prime(segment) : stPinchSegment_get3Prime(segment);
    stPinchBlock *block;
    if (segment == NULL
        || (block = stPinchSegment_getBlock(segment)) == NULL
        || block == end.block
        || stPinchBlock_getDegree(block) != stPinchBlock_getDegree(end.block)
        || stPinchBlock_getNumSupportingHomologies(block) != stPinchBlock_getNumSupportingHomologies(end.block)) {
        return 0;
    }
    bool endOrientation = stPinchEnd_endOrientation(_5PrimeTraversal, segment);
    while ((segment = stPinchBlockIt_getNext(&segmentIt)) != NULL) {
        _5PrimeTraversal = stPinchEnd_traverse5Prime(end.orientation, segment);
        segment = _5PrimeTraversal ? stPinchSegment_get5Prime(segment) : stPinchSegment_get3Prime(segment);
        if (segment == NULL) {
            return 0;
        }
        stPinchBlock *block2 = stPinchSegment_getBlock(segment);
        if (block2 == NULL || block != block2 || stPinchEnd_endOrientation(_5PrimeTraversal, segment) != endOrientation) {
            return 0;
        }
    }
    return 1;
}

stSet *stPinchEnd_getConnectedPinchEnds(stPinchEnd *end) {
    stSet *l = stSet_construct3(stPinchEnd_hashFn, stPinchEnd_equalsFn, (void (*)(void *))stPinchEnd_destruct);
    stPinchBlockIt blockIt = stPinchBlock_getSegmentIterator(end->block);
    stPinchSegment *segment;
    while ((segment = stPinchBlockIt_getNext(&blockIt)) != NULL) {
        bool _5PrimeTraversal = stPinchEnd_traverse5Prime(end->orientation, segment);
        while (1) {
            segment = _5PrimeTraversal ? stPinchSegment_get5Prime(segment) : stPinchSegment_get3Prime(segment);
            if (segment == NULL) {
                break;
            }
            stPinchBlock *block = stPinchSegment_getBlock(segment);
            if (block != NULL) {
                stPinchEnd end2 = stPinchEnd_constructStatic(block, stPinchEnd_endOrientation(_5PrimeTraversal, segment));
                if (stSet_search(l, &end2) == NULL) {
                    stSet_insert(l, stPinchEnd_construct(end2.block, end2.orientation));
                }
                break;
            }
        }
    }
    return l;
}

int64_t stPinchEnd_getNumberOfConnectedPinchEnds(stPinchEnd *end) {
    stSet *set = stPinchEnd_getConnectedPinchEnds(end);
    int64_t i = stSet_size(set);
    stSet_destruct(set);
    return i;
}

/*
 * The segments of one or two blocks, sorted by thread and then coordinate, in a stack buffer when they
 * fit. These predicates run once per chain link per cactus graph build, so a list and its sort per call
 * were a measurable part of every build.
 */
#define SEGMENT_BUFFER_SIZE 64
//Below this many elements the small arrays sorted by the chain-break predicates use an insertion sort;
//qsort's overhead dominated at that size. The orders are total, so any sort gives the same result.
#define SMALL_SORT_SIZE 32


/*
 * What the chain-break predicates read about a segment, copied out once so that neither the scan
 * below nor a later call served from the cache has to touch the segment again.
 */
typedef struct _stPinchSegmentKey {
    stPinchThread *thread;
    stPinchBlock *block;
    int64_t start;
    bool orientation; //the segment's block orientation
} stPinchSegmentKey;

/*
 * A run of sorted keys with room to grow.
 */
typedef struct _stPinchKeyRun {
    stPinchBlock *block; //whose keys these are, or NULL
    stPinchSegmentKey *keys;
    int64_t n, capacity;
    bool heap; //keys is from malloc (else a caller's stack buffer, replaced by a heap one when it must grow)
} stPinchKeyRun;

/*
 * The chain-break passes ask about every link from both sides and walk the links in order, so the
 * pair asked about is either the previous pair reversed or shares a block with it. The cache keeps
 * the sorted runs of the two blocks of the last pair and their merge.
 */
struct _stPinchSortedSegmentsCache {
    stPinchKeyRun runs[2];
    stPinchKeyRun merged; //of runs[0] and runs[1]; merged.block is runs[0].block and mergedWith runs[1].block
    stPinchBlock *mergedWith;
};

static void stPinchKeyRun_init(stPinchKeyRun *run) {
    run->block = NULL;
    run->capacity = SEGMENT_BUFFER_SIZE;
    run->keys = st_malloc(run->capacity * sizeof(stPinchSegmentKey));
    run->n = 0;
    run->heap = 1;
}

static void stPinchKeyRun_reserve(stPinchKeyRun *run, int64_t n) {
    if (n > run->capacity) {
        run->capacity = 2 * n;
        if (run->heap) {
            run->keys = st_realloc(run->keys, run->capacity * sizeof(stPinchSegmentKey));
        } else { //a stack buffer: the keys it holds are not needed past a reserve, which precedes a fill or merge
            run->keys = st_malloc(run->capacity * sizeof(stPinchSegmentKey));
            run->heap = 1;
        }
    }
}

stPinchSortedSegmentsCache *stPinchSortedSegmentsCache_construct(void) {
    stPinchSortedSegmentsCache *cache = st_malloc(sizeof(stPinchSortedSegmentsCache));
    stPinchKeyRun_init(&cache->runs[0]);
    stPinchKeyRun_init(&cache->runs[1]);
    stPinchKeyRun_init(&cache->merged);
    cache->mergedWith = NULL;
    return cache;
}

void stPinchSortedSegmentsCache_destruct(stPinchSortedSegmentsCache *cache) {
    free(cache->runs[0].keys);
    free(cache->runs[1].keys);
    free(cache->merged.keys);
    free(cache);
}

static inline int stPinchSegmentKey_compare(const stPinchSegmentKey *a, const stPinchSegmentKey *b) {
    //the order of stPinchSegment_compare: thread name, then start
    if (a->thread->name != b->thread->name) {
        return a->thread->name > b->thread->name ? 1 : -1;
    }
    return a->start < b->start ? -1 : (a->start > b->start ? 1 : 0);
}

static int stPinchSegmentKey_compareP(const void *a, const void *b) {
    return stPinchSegmentKey_compare(a, b);
}

/*
 * The keys of a block's segments, sorted, into the run. The order is total (no two distinct segments
 * share a thread and start), so any sort gives the same order.
 */
static int64_t stPinchKeyRun_fills = 0; //blocks whose segments were read, for the caf timing log

int64_t stPinchSortedSegmentsCache_getBlockReads(void) {
    return __atomic_load_n(&stPinchKeyRun_fills, __ATOMIC_RELAXED);
}

static void stPinchKeyRun_fill(stPinchKeyRun *run, stPinchBlock *block) {
    int64_t n = 0;
    stPinchKeyRun_reserve(run, stPinchBlock_getDegree(block));
    stPinchSegmentKey *keys = run->keys;
    stPinchBlockIt it = stPinchBlock_getSegmentIterator(block);
    stPinchSegment *segment;
    while ((segment = stPinchBlockIt_getNext(&it)) != NULL) {
        keys[n].thread = segment->thread;
        keys[n].block = block;
        keys[n].start = segment->start;
        keys[n].orientation = stPinchSegment_orientation(segment);
        n++;
    }
    assert(n == stPinchBlock_getDegree(block));
    run->block = block;
    run->n = n;
    if (n > SMALL_SORT_SIZE) {
        qsort(keys, n, sizeof(stPinchSegmentKey), stPinchSegmentKey_compareP);
        return;
    }
    for (int64_t i = 1; i < n; i++) {
        stPinchSegmentKey key = keys[i];
        int64_t j = i;
        while (j > 0 && stPinchSegmentKey_compare(&keys[j - 1], &key) > 0) {
            keys[j] = keys[j - 1];
            j--;
        }
        keys[j] = key;
    }
}

static void stPinchKeyRun_merge(stPinchKeyRun *merged, const stPinchKeyRun *a, const stPinchKeyRun *b) {
    stPinchKeyRun_reserve(merged, a->n + b->n);
    int64_t i = 0, j = 0, k = 0;
    while (i < a->n && j < b->n) {
        merged->keys[k++] = stPinchSegmentKey_compare(&a->keys[i], &b->keys[j]) <= 0 ? a->keys[i++] : b->keys[j++];
    }
    while (i < a->n) {
        merged->keys[k++] = a->keys[i++];
    }
    while (j < b->n) {
        merged->keys[k++] = b->keys[j++];
    }
    merged->n = k;
}

/*
 * The keys of the segments of one or two blocks, sorted by thread and then coordinate, which is the
 * same order as sorting the union of the two sorted runs. The result lives in the cache (or in the
 * caller's stack run when there is no cache) until the next call.
 */
static const stPinchKeyRun *getSortedBlockSegmentKeys(stPinchBlock *block1, stPinchBlock *block2, stPinchSortedSegmentsCache *cache, stPinchSortedSegmentsCache *stackCache) {
    if (cache == NULL) {
        cache = stackCache;
        cache->runs[0].block = cache->runs[1].block = cache->merged.block = NULL;
        cache->mergedWith = NULL;
    }
    if (block2 == block1) {
        if (cache->runs[0].block == block1) {
            return &cache->runs[0];
        }
        if (cache->runs[1].block == block1) {
            return &cache->runs[1];
        }
        stPinchKeyRun_fill(&cache->runs[0], block1);
        cache->merged.block = NULL;
        return &cache->runs[0];
    }
    //the same pair, in either order, has the same merge
    if (cache->merged.block != NULL && ((cache->merged.block == block1 && cache->mergedWith == block2) || (cache->merged.block == block2 && cache->mergedWith == block1))) {
        return &cache->merged;
    }
    //keep whichever runs the pair reuses; fill the others
    stPinchKeyRun *run1 = NULL, *run2 = NULL;
    for (int64_t i = 0; i < 2; i++) {
        if (cache->runs[i].block == block1) {
            run1 = &cache->runs[i];
        } else if (cache->runs[i].block == block2) {
            run2 = &cache->runs[i];
        }
    }
    if (run1 == NULL) {
        run1 = run2 == &cache->runs[0] ? &cache->runs[1] : &cache->runs[0];
        stPinchKeyRun_fill(run1, block1);
    }
    if (run2 == NULL) {
        run2 = run1 == &cache->runs[0] ? &cache->runs[1] : &cache->runs[0];
        stPinchKeyRun_fill(run2, block2);
    }
    assert(run1 != run2 && run1->block == block1 && run2->block == block2);
    stPinchKeyRun_merge(&cache->merged, run1, run2);
    cache->merged.block = block1;
    cache->mergedWith = block2;
    return &cache->merged;
}

static inline bool stPinchSegmentKey_traverse5Prime(bool endOrientation, const stPinchSegmentKey *key) {
    return !(key->orientation ^ endOrientation); //stPinchEnd_traverse5Prime on the key
}

/*
 * A cache on the stack for a call made without one: its runs are freed on return.
 */
static void stackCache_init(stPinchSortedSegmentsCache *cache, stPinchSegmentKey *keys1, stPinchSegmentKey *keys2, stPinchSegmentKey *merged) {
    cache->runs[0].keys = keys1;
    cache->runs[1].keys = keys2;
    cache->merged.keys = merged;
    cache->runs[0].capacity = cache->runs[1].capacity = cache->merged.capacity = SEGMENT_BUFFER_SIZE;
    cache->runs[0].n = cache->runs[1].n = cache->merged.n = 0;
    cache->runs[0].heap = cache->runs[1].heap = cache->merged.heap = 0;
}

static void stackCache_free(stPinchSortedSegmentsCache *cache, stPinchSegmentKey *keys1, stPinchSegmentKey *keys2, stPinchSegmentKey *merged) {
    if (cache->runs[0].heap) {
        free(cache->runs[0].keys);
    }
    if (cache->runs[1].heap) {
        free(cache->runs[1].keys);
    }
    if (cache->merged.heap) {
        free(cache->merged.keys);
    }
}

bool stPinchEnd_hasSelfLoopWithRespectToOtherBlock2(stPinchEnd *end, stPinchBlock *otherBlock, stPinchSortedSegmentsCache *cache) {
    //Segments in end and otherEnd's blocks, sorted by thread and then coordinate.
    stPinchSegmentKey keys1[SEGMENT_BUFFER_SIZE], keys2[SEGMENT_BUFFER_SIZE], mergedKeys[SEGMENT_BUFFER_SIZE];
    stPinchSortedSegmentsCache stackCache;
    stackCache_init(&stackCache, keys1, keys2, mergedKeys);
    stPinchBlock *block = stPinchEnd_getBlock(end);
    bool endOrientation = stPinchEnd_getOrientation(end);
    const stPinchKeyRun *run = getSortedBlockSegmentKeys(block, otherBlock, cache, &stackCache);
    const stPinchSegmentKey *l = run->keys;
    int64_t n = run->n;
    bool selfLoop = 0;

    //Walk through list of segments
    for(int64_t i=1; i<n; i++) {
        const stPinchSegmentKey *s1 = &l[i-1];
        const stPinchSegmentKey *s2 = &l[i];
        //If there exists two successive segments in the same thread from block's end that are joined by an interstitial sequence,
        //without an intervening segment from otherEnd's block then we have identified a self-loop.
        if(s1->block == block && //same block
           s2->block == block && //same block
           s1->thread == s2->thread && //same thread
           !stPinchSegmentKey_traverse5Prime(endOrientation, s1) && //contiguous
           stPinchSegmentKey_traverse5Prime(endOrientation, s2) /*contiguous*/) {
            assert(s1->start + block->length <= s2->start);
            selfLoop = 1;
            break;
        }
    }
    if (cache == NULL) {
        stackCache_free(&stackCache, keys1, keys2, mergedKeys);
    }
    return selfLoop;
}

bool stPinchEnd_hasSelfLoopWithRespectToOtherBlock(stPinchEnd *end, stPinchBlock *otherBlock) {
    return stPinchEnd_hasSelfLoopWithRespectToOtherBlock2(end, otherBlock, NULL);
}

/*
 * The core of stPinchEnd_getSubSequenceLengthsConnectingEnds: calls lengthFn(length, extraArg) once per
 * connecting subsequence, in the same order the list version appended them.
 */
static void stPinchEnd_forEachSubSequenceLengthConnectingEnds(stPinchEnd *end, stPinchEnd *otherEnd,
        void (*lengthFn)(int64_t, void *), void *extraArg, stPinchSortedSegmentsCache *cache) {
    stPinchSegmentKey keys1[SEGMENT_BUFFER_SIZE], keys2[SEGMENT_BUFFER_SIZE], mergedKeys[SEGMENT_BUFFER_SIZE];
    stPinchSortedSegmentsCache stackCache;
    stackCache_init(&stackCache, keys1, keys2, mergedKeys);
    stPinchBlock *block = stPinchEnd_getBlock(end), *otherBlock = stPinchEnd_getBlock(otherEnd);
    bool endOrientation = stPinchEnd_getOrientation(end), otherEndOrientation = stPinchEnd_getOrientation(otherEnd);
    bool sameBlockOtherEnd = block == otherBlock && !stPinchEnd_equalsFn(end, otherEnd);
    const stPinchKeyRun *run = getSortedBlockSegmentKeys(block, otherBlock, cache, &stackCache);
    const stPinchSegmentKey *l = run->keys;
    int64_t n = run->n;

    //Walk through list of segments
    for(int64_t i=1; i<n; i++) {
        const stPinchSegmentKey *s1 = &l[i-1];
        const stPinchSegmentKey *s2 = &l[i];
        //If there exists two successive segments in different ends that are contigous add their length.
        if(s1->thread == s2->thread) { //same thread
            if(s1->block == block) { //case where first segment is from first block.
               if(s2->block == otherBlock && //right blocks
                   ((!stPinchSegmentKey_traverse5Prime(endOrientation, s1) && //contiguity, traverse 5 to 3 from end to otherEnd
                   stPinchSegmentKey_traverse5Prime(otherEndOrientation, s2)) ||
                   //second case of contiguity occurs when ends are opposite ends of same block, in which case we must consider
                   //traverse 5 to 4 from otherEnd to end
                   (sameBlockOtherEnd &&
                   !stPinchSegmentKey_traverse5Prime(otherEndOrientation, s1) &&
                   stPinchSegmentKey_traverse5Prime(endOrientation, s2)))) {
                   assert(s1->start + s1->block->length <= s2->start);
                   lengthFn(s2->start - (s1->start + s1->block->length), extraArg);
               }
            } else {
                assert(s1->block == otherBlock); //case where first segment is from other block.
                if(s2->block == block && //different blocks
                     !stPinchSegmentKey_traverse5Prime(otherEndOrientation, s1) &&
                     stPinchSegmentKey_traverse5Prime(endOrientation, s2)) { //contiguous
                    assert(s1->start + s1->block->length <= s2->start);
                    lengthFn(s2->start - (s1->start + s1->block->length), extraArg);
                }
            }
        }
    }
    if (cache == NULL) {
        stackCache_free(&stackCache, keys1, keys2, mergedKeys);
    }
}

static void appendLengthAsIntTuple(int64_t length, void *lengths) {
    stList_append(lengths, stIntTuple_construct1(length));
}

typedef struct _lengthBuffer {
    int64_t buffer[SEGMENT_BUFFER_SIZE];
    int64_t *lengths;
    int64_t n, capacity;
} LengthBuffer;

static void appendLengthToBuffer(int64_t length, void *extraArg) {
    LengthBuffer *b = extraArg;
    if (b->n == b->capacity) {
        int64_t *lengths = st_malloc(2 * b->capacity * sizeof(int64_t));
        memcpy(lengths, b->lengths, b->n * sizeof(int64_t));
        if (b->lengths != b->buffer) {
            free(b->lengths);
        }
        b->lengths = lengths;
        b->capacity *= 2;
    }
    b->lengths[b->n++] = length;
}

static int compareInt64(const void *a, const void *b) {
    int64_t i = *(const int64_t *) a, j = *(const int64_t *) b;
    return i < j ? -1 : (i > j ? 1 : 0);
}

static void sortInt64s(int64_t *values, int64_t n) {
    if (n > SMALL_SORT_SIZE) {
        qsort(values, n, sizeof(int64_t), compareInt64);
        return;
    }
    for (int64_t i = 1; i < n; i++) {
        int64_t value = values[i];
        int64_t j = i;
        while (j > 0 && values[j - 1] > value) {
            values[j] = values[j - 1];
            j--;
        }
        values[j] = value;
    }
}

int64_t stPinchEnd_getMedianSubSequenceLengthConnectingEnds2(stPinchEnd *end, stPinchEnd *otherEnd, stPinchSortedSegmentsCache *cache) {
    LengthBuffer b;
    b.lengths = b.buffer;
    b.n = 0;
    b.capacity = SEGMENT_BUFFER_SIZE;
    stPinchEnd_forEachSubSequenceLengthConnectingEnds(end, otherEnd, appendLengthToBuffer, &b, cache);
    int64_t median = -1;
    if (b.n > 0) {
        sortInt64s(b.lengths, b.n); //ascending, like stIntTuple_cmpFn on the list version
        median = b.lengths[b.n / 2];
    }
    if (b.lengths != b.buffer) {
        free(b.lengths);
    }
    return median;
}

int64_t stPinchEnd_getMedianSubSequenceLengthConnectingEnds(stPinchEnd *end, stPinchEnd *otherEnd) {
    return stPinchEnd_getMedianSubSequenceLengthConnectingEnds2(end, otherEnd, NULL);
}

stList *stPinchEnd_getSubSequenceLengthsConnectingEnds(stPinchEnd *end, stPinchEnd *otherEnd) {
    //List of lengths to return, in the order found.
    stList *lengths = stList_construct3(0, (void (*)(void *))stIntTuple_destruct);
    stPinchEnd_forEachSubSequenceLengthConnectingEnds(end, otherEnd, appendLengthAsIntTuple, lengths, NULL);
    return lengths;
}

static void merge3Prime(stPinchSegment *segment) {
    stPinchSegment *nSegment = segment->nSegment;
    assert(nSegment != NULL && nSegment != segment);
    stPinchThread_indexInvalidate(segment->thread);
    assert(stPinchSegment_block(nSegment) == NULL);
    assert(nSegment->nSegment != NULL);
    segment->nSegment = nSegment->nSegment;
    nSegment->nSegment->pSegment = segment;
    stPinchSegment_destruct(nSegment);
}

static void merge5Prime(stPinchSegment *segment) {
    stPinchSegment *pSegment = segment->pSegment;
    assert(pSegment != NULL && pSegment != segment);
    stPinchThread_indexInvalidate(segment->thread);
    assert(stPinchSegment_block(pSegment) == NULL);
    segment->pSegment = pSegment->pSegment;
    if (pSegment->pSegment != NULL) {
        pSegment->pSegment->nSegment = segment;
    } else {
        segment->thread->firstSegment = segment;
    }
    assert(pSegment->start < segment->start);
    segment->start = pSegment->start;
    stPinchSegment_destruct(pSegment);
}

static void stPinchBlock_detachForDeferredFree(stPinchBlock *block, stPinchThreadSet *ts) {
    stPinchBlockIt blockIt = stPinchBlock_getSegmentIterator(block);
    stPinchSegment *segment = stPinchBlockIt_getNext(&blockIt);
    if (segment != NULL) {
        stPinchThreadSet_noteThreadComponentChange(segment);
    }
    while (segment != NULL) {
        stPinchSegment *nSegment = stPinchBlockIt_getNext(&blockIt);
        connectBlockToSegment(segment, 0, NULL, NULL);
        segment = nSegment;
    }
    stPinchBlock_killEnds(block);
    block->degree = 0;
    block->headSegment = NULL;
    block->tailSegment = NULL;
    if (ts->deferredDeadCount == ts->deferredDeadCap) {
        ts->deferredDeadCap = ts->deferredDeadCap == 0 ? 1024 : ts->deferredDeadCap * 2;
        ts->deferredDeadBlocks = st_realloc(ts->deferredDeadBlocks, (size_t)ts->deferredDeadCap * sizeof(stPinchBlock *));
    }
    ts->deferredDeadBlocks[ts->deferredDeadCount++] = block;
}

void stPinchEnd_joinTrivialBoundary(stPinchEnd end) {
    stPinchSegment *segment = stPinchBlock_getFirst(end.block);
    assert(segment != NULL);
    bool _5PrimeTraversal = stPinchEnd_traverse5Prime(end.orientation, segment);
    segment = _5PrimeTraversal ? stPinchSegment_get5Prime(segment) : stPinchSegment_get3Prime(segment);
    assert(segment != NULL && stPinchSegment_getBlock(segment) != NULL && stPinchSegment_getBlock(segment) != end.block);
    stPinchBlock *deadBlock = stPinchSegment_getBlock(segment);
    end.block->length += stPinchBlock_getLength(deadBlock); //every segment absorbs its neighbour in that block
    stPinchThreadSet *ts = segment->thread->threadSet;
    if (ts != NULL && ts->deferJoinBlockFree) {
        stPinchBlock_detachForDeferredFree(deadBlock, ts);
    } else {
        stPinchBlock_destruct(deadBlock); //get rid of the old block
    }
    stPinchBlockIt segmentIt = stPinchBlock_getSegmentIterator(end.block);
    while ((segment = stPinchBlockIt_getNext(&segmentIt)) != NULL) {
        bool _5PrimeTraversal = stPinchEnd_traverse5Prime(end.orientation, segment);
        if (_5PrimeTraversal) {
            merge5Prime(segment);
        } else {
            merge3Prime(segment);
        }
    }
}

//stPinch

void stPinch_fillOut(stPinch *pinch, int64_t name1, int64_t name2, int64_t start1, int64_t start2, int64_t length, bool strand) {
    pinch->name1 = name1;
    pinch->name2 = name2;
    pinch->start1 = start1;
    pinch->start2 = start2;
    pinch->length = length;
    pinch->strand = strand;
}

stPinch *stPinch_construct(int64_t name1, int64_t name2, int64_t start1, int64_t start2, int64_t length, bool strand) {
    stPinch *pinch = st_malloc(sizeof(stPinch));
    stPinch_fillOut(pinch, name1, name2, start1, start2, length, strand);
    return pinch;
}

stPinch stPinch_constructStatic(int64_t name1, int64_t name2, int64_t start1, int64_t start2, int64_t length, bool strand) {
    stPinch pinch;
    stPinch_fillOut(&pinch, name1, name2, start1, start2, length, strand);
    return pinch;
}

void stPinch_destruct(stPinch *pinch) {
    free(pinch);
}

//stPinchInterval

void stPinchInterval_fillOut(stPinchInterval *pinchInterval, int64_t name, int64_t start, int64_t length, void *label) {
    pinchInterval->name = name;
    pinchInterval->start = start;
    pinchInterval->length = length;
    pinchInterval->label = label;
}

stPinchInterval stPinchInterval_constructStatic(int64_t name, int64_t start, int64_t length, void *label) {
    stPinchInterval interval;
    stPinchInterval_fillOut(&interval, name, start, length, label);
    return interval;
}

stPinchInterval *stPinchInterval_construct(int64_t name, int64_t start, int64_t length, void *label) {
    stPinchInterval *interval = st_malloc(sizeof(stPinchInterval));
    stPinchInterval_fillOut(interval, name, start, length, label);
    return interval;
}

int64_t stPinchInterval_getName(stPinchInterval *pinchInterval) {
    return pinchInterval->name;
}

int64_t stPinchInterval_getStart(stPinchInterval *pinchInterval) {
    return pinchInterval->start;
}

int64_t stPinchInterval_getLength(stPinchInterval *pinchInterval) {
    return pinchInterval->length;
}

void *stPinchInterval_getLabel(stPinchInterval *pinchInterval) {
    return pinchInterval->label;
}

void stPinchInterval_destruct(stPinchInterval *pinchInterval) {
    free(pinchInterval);
}

void stPinchThreadSet_getLabelIntervalsP2(stPinchThread *thread, stSortedSet *pinchIntervals, int64_t start, void *label) {
    int64_t end = stPinchThread_getLength(thread) + stPinchThread_getStart(thread);
    if (start < end) {
        stSortedSet_insert(pinchIntervals, stPinchInterval_construct(stPinchThread_getName(thread), start, end - start, label));
    }
}

void stPinchThreadSet_getLabelIntervalsP(stPinchThread *thread, stSortedSet *pinchIntervals) {
    stPinchSegment *segment = stPinchThread_getFirst(thread);
    if (segment == NULL) {
        return;
    }
    int64_t start = stPinchSegment_getStart(segment);
    void *label = NULL;
    do {
        stPinchBlock *block;
        while ((block = stPinchSegment_getBlock(segment)) == NULL) {
            segment = stPinchSegment_get3Prime(segment);
            if (segment == NULL) {
                stPinchThreadSet_getLabelIntervalsP2(thread, pinchIntervals, start, label);
                return;
            }
        }
        stPinchEnd *pinchEnd = stPinchBlock_getEnd(block, !stPinchSegment_getBlockOrientation(segment));
        assert(pinchEnd != NULL);
        void *label2 = stPinchEnd_getComponent(pinchEnd);
        assert(label2 != NULL);
        if (label == NULL) {
            label = stPinchEnd_getComponent(stPinchEnd_getOtherEnd(pinchEnd));
            assert(label != NULL);
        }
        assert(label == stPinchEnd_getComponent(stPinchEnd_getOtherEnd(pinchEnd)));
        if (label != label2) {
            int64_t end = stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) / 2;
            if (start < end) {
                stSortedSet_insert(pinchIntervals, stPinchInterval_construct(stPinchThread_getName(thread), start, end - start, label));
            }
            start = end;
            label = label2;
        }
        segment = stPinchSegment_get3Prime(segment);
    } while (segment != NULL);
    stPinchThreadSet_getLabelIntervalsP2(thread, pinchIntervals, start, label);
}

stSortedSet *stPinchThreadSet_getLabelIntervals(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    stSortedSet *pinchIntervals = stSortedSet_construct3((int(*)(const void *, const void *)) stPinchInterval_compareFunction,
            (void(*)(void *)) stPinchInterval_destruct);
    stPinchThread *thread;
    stPinchThreadSetIt threadIt = stPinchThreadSet_getIt(threadSet);
    while ((thread = stPinchThreadSetIt_getNext(&threadIt))) {
        stPinchThreadSet_getLabelIntervalsP(thread, pinchIntervals);
    }
    return pinchIntervals;
}

static inline int cmp64s(int64_t i, int64_t j) {
    return i > j ? 1 : (i < j ? -1 : 0);
}

int stPinchInterval_compareFunction(const stPinchInterval *interval1, const stPinchInterval *interval2) {
    int i = cmp64s(interval1->name, interval2->name);
    if (i != 0) {
        return i;
    }
    i = cmp64s(interval1->start, interval2->start);
    if (i != 0) {
        return i;
    }
    return cmp64s(interval2->length, interval1->length);
}

stPinchInterval *stPinchIntervals_getInterval(stSortedSet *pinchIntervals, int64_t name, int64_t position) {
    stPinchInterval interval;
    stPinchInterval_fillOut(&interval, name, position, 1, NULL);
    stPinchInterval *interval2 = stSortedSet_searchLessThanOrEqual(pinchIntervals, &interval);
    if (interval2 == NULL || stPinchInterval_getName(interval2) != name || stPinchInterval_getStart(interval2) + stPinchInterval_getLength(
            interval2) <= position) {
        return NULL;
    }
    assert(stPinchInterval_getStart(interval2) <= position);
    assert(stPinchInterval_getStart(interval2) + stPinchInterval_getLength(interval2) > position);
    return interval2;
}

static void buildFlatIntervalsForThread(stPinchThread *thread, stPinchFlatThreadIntervals *out) {
    stPinchSegment *segment = stPinchThread_getFirst(thread);
    if (segment == NULL) {
        out->items = NULL;
        out->count = 0;
        return;
    }
    int64_t cap = 16;
    int64_t cnt = 0;
    stPinchFlatInterval *arr = st_malloc((size_t)cap * sizeof(stPinchFlatInterval));
    int64_t start = stPinchSegment_getStart(segment);
    void *label = NULL;
    int64_t threadEnd = stPinchThread_getLength(thread) + stPinchThread_getStart(thread);
    do {
        stPinchBlock *block;
        while ((block = stPinchSegment_getBlock(segment)) == NULL) {
            segment = stPinchSegment_get3Prime(segment);
            if (segment == NULL) {
                if (start < threadEnd) {
                    if (cnt == cap) {
                        cap *= 2;
                        arr = st_realloc(arr, (size_t)cap * sizeof(stPinchFlatInterval));
                    }
                    arr[cnt].start = start;
                    arr[cnt].length = threadEnd - start;
                    arr[cnt].label = label;
                    cnt++;
                }
                out->items = arr;
                out->count = cnt;
                return;
            }
        }
        stPinchEnd *pinchEnd = stPinchBlock_getEnd(block, !stPinchSegment_getBlockOrientation(segment));
        assert(pinchEnd != NULL);
        void *label2 = stPinchEnd_getComponent(pinchEnd);
        assert(label2 != NULL);
        if (label == NULL) {
            label = stPinchEnd_getComponent(stPinchEnd_getOtherEnd(pinchEnd));
            assert(label != NULL);
        }
        assert(label == stPinchEnd_getComponent(stPinchEnd_getOtherEnd(pinchEnd)));
        if (label != label2) {
            int64_t end = stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) / 2;
            if (start < end) {
                if (cnt == cap) {
                    cap *= 2;
                    arr = st_realloc(arr, (size_t)cap * sizeof(stPinchFlatInterval));
                }
                arr[cnt].start = start;
                arr[cnt].length = end - start;
                arr[cnt].label = label;
                cnt++;
            }
            start = end;
            label = label2;
        }
        segment = stPinchSegment_get3Prime(segment);
    } while (segment != NULL);
    if (start < threadEnd) {
        if (cnt == cap) {
            cap *= 2;
            arr = st_realloc(arr, (size_t)cap * sizeof(stPinchFlatInterval));
        }
        arr[cnt].start = start;
        arr[cnt].length = threadEnd - start;
        arr[cnt].label = label;
        cnt++;
    }
    out->items = arr;
    out->count = cnt;
}

stPinchFlatIntervals *stPinchThreadSet_constructFlatLabelIntervals(stPinchThreadSet *threadSet) {
    assert(threadSet->endRecords != NULL);
    const int64_t nThreads = stList_length(threadSet->threads);
    stPinchFlatIntervals *res = st_malloc(sizeof(stPinchFlatIntervals));
    res->numThreads = nThreads;
    res->threads = nThreads > 0 ? st_calloc((size_t)nThreads, sizeof(stPinchFlatThreadIntervals)) : NULL;
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 1) if(nThreads >= 2 && stPinch_canParallel())
#endif
    for (int64_t ti = 0; ti < nThreads; ti++) {
        buildFlatIntervalsForThread(stList_get(threadSet->threads, ti), &res->threads[ti]);
    }
    return res;
}

const stPinchFlatInterval *stPinchFlatIntervals_getInterval(const stPinchFlatIntervals *intervals,
                                                            int64_t threadIndex,
                                                            int64_t position) {
    if (threadIndex < 0 || threadIndex >= intervals->numThreads) return NULL;
    const stPinchFlatThreadIntervals *ti = &intervals->threads[threadIndex];
    if (ti->count <= 0) return NULL;
    if (position < ti->items[0].start) return NULL;
    int64_t lo = 0, hi = ti->count - 1;
    while (lo < hi) {
        int64_t mid = lo + (hi - lo + 1) / 2;
        if (ti->items[mid].start <= position) {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    const stPinchFlatInterval *iv = &ti->items[lo];
    if (iv->start > position || iv->start + iv->length <= position) {
        return NULL;
    }
    return iv;
}

void stPinchFlatIntervals_destruct(stPinchFlatIntervals *intervals) {
    if (intervals == NULL) return;
    for (int64_t ti = 0; ti < intervals->numThreads; ti++) {
        free(intervals->threads[ti].items);
    }
    free(intervals->threads);
    free(intervals);
}

//Random pinch graph generation, used for testing

static void getRandomPosition(stPinchThreadSet *threadSet, stPinchThread **thread, int64_t *position, bool *strand) {
    *thread = st_randomChoice(threadSet->threads);
    *position = st_randomInt(stPinchThread_getStart(*thread), stPinchThread_getStart(*thread) + stPinchThread_getLength(*thread));
    *strand = st_random() > 0.5;
}

stPinch stPinchThreadSet_getRandomPinch(stPinchThreadSet *threadSet) {
    stPinchThread *thread1, *thread2;
    int64_t start1, start2;
    bool strand1, strand2;
    getRandomPosition(threadSet, &thread1, &start1, &strand1);
    getRandomPosition(threadSet, &thread2, &start2, &strand2);
    int64_t i = stPinchThread_getStart(thread1) + stPinchThread_getLength(thread1) - start1;
    int64_t j = stPinchThread_getStart(thread2) + stPinchThread_getLength(thread2) - start2;
    assert(i >= 0 && j >= 0);
    i = i > j ? j : i;
    int64_t length = i == 0 ? 0 : st_randomInt(0, i);
    stPinch pinch = stPinch_constructStatic(stPinchThread_getName(thread1), stPinchThread_getName(thread2), start1, start2, length, strand1 == strand2);
    return pinch;
}

stPinchThreadSet *stPinchThreadSet_getRandomEmptyGraph() {
    stPinchThreadSet *threadSet = stPinchThreadSet_construct();
    int64_t randomThreadNumber = st_randomInt(2, 10);
    for (int64_t threadIndex = 0; threadIndex < randomThreadNumber; threadIndex++) {
        int64_t start = st_randomInt(1, 100);
        int64_t length = st_randomInt(1, 100);
        int64_t threadName = threadIndex + 4;
        stPinchThreadSet_addThread(threadSet, threadName, start, length);
    }
    return threadSet;
}

stPinchThreadSet *stPinchThreadSet_getRandomGraph() {
    stPinchThreadSet *threadSet = stPinchThreadSet_getRandomEmptyGraph();
    //Randomly push them together, updating both sets, and checking that set of alignments is what we expect
    while (st_random() > 0.05) {
        stPinch pinch = stPinchThreadSet_getRandomPinch(threadSet);
        stPinchThread_pinch(stPinchThreadSet_getThread(threadSet, pinch.name1), stPinchThreadSet_getThread(threadSet, pinch.name2),
                pinch.start1, pinch.start2, pinch.length, pinch.strand);
    }
    return threadSet;
}

static void stPinchThread_filterPinchPositiveStrandP(stPinchSegment **segment1, stPinchSegment **segment2, int64_t start1, int64_t start2, int64_t *offset) {
    int64_t i = stPinchSegment_getStart(*segment1) + stPinchSegment_getLength(*segment1) - start1;
    int64_t j = stPinchSegment_getStart(*segment2) + stPinchSegment_getLength(*segment2) - start2;
    if(i == j) {
        *offset = i;
        *segment1 = stPinchSegment_get3Prime(*segment1);
        *segment2 = stPinchSegment_get3Prime(*segment2);
    }
    else if (i < j) {
        *offset = i;
        *segment1 = stPinchSegment_get3Prime(*segment1);
    } else {
        *offset = j;
        *segment2 = stPinchSegment_get3Prime(*segment2);
    }
}

static void stPinchThread_filterPinchPositiveStrand(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2,
        int64_t length, bool(*filterFn)(stPinchSegment *, stPinchSegment *, void *), void *extraArg) {
    stPinchSegment *segment1 = stPinchThread_getSegment(thread1, start1);
    stPinchSegment *segment2 = stPinchThread_getSegment(thread2, start2);
    int64_t offset = 0;
    while (offset < length) {
        assert(segment1 != NULL);
        assert(segment2 != NULL);
        if (filterFn(segment1, segment2, extraArg)) {
            stPinchThread_filterPinchPositiveStrandP(&segment1, &segment2, start1, start2, &offset);
        } else {
            int64_t start = offset;
            stPinchSegment *s1 = segment1;
            stPinchThread_filterPinchPositiveStrandP(&segment1, &segment2, start1, start2, &offset);
            assert(offset - start > 0);
            if(offset > length) {
                stPinchThread_pinchPositive2(s1, thread2, start1 + start, start2 + start, length - start);
                break;
            }
            else {
                stPinchThread_pinchPositive2(s1, thread2, start1 + start, start2 + start, offset - start);
            }
            segment1 = stPinchThread_getSegment(thread1, start1 + offset);
            segment2 = stPinchThread_getSegment(thread2, start2 + offset);
        }
    }
}

static void stPinchThread_filterPinchNegativeStrandP(stPinchSegment **segment1, stPinchSegment **segment2,
                                                     int64_t start1, int64_t end2, int64_t *offset) {
    int64_t i = stPinchSegment_getStart(*segment1) + stPinchSegment_getLength(*segment1) - start1;
    int64_t j = end2 - stPinchSegment_getStart(*segment2);
    if(i == j) {
        *offset = i;
        *segment1 = stPinchSegment_get3Prime(*segment1);
        *segment2 = stPinchSegment_get5Prime(*segment2);
    }
    else if (i < j) {
        *offset = i;
        *segment1 = stPinchSegment_get3Prime(*segment1);
    } else {
        *offset = j;
        *segment2 = stPinchSegment_get5Prime(*segment2);
    }
}

static void stPinchThread_filterPinchNegativeStrand(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2,
        int64_t length, bool(*filterFn)(stPinchSegment *, stPinchSegment *, void *), void *extraArg) {
    stPinchSegment *segment1 = stPinchThread_getSegment(thread1, start1);
    stPinchSegment *segment2 = stPinchThread_getSegment(thread2, start2 + length - 1);
    int64_t offset = 0;
    while  (offset < length) {
        assert(segment1 != NULL);
        assert(segment2 != NULL);
        if (filterFn(segment1, segment2, extraArg)) {
            stPinchThread_filterPinchNegativeStrandP(&segment1, &segment2, start1, start2 + length, &offset);
        } else {
            int64_t start = offset;
            stPinchSegment *s1 = segment1;
            stPinchThread_filterPinchNegativeStrandP(&segment1, &segment2, start1, start2 + length, &offset);
            assert(offset - start > 0);
            if (offset > length) {
                stPinchThread_pinchNegative2(s1, thread2, start1 + start, start2, length - start);
                break;
            }
            else {
                stPinchThread_pinchNegative2(s1, thread2, start1 + start, start2 + length - offset, offset - start);
            }
            segment1 = stPinchThread_getSegment(thread1, start1 + offset);
            segment2 = stPinchThread_getSegment(thread2, start2 + length - 1 - offset);
        }
    }
}

void stPinchThread_filterPinch(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2,
        int64_t length, bool strand2, bool(*filterFn)(stPinchSegment *, stPinchSegment *, void *), void *extraArg) {
    if(strand2) {
        stPinchThread_filterPinchPositiveStrand(thread1, thread2, start1, start2, length, filterFn, extraArg);
    }
    else {
        stPinchThread_filterPinchNegativeStrand(thread1, thread2, start1, start2, length, filterFn, extraArg);
    }
}

// Ability to undo a pinch. This is a fairly nasty problem--this is
// the best solution I could come up with. Requires a lot of
// allocation/deallocation which slows things down, unfortunately. I
// think that's more or less unavoidable.

// The general strategy for doing pinch undos is to iterate along one
// of the regions being pinched and take a snapshot of the blocks
// before the pinch was applied. Then, if asked to undo the pinch,
// simply partition the blocks involved. Note that this can leave
// extra trivial boundaries relative to before the pinch was applied,
// or degree-1 blocks present before the pinch may be removed,
// although the alignment relationships will be the same.
typedef struct {
    uint64_t degree;
    stPinchInterval *refInterval; // interval of ref (thread1) segment in the pinch region
    stPinchInterval *head; // interval of first segment in the block
    stPinchInterval *tail; // interval of last segment in the block
    uint64_t numSupportingHomologies; // number of supporting homologies in the block.
} stPinchUndoBlock;

struct _stPinchUndo {
    stPinch *pinchToUndo; // Pinch that this was created to undo.
    stList *blocks1; // Saved blocks from before the pinch, in the
                     // + order on thread1. Blocks appear
                     // twice if there's a self-alignment.
    stList *blocks2; // Saved blocks from thread2, in thread order.
};

static stPinchUndoBlock *stPinchUndoBlock_construct(stPinchBlock *block, stPinchSegment *refSegment) {
    stPinchUndoBlock *ret = calloc(1, sizeof(stPinchUndoBlock));
    ret->degree = stPinchBlock_getDegree(block);
    ret->head = stPinchInterval_construct(stPinchSegment_getName(block->headSegment),
                                          stPinchSegment_getStart(block->headSegment),
                                          stPinchSegment_getLength(block->headSegment),
                                          NULL);
    ret->tail = stPinchInterval_construct(stPinchSegment_getName(block->tailSegment),
                                          stPinchSegment_getStart(block->tailSegment),
                                          stPinchSegment_getLength(block->tailSegment),
                                          NULL);
    ret->refInterval = stPinchInterval_construct(stPinchSegment_getName(refSegment),
                                          stPinchSegment_getStart(refSegment),
                                          stPinchSegment_getLength(refSegment),
                                          NULL);
    ret->numSupportingHomologies = stPinchBlock_getNumSupportingHomologies(block);
    return ret;
}

static stPinchUndoBlock *stPinchUndoBlock_construct2(stPinchSegment *segment) {
    stPinchUndoBlock *ret = calloc(1, sizeof(stPinchUndoBlock));
    ret->degree = 1;
    ret->head = stPinchInterval_construct(stPinchSegment_getName(segment),
                                          stPinchSegment_getStart(segment),
                                          stPinchSegment_getLength(segment),
                                          NULL);
    ret->tail = ret->head;
    ret->refInterval = ret->head;
    ret->numSupportingHomologies = 0;
    return ret;
}

static void stPinchUndoBlock_destruct(stPinchUndoBlock *undoBlock) {
    stPinchInterval_destruct(undoBlock->head);
    if (undoBlock->head != undoBlock->tail) {
        stPinchInterval_destruct(undoBlock->tail);
    }
    if (undoBlock->refInterval != undoBlock->head && undoBlock->refInterval != undoBlock->tail) {
        stPinchInterval_destruct(undoBlock->refInterval);
    }
    free(undoBlock);
}

// Iterate along the thread, making a copy of sorts of all the blocks we see.
static void stPinchThread_prepareUndoP(stPinchThread *thread, int64_t start, int64_t length, stList *blocks) {
    if (length == 0) {
        // A zero-length pinch can't affect the graph, so we don't
        // need to save any undo blocks.
        return;
    }
    stPinchSegment *segment = stPinchThread_getSegment(thread, start);
    assert(segment != NULL);

    while (segment != NULL && stPinchSegment_getStart(segment) < start + length) {
        stPinchBlock *block = stPinchSegment_getBlock(segment);
        stPinchUndoBlock *undoBlock;
        if (block == NULL) {
            undoBlock = stPinchUndoBlock_construct2(segment);
        } else {
            undoBlock = stPinchUndoBlock_construct(block, segment);
        }
        stList_append(blocks, undoBlock);
        segment = stPinchSegment_get3Prime(segment);
    }
}

stPinchUndo *stPinchThread_prepareUndo(stPinchThread *thread1, stPinchThread *thread2, int64_t start1, int64_t start2, int64_t length, bool strand2) {
    stPinchUndo *ret = malloc(sizeof(stPinchUndo));
    ret->blocks1 = stList_construct3(0, (void (*)(void *)) stPinchUndoBlock_destruct);
    ret->blocks2 = stList_construct3(0, (void (*)(void *)) stPinchUndoBlock_destruct);
    ret->pinchToUndo = stPinch_construct(stPinchThread_getName(thread1),
                                         stPinchThread_getName(thread2),
                                         start1, start2, length, strand2);

    stPinchThread_prepareUndoP(thread1, start1, length, ret->blocks1);
    stPinchThread_prepareUndoP(thread2, start2, length, ret->blocks2);
    return ret;
}

static bool stPinchInterval_containsSegment(stPinchInterval *interval, stPinchSegment *segment) {
    return stPinchInterval_getName(interval) == stPinchSegment_getName(segment)
        && stPinchInterval_getStart(interval) <= stPinchSegment_getStart(segment)
        && stPinchInterval_getStart(interval) + stPinchInterval_getLength(interval) >= stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment);
}

#ifndef NDEBUG
static bool stPinchBlock_check(stPinchBlock *block) {
    stPinchSegment *segment = block->headSegment;
    int64_t i = 0;
    while (segment->nBlockSegment != NULL) {
        segment = segment->nBlockSegment;
        i++;
    }
    if (i != block->degree - 1) { 
        return false;
    }
    if (segment != block->tailSegment) {
        return false;
    }
    return true;
}
#endif

static stPinchBlock *splitBlockUsingUndoBlock(stPinchBlock *block, stPinchSegment *refSegment,
                                              stPinchUndoBlock *undoBlock) {
    if (stPinchBlock_getDegree(block) == undoBlock->degree) {
        // This block was already undone at some point.
        return NULL;
    }

    stPinchSegment *segment = block->headSegment;
    stPinchSegment *prevSegment = NULL;
    int64_t i = 0;
    do {
        if (stPinchInterval_containsSegment(undoBlock->head, segment)) {
            // Contiguous region representing the old block. (There
            // may be multiple subregions of the old block in this
            // block. We just take out one at a time for each thread1
            // segment. Everything will work out fine unless the
            // block's been reordered.)

            // Scan ahead and check that the reference segment is in
            // this block. If not, don't split it.
            bool refSegmentPresent = false;
            stPinchSegment *tmpSeg = segment;
            stPinchSegment *tmpPrevSeg;
            do {
                if (tmpSeg == refSegment) {
                    refSegmentPresent = true;
                    break;
                }
                tmpPrevSeg = tmpSeg;
                tmpSeg = tmpSeg->nBlockSegment;
            } while (tmpSeg != NULL && !stPinchInterval_containsSegment(undoBlock->tail, tmpPrevSeg));

            if (!refSegmentPresent) {
                i++;
                prevSegment = segment;
                continue;
            }

            int64_t endi = i + undoBlock->degree;
            stPinchBlock *newBlock = st_calloc(1, sizeof(stPinchBlock));
            stPinchThreadSet_noteBlockOrderChange(segment);
            stPinchBlock_setModifiedFlag(newBlock, 1); // Mark the newly created block as modified
            stPinchBlock_setModifiedFlag(block, 1); // Mark the old block as modified
            newBlock->headSegment = segment;
            newBlock->length = block->length;
            while (i < endi) {
                stPinchSegment_setBlockAndOrientation(segment, newBlock, stPinchSegment_orientation(segment));
                i++;
                if (i < endi) {
                    segment = segment->nBlockSegment;
                    assert(segment != NULL);
                }
            }

            // After that loop, segment is the tail segment of the new
            // block and prevSegment is still the segment before the
            // head segment.
            assert(stPinchInterval_containsSegment(undoBlock->tail, segment));

            newBlock->tailSegment = segment;
            if (prevSegment == NULL) {
                // The new block we're extracting used to be at the
                // head of this block.
                block->headSegment = segment->nBlockSegment;
            } else {
                prevSegment->nBlockSegment = segment->nBlockSegment;
            }
            if (segment->nBlockSegment == NULL) {
                block->tailSegment = prevSegment;
            }
            segment->nBlockSegment = NULL;
            newBlock->degree = undoBlock->degree;
            assert(stPinchBlock_check(newBlock));
            block->degree -= newBlock->degree;
            assert(stPinchBlock_check(block));
            newBlock->numSupportingHomologies = undoBlock->numSupportingHomologies;
            block->numSupportingHomologies -= newBlock->numSupportingHomologies + 1;

            return newBlock;
        }
        i++;
        prevSegment = segment;
    } while ((segment = segment->nBlockSegment) != NULL);

    return NULL;
}

static void stPinchThreadSet_undoPinchP(stPinchThread *thread, int64_t start, int64_t length, stList *blocks) {
    if (stList_length(blocks) == 0) {
        // Nothing to undo.
        return;
    }

    stPinchSegment *segment = stPinchThread_getSegment(thread, start);
    int64_t i = 0;
    stPinchUndoBlock *undoBlock = stList_get(blocks, i);
    while (segment != NULL && stPinchSegment_getStart(segment) < start + length) {
        if (stPinchSegment_getStart(segment) < start) {
            stPinchSegment_split(segment, start - 1);
            segment = stPinchSegment_get3Prime(segment);
        }
        if (stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) > start + length) {
            stPinchSegment_split(segment, start + length - 1);
        }
        assert(stPinchSegment_getStart(segment) >= start);
        assert(stPinchSegment_getStart(segment) + stPinchSegment_getLength(segment) <= start + length);

        // Fast-forward to the proper undo block.
        while (stList_length(blocks) != i + 1 && !stPinchInterval_containsSegment(undoBlock->refInterval, segment)) {
            i++;
            undoBlock = stList_get(blocks, i);
        }

        stPinchBlock *block = stPinchSegment_getBlock(segment);
        if (block == NULL) {
            segment = stPinchSegment_get3Prime(segment);
            continue;
        }

        stPinchBlock *newBlock = splitBlockUsingUndoBlock(block, segment, undoBlock);

        // We don't know if there were degree-1 blocks before, but
        // they don't affect the alignment relationships, so we remove
        // any degree-1 blocks.
        if (newBlock != NULL && stPinchBlock_getDegree(newBlock) == 1) {
            stPinchBlock_destruct(newBlock);
        }
        if (stPinchBlock_getDegree(block) == 1) {
            stPinchBlock_destruct(block);
        }
        segment = stPinchSegment_get3Prime(segment);
    }
}

void stPinchThreadSet_undoPinch(stPinchThreadSet *threadSet, stPinchUndo *undo) {
    stPinchThreadSet_undoPinchP(stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name1),
                                undo->pinchToUndo->start1, undo->pinchToUndo->length, undo->blocks1);
    stPinchThreadSet_undoPinchP(stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name2),
                                undo->pinchToUndo->start2, undo->pinchToUndo->length, undo->blocks2);
}

void stPinchThreadSet_partiallyUndoPinch(stPinchThreadSet *threadSet, stPinchUndo *undo, int64_t offset, int64_t length) {
    if (length == 0) {
        // Nothing to undo.
        return;
    }
    stPinchThreadSet_undoPinchP(stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name1),
                                undo->pinchToUndo->start1 + offset, length, undo->blocks1);
    if (undo->pinchToUndo->strand) {
        stPinchThreadSet_undoPinchP(stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name2),
                                    undo->pinchToUndo->start2 + offset, length, undo->blocks2);
    } else {
        stPinchThreadSet_undoPinchP(stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name2),
                                    undo->pinchToUndo->start2 + undo->pinchToUndo->length - offset - length,
                                    length, undo->blocks2);
    }
}

static bool stPinchUndo_findOffsetForBlockP(stList *blocks, stPinchBlock *block,
                                            stPinchThread *thread, int64_t start,
                                            int64_t length, stPinch *pinch,
                                            int64_t *undoOffset, int64_t *undoLength) {
    stPinchSegment *segment = stPinchThread_getSegment(thread, start);
    int64_t i = 0;
    stPinchUndoBlock *undoBlock = stList_get(blocks, i);
    while (segment != NULL && stPinchSegment_getStart(segment) < start + length) {
        if (stPinchSegment_getBlock(segment) == block) {
            // Fast-forward to the proper undo block.
            while (stList_length(blocks) != i && !stPinchInterval_containsSegment(undoBlock->refInterval, segment)) {
                i++;
                undoBlock = stList_get(blocks, i);
            }
            if (stPinchBlock_getDegree(block) != undoBlock->degree) {
                if (stPinchSegment_getName(segment) == pinch->name1 && stPinchSegment_getStart(segment) >= pinch->start1 && stPinchSegment_getStart(segment) < pinch->start1 + pinch->length) {
                    *undoOffset = stPinchSegment_getStart(segment) - pinch->start1;
                } else {
                    if (pinch->strand) {
                        *undoOffset = stPinchSegment_getStart(segment) - pinch->start2;
                    } else {
                        *undoOffset = pinch->start2 + pinch->length - stPinchSegment_getStart(segment) - stPinchSegment_getLength(segment);
                    }
                }
                *undoLength = stPinchSegment_getLength(segment);
                return true;
            }
        }
        segment = stPinchSegment_get3Prime(segment);
    }
    return false;
}

bool stPinchUndo_findOffsetForBlock(stPinchUndo *undo, stPinchThreadSet *threadSet,
                                    stPinchBlock *block, int64_t *undoOffset,
                                    int64_t *undoLength) {
    // Could possibly go through block and look for segments that
    // could be undone rather than going through each thread's
    // region. The runtime is more predictable the way it's done now
    // though.
    if (stPinchUndo_findOffsetForBlockP(undo->blocks1, block,
                                        stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name1),
                                        undo->pinchToUndo->start1, undo->pinchToUndo->length,
                                        undo->pinchToUndo, undoOffset, undoLength)) {
        return true;
    }
    if (stPinchUndo_findOffsetForBlockP(undo->blocks2, block,
                                        stPinchThreadSet_getThread(threadSet, undo->pinchToUndo->name2),
                                        undo->pinchToUndo->start2, undo->pinchToUndo->length,
                                        undo->pinchToUndo, undoOffset, undoLength)) {
        return true;
    }
    return false;
}

void stPinchUndo_destruct(stPinchUndo *undo) {
    stPinch_destruct(undo->pinchToUndo);
    stList_destruct(undo->blocks1);
    stList_destruct(undo->blocks2);
    free(undo);
}
