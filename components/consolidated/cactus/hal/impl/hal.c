#include <ctype.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

#include "cactus.h"
#include "sonLib.h"
#include "recursiveThreadBuilder.h"

static Name globalReferenceEventName;

/*
 * Hal encodes a hierarchical alignment format.
 * Cactus outputs a text file that can be loaded into hal.
 * .c2h is as follows.
 *
 * sequence :
 *      sequenceLine segmentLines
 *
 * #Specifies a sequence
 * sequenceLine :
 *      "s\t'eventHeader'\t'sequenceHeader'\tisBottom\n"
 *
 * #Name taken from newick tree
 * eventHeader :
 *      string
 *
 * #Everything after the '>' in a fasta header,
 * sequenceHeader :
 *      string
 *
 * #Tells you is it is a bottom sequence, is 1 if so.
 * isBottom :
 *      0
 *      1
 *
 * #List of segment lines
 * segmentLines :
 *      segmentLine
 *      segmentLine segmentLines
 *
 * #Definition of a segment
 * segmentLine :
 *      bottomSegment
 *      topSegment
 *
 * #If the isBottom field is 1 then all segments will be bottom segments in the sequence
 * bottomSegment :
 *      "a\tsegmentName\tstart\tlength\n"
 *
 * #Conversely, if the isBottom field is 0 then all segments will be top segments in the sequence
 * topSegment :
 *      #If it has a parent
 *      "a\tstart\tlength\tparentSegment\talignmentOrientation\n"
 *      #If it was an insertion
 *      "a\tstart\tlength\n"
 *
 * #Start coordinate of segment
 * start :
 *      integer >= 0
 *
 * #Length of a segment
 * length :
 *      integer >= 1
 *
 * #Segment name
 * segmentName :
 *      integer >= 0
 *
 * #Name of segment to which it aligns
 * parentSegment :
 *      segmentName
 *
 * alignmentOrientation :
 *      0
 *      1
 */

static void writeSequenceHeader(FILE *fileHandle, Sequence *sequence) {
    //s eventName sequenceName isBottom
    Event *event = sequence_getEvent(sequence);
    assert(event != NULL);
    assert(event_getHeader(event) != NULL);
    assert(sequence_getHeader(sequence) != NULL);
    fprintf(fileHandle, "s\t'%s'\t'%s'\t%i\n", event_getHeader(event), sequence_getHeader(sequence),
            event_getName(event) == globalReferenceEventName);
}

static inline char *halAppendInt64(char *dst, int64_t val) {
    char tmp[24];
    uint64_t u;
    if (val < 0) {
        *dst++ = '-';
        u = (uint64_t)(-(val + 1)) + 1ULL;
    } else {
        u = (uint64_t)val;
    }
    int n = 0;
    do {
        tmp[n++] = (char)('0' + (u % 10ULL));
        u /= 10ULL;
    } while (u > 0);
    while (n > 0) {
        *dst++ = tmp[--n];
    }
    return dst;
}

static inline size_t formatTerminalAdjacencyBuf(Cap *cap, char *buf) {
    Cap *adjacentCap = cap_getAdjacency(cap);
    assert(adjacentCap != NULL);
    int64_t adjacencyLength = cap_getCoordinate(adjacentCap) - cap_getCoordinate(cap) - 1;
    assert(adjacencyLength >= 0);
    if (adjacencyLength <= 0) {
        return 0;
    }
    Sequence *sequence = cap_getSequence(cap);
    assert(sequence != NULL);
    assert(cap_getEvent(cap) != NULL);
    char *p = buf;
    *p++ = 'a';
    *p++ = '\t';
    if (event_getName(cap_getEvent(cap)) == globalReferenceEventName) {
        p = halAppendInt64(p, cap_getName(cap));
        *p++ = '\t';
    }
    p = halAppendInt64(p, cap_getCoordinate(cap) + 1 - sequence_getStart(sequence));
    *p++ = '\t';
    p = halAppendInt64(p, adjacencyLength);
    *p++ = '\n';
    return (size_t)(p - buf);
}

static inline size_t formatSegmentBuf(Segment *segment, char *buf) {
    Block *block = segment_getBlock(segment);
    Segment *referenceSegment = block_getSegmentForEvent(block, globalReferenceEventName);
    char *p = buf;
    *p++ = 'a';
    *p++ = '\t';
    if (referenceSegment == NULL) {
        Cap *cap5 = segment_get5Cap(segment);
        Cap *cap3 = segment_get3Cap(segment);
        Sequence *sequence = cap_getSequence(cap5);
        p = halAppendInt64(p, cap_getCoordinate(cap5) - sequence_getStart(sequence));
        *p++ = '\t';
        p = halAppendInt64(p, cap_getCoordinate(cap3) - cap_getCoordinate(cap5) + 1);
        *p++ = '\n';
        return (size_t)(p - buf);
    }
    Sequence *sequence = segment_getSequence(segment);
    assert(sequence != NULL);
    Name eventName = event_getName(segment_getEvent(segment));
    if (referenceSegment != segment && eventName != globalReferenceEventName) {
        p = halAppendInt64(p, segment_getStart(segment) - sequence_getStart(sequence));
        *p++ = '\t';
        p = halAppendInt64(p, segment_getLength(segment));
        *p++ = '\t';
        p = halAppendInt64(p, segment_getName(referenceSegment));
        *p++ = '\t';
        *p++ = segment_getStrand(referenceSegment) ? '1' : '0';
        *p++ = '\n';
    } else {
        p = halAppendInt64(p, segment_getName(segment));
        *p++ = '\t';
        p = halAppendInt64(p, segment_getStart(segment) - sequence_getStart(sequence));
        *p++ = '\t';
        p = halAppendInt64(p, segment_getLength(segment));
        *p++ = '\n';
    }
    return (size_t)(p - buf);
}

static char *writeTerminalAdjacency(Cap *cap, void *extraArg) {
    (void)extraArg;
    char buf[128];
    size_t len = formatTerminalAdjacencyBuf(cap, buf);
    char *s = st_malloc(len + 1);
    if (len > 0) {
        memcpy(s, buf, len);
    }
    s[len] = '\0';
    return s;
}

static char *writeSegment(Segment *segment, void *extraArg) {
    (void)extraArg;
    char buf[128];
    size_t len = formatSegmentBuf(segment, buf);
    char *s = st_malloc(len + 1);
    memcpy(s, buf, len);
    s[len] = '\0';
    return s;
}

static int compareCaps(Cap *cap, Cap *cap2) {
    Event *event = cap_getEvent(cap);
    Event *event2 = cap_getEvent(cap2);
    int i = cactusMisc_nameCompare(event_getName(event), event_getName(event2));
    if (i != 0) {
        return event_getName(event) == globalReferenceEventName ? -1 : (event_getName(event2) == globalReferenceEventName ? 1 : i);
    }
    Sequence *sequence = cap_getSequence(cap);
    Sequence *sequence2 = cap_getSequence(cap2);
    i = cactusMisc_nameCompare(sequence_getName(sequence), sequence_getName(sequence2));
    if (i == 0) {
        i = cap_getCoordinate(cap) > cap_getCoordinate(cap2) ? 1 : (cap_getCoordinate(cap) < cap_getCoordinate(cap2) ? -1 : 0);
    }
    return i;
}

static stList *getCaps(Flower *flower) {
    //Get the caps in order
    stList *caps = stList_construct();
    End *end;
    Flower_EndIterator *endIt = flower_getEndIterator(flower);
    while ((end = flower_getNextEnd(endIt)) != NULL) {
        if (end_isStubEnd(end)) { // && end_isAttached(end)) {
            Cap *cap; // = end_getCapForEvent(end, globalReferenceEventName);
            End_InstanceIterator *capIt = end_getInstanceIterator(end);
            while ((cap = end_getNext(capIt)) != NULL) {
                if (cap_getSequence(cap) != NULL) {
                    cap = cap_getStrand(cap) ? cap : cap_getReverse(cap);
                    if (!cap_getSide(cap)) {
                        stList_append(caps, cap);
                    }
                }
            }
            end_destructInstanceIterator(capIt);
        }
    }
    flower_destructEndIterator(endIt);
    stList_sort(caps, (int(*)(const void *, const void *)) compareCaps);
    return caps;
}

void makeHalFormat(Flower *flower, stKVDatabase *database, Name referenceEventName, FILE *fileHandle) {
    globalReferenceEventName = referenceEventName;
    stList *caps = getCaps(flower);
    if (fileHandle == NULL) {
        buildRecursiveThreads(database, caps, writeSegment, writeTerminalAdjacency, NULL);
    } else {
        stList *threadStrings = buildRecursiveThreadsInList(database, caps, writeSegment, writeTerminalAdjacency, NULL);
        assert(stList_length(threadStrings) == stList_length(caps));
        for (int64_t i = 0; i < stList_length(threadStrings); i++) {
            Cap *cap = stList_get(caps, i);
            if(!sequence_isTrivialSequence(cap_getSequence(cap))) {
                char *threadString = stList_get(threadStrings, i);
                writeSequenceHeader(fileHandle, cap_getSequence(cap));
                fprintf(fileHandle, "%s\n", threadString);
            }
        }
    }
    stList_destruct(caps);
}

typedef struct {
    char  *data;
    size_t len;
    size_t cap;
} HalTextBuf;

static inline void halBufAppend(HalTextBuf *b, const char *src, size_t n) {
    if (n == 0) return;
    if (b->len + n > b->cap) {
        size_t nc = b->cap ? b->cap * 2 : 4096;
        while (nc < b->len + n) nc *= 2;
        b->data = st_realloc(b->data, nc);
        b->cap  = nc;
    }
    memcpy(b->data + b->len, src, n);
    b->len += n;
}

static inline void appendSequenceHeaderBuf(HalTextBuf *b, Sequence *sequence) {
    Event *event = sequence_getEvent(sequence);
    assert(event != NULL);
    const char *eh = event_getHeader(event);
    const char *sh = sequence_getHeader(sequence);
    assert(eh != NULL);
    assert(sh != NULL);
    size_t ehLen = strlen(eh);
    size_t shLen = strlen(sh);
    halBufAppend(b, "s\t'", 3);
    halBufAppend(b, eh, ehLen);
    halBufAppend(b, "'\t'", 3);
    halBufAppend(b, sh, shLen);
    halBufAppend(b, (event_getName(event) == globalReferenceEventName) ? "'\t1\n" : "'\t0\n", 4);
}

void makeHalFormatNoDb(Flower *flower, RecordHolder *rh, Name referenceEventName, FILE *fileHandle) {
    globalReferenceEventName = referenceEventName;
    stList *caps = getCaps(flower);
    if (fileHandle == NULL) {
        buildRecursiveThreadsNoDb(rh, caps, writeSegment, writeTerminalAdjacency, NULL);
    } else {
        setvbuf(fileHandle, NULL, _IOFBF, 1 << 20);
        int64_t nCaps = stList_length(caps);
        HalTextBuf *outBufs = st_calloc((size_t)(nCaps > 0 ? nCaps : 1), sizeof(HalTextBuf));
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int64_t i = 0; i < nCaps; i++) {
            char buf[128];
            Cap *cap = stList_get(caps, i);
            Sequence *seq = cap_getSequence(cap);
            if (sequence_isTrivialSequence(seq)) {
                while (1) {
                    Cap *adjacentCap = cap_getAdjacency(cap);
                    assert(adjacentCap != NULL);
                    Group *group = end_getGroup(cap_getEnd(cap));
                    assert(group != NULL);
                    if (!group_isLeaf(group)) {
                        char *s = recordHolder_take(rh, cap_getName(cap));
                        assert(s != NULL);
                        free(s);
                    }
                    if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
                        break;
                    }
                }
            } else {
                HalTextBuf *ob = &outBufs[i];
                appendSequenceHeaderBuf(ob, seq);
                while (1) {
                    Cap *adjacentCap = cap_getAdjacency(cap);
                    assert(adjacentCap != NULL);
                    Group *group = end_getGroup(cap_getEnd(cap));
                    assert(group != NULL);
                    if (group_isLeaf(group)) {
                        size_t len = formatTerminalAdjacencyBuf(cap, buf);
                        halBufAppend(ob, buf, len);
                    } else {
                        char *s = recordHolder_take(rh, cap_getName(cap));
                        assert(s != NULL);
                        halBufAppend(ob, s, strlen(s));
                        free(s);
                    }
                    if ((cap = cap_getOtherSegmentCap(adjacentCap)) == NULL) {
                        break;
                    }
                    size_t len = formatSegmentBuf(cap_getSegment(adjacentCap), buf);
                    halBufAppend(ob, buf, len);
                }
                halBufAppend(ob, "\n", 1);
            }
        }
        for (int64_t i = 0; i < nCaps; i++) {
            if (outBufs[i].len > 0) {
                fwrite(outBufs[i].data, 1, outBufs[i].len, fileHandle);
            }
            free(outBufs[i].data);
        }
        free(outBufs);
    }
    stList_destruct(caps);
}