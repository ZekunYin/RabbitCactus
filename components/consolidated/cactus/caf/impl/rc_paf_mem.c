/*
 * Zero-temp-file parallel mmap PAF coordinate converter & pre-coalesced stPinchIterator
 * for rabbit-cactus (100% bit-exact drop-in replacement for convertAlignmentCoordinates + paf_read2).
 */

#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

#include "sonLib.h"
#include "cactus.h"
#include "rc_paf_mem.h"

/* Flat open-addressing hash map: seqNameToken0 -> (Cap Name, minCoord, maxCoord) */
typedef struct {
    char *key;
    uint64_t hash;
    size_t keyLen;
    Name capName;
    int64_t minCoord;
    int64_t maxCoord;
} RcCapMapSlot;

typedef struct {
    RcCapMapSlot *slots;
    uint64_t mask;
} RcCapMap;

static inline uint64_t rcHashBytes(const char *s, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; i++) {
        h ^= (unsigned char)s[i];
        h *= 1099511628211ULL;
    }
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    return h ^ (h >> 33);
}

static RcCapMap rcCapMap_build(Flower *flower) {
    int64_t seqCount = flower_getSequenceNumber(flower);
    uint64_t cap = 64;
    while (cap < (uint64_t)seqCount * 4ULL) {
        cap <<= 1;
    }
    RcCapMap map;
    map.slots = st_calloc(cap, sizeof(RcCapMapSlot));
    map.mask = cap - 1;

    Flower_CapIterator *capIt = flower_getCapIterator(flower);
    Cap *c;
    while ((c = flower_getNextCap(capIt)) != NULL) {
        c = cap_getStrand(c) ? c : cap_getReverse(c);
        assert(cap_getAdjacency(c) != NULL);
        if (!cap_getSide(c)) {
            Sequence *sequence = cap_getSequence(c);
            assert(sequence != NULL);
            const char *hdr = sequence_getHeader(sequence);
            while (*hdr != '\0' && isspace((unsigned char)*hdr)) hdr++;
            const char *end = hdr;
            while (*end != '\0' && !isspace((unsigned char)*end)) end++;
            size_t klen = (size_t)(end - hdr);
            if (klen == 0) {
                st_errAbort("Sequence has absent header: %s", sequence_getHeader(sequence));
            }
            uint64_t h = rcHashBytes(hdr, klen);
            uint64_t idx = h & map.mask;
            while (map.slots[idx].key != NULL) {
                if (map.slots[idx].hash == h && map.slots[idx].keyLen == klen &&
                    memcmp(map.slots[idx].key, hdr, klen) == 0) {
                    st_errAbort("Could not make a unique map of fasta headers to sequence names: '%.*s'",
                                (int)klen, hdr);
                }
                idx = (idx + 1) & map.mask;
            }
            char *kcopy = st_malloc(klen + 1);
            memcpy(kcopy, hdr, klen);
            kcopy[klen] = '\0';
            map.slots[idx].key = kcopy;
            map.slots[idx].hash = h;
            map.slots[idx].keyLen = klen;
            map.slots[idx].capName = cap_getName(c);
            map.slots[idx].minCoord = cap_getCoordinate(c);
            map.slots[idx].maxCoord = cap_getCoordinate(cap_getAdjacency(c));
        }
    }
    flower_destructCapIterator(capIt);
    return map;
}

static void rcCapMap_destruct(RcCapMap *map) {
    for (uint64_t i = 0; i <= map->mask; i++) {
        free(map->slots[i].key);
    }
    free(map->slots);
}

static inline const RcCapMapSlot *rcCapMap_lookup(const RcCapMap *map, const char *s, size_t len) {
    uint64_t h = rcHashBytes(s, len);
    uint64_t idx = h & map->mask;
    while (map->slots[idx].key != NULL) {
        if (map->slots[idx].hash == h && map->slots[idx].keyLen == len &&
            memcmp(map->slots[idx].key, s, len) == 0) {
            return &map->slots[idx];
        }
        idx = (idx + 1) & map->mask;
    }
    return NULL;
}

static inline int64_t rcParseInt64(const char **p, const char *lineEnd) {
    const char *s = *p;
    bool neg = false;
    if (s < lineEnd && *s == '-') {
        neg = true;
        s++;
    }
    int64_t val = 0;
    while (s < lineEnd && *s >= '0' && *s <= '9') {
        val = val * 10 + (*s++ - '0');
    }
    *p = s;
    return neg ? -val : val;
}

static inline void rcSkipTab(const char **p, const char *lineEnd) {
    if (*p < lineEnd && **p == '\t') {
        (*p)++;
    }
}

typedef struct {
    RcPafRec *recs;
    int64_t recLen;
    int64_t recCap;
    RcPinchRun *runs;
    uint64_t runLen;
    uint64_t runCap;
} RcThreadPafBuf;

static void rcParseChunk(const char *data, size_t chunkStart, size_t chunkEnd,
                         const RcCapMap *capMap, RcThreadPafBuf *out) {
    size_t pos = chunkStart;
    while (pos < chunkEnd) {
        const char *line = data + pos;
        const char *nl = memchr(line, '\n', chunkEnd - pos);
        const char *lineEnd = (nl != NULL) ? nl : (data + chunkEnd);
        pos = (nl != NULL) ? (size_t)(nl - data) + 1 : chunkEnd;

        if (lineEnd > line && *(lineEnd - 1) == '\r') {
            lineEnd--;
        }
        if (line == lineEnd) {
            continue;
        }

        const char *p = line;
        // Field 0: query_name
        const char *qname = p;
        while (p < lineEnd && *p != '\t') p++;
        size_t qnameLen = (size_t)(p - qname);
        rcSkipTab(&p, lineEnd);

        // Fields 1-3: query_length, query_start, query_end
        int64_t qlen = rcParseInt64(&p, lineEnd); rcSkipTab(&p, lineEnd);
        int64_t qstart = rcParseInt64(&p, lineEnd); rcSkipTab(&p, lineEnd);
        int64_t qend = rcParseInt64(&p, lineEnd); rcSkipTab(&p, lineEnd);

        // Field 4: strand
        if (p >= lineEnd || (*p != '+' && *p != '-')) {
            st_errAbort("Got an unexpected strand character (%c) in a paf string\n", p < lineEnd ? *p : '?');
        }
        bool sameStrand = (*p == '+');
        while (p < lineEnd && *p != '\t') p++;
        rcSkipTab(&p, lineEnd);

        // Field 5: target_name
        const char *tname = p;
        while (p < lineEnd && *p != '\t') p++;
        size_t tnameLen = (size_t)(p - tname);
        rcSkipTab(&p, lineEnd);

        // Fields 6-8: target_length, target_start, target_end
        int64_t tlen = rcParseInt64(&p, lineEnd); rcSkipTab(&p, lineEnd);
        int64_t tstart = rcParseInt64(&p, lineEnd); rcSkipTab(&p, lineEnd);
        int64_t tend = rcParseInt64(&p, lineEnd); rcSkipTab(&p, lineEnd);

        // Skip fields 9-11: num_matches, num_bases, mapping_quality
        for (int f = 0; f < 3; f++) {
            while (p < lineEnd && *p != '\t') p++;
            rcSkipTab(&p, lineEnd);
        }

        int64_t score = 0;
        const char *cgStart = NULL;
        const char *cgEnd = NULL;

        while (p < lineEnd) {
            const char *tok = p;
            while (p < lineEnd && *p != '\t') p++;
            size_t tokLen = (size_t)(p - tok);
            rcSkipTab(&p, lineEnd);
            if (tokLen >= 5 && tok[2] == ':' && tok[4] == ':') {
                if (tok[0] == 'A' && tok[1] == 'S') {
                    const char *vp = tok + 5;
                    score = rcParseInt64(&vp, tok + tokLen);
                } else if (tok[0] == 'c' && tok[1] == 'g') {
                    cgStart = tok + 5;
                    cgEnd = tok + tokLen;
                }
            }
        }

        const RcCapMapSlot *cap1 = rcCapMap_lookup(capMap, qname, qnameLen);
        if (cap1 == NULL) {
            st_errAbort("Could not match contig name in alignment to cactus cap: '%.*s'", (int)qnameLen, qname);
        }
        const RcCapMapSlot *cap2 = rcCapMap_lookup(capMap, tname, tnameLen);
        if (cap2 == NULL) {
            st_errAbort("Could not match contig name in alignment to cactus cap: '%.*s'", (int)tnameLen, tname);
        }

        // Convert coordinates (+2) and check bounds identically to convertCoordinates + paf_check
        qstart += 2; qend += 2; qlen += 2;
        tstart += 2; tend += 2; tlen += 2;

        if (qstart < 0 || qstart >= qlen || qend <= 0 || qend > qlen || qstart > qend) {
            st_errAbort("Query coordinates in PAF are invalid: %" PRIi64 " %" PRIi64 " %" PRIi64, qstart, qend, qlen);
        }
        if (tstart < 0 || tstart >= tlen || tend <= 0 || tend > tlen || tstart > tend) {
            st_errAbort("Target coordinates in PAF are invalid: %" PRIi64 " %" PRIi64 " %" PRIi64, tstart, tend, tlen);
        }
        if (qstart <= cap1->minCoord || qend > cap1->maxCoord) {
            st_errAbort("Coordinates of pairwise alignment appear incorrect: %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64,
                        qstart, qend, cap1->minCoord, cap1->maxCoord);
        }
        if (tstart <= cap2->minCoord || tend > cap2->maxCoord) {
            st_errAbort("Coordinates of pairwise alignment appear incorrect: %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64,
                        tstart, tend, cap2->minCoord, cap2->maxCoord);
        }

        uint64_t recRunStart = out->runLen;
        int64_t xCoord = sameStrand ? qstart : qend;
        int64_t yCoord = tstart;

        if (cgStart != NULL && cgStart < cgEnd) {
            const char *cs = cgStart;
            int64_t pendingMatchLen = 0;
            while (cs < cgEnd) {
                int64_t opLen = 0;
                while (cs < cgEnd && *cs >= '0' && *cs <= '9') {
                    opLen = opLen * 10 + (*cs++ - '0');
                }
                if (cs >= cgEnd || opLen < 1) {
                    st_errAbort("Malformed PAF cigar string");
                }
                char opCh = *cs++;
                if (opCh == 'M' || opCh == '=' || opCh == 'X') {
                    pendingMatchLen += opLen;
                } else {
                    if (pendingMatchLen > 0) {
                        if (out->runLen == out->runCap) {
                            out->runCap = out->runCap ? out->runCap * 2 : 4096;
                            out->runs = st_realloc(out->runs, out->runCap * sizeof(RcPinchRun));
                        }
                        int64_t s1;
                        if (sameStrand) {
                            s1 = xCoord;
                            xCoord += pendingMatchLen;
                        } else {
                            xCoord -= pendingMatchLen;
                            s1 = xCoord;
                        }
                        int64_t s2 = yCoord;
                        yCoord += pendingMatchLen;
                        out->runs[out->runLen].dx = (uint32_t)(s1 - qstart);
                        out->runs[out->runLen].dy = (uint32_t)(s2 - tstart);
                        out->runs[out->runLen].len = (uint32_t)pendingMatchLen;
                        out->runLen++;
                        pendingMatchLen = 0;
                    }
                    if (opCh == 'I') {
                        xCoord += sameStrand ? opLen : -opLen;
                    } else if (opCh == 'D') {
                        yCoord += opLen;
                    } else {
                        st_errAbort("Got an unexpected character paf cigar string: %c\n", opCh);
                    }
                }
            }
            if (pendingMatchLen > 0) {
                if (out->runLen == out->runCap) {
                    out->runCap = out->runCap ? out->runCap * 2 : 4096;
                    out->runs = st_realloc(out->runs, out->runCap * sizeof(RcPinchRun));
                }
                int64_t s1;
                if (sameStrand) {
                    s1 = xCoord;
                    xCoord += pendingMatchLen;
                } else {
                    xCoord -= pendingMatchLen;
                    s1 = xCoord;
                }
                int64_t s2 = yCoord;
                yCoord += pendingMatchLen;
                out->runs[out->runLen].dx = (uint32_t)(s1 - qstart);
                out->runs[out->runLen].dy = (uint32_t)(s2 - tstart);
                out->runs[out->runLen].len = (uint32_t)pendingMatchLen;
                out->runLen++;
            }
        }

        if (sameStrand ? (xCoord != qend) : (xCoord != qstart)) {
            st_errAbort("PAF query alignment length does not match cigar string");
        }
        if (yCoord != tend) {
            st_errAbort("PAF target alignment length does not match cigar string");
        }

        if (out->recLen == out->recCap) {
            out->recCap = out->recCap ? out->recCap * 2 : 1024;
            out->recs = st_realloc(out->recs, (size_t)out->recCap * sizeof(RcPafRec));
        }
        RcPafRec *rec = &out->recs[out->recLen++];
        rec->name1 = cap1->capName;
        rec->name2 = cap2->capName;
        rec->qstart = qstart;
        rec->tstart = tstart;
        rec->score = score;
        rec->runOffset = recRunStart;
        rec->runCount = (uint32_t)(out->runLen - recRunStart);
        rec->sameStrand = sameStrand ? 1 : 0;
    }
}

RcPafDataset *rcPafDataset_loadAndConvert(const char *alignmentFile, Flower *flower) {
    RcCapMap capMap = rcCapMap_build(flower);

    int fd = open(alignmentFile, O_RDONLY);
    if (fd < 0) {
        st_errAbort("Unable to open alignment file '%s': %s", alignmentFile, strerror(errno));
    }
    struct stat st;
    if (fstat(fd, &st) != 0) {
        close(fd);
        st_errAbort("Unable to stat alignment file '%s'", alignmentFile);
    }

    RcPafDataset *ds = st_calloc(1, sizeof(RcPafDataset));
    size_t fileSize = (size_t)st.st_size;
    if (fileSize == 0) {
        close(fd);
        rcCapMap_destruct(&capMap);
        return ds;
    }

    const char *mapped = mmap(NULL, fileSize, PROT_READ, MAP_PRIVATE, fd, 0);
    close(fd);
    if (mapped == MAP_FAILED) {
        st_errAbort("mmap failed on alignment file '%s'", alignmentFile);
    }
#ifdef MADV_SEQUENTIAL
    madvise((void *)mapped, fileSize, MADV_SEQUENTIAL);
#endif

    int nThreads = 1;
#if defined(_OPENMP)
    nThreads = omp_get_max_threads();
#endif
    if (fileSize < (size_t)(256 * 1024)) {
        nThreads = 1;
    }

    size_t *bounds = st_calloc((size_t)nThreads + 1, sizeof(size_t));
    bounds[0] = 0;
    bounds[nThreads] = fileSize;
    for (int t = 1; t < nThreads; t++) {
        size_t p = (fileSize * (size_t)t) / (size_t)nThreads;
        if (p < bounds[t - 1]) p = bounds[t - 1];
        while (p < fileSize && mapped[p] != '\n') p++;
        if (p < fileSize) p++;
        bounds[t] = p;
    }

    RcThreadPafBuf *tbufs = st_calloc((size_t)nThreads, sizeof(RcThreadPafBuf));

#if defined(_OPENMP)
#pragma omp parallel for schedule(static, 1) num_threads(nThreads)
#endif
    for (int t = 0; t < nThreads; t++) {
        if (bounds[t] < bounds[t + 1]) {
            rcParseChunk(mapped, bounds[t], bounds[t + 1], &capMap, &tbufs[t]);
        }
    }

    munmap((void *)mapped, fileSize);
    rcCapMap_destruct(&capMap);
    free(bounds);

    if (nThreads == 1) {
        ds->recs = tbufs[0].recs;
        ds->numRecs = tbufs[0].recLen;
        ds->runs = tbufs[0].runs;
        ds->numRuns = tbufs[0].runLen;
        free(tbufs);
        return ds;
    }

    int64_t *recOffsets = st_calloc((size_t)nThreads + 1, sizeof(int64_t));
    uint64_t *runOffsets = st_calloc((size_t)nThreads + 1, sizeof(uint64_t));
    for (int t = 0; t < nThreads; t++) {
        recOffsets[t + 1] = recOffsets[t] + tbufs[t].recLen;
        runOffsets[t + 1] = runOffsets[t] + tbufs[t].runLen;
    }

    ds->numRecs = recOffsets[nThreads];
    ds->numRuns = runOffsets[nThreads];
    ds->recs = ds->numRecs > 0 ? st_malloc((size_t)ds->numRecs * sizeof(RcPafRec)) : NULL;
    ds->runs = ds->numRuns > 0 ? st_malloc((size_t)ds->numRuns * sizeof(RcPinchRun)) : NULL;

#if defined(_OPENMP)
#pragma omp parallel for schedule(static, 1) num_threads(nThreads)
#endif
    for (int t = 0; t < nThreads; t++) {
        if (tbufs[t].runLen > 0) {
            memcpy(ds->runs + runOffsets[t], tbufs[t].runs, (size_t)tbufs[t].runLen * sizeof(RcPinchRun));
        }
        uint64_t roff = runOffsets[t];
        RcPafRec *dst = ds->recs + recOffsets[t];
        const RcPafRec *src = tbufs[t].recs;
        int64_t n = tbufs[t].recLen;
        for (int64_t i = 0; i < n; i++) {
            RcPafRec r = src[i];
            r.runOffset += roff;
            dst[i] = r;
        }
        free(tbufs[t].recs);
        free(tbufs[t].runs);
    }

    free(recOffsets);
    free(runOffsets);
    free(tbufs);
    return ds;
}

void rcPafDataset_destruct(RcPafDataset *ds) {
    if (ds == NULL) return;
    free(ds->recs);
    free(ds->runs);
    free(ds);
}

/* In-memory stPinchIterator implementation */
typedef struct {
    int64_t score;
    int64_t origIdx;
} RcScoreIdx;

static int rcScoreIdx_cmpDesc(const void *a, const void *b) {
    const RcScoreIdx *x = (const RcScoreIdx *)a;
    const RcScoreIdx *y = (const RcScoreIdx *)b;
    if (x->score != y->score) {
        return x->score > y->score ? -1 : 1;
    }
    return x->origIdx < y->origIdx ? -1 : (x->origIdx > y->origIdx ? 1 : 0);
}

typedef struct {
    const RcPafDataset *ds;
    int64_t *order; // NULL if natural order, otherwise sorted permutation [0..numRecs-1]
    int64_t recCursor;
    uint32_t runCursor;
} RcMemPinchIterArg;

static stPinch *rcMemPinchIter_getNext(RcMemPinchIterArg *arg, stPinch *pinchToFillOut) {
    const RcPafDataset *ds = arg->ds;
    while (arg->recCursor < ds->numRecs) {
        int64_t rIdx = arg->order != NULL ? arg->order[arg->recCursor] : arg->recCursor;
        const RcPafRec *rec = &ds->recs[rIdx];
        if (arg->runCursor < rec->runCount) {
            const RcPinchRun *run = &ds->runs[rec->runOffset + arg->runCursor++];
            stPinch_fillOut(pinchToFillOut,
                            rec->name1,
                            rec->name2,
                            rec->qstart + (int64_t)run->dx,
                            rec->tstart + (int64_t)run->dy,
                            (int64_t)run->len,
                            rec->sameStrand != 0);
            return pinchToFillOut;
        }
        arg->recCursor++;
        arg->runCursor = 0;
    }
    return NULL;
}

static RcMemPinchIterArg *rcMemPinchIter_reset(RcMemPinchIterArg *arg) {
    arg->recCursor = 0;
    arg->runCursor = 0;
    return arg;
}

static void rcMemPinchIter_destruct(RcMemPinchIterArg *arg) {
    free(arg->order);
    free(arg);
}

static inline bool rcScoreIdx_lessDesc(const RcScoreIdx *x, const RcScoreIdx *y) {
    if (x->score != y->score) return x->score > y->score;
    return x->origIdx < y->origIdx;
}

static void rcScoreIdx_parallelSortRec(RcScoreIdx *arr, RcScoreIdx *scratch, int64_t l, int64_t r, int depth) {
    int64_t n = r - l;
    if (n <= 16384 || depth <= 0) {
        qsort(arr + l, (size_t)n, sizeof(RcScoreIdx), rcScoreIdx_cmpDesc);
        return;
    }
    int64_t m = l + n / 2;
#if defined(_OPENMP)
    #pragma omp task shared(arr, scratch) if(depth > 0)
    rcScoreIdx_parallelSortRec(arr, scratch, l, m, depth - 1);
    rcScoreIdx_parallelSortRec(arr, scratch, m, r, depth - 1);
    #pragma omp taskwait
#else
    rcScoreIdx_parallelSortRec(arr, scratch, l, m, 0);
    rcScoreIdx_parallelSortRec(arr, scratch, m, r, 0);
#endif
    int64_t i = l, j = m, k = l;
    while (i < m && j < r) {
        if (rcScoreIdx_lessDesc(&arr[i], &arr[j])) {
            scratch[k++] = arr[i++];
        } else {
            scratch[k++] = arr[j++];
        }
    }
    while (i < m) scratch[k++] = arr[i++];
    while (j < r) scratch[k++] = arr[j++];
    memcpy(arr + l, scratch + l, (size_t)n * sizeof(RcScoreIdx));
}

stPinchIterator *rcPinchIterator_constructFromDataset(const RcPafDataset *ds, bool sortByScoreDesc) {
    RcMemPinchIterArg *arg = st_calloc(1, sizeof(RcMemPinchIterArg));
    arg->ds = ds;
    if (sortByScoreDesc && ds->numRecs > 0) {
        RcScoreIdx *tmp = st_malloc((size_t)ds->numRecs * sizeof(RcScoreIdx));
#if defined(_OPENMP)
        #pragma omp parallel for schedule(static) if(ds->numRecs >= 16384 && !omp_in_parallel())
#endif
        for (int64_t i = 0; i < ds->numRecs; i++) {
            tmp[i].score = ds->recs[i].score;
            tmp[i].origIdx = i;
        }
#if defined(_OPENMP)
        if (ds->numRecs >= 32768 && !omp_in_parallel() && omp_get_max_threads() > 1) {
            RcScoreIdx *scratch = st_malloc((size_t)ds->numRecs * sizeof(RcScoreIdx));
            int maxT = omp_get_max_threads();
            int depth = 0;
            while ((1 << depth) < maxT * 2 && depth < 10) depth++;
            #pragma omp parallel
            {
                #pragma omp single nowait
                rcScoreIdx_parallelSortRec(tmp, scratch, 0, ds->numRecs, depth);
            }
            free(scratch);
        } else {
            qsort(tmp, (size_t)ds->numRecs, sizeof(RcScoreIdx), rcScoreIdx_cmpDesc);
        }
#else
        qsort(tmp, (size_t)ds->numRecs, sizeof(RcScoreIdx), rcScoreIdx_cmpDesc);
#endif
        arg->order = st_malloc((size_t)ds->numRecs * sizeof(int64_t));
#if defined(_OPENMP)
        #pragma omp parallel for schedule(static) if(ds->numRecs >= 16384 && !omp_in_parallel())
#endif
        for (int64_t i = 0; i < ds->numRecs; i++) {
            arg->order[i] = tmp[i].origIdx;
        }
        free(tmp);
    }

    stPinchIterator *it = st_calloc(1, sizeof(stPinchIterator));
    it->alignmentArg = arg;
    it->getNextAlignment = (stPinch *(*)(void *, stPinch *))rcMemPinchIter_getNext;
    it->destructAlignmentArg = (void (*)(void *))rcMemPinchIter_destruct;
    it->startAlignmentStack = (void *(*)(void *))rcMemPinchIter_reset;
    return it;
}

bool rcPinchIterator_getDataset(const stPinchIterator *it,
                                const RcPafDataset **dsOut,
                                const int64_t **orderOut,
                                int64_t *trimOut) {
    if (it == NULL || it->getNextAlignment != (stPinch *(*)(void *, stPinch *))rcMemPinchIter_getNext) {
        return false;
    }
    const RcMemPinchIterArg *arg = (const RcMemPinchIterArg *)it->alignmentArg;
    if (dsOut) *dsOut = arg->ds;
    if (orderOut) *orderOut = arg->order;
    if (trimOut) *trimOut = it->alignmentTrim;
    return true;
}
