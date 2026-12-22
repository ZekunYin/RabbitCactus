#include "cactus.h"
#include "sonLib.h"
#include "endAligner.h"
#include "poaBarAligner.h"
#include "flowerAligner.h"
#include "rescue.h"
#include "commonC.h"
#include "stCaf.h"
#include "stPinchGraphs.h"
#include "stPinchIterator.h"
#include "stateMachine.h"
#include "pairwiseAligner.h"
#include "../../caf/inc/stCaf.h"

// OpenMP
#if defined(_OPENMP)
#include <omp.h>
#endif

#include <errno.h>
#include <pthread.h>
#include <sys/resource.h>
#include <time.h>
#include <unistd.h>

#define RC_BAR_DEST_ANY_HELPER 0xFFFFFFFEu
#define RC_BAR_DEST_WAVE_END   0xFFFFFFFFu

typedef struct {
    uint32_t destSlot;
    uint32_t nSubTasks;
    uint64_t payloadBytes;
} RcBarBatchFrameHdr;

static bool rcBar_readFdExact(int fd, void *dst, size_t len) {
    uint8_t *p = (uint8_t *)dst;
    size_t rem = len;
    while (rem > 0) {
        ssize_t r = read(fd, p, rem > (1u << 20) ? (1u << 20) : rem);
        if (r < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        if (r == 0) return false;
        p += (size_t)r;
        rem -= (size_t)r;
    }
    return true;
}

static bool rcBar_writeFdExact(int fd, const void *src, size_t len) {
    const uint8_t *p = (const uint8_t *)src;
    size_t rem = len;
    while (rem > 0) {
        ssize_t w = write(fd, p, rem > (1u << 20) ? (1u << 20) : rem);
        if (w < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        p += (size_t)w;
        rem -= (size_t)w;
    }
    return true;
}

/* Minutes below an hour, hours above it: a bar phase runs from seconds on a test to two days
 * on a 22 Gb genome, and "2418m elapsed" helps nobody. */
static void bar_format_duration(char *buf, size_t n, int64_t seconds) {
    if (seconds < 0) {
        snprintf(buf, n, "?");
    } else if (seconds < 3600) {
        snprintf(buf, n, "%" PRIi64 "m", (seconds + 30) / 60);
    } else {
        snprintf(buf, n, "%.1fh", seconds / 3600.0);
    }
}

// How often to report progress through the flower list, in seconds.
#define BAR_PROGRESS_INTERVAL 600

PairwiseAlignmentParameters *pairwiseAlignmentParameters_constructFromCactusParams(CactusParams *params) {
    PairwiseAlignmentParameters *p = pairwiseAlignmentBandingParameters_construct();
    p->gapGamma = cactusParams_get_float(params, 3, "bar", "pecan", "gapGamma");
    p->splitMatrixBiggerThanThis = cactusParams_get_int(params, 3, "bar", "pecan", "splitMatrixBiggerThanThis");
    p->splitMatrixBiggerThanThis *= p->splitMatrixBiggerThanThis;
    p->anchorMatrixBiggerThanThis = cactusParams_get_int(params, 3, "bar", "pecan", "anchorMatrixBiggerThanThis");
    p->anchorMatrixBiggerThanThis *= p->anchorMatrixBiggerThanThis;
    p->repeatMaskMatrixBiggerThanThis = cactusParams_get_int(params, 3, "bar", "pecan", "repeatMaskMatrixBiggerThanThis");
    p->repeatMaskMatrixBiggerThanThis *= p->repeatMaskMatrixBiggerThanThis;
    p->diagonalExpansion = cactusParams_get_int(params, 3, "bar", "pecan", "diagonalExpansion");
    p->constraintDiagonalTrim = cactusParams_get_int(params, 3, "bar", "pecan", "constraintDiagonalTrim");
    p->alignAmbiguityCharacters = cactusParams_get_int(params, 3, "bar", "pecan", "alignAmbiguityCharacters");
    p->useMumAnchors = cactusParams_get_int(params, 3, "bar", "pecan", "useMumAnchors");
    p->recursiveMums = cactusParams_get_int(params, 3, "bar", "pecan", "recursiveMums");
    // anchorMethod supersedes useMumAnchors when it is given; without it, useMumAnchors decides as it always has
    if (cactusParams_has(params, 3, "bar", "pecan", "anchorMethod")) {
        char *method = cactusParams_get_string(params, 3, "bar", "pecan", "anchorMethod");
        if (strcmp(method, "seed") == 0) {
            p->anchorMethod = PAIRWISE_ANCHOR_SEED;
        } else if (strcmp(method, "mum") == 0 || strcmp(method, "lastz") == 0) {
            p->anchorMethod = PAIRWISE_ANCHOR_LEGACY;
            p->useMumAnchors = strcmp(method, "mum") == 0;
        } else {
            st_errAbort("Unknown <pecan anchorMethod=\"%s\">; expected seed, mum or lastz", method);
        }
        free(method);
    }
    if (cactusParams_has(params, 3, "bar", "pecan", "seedHspThreshold")) {
        p->seedHspThreshold = cactusParams_get_int(params, 3, "bar", "pecan", "seedHspThreshold");
    }
    if (cactusParams_has(params, 3, "bar", "pecan", "seedHspThresholdMin")) {
        p->seedHspThresholdMin = cactusParams_get_int(params, 3, "bar", "pecan", "seedHspThresholdMin");
    }
    if (cactusParams_has(params, 3, "bar", "pecan", "seedRecursionDepth")) {
        p->seedRecursionDepth = cactusParams_get_int(params, 3, "bar", "pecan", "seedRecursionDepth");
    }
    return p;
}

stPinch *getNextAlignedPairAlignment(stSortedSetIterator *it, stPinch *pinchToFillOut) {
    AlignedPair *alignedPair = stSortedSet_getNext(it);
    if (alignedPair == NULL) {
        return NULL;
    }
    stPinch_fillOut(pinchToFillOut, alignedPair->subsequenceIdentifier, alignedPair->reverse->subsequenceIdentifier, alignedPair->position,
                    alignedPair->reverse->position, 1, alignedPair->strand == alignedPair->reverse->strand);
    return pinchToFillOut;
}

bool blockFilterFn(stPinchBlock *pinchBlock, void *extraArg) {
    FilterArgs *f = extraArg;
    return !stCaf_containsRequiredSpecies(pinchBlock, f->flower, f->minimumIngroupDegree, f->minimumOutgroupDegree, f->minimumDegree, f->minimumNumberOfSpecies);
}

#define BAR_STAGE_A_LARGE_FLOWER_BP   32768LL
#define BAR_STAGE_A_WAVE_MAX_BP       (128LL << 20)
#define BAR_STAGE_A_WAVE_MAX_FLOWERS  2048LL

typedef struct {
    uint32_t nSubTasks;
    uint8_t *buf;
    size_t   len;
} RcBarRemoteResp;

typedef struct {
    int               barCoordOutFd;
    int               barCoordInFd;
    int64_t           nChunks;
    int64_t           initialRemote;
    volatile int64_t *nextChunkPtr;
    uint8_t         **chunkBuf;
    size_t           *chunkLen;
    uint32_t         *chunkTasks;
    RcBarRemoteResp  *resps;
    int64_t           nResps;
} RcBarWaveFeederArg;

static void *rcBar_waveFeederThread(void *argPtr) {
    RcBarWaveFeederArg *a = (RcBarWaveFeederArg *)argPtr;
    int64_t remoteInFlight = 0;

    for (int64_t c = 0; c < a->initialRemote; c++) {
        RcBarBatchFrameHdr fhdr;
        fhdr.destSlot     = RC_BAR_DEST_ANY_HELPER;
        fhdr.nSubTasks    = a->chunkTasks[c];
        fhdr.payloadBytes = (uint64_t)a->chunkLen[c];
        if (!rcBar_writeFdExact(a->barCoordOutFd, &fhdr, sizeof(fhdr)) ||
            (a->chunkLen[c] > 0 && !rcBar_writeFdExact(a->barCoordOutFd, a->chunkBuf[c], a->chunkLen[c]))) {
            st_errAbort("Failed writing dynamic Dist-BAR initial chunk frame");
        }
        free(a->chunkBuf[c]);
        a->chunkBuf[c] = NULL;
        remoteInFlight++;
    }

    while (remoteInFlight > 0) {
        RcBarBatchFrameHdr rhdr;
        if (!rcBar_readFdExact(a->barCoordInFd, &rhdr, sizeof(rhdr))) {
            st_errAbort("Failed reading dynamic Dist-BAR result header");
        }
        size_t pBytes = (size_t)rhdr.payloadBytes;
        uint8_t *pBuf = (pBytes > 0) ? (uint8_t *)st_malloc(pBytes) : NULL;
        if (pBytes > 0 && !rcBar_readFdExact(a->barCoordInFd, pBuf, pBytes)) {
            st_errAbort("Failed reading dynamic Dist-BAR result payload");
        }
        a->resps[a->nResps].nSubTasks = rhdr.nSubTasks;
        a->resps[a->nResps].buf       = pBuf;
        a->resps[a->nResps].len       = pBytes;
        a->nResps++;
        remoteInFlight--;

        int64_t nextC = __sync_fetch_and_add(a->nextChunkPtr, 1);
        if (nextC < a->nChunks) {
            RcBarBatchFrameHdr fhdr;
            fhdr.destSlot     = RC_BAR_DEST_ANY_HELPER;
            fhdr.nSubTasks    = a->chunkTasks[nextC];
            fhdr.payloadBytes = (uint64_t)a->chunkLen[nextC];
            if (!rcBar_writeFdExact(a->barCoordOutFd, &fhdr, sizeof(fhdr)) ||
                (a->chunkLen[nextC] > 0 && !rcBar_writeFdExact(a->barCoordOutFd, a->chunkBuf[nextC], a->chunkLen[nextC]))) {
                st_errAbort("Failed writing dynamic Dist-BAR stolen chunk frame");
            }
            free(a->chunkBuf[nextC]);
            a->chunkBuf[nextC] = NULL;
            remoteInFlight++;
        }
    }

    RcBarBatchFrameHdr waveDoneHdr = { RC_BAR_DEST_WAVE_END, 0u, 0ULL };
    if (!rcBar_writeFdExact(a->barCoordOutFd, &waveDoneHdr, sizeof(waveDoneHdr))) {
        st_errAbort("Failed writing dynamic Dist-BAR wave-end marker");
    }
    return NULL;
}

typedef struct {
    const uint8_t *ptr;
    size_t         avail;
} RcBarDeserSlice;

static int64_t rcBar_defaultStageAMinBp(int barTeamSize) {
    if (barTeamSize < 2) return BAR_STAGE_A_LARGE_FLOWER_BP;
    const char *envMin = getenv("RC_BAR_STAGE_A_MIN_BP");
    if (envMin && envMin[0] != '\0') {
        int64_t v = atoll(envMin);
        if (v >= 0) return v;
    }
    return 256LL;
}

typedef struct {
    int64_t flowerLocalIdx;
    End *end;
    stSortedSet *alignment;
} BarEndTask;

typedef struct {
    int64_t adjLen;
    int64_t idx;
} BarEndSchedKey;

static int cmpBarEndSchedKeyDesc(const void *a, const void *b) {
    const BarEndSchedKey *ka = (const BarEndSchedKey *)a;
    const BarEndSchedKey *kb = (const BarEndSchedKey *)b;
    if (ka->adjLen != kb->adjLen) {
        return (ka->adjLen < kb->adjLen) ? 1 : -1;
    }
    return (ka->idx > kb->idx) ? 1 : ((ka->idx < kb->idx) ? -1 : 0);
}

typedef struct {
    CactusParams *params;
    CactusDisk *cactusDisk;
    stList *listOfEndAlignmentFiles;
    Name nameBase;
    const int64_t *nameOffsets;
    int64_t flowerNumber;
    int64_t totalBases;
    time_t barStartTime;
    bool reportProgress;
    bool usePoa;
    int64_t maximumLength;
    int64_t poaWindow;
    int64_t maskFilter;
    int64_t poaMaxProgRows;
    double poaMaxLenDiff;
    PoaParameters *poaParameters;
    StateMachine *sM;
    int64_t spanningTrees;
    bool useProgressiveMerging;
    float matchGamma;
    PairwiseAlignmentParameters *pairwiseAlignmentParameters;
    bool pruneOutStubAlignments;
    int64_t minIngroupDeg;
    int64_t minOutgroupDeg;
    int64_t minBlockDeg;
    int64_t minNumSpecies;
    time_t *lastReportTime;
    int64_t *lastReportBases;
    int64_t *basesDone;
    int64_t *flowersDone;
    int64_t *flowersInFlight;
} BarRunCtx;

static void bar_finishOneFlower(const BarRunCtx *ctx, int64_t j, Flower *flower,
                                int64_t flowerBasesForReport, stHash *precomputedEndAlignments) {
    cactus_retentionGuard();

    cactusDisk_pushNameInterval(ctx->cactusDisk,
                                ctx->nameBase + ctx->nameOffsets[j],
                                ctx->nameOffsets[j + 1] - ctx->nameOffsets[j]);
    st_randomSeed(flower_getName(flower));

    if (ctx->reportProgress) {
#if defined(_OPENMP)
#pragma omp atomic update
#endif
        (*ctx->flowersInFlight)++;
    }

    FilterArgs *fa = st_calloc(1, sizeof(FilterArgs));
    fa->minimumIngroupDegree = ctx->minIngroupDeg;
    fa->minimumOutgroupDegree = ctx->minOutgroupDeg;
    fa->minimumDegree = ctx->minBlockDeg;
    fa->minimumNumberOfSpecies = ctx->minNumSpecies;
    fa->flower = flower;

    void *alignments;
    if (ctx->usePoa) {
        alignments = make_flower_alignment_poa(flower, ctx->maximumLength, ctx->poaWindow, ctx->maskFilter,
                                               ctx->poaMaxProgRows, ctx->poaMaxLenDiff, ctx->poaParameters);
        st_logDebug("Created the poa alignments: %" PRIi64 " poa alignment blocks for flower\n", stList_length(alignments));
    } else if (ctx->listOfEndAlignmentFiles != NULL) {
        alignments = makeFlowerAlignment3(ctx->sM, flower, ctx->listOfEndAlignmentFiles,
                                          ctx->spanningTrees, ctx->maximumLength,
                                          ctx->useProgressiveMerging, ctx->matchGamma,
                                          ctx->pairwiseAlignmentParameters, ctx->pruneOutStubAlignments);
        st_logDebug("Created the alignment: %" PRIi64 " pairs for flower\n", stSortedSet_size(alignments));
    } else {
        alignments = makeFlowerAlignmentWithPrecomputed(ctx->sM, flower, precomputedEndAlignments,
                                                        ctx->spanningTrees, ctx->maximumLength,
                                                        ctx->useProgressiveMerging, ctx->matchGamma,
                                                        ctx->pairwiseAlignmentParameters, ctx->pruneOutStubAlignments);
        st_logDebug("Created the alignment: %" PRIi64 " pairs for flower\n", stSortedSet_size(alignments));
    }

    stPinchIterator *pinchIterator = ctx->usePoa
        ? stPinchIterator_constructFromAlignedBlocks(alignments)
        : stPinchIterator_constructFromAlignedPairs(alignments, getNextAlignedPairAlignment);

    stPinchThreadSet *threadSet = stCaf_setup(flower);
    stCaf_anneal(threadSet, pinchIterator, NULL, flower);

    if (fa->minimumDegree < 2) {
        stCaf_makeDegreeOneBlocks(threadSet);
    }
    if (fa->minimumIngroupDegree > 0 || fa->minimumOutgroupDegree > 0 || fa->minimumDegree > 1) {
        stCaf_melt(flower, threadSet, blockFilterFn, fa, 0, 0, 0, INT64_MAX);
    }

    stCaf_finish(flower, threadSet, INT64_MAX, INT64_MAX);
    stPinchThreadSet_destruct(threadSet);
    st_logDebug("Ran the cactus core script.\n");

    stPinchIterator_destruct(pinchIterator);
    if (ctx->usePoa) {
        stList_destruct(alignments);
    } else {
        stSortedSet_destruct(alignments);
    }
    free(fa);

    cactusDisk_popNameInterval(ctx->cactusDisk);
    st_logDebug("Finished filling in the alignments for the flower\n");

    if (ctx->reportProgress) {
        int64_t bases, done, inFlight;
#if defined(_OPENMP)
#pragma omp atomic capture
#endif
        { *ctx->basesDone += flowerBasesForReport; bases = *ctx->basesDone; }
#if defined(_OPENMP)
#pragma omp atomic capture
#endif
        { (*ctx->flowersDone)++; done = *ctx->flowersDone; }
#if defined(_OPENMP)
#pragma omp atomic capture
#endif
        { (*ctx->flowersInFlight)--; inFlight = *ctx->flowersInFlight; }

        time_t now = time(NULL), lastSeen;
#if defined(_OPENMP)
#pragma omp atomic read
#endif
        lastSeen = *ctx->lastReportTime;
        if (now - lastSeen >= BAR_PROGRESS_INTERVAL) {
#if defined(_OPENMP)
#pragma omp critical(barProgress)
#endif
            {
                if (now - *ctx->lastReportTime >= BAR_PROGRESS_INTERVAL) {
                    int64_t windowSeconds = now - *ctx->lastReportTime;
                    int64_t windowBases = bases - *ctx->lastReportBases;
#if defined(_OPENMP)
#pragma omp atomic write
#endif
                    *ctx->lastReportTime = now;
                    *ctx->lastReportBases = bases;
                    struct rusage ru;
                    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
                    int64_t peakMemMB = ru.ru_maxrss / (1024 * 1024);
#else
                    int64_t peakMemMB = ru.ru_maxrss / 1024;
#endif
                    int64_t elapsed = now - ctx->barStartTime;
                    double baseFraction = ctx->totalBases > 0 ? (double)bases / (double)ctx->totalBases : 0.0;
                    int64_t eta = (windowSeconds > 0 && windowBases > 0) ?
                        (int64_t)((double)(ctx->totalBases - bases) * windowSeconds / windowBases) : -1;
                    char etaBuf[32], elapsedBuf[32];
                    bar_format_duration(etaBuf, sizeof(etaBuf), eta);
                    bar_format_duration(elapsedBuf, sizeof(elapsedBuf), elapsed);
                    st_logInfo("Bar progress: %.1f%% of bases, %" PRIi64 "/%" PRIi64 " flowers, "
                               "%" PRIi64 " in flight, %s elapsed, eta %s, peak %.1f GiB\n",
                               100.0 * baseFraction, done, ctx->flowerNumber, inFlight,
                               elapsedBuf, etaBuf, peakMemMB / 1024.0);
                }
            }
        }
    }
}

void bar(stList *flowers, CactusParams *params, CactusDisk *cactusDisk, stList *listOfEndAlignmentFiles) {
    //////////////////////////////////////////////
    //Parse the many, many necessary parameters from the params file
    //////////////////////////////////////////////

    bar_dump_dir_init(); // before any thread starts, so the flower loop never calls getenv

    int64_t maximumLength = cactusParams_get_int(params, 2, "bar", "bandingLimit");
    BaseAligner engine = baseAligner_constructFromCactusParams(params);
    // Every site that used to ask "poa or pecan?" still only needs that much.  abpoa and minipoa
    // both produce an MSA and so share the AlignmentBlock/stPinch path; only pecan differs.
    bool usePoa = engine != BASE_ALIGNER_PECAN;

    // Pecan prams
    int64_t spanningTrees = cactusParams_get_int(params, 3, "bar", "pecan", "spanningTrees");
    bool useProgressiveMerging = cactusParams_get_int(params, 3, "bar", "pecan", "useProgressiveMerging");
    float matchGamma = cactusParams_get_float(params, 3, "bar", "pecan", "matchGamma");
    PairwiseAlignmentParameters *pairwiseAlignmentParameters = pairwiseAlignmentParameters_constructFromCactusParams(params);
    StateMachine *sM = stateMachine5_construct(fiveState);
    bool pruneOutStubAlignments = cactusParams_get_int(params, 3, "bar", "pecan", "pruneOutStubAlignments");

    // Poa params.  The window and the mask filter come from whichever engine is selected:
    // Both engines are held to 10s of kb: memory is quadratic-ish in the window for either.
    // minipoa's advantage is per-window cost, not a bigger window.
    int64_t poaWindow, maskFilter;
    if (engine == BASE_ALIGNER_MINIPOA) {
        poaWindow = cactusParams_get_int(params, 3, "bar", "minipoa", "minipoaWindow");
        maskFilter = cactusParams_get_int(params, 3, "bar", "minipoa", "minipoaMaskFilter");
    } else {
        poaWindow = cactusParams_get_int(params, 3, "bar", "poa", "partialOrderAlignmentWindow");
        maskFilter = cactusParams_get_int(params, 3, "bar", "poa", "partialOrderAlignmentMaskFilter");
    }
    // abpoa-only progressive-mode guards; inert for minipoa, which has no such mode enabled.
    int64_t poaMaxProgRows = cactusParams_get_int(params, 3, "bar", "poa", "partialOrderAlignmentProgressiveMaxRows");
    double poaMaxLenDiff = cactusParams_get_float(params, 3, "bar", "poa", "partialOrderAlignmentProgressiveMaxLengthDiff");
    PoaParameters *poaParameters = poaParameters_constructFromCactusParams(params, engine);

    // Say which aligner ran.  Without this a report of a suspect alignment cannot be tied back to
    // the engine or the settings that produced it.
    if (usePoa) {
        st_logInfo("bar: base aligner %s, window %" PRIi64 ", maskFilter %" PRIi64 ", bandingLimit %" PRIi64 "\n",
                   baseAligner_toString(engine), poaWindow, maskFilter, maximumLength);
    } else {
        st_logInfo("bar: base aligner pecan, anchors %s, bandingLimit %" PRIi64 "\n",
                   pairwiseAlignmentParameters->anchorMethod == PAIRWISE_ANCHOR_SEED ? "seed" :
                   (pairwiseAlignmentParameters->useMumAnchors ? "mum" : "lastz"), maximumLength);
    }

    //////////////////////////////////////////////
    //Run the bar algorithm
    //////////////////////////////////////////////

    if (listOfEndAlignmentFiles != NULL && stList_length(flowers) != 1) {
        st_errAbort("We have precomputed alignments but %" PRIi64 " flowers to align.\n", stList_length(flowers));
    }

    /*
     * Give each flower its own interval of names, so that the names of the blocks,
     * segments and so on that get built below depend on the flower's position in
     * the list and not on the order the threads happen to reach it.
     *
     * The bound: every base in the flower can end up in a pinch segment of its own,
     * each segment costs three names (itself and its two caps), and there is at most
     * one block per segment, at three names again.  Doubling that covers the ends,
     * groups, chains and nested flowers, which are all bounded by the number of
     * blocks.  A flower's bases are its unaligned length plus two per adjacency.
     *
     * The same pass totals the bases, for the progress report below.  The list is
     * sorted largest-first, so the fraction of flowers done is a poor guide to the
     * fraction of work done -- the first flowers are enormous and the last millions
     * are tiny -- and weighting by sequence tracks it far better.  The length is
     * already being read here, so the total costs nothing.
     */
    int64_t flowerNumber = stList_length(flowers);
    int64_t *nameOffsets = st_malloc(sizeof(int64_t) * (flowerNumber + 1));
    int64_t *flowerBaseLengths = st_malloc(sizeof(int64_t) * (flowerNumber > 0 ? flowerNumber : 1));
    int64_t totalBases = 0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1) reduction(+:totalBases)
#endif
    for (int64_t j = 0; j < flowerNumber; j++) {
        Flower *flower = stList_get(flowers, j);
        int64_t flowerBaseLength = flower_getTotalBaseLength(flower);
        flowerBaseLengths[j] = flowerBaseLength;
        nameOffsets[j] = 12 * (flowerBaseLength + flower_getCapNumber(flower)) + 4096;
        totalBases += flowerBaseLength;
    }
    int64_t nameTotal = 0; // Turn the sizes into offsets
    for (int64_t j = 0; j < flowerNumber; j++) {
        int64_t size = nameOffsets[j];
        nameOffsets[j] = nameTotal;
        nameTotal += size;
    }
    nameOffsets[flowerNumber] = nameTotal;
    Name nameBase = cactusDisk_reserveNames(cactusDisk, nameTotal);

    const bool reportProgress = st_getLogLevel() >= info && flowerNumber > 1;
    const time_t barStartTime = time(NULL);
    time_t lastReportTime = barStartTime;
    int64_t lastReportBases = 0;
    int64_t basesDone = 0;
    int64_t flowersDone = 0;
    int64_t flowersInFlight = 0;

    BarRunCtx runCtx = {
        .params = params,
        .cactusDisk = cactusDisk,
        .listOfEndAlignmentFiles = listOfEndAlignmentFiles,
        .nameBase = nameBase,
        .nameOffsets = nameOffsets,
        .flowerNumber = flowerNumber,
        .totalBases = totalBases,
        .barStartTime = barStartTime,
        .reportProgress = reportProgress,
        .usePoa = usePoa,
        .maximumLength = maximumLength,
        .poaWindow = poaWindow,
        .maskFilter = maskFilter,
        .poaMaxProgRows = poaMaxProgRows,
        .poaMaxLenDiff = poaMaxLenDiff,
        .poaParameters = poaParameters,
        .sM = sM,
        .spanningTrees = spanningTrees,
        .useProgressiveMerging = useProgressiveMerging,
        .matchGamma = matchGamma,
        .pairwiseAlignmentParameters = pairwiseAlignmentParameters,
        .pruneOutStubAlignments = pruneOutStubAlignments,
        .minIngroupDeg = cactusParams_get_int(params, 2, "bar", "minimumIngroupDegree"),
        .minOutgroupDeg = cactusParams_get_int(params, 2, "bar", "minimumOutgroupDegree"),
        .minBlockDeg = cactusParams_get_int(params, 2, "bar", "minimumBlockDegree"),
        .minNumSpecies = cactusParams_get_int(params, 2, "bar", "minimumNumberOfSpecies"),
        .lastReportTime = &lastReportTime,
        .lastReportBases = &lastReportBases,
        .basesDone = &basesDone,
        .flowersDone = &flowersDone,
        .flowersInFlight = &flowersInFlight
    };

    extern int rc_cons_granted_bar_team_size(void);
    int barTeamSize   = 1;
    int barCoordInFd  = -1;
    int barCoordOutFd = -1;
    {
        const int jitTs    = rc_cons_granted_bar_team_size();
        const char *tsEnv  = getenv("RC_BAR_TEAM_SIZE");
        const char *inEnv  = getenv("RC_BAR_COORD_IN_FD");
        const char *outEnv = getenv("RC_BAR_COORD_OUT_FD");
        const int ts       = (jitTs >= 2) ? jitTs : (tsEnv ? atoi(tsEnv) : 1);
        const int ifd      = inEnv ? atoi(inEnv) : -1;
        const int ofd      = outEnv ? atoi(outEnv) : -1;
        if (ts >= 2 && ifd >= 0 && ofd >= 0) {
            barTeamSize   = ts;
            barCoordInFd  = ifd;
            barCoordOutFd = ofd;
        } else {
            if (ifd >= 0) close(ifd);
            if (ofd >= 0) close(ofd);
        }
    }
    const int64_t stageAMinFlowerBp = rcBar_defaultStageAMinBp(barTeamSize);
    const int64_t waveMaxFlowers    = (barTeamSize >= 2) ? 16384LL : BAR_STAGE_A_WAVE_MAX_FLOWERS;
    const int64_t waveMaxBp         = (barTeamSize >= 2) ? (256LL << 20) : BAR_STAGE_A_WAVE_MAX_BP;

    uint8_t *flowerDone = st_calloc(flowerNumber > 0 ? flowerNumber : 1, sizeof(uint8_t));
    if (!usePoa && listOfEndAlignmentFiles == NULL && flowerNumber > 0) {
        int64_t nLarge = 0;
        for (int64_t j = 0; j < flowerNumber; j++) {
            if (flowerBaseLengths[j] >= stageAMinFlowerBp) {
                nLarge++;
            }
        }

        if (nLarge > 0) {
            BarEndSchedKey *largeOrder = st_malloc(sizeof(BarEndSchedKey) * nLarge);
            int64_t lw = 0;
            for (int64_t j = 0; j < flowerNumber; j++) {
                if (flowerBaseLengths[j] >= stageAMinFlowerBp) {
                    largeOrder[lw].adjLen = flowerBaseLengths[j];
                    largeOrder[lw].idx = j;
                    flowerDone[j] = 1;
                    lw++;
                }
            }
            qsort(largeOrder, nLarge, sizeof(BarEndSchedKey), cmpBarEndSchedKeyDesc);

            int64_t lCur = 0;
            while (lCur < nLarge) {
                int64_t wStart = lCur;
                int64_t wEnd = wStart;
                int64_t waveBases = 0;
                while (wEnd < nLarge && (wEnd - wStart) < waveMaxFlowers) {
                    int64_t fb = largeOrder[wEnd].adjLen;
                    if (wEnd > wStart && waveBases + fb > waveMaxBp) {
                        break;
                    }
                    waveBases += fb;
                    wEnd++;
                    if (waveBases >= waveMaxBp) {
                        break;
                    }
                }

                int64_t wLen = wEnd - wStart;
                stHash **precomputed = st_calloc(wLen, sizeof(stHash *));
                int64_t *flowerTaskCounts = st_calloc(wLen, sizeof(int64_t));
                int64_t *flowerTaskOffsets = st_malloc(wLen * sizeof(int64_t));
                typedef struct {
                    End *end;
                    int64_t adjLen;
                } LocalBarEndItem;
                LocalBarEndItem **perFlowerItems = st_calloc(wLen, sizeof(LocalBarEndItem *));
                int64_t nTasks = 0;

#if defined(_OPENMP)
                #pragma omp parallel for schedule(dynamic, 1) if(wLen >= 4 && omp_get_max_threads() > 1)
#endif
                for (int64_t p = 0; p < wLen; p++) {
                    int64_t j = largeOrder[wStart + p].idx;
                    Flower *flower = stList_get(flowers, j);
                    stSortedSet *endsToAlign = getEndsToAlignForBar(flower, maximumLength);
                    int64_t cap = stSortedSet_size(endsToAlign);
                    if (cap > 0) {
                        LocalBarEndItem *items = st_malloc(sizeof(LocalBarEndItem) * (size_t)cap);
                        int64_t cnt = 0;
                        Flower_EndIterator *endIt = flower_getEndIterator(flower);
                        End *end;
                        while ((end = flower_getNextEnd(endIt)) != NULL) {
                            if (stSortedSet_search(endsToAlign, end) != NULL) {
                                items[cnt].end = end;
                                items[cnt].adjLen = getTotalAdjacencyLength(end);
                                cnt++;
                            }
                        }
                        flower_destructEndIterator(endIt);
                        perFlowerItems[p] = items;
                        flowerTaskCounts[p] = cnt;
                    }
                    stSortedSet_destruct(endsToAlign);
                }

                for (int64_t p = 0; p < wLen; p++) {
                    flowerTaskOffsets[p] = nTasks;
                    nTasks += flowerTaskCounts[p];
                }
                BarEndTask *endTasks = nTasks > 0 ? st_malloc(sizeof(BarEndTask) * (size_t)nTasks) : NULL;
                BarEndSchedKey *sched = nTasks > 0 ? st_malloc(sizeof(BarEndSchedKey) * (size_t)nTasks) : NULL;
#if defined(_OPENMP)
                #pragma omp parallel for schedule(dynamic, 16) if(nTasks >= 1024 && wLen >= 8 && omp_get_max_threads() > 1)
#endif
                for (int64_t p = 0; p < wLen; p++) {
                    int64_t base = flowerTaskOffsets[p];
                    int64_t cnt = flowerTaskCounts[p];
                    LocalBarEndItem *items = perFlowerItems[p];
                    for (int64_t k = 0; k < cnt; k++) {
                        int64_t idx = base + k;
                        endTasks[idx].flowerLocalIdx = p;
                        endTasks[idx].end = items[k].end;
                        endTasks[idx].alignment = NULL;
                        sched[idx].adjLen = items[k].adjLen;
                        sched[idx].idx = idx;
                    }
                    free(items);
                }
                free(perFlowerItems);

                if (nTasks > 0) {
                    extern void cpecan_set_allow_inner_tasks(int allow);
                    qsort(sched, nTasks, sizeof(BarEndSchedKey), cmpBarEndSchedKeyDesc);

                    if (barTeamSize >= 2 && nTasks >= 2) {
                        /*
                         * Dist-BAR v2 (Phase 3.1 promoted):
                         *  1. Partition descending-size End tasks into weight-bounded micro-chunks
                         *     (giant Ends get dedicated tiny chunks dispatched first; small Ends pack cleanly).
                         *  2. OpenMP parallel serialization of all micro-chunks.
                         *  3. True dynamic work-stealing across Owner OpenMP team + 2-deep pipelined remote
                         *     helper feeder pthread (zero static-partition stragglers!).
                         *  4. OpenMP parallel deserialization of all remote AlignedPair sets -> 100% Mode 1A bit-exact!
                         */
                        int64_t totalWaveAdjBp = 0;
                        for (int64_t k = 0; k < nTasks; k++) totalWaveAdjBp += sched[k].adjLen;

                        int64_t targetChunks = (int64_t)barTeamSize * 6LL;
                        if (targetChunks < (int64_t)barTeamSize * 2LL) targetChunks = (int64_t)barTeamSize * 2LL;
                        if (targetChunks > 256LL) targetChunks = 256LL;
                        if (targetChunks > nTasks) targetChunks = nTasks;

                        int64_t maxTasksPerChunk = (nTasks + targetChunks - 1LL) / targetChunks;
                        if (maxTasksPerChunk < 1LL) maxTasksPerChunk = 1LL;
                        int64_t maxBpPerChunk = totalWaveAdjBp / targetChunks;
                        if (maxBpPerChunk < 65536LL) maxBpPerChunk = 65536LL;

                        int64_t *cStart = st_malloc(sizeof(int64_t) * (size_t)(nTasks + 1LL));
                        int64_t nChunks = 0;
                        {
                            int64_t cur = 0;
                            while (cur < nTasks) {
                                cStart[nChunks++] = cur;
                                int64_t cTasks = 0;
                                int64_t cBp    = 0;
                                while (cur < nTasks && cTasks < maxTasksPerChunk) {
                                    if (cTasks > 0 && cBp + sched[cur].adjLen > maxBpPerChunk) break;
                                    cBp += sched[cur].adjLen;
                                    cTasks++;
                                    cur++;
                                }
                            }
                            cStart[nChunks] = nTasks;
                        }

                        if (nChunks < 2) {
                            free(cStart);
#if defined(_OPENMP)
                            cpecan_set_allow_inner_tasks(nTasks < 4 * (int64_t)omp_get_max_threads() ? 1 : 0);
                            #pragma omp parallel
                            {
                                #pragma omp single
                                {
                                    for (int64_t k = 0; k < nTasks; k++) {
                                        int64_t tIdx = sched[k].idx;
                                        #pragma omp task firstprivate(tIdx)
                                        {
                                            endTasks[tIdx].alignment = makeEndAlignment(
                                                sM, endTasks[tIdx].end, spanningTrees, maximumLength,
                                                useProgressiveMerging, matchGamma, pairwiseAlignmentParameters);
                                        }
                                    }
                                }
                            }
                            cpecan_set_allow_inner_tasks(1);
#else
                            for (int64_t k = 0; k < nTasks; k++) {
                                int64_t tIdx = sched[k].idx;
                                endTasks[tIdx].alignment = makeEndAlignment(
                                    sM, endTasks[tIdx].end, spanningTrees, maximumLength,
                                    useProgressiveMerging, matchGamma, pairwiseAlignmentParameters);
                            }
#endif
                        } else {
                            uint8_t  **chunkBuf   = st_calloc((size_t)nChunks, sizeof(uint8_t *));
                            size_t    *chunkLen   = st_calloc((size_t)nChunks, sizeof(size_t));
                            uint32_t  *chunkTasks = st_calloc((size_t)nChunks, sizeof(uint32_t));

#if defined(_OPENMP)
                            #pragma omp parallel for schedule(dynamic, 1) if(nChunks >= 2 && omp_get_max_threads() > 1)
#endif
                            for (int64_t c = 0; c < nChunks; c++) {
                                uint8_t *buf = NULL;
                                size_t   len = 0;
                                size_t   cap = 0;
                                for (int64_t k = cStart[c]; k < cStart[c + 1]; k++) {
                                    int64_t tIdx = sched[k].idx;
                                    rcBar_serializeEndTask(endTasks[tIdx].end, maximumLength, (uint64_t)tIdx,
                                                           &buf, &len, &cap);
                                }
                                chunkBuf[c]   = buf;
                                chunkLen[c]   = len;
                                chunkTasks[c] = (uint32_t)(cStart[c + 1] - cStart[c]);
                            }

                            int64_t numHelpers = (int64_t)(barTeamSize - 1);
                            int64_t initialRemote = 2LL * numHelpers;
                            if (initialRemote > nChunks - 1LL) initialRemote = nChunks - 1LL;
                            if (initialRemote < 1LL) initialRemote = 1LL;

                            volatile int64_t nextChunk = initialRemote;
                            RcBarRemoteResp *remoteResps = st_calloc((size_t)nChunks, sizeof(RcBarRemoteResp));

                            RcBarWaveFeederArg farg;
                            farg.barCoordOutFd = barCoordOutFd;
                            farg.barCoordInFd  = barCoordInFd;
                            farg.nChunks       = nChunks;
                            farg.initialRemote = initialRemote;
                            farg.nextChunkPtr  = &nextChunk;
                            farg.chunkBuf      = chunkBuf;
                            farg.chunkLen      = chunkLen;
                            farg.chunkTasks    = chunkTasks;
                            farg.resps         = remoteResps;
                            farg.nResps        = 0;

                            pthread_t feederTid;
                            if (pthread_create(&feederTid, NULL, rcBar_waveFeederThread, &farg) != 0) {
                                st_errAbort("Failed to spawn Dist-BAR feeder pthread");
                            }

                            /* Owner OpenMP team dynamically steals chunks alongside remote helpers! */
#if defined(_OPENMP)
                            int64_t ownerThreads = (int64_t)omp_get_max_threads();
                            #pragma omp parallel
                            {
                                #pragma omp single
                                {
                                    for (;;) {
                                        int64_t c = __sync_fetch_and_add(&nextChunk, 1);
                                        if (c >= nChunks) break;
                                        free(chunkBuf[c]);
                                        chunkBuf[c] = NULL;
                                        int64_t cCnt = cStart[c + 1] - cStart[c];
                                        cpecan_set_allow_inner_tasks(cCnt < 4 * ownerThreads ? 1 : 0);
                                        #pragma omp taskgroup
                                        {
                                            for (int64_t k = cStart[c]; k < cStart[c + 1]; k++) {
                                                int64_t tIdx = sched[k].idx;
                                                #pragma omp task firstprivate(tIdx)
                                                {
                                                    endTasks[tIdx].alignment = makeEndAlignment(
                                                        sM, endTasks[tIdx].end, spanningTrees, maximumLength,
                                                        useProgressiveMerging, matchGamma, pairwiseAlignmentParameters);
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            cpecan_set_allow_inner_tasks(1);
#else
                            for (;;) {
                                int64_t c = __sync_fetch_and_add(&nextChunk, 1);
                                if (c >= nChunks) break;
                                free(chunkBuf[c]);
                                chunkBuf[c] = NULL;
                                for (int64_t k = cStart[c]; k < cStart[c + 1]; k++) {
                                    int64_t tIdx = sched[k].idx;
                                    endTasks[tIdx].alignment = makeEndAlignment(
                                        sM, endTasks[tIdx].end, spanningTrees, maximumLength,
                                        useProgressiveMerging, matchGamma, pairwiseAlignmentParameters);
                                }
                            }
#endif
                            if (pthread_join(feederTid, NULL) != 0) {
                                st_errAbort("Failed to join Dist-BAR feeder pthread");
                            }

                            /* Parallel OpenMP deserialization of all remote (End, AlignedPair) sets! */
                            size_t totalRemoteEnds = 0;
                            for (int64_t r = 0; r < farg.nResps; r++) {
                                totalRemoteEnds += (size_t)remoteResps[r].nSubTasks;
                            }
                            if (totalRemoteEnds > 0) {
                                RcBarDeserSlice *slices = st_malloc(sizeof(RcBarDeserSlice) * totalRemoteEnds);
                                size_t sw = 0;
                                for (int64_t r = 0; r < farg.nResps; r++) {
                                    const uint8_t *rb = remoteResps[r].buf;
                                    size_t rlen       = remoteResps[r].len;
                                    size_t off        = 0;
                                    for (uint32_t u = 0; u < remoteResps[r].nSubTasks; u++) {
                                        size_t sz = rcBar_peekSerializedResultSize(rb + off, rlen - off);
                                        slices[sw].ptr   = rb + off;
                                        slices[sw].avail = sz;
                                        sw++;
                                        off += sz;
                                    }
                                }
#if defined(_OPENMP)
                                #pragma omp parallel for schedule(dynamic, 32) if(sw >= 64 && omp_get_max_threads() > 1)
#endif
                                for (size_t i = 0; i < sw; i++) {
                                    uint64_t tid = 0;
                                    size_t consumed = 0;
                                    stSortedSet *aln = rcBar_deserializeEndResult(
                                        slices[i].ptr, slices[i].avail, &tid, &consumed);
                                    assert(tid < (uint64_t)nTasks);
                                    endTasks[tid].alignment = aln;
                                }
                                free(slices);
                            }
                            for (int64_t r = 0; r < farg.nResps; r++) free(remoteResps[r].buf);
                            free(remoteResps);
                            for (int64_t c = 0; c < nChunks; c++) free(chunkBuf[c]);
                            free(chunkBuf);
                            free(chunkLen);
                            free(chunkTasks);
                            free(cStart);
                        }
                    } else {
#if defined(_OPENMP)
                        cpecan_set_allow_inner_tasks(nTasks < 4 * (int64_t)omp_get_max_threads() ? 1 : 0);
                        #pragma omp parallel
                        {
                            #pragma omp single
                            {
                                for (int64_t k = 0; k < nTasks; k++) {
                                    int64_t tIdx = sched[k].idx;
                                    #pragma omp task firstprivate(tIdx)
                                    {
                                        endTasks[tIdx].alignment = makeEndAlignment(
                                            sM, endTasks[tIdx].end, spanningTrees, maximumLength,
                                            useProgressiveMerging, matchGamma, pairwiseAlignmentParameters);
                                    }
                                }
                            }
                        }
                        cpecan_set_allow_inner_tasks(1);
#else
                        for (int64_t k = 0; k < nTasks; k++) {
                            int64_t tIdx = sched[k].idx;
                            endTasks[tIdx].alignment = makeEndAlignment(
                                sM, endTasks[tIdx].end, spanningTrees, maximumLength,
                                useProgressiveMerging, matchGamma, pairwiseAlignmentParameters);
                        }
#endif
                    }
#if defined(_OPENMP)
                    #pragma omp parallel for schedule(dynamic, 16) if(wLen >= 8 && nTasks >= 256 && omp_get_max_threads() > 1)
#endif
                    for (int64_t p = 0; p < wLen; p++) {
                        int64_t cnt = flowerTaskCounts[p];
                        if (cnt <= 0) continue;
                        int64_t base = flowerTaskOffsets[p];
                        stHash *h = stHash_construct2(NULL, (void(*)(void *)) stSortedSet_destruct);
                        for (int64_t k = 0; k < cnt; k++) {
                            int64_t t = base + k;
                            stHash_insert(h, endTasks[t].end, endTasks[t].alignment);
                        }
                        precomputed[p] = h;
                    }
                }

                free(flowerTaskCounts);
                free(flowerTaskOffsets);
                free(endTasks);
                free(sched);

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1)
#endif
                for (int64_t p = 0; p < wLen; p++) {
                    int64_t j = largeOrder[wStart + p].idx;
                    Flower *flower = stList_get(flowers, j);
                    bar_finishOneFlower(&runCtx, j, flower,
                                        reportProgress ? flowerBaseLengths[j] : 0,
                                        precomputed[p]);
                }

                free(precomputed);
                lCur = wEnd;
            }
            free(largeOrder);
        }
    }

    {
#if defined(_OPENMP)
        int barChunk = (flowerNumber >= 20000) ? 32 : 4;
#pragma omp parallel for schedule(dynamic, barChunk)
#endif
        for (int64_t j = 0; j < flowerNumber; j++) {
            if (flowerDone[j]) {
                continue;
            }
            Flower *flower = stList_get(flowers, j);
            bar_finishOneFlower(&runCtx, j, flower,
                                reportProgress ? flowerBaseLengths[j] : 0,
                                NULL);
        }
    }

    if (barCoordOutFd >= 0) {
        RcBarBatchFrameHdr eofHdr = { 0u, 0u, 0ULL };
        (void)rcBar_writeFdExact(barCoordOutFd, &eofHdr, sizeof(eofHdr));
        close(barCoordOutFd);
        if (barCoordInFd >= 0) close(barCoordInFd);
    }

    free(flowerDone);
    free(flowerBaseLengths);
    free(nameOffsets);

    //////////////////////////////////////////////
    //Clean up
    //////////////////////////////////////////////

    pairwiseAlignmentBandingParameters_destruct(pairwiseAlignmentParameters);
    stateMachine_destruct(sM);

    poaParameters_destruct(poaParameters);
}

void rcBar_runDistributedWorkerLoop(CactusParams *params) {
    int64_t spanningTrees = cactusParams_get_int(params, 3, "bar", "pecan", "spanningTrees");
    bool useProgressiveMerging = cactusParams_get_int(params, 3, "bar", "pecan", "useProgressiveMerging");
    float matchGamma = cactusParams_get_float(params, 3, "bar", "pecan", "matchGamma");
    PairwiseAlignmentParameters *p = pairwiseAlignmentParameters_constructFromCactusParams(params);
    StateMachine *sM = stateMachine5_construct(fiveState);
    extern void cpecan_set_allow_inner_tasks(int allow);

    uint8_t *inBuf = NULL;
    size_t   inCap = 0;

    for (;;) {
        RcBarBatchFrameHdr fhdr;
        if (!rcBar_readFdExact(STDIN_FILENO, &fhdr, sizeof(fhdr))) break;
        if (fhdr.nSubTasks == 0 && fhdr.payloadBytes == 0) break;

        size_t inBytes = (size_t)fhdr.payloadBytes;
        if (inBytes > inCap) {
            inBuf = st_realloc(inBuf, inBytes);
            inCap = inBytes;
        }
        if (inBytes > 0 && !rcBar_readFdExact(STDIN_FILENO, inBuf, inBytes)) {
            st_errAbort("rcBar_runDistributedWorkerLoop truncated stdin payload");
        }

        uint32_t nSub = fhdr.nSubTasks;
        size_t *offs = st_malloc(sizeof(size_t) * (nSub + 1u));
        size_t cur = 0;
        for (uint32_t u = 0; u < nSub; u++) {
            offs[u] = cur;
            cur += rcBar_peekSerializedTaskSize(inBuf + cur, inBytes - cur);
        }
        offs[nSub] = cur;

        uint8_t **outArr = st_calloc(nSub, sizeof(uint8_t *));
        size_t   *outLen = st_calloc(nSub, sizeof(size_t));
        size_t   *outCap = st_calloc(nSub, sizeof(size_t));

#if defined(_OPENMP)
        cpecan_set_allow_inner_tasks((int64_t)nSub < 4 * (int64_t)omp_get_max_threads() ? 1 : 0);
        #pragma omp parallel
        {
            #pragma omp single
            {
                for (uint32_t u = 0; u < nSub; u++) {
                    #pragma omp task firstprivate(u)
                    {
                        size_t consumed = 0;
                        rcBar_computeSerializedEndTask(
                            sM, inBuf + offs[u], offs[u + 1u] - offs[u], &consumed,
                            spanningTrees, useProgressiveMerging, matchGamma, p,
                            &outArr[u], &outLen[u], &outCap[u]);
                    }
                }
            }
        }
        cpecan_set_allow_inner_tasks(1);
#else
        for (uint32_t u = 0; u < nSub; u++) {
            size_t consumed = 0;
            rcBar_computeSerializedEndTask(
                sM, inBuf + offs[u], offs[u + 1u] - offs[u], &consumed,
                spanningTrees, useProgressiveMerging, matchGamma, p,
                &outArr[u], &outLen[u], &outCap[u]);
        }
#endif

        size_t totalResp = 0;
        for (uint32_t u = 0; u < nSub; u++) totalResp += outLen[u];

        RcBarBatchFrameHdr rhdr;
        rhdr.destSlot     = fhdr.destSlot;
        rhdr.nSubTasks    = nSub;
        rhdr.payloadBytes = (uint64_t)totalResp;
        if (!rcBar_writeFdExact(STDOUT_FILENO, &rhdr, sizeof(rhdr))) {
            st_errAbort("rcBar_runDistributedWorkerLoop failed writing stdout header");
        }
        for (uint32_t u = 0; u < nSub; u++) {
            if (outLen[u] > 0 && !rcBar_writeFdExact(STDOUT_FILENO, outArr[u], outLen[u])) {
                st_errAbort("rcBar_runDistributedWorkerLoop failed writing stdout payload");
            }
            free(outArr[u]);
        }
        free(outArr);
        free(outLen);
        free(outCap);
        free(offs);
    }

    free(inBuf);
    pairwiseAlignmentBandingParameters_destruct(p);
    stateMachine_destruct(sM);
}
