#ifndef RC_ENGINE_B10K_COORD_H_
#define RC_ENGINE_B10K_COORD_H_

#include "rc_tree_planner.h"

#include <cstdint>
#include <deque>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace rc_engine {

/*
 * Fixed 64-byte POD control-plane message exchanged between Rank 0 Coordinator and
 * Ranks 0..W-1 (scales cleanly to W = 10,000 MPI processes with < 10 KB/s control traffic
 * and zero dynamic allocations on the MPI control channel).
 */
enum RcCtrlType : uint16_t {
    /* Worker -> Coordinator */
    kCtrlPullWork        = 1,  /* a=track(0:ALIGN,1:CONS), b=warmTargetEv(0xFFFFFFFF=none), c=warmChunkA, d=rankCores */
    kCtrlLeafDone        = 2,  /* a=leafIdx, b=numChunks */
    kCtrlUnmaskDone      = 3,  /* a=ancIdx, b=igSlot, c=numChunks */
    kCtrlLocalAncRef     = 4,  /* a=ancIdx, b=refNumChunks (earlyRef from Level 1 local ancestor) */
    kCtrlLocalAncDone    = 5,  /* a=ancIdx, b=refNumChunks, c=chunkPairsAligned */
    kCtrlBatchDone       = 6,  /* a=batchId, b=chunkPairsAligned */
    kCtrlPairTrimDone    = 7,  /* a=ancIdx, b=ogSlot, c=stage, d=nextSubseqChunks */
    kCtrlConsRefReady    = 8,  /* a=ancIdx, b=refNumChunks (earlyRef from Level 2 consolidated) */
    kCtrlConsDone        = 9,  /* a=ancIdx, b=refNumChunks */
    kCtrlReqBarHelpers   = 10, /* a=ancIdx, b=wantMaxHelpers */
    kCtrlBarHelperDone   = 11, /* a=ancIdx */
    kCtrlFatalError      = 12, /* a=errCode */
    kCtrlRegisterRank    = 13, /* a=nodeId, b=nodeMemGiB, c=rankPhysCores, d=nodeLocalSize */

    /* Coordinator -> Worker */
    kCtrlAssignWait      = 100,
    kCtrlAssignShutdown  = 101,
    kCtrlAssignLeaf      = 102, /* a=leafIdx */
    kCtrlAssignUnmask    = 103, /* a=ancIdx, b=igSlot */
    kCtrlAssignLocalAnc  = 104, /* a=ancIdx (Level 1 whole-ancestor local execution) */
    kCtrlAssignBatch     = 105, /* a=batchId, b=ancIdx, c=pairEncoded, d=chunkA, e=qBeg, f=qEnd, u0=batchOrder, u1=tgtEv, u2=qryEv */
    kCtrlAssignPairTrim  = 106, /* a=ancIdx, b=ogSlot, c=stage, d=numBatches */
    kCtrlAssignCons      = 107, /* a=ancIdx, b=numIgPairs, c=useDistBarHint, u0=totalBatchesSum */
    kCtrlAssignBarHelper = 108, /* a=ancIdx, b=ownerRank, c=teamSlot */
    kCtrlGrantBarHelpers = 109, /* a=ancIdx, b=frameCount(0..8), c=totalHelpers(0..64), d=frameOffset, u0..u3 = up to 8 int32_t helperRanks */
    kCtrlGcEvent         = 110  /* flags=count(0->1 in a; 1..6 in a..f) */
};

constexpr uint32_t kTrackAlign    = 0u;
constexpr uint32_t kTrackCons     = 1u;
constexpr uint32_t kNoEventId     = 0xFFFFFFFFu;
constexpr uint32_t kSubseqEventId = 0xFFFFFFFEu;

struct RcCtrlMsg {
    uint16_t type  = 0;
    uint16_t flags = 0;
    int32_t  src   = 0;
    uint32_t a     = 0;
    uint32_t b     = 0;
    uint32_t c     = 0;
    uint32_t d     = 0;
    uint32_t e     = 0;
    uint32_t f     = 0;
    uint64_t u0    = 0;
    uint64_t u1    = 0;
    uint64_t u2    = 0;
    uint64_t u3    = 0;
};
static_assert(sizeof(RcCtrlMsg) == 64, "RcCtrlMsg must be exactly 64 bytes");

inline uint32_t encodePairSlot(bool isIngroup, uint32_t slotIdx, uint32_t ogStage) {
    return (isIngroup ? 0x80000000u : 0u) | ((slotIdx & 0x7FFFFFu) << 8) | (ogStage & 0xFFu);
}

inline void decodePairSlot(uint32_t enc, bool &isIngroup, uint32_t &slotIdx, uint32_t &ogStage) {
    isIngroup = ((enc & 0x80000000u) != 0u);
    slotIdx   = (enc >> 8) & 0x7FFFFFu;
    ogStage   = enc & 0xFFu;
}

constexpr uint32_t kMaxBarHelpers = 64u;

inline void packBarHelperRanksSlice(RcCtrlMsg &m, const std::vector<int> &helpers, size_t offset) {
    uint32_t words[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    const size_t total = std::min<size_t>(helpers.size(), kMaxBarHelpers);
    const size_t rem   = (offset < total) ? (total - offset) : 0u;
    const size_t n     = std::min<size_t>(rem, 8u);
    m.b = static_cast<uint32_t>(n);
    m.c = static_cast<uint32_t>(total);
    m.d = static_cast<uint32_t>(offset);
    for (size_t i = 0; i < n; ++i) words[i] = static_cast<uint32_t>(helpers[offset + i]);
    m.u0 = (static_cast<uint64_t>(words[0]) << 32) | words[1];
    m.u1 = (static_cast<uint64_t>(words[2]) << 32) | words[3];
    m.u2 = (static_cast<uint64_t>(words[4]) << 32) | words[5];
    m.u3 = (static_cast<uint64_t>(words[6]) << 32) | words[7];
}

inline void packBarHelperRanks(RcCtrlMsg &m, const std::vector<int> &helpers) {
    packBarHelperRanksSlice(m, helpers, 0u);
}

inline std::vector<int> unpackBarHelperRanks(const RcCtrlMsg &m) {
    uint32_t words[8] = {
        static_cast<uint32_t>(m.u0 >> 32), static_cast<uint32_t>(m.u0 & 0xFFFFFFFFULL),
        static_cast<uint32_t>(m.u1 >> 32), static_cast<uint32_t>(m.u1 & 0xFFFFFFFFULL),
        static_cast<uint32_t>(m.u2 >> 32), static_cast<uint32_t>(m.u2 & 0xFFFFFFFFULL),
        static_cast<uint32_t>(m.u3 >> 32), static_cast<uint32_t>(m.u3 & 0xFFFFFFFFULL)
    };
    const size_t n = std::min<size_t>(static_cast<size_t>(m.b), 8u);
    std::vector<int> out;
    out.reserve(n);
    for (size_t i = 0; i < n; ++i) out.push_back(static_cast<int>(words[i]));
    return out;
}

inline void packGcEventBatch(RcCtrlMsg &m, const uint32_t *evIds, size_t count) {
    m = RcCtrlMsg{};
    m.type  = kCtrlGcEvent;
    const size_t n = std::min<size_t>(count, 6u);
    m.flags = static_cast<uint16_t>(n);
    if (n > 0) m.a = evIds[0];
    if (n > 1) m.b = evIds[1];
    if (n > 2) m.c = evIds[2];
    if (n > 3) m.d = evIds[3];
    if (n > 4) m.e = evIds[4];
    if (n > 5) m.f = evIds[5];
}

inline std::vector<uint32_t> unpackGcEventBatch(const RcCtrlMsg &m) {
    const uint32_t arr[6] = {m.a, m.b, m.c, m.d, m.e, m.f};
    const size_t n = (m.flags == 0u) ? 1u : std::min<size_t>(static_cast<size_t>(m.flags), 6u);
    return std::vector<uint32_t>(arr, arr + n);
}

/* Deterministic 256-bucket directory hash (`"00"`..`"ff"`) to eliminate Lustre/GPFS MDS storms at B10K. */
std::string eventBucketHex(const std::string &eventName);

struct B10kCoordConfig {
    int  worldSize          = 1;
    bool trimIngroups       = true;
    bool needUnmask         = false;
    bool allowLevel1        = true;
    bool forceLevel1        = false;
    bool forceLevel2        = false;
    bool forceDistBar       = false;
    bool allowOppDistBar    = true;
    bool dedicatedCoord     = false; /* Phase 1.1: Rank 0 acts purely as coordinator (no compute) */
    uint32_t maxActiveAncs  = 0;     /* 0 = auto: max(2 * effW, 16) */
    uint32_t stopAfterAnc   = 0;     /* >0: graceful checkpoint stop once K ancestors complete */
    uint32_t maxConsPerNode = 0;     /* Phase 1.3: 0 = auto max(1, nodeMemGiB / consMemSlotGiB) */
    uint32_t consMemSlotGiB = 180u;  /* Phase 1.3: GiB RAM budget per concurrent consolidated on a node */
    uint32_t maxBarHelpers  = 32u;   /* Phase 3.1 promoted: max Dist-BAR helper ranks (1..64) */
};

struct B10kCoordStats {
    uint64_t totalLeavesDone      = 0;
    uint64_t totalAncestorsDone   = 0;
    uint64_t level1AncestorsRun   = 0;
    uint64_t level2AncestorsRun   = 0;
    uint64_t totalMicroBatches    = 0;
    uint64_t totalChunkPairs      = 0;
    uint64_t warmTargetHits       = 0;
    uint64_t resumedLeaves        = 0;
    uint64_t resumedAncestors     = 0;
    uint64_t gcEventsReclaimed    = 0;
    uint64_t remoteGcMsgsSent     = 0;
    uint64_t nodeConsThrottles    = 0;
    uint64_t distBarGrants        = 0;
    uint64_t distBarHelperTotal   = 0;
    uint64_t ctrlMessagesHandled  = 0;
};

/*
 * Pure, MPI-independent B10K Two-Level Hierarchical Asynchronous DAG Coordinator.
 *
 * - Scales to N = 10,000 genomes (9,999 ancestors) x W = 10,000 ranks in < 15 MiB RAM.
 * - Zero O(N) scans per RPC: uses reverse dependency lists, O(log N) critical-path heaps,
 *   per-rank sticky clade buckets (Level 1), and O(1) warm-target micro-batch hash queues (Level 2).
 * - Automatically selects Level 1 (clade-sticky zero-cross-rank-PAF whole ancestor) when
 *   tree width >= W, and seamlessly transitions to Level 2 (micro-batch work-stealing) when
 *   tree width < W (e.g., B10K top spine, 10,000 ranks on 10,000 leaves, or 10-Bird on 2 ranks).
 */
class B10kDagCoordinator {
public:
    B10kDagCoordinator();

    void init(const ProgressivePlan &plan,
              const std::vector<std::pair<std::string, uint64_t>> &orderedLeaves,
              const B10kCoordConfig &cfg);

    /* Resume API: mark leaves/ancestors already committed on disk before starting workers. */
    void markResumedLeaf(uint32_t leafIdx, uint32_t numChunks);
    void markResumedAncestor(uint32_t ancIdx, uint32_t refNumChunks, int ownerRank = 0);

    /*
     * Process an incoming control message from `srcRank`.
     * Returns `(dstRank, replyMsg)` pairs to transmit immediately (may wake previously parked workers!).
     * Also appends any eventIds whose remainingConsumers just dropped to 0 into `outGcEvents`.
     */
    std::vector<std::pair<int, RcCtrlMsg>> handleMessage(int srcRank,
                                                         const RcCtrlMsg &msg,
                                                         std::vector<uint32_t> &outGcEvents);

    bool isAllDone() const noexcept {
        return completedAncestors_ >= nAnc_ ||
               (cfg_.stopAfterAnc > 0 && completedAncestors_ >= cfg_.stopAfterAnc);
    }
    bool isFullyComplete() const noexcept { return completedAncestors_ >= nAnc_; }
    bool hasFatalError() const noexcept { return fatalError_; }
    bool isEventReady(uint32_t evId) const noexcept {
        return evId < eventReady_.size() && eventReady_[evId] != 0u;
    }
    uint32_t numLeaves() const noexcept { return nLeaves_; }
    uint32_t numAncestors() const noexcept { return nAnc_; }
    uint32_t eventIdOf(const std::string &name) const;
    const std::string &eventNameOf(uint32_t evId) const;
    int32_t remainingConsumersOf(uint32_t evId) const;
    int ancestorOwnerRank(uint32_t ancIdx) const;
    uint32_t ancestorHomeRank(uint32_t ancIdx) const;
    uint32_t pairBatchCount(uint32_t ancIdx, bool isIngroup, uint32_t slotIdx, uint32_t ogStage) const;
    uint32_t ogCompletedStages(uint32_t ancIdx, uint32_t ogSlot) const;
    const B10kCoordStats &stats() const noexcept { return stats_; }

private:
    enum AncState : uint8_t {
        kAncWaiting = 0,
        kAncLevel1  = 1,
        kAncLevel2  = 2,
        kAncConsQ   = 3,
        kAncConsRun = 4,
        kAncDone    = 5
    };

    struct OgChainTrack {
        uint32_t igEvId         = kNoEventId;
        uint32_t igSlotIdx      = 0;
        uint32_t nextStage      = 0;
        uint32_t curQChunks     = 0;
        bool     inFlight       = false;
        bool     exhausted      = false;
        std::vector<uint32_t> stageBatchCounts;
    };

    struct AncNode {
        uint32_t ancIdx          = 0;
        uint32_t selfEvId        = 0;
        uint32_t treeHeight      = 0;
        uint32_t distToRoot      = 0;
        uint32_t homeRank        = 0;
        int      ownerRank       = 0;
        AncState state           = kAncWaiting;
        bool     refPublished    = false;
        bool     inReadyLocalQ   = false;

        std::vector<uint32_t> igEvIds;
        std::vector<uint32_t> ogEvIds;
        std::vector<bool>     igUnmasked;
        std::vector<bool>     igUnmaskQueued;
        std::vector<uint32_t> igEffChunks;
        uint32_t              missingFullDeps = 0;

        /* Level 2 per-pair tracking */
        std::vector<bool>     igPairLaunched;
        std::vector<bool>     igPairDone;
        std::vector<uint32_t> igPairRemBatches;
        std::vector<uint32_t> igPairNumBatches;

        std::vector<OgChainTrack> ogChains;
        std::vector<uint32_t>     ogCurRemBatches;
        std::vector<uint32_t>     ogCurNumBatches;
    };

    struct BatchItem {
        uint32_t batchId       = 0;
        uint32_t ancIdx        = 0;
        uint32_t pairEncoded   = 0;
        uint32_t chunkA        = 0;
        uint32_t qBeg          = 0;
        uint32_t qEnd          = 0;
        uint32_t batchOrderIdx = 0;
        uint32_t tgtEvId       = kNoEventId;
        uint32_t qryEvId       = kNoEventId;
        uint32_t distToRoot    = 0;
        uint32_t treeHeight    = 0;
        bool     dispatched    = false;
        bool     done          = false;
    };

    struct AncPriCmp {
        const std::vector<AncNode> *nodes = nullptr;
        AncPriCmp() = default;
        explicit AncPriCmp(const std::vector<AncNode> *n) : nodes(n) {}
        bool operator()(uint32_t x, uint32_t y) const {
            const auto &a = (*nodes)[x];
            const auto &b = (*nodes)[y];
            if (a.distToRoot != b.distToRoot) return a.distToRoot < b.distToRoot;
            if (a.treeHeight != b.treeHeight) return a.treeHeight > b.treeHeight;
            return a.ancIdx > b.ancIdx;
        }
    };

    struct BatchPriCmp {
        const std::vector<BatchItem> *items = nullptr;
        BatchPriCmp() = default;
        explicit BatchPriCmp(const std::vector<BatchItem> *it) : items(it) {}
        bool operator()(uint32_t x, uint32_t y) const {
            const auto &a = (*items)[x];
            const auto &b = (*items)[y];
            if (a.distToRoot != b.distToRoot) return a.distToRoot < b.distToRoot;
            if (a.treeHeight != b.treeHeight) return a.treeHeight > b.treeHeight;
            if (a.ancIdx != b.ancIdx) return a.ancIdx > b.ancIdx;
            return a.batchId > b.batchId;
        }
    };

    struct RankSlot {
        bool     alignWaiting      = false;
        bool     consWaiting       = false;
        bool     alignBusy         = false;
        bool     alignInGap        = false; /* ~5us gap between *Done and next kCtrlPullWork(ALIGN) */
        bool     consBusy          = false;
        bool     ownsNodeConsSlot  = false;
        uint8_t  localAncCount     = 0; /* Up to 2 pipelined L1 ancestors (1 in cons + 1 in align!) */
        uint8_t  localConsInFlight = 0;
        bool     barHelperBusy     = false;
        bool     inAlignHist       = false;
        uint32_t alignDistToRoot   = 0;
        uint32_t histDist          = 0;
        uint32_t warmTargetEv      = kNoEventId;
        uint32_t warmChunkA        = 0;
        uint32_t cores             = 1;
        uint32_t nodeId            = 0;
    };

    struct TrimTask {
        uint32_t ancIdx     = 0;
        uint32_t ogSlot     = 0;
        uint32_t stage      = 0;
        uint32_t numBatches = 0;
    };

    struct PendingBarReq {
        int      ownerRank  = 0;
        uint32_t ancIdx     = 0;
        uint32_t maxHelpers = 1;
    };

    static inline uint64_t targetChunkKey(uint32_t evId, uint32_t chunkA) {
        return (static_cast<uint64_t>(evId) << 32) | static_cast<uint64_t>(chunkA);
    }

    void onEventReady(uint32_t evId, uint32_t numChunks);
    void tryActivateAncestorLevel2Pairs(uint32_t ancIdx);
    void enqueuePairMicroBatches(uint32_t ancIdx,
                                 bool isIngroup,
                                 uint32_t slotIdx,
                                 uint32_t ogStage,
                                 uint32_t tgtEvId,
                                 uint32_t qryEvId,
                                 uint32_t numChunksA,
                                 uint32_t numChunksB);
    void checkAncestorReadyForCons(uint32_t ancIdx);
    void completeAncestor(uint32_t ancIdx,
                          int ownerRank,
                          uint32_t refNumChunks,
                          std::vector<uint32_t> &outGcEvents,
                          std::vector<std::pair<int, RcCtrlMsg>> &replies);
    void recordEventTouch(uint32_t evId, int rank);
    void releasePrevWarmTarget(int rank, uint64_t newTargetKey);
    uint32_t nodeConsLimit(uint32_t nodeId) const;
    bool nodeCanAcquireCons(int rank) const;
    void acquireNodeConsSlot(int rank);
    void releaseNodeConsSlotIfIdle(int rank);
    void syncRankAlignHist(int rank);
    bool hasHigherOrEqualQueuedAlign(uint32_t reqDist);
    bool shouldDeferAlignForBarPreempt(uint32_t candDist);
    uint32_t countInFlightEligibleForBar(uint32_t reqDist, bool includeAllNonCons) const;

    bool tryDispatchAlign(int rank, RcCtrlMsg &outMsg);
    bool tryDispatchCons(int rank, RcCtrlMsg &outMsg);
    void wakeWaitingWorkers(std::vector<std::pair<int, RcCtrlMsg>> &replies);
    void tryServePendingBarReqs(std::vector<std::pair<int, RcCtrlMsg>> &replies);

    B10kCoordConfig cfg_;
    uint32_t effWorkerRanks_     = 1;
    uint32_t nLeaves_            = 0;
    uint32_t nAnc_               = 0;
    uint32_t completedAncestors_ = 0;
    uint32_t activeL1Count_      = 0;
    uint32_t activeL2AncCount_   = 0;
    uint32_t inFlightAlignCount_ = 0;
    uint32_t inFlightConsCount_  = 0;
    bool     fatalError_         = false;
    bool     shutdownSent_       = false;

    std::vector<std::string>              eventNames_;
    std::unordered_map<std::string, uint32_t> eventNameToId_;
    std::vector<uint8_t>                  eventReady_;
    std::vector<uint32_t>                 eventNumChunks_;
    std::vector<int32_t>                  remainingConsumers_;
    std::vector<std::vector<uint32_t>>    consumersOfEvent_; /* evId -> ancIdx list */
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> ingroupPairsMeta_; /* ancIdx -> (evA, evB) */

    std::vector<AncNode>                  ancs_;
    std::vector<RankSlot>                 ranks_;
    std::vector<int>                      parkedAlignList_;
    std::vector<int>                      parkedConsList_;

    std::vector<uint32_t>                 leafQueue_;   /* popped from back (LPT) */
    std::deque<std::pair<uint32_t, uint32_t>> unmaskQueue_; /* (ancIdx, igSlot) */
    std::deque<TrimTask>                  trimQueue_;

    std::vector<std::vector<uint32_t>>    cladeReadyByRank_;
    std::priority_queue<uint32_t, std::vector<uint32_t>, AncPriCmp> readyLocalAncHeap_;
    uint32_t                              readyLocalAncLiveCount_ = 0;

    std::priority_queue<uint32_t, std::vector<uint32_t>, AncPriCmp> readyPartialAncHeap_;

    std::priority_queue<uint32_t, std::vector<uint32_t>, AncPriCmp> consHeap_;

    std::vector<BatchItem>                batches_;
    std::priority_queue<uint32_t, std::vector<uint32_t>, BatchPriCmp> batchHeap_;
    std::priority_queue<uint32_t, std::vector<uint32_t>, BatchPriCmp> unclaimedTargetHeap_;
    std::unordered_map<uint64_t, std::deque<uint32_t>> warmBatches_;
    std::unordered_map<uint64_t, uint32_t> targetInFlightCount_;
    std::unordered_map<uint64_t, int>      targetWarmOwner_;
    uint32_t                              pendingBatchCount_ = 0;

    /* Phase 1.2: Per-event remote ranks that loaded evId (for O(1) targeted remote GC broadcast!) */
    std::vector<std::vector<int>>         eventTouchRanks_;

    /* Phase 1.3: Per-physical-node concurrent `consolidated` memory admission guard */
    std::unordered_map<uint32_t, uint32_t> nodeMaxCons_;
    std::unordered_map<uint32_t, uint32_t> nodeConsOwners_;

    std::deque<PendingBarReq>             pendingBarReqs_;
    std::vector<uint32_t>                 nonConsAlignByDist_;
    uint32_t                              nonConsLeafAlignCount_    = 0;
    uint32_t                              totalNonConsAlignInFlight_ = 0;
    B10kCoordStats                        stats_{};
};

} // namespace rc_engine

#endif /* RC_ENGINE_B10K_COORD_H_ */
