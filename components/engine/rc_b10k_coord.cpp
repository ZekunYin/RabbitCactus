#include "rc_b10k_coord.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <set>
#include <stdexcept>

namespace rc_engine {

std::string eventBucketHex(const std::string &eventName) {
    /* FNV-1a 32-bit hash -> low 8 bits as 2-char lowercase hex ("00".."ff") */
    uint32_t h = 2166136261u;
    for (unsigned char c : eventName) {
        h ^= c;
        h *= 16777619u;
    }
    char buf[4];
    std::snprintf(buf, sizeof(buf), "%02x", h & 0xFFu);
    return std::string(buf, 2);
}

B10kDagCoordinator::B10kDagCoordinator()
    : readyLocalAncHeap_(AncPriCmp(&ancs_)),
      readyPartialAncHeap_(AncPriCmp(&ancs_)),
      consHeap_(AncPriCmp(&ancs_)),
      batchHeap_(BatchPriCmp(&batches_)),
      unclaimedTargetHeap_(BatchPriCmp(&batches_)) {}

void B10kDagCoordinator::init(const ProgressivePlan &plan,
                              const std::vector<std::pair<std::string, uint64_t>> &orderedLeaves,
                              const B10kCoordConfig &cfg) {
    cfg_ = cfg;
    if (cfg_.worldSize < 1) cfg_.worldSize = 1;
    if (cfg_.worldSize < 2) cfg_.dedicatedCoord = false;
    effWorkerRanks_ = cfg_.dedicatedCoord
                          ? static_cast<uint32_t>(cfg_.worldSize - 1)
                          : static_cast<uint32_t>(cfg_.worldSize);
    if (cfg_.maxActiveAncs == 0) {
        cfg_.maxActiveAncs = static_cast<uint32_t>(std::max<uint32_t>(effWorkerRanks_ * 2u, 16u));
    }
    cfg_.maxBarHelpers = std::clamp<uint32_t>(cfg_.maxBarHelpers == 0u ? 32u : cfg_.maxBarHelpers, 1u, kMaxBarHelpers);
    if (cfg_.consMemSlotGiB == 0u) cfg_.consMemSlotGiB = 180u;

    nLeaves_ = static_cast<uint32_t>(orderedLeaves.size());
    nAnc_    = static_cast<uint32_t>(plan.subproblemsPostOrder.size());
    const uint32_t nEv = nLeaves_ + nAnc_;

    eventNames_.assign(nEv, "");
    eventNameToId_.clear();
    eventNameToId_.reserve(nEv * 2u);
    for (uint32_t i = 0; i < nLeaves_; ++i) {
        eventNames_[i] = orderedLeaves[i].first;
        eventNameToId_[orderedLeaves[i].first] = i;
    }
    for (uint32_t ai = 0; ai < nAnc_; ++ai) {
        const std::string &nm = plan.subproblemsPostOrder[ai].eventName;
        eventNames_[nLeaves_ + ai] = nm;
        eventNameToId_[nm] = nLeaves_ + ai;
    }

    eventReady_.assign(nEv, 0u);
    eventNumChunks_.assign(nEv, 0u);
    remainingConsumers_.assign(nEv, 0);
    consumersOfEvent_.assign(nEv, {});
    ingroupPairsMeta_.assign(nAnc_, {});

    ancs_.clear();
    ancs_.resize(nAnc_);

    /* 1. Populate ancestors, consumer reference counts, reverse dependency lists, and tree heights */
    for (uint32_t ai = 0; ai < nAnc_; ++ai) {
        const auto &sp = plan.subproblemsPostOrder[ai];
        auto &nd = ancs_[ai];
        nd.ancIdx   = ai;
        nd.selfEvId = nLeaves_ + ai;
        nd.state    = kAncWaiting;

        std::set<uint32_t> uniqDeps;
        uint32_t maxChildH = 0;
        bool hasAncChild = false;
        nd.igEvIds.reserve(sp.ingroups.size());
        for (const auto &ig : sp.ingroups) {
            uint32_t id = eventNameToId_.at(ig);
            nd.igEvIds.push_back(id);
            uniqDeps.insert(id);
            if (id >= nLeaves_) {
                hasAncChild = true;
                maxChildH = std::max(maxChildH, ancs_[id - nLeaves_].treeHeight);
            }
        }
        nd.treeHeight = hasAncChild ? (maxChildH + 1u) : 0u;

        nd.ogEvIds.reserve(sp.outgroups.size());
        for (const auto &og : sp.outgroups) {
            uint32_t id = eventNameToId_.at(og);
            nd.ogEvIds.push_back(id);
            uniqDeps.insert(id);
        }

        nd.missingFullDeps = static_cast<uint32_t>(uniqDeps.size());
        for (uint32_t depId : uniqDeps) {
            ++remainingConsumers_[depId];
            consumersOfEvent_[depId].push_back(ai);
        }

        nd.igUnmasked.assign(sp.ingroups.size(), !cfg_.needUnmask);
        nd.igUnmaskQueued.assign(sp.ingroups.size(), false);
        nd.igEffChunks.assign(sp.ingroups.size(), 0u);

        const size_t nIgPairs = sp.ingroupPairs.size();
        ingroupPairsMeta_[ai].reserve(nIgPairs);
        for (const auto &pr : sp.ingroupPairs) {
            ingroupPairsMeta_[ai].emplace_back(eventNameToId_.at(pr.eventA), eventNameToId_.at(pr.eventB));
        }
        nd.igPairLaunched.assign(nIgPairs, false);
        nd.igPairDone.assign(nIgPairs, false);
        nd.igPairRemBatches.assign(nIgPairs, 0u);
        nd.igPairNumBatches.assign(nIgPairs, 0u);

        nd.ogChains.resize(sp.ingroups.size());
        for (size_t k = 0; k < sp.ingroups.size(); ++k) {
            nd.ogChains[k].igEvId    = nd.igEvIds[k];
            nd.ogChains[k].igSlotIdx = static_cast<uint32_t>(k);
            nd.ogChains[k].stageBatchCounts.assign(sp.outgroups.size(), 0u);
        }
        nd.ogCurRemBatches.assign(sp.ingroups.size(), 0u);
        nd.ogCurNumBatches.assign(sp.ingroups.size(), 0u);
    }

    /* 2. Top-down critical-path distance to root (reverse post-order = root to leaves!) */
    for (uint32_t rev = nAnc_; rev-- > 0;) {
        auto &nd = ancs_[rev];
        for (uint32_t igId : nd.igEvIds) {
            if (igId >= nLeaves_) {
                auto &ch = ancs_[igId - nLeaves_];
                ch.distToRoot = std::max(ch.distToRoot, nd.distToRoot + 1u);
            }
        }
    }

    /* 3. O(N) Clade-Sticky Home-Rank Assignment via DFS Post-Order Intervals!
     *    Sibling & parent ancestors inside a clade share the same homeRank, giving O(1) warm-cache
     *    locality across W = 1,000..10,000 ranks for B10K. When --dedicatedCoord is active, all
     *    clades map strictly to worker ranks [1 .. W-1]. */
    const uint64_t effW64 = static_cast<uint64_t>(effWorkerRanks_);
    const uint32_t rankBase = cfg_.dedicatedCoord ? 1u : 0u;
    for (uint32_t ai = 0; ai < nAnc_; ++ai) {
        if (ai + 1u == nAnc_) {
            ancs_[ai].homeRank = rankBase; /* Root ancestor prefers Rank 0 (or Rank 1 if dedicatedCoord) */
        } else {
            ancs_[ai].homeRank = rankBase +
                static_cast<uint32_t>((static_cast<uint64_t>(ai) * effW64) / std::max<uint64_t>(1ULL, nAnc_));
        }
        ancs_[ai].ownerRank = static_cast<int>(ancs_[ai].homeRank);
    }

    ranks_.assign(static_cast<size_t>(cfg_.worldSize), RankSlot{});
    for (int r = 0; r < cfg_.worldSize; ++r) {
        ranks_[static_cast<size_t>(r)].nodeId = static_cast<uint32_t>(r);
    }
    cladeReadyByRank_.assign(static_cast<size_t>(cfg_.worldSize), {});
    readyLocalAncHeap_   = std::priority_queue<uint32_t, std::vector<uint32_t>, AncPriCmp>(AncPriCmp{&ancs_});
    readyPartialAncHeap_ = std::priority_queue<uint32_t, std::vector<uint32_t>, AncPriCmp>(AncPriCmp{&ancs_});
    consHeap_            = std::priority_queue<uint32_t, std::vector<uint32_t>, AncPriCmp>(AncPriCmp{&ancs_});
    batchHeap_           = std::priority_queue<uint32_t, std::vector<uint32_t>, BatchPriCmp>(BatchPriCmp{&batches_});
    unclaimedTargetHeap_ = std::priority_queue<uint32_t, std::vector<uint32_t>, BatchPriCmp>(BatchPriCmp{&batches_});
    warmBatches_.clear();
    targetInFlightCount_.clear();
    targetWarmOwner_.clear();
    eventTouchRanks_.assign(nEv, {});
    nodeMaxCons_.clear();
    nodeConsOwners_.clear();

    /* Push leaves in ascending size order so leafQueue_.back() pops LARGEST leaf first (LPT) */
    leafQueue_.clear();
    leafQueue_.reserve(nLeaves_);
    for (uint32_t i = nLeaves_; i-- > 0;) {
        leafQueue_.push_back(i);
    }

    completedAncestors_ = 0;
    activeL1Count_      = 0;
    activeL2AncCount_   = 0;
    inFlightAlignCount_ = 0;
    inFlightConsCount_  = 0;
    readyLocalAncLiveCount_ = 0;
    pendingBatchCount_  = 0;
    nonConsAlignByDist_.clear();
    nonConsLeafAlignCount_     = 0;
    totalNonConsAlignInFlight_ = 0;
    fatalError_         = false;
    shutdownSent_       = false;
    stats_              = B10kCoordStats{};
}

uint32_t B10kDagCoordinator::eventIdOf(const std::string &name) const {
    return eventNameToId_.at(name);
}

const std::string &B10kDagCoordinator::eventNameOf(uint32_t evId) const {
    return eventNames_.at(evId);
}

int32_t B10kDagCoordinator::remainingConsumersOf(uint32_t evId) const {
    return remainingConsumers_.at(evId);
}

int B10kDagCoordinator::ancestorOwnerRank(uint32_t ancIdx) const {
    return ancs_.at(ancIdx).ownerRank;
}

uint32_t B10kDagCoordinator::ancestorHomeRank(uint32_t ancIdx) const {
    return ancs_.at(ancIdx).homeRank;
}

uint32_t B10kDagCoordinator::pairBatchCount(uint32_t ancIdx, bool isIngroup, uint32_t slotIdx, uint32_t ogStage) const {
    const auto &nd = ancs_.at(ancIdx);
    if (isIngroup) return nd.igPairNumBatches.at(slotIdx);
    return nd.ogChains.at(slotIdx).stageBatchCounts.at(ogStage);
}

uint32_t B10kDagCoordinator::ogCompletedStages(uint32_t ancIdx, uint32_t ogSlot) const {
    return ancs_.at(ancIdx).ogChains.at(ogSlot).nextStage;
}

void B10kDagCoordinator::markResumedLeaf(uint32_t leafIdx, uint32_t numChunks) {
    if (leafIdx >= nLeaves_ || eventReady_[leafIdx]) return;
    /* Remove from leafQueue_ */
    auto it = std::find(leafQueue_.begin(), leafQueue_.end(), leafIdx);
    if (it != leafQueue_.end()) leafQueue_.erase(it);
    ++stats_.resumedLeaves;
    ++stats_.totalLeavesDone;
    onEventReady(leafIdx, std::max<uint32_t>(1u, numChunks));
}

void B10kDagCoordinator::markResumedAncestor(uint32_t ancIdx, uint32_t refNumChunks, int ownerRank) {
    if (ancIdx >= nAnc_ || ancs_[ancIdx].state == kAncDone) return;
    auto &nd = ancs_[ancIdx];
    if (nd.inReadyLocalQ && readyLocalAncLiveCount_ > 0) --readyLocalAncLiveCount_;
    nd.inReadyLocalQ = false;
    nd.state         = kAncDone;
    nd.ownerRank     = ownerRank;
    nd.refPublished  = true;
    ++completedAncestors_;
    ++stats_.resumedAncestors;
    ++stats_.totalAncestorsDone;

    /* Decrement consumer refcounts of dependencies */
    std::set<uint32_t> uniqDeps;
    for (uint32_t id : nd.igEvIds) uniqDeps.insert(id);
    for (uint32_t id : nd.ogEvIds) uniqDeps.insert(id);
    for (uint32_t depId : uniqDeps) {
        if (remainingConsumers_[depId] > 0) --remainingConsumers_[depId];
    }
    if (refNumChunks > 0 || remainingConsumers_[nd.selfEvId] > 0) {
        onEventReady(nd.selfEvId, std::max<uint32_t>(1u, refNumChunks));
    }
}

void B10kDagCoordinator::onEventReady(uint32_t evId, uint32_t numChunks) {
    if (eventReady_[evId]) return;
    eventReady_[evId]     = 1u;
    eventNumChunks_[evId] = std::max<uint32_t>(1u, numChunks);

    for (uint32_t ancIdx : consumersOfEvent_[evId]) {
        auto &nd = ancs_[ancIdx];
        if (nd.state == kAncDone) continue;

        if (nd.missingFullDeps > 0) --nd.missingFullDeps;

        if (!cfg_.needUnmask) {
            for (size_t k = 0; k < nd.igEvIds.size(); ++k) {
                if (nd.igEvIds[k] == evId) {
                    nd.igEffChunks[k] = eventNumChunks_[evId];
                    if (nd.ogChains[k].nextStage == 0) nd.ogChains[k].curQChunks = eventNumChunks_[evId];
                }
            }
        }

        if (nd.state == kAncLevel2) {
            /* Already running in Level 2 -> immediately unlock any newly runnable pairs/unmasks! */
            tryActivateAncestorLevel2Pairs(ancIdx);
            checkAncestorReadyForCons(ancIdx);
        } else if (nd.state == kAncWaiting) {
            if (nd.missingFullDeps == 0 && !nd.inReadyLocalQ) {
                nd.inReadyLocalQ = true;
                ++readyLocalAncLiveCount_;
                readyLocalAncHeap_.push(ancIdx);
                cladeReadyByRank_[nd.homeRank].push_back(ancIdx);
            } else if (nAnc_ <= 64u) {
                /* Small trees (e.g. 10-Bird): allow partial leaf-ready pair overlap during CAF, matching v9! */
                readyPartialAncHeap_.push(ancIdx);
            }
        }
    }
}

void B10kDagCoordinator::enqueuePairMicroBatches(uint32_t ancIdx,
                                                 bool isIngroup,
                                                 uint32_t slotIdx,
                                                 uint32_t ogStage,
                                                 uint32_t tgtEvId,
                                                 uint32_t qryEvId,
                                                 uint32_t numChunksA,
                                                 uint32_t numChunksB) {
    numChunksA = std::max<uint32_t>(1u, numChunksA);
    numChunksB = std::max<uint32_t>(1u, numChunksB);

    const auto &nd = ancs_[ancIdx];
    const uint32_t W = effWorkerRanks_;

    /* Adaptive micro-batch sizing (Phase 0/1.2 warm-TargetIndex stickiness + Lustre MDS protection):
     *  - Factors in active L2 ancestor concurrency (`activeL2AncCount_`) so wide B10K trees (>=16 active
     *    ancestors with <=2 ranks/ancestor) batch up to 8 query chunks to suppress Lustre MDS file counts,
     *    while narrow/critical-path trees cap at 4 query chunks to avoid `trimIngroups` tail stragglers
     *    (relying on `targetWarmOwner_` O(1) stickiness for 60-75% warm TargetIndex hits without huge batches!). */
    uint32_t qPerBatch = 1u;
    if (numChunksB > 1u) {
        const uint32_t effAncs = std::max<uint32_t>(1u, activeL2AncCount_);
        const uint32_t effW    = std::max<uint32_t>(1u, (W + effAncs - 1u) / effAncs);
        const uint32_t desiredTotalBatches = std::max<uint32_t>(effW * 3u, numChunksA);
        const uint32_t batchesPerA = std::max<uint32_t>(1u, (desiredTotalBatches + numChunksA - 1u) / numChunksA);
        const uint32_t qCap = (effAncs >= 16u && effW <= 2u) ? 8u : 4u;
        qPerBatch = std::max<uint32_t>(1u, (numChunksB + batchesPerA - 1u) / batchesPerA);
        qPerBatch = std::min<uint32_t>(qPerBatch, qCap);
    }

    const uint32_t enc = encodePairSlot(isIngroup, slotIdx, ogStage);
    uint32_t orderIdx  = 0u;

    for (uint32_t ia = 0; ia < numChunksA; ++ia) {
        const uint64_t tKey = targetChunkKey(tgtEvId, ia);
        auto &wdq = warmBatches_[tKey];
        const bool isUnowned = (targetInFlightCount_[tKey] == 0u) &&
                               (targetWarmOwner_.find(tKey) == targetWarmOwner_.end());
        const bool prependHighPri = !wdq.empty() && (nd.distToRoot > batches_[wdq.front()].distToRoot);
        bool pushedHead = false;
        std::vector<uint32_t> newBids;
        if (prependHighPri) newBids.reserve((numChunksB + qPerBatch - 1u) / qPerBatch);
        for (uint32_t ib = 0; ib < numChunksB; ib += qPerBatch) {
            const uint32_t qEnd = std::min<uint32_t>(numChunksB, ib + qPerBatch);
            const uint32_t bid  = static_cast<uint32_t>(batches_.size());
            batches_.push_back(BatchItem{
                bid, ancIdx, enc, ia, ib, qEnd, orderIdx++,
                tgtEvId, qryEvId, nd.distToRoot, nd.treeHeight, false, false
            });
            batchHeap_.push(bid);
            if (prependHighPri) {
                newBids.push_back(bid);
            } else {
                wdq.push_back(bid);
            }
            if (isUnowned && !pushedHead) {
                unclaimedTargetHeap_.push(bid);
                pushedHead = true;
            }
            ++pendingBatchCount_;
            ++stats_.totalMicroBatches;
        }
        if (prependHighPri) {
            for (auto rit = newBids.rbegin(); rit != newBids.rend(); ++rit) {
                wdq.push_front(*rit);
            }
        }
    }

    auto &mnd = ancs_[ancIdx];
    if (isIngroup) {
        mnd.igPairNumBatches[slotIdx] = orderIdx;
        mnd.igPairRemBatches[slotIdx] = orderIdx;
    } else {
        mnd.ogCurNumBatches[slotIdx] = orderIdx;
        mnd.ogCurRemBatches[slotIdx] += orderIdx;
        mnd.ogChains[slotIdx].stageBatchCounts[ogStage] = orderIdx;
    }
}

void B10kDagCoordinator::tryActivateAncestorLevel2Pairs(uint32_t ancIdx) {
    auto &nd = ancs_[ancIdx];
    if (nd.state != kAncLevel2) return;

    /* 1. Trigger unmasking if required */
    if (cfg_.needUnmask) {
        for (size_t k = 0; k < nd.igEvIds.size(); ++k) {
            uint32_t igId = nd.igEvIds[k];
            if (!nd.igUnmasked[k] && !nd.igUnmaskQueued[k] && eventReady_[igId]) {
                nd.igUnmaskQueued[k] = true;
                unmaskQueue_.emplace_back(ancIdx, static_cast<uint32_t>(k));
            }
        }
    }

    /* Map eventId -> local ingroup slot index for fast effective-chunk lookup */
    auto findIgSlot = [&](uint32_t evId) -> int {
        for (size_t k = 0; k < nd.igEvIds.size(); ++k) {
            if (nd.igEvIds[k] == evId) return static_cast<int>(k);
        }
        return -1;
    };

    /* 2. Ingroup-vs-ingroup pairs */
    const auto &pairs = ingroupPairsMeta_[ancIdx];
    for (size_t pi = 0; pi < pairs.size(); ++pi) {
        if (nd.igPairLaunched[pi]) continue;
        int sa = findIgSlot(pairs[pi].first);
        int sb = findIgSlot(pairs[pi].second);
        if (sa >= 0 && sb >= 0 &&
            eventReady_[pairs[pi].first] && eventReady_[pairs[pi].second] &&
            nd.igUnmasked[static_cast<size_t>(sa)] && nd.igUnmasked[static_cast<size_t>(sb)]) {
            nd.igPairLaunched[pi] = true;
            uint32_t nA = nd.igEffChunks[static_cast<size_t>(sa)];
            uint32_t nB = nd.igEffChunks[static_cast<size_t>(sb)];
            enqueuePairMicroBatches(ancIdx, true, static_cast<uint32_t>(pi), 0u,
                                    pairs[pi].first, pairs[pi].second, nA, nB);
        }
    }

    /* 3. Outgroup chains */
    for (size_t ki = 0; ki < nd.ogChains.size(); ++ki) {
        auto &oc = nd.ogChains[ki];
        if (nd.ogEvIds.empty() || oc.exhausted) continue;
        if (!eventReady_[oc.igEvId] || !nd.igUnmasked[ki]) continue;

        if (cfg_.trimIngroups) {
            if (!oc.inFlight && oc.nextStage < nd.ogEvIds.size()) {
                uint32_t ogEv = nd.ogEvIds[oc.nextStage];
                if (eventReady_[ogEv]) {
                    oc.inFlight = true;
                    uint32_t qEv = (oc.nextStage == 0) ? oc.igEvId : kSubseqEventId;
                    uint32_t nA  = eventNumChunks_[ogEv];
                    uint32_t nB  = (oc.nextStage == 0) ? nd.igEffChunks[ki] : oc.curQChunks;
                    enqueuePairMicroBatches(ancIdx, false, static_cast<uint32_t>(ki), oc.nextStage,
                                            ogEv, qEv, nA, nB);
                }
            }
        } else {
            while (oc.nextStage < nd.ogEvIds.size()) {
                uint32_t ogEv = nd.ogEvIds[oc.nextStage];
                if (!eventReady_[ogEv]) break;
                uint32_t stage = oc.nextStage++;
                uint32_t nA = nd.igEffChunks[ki];
                uint32_t nB = eventNumChunks_[ogEv];
                enqueuePairMicroBatches(ancIdx, false, static_cast<uint32_t>(ki), stage,
                                        oc.igEvId, ogEv, nA, nB);
            }
        }
    }
}

void B10kDagCoordinator::checkAncestorReadyForCons(uint32_t ancIdx) {
    auto &nd = ancs_[ancIdx];
    if (nd.state != kAncLevel2) return;
    if (nd.missingFullDeps > 0) return;
    for (bool u : nd.igUnmasked) if (!u) return;
    for (bool d : nd.igPairDone) if (!d) return;

    for (size_t ki = 0; ki < nd.ogChains.size(); ++ki) {
        const auto &oc = nd.ogChains[ki];
        if (!nd.ogEvIds.empty() && !oc.exhausted) {
            if (cfg_.trimIngroups) {
                if (oc.inFlight || oc.nextStage < nd.ogEvIds.size()) return;
            } else {
                if (oc.nextStage < nd.ogEvIds.size() || nd.ogCurRemBatches[ki] > 0) return;
            }
        }
    }

    nd.state = kAncConsQ;
    if (activeL2AncCount_ > 0) --activeL2AncCount_;
    consHeap_.push(ancIdx);
}

void B10kDagCoordinator::recordEventTouch(uint32_t evId, int rank) {
    if (rank <= 0 || evId >= eventTouchRanks_.size()) return;
    auto &vec = eventTouchRanks_[evId];
    for (int r : vec) {
        if (r == rank) return;
    }
    vec.push_back(rank);
}

void B10kDagCoordinator::releasePrevWarmTarget(int rank, uint64_t newTargetKey) {
    auto &rs = ranks_[static_cast<size_t>(rank)];
    if (rs.warmTargetEv == kNoEventId) return;
    const uint64_t prevKey = targetChunkKey(rs.warmTargetEv, rs.warmChunkA);
    if (prevKey == newTargetKey) return;
    auto itOw = targetWarmOwner_.find(prevKey);
    if (itOw != targetWarmOwner_.end() && itOw->second == rank) {
        targetWarmOwner_.erase(itOw);
        auto itInf = targetInFlightCount_.find(prevKey);
        if (itInf == targetInFlightCount_.end() || itInf->second == 0u) {
            auto itW = warmBatches_.find(prevKey);
            if (itW != warmBatches_.end()) {
                auto &dq = itW->second;
                while (!dq.empty() && batches_[dq.front()].dispatched) dq.pop_front();
                if (!dq.empty()) {
                    unclaimedTargetHeap_.push(dq.front());
                } else {
                    warmBatches_.erase(itW);
                }
            }
        }
    }
}

uint32_t B10kDagCoordinator::nodeConsLimit(uint32_t nodeId) const {
    auto it = nodeMaxCons_.find(nodeId);
    if (it != nodeMaxCons_.end()) return it->second;
    return (cfg_.maxConsPerNode > 0u) ? cfg_.maxConsPerNode : UINT32_MAX;
}

bool B10kDagCoordinator::nodeCanAcquireCons(int rank) const {
    const auto &rs = ranks_[static_cast<size_t>(rank)];
    if (rs.ownsNodeConsSlot) return true;
    const uint32_t lim = nodeConsLimit(rs.nodeId);
    auto it = nodeConsOwners_.find(rs.nodeId);
    const uint32_t cur = (it != nodeConsOwners_.end()) ? it->second : 0u;
    return cur < lim;
}

void B10kDagCoordinator::acquireNodeConsSlot(int rank) {
    auto &rs = ranks_[static_cast<size_t>(rank)];
    if (!rs.ownsNodeConsSlot) {
        rs.ownsNodeConsSlot = true;
        ++nodeConsOwners_[rs.nodeId];
    }
}

void B10kDagCoordinator::releaseNodeConsSlotIfIdle(int rank) {
    auto &rs = ranks_[static_cast<size_t>(rank)];
    if (rs.ownsNodeConsSlot && !rs.consBusy && rs.localAncCount == 0u) {
        rs.ownsNodeConsSlot = false;
        auto it = nodeConsOwners_.find(rs.nodeId);
        if (it != nodeConsOwners_.end()) {
            if (it->second > 1u) --it->second;
            else nodeConsOwners_.erase(it);
        }
    }
}

void B10kDagCoordinator::completeAncestor(uint32_t ancIdx,
                                          int ownerRank,
                                          uint32_t refNumChunks,
                                          std::vector<uint32_t> &outGcEvents,
                                          std::vector<std::pair<int, RcCtrlMsg>> &replies) {
    auto &nd = ancs_[ancIdx];
    if (nd.state == kAncDone) return;
    if (nd.state == kAncLevel1 && activeL1Count_ > 0) --activeL1Count_;
    if (nd.state == kAncLevel2 && activeL2AncCount_ > 0) --activeL2AncCount_;

    nd.state     = kAncDone;
    nd.ownerRank = ownerRank;
    ++completedAncestors_;
    ++stats_.totalAncestorsDone;

    if (!nd.refPublished) {
        nd.refPublished = true;
        if (remainingConsumers_[nd.selfEvId] > 0) {
            onEventReady(nd.selfEvId, std::max<uint32_t>(1u, refNumChunks));
        }
    }

    /* Decrement consumer ref-counts of all unique inputs; reclaim immediately when count hits 0
     * AND notify only the remote ranks that actually loaded each dead genome (O(1) targeted GC!). */
    std::set<uint32_t> uniqDeps;
    for (uint32_t id : nd.igEvIds) uniqDeps.insert(id);
    for (uint32_t id : nd.ogEvIds) uniqDeps.insert(id);

    std::unordered_map<int, std::vector<uint32_t>> remoteGcByRank;
    for (uint32_t depId : uniqDeps) {
        if (remainingConsumers_[depId] > 0) {
            --remainingConsumers_[depId];
            if (remainingConsumers_[depId] == 0) {
                outGcEvents.push_back(depId);
                ++stats_.gcEventsReclaimed;
                if (depId < eventTouchRanks_.size() && !eventTouchRanks_[depId].empty()) {
                    for (int r : eventTouchRanks_[depId]) {
                        remoteGcByRank[r].push_back(depId);
                    }
                    std::vector<int>().swap(eventTouchRanks_[depId]);
                }
            }
        }
    }
    for (const auto &kv : remoteGcByRank) {
        const int r = kv.first;
        const auto &evs = kv.second;
        for (size_t off = 0; off < evs.size(); off += 6u) {
            RcCtrlMsg gm{};
            packGcEventBatch(gm, evs.data() + off, evs.size() - off);
            replies.emplace_back(r, gm);
            ++stats_.remoteGcMsgsSent;
        }
    }
}

void B10kDagCoordinator::syncRankAlignHist(int rank) {
    auto &rs = ranks_[static_cast<size_t>(rank)];
    const bool want = !(cfg_.dedicatedCoord && rank == 0) &&
                      !rs.consBusy && rs.localAncCount == 0 && !rs.barHelperBusy &&
                      (rs.alignBusy || rs.alignInGap);
    const uint32_t newDist = rs.alignDistToRoot;
    if (rs.inAlignHist && (!want || rs.histDist != newDist)) {
        if (rs.histDist == UINT32_MAX) {
            if (nonConsLeafAlignCount_ > 0) --nonConsLeafAlignCount_;
        } else if (rs.histDist < nonConsAlignByDist_.size() && nonConsAlignByDist_[rs.histDist] > 0) {
            --nonConsAlignByDist_[rs.histDist];
        }
        if (totalNonConsAlignInFlight_ > 0) --totalNonConsAlignInFlight_;
        rs.inAlignHist = false;
    }
    if (want && !rs.inAlignHist) {
        if (newDist == UINT32_MAX) {
            ++nonConsLeafAlignCount_;
        } else {
            if (newDist >= nonConsAlignByDist_.size()) nonConsAlignByDist_.resize(newDist + 1u, 0u);
            ++nonConsAlignByDist_[newDist];
        }
        ++totalNonConsAlignInFlight_;
        rs.histDist    = newDist;
        rs.inAlignHist = true;
    }
}

bool B10kDagCoordinator::hasHigherOrEqualQueuedAlign(uint32_t reqDist) {
    if (!leafQueue_.empty()) return true;
    for (const auto &tt : trimQueue_) {
        if (ancs_[tt.ancIdx].distToRoot >= reqDist) return true;
    }
    for (const auto &u : unmaskQueue_) {
        if (ancs_[u.first].distToRoot >= reqDist) return true;
    }
    while (!batchHeap_.empty() && batches_[batchHeap_.top()].dispatched) {
        batchHeap_.pop();
    }
    if (!batchHeap_.empty() && batches_[batchHeap_.top()].distToRoot >= reqDist) return true;

    while (!readyLocalAncHeap_.empty()) {
        uint32_t c = readyLocalAncHeap_.top();
        if (ancs_[c].state == kAncWaiting && ancs_[c].inReadyLocalQ) {
            if (ancs_[c].distToRoot >= reqDist) return true;
            break;
        }
        readyLocalAncHeap_.pop();
    }
    while (!readyPartialAncHeap_.empty()) {
        uint32_t c = readyPartialAncHeap_.top();
        if (ancs_[c].state != kAncWaiting) {
            readyPartialAncHeap_.pop();
            continue;
        }
        if (ancs_[c].distToRoot < reqDist) break;
        bool hasRunnable = false;
        const auto &nd = ancs_[c];
        for (const auto &pr : ingroupPairsMeta_[c]) {
            if (eventReady_[pr.first] && eventReady_[pr.second]) { hasRunnable = true; break; }
        }
        if (!hasRunnable && !nd.ogEvIds.empty()) {
            for (uint32_t igId : nd.igEvIds) {
                if (eventReady_[igId] && eventReady_[nd.ogEvIds[0]]) { hasRunnable = true; break; }
            }
        }
        if (hasRunnable) return true;
        readyPartialAncHeap_.pop();
    }
    return false;
}

bool B10kDagCoordinator::shouldDeferAlignForBarPreempt(uint32_t candDist) {
    if (pendingBarReqs_.empty() || effWorkerRanks_ < 2u) return false;
    if (cfg_.forceDistBar) return (candDist != UINT32_MAX);
    if (!cfg_.allowOppDistBar) return false;
    const uint32_t reqDist = ancs_[pendingBarReqs_.front().ancIdx].distToRoot;
    if (candDist >= reqDist) return false;
    return !hasHigherOrEqualQueuedAlign(reqDist);
}

uint32_t B10kDagCoordinator::countInFlightEligibleForBar(uint32_t reqDist, bool includeAllNonCons) const {
    if (includeAllNonCons) {
        /* Exclude leaves from forced wait only if leafQueue_ not empty? No: leaves finish fast and then pull work! */
        return totalNonConsAlignInFlight_;
    }
    uint32_t cnt = 0;
    const size_t lim = std::min<size_t>(static_cast<size_t>(reqDist), nonConsAlignByDist_.size());
    for (size_t d = 0; d < lim; ++d) cnt += nonConsAlignByDist_[d];
    return cnt;
}

bool B10kDagCoordinator::tryDispatchAlign(int rank, RcCtrlMsg &outMsg) {
    if (cfg_.dedicatedCoord && rank == 0) return false;
    auto &rs = ranks_[static_cast<size_t>(rank)];
    if (rs.alignBusy || rs.barHelperBusy) return false;
    /* Isolate active CAF/BAR/Ref on `consBusy` ranks from full-node LASTZ contention whenever
     * at least one other non-`consBusy` worker rank exists (prevents 2x Socket-0 oversubscription,
     * NUMA memory spill, and waitUntilAlignIdleForBar stalls before Dist-BAR). */
    if (rs.consBusy && effWorkerRanks_ >= 2u && inFlightConsCount_ < effWorkerRanks_) {
        return false;
    }

    /* 1. Leaf preprocessing (LPT largest-first) */
    if (!leafQueue_.empty()) {
        releasePrevWarmTarget(rank, UINT64_MAX);
        uint32_t leafIdx = leafQueue_.back();
        leafQueue_.pop_back();
        rs.alignBusy       = true;
        rs.alignDistToRoot = UINT32_MAX;
        syncRankAlignHist(rank);
        ++inFlightAlignCount_;
        outMsg      = RcCtrlMsg{};
        outMsg.type = kCtrlAssignLeaf;
        outMsg.a    = leafIdx;
        return true;
    }

    /* 2. High-priority fast pair post-processing (`trimIngroups` unlocking ogStage+1 / Cons!)
     *    P3: Keep warm TargetIndex ownership across fast trim tasks (trim does not evict LASTZ cache!). */
    if (!trimQueue_.empty()) {
        const TrimTask &frontTt = trimQueue_.front();
        const uint32_t trimDist = (frontTt.ancIdx < ancs_.size()) ? ancs_[frontTt.ancIdx].distToRoot : 0u;
        if (shouldDeferAlignForBarPreempt(trimDist)) return false;
        TrimTask tt = trimQueue_.front();
        trimQueue_.pop_front();
        rs.alignBusy       = true;
        rs.alignDistToRoot = trimDist;
        syncRankAlignHist(rank);
        ++inFlightAlignCount_;
        if (tt.ancIdx < ancs_.size() && tt.ogSlot < ancs_[tt.ancIdx].igEvIds.size()) {
            recordEventTouch(ancs_[tt.ancIdx].igEvIds[tt.ogSlot], rank);
        }
        outMsg      = RcCtrlMsg{};
        outMsg.type = kCtrlAssignPairTrim;
        outMsg.a    = tt.ancIdx;
        outMsg.b    = tt.ogSlot;
        outMsg.c    = tt.stage;
        outMsg.d    = tt.numBatches;
        return true;
    }

    /* 3. Unmasking (only when --remask / unmaskAction != "none")
     *    P3: Keep warm TargetIndex ownership across unmask tasks too. */
    if (!unmaskQueue_.empty()) {
        const uint32_t umDist = (unmaskQueue_.front().first < ancs_.size())
                                    ? ancs_[unmaskQueue_.front().first].distToRoot
                                    : 0u;
        if (shouldDeferAlignForBarPreempt(umDist)) return false;
        auto [ai, igSlot] = unmaskQueue_.front();
        unmaskQueue_.pop_front();
        rs.alignBusy       = true;
        rs.alignDistToRoot = umDist;
        syncRankAlignHist(rank);
        ++inFlightAlignCount_;
        if (ai < ancs_.size() && igSlot < ancs_[ai].igEvIds.size()) {
            recordEventTouch(ancs_[ai].igEvIds[igSlot], rank);
        }
        outMsg      = RcCtrlMsg{};
        outMsg.type = kCtrlAssignUnmask;
        outMsg.a    = ai;
        outMsg.b    = igSlot;
        return true;
    }

    /* Helper: prune already-dispatched items from batchHeap_ top */
    auto pruneBatchHeap = [&]() {
        while (!batchHeap_.empty() && batches_[batchHeap_.top()].dispatched) {
            batchHeap_.pop();
        }
    };

    /* 4. Existing Level-2 LASTZ micro-batches:
     *    (a) O(1) warm TargetIndex hit first — STRICTLY within the same/higher critical-path
     *        wave (distToRoot >= topDist) so lower-priority ancestors NEVER stall the critical path!
     *    (b) Else claim a DISTINCT unclaimed/unowned (tgtEv, chunkA) AT topDist priority!
     *    (c) Else tail work-steal from batchHeap_ when all topDist TargetChunks are already claimed! */
    pruneBatchHeap();
    if (!batchHeap_.empty()) {
        const uint32_t topDist = batches_[batchHeap_.top()].distToRoot;
        if (shouldDeferAlignForBarPreempt(topDist)) return false;
        uint32_t chosenBid = UINT32_MAX;

        if (rs.warmTargetEv != kNoEventId) {
            auto itW = warmBatches_.find(targetChunkKey(rs.warmTargetEv, rs.warmChunkA));
            if (itW != warmBatches_.end()) {
                auto &dq = itW->second;
                while (!dq.empty() && batches_[dq.front()].dispatched) dq.pop_front();
                if (!dq.empty()) {
                    if (batches_[dq.front()].distToRoot >= topDist) {
                        chosenBid = dq.front();
                        dq.pop_front();
                        ++stats_.warmTargetHits;
                    } else {
                        /* Scan for any same/higher-priority batch sharing this rank's warm TargetIndex! */
                        for (auto it = dq.begin(); it != dq.end(); ++it) {
                            if (!batches_[*it].dispatched && batches_[*it].distToRoot >= topDist) {
                                chosenBid = *it;
                                dq.erase(it);
                                ++stats_.warmTargetHits;
                                break;
                            }
                        }
                    }
                }
                if (dq.empty()) warmBatches_.erase(itW);
            }
        }
        if (chosenBid == UINT32_MAX) {
            /* Spread cold dispatches across distinct unclaimed/unowned TargetChunks strictly at
             * topDist priority. Because unclaimedTargetHeap_ is ordered by distToRoot DESC first,
             * stopping without popping once top().distToRoot < topDist preserves lower waves intact! */
            while (!unclaimedTargetHeap_.empty()) {
                uint32_t cand = unclaimedTargetHeap_.top();
                if (batches_[cand].dispatched) {
                    unclaimedTargetHeap_.pop();
                    continue;
                }
                if (batches_[cand].distToRoot < topDist) {
                    break;
                }
                unclaimedTargetHeap_.pop();
                const uint64_t ck = targetChunkKey(batches_[cand].tgtEvId, batches_[cand].chunkA);
                if (targetInFlightCount_[ck] > 0u) continue;
                auto itOw = targetWarmOwner_.find(ck);
                if (itOw != targetWarmOwner_.end() && itOw->second != rank) continue;
                chosenBid = cand;
                break;
            }
        }
        bool wasTailSteal = false;
        if (chosenBid == UINT32_MAX) {
            /* P3 Balanced Tail Work-Stealing: spread steals across owned TargetChunks at topDist
             * with the largest (remaining / (1 + inFlight)) ratio instead of piling all stealers
             * onto the single top targetChunk! */
            wasTailSteal = true;
            if (targetWarmOwner_.size() <= 64u) {
                uint64_t bestKey = 0;
                double   bestScore = -1.0;
                for (const auto &kv : targetWarmOwner_) {
                    auto itW = warmBatches_.find(kv.first);
                    if (itW == warmBatches_.end()) continue;
                    auto &dq = itW->second;
                    while (!dq.empty() && batches_[dq.front()].dispatched) dq.pop_front();
                    while (!dq.empty() && batches_[dq.back()].dispatched) dq.pop_back();
                    if (dq.empty()) continue;
                    uint32_t remHi = 0u;
                    for (uint32_t b : dq) {
                        if (!batches_[b].dispatched && batches_[b].distToRoot >= topDist) ++remHi;
                    }
                    if (remHi == 0u) continue;
                    const uint32_t inf = targetInFlightCount_.count(kv.first) ? targetInFlightCount_[kv.first] : 0u;
                    const double sc = static_cast<double>(remHi) / static_cast<double>(1u + inf);
                    if (sc > bestScore) {
                        bestScore = sc;
                        bestKey   = kv.first;
                    }
                }
                if (bestScore > 0.0) {
                    auto &dq = warmBatches_[bestKey];
                    for (auto rit = dq.rbegin(); rit != dq.rend(); ++rit) {
                        if (!batches_[*rit].dispatched && batches_[*rit].distToRoot >= topDist) {
                            chosenBid = *rit;
                            dq.erase(std::next(rit).base());
                            break;
                        }
                    }
                    if (dq.empty()) warmBatches_.erase(bestKey);
                }
            }
            if (chosenBid == UINT32_MAX) {
                chosenBid = batchHeap_.top();
                batchHeap_.pop();
            }
        }

        auto &bi = batches_[chosenBid];
        bi.dispatched = true;
        if (pendingBatchCount_ > 0) --pendingBatchCount_;
        const uint64_t chosenTKey = targetChunkKey(bi.tgtEvId, bi.chunkA);
        releasePrevWarmTarget(rank, chosenTKey);
        const uint32_t prevInf = targetInFlightCount_[chosenTKey];
        targetInFlightCount_[chosenTKey] = prevInf + 1u;
        if (!rs.consBusy) {
            /* Do not clobber an active warm owner when tail-stealing! */
            auto itOw = targetWarmOwner_.find(chosenTKey);
            if (!wasTailSteal || itOw == targetWarmOwner_.end() || prevInf == 0u) {
                targetWarmOwner_[chosenTKey] = rank;
            }
        }
        rs.alignBusy       = true;
        rs.alignDistToRoot = bi.distToRoot;
        rs.warmTargetEv    = bi.tgtEvId;
        rs.warmChunkA      = bi.chunkA;
        syncRankAlignHist(rank);
        ++inFlightAlignCount_;

        recordEventTouch(bi.tgtEvId, rank);
        recordEventTouch(bi.qryEvId, rank);

        outMsg      = RcCtrlMsg{};
        outMsg.type = kCtrlAssignBatch;
        outMsg.a    = bi.batchId;
        outMsg.b    = bi.ancIdx;
        outMsg.c    = bi.pairEncoded;
        outMsg.d    = bi.chunkA;
        outMsg.e    = bi.qBeg;
        outMsg.f    = bi.qEnd;
        outMsg.u0   = bi.batchOrderIdx;
        outMsg.u1   = bi.tgtEvId;
        outMsg.u2   = bi.qryEvId;
        return true;
    }

    /* 5. Activate a new ready ancestor — Adaptive Level 1 (clade-sticky local) vs Level 2 (work-stealing)! */
    const uint32_t remUnfinished = nAnc_ - completedAncestors_;
    const uint32_t W = effWorkerRanks_;
    const uint32_t totalL1Parallelism = activeL1Count_ + readyLocalAncLiveCount_;
    const bool canTakeL1 = (!rs.alignBusy && rs.localAncCount < 2u &&
                            (rs.localAncCount > 0 || !rs.consBusy) && nodeCanAcquireCons(rank));
    /* On small trees (nAnc < 32, e.g. 10-Bird on W=2), only commit a rank exclusively to Level 1
     * when at least W unstarted full ancestors are ready simultaneously; otherwise use Level 2 so
     * ALL W ranks swarm the sole critical-path ancestor at 100% combined cores! */
    const bool wideEnoughForL1 = (nAnc_ >= 32u)
                                     ? (totalL1Parallelism >= W && readyLocalAncLiveCount_ > 0 && remUnfinished >= W)
                                     : (readyLocalAncLiveCount_ >= W && remUnfinished >= 2u * W);
    const bool wantLevel1 =
        (cfg_.forceLevel1 && canTakeL1) ||
        (!cfg_.forceLevel2 && cfg_.allowLevel1 && canTakeL1 && (W == 1u || wideEnoughForL1));

    auto popReadyFullAnc = [&](uint32_t &outAnc) -> bool {
        /* Prefer rank's sticky clade bucket on large trees (> 4*W ancestors, e.g. B10K) for O(1) warm cache;
         * on small trees (<= 4*W), always pop strictly by critical-path distToRoot from readyLocalAncHeap_! */
        if (nAnc_ > 4u * W) {
            auto &myVec = cladeReadyByRank_[static_cast<size_t>(rank)];
            while (!myVec.empty()) {
                uint32_t cand = myVec.back();
                myVec.pop_back();
                if (ancs_[cand].state == kAncWaiting && ancs_[cand].inReadyLocalQ) {
                    ancs_[cand].inReadyLocalQ = false;
                    if (readyLocalAncLiveCount_ > 0) --readyLocalAncLiveCount_;
                    outAnc = cand;
                    return true;
                }
            }
        }
        while (!readyLocalAncHeap_.empty()) {
            uint32_t cand = readyLocalAncHeap_.top();
            readyLocalAncHeap_.pop();
            if (ancs_[cand].state == kAncWaiting && ancs_[cand].inReadyLocalQ) {
                ancs_[cand].inReadyLocalQ = false;
                if (readyLocalAncLiveCount_ > 0) --readyLocalAncLiveCount_;
                outAnc = cand;
                return true;
            }
        }
        return false;
    };

    uint32_t nextAnc = UINT32_MAX;
    if (!pendingBarReqs_.empty()) {
        /* If a critical-path BAR helper gather is active, avoid launching lower-priority new ancestors! */
        const uint32_t reqDist = ancs_[pendingBarReqs_.front().ancIdx].distToRoot;
        if (cfg_.forceDistBar || (cfg_.allowOppDistBar && !hasHigherOrEqualQueuedAlign(reqDist))) {
            return false;
        }
    }
    if (wantLevel1 && popReadyFullAnc(nextAnc)) {
        releasePrevWarmTarget(rank, UINT64_MAX);
        auto &nd = ancs_[nextAnc];
        nd.state     = kAncLevel1;
        nd.ownerRank = rank;
        ++activeL1Count_;
        ++stats_.level1AncestorsRun;
        rs.alignBusy       = true;
        rs.alignDistToRoot = nd.distToRoot;
        ++rs.localAncCount;
        syncRankAlignHist(rank);
        acquireNodeConsSlot(rank);
        ++inFlightAlignCount_;

        for (uint32_t id : nd.igEvIds) recordEventTouch(id, rank);
        for (uint32_t id : nd.ogEvIds) recordEventTouch(id, rank);

        outMsg      = RcCtrlMsg{};
        outMsg.type = kCtrlAssignLocalAnc;
        outMsg.a    = nextAnc;
        return true;
    }

    /* Otherwise activate a ready ancestor in Level 2 (within active window bound) and immediately dispatch! */
    if (!cfg_.forceLevel1 && activeL2AncCount_ < cfg_.maxActiveAncs) {
        if (popReadyFullAnc(nextAnc)) {
            auto &nd = ancs_[nextAnc];
            nd.state = kAncLevel2;
            ++activeL2AncCount_;
            ++stats_.level2AncestorsRun;
            tryActivateAncestorLevel2Pairs(nextAnc);
            checkAncestorReadyForCons(nextAnc);
            return tryDispatchAlign(rank, outMsg);
        }

        /* Small trees (<= 64 ancestors, e.g. 10-Bird): overlap partial leaf-ready pairs while CAF runs! */
        while (!readyPartialAncHeap_.empty()) {
            uint32_t cand = readyPartialAncHeap_.top();
            readyPartialAncHeap_.pop();
            if (ancs_[cand].state != kAncWaiting) continue;
            /* Only activate if it actually has at least one pair or unmask ready right now */
            bool hasRunnable = false;
            const auto &nd = ancs_[cand];
            for (const auto &pr : ingroupPairsMeta_[cand]) {
                if (eventReady_[pr.first] && eventReady_[pr.second]) { hasRunnable = true; break; }
            }
            if (!hasRunnable && !nd.ogEvIds.empty()) {
                for (uint32_t igId : nd.igEvIds) {
                    if (eventReady_[igId] && eventReady_[nd.ogEvIds[0]]) { hasRunnable = true; break; }
                }
            }
            if (hasRunnable) {
                auto &mnd = ancs_[cand];
                mnd.state = kAncLevel2;
                ++activeL2AncCount_;
                ++stats_.level2AncestorsRun;
                tryActivateAncestorLevel2Pairs(cand);
                checkAncestorReadyForCons(cand);
                return tryDispatchAlign(rank, outMsg);
            }
        }
    }

    return false;
}

bool B10kDagCoordinator::tryDispatchCons(int rank, RcCtrlMsg &outMsg) {
    if (cfg_.dedicatedCoord && rank == 0) return false;
    auto &rs = ranks_[static_cast<size_t>(rank)];
    if (rs.consBusy || rs.localAncCount > 0 || rs.barHelperBusy) return false;
    if (consHeap_.empty()) return false;
    if (!pendingBarReqs_.empty()) {
        const uint32_t barDist  = ancs_[pendingBarReqs_.front().ancIdx].distToRoot;
        const uint32_t consDist = ancs_[consHeap_.top()].distToRoot;
        if (cfg_.forceDistBar || (cfg_.allowOppDistBar && consDist < barDist)) {
            return false;
        }
    }
    if (!nodeCanAcquireCons(rank)) {
        ++stats_.nodeConsThrottles;
        return false;
    }

    uint32_t ancIdx = consHeap_.top();
    consHeap_.pop();
    /* Release any warm TargetChunk ownership immediately so idle align ranks do not wait
     * while this rank runs consolidated/BAR/c2h! */
    releasePrevWarmTarget(rank, UINT64_MAX);
    auto &nd = ancs_[ancIdx];
    nd.state     = kAncConsRun;
    nd.ownerRank = rank;
    rs.consBusy  = true;
    syncRankAlignHist(rank);
    acquireNodeConsSlot(rank);
    ++inFlightConsCount_;

    for (uint32_t id : nd.igEvIds) recordEventTouch(id, rank);
    for (uint32_t id : nd.ogEvIds) recordEventTouch(id, rank);

    outMsg      = RcCtrlMsg{};
    outMsg.type = kCtrlAssignCons;
    outMsg.a    = ancIdx;
    outMsg.b    = static_cast<uint32_t>(nd.igPairNumBatches.size());
    outMsg.c    = (cfg_.forceDistBar || cfg_.allowOppDistBar) ? 1u : 0u;
    /* Pack up to 4 ingroup pair batch counts in u0/u1 & up to 8 ogChain stage counts in u2
     * so workers never need Lustre readdir() to discover exact deterministic shard counts! */
    uint32_t igCnt[4] = {0, 0, 0, 0};
    for (size_t i = 0; i < std::min<size_t>(nd.igPairNumBatches.size(), 4u); ++i) {
        igCnt[i] = nd.igPairNumBatches[i];
    }
    outMsg.u0 = (static_cast<uint64_t>(igCnt[0]) << 32) | igCnt[1];
    outMsg.u1 = (static_cast<uint64_t>(igCnt[2]) << 32) | igCnt[3];
    uint64_t ogStPack = 0;
    for (size_t k = 0; k < std::min<size_t>(nd.ogChains.size(), 8u); ++k) {
        ogStPack |= (static_cast<uint64_t>(nd.ogChains[k].nextStage & 0xFFu) << (k * 8u));
    }
    outMsg.u2 = ogStPack;
    return true;
}

void B10kDagCoordinator::tryServePendingBarReqs(std::vector<std::pair<int, RcCtrlMsg>> &replies) {
    while (!pendingBarReqs_.empty()) {
        PendingBarReq req = pendingBarReqs_.front();

        if (fatalError_ || isAllDone()) {
            pendingBarReqs_.pop_front();
            RcCtrlMsg gm{};
            gm.type = kCtrlGrantBarHelpers;
            gm.a    = req.ancIdx;
            std::vector<int> emptyH;
            packBarHelperRanksSlice(gm, emptyH, 0u);
            replies.emplace_back(req.ownerRank, gm);
            continue;
        }

        const uint32_t reqDist = ancs_[req.ancIdx].distToRoot;
        const bool noQueuedAlignWork = (leafQueue_.empty() && unmaskQueue_.empty() && trimQueue_.empty() &&
                                        pendingBatchCount_ == 0 && readyLocalAncLiveCount_ == 0);
        const bool highPriBar = !hasHigherOrEqualQueuedAlign(reqDist);
        /* P0 Critical-Path Preemptive Dist-BAR:
         * Grant idle helpers whenever (a) RC_MPI_DIST_BAR=1 is forced, (b) no align work is queued
         * (even if 1-2 ranks are still draining in-flight align!), or (c) this BAR ancestor is on the
         * strict critical path (distToRoot strictly exceeds all queued align work)! */
        const bool wantHelpers = (effWorkerRanks_ >= 2u) &&
                                 (cfg_.forceDistBar || (cfg_.allowOppDistBar && (noQueuedAlignWork || highPriBar)));

        const uint32_t cap = std::min<uint32_t>(req.maxHelpers, std::min<uint32_t>(cfg_.maxBarHelpers, kMaxBarHelpers));

        /* Compact parkedAlignList_ and count currently eligible idle peers without committing yet. */
        uint32_t parkedEligible = 0u;
        if (wantHelpers && cap > 0u) {
            size_t keep = 0;
            for (size_t i = 0; i < parkedAlignList_.size(); ++i) {
                int r = parkedAlignList_[i];
                auto &rs = ranks_[static_cast<size_t>(r)];
                if (!rs.alignWaiting) continue;
                parkedAlignList_[keep++] = r;
                if (r != req.ownerRank && !(cfg_.dedicatedCoord && r == 0) &&
                    !rs.alignBusy && !rs.consBusy && rs.localAncCount == 0 && !rs.barHelperBusy) {
                    ++parkedEligible;
                }
            }
            parkedAlignList_.resize(keep);
        }

        if (wantHelpers && parkedEligible < cap) {
            const bool includeAllNonCons = cfg_.forceDistBar || noQueuedAlignWork;
            const uint32_t inFlightEligible = countInFlightEligibleForBar(reqDist, includeAllNonCons);
            if (inFlightEligible > 0u) {
                /* Wait briefly (~1 microbatch) for active lower-priority/draining non-cons peers
                 * to finish their single in-flight task and join this critical-path BAR team! */
                break;
            }
            const size_t activeNonBlockedCons = (inFlightConsCount_ > pendingBarReqs_.size())
                                                    ? (inFlightConsCount_ - pendingBarReqs_.size())
                                                    : 0u;
            if (cfg_.forceDistBar && parkedEligible == 0u && activeNonBlockedCons > 0u) {
                break;
            }
        }

        std::vector<int> helpers;
        if (wantHelpers && cap > 0u && parkedEligible > 0u) {
            helpers.reserve(std::min<uint32_t>(cap, parkedEligible));
            size_t keep = 0;
            for (size_t i = 0; i < parkedAlignList_.size(); ++i) {
                int r = parkedAlignList_[i];
                auto &rs = ranks_[static_cast<size_t>(r)];
                if (!rs.alignWaiting) continue;
                if (helpers.size() < cap && r != req.ownerRank && !(cfg_.dedicatedCoord && r == 0) &&
                    !rs.alignBusy && !rs.consBusy && rs.localAncCount == 0 && !rs.barHelperBusy) {
                    releasePrevWarmTarget(r, UINT64_MAX);
                    rs.alignWaiting  = false;
                    rs.barHelperBusy = true;
                    syncRankAlignHist(r);
                    helpers.push_back(r);
                    continue;
                }
                parkedAlignList_[keep++] = r;
            }
            parkedAlignList_.resize(keep);
        }

        pendingBarReqs_.pop_front();

        for (size_t i = 0; i < helpers.size(); ++i) {
            RcCtrlMsg hm{};
            hm.type = kCtrlAssignBarHelper;
            hm.a    = req.ancIdx;
            hm.b    = static_cast<uint32_t>(req.ownerRank);
            hm.c    = static_cast<uint32_t>(i + 1u);
            replies.emplace_back(helpers[i], hm);
        }

        if (helpers.empty()) {
            RcCtrlMsg gm{};
            gm.type = kCtrlGrantBarHelpers;
            gm.a    = req.ancIdx;
            packBarHelperRanksSlice(gm, helpers, 0u);
            replies.emplace_back(req.ownerRank, gm);
        } else {
            for (size_t off = 0; off < helpers.size(); off += 8u) {
                RcCtrlMsg gm{};
                gm.type = kCtrlGrantBarHelpers;
                gm.a    = req.ancIdx;
                packBarHelperRanksSlice(gm, helpers, off);
                replies.emplace_back(req.ownerRank, gm);
            }
            ++stats_.distBarGrants;
            stats_.distBarHelperTotal += helpers.size();
        }
    }
}

void B10kDagCoordinator::wakeWaitingWorkers(std::vector<std::pair<int, RcCtrlMsg>> &replies) {
    if (fatalError_ || isAllDone()) {
        if (!shutdownSent_) {
            shutdownSent_ = true;
            for (int r = 0; r < cfg_.worldSize; ++r) {
                auto &rs = ranks_[static_cast<size_t>(r)];
                if (rs.alignWaiting) {
                    rs.alignWaiting = false;
                    RcCtrlMsg sm{};
                    sm.type  = kCtrlAssignShutdown;
                    sm.flags = fatalError_ ? 1u : 0u;
                    sm.a     = kTrackAlign;
                    replies.emplace_back(r, sm);
                }
                if (rs.consWaiting) {
                    rs.consWaiting = false;
                    RcCtrlMsg sm{};
                    sm.type  = kCtrlAssignShutdown;
                    sm.flags = fatalError_ ? 1u : 0u;
                    sm.a     = kTrackCons;
                    replies.emplace_back(r, sm);
                }
            }
            parkedAlignList_.clear();
            parkedConsList_.clear();
        }
        return;
    }

    /* 1. Wake parked CONS threads in O(woken) amortized time (critical for W = 10,000 ranks!).
     *    Bounded O(1) lookahead (<=32) prefers a rank that is not mid-LASTZ (`!alignBusy`) so CAF
     *    starts immediately with full dedicated NUMA-0 cores and zero LASTZ/CAF overlap. */
    if (!consHeap_.empty() && !parkedConsList_.empty()) {
        size_t keep = 0;
        for (size_t i = 0; i < parkedConsList_.size(); ++i) {
            if (!consHeap_.empty() && ranks_[static_cast<size_t>(parkedConsList_[i])].alignBusy) {
                const size_t scanEnd = std::min<size_t>(parkedConsList_.size(), i + 32u);
                for (size_t j = i + 1u; j < scanEnd; ++j) {
                    const auto &cand = ranks_[static_cast<size_t>(parkedConsList_[j])];
                    if (cand.consWaiting && !cand.alignBusy && !cand.consBusy &&
                        cand.localAncCount == 0 && !cand.barHelperBusy &&
                        nodeCanAcquireCons(parkedConsList_[j])) {
                        std::swap(parkedConsList_[i], parkedConsList_[j]);
                        break;
                    }
                }
            }
            int r = parkedConsList_[i];
            auto &rs = ranks_[static_cast<size_t>(r)];
            if (!rs.consWaiting) continue;
            if (!consHeap_.empty()) {
                RcCtrlMsg m{};
                if (tryDispatchCons(r, m)) {
                    rs.consWaiting = false;
                    replies.emplace_back(r, m);
                    continue;
                }
            }
            if (consHeap_.empty()) {
                /* Keep remaining parked ranks without scanning all W = 10,000 entries! */
                const size_t rem = parkedConsList_.size() - i;
                if (keep != i) std::memmove(parkedConsList_.data() + keep, parkedConsList_.data() + i, rem * sizeof(int));
                keep += rem;
                break;
            }
            parkedConsList_[keep++] = r;
        }
        parkedConsList_.resize(keep);
    }

    /* 2. Wake parked ALIGN threads in O(woken) amortized time (O(1) fast-exit when no align work exists!) */
    const bool anyAlignWork = !leafQueue_.empty() || !trimQueue_.empty() || !unmaskQueue_.empty() ||
                              pendingBatchCount_ > 0 || readyLocalAncLiveCount_ > 0 ||
                              (!cfg_.forceLevel1 && !readyPartialAncHeap_.empty());
    if (anyAlignWork && !parkedAlignList_.empty()) {
        size_t keep = 0;
        for (size_t i = 0; i < parkedAlignList_.size(); ++i) {
            int r = parkedAlignList_[i];
            auto &rs = ranks_[static_cast<size_t>(r)];
            if (!rs.alignWaiting) continue;
            RcCtrlMsg m{};
            if (tryDispatchAlign(r, m)) {
                rs.alignWaiting = false;
                replies.emplace_back(r, m);
                continue;
            }
            const bool stillAny = !leafQueue_.empty() || !trimQueue_.empty() || !unmaskQueue_.empty() ||
                                  pendingBatchCount_ > 0 || readyLocalAncLiveCount_ > 0 ||
                                  (!cfg_.forceLevel1 && !readyPartialAncHeap_.empty());
            if (!stillAny) {
                const size_t rem = parkedAlignList_.size() - i;
                if (keep != i) std::memmove(parkedAlignList_.data() + keep, parkedAlignList_.data() + i, rem * sizeof(int));
                keep += rem;
                break;
            }
            parkedAlignList_[keep++] = r;
        }
        parkedAlignList_.resize(keep);
    }

    /* 3. Serve any pending Dist-BAR helper requests once idle ranks are parked */
    tryServePendingBarReqs(replies);
}

std::vector<std::pair<int, RcCtrlMsg>> B10kDagCoordinator::handleMessage(
    int srcRank,
    const RcCtrlMsg &msg,
    std::vector<uint32_t> &outGcEvents) {

    std::vector<std::pair<int, RcCtrlMsg>> replies;
    ++stats_.ctrlMessagesHandled;

    if (srcRank < 0 || srcRank >= cfg_.worldSize) return replies;
    auto &rs = ranks_[static_cast<size_t>(srcRank)];

    switch (msg.type) {
        case kCtrlFatalError: {
            fatalError_ = true;
            wakeWaitingWorkers(replies);
            return replies;
        }
        case kCtrlRegisterRank: {
            rs.nodeId = msg.a;
            if (msg.c > 0) rs.cores = msg.c;
            const uint32_t memGiB  = std::max<uint32_t>(1u, msg.b);
            const uint32_t autoLim = std::max<uint32_t>(1u, memGiB / std::max<uint32_t>(1u, cfg_.consMemSlotGiB));
            nodeMaxCons_[rs.nodeId] = (cfg_.maxConsPerNode > 0u) ? cfg_.maxConsPerNode : autoLim;
            return replies;
        }
        case kCtrlPullWork: {
            const uint32_t track = msg.a;
            if (msg.d > 0) rs.cores = msg.d;
            if (track == kTrackAlign) {
                rs.alignInGap   = false;
                rs.warmTargetEv = msg.b;
                rs.warmChunkA   = msg.c;
                syncRankAlignHist(srcRank);
                if (fatalError_ || isAllDone()) {
                    RcCtrlMsg sm{};
                    sm.type  = kCtrlAssignShutdown;
                    sm.flags = fatalError_ ? 1u : 0u;
                    sm.a     = kTrackAlign;
                    replies.emplace_back(srcRank, sm);
                    return replies;
                }
                RcCtrlMsg assign{};
                if (tryDispatchAlign(srcRank, assign)) {
                    replies.emplace_back(srcRank, assign);
                } else {
                    if (!rs.alignWaiting) {
                        rs.alignWaiting = true;
                        parkedAlignList_.push_back(srcRank);
                    }
                    tryServePendingBarReqs(replies);
                    if (pendingBarReqs_.empty()) wakeWaitingWorkers(replies);
                }
            } else {
                if (fatalError_ || isAllDone()) {
                    RcCtrlMsg sm{};
                    sm.type  = kCtrlAssignShutdown;
                    sm.flags = fatalError_ ? 1u : 0u;
                    sm.a     = kTrackCons;
                    replies.emplace_back(srcRank, sm);
                    return replies;
                }
                RcCtrlMsg assign{};
                if (tryDispatchCons(srcRank, assign)) {
                    replies.emplace_back(srcRank, assign);
                    if (inFlightConsCount_ >= effWorkerRanks_) {
                        wakeWaitingWorkers(replies);
                    }
                } else {
                    if (!rs.consWaiting) {
                        rs.consWaiting = true;
                        parkedConsList_.push_back(srcRank);
                    }
                }
            }
            return replies;
        }
        case kCtrlLeafDone: {
            rs.alignBusy  = false;
            rs.alignInGap = true;
            syncRankAlignHist(srcRank);
            if (inFlightAlignCount_ > 0) --inFlightAlignCount_;
            ++stats_.totalLeavesDone;
            onEventReady(msg.a, std::max<uint32_t>(1u, msg.b));
            break;
        }
        case kCtrlUnmaskDone: {
            rs.alignBusy  = false;
            rs.alignInGap = true;
            syncRankAlignHist(srcRank);
            if (inFlightAlignCount_ > 0) --inFlightAlignCount_;
            auto &nd = ancs_[msg.a];
            const uint32_t k = msg.b;
            nd.igUnmasked[k]  = true;
            nd.igEffChunks[k] = std::max<uint32_t>(1u, msg.c);
            if (nd.ogChains[k].nextStage == 0) nd.ogChains[k].curQChunks = nd.igEffChunks[k];
            tryActivateAncestorLevel2Pairs(msg.a);
            checkAncestorReadyForCons(msg.a);
            break;
        }
        case kCtrlLocalAncRef: {
            /* flags & 1u: LASTZ finished & handed off to local consThread (free alignBusy immediately!)
             * flags & 2u: earlyRef .ref.fa is published (unlock downstream parents immediately!) */
            if (msg.flags & 1u) {
                if (rs.alignBusy) {
                    rs.alignBusy = false;
                    if (inFlightAlignCount_ > 0) --inFlightAlignCount_;
                }
                ++rs.localConsInFlight;
                if (!rs.consBusy) {
                    rs.consBusy = true;
                    ++inFlightConsCount_;
                }
                syncRankAlignHist(srcRank);
            }
            if (msg.flags & 2u) {
                auto &nd = ancs_[msg.a];
                if (!nd.refPublished && remainingConsumers_[nd.selfEvId] > 0) {
                    nd.refPublished = true;
                    onEventReady(nd.selfEvId, std::max<uint32_t>(1u, msg.b));
                }
            }
            break;
        }
        case kCtrlLocalAncDone: {
            if (rs.localAncCount > 0) --rs.localAncCount;
            if (rs.localConsInFlight > 0) --rs.localConsInFlight;
            if (rs.localConsInFlight == 0 && rs.consBusy) {
                rs.consBusy = false;
                if (inFlightConsCount_ > 0) --inFlightConsCount_;
            }
            if (rs.localAncCount == 0 && rs.alignBusy) {
                rs.alignBusy = false;
                if (inFlightAlignCount_ > 0) --inFlightAlignCount_;
            }
            syncRankAlignHist(srcRank);
            releaseNodeConsSlotIfIdle(srcRank);
            stats_.totalChunkPairs += msg.c;
            completeAncestor(msg.a, srcRank, msg.b, outGcEvents, replies);
            break;
        }
        case kCtrlBatchDone: {
            rs.alignBusy  = false;
            rs.alignInGap = true;
            syncRankAlignHist(srcRank);
            if (inFlightAlignCount_ > 0) --inFlightAlignCount_;
            stats_.totalChunkPairs += msg.b;

            auto &bi = batches_[msg.a];
            bi.done = true;
            const uint64_t doneTKey = targetChunkKey(bi.tgtEvId, bi.chunkA);
            auto itInf = targetInFlightCount_.find(doneTKey);
            if (itInf != targetInFlightCount_.end()) {
                if (itInf->second > 1u) {
                    --itInf->second;
                } else {
                    targetInFlightCount_.erase(itInf);
                    const bool ownerStillWarm = (!rs.consBusy && !rs.barHelperBusy &&
                                                 rs.warmTargetEv == bi.tgtEvId && rs.warmChunkA == bi.chunkA);
                    if (ownerStillWarm) {
                        /* Keep (tgtEv, chunkA) sticky to srcRank across the 5us BatchDone->PullWork gap! */
                        targetWarmOwner_[doneTKey] = srcRank;
                    } else {
                        auto itOw = targetWarmOwner_.find(doneTKey);
                        if (itOw != targetWarmOwner_.end() && itOw->second == srcRank) {
                            targetWarmOwner_.erase(itOw);
                        }
                        auto itW = warmBatches_.find(doneTKey);
                        if (itW != warmBatches_.end()) {
                            auto &dq = itW->second;
                            while (!dq.empty() && batches_[dq.front()].dispatched) dq.pop_front();
                            if (!dq.empty()) {
                                unclaimedTargetHeap_.push(dq.front());
                            } else {
                                warmBatches_.erase(itW);
                            }
                        }
                    }
                }
            }
            bool isIg = false;
            uint32_t slotIdx = 0, ogStage = 0;
            decodePairSlot(bi.pairEncoded, isIg, slotIdx, ogStage);

            auto &nd = ancs_[bi.ancIdx];
            if (isIg) {
                if (nd.igPairRemBatches[slotIdx] > 0) --nd.igPairRemBatches[slotIdx];
                if (nd.igPairRemBatches[slotIdx] == 0) {
                    nd.igPairDone[slotIdx] = true;
                    checkAncestorReadyForCons(bi.ancIdx);
                }
            } else {
                if (nd.ogCurRemBatches[slotIdx] > 0) --nd.ogCurRemBatches[slotIdx];
                if (nd.ogCurRemBatches[slotIdx] == 0) {
                    if (cfg_.trimIngroups) {
                        trimQueue_.push_back(TrimTask{bi.ancIdx, slotIdx, ogStage, nd.ogCurNumBatches[slotIdx]});
                    } else {
                        checkAncestorReadyForCons(bi.ancIdx);
                    }
                }
            }
            break;
        }
        case kCtrlPairTrimDone: {
            rs.alignBusy  = false;
            rs.alignInGap = true;
            syncRankAlignHist(srcRank);
            if (inFlightAlignCount_ > 0) --inFlightAlignCount_;
            auto &nd = ancs_[msg.a];
            auto &oc = nd.ogChains[msg.b];
            oc.inFlight = false;
            ++oc.nextStage;
            if (oc.nextStage < nd.ogEvIds.size()) {
                if (msg.d == 0) {
                    oc.exhausted = true;
                } else {
                    oc.curQChunks = msg.d;
                }
            }
            tryActivateAncestorLevel2Pairs(msg.a);
            checkAncestorReadyForCons(msg.a);
            break;
        }
        case kCtrlConsRefReady: {
            auto &nd = ancs_[msg.a];
            if (!nd.refPublished && remainingConsumers_[nd.selfEvId] > 0) {
                nd.refPublished = true;
                onEventReady(nd.selfEvId, std::max<uint32_t>(1u, msg.b));
            }
            break;
        }
        case kCtrlConsDone: {
            if (rs.consBusy) {
                rs.consBusy = false;
                if (inFlightConsCount_ > 0) --inFlightConsCount_;
            }
            syncRankAlignHist(srcRank);
            releaseNodeConsSlotIfIdle(srcRank);
            completeAncestor(msg.a, srcRank, msg.b, outGcEvents, replies);
            break;
        }
        case kCtrlReqBarHelpers: {
            pendingBarReqs_.push_back(PendingBarReq{srcRank, msg.a, msg.b});
            tryServePendingBarReqs(replies);
            if (pendingBarReqs_.empty()) {
                wakeWaitingWorkers(replies);
            }
            return replies;
        }
        case kCtrlBarHelperDone: {
            rs.barHelperBusy = false;
            syncRankAlignHist(srcRank);
            break;
        }
        default:
            break;
    }

    wakeWaitingWorkers(replies);
    return replies;
}

} // namespace rc_engine
