#include "rc_b10k_coord.h"
#include "rc_tree_planner.h"
#include "rc_xml_config.h"

#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <unordered_set>
#include <vector>

using namespace rc_engine;

namespace {

static std::string generateRandomBalancedSeqFile(int nLeaves, const std::string &path, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::vector<std::string> sub;
    sub.reserve(static_cast<size_t>(nLeaves));
    for (int i = 0; i < nLeaves; ++i) {
        sub.push_back("bird" + std::to_string(i) + ":0.03");
    }
    while (sub.size() > 1) {
        size_t a = rng() % sub.size();
        std::string sa = std::move(sub[a]);
        sub[a] = std::move(sub.back());
        sub.pop_back();
        size_t b = rng() % sub.size();
        std::string sb = std::move(sub[b]);
        sub[b] = std::move(sub.back());
        sub.pop_back();
        sub.push_back("(" + sa + "," + sb + ")" + (sub.empty() ? "" : ":0.02"));
    }
    std::ofstream ofs(path);
    ofs << sub[0] << ";\n";
    for (int i = 0; i < nLeaves; ++i) {
        ofs << "bird" << i << "\t/data/bird" << i << ".fa.gz\n";
    }
    return path;
}

struct SimEvent {
    uint64_t  finishTime = 0;
    int       rank       = 0;
    RcCtrlMsg doneMsg{};
    bool operator>(const SimEvent &o) const {
        if (finishTime != o.finishTime) return finishTime > o.finishTime;
        return rank > o.rank;
    }
};

struct SimResult {
    double         wallSec          = 0.0;
    B10kCoordStats stats{};
    uint64_t       simMakespanTicks = 0;
    uint64_t       busyRankTicks    = 0;
    double         peakRssMiB       = 0.0;
    uint64_t       rank0WorkCount   = 0;
    uint32_t       maxNodeConsSeen  = 0;
    uint32_t       maxBarTeamSeen   = 0;
    uint64_t       remoteGcRecvCnt  = 0;
};

struct SimOpts {
    int      worldSize        = 2;
    uint32_t chunksPerGenome  = 4u;
    uint32_t resumeFirstK     = 0u;
    bool     forceL2          = false;
    bool     dedicatedCoord   = false;
    uint32_t ranksPerNode     = 1u;
    uint32_t nodeMemGiB       = 512u;
    uint32_t maxConsPerNode   = 0u;
    bool     simBarReqs       = false;
    uint32_t maxBarHelpers    = 32u;
    uint64_t seed             = 101ULL;
};

static SimResult runDiscreteEventSim(const ProgressivePlan &plan,
                                     const std::vector<std::pair<std::string, uint64_t>> &leaves,
                                     const SimOpts &so) {
    const int worldSize = so.worldSize;
    const uint32_t chunksPerGenome = so.chunksPerGenome;
    B10kDagCoordinator coord;
    B10kCoordConfig cfg;
    cfg.worldSize       = worldSize;
    cfg.trimIngroups    = true;
    cfg.needUnmask      = false;
    cfg.allowLevel1     = true;
    cfg.forceLevel2     = so.forceL2;
    cfg.allowOppDistBar = true;
    cfg.dedicatedCoord  = so.dedicatedCoord;
    cfg.maxConsPerNode  = so.maxConsPerNode;
    cfg.maxBarHelpers   = so.maxBarHelpers;
    coord.init(plan, leaves, cfg);

    std::unordered_set<uint32_t> readyEvents;
    std::unordered_set<uint32_t> completedAncs;
    const uint32_t nLeaves = static_cast<uint32_t>(leaves.size());
    const uint32_t nAnc    = static_cast<uint32_t>(plan.subproblemsPostOrder.size());

    if (so.resumeFirstK > 0) {
        for (uint32_t li = 0; li < nLeaves; ++li) {
            coord.markResumedLeaf(li, chunksPerGenome);
            readyEvents.insert(li);
        }
        for (uint32_t ai = 0; ai < std::min<uint32_t>(so.resumeFirstK, nAnc); ++ai) {
            coord.markResumedAncestor(ai, chunksPerGenome, static_cast<int>(ai % static_cast<uint32_t>(worldSize)));
            readyEvents.insert(nLeaves + ai);
            completedAncs.insert(ai);
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    std::mt19937_64 rng(so.seed);
    std::priority_queue<SimEvent, std::vector<SimEvent>, std::greater<SimEvent>> evQ;

    std::vector<bool> alignDead(static_cast<size_t>(worldSize), false);
    std::vector<bool> consDead(static_cast<size_t>(worldSize), false);
    if (so.dedicatedCoord && worldSize >= 2) {
        alignDead[0] = true;
        consDead[0]  = true;
    }
    std::vector<uint32_t> warmEv(static_cast<size_t>(worldSize), kNoEventId);
    std::vector<uint32_t> warmCh(static_cast<size_t>(worldSize), 0u);
    std::vector<uint32_t> nodeActiveCons(static_cast<size_t>(worldSize), 0u);
    std::vector<uint32_t> pendingGrantCount(static_cast<size_t>(worldSize), 0u);
    std::vector<uint32_t> pendingGrantAnc(static_cast<size_t>(worldSize), 0u);

    uint64_t curTime = 0;
    uint64_t busyTicks = 0;
    uint64_t rank0Work = 0;
    uint32_t maxNodeConsSeen = 0;
    uint32_t maxBarTeamSeen  = 0;
    uint64_t remoteGcRecvCnt = 0;
    std::vector<uint32_t> gcEvents;

    auto nodeOf = [&](int r) -> uint32_t {
        return static_cast<uint32_t>(r) / std::max<uint32_t>(1u, so.ranksPerNode);
    };

    auto schedulePull = [&](int r, uint32_t track, uint64_t atTime) {
        RcCtrlMsg pm{};
        pm.type = kCtrlPullWork;
        pm.a    = track;
        pm.b    = (track == kTrackAlign) ? warmEv[static_cast<size_t>(r)] : kNoEventId;
        pm.c    = (track == kTrackAlign) ? warmCh[static_cast<size_t>(r)] : 0u;
        pm.d    = 32u;
        evQ.push(SimEvent{atTime, r, pm});
    };

    auto processReplies = [&](const std::vector<std::pair<int, RcCtrlMsg>> &reps) {
        for (const auto &[r, rep] : reps) {
            if (r == 0 && rep.type != kCtrlAssignShutdown && rep.type != kCtrlGcEvent && rep.type != kCtrlGrantBarHelpers) {
                ++rank0Work;
            }
            switch (rep.type) {
                case kCtrlGcEvent: {
                    auto evs = unpackGcEventBatch(rep);
                    for (uint32_t evId : evs) {
                        assert(coord.remainingConsumersOf(evId) == 0 && "Premature remote GC event!");
                        ++remoteGcRecvCnt;
                    }
                    break;
                }
                case kCtrlAssignShutdown:
                    if (rep.a == kTrackAlign) alignDead[static_cast<size_t>(r)] = true;
                    else                      consDead[static_cast<size_t>(r)]  = true;
                    break;
                case kCtrlAssignLeaf: {
                    uint64_t dur = 5 + (rng() % 6);
                    busyTicks += dur;
                    RcCtrlMsg dn{};
                    dn.type = kCtrlLeafDone;
                    dn.a    = rep.a;
                    dn.b    = chunksPerGenome;
                    evQ.push(SimEvent{curTime + dur, r, dn});
                    break;
                }
                case kCtrlAssignLocalAnc: {
                    const auto &sp = plan.subproblemsPostOrder[rep.a];
                    for (const auto &ig : sp.ingroups) assert(readyEvents.count(coord.eventIdOf(ig)));
                    for (const auto &og : sp.outgroups) assert(readyEvents.count(coord.eventIdOf(og)));
                    uint64_t lzDur   = 40 + (rng() % 30);
                    uint64_t consDur = 15 + (rng() % 10);
                    busyTicks += lzDur + consDur;
                    RcCtrlMsg ho{};
                    ho.type  = kCtrlLocalAncRef;
                    ho.flags = 1u;
                    ho.a     = rep.a;
                    evQ.push(SimEvent{curTime + lzDur, r, ho});

                    RcCtrlMsg er{};
                    er.type  = kCtrlLocalAncRef;
                    er.flags = 2u;
                    er.a     = rep.a;
                    er.b     = chunksPerGenome;
                    evQ.push(SimEvent{curTime + lzDur + consDur - 3, r, er});

                    RcCtrlMsg dn{};
                    dn.type = kCtrlLocalAncDone;
                    dn.a    = rep.a;
                    dn.b    = chunksPerGenome;
                    dn.c    = chunksPerGenome * chunksPerGenome * 4u;
                    evQ.push(SimEvent{curTime + lzDur + consDur, r, dn});
                    break;
                }
                case kCtrlAssignBatch: {
                    assert(readyEvents.count(static_cast<uint32_t>(rep.u1)));
                    if (rep.u2 != kSubseqEventId) assert(readyEvents.count(static_cast<uint32_t>(rep.u2)));
                    warmEv[static_cast<size_t>(r)] = static_cast<uint32_t>(rep.u1);
                    warmCh[static_cast<size_t>(r)] = rep.d;
                    uint64_t dur = 3 + (rng() % 5);
                    busyTicks += dur;
                    RcCtrlMsg dn{};
                    dn.type = kCtrlBatchDone;
                    dn.a    = rep.a;
                    dn.b    = rep.f - rep.e;
                    evQ.push(SimEvent{curTime + dur, r, dn});
                    break;
                }
                case kCtrlAssignPairTrim: {
                    uint64_t dur = 1;
                    busyTicks += dur;
                    RcCtrlMsg dn{};
                    dn.type = kCtrlPairTrimDone;
                    dn.a    = rep.a;
                    dn.b    = rep.b;
                    dn.c    = rep.c;
                    dn.d    = (rep.c + 1u < plan.subproblemsPostOrder[rep.a].outgroups.size())
                                  ? std::max<uint32_t>(1u, chunksPerGenome / 2u)
                                  : 0u;
                    evQ.push(SimEvent{curTime + dur, r, dn});
                    break;
                }
                case kCtrlAssignCons: {
                    const auto &sp = plan.subproblemsPostOrder[rep.a];
                    for (const auto &ig : sp.ingroups) assert(readyEvents.count(coord.eventIdOf(ig)));
                    for (const auto &og : sp.outgroups) assert(readyEvents.count(coord.eventIdOf(og)));
                    uint32_t nid = nodeOf(r);
                    ++nodeActiveCons[nid];
                    maxNodeConsSeen = std::max(maxNodeConsSeen, nodeActiveCons[nid]);
                    if (so.simBarReqs && rep.c != 0u && worldSize >= 2) {
                        RcCtrlMsg breq{};
                        breq.type = kCtrlReqBarHelpers;
                        breq.a    = rep.a;
                        breq.b    = so.maxBarHelpers;
                        evQ.push(SimEvent{curTime, r, breq});
                    } else {
                        uint64_t dur = 15 + (rng() % 10);
                        busyTicks += dur;
                        RcCtrlMsg er{};
                        er.type = kCtrlConsRefReady;
                        er.a    = rep.a;
                        er.b    = chunksPerGenome;
                        evQ.push(SimEvent{curTime + dur - 3, r, er});

                        RcCtrlMsg dn{};
                        dn.type = kCtrlConsDone;
                        dn.a    = rep.a;
                        dn.b    = chunksPerGenome;
                        evQ.push(SimEvent{curTime + dur, r, dn});
                    }
                    break;
                }
                case kCtrlGrantBarHelpers: {
                    auto sl = unpackBarHelperRanks(rep);
                    pendingGrantCount[static_cast<size_t>(r)] += static_cast<uint32_t>(sl.size());
                    pendingGrantAnc[static_cast<size_t>(r)] = rep.a;
                    const uint32_t expectedTot = (rep.c > 0u) ? rep.c : rep.b;
                    if (pendingGrantCount[static_cast<size_t>(r)] >= expectedTot || rep.b == 0u) {
                        maxBarTeamSeen = std::max(maxBarTeamSeen, 1u + pendingGrantCount[static_cast<size_t>(r)]);
                        pendingGrantCount[static_cast<size_t>(r)] = 0u;
                        uint64_t dur = 15 + (rng() % 10);
                        busyTicks += dur;
                        RcCtrlMsg er{};
                        er.type = kCtrlConsRefReady;
                        er.a    = rep.a;
                        er.b    = chunksPerGenome;
                        evQ.push(SimEvent{curTime + dur - 3, r, er});

                        RcCtrlMsg dn{};
                        dn.type = kCtrlConsDone;
                        dn.a    = rep.a;
                        dn.b    = chunksPerGenome;
                        evQ.push(SimEvent{curTime + dur, r, dn});
                    }
                    break;
                }
                case kCtrlAssignBarHelper: {
                    RcCtrlMsg dn{};
                    dn.type = kCtrlBarHelperDone;
                    dn.a    = rep.a;
                    evQ.push(SimEvent{curTime + 2, r, dn});
                    break;
                }
                default:
                    break;
            }
        }
    };

    /* Register all ranks' (nodeId, nodeMemGiB) before pulling work! */
    for (int r = 0; r < worldSize; ++r) {
        RcCtrlMsg reg{};
        reg.type = kCtrlRegisterRank;
        reg.a    = nodeOf(r);
        reg.b    = so.nodeMemGiB;
        reg.c    = 32u;
        reg.d    = so.ranksPerNode;
        gcEvents.clear();
        (void)coord.handleMessage(r, reg, gcEvents);
    }

    /* Boot worker ranks' align + cons pullers */
    const int firstWorker = (so.dedicatedCoord && worldSize >= 2) ? 1 : 0;
    for (int r = firstWorker; r < worldSize; ++r) {
        schedulePull(r, kTrackAlign, 0);
        schedulePull(r, kTrackCons, 0);
    }

    while (!evQ.empty()) {
        SimEvent ev = evQ.top();
        evQ.pop();
        curTime = ev.finishTime;

        /* Track ground-truth event completions for dependency assertions */
        if (ev.doneMsg.type == kCtrlLeafDone) {
            readyEvents.insert(ev.doneMsg.a);
        } else if (ev.doneMsg.type == kCtrlLocalAncRef && (ev.doneMsg.flags & 2u)) {
            readyEvents.insert(nLeaves + ev.doneMsg.a);
        } else if (ev.doneMsg.type == kCtrlConsRefReady) {
            readyEvents.insert(nLeaves + ev.doneMsg.a);
        } else if (ev.doneMsg.type == kCtrlLocalAncDone || ev.doneMsg.type == kCtrlConsDone) {
            if (ev.doneMsg.type == kCtrlConsDone) {
                uint32_t nid = nodeOf(ev.rank);
                if (nodeActiveCons[nid] > 0) --nodeActiveCons[nid];
            }
            readyEvents.insert(nLeaves + ev.doneMsg.a);
            assert(completedAncs.insert(ev.doneMsg.a).second && "Duplicate ancestor completion!");
        }

        gcEvents.clear();
        auto reps = coord.handleMessage(ev.rank, ev.doneMsg, gcEvents);
        processReplies(reps);

        /* Re-pull on completed track */
        const uint16_t t = ev.doneMsg.type;
        if (t == kCtrlLeafDone || t == kCtrlBatchDone || t == kCtrlPairTrimDone ||
            t == kCtrlBarHelperDone || (t == kCtrlLocalAncRef && (ev.doneMsg.flags & 1u))) {
            if (!alignDead[static_cast<size_t>(ev.rank)]) schedulePull(ev.rank, kTrackAlign, curTime);
        } else if (t == kCtrlConsDone) {
            if (!consDead[static_cast<size_t>(ev.rank)]) schedulePull(ev.rank, kTrackCons, curTime);
        }
    }

    assert(coord.isAllDone() && "Coordinator did not reach isAllDone() — deadlock detected!");
    assert(completedAncs.size() == nAnc && "Not all ancestors completed!");
    for (int r = 0; r < worldSize; ++r) {
        assert(alignDead[static_cast<size_t>(r)] && "Align worker did not receive shutdown!");
        assert(consDead[static_cast<size_t>(r)] && "Cons worker did not receive shutdown!");
    }

    SimResult res;
    res.wallSec          = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    res.stats            = coord.stats();
    res.simMakespanTicks = curTime;
    res.busyRankTicks    = busyTicks;
    res.rank0WorkCount   = rank0Work;
    res.maxNodeConsSeen  = maxNodeConsSeen;
    res.maxBarTeamSeen   = maxBarTeamSeen;
    res.remoteGcRecvCnt  = remoteGcRecvCnt;
    struct rusage ru{};
    getrusage(RUSAGE_SELF, &ru);
    res.peakRssMiB = static_cast<double>(ru.ru_maxrss) / 1024.0;
    return res;
}

} // namespace

int main(int argc, char **argv) {
    const std::string tmpDir = (argc > 1) ? argv[1] : "/tmp";
    auto cfg = CactusConfig::load();

    /* Test 1: N = 10,000 birds (9,999 ancestors) x W = 1,000 supercomputer processes! */
    {
        const int N = 10000;
        const std::string sf = generateRandomBalancedSeqFile(N, tmpDir + "/b10k_sim_10k.seq", 20261220ULL);
        auto tP0 = std::chrono::steady_clock::now();
        ProgressivePlan plan = buildProgressivePlan(sf, cfg, "", 1.0, "");
        double planSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tP0).count();
        assert(plan.subproblemsPostOrder.size() == 9999u);

        std::vector<std::pair<std::string, uint64_t>> leaves;
        leaves.reserve(N);
        for (int i = 0; i < N; ++i) leaves.emplace_back("bird" + std::to_string(i), 1100000000ULL - i * 1000ULL);

        SimOpts o1k;
        o1k.worldSize = 1000; o1k.chunksPerGenome = 4u; o1k.seed = 101ULL;
        SimResult r1k = runDiscreteEventSim(plan, leaves, o1k);
        double eff1k = 100.0 * static_cast<double>(r1k.busyRankTicks) /
                       (static_cast<double>(r1k.simMakespanTicks) * 1000.0);
        std::cout << "[PASS] B10K N=10,000 x W=1,000 procs: plan=" << planSec << "s, coord_sim=" << r1k.wallSec
                  << "s, L1=" << r1k.stats.level1AncestorsRun << ", L2=" << r1k.stats.level2AncestorsRun
                  << ", batches=" << r1k.stats.totalMicroBatches << ", warmHits=" << r1k.stats.warmTargetHits
                  << ", gcReclaimed=" << r1k.stats.gcEventsReclaimed << ", remoteGcMsgs=" << r1k.stats.remoteGcMsgsSent
                  << ", ctrlMsgs=" << r1k.stats.ctrlMessagesHandled
                  << ", simClusterEff=" << eff1k << "%, peakRSS=" << r1k.peakRssMiB << " MiB\n";
        assert(r1k.stats.level1AncestorsRun >= 7000u);
        assert(r1k.stats.gcEventsReclaimed == 19998u);
        assert(r1k.stats.remoteGcMsgsSent > 0u);
        assert(r1k.remoteGcRecvCnt > 0u);
        assert(r1k.wallSec < 5.0);

        /* Test 1b: Phase 1.1 --dedicatedCoord at N = 10,000 x W = 1,000! */
        SimOpts o1kDc = o1k;
        o1kDc.dedicatedCoord = true; o1kDc.seed = 102ULL;
        SimResult r1kDc = runDiscreteEventSim(plan, leaves, o1kDc);
        assert(r1kDc.rank0WorkCount == 0u && "Rank 0 received compute work under --dedicatedCoord!");
        assert(r1kDc.stats.gcEventsReclaimed == 19998u);
        assert(r1kDc.wallSec < 5.0);
        std::cout << "[PASS] Phase 1.1 --dedicatedCoord N=10,000 x W=1,000 (rank0Work=0): "
                  << r1kDc.wallSec << "s, L1=" << r1kDc.stats.level1AncestorsRun
                  << ", L2=" << r1kDc.stats.level2AncestorsRun << "\n";

        /* Test 2: N = 10,000 birds (9,999 ancestors) x W = 10,000 supercomputer processes! */
        SimOpts o10k;
        o10k.worldSize = 10000; o10k.chunksPerGenome = 4u; o10k.dedicatedCoord = true; o10k.seed = 202ULL;
        SimResult r10k = runDiscreteEventSim(plan, leaves, o10k);
        std::cout << "[PASS] B10K N=10,000 x W=10,000 procs (--dedicatedCoord): coord_sim=" << r10k.wallSec
                  << "s, L1=" << r10k.stats.level1AncestorsRun << ", L2=" << r10k.stats.level2AncestorsRun
                  << ", batches=" << r10k.stats.totalMicroBatches << ", warmHits=" << r10k.stats.warmTargetHits
                  << ", gcReclaimed=" << r10k.stats.gcEventsReclaimed << ", remoteGcMsgs=" << r10k.stats.remoteGcMsgsSent
                  << ", ctrlMsgs=" << r10k.stats.ctrlMessagesHandled
                  << ", peakRSS=" << r10k.peakRssMiB << " MiB\n";
        assert(r10k.rank0WorkCount == 0u);
        assert(r10k.stats.gcEventsReclaimed == 19998u);
        assert(r10k.wallSec < 15.0);
    }

    /* Test 3: Mid-Run Checkpoint --resume Recovery + Phase 1.3 Per-Node OOM Guard + Phase 3.1 Multi-Frame Dist-BAR! */
    {
        const int N = 1000;
        const std::string sf = generateRandomBalancedSeqFile(N, tmpDir + "/b10k_sim_1k.seq", 9999ULL);
        ProgressivePlan plan = buildProgressivePlan(sf, cfg, "", 1.0, "");
        std::vector<std::pair<std::string, uint64_t>> leaves;
        for (int i = 0; i < N; ++i) leaves.emplace_back("bird" + std::to_string(i), 1000000000ULL);

        SimOpts orr;
        orr.worldSize = 64; orr.chunksPerGenome = 4u; orr.resumeFirstK = 500u; orr.seed = 303ULL;
        SimResult rr = runDiscreteEventSim(plan, leaves, orr);
        assert(rr.stats.resumedLeaves == 1000u);
        assert(rr.stats.resumedAncestors == 500u);
        assert(rr.stats.totalAncestorsDone == 999u);
        assert(rr.stats.level1AncestorsRun + rr.stats.level2AncestorsRun == 499u);
        std::cout << "[PASS] Checkpoint --resume N=1,000 x W=64 (500 resumed, 499 computed, 0 duplicates): "
                  << rr.wallSec << "s\n";

        /* Phase 1.3 + Phase 3.1: 64 ranks across 16 nodes (4 ranks/node, 256 GiB -> max 1 cons/node!) + 48 BAR helpers */
        SimOpts oMem;
        oMem.worldSize       = 64;
        oMem.chunksPerGenome = 4u;
        oMem.forceL2         = true;
        oMem.ranksPerNode    = 4u;
        oMem.nodeMemGiB      = 256u; /* 256 / 180 = 1 cons per physical node! */
        oMem.simBarReqs      = true;
        oMem.maxBarHelpers   = 48u;
        oMem.seed            = 304ULL;
        SimResult rMem = runDiscreteEventSim(plan, leaves, oMem);
        assert(rMem.maxNodeConsSeen <= 1u && "Phase 1.3 per-node consolidated OOM guard violated!");
        assert(rMem.stats.nodeConsThrottles > 0u);
        assert(rMem.maxBarTeamSeen > 9u && "Phase 3.1 multi-frame >8 Dist-BAR helper grant was not exercised!");
        std::cout << "[PASS] Phase 1.3 OOM Guard & Phase 3.1 >8-Helper Dist-BAR (N=1,000 x 16N*4R, maxNodeCons="
                  << rMem.maxNodeConsSeen << "/1, throttles=" << rMem.stats.nodeConsThrottles
                  << ", maxBarTeam=" << rMem.maxBarTeamSeen << ", barGrants=" << rMem.stats.distBarGrants
                  << ", barHelpers=" << rMem.stats.distBarHelperTotal << "): " << rMem.wallSec << "s\n";
    }

    /* Test 4: 10-Bird Topology x W = 2 & W = 8 (Warm-Target Owner Stickiness Verification!) */
    {
        const std::string sf = tmpDir + "/birds10_sim.seq";
        {
            std::ofstream ofs(sf);
            ofs << "(((galGal6:0.0407994,cotJap2:0.075032):0.00678692,melGal5:0.0460563):0.18512923,"
                   "(((falChe1:0.0024831,falPer1:0.00259406):0.0798053,aquChr2:0.0482412):0.00624518,"
                   "((ficAlb2:0.0640719,(geoFor1:0.0551672,taeGut2:0.0446712):0.0146035):0.17526352,"
                   "melUnd1:0.13278138):0.00317845):0.01933811);\n";
            for (const char *sp : {"galGal6","melGal5","cotJap2","aquChr2","falChe1",
                                   "falPer1","ficAlb2","taeGut2","geoFor1","melUnd1"}) {
                ofs << sp << "\t/data/" << sp << ".fa.gz\n";
            }
        }
        ProgressivePlan plan = buildProgressivePlan(sf, cfg, "", 1.0, "");
        std::vector<std::pair<std::string, uint64_t>> leaves;
        for (const char *sp : {"galGal6","melGal5","cotJap2","aquChr2","falChe1",
                               "falPer1","ficAlb2","taeGut2","geoFor1","melUnd1"}) {
            leaves.emplace_back(sp, 1100000000ULL);
        }
        SimOpts o2;
        o2.worldSize = 2; o2.chunksPerGenome = 13u; o2.seed = 404ULL;
        SimResult r2 = runDiscreteEventSim(plan, leaves, o2);
        assert(r2.stats.totalAncestorsDone == 9u);
        assert(r2.stats.gcEventsReclaimed == 18u);
        std::cout << "[PASS] 10-Bird Topology x W=2 (p3 simulation): L1=" << r2.stats.level1AncestorsRun
                  << ", L2=" << r2.stats.level2AncestorsRun << ", batches=" << r2.stats.totalMicroBatches
                  << ", warmHits=" << r2.stats.warmTargetHits << " ("
                  << (100.0 * r2.stats.warmTargetHits / std::max<uint64_t>(1, r2.stats.totalMicroBatches))
                  << "%), gcReclaimed=" << r2.stats.gcEventsReclaimed << "\n";

        SimOpts o8;
        o8.worldSize = 8; o8.chunksPerGenome = 13u; o8.simBarReqs = true; o8.seed = 405ULL;
        SimResult r8 = runDiscreteEventSim(plan, leaves, o8);
        assert(r8.stats.totalAncestorsDone == 9u);
        assert(r8.stats.gcEventsReclaimed == 18u);
        double hitPct8 = 100.0 * r8.stats.warmTargetHits / std::max<uint64_t>(1, r8.stats.totalMicroBatches);
        std::cout << "[PASS] 10-Bird Topology x W=8 (nc-e simulation): batches=" << r8.stats.totalMicroBatches
                  << ", warmHits=" << r8.stats.warmTargetHits << " (" << hitPct8
                  << "%), barGrants=" << r8.stats.distBarGrants << ", maxBarTeam=" << r8.maxBarTeamSeen << "\n";
        assert(hitPct8 >= 45.0 && "Warm target stickiness too low on 10-Bird W=8!");

        /* Test 4b: Strict Critical-Path Guard — a deeper critical-path ancestor (higher distToRoot)
         * MUST immediately preempt warm-target stickiness & unclaimed targets on shallower clades! */
        {
            B10kDagCoordinator c2;
            B10kCoordConfig cc{};
            cc.worldSize = 4; cc.forceLevel2 = true; cc.allowLevel1 = false;
            cc.trimIngroups = false; cc.allowOppDistBar = false;
            c2.init(plan, leaves, cc);
            std::vector<uint32_t> gc;
            /* Complete all 10 leaves instantaneously */
            for (int r = 0; r < 4; ++r) {
                RcCtrlMsg p{}; p.type = kCtrlPullWork; p.a = kTrackAlign; p.b = kNoEventId;
                auto reps = c2.handleMessage(r, p, gc);
                for (const auto &pr : reps) {
                    assert(pr.second.type == kCtrlAssignLeaf);
                    RcCtrlMsg dn{}; dn.type = kCtrlLeafDone; dn.a = pr.second.a; dn.b = 6u;
                    (void)c2.handleMessage(pr.first, dn, gc);
                }
            }
            /* Drain remaining 6 leaves via rank 0 */
            for (int k = 0; k < 6; ++k) {
                RcCtrlMsg p{}; p.type = kCtrlPullWork; p.a = kTrackAlign; p.b = kNoEventId;
                auto reps = c2.handleMessage(0, p, gc);
                assert(!reps.empty() && reps[0].second.type == kCtrlAssignLeaf);
                RcCtrlMsg dn{}; dn.type = kCtrlLeafDone; dn.a = reps[0].second.a; dn.b = 6u;
                (void)c2.handleMessage(0, dn, gc);
            }
            /* Now leaves are all ready. First pull activates the deepest distToRoot ancestor (Anc7, dist=4)!
             * Pull across all 4 ranks and verify every single dispatched batch belongs to max distToRoot
             * while deeper critical-path work exists (even if a rank pretends to hold a warm target on a
             * shallower leaf!). */
            uint32_t firstAnc = UINT32_MAX;
            for (int r = 0; r < 4; ++r) {
                RcCtrlMsg p{}; p.type = kCtrlPullWork; p.a = kTrackAlign;
                p.b = c2.eventIdOf("galGal6"); /* shallower clade (Anc6/Anc8) warm target */
                p.c = 0u;
                auto reps = c2.handleMessage(r, p, gc);
                assert(!reps.empty() && reps[0].second.type == kCtrlAssignBatch);
                if (firstAnc == UINT32_MAX) firstAnc = reps[0].second.b;
                assert(reps[0].second.b == firstAnc &&
                       "Shallower warm target or unclaimedTarget preempted deepest critical-path ancestor!");
            }
            std::cout << "[PASS] Critical-Path Strict Priority Guard (0 shallower-clade warm/unclaimed inversions!)\n";
        }
    }

    std::cout << "=== ALL B10K (10,000 genomes x 1,000 & 10,000 procs) Coordinator Stress Tests PASSED! ===\n";
    return 0;
}
