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
};

static SimResult runDiscreteEventSim(const ProgressivePlan &plan,
                                     const std::vector<std::pair<std::string, uint64_t>> &leaves,
                                     int worldSize,
                                     uint32_t chunksPerGenome,
                                     uint32_t resumeFirstK,
                                     bool forceL2,
                                     uint64_t seed) {
    B10kDagCoordinator coord;
    B10kCoordConfig cfg;
    cfg.worldSize       = worldSize;
    cfg.trimIngroups    = true;
    cfg.needUnmask      = false;
    cfg.allowLevel1     = true;
    cfg.forceLevel2     = forceL2;
    cfg.allowOppDistBar = true;
    coord.init(plan, leaves, cfg);

    std::unordered_set<uint32_t> readyEvents;
    std::unordered_set<uint32_t> completedAncs;
    const uint32_t nLeaves = static_cast<uint32_t>(leaves.size());
    const uint32_t nAnc    = static_cast<uint32_t>(plan.subproblemsPostOrder.size());

    if (resumeFirstK > 0) {
        for (uint32_t li = 0; li < nLeaves; ++li) {
            coord.markResumedLeaf(li, chunksPerGenome);
            readyEvents.insert(li);
        }
        for (uint32_t ai = 0; ai < std::min<uint32_t>(resumeFirstK, nAnc); ++ai) {
            coord.markResumedAncestor(ai, chunksPerGenome, static_cast<int>(ai % static_cast<uint32_t>(worldSize)));
            readyEvents.insert(nLeaves + ai);
            completedAncs.insert(ai);
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    std::mt19937_64 rng(seed);
    std::priority_queue<SimEvent, std::vector<SimEvent>, std::greater<SimEvent>> evQ;

    std::vector<bool> alignDead(static_cast<size_t>(worldSize), false);
    std::vector<bool> consDead(static_cast<size_t>(worldSize), false);
    std::vector<uint32_t> warmEv(static_cast<size_t>(worldSize), kNoEventId);
    std::vector<uint32_t> warmCh(static_cast<size_t>(worldSize), 0u);

    uint64_t curTime = 0;
    uint64_t busyTicks = 0;
    std::vector<uint32_t> gcEvents;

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
            switch (rep.type) {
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
                    /* Verify all dependencies are ready before execution! */
                    const auto &sp = plan.subproblemsPostOrder[rep.a];
                    for (const auto &ig : sp.ingroups) assert(readyEvents.count(coord.eventIdOf(ig)));
                    for (const auto &og : sp.outgroups) assert(readyEvents.count(coord.eventIdOf(og)));
                    uint64_t lzDur   = 40 + (rng() % 30);
                    uint64_t consDur = 15 + (rng() % 10);
                    busyTicks += lzDur + consDur;
                    /* Simulate align -> cons handoff + earlyRef + done */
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

    /* Boot all W ranks' align + cons pullers */
    for (int r = 0; r < worldSize; ++r) {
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

        SimResult r1k = runDiscreteEventSim(plan, leaves, /*W=*/1000, /*chunks=*/4u, /*resumeK=*/0u, false, 101ULL);
        double eff1k = 100.0 * static_cast<double>(r1k.busyRankTicks) /
                       (static_cast<double>(r1k.simMakespanTicks) * 1000.0);
        std::cout << "[PASS] B10K N=10,000 x W=1,000 procs: plan=" << planSec << "s, coord_sim=" << r1k.wallSec
                  << "s, L1=" << r1k.stats.level1AncestorsRun << ", L2=" << r1k.stats.level2AncestorsRun
                  << ", batches=" << r1k.stats.totalMicroBatches << ", warmHits=" << r1k.stats.warmTargetHits
                  << ", gcReclaimed=" << r1k.stats.gcEventsReclaimed << ", ctrlMsgs=" << r1k.stats.ctrlMessagesHandled
                  << ", simClusterEff=" << eff1k << "%, peakRSS=" << r1k.peakRssMiB << " MiB\n";
        assert(r1k.stats.level1AncestorsRun >= 7000u);
        assert(r1k.stats.gcEventsReclaimed == 19998u);
        assert(r1k.wallSec < 5.0);

        /* Test 2: N = 10,000 birds (9,999 ancestors) x W = 10,000 supercomputer processes! */
        SimResult r10k = runDiscreteEventSim(plan, leaves, /*W=*/10000, /*chunks=*/4u, /*resumeK=*/0u, false, 202ULL);
        std::cout << "[PASS] B10K N=10,000 x W=10,000 procs: coord_sim=" << r10k.wallSec
                  << "s, L1=" << r10k.stats.level1AncestorsRun << ", L2=" << r10k.stats.level2AncestorsRun
                  << ", batches=" << r10k.stats.totalMicroBatches << ", warmHits=" << r10k.stats.warmTargetHits
                  << ", gcReclaimed=" << r10k.stats.gcEventsReclaimed << ", ctrlMsgs=" << r10k.stats.ctrlMessagesHandled
                  << ", peakRSS=" << r10k.peakRssMiB << " MiB\n";
        assert(r10k.stats.gcEventsReclaimed == 19998u);
        assert(r10k.wallSec < 15.0);
    }

    /* Test 3: Mid-Run Checkpoint --resume Recovery (N = 1,000 birds x W = 64 procs, resume after 500 ancestors!) */
    {
        const int N = 1000;
        const std::string sf = generateRandomBalancedSeqFile(N, tmpDir + "/b10k_sim_1k.seq", 9999ULL);
        ProgressivePlan plan = buildProgressivePlan(sf, cfg, "", 1.0, "");
        std::vector<std::pair<std::string, uint64_t>> leaves;
        for (int i = 0; i < N; ++i) leaves.emplace_back("bird" + std::to_string(i), 1000000000ULL);

        SimResult rr = runDiscreteEventSim(plan, leaves, /*W=*/64, /*chunks=*/4u, /*resumeK=*/500u, false, 303ULL);
        assert(rr.stats.resumedLeaves == 1000u);
        assert(rr.stats.resumedAncestors == 500u);
        assert(rr.stats.totalAncestorsDone == 999u);
        assert(rr.stats.level1AncestorsRun + rr.stats.level2AncestorsRun == 499u);
        std::cout << "[PASS] Checkpoint --resume N=1,000 x W=64 (500 resumed, 499 computed, 0 duplicates): "
                  << rr.wallSec << "s\n";
    }

    /* Test 4: 10-Bird Topology x W = 2 procs (p3 Dual-NUMA Simulation) */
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
        SimResult r2 = runDiscreteEventSim(plan, leaves, /*W=*/2, /*chunks=*/13u, /*resumeK=*/0u, false, 404ULL);
        assert(r2.stats.totalAncestorsDone == 9u);
        assert(r2.stats.gcEventsReclaimed == 18u);
        std::cout << "[PASS] 10-Bird Topology x W=2 (p3 simulation): L1=" << r2.stats.level1AncestorsRun
                  << ", L2=" << r2.stats.level2AncestorsRun << ", batches=" << r2.stats.totalMicroBatches
                  << ", warmHits=" << r2.stats.warmTargetHits << ", gcReclaimed=" << r2.stats.gcEventsReclaimed << "\n";
    }

    std::cout << "=== ALL B10K (10,000 genomes x 1,000 & 10,000 procs) Coordinator Stress Tests PASSED! ===\n";
    return 0;
}
