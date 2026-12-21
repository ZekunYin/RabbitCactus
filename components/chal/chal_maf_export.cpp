#include "chal_maf_export.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <mutex>
#include <omp.h>
#include <sstream>
#include <sys/stat.h>
#include <unistd.h>

namespace chal {

namespace {

// Fast unsigned int64 -> ASCII decimal helper
inline char *appendU64(char *dst, uint64_t v) {
    char tmp[24];
    int n = 0;
    do {
        tmp[n++] = static_cast<char>('0' + (v % 10ULL));
        v /= 10ULL;
    } while (v != 0);
    for (int i = n - 1; i >= 0; --i) {
        *dst++ = tmp[i];
    }
    return dst;
}

inline void appendU64Vec(std::vector<char> &buf, uint64_t v) {
    char tmp[24];
    char *end = appendU64(tmp, v);
    buf.insert(buf.end(), tmp, end);
}

inline void appendBytesVec(std::vector<char> &buf, const char *s, size_t n) {
    buf.insert(buf.end(), s, s + n);
}

struct SeqMeta {
    uint32_t sortKey = 0;
    int32_t genomeIdx = -1;
    hal_index_t seqIdxInGenome = 0;
    hal_index_t seqStartPos = 0;
    hal_size_t srcLength = 0;
    std::string displayName;
    const char *dnaAscii = nullptr;
};

struct MafContext {
    ChalAlignment &aln;
    const ChalMafOptions &opts;
    int32_t refGenomeIdx = -1;
    std::vector<uint8_t> targetMask;
    std::vector<uint8_t> scopeMask;
    std::vector<uint8_t> emitMask;

    // Global sequence sort table matching ColumnIterator::SequenceLess: (genome.name, seqIdxInGenome)
    std::vector<SeqMeta> seqMetaByKey;
    std::vector<std::vector<uint32_t>> genomeSeqToSortKey; // [gIdx][seqIdx] -> sortKey
    hal_index_t effectiveMaxBlockLen = 1000;

    // On-demand / streaming shard state (Phase 2.2: true bounded LRU cache < 32 GiB!)
    bool streamingShards = false;
    uint64_t dnaCacheBudgetBytes = 8ULL << 30;
    uint64_t segCacheBudgetBytes = 24ULL << 30;
    mutable std::atomic<uint64_t> loadedDnaBytes{0};
    mutable std::atomic<uint64_t> loadedSegBytes{0};
    mutable std::atomic<uint64_t> accessTick{1};
    mutable std::unique_ptr<std::atomic<uint8_t>[]> segState;
    mutable std::unique_ptr<std::atomic<uint8_t>[]> dnaState;
    mutable std::unique_ptr<std::atomic<uint64_t>[]> segLastTick;
    mutable std::unique_ptr<std::atomic<uint64_t>[]> dnaLastTick;
    mutable std::mutex segLocks[64];
    mutable std::mutex dnaLocks[64];

    MafContext(ChalAlignment &a, const ChalMafOptions &o) : aln(a), opts(o) {
        effectiveMaxBlockLen = (opts.maxBlockLen <= 0) ? std::numeric_limits<hal_index_t>::max() : opts.maxBlockLen;
    }

    inline void ensureGenomeSegs(int32_t gIdx) const {
        const size_t idx = static_cast<size_t>(gIdx);
        if (__builtin_expect(segState[idx].load(std::memory_order_acquire) == 2, 1)) {
            if (streamingShards) {
                segLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            }
            return;
        }
        std::lock_guard<std::mutex> lk(segLocks[idx & 63u]);
        if (segState[idx].load(std::memory_order_relaxed) != 2) {
            aln.loadGenomeTop(gIdx, 1);
            aln.loadGenomeBot(gIdx, 1);
            const ChalGenome &g = aln.genomes[idx];
            loadedSegBytes.fetch_add(g.topBlob.rawSize + g.botBlob.rawSize, std::memory_order_relaxed);
            segLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            segState[idx].store(2, std::memory_order_release);
        }
    }

    inline void ensureGenomeDna(int32_t gIdx, int numThreads = 1) const {
        const size_t idx = static_cast<size_t>(gIdx);
        if (__builtin_expect(dnaState[idx].load(std::memory_order_acquire) == 2, 1)) {
            if (streamingShards) {
                dnaLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            }
            return;
        }
        std::lock_guard<std::mutex> lk(dnaLocks[idx & 63u]);
        if (dnaState[idx].load(std::memory_order_relaxed) != 2) {
            aln.loadGenomeDna(gIdx, numThreads);
            const ChalGenome &g = aln.genomes[idx];
            loadedDnaBytes.fetch_add(g.dnaPacked.size(), std::memory_order_relaxed);
            dnaLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            dnaState[idx].store(2, std::memory_order_release);
        }
    }

    // Must ONLY be called at synchronized chunk/wave boundaries when zero worker threads are traversing `aln`!
    // Phase 2.2: True LRU eviction down to 75% watermark so hot clade shards stay warm while RAM stays < 32 GiB!
    void evictStreamingCachesIfNeeded() {
        if (!streamingShards) {
            return;
        }
        const size_t nGen = aln.genomes.size();
        bool evictedAny = false;

        if (loadedDnaBytes.load(std::memory_order_relaxed) > dnaCacheBudgetBytes) {
            const uint64_t target = (dnaCacheBudgetBytes * 3ULL) / 4ULL;
            std::vector<std::pair<uint64_t, size_t>> loaded;
            for (size_t i = 0; i < nGen; ++i) {
                if (static_cast<int32_t>(i) == refGenomeIdx) continue;
                if (dnaState[i].load(std::memory_order_relaxed) == 2) {
                    loaded.emplace_back(dnaLastTick[i].load(std::memory_order_relaxed), i);
                }
            }
            std::sort(loaded.begin(), loaded.end());
            uint64_t cur = loadedDnaBytes.load(std::memory_order_relaxed);
            for (const auto &pr : loaded) {
                if (cur <= target && cur <= dnaCacheBudgetBytes) break;
                ChalGenome &g = aln.genomes[pr.second];
                const uint64_t sz = g.dnaPacked.size();
                std::vector<uint8_t>().swap(g.dnaPacked);
                std::vector<char>().swap(g.dnaAscii);
                g.dnaLoaded = false;
                dnaState[pr.second].store(0, std::memory_order_relaxed);
                cur = (cur >= sz) ? (cur - sz) : 0ULL;
                evictedAny = true;
            }
            loadedDnaBytes.store(cur, std::memory_order_relaxed);
        }

        if (loadedSegBytes.load(std::memory_order_relaxed) > segCacheBudgetBytes) {
            const uint64_t target = (segCacheBudgetBytes * 3ULL) / 4ULL;
            std::vector<std::pair<uint64_t, size_t>> loaded;
            for (size_t i = 0; i < nGen; ++i) {
                if (static_cast<int32_t>(i) == refGenomeIdx) continue;
                if (segState[i].load(std::memory_order_relaxed) == 2) {
                    loaded.emplace_back(segLastTick[i].load(std::memory_order_relaxed), i);
                }
            }
            std::sort(loaded.begin(), loaded.end());
            uint64_t cur = loadedSegBytes.load(std::memory_order_relaxed);
            for (const auto &pr : loaded) {
                if (cur <= target && cur <= segCacheBudgetBytes) break;
                ChalGenome &g = aln.genomes[pr.second];
                const uint64_t sz = g.topBlob.rawSize + g.botBlob.rawSize;
                std::vector<hal_index_t>().swap(g.topStart);
                std::vector<hal_index_t>().swap(g.topBottomParse);
                std::vector<hal_index_t>().swap(g.topNextParalogy);
                std::vector<hal_index_t>().swap(g.topParent);
                std::vector<uint8_t>().swap(g.topParentRev);
                std::vector<hal_index_t>().swap(g.botStart);
                std::vector<hal_index_t>().swap(g.botTopParse);
                std::vector<hal_index_t>().swap(g.botChildIdx);
                std::vector<uint8_t>().swap(g.botChildRev);
                g.topLoaded = false;
                g.botLoaded = false;
                g.needsParseCrossLink = (g.numTopSegs > 0 && g.numBotSegs > 0);
                segState[pr.second].store(0, std::memory_order_relaxed);
                cur = (cur >= sz) ? (cur - sz) : 0ULL;
                evictedAny = true;
            }
            loadedSegBytes.store(cur, std::memory_order_relaxed);
        }

#if defined(__GLIBC__)
        if (evictedAny) {
            (void)::malloc_trim(0);
        }
#else
        (void)evictedAny;
#endif
    }

    void init() {
        const size_t nGen = aln.genomes.size();
        targetMask.assign(nGen, 0);
        bool hasTargetSubset = false;

        if (!opts.rootGenomeName.empty()) {
            int32_t rIdx = aln.getGenomeIdx(opts.rootGenomeName);
            if (rIdx < 0) {
                throw chal_exception("Root genome " + opts.rootGenomeName + ", not found in alignment");
            }
            if (rIdx != aln.rootGenomeIdx) {
                hasTargetSubset = true;
                markSubtreeTargets(rIdx);
            }
        }

        if (!opts.targetGenomes.empty()) {
            hasTargetSubset = true;
            for (const std::string &tn : splitChar(opts.targetGenomes, ',')) {
                int32_t tIdx = aln.getGenomeIdx(tn);
                if (tIdx < 0) {
                    throw chal_exception("Target genome, " + tn + ", not found in alignment");
                }
                targetMask[static_cast<size_t>(tIdx)] = 1;
            }
        }

        if (!opts.refGenomeName.empty()) {
            refGenomeIdx = aln.getGenomeIdx(opts.refGenomeName);
            if (refGenomeIdx < 0) {
                throw chal_exception("Reference genome, " + opts.refGenomeName + ", not found in alignment");
            }
        } else {
            refGenomeIdx = aln.rootGenomeIdx;
        }

        if (opts.noAncestors && !aln.genomes[static_cast<size_t>(refGenomeIdx)].childGenomeIdxs.empty() && !opts.global) {
            throw chal_exception("Since the reference genome to be used for the MAF is ancestral (" +
                                 aln.genomes[static_cast<size_t>(refGenomeIdx)].name +
                                 "), the --noAncestors option is invalid. The --refGenome option can be used to specify a different reference.");
        }

        if (hasTargetSubset && !opts.global) {
            std::vector<int32_t> spanInputs;
            for (size_t i = 0; i < nGen; ++i) {
                if (targetMask[i]) {
                    spanInputs.push_back(static_cast<int32_t>(i));
                }
            }
            targetMask[static_cast<size_t>(refGenomeIdx)] = 1;
            spanInputs.push_back(refGenomeIdx);
            scopeMask = aln.getSpanningTreeMask(spanInputs);
        } else {
            scopeMask.assign(nGen, 1);
        }

        emitMask.assign(nGen, 0);
        for (size_t i = 0; i < nGen; ++i) {
            bool isLeaf = aln.genomes[i].childGenomeIdxs.empty();
            if ((!opts.noAncestors || isLeaf) && (!hasTargetSubset || opts.global || targetMask[i])) {
                emitMask[i] = 1;
            }
        }

        segState = std::make_unique<std::atomic<uint8_t>[]>(nGen);
        dnaState = std::make_unique<std::atomic<uint8_t>[]>(nGen);
        segLastTick = std::make_unique<std::atomic<uint64_t>[]>(nGen);
        dnaLastTick = std::make_unique<std::atomic<uint64_t>[]>(nGen);
        uint64_t estEmitDnaBytes = 0;
        uint64_t estScopeSegBytes = 0;
        for (size_t i = 0; i < nGen; ++i) {
            segState[i].store(0, std::memory_order_relaxed);
            dnaState[i].store(0, std::memory_order_relaxed);
            segLastTick[i].store(0, std::memory_order_relaxed);
            dnaLastTick[i].store(0, std::memory_order_relaxed);
            if (emitMask[i] || opts.printTree) {
                estEmitDnaBytes += aln.genomes[i].totalSequenceLength;
            }
            if (scopeMask[i] || opts.global) {
                estScopeSegBytes += aln.genomes[i].topBlob.rawSize + aln.genomes[i].botBlob.rawSize;
            }
        }

        const char *forceStreamEnv = std::getenv("RC_CHAL_STREAM_SHARDS");
        const bool forceStream = (forceStreamEnv != nullptr && forceStreamEnv[0] == '1');
        if (const char *capEnv = std::getenv("RC_CHAL_STREAM_CACHE_BYTES")) {
            uint64_t cap = std::strtoull(capEnv, nullptr, 10);
            dnaCacheBudgetBytes = cap;
            segCacheBudgetBytes = cap;
        } else if (const char *gibEnv = std::getenv("RC_MAF_CACHE_GIB"); gibEnv && gibEnv[0] != '\0') {
            uint64_t tot = std::max<uint64_t>(1ULL, std::strtoull(gibEnv, nullptr, 10)) << 30;
            dnaCacheBudgetBytes = std::max<uint64_t>(256ULL << 20, tot / 4ULL);
            segCacheBudgetBytes = tot - dnaCacheBudgetBytes;
        }
        streamingShards = forceStream ||
                          (aln.isSharded && (estEmitDnaBytes > dnaCacheBudgetBytes || estScopeSegBytes > segCacheBudgetBytes)) ||
                          (estEmitDnaBytes > (32ULL << 30));

        if (streamingShards) {
            /* Preload ONLY the reference genome's segment tables; all other shards load lazily on demand! */
            ensureGenomeSegs(refGenomeIdx);
        } else {
            // Load required segment & DNA arrays and unpack DNA in parallel across genomes
            int outerThreads = std::max(1, std::min(opts.numThreads, static_cast<int>(nGen)));
            int innerThreads = std::max(1, opts.numThreads / outerThreads);
            bool loadErr = false;
            std::string loadErrMsg;
#pragma omp parallel for num_threads(outerThreads) schedule(dynamic, 1) if (outerThreads > 1)
            for (size_t i = 0; i < nGen; ++i) {
                try {
                    if (scopeMask[i] || opts.global) {
                        aln.loadGenomeTop(static_cast<int32_t>(i), innerThreads);
                        aln.loadGenomeBot(static_cast<int32_t>(i), innerThreads);
                        segState[i].store(2, std::memory_order_release);
                    }
                    if (emitMask[i] || opts.printTree) {
                        aln.loadGenomeDna(static_cast<int32_t>(i), innerThreads);
                        ChalGenome &g = aln.genomes[i];
                        if (g.dnaAscii.size() != g.totalSequenceLength) {
                            unpackFullGenomeDna(g.dnaPacked.data(), g.totalSequenceLength, g.dnaAscii, innerThreads);
                        }
                        dnaState[i].store(2, std::memory_order_release);
                    }
                } catch (const std::exception &e) {
#pragma omp critical
                    {
                        loadErr = true;
                        loadErrMsg = e.what();
                    }
                }
            }
            if (loadErr) {
                throw chal_exception(loadErrMsg);
            }
        }

        // Sort genomes by name to assign global SequenceLess sortKey
        std::vector<int32_t> sortedGenomes(nGen);
        for (size_t i = 0; i < nGen; ++i) {
            sortedGenomes[i] = static_cast<int32_t>(i);
        }
        std::sort(sortedGenomes.begin(), sortedGenomes.end(), [&](int32_t a, int32_t b) {
            return aln.genomes[static_cast<size_t>(a)].name < aln.genomes[static_cast<size_t>(b)].name;
        });

        genomeSeqToSortKey.resize(nGen);
        size_t totalSeqs = 0;
        for (size_t i = 0; i < nGen; ++i) {
            totalSeqs += aln.genomes[i].sequences.size();
        }
        seqMetaByKey.reserve(totalSeqs);

        uint32_t keyCounter = 0;
        for (int32_t gIdx : sortedGenomes) {
            const ChalGenome &g = aln.genomes[static_cast<size_t>(gIdx)];
            genomeSeqToSortKey[static_cast<size_t>(gIdx)].resize(g.sequences.size());
            for (size_t s = 0; s < g.sequences.size(); ++s) {
                const ChalSequence &seq = g.sequences[s];
                uint32_t k = keyCounter++;
                genomeSeqToSortKey[static_cast<size_t>(gIdx)][s] = k;
                SeqMeta sm;
                sm.sortKey = k;
                sm.genomeIdx = gIdx;
                sm.seqIdxInGenome = static_cast<hal_index_t>(s);
                sm.seqStartPos = seq.startPos;
                sm.srcLength = seq.length;
                sm.displayName = opts.ucscNames ? (g.name + "." + seq.name) : seq.name;
                sm.dnaAscii = g.dnaAscii.empty() ? nullptr : (g.dnaAscii.data() + seq.startPos);
                seqMetaByKey.push_back(std::move(sm));
            }
        }
    }

  private:
    void markSubtreeTargets(int32_t gIdx) {
        targetMask[static_cast<size_t>(gIdx)] = 1;
        for (int32_t c : aln.genomes[static_cast<size_t>(gIdx)].childGenomeIdxs) {
            markSubtreeTargets(c);
        }
    }
};

// ============================================================================
// Fast 3-Phase OpenMP Interval-Run Exporter
// ============================================================================
struct RunHit {
    uint32_t seqSortKey;
    uint8_t rev; // 1 = '-' strand, 0 = '+' strand
    hal_index_t seqRelPos; // 0-based forward coordinate within sequence (dnaArrayIdx - seq.startPos)
};

struct IntervalRun {
    hal_index_t refSeqPos; // 0-based coordinate in reference sequence
    uint32_t runLen;
    uint32_t hitBegin;
    uint32_t hitCount;
};

class IntervalRunExtractor {
  public:
    const MafContext &ctx;
    std::vector<RunHit> tempHits;

    explicit IntervalRunExtractor(const MafContext &c) : ctx(c) {
        tempHits.reserve(ctx.aln.genomes.size() * 2);
    }

    inline bool isCanonicalParalog(int32_t gIdx, hal_index_t tIdx) const {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) {
            return false;
        }
        ctx.ensureGenomeSegs(g.parentGenomeIdx);
        const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(g.parentGenomeIdx)];
        int32_t slot = pg.getChildSlot(gIdx);
        return slot >= 0 && pg.botChildIndex(pBotIdx, static_cast<uint32_t>(slot)) == tIdx;
    }

    uint32_t extractAt(int32_t startGenomeIdx, hal_index_t startGenomePos, hal_index_t maxAllowedLen) {
        tempHits.clear();
        _runLen = maxAllowedLen;
        ctx.ensureGenomeSegs(startGenomeIdx);
        const ChalGenome &rg = ctx.aln.genomes[static_cast<size_t>(startGenomeIdx)];

        if (rg.numTopSegs > 0) {
            hal_index_t tIdx = rg.findTopSegAtSite(startGenomePos);
            boundByTop(rg, tIdx, startGenomePos, false);
            recordHit(startGenomeIdx, startGenomePos, false);

            updateParent(startGenomeIdx, tIdx, startGenomePos, false);
            if (!ctx.opts.onlyOrthologs) {
                updateNextTopDup(startGenomeIdx, tIdx, startGenomePos, false);
            }
            updateParseDown(startGenomeIdx, tIdx, startGenomePos, false);
        } else {
            hal_index_t bIdx = rg.findBotSegAtSite(startGenomePos);
            boundByBot(rg, bIdx, startGenomePos, false);
            recordHit(startGenomeIdx, startGenomePos, false);

            for (uint32_t c = 0; c < rg.botNumChildren; ++c) {
                updateChild(startGenomeIdx, bIdx, startGenomePos, false, c);
            }
        }

        // Sort hits by SequenceLess (sortKey), preserving exact push order for paralogs on the same sequence
        if (tempHits.size() > 1) {
            std::stable_sort(tempHits.begin(), tempHits.end(), [](const RunHit &a, const RunHit &b) {
                return a.seqSortKey < b.seqSortKey;
            });
        }
        return static_cast<uint32_t>(_runLen);
    }

  private:
    hal_index_t _runLen = 1;

    inline void boundByTop(const ChalGenome &g, hal_index_t tIdx, hal_index_t pos, bool rev) {
        hal_index_t s = g.topStart[static_cast<size_t>(tIdx)];
        hal_index_t e = g.topStart[static_cast<size_t>(tIdx) + 1];
        hal_index_t rem = rev ? (pos - s + 1) : (e - pos);
        if (rem < _runLen) {
            _runLen = rem;
        }
    }

    inline void boundByBot(const ChalGenome &g, hal_index_t bIdx, hal_index_t pos, bool rev) {
        hal_index_t s = g.botStart[static_cast<size_t>(bIdx)];
        hal_index_t e = g.botStart[static_cast<size_t>(bIdx) + 1];
        hal_index_t rem = rev ? (pos - s + 1) : (e - pos);
        if (rem < _runLen) {
            _runLen = rem;
        }
    }

    inline void recordHit(int32_t gIdx, hal_index_t gPos, bool rev) {
        if (!ctx.emitMask[static_cast<size_t>(gIdx)]) {
            return;
        }
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        const ChalSequence *seq = g.getSequenceBySite(gPos);
        assert(seq != nullptr);
        uint32_t sk = ctx.genomeSeqToSortKey[static_cast<size_t>(gIdx)][static_cast<size_t>(seq->seqIdxInGenome)];
        tempHits.push_back({sk, static_cast<uint8_t>(rev ? 1 : 0), gPos - seq->startPos});
    }

    void updateParent(int32_t gIdx, hal_index_t tIdx, hal_index_t tPos, bool tRev) {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) {
            return;
        }
        int32_t pGIdx = g.parentGenomeIdx;
        if (!ctx.scopeMask[static_cast<size_t>(pGIdx)]) {
            return;
        }
        if (ctx.opts.noDupes && !isCanonicalParalog(gIdx, tIdx)) {
            return;
        }

        ctx.ensureGenomeSegs(pGIdx);
        const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(pGIdx)];
        hal_index_t tStart = g.topStart[static_cast<size_t>(tIdx)];
        hal_index_t tEnd = g.topStart[static_cast<size_t>(tIdx) + 1];
        hal_index_t startOff = tRev ? (tEnd - 1 - tPos) : (tPos - tStart);

        bool edgeRev = g.topParentRev[static_cast<size_t>(tIdx)] != 0;
        bool pRev = tRev ^ edgeRev;
        hal_index_t pStart = pg.botStart[static_cast<size_t>(pBotIdx)];
        hal_index_t pEnd = pg.botStart[static_cast<size_t>(pBotIdx) + 1];
        hal_index_t pPos = pRev ? (pEnd - 1 - startOff) : (pStart + startOff);

        boundByBot(pg, pBotIdx, pPos, pRev);
        recordHit(pGIdx, pPos, pRev);

        updateParseUp(pGIdx, pBotIdx, pPos, pRev);

        for (uint32_t c = 0; c < pg.botNumChildren; ++c) {
            if (pg.childGenomeIdxs[c] != gIdx) {
                updateChild(pGIdx, pBotIdx, pPos, pRev, c);
            }
        }
    }

    void updateChild(int32_t gIdx, hal_index_t bIdx, hal_index_t bPos, bool bRev, uint32_t childSlot) {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        int32_t cGIdx = g.childGenomeIdxs[childSlot];
        if (!ctx.scopeMask[static_cast<size_t>(cGIdx)]) {
            return;
        }
        hal_index_t cTopIdx = g.botChildIndex(bIdx, childSlot);
        if (cTopIdx == NULL_INDEX) {
            return;
        }

        ctx.ensureGenomeSegs(cGIdx);
        const ChalGenome &cg = ctx.aln.genomes[static_cast<size_t>(cGIdx)];
        hal_index_t bStart = g.botStart[static_cast<size_t>(bIdx)];
        hal_index_t bEnd = g.botStart[static_cast<size_t>(bIdx) + 1];
        hal_index_t startOff = bRev ? (bEnd - 1 - bPos) : (bPos - bStart);

        bool edgeRev = g.botChildReversed(bIdx, childSlot);
        bool cRev = bRev ^ edgeRev;
        hal_index_t cStart = cg.topStart[static_cast<size_t>(cTopIdx)];
        hal_index_t cEnd = cg.topStart[static_cast<size_t>(cTopIdx) + 1];
        hal_index_t cPos = cRev ? (cEnd - 1 - startOff) : (cStart + startOff);

        boundByTop(cg, cTopIdx, cPos, cRev);
        recordHit(cGIdx, cPos, cRev);

        updateNextTopDup(cGIdx, cTopIdx, cPos, cRev);
        updateParseDown(cGIdx, cTopIdx, cPos, cRev);
    }

    void updateNextTopDup(int32_t gIdx, hal_index_t firstTopIdx, hal_index_t firstPos, bool firstRev) {
        if (ctx.opts.noDupes) {
            return;
        }
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        if (g.parentGenomeIdx < 0 || !ctx.scopeMask[static_cast<size_t>(g.parentGenomeIdx)]) {
            return;
        }
        hal_index_t nextIdx = g.topNextParalogy[static_cast<size_t>(firstTopIdx)];
        if (nextIdx == NULL_INDEX) {
            return;
        }

        hal_index_t curIdx = firstTopIdx;
        hal_index_t curPos = firstPos;
        bool curRev = firstRev;

        do {
            hal_index_t dupIdx = g.topNextParalogy[static_cast<size_t>(curIdx)];
            hal_index_t curStart = g.topStart[static_cast<size_t>(curIdx)];
            hal_index_t curEnd = g.topStart[static_cast<size_t>(curIdx) + 1];
            hal_index_t startOff = curRev ? (curEnd - 1 - curPos) : (curPos - curStart);

            bool curParRev = g.topParentRev[static_cast<size_t>(curIdx)] != 0;
            bool dupParRev = g.topParentRev[static_cast<size_t>(dupIdx)] != 0;
            bool dupRev = curRev ^ (curParRev != dupParRev);

            hal_index_t dupStart = g.topStart[static_cast<size_t>(dupIdx)];
            hal_index_t dupEnd = g.topStart[static_cast<size_t>(dupIdx) + 1];
            hal_index_t dupPos = dupRev ? (dupEnd - 1 - startOff) : (dupStart + startOff);

            boundByTop(g, dupIdx, dupPos, dupRev);
            recordHit(gIdx, dupPos, dupRev);
            updateParseDown(gIdx, dupIdx, dupPos, dupRev);

            curIdx = dupIdx;
            curPos = dupPos;
            curRev = dupRev;
        } while (g.topNextParalogy[static_cast<size_t>(curIdx)] != NULL_INDEX &&
                 g.topNextParalogy[static_cast<size_t>(curIdx)] != firstTopIdx);
    }

    void updateParseUp(int32_t gIdx, hal_index_t bIdx, hal_index_t pos, bool rev) {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t tIdx = g.botTopParse[static_cast<size_t>(bIdx)];
        if (tIdx == NULL_INDEX) {
            return;
        }
        while (pos >= g.topStart[static_cast<size_t>(tIdx) + 1]) {
            ++tIdx;
        }
        boundByTop(g, tIdx, pos, rev);
        updateParent(gIdx, tIdx, pos, rev);
        if (!ctx.opts.onlyOrthologs) {
            updateNextTopDup(gIdx, tIdx, pos, rev);
        }
    }

    void updateParseDown(int32_t gIdx, hal_index_t tIdx, hal_index_t pos, bool rev) {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t bIdx = g.topBottomParse[static_cast<size_t>(tIdx)];
        if (bIdx == NULL_INDEX) {
            return;
        }
        while (pos >= g.botStart[static_cast<size_t>(bIdx) + 1]) {
            ++bIdx;
        }
        boundByBot(g, bIdx, pos, rev);
        for (uint32_t c = 0; c < g.botNumChildren; ++c) {
            updateChild(gIdx, bIdx, pos, rev, c);
        }
    }
};

// Phase 2 & 3 Block descriptors
struct BlockSlice {
    uint32_t runIdx;
    uint32_t offsetInRun;
    uint32_t sliceLen;
};

struct BlockRowSpec {
    uint32_t seqSortKey;
    uint16_t occIdx; // 0 for first paralog of this sequence, 1 for second, ...
    uint8_t strand;  // '+' or '-'
    hal_index_t mafStart;
    hal_index_t ungappedLen;
};

struct MafBlockSpec {
    uint32_t sliceBegin;
    uint32_t sliceCount;
    uint32_t rowBegin;
    uint32_t rowCount;
    uint32_t totalCols;
};

// Persistent MafBlock state across convertSequence calls (exact match to hal::MafBlock)
class ExactMafBlockState {
  public:
    struct EntrySlot {
        uint32_t seqSortKey = 0;
        int16_t lastUsed = 0;
        uint8_t strand = '+';
        uint8_t active = 0;
        hal_index_t start = NULL_INDEX;
        hal_index_t length = 0;
    };

    const MafContext &ctx;
    std::vector<EntrySlot> entries;

    explicit ExactMafBlockState(const MafContext &c) : ctx(c) {}

    void resetEntries() {
        size_t outIdx = 0;
        for (size_t i = 0; i < entries.size(); ++i) {
            EntrySlot &e = entries[i];
            if (!e.active) {
                if (e.lastUsed > 10) {
                    continue; // Evict entry unused for >10 consecutive resets
                }
                ++e.lastUsed;
            } else {
                e.lastUsed = 0;
            }
            e.active = 0;
            e.strand = '+';
            e.start = NULL_INDEX;
            e.length = 0;
            entries[outIdx++] = e;
        }
        entries.resize(outIdx);
    }

    inline hal_index_t hitMafPos(const RunHit &h, uint32_t offsetInRun) const {
        const SeqMeta &sm = ctx.seqMetaByKey[h.seqSortKey];
        hal_index_t fwdPos = h.rev ? (h.seqRelPos - static_cast<hal_index_t>(offsetInRun))
                                   : (h.seqRelPos + static_cast<hal_index_t>(offsetInRun));
        return h.rev ? (static_cast<hal_index_t>(sm.srcLength) - 1 - fwdPos) : fwdPos;
    }

    void initBlock(const RunHit *hits, size_t nHits, uint32_t offsetInRun,
                   uint32_t refSortKey, hal_index_t refSeqPos,
                   const std::vector<uint8_t> &colMapPresent,
                   const std::vector<uint32_t> &presentKeysSorted) {
        resetEntries();

        // Merge presentKeysSorted (keys in ColumnIterator::_colMap) + hits into entries
        std::vector<EntrySlot> newEntries;
        newEntries.reserve(entries.size() + nHits + 8);

        size_t eIdx = 0;
        size_t hIdx = 0;
        for (uint32_t key : presentKeysSorted) {
            if (!colMapPresent[key]) {
                continue;
            }
            // Copy over any existing entries with seqSortKey < key
            while (eIdx < entries.size() && entries[eIdx].seqSortKey < key) {
                newEntries.push_back(entries[eIdx++]);
            }

            // Count hits for `key`
            size_t hStart = hIdx;
            while (hIdx < nHits && hits[hIdx].seqSortKey == key) {
                ++hIdx;
            }
            size_t keyHitCount = hIdx - hStart;

            if (keyHitCount == 0) {
                // Empty DNASet in _colMap: ensure at least one inactive EntrySlot exists for `key`
                if (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                    while (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                        newEntries.push_back(entries[eIdx++]);
                    }
                } else {
                    EntrySlot emptySlot;
                    emptySlot.seqSortKey = key;
                    newEntries.push_back(emptySlot);
                }
            } else {
                for (size_t m = 0; m < keyHitCount; ++m) {
                    const RunHit &h = hits[hStart + m];
                    EntrySlot slot;
                    if (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                        slot = entries[eIdx++];
                    } else {
                        slot.seqSortKey = key;
                    }
                    slot.active = 1;
                    slot.strand = h.rev ? '-' : '+';
                    slot.start = hitMafPos(h, offsetInRun);
                    slot.length = 0;
                    newEntries.push_back(slot);
                }
                while (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                    newEntries.push_back(entries[eIdx++]);
                }
            }
        }
        while (eIdx < entries.size()) {
            newEntries.push_back(entries[eIdx++]);
        }
        entries.swap(newEntries);

        // Locate _reference slot (first entry matching refSortKey, or 0)
        refEntryIdx = 0;
        refFallbackPos = NULL_INDEX;
        for (size_t i = 0; i < entries.size(); ++i) {
            if (entries[i].seqSortKey >= refSortKey) {
                if (entries[i].seqSortKey == refSortKey) {
                    refEntryIdx = i;
                    refFallbackPos = refSeqPos;
                }
                break;
            }
        }
    }

    // Checks whether column at (hits, offsetInRun) can append to current block,
    // and returns max consecutive columns >= 1 from this run that can be appended (0 if cannot append).
    uint32_t maxAppendableCols(const RunHit *hits, size_t nHits, uint32_t offsetInRun, uint32_t remInRun) const {
        size_t eIdx = 0;
        hal_index_t maxCurEntryLen = 0;

        for (size_t h = 0; h < nHits; ++h) {
            uint32_t key = hits[h].seqSortKey;
            while (eIdx < entries.size() && entries[eIdx].seqSortKey != key) {
                ++eIdx;
            }
            if (eIdx == entries.size()) {
                return 0;
            }
            const EntrySlot &slot = entries[eIdx];
            if (slot.active) {
                if (slot.length >= ctx.effectiveMaxBlockLen) {
                    return 0;
                }
                uint8_t hStrand = hits[h].rev ? '-' : '+';
                if (slot.length > 0 && slot.strand != hStrand) {
                    return 0;
                }
                hal_index_t pos = hitMafPos(hits[h], offsetInRun);
                if (pos - slot.start != slot.length) {
                    return 0;
                }
                if (slot.length > maxCurEntryLen) {
                    maxCurEntryLen = slot.length;
                }
            }
            ++eIdx;
        }

        hal_index_t allowByLen = ctx.effectiveMaxBlockLen - maxCurEntryLen;
        if (allowByLen <= 0) {
            return 0;
        }
        return static_cast<uint32_t>(std::min<hal_index_t>(remInRun, allowByLen));
    }

    void appendRunSlice(const RunHit *hits, size_t nHits, uint32_t offsetInRun, uint32_t takeCols) {
        size_t eIdx = 0;
        for (size_t h = 0; h < nHits; ++h) {
            uint32_t key = hits[h].seqSortKey;
            while (eIdx < entries.size() && entries[eIdx].seqSortKey != key) {
                ++eIdx;
            }
            assert(eIdx < entries.size());
            EntrySlot &slot = entries[eIdx];
            if (!slot.active) {
                slot.active = 1;
                slot.strand = hits[h].rev ? '-' : '+';
                slot.start = hitMafPos(hits[h], offsetInRun);
                slot.length = 0;
            }
            slot.length += static_cast<hal_index_t>(takeCols);
            ++eIdx;
        }
    }

    void emitBlockSpec(uint32_t sliceBegin, uint32_t sliceCount, uint32_t totalCols,
                       std::vector<BlockRowSpec> &allRows,
                       std::vector<MafBlockSpec> &allBlocks) const {
        if (!ctx.opts.keepEmptyRefBlocks && refEntryIdx < entries.size() && entries[refEntryIdx].length == 0) {
            return;
        }

        uint32_t rowBegin = static_cast<uint32_t>(allRows.size());

        // Compute occIdx per entry in `entries`
        auto occOfEntry = [&](size_t idx) -> uint16_t {
            uint16_t occ = 0;
            uint32_t k = entries[idx].seqSortKey;
            while (idx > 0 && entries[idx - 1].seqSortKey == k) {
                --idx;
                ++occ;
            }
            return occ;
        };

        // 1. Reference entry first (matching MafBlock::printBlock lines 502-511)
        if (refEntryIdx < entries.size()) {
            const EntrySlot &re = entries[refEntryIdx];
            if (re.active) {
                allRows.push_back({re.seqSortKey, occOfEntry(refEntryIdx), re.strand, re.start, re.length});
            } else if (refFallbackPos != NULL_INDEX) {
                allRows.push_back({re.seqSortKey, occOfEntry(refEntryIdx), re.strand, refFallbackPos, 0});
            }
        }

        // 2. Remaining active entries in SequenceLess order
        for (size_t i = 0; i < entries.size(); ++i) {
            if (i != refEntryIdx && entries[i].active) {
                const EntrySlot &e = entries[i];
                allRows.push_back({e.seqSortKey, occOfEntry(i), e.strand, e.start, e.length});
            }
        }

        uint32_t rowCount = static_cast<uint32_t>(allRows.size()) - rowBegin;
        allBlocks.push_back({sliceBegin, sliceCount, rowBegin, rowCount, totalCols});
    }

    size_t refEntryIdx = 0;
    hal_index_t refFallbackPos = NULL_INDEX;
};

void formatSingleBlock(const MafContext &ctx,
                       const MafBlockSpec &blk,
                       const BlockRowSpec *rows,
                       const BlockSlice *slices,
                       const IntervalRun *runs,
                       const RunHit *allHits,
                       std::vector<char> &seqScratch,
                       std::vector<char> &outBuf) {
    const uint32_t A = blk.rowCount;
    const uint32_t W = blk.totalCols;
    seqScratch.assign(static_cast<size_t>(A) * W, '-');

    // Fill each row's bases across the block's slices (typically 1..4 slices!)
    uint32_t colOff = 0;
    for (uint32_t s = 0; s < blk.sliceCount; ++s) {
        const BlockSlice &sl = slices[blk.sliceBegin + s];
        const IntervalRun &run = runs[sl.runIdx];
        const RunHit *hits = allHits + run.hitBegin;
        const size_t nHits = run.hitCount;
        const uint32_t len = sl.sliceLen;

        uint32_t prevKey = UINT32_MAX;
        uint16_t occ = 0;
        for (size_t h = 0; h < nHits; ++h) {
            uint32_t key = hits[h].seqSortKey;
            if (key == prevKey) {
                ++occ;
            } else {
                prevKey = key;
                occ = 0;
            }

            // Find matching row in rows[0..A-1] (rows[0] is ref, rows[1..A-1] sorted by (seqSortKey, occIdx))
            int32_t rowIdx = -1;
            if (A > 0 && rows[0].seqSortKey == key && rows[0].occIdx == occ) {
                rowIdx = 0;
            } else if (A > 1) {
                // Binary search in rows[1..A-1]
                uint32_t lo = 1, hi = A;
                while (lo < hi) {
                    uint32_t mid = (lo + hi) >> 1;
                    if (rows[mid].seqSortKey < key ||
                        (rows[mid].seqSortKey == key && rows[mid].occIdx < occ)) {
                        lo = mid + 1;
                    } else {
                        hi = mid;
                    }
                }
                if (lo < A && rows[lo].seqSortKey == key && rows[lo].occIdx == occ) {
                    rowIdx = static_cast<int32_t>(lo);
                }
            }
            if (rowIdx < 0) {
                continue;
            }

            char *dst = seqScratch.data() + static_cast<size_t>(rowIdx) * W + colOff;
            const SeqMeta &rowSm = ctx.seqMetaByKey[key];
            const char *seqAscii = rowSm.dnaAscii;
            if (seqAscii != nullptr) {
                if (!hits[h].rev) {
                    const char *src = seqAscii + hits[h].seqRelPos + sl.offsetInRun;
                    std::memcpy(dst, src, len);
                } else {
                    const char *src = seqAscii + (hits[h].seqRelPos - static_cast<hal_index_t>(sl.offsetInRun));
                    for (uint32_t k = 0; k < len; ++k) {
                        dst[k] = static_cast<char>(kRevCompAscii[static_cast<uint8_t>(src[-static_cast<ptrdiff_t>(k)])]);
                    }
                }
            } else {
                const uint8_t *packed = ctx.aln.genomes[static_cast<size_t>(rowSm.genomeIdx)].dnaPacked.data();
                if (!hits[h].rev) {
                    hal_index_t gStart = rowSm.seqStartPos + hits[h].seqRelPos + static_cast<hal_index_t>(sl.offsetInRun);
                    unpackDnaSlice(packed, gStart, len, dst);
                } else {
                    hal_index_t gHighest = rowSm.seqStartPos + (hits[h].seqRelPos - static_cast<hal_index_t>(sl.offsetInRun));
                    hal_index_t gLowStart = gHighest - static_cast<hal_index_t>(len) + 1;
                    unpackDnaSliceRevComp(packed, gLowStart, len, dst);
                }
            }
        }
        colOff += len;
    }

    // Format MAF text for this block
    appendBytesVec(outBuf, "a\n", 2);
    for (uint32_t r = 0; r < A; ++r) {
        const BlockRowSpec &rs = rows[r];
        const SeqMeta &sm = ctx.seqMetaByKey[rs.seqSortKey];
        appendBytesVec(outBuf, "s\t", 2);
        appendBytesVec(outBuf, sm.displayName.data(), sm.displayName.size());
        outBuf.push_back('\t');
        appendU64Vec(outBuf, static_cast<uint64_t>(rs.mafStart));
        outBuf.push_back('\t');
        appendU64Vec(outBuf, static_cast<uint64_t>(rs.ungappedLen));
        outBuf.push_back('\t');
        outBuf.push_back(static_cast<char>(rs.strand));
        outBuf.push_back('\t');
        appendU64Vec(outBuf, sm.srcLength);
        outBuf.push_back('\t');
        appendBytesVec(outBuf, seqScratch.data() + static_cast<size_t>(r) * W, W);
        outBuf.push_back('\n');
    }
    outBuf.push_back('\n');
}

class OutputSink {
  public:
    std::string path;
    int fd = -1;
    bool isStdout = false;
    bool stdoutSeekable = false;
    uint64_t bytesWritten = 0;
    uint64_t fileCursor = 0;
    std::vector<char> *memVec = nullptr;

    explicit OutputSink(std::vector<char> *vec) : path(":mem:"), memVec(vec) {}

    OutputSink(const std::string &p, bool append) : path(p) {
        if (p == "stdout") {
            isStdout = true;
            fd = STDOUT_FILENO;
            off_t cur = ::lseek(STDOUT_FILENO, 0, SEEK_CUR);
            stdoutSeekable = (cur >= 0);
            if (stdoutSeekable) {
                fileCursor = static_cast<uint64_t>(cur);
            }
        } else {
            int flags = O_WRONLY | O_CREAT | (append ? O_APPEND : O_TRUNC);
            fd = ::open(p.c_str(), flags, 0664);
            if (fd < 0) {
                throw chal_exception("Error opening " + p + ": " + std::strerror(errno));
            }
            if (append) {
                struct stat st{};
                if (::fstat(fd, &st) == 0) {
                    fileCursor = static_cast<uint64_t>(st.st_size);
                }
            }
        }
    }

    ~OutputSink() {
        if (!isStdout && fd >= 0) {
            ::close(fd);
        }
    }

    bool shouldWriteHeaderPerHalRule() const {
        if (isStdout) {
            // Replicate std::cout.tellp() <= 0: true on non-seekable pipe, or at offset 0 on redirected file
            return !stdoutSeekable || (fileCursor == 0 && bytesWritten == 0);
        }
        return (fileCursor == 0 && bytesWritten == 0);
    }

    void writeBuffer(const char *data, size_t len) {
        if (memVec != nullptr) {
            if (len > 0) {
                memVec->insert(memVec->end(), data, data + len);
                bytesWritten += len;
                fileCursor += len;
            }
            return;
        }
        size_t done = 0;
        while (done < len) {
            ssize_t w = ::write(fd, data + done, len - done);
            if (w < 0) {
                if (errno == EINTR) {
                    continue;
                }
                throw chal_exception("Failed to write " + path + ": " + std::strerror(errno));
            }
            done += static_cast<size_t>(w);
        }
        bytesWritten += len;
        fileCursor += len;
    }

    void closeAndFinalize() {
        if (memVec != nullptr) {
            return;
        }
        if (!isStdout && fd >= 0) {
            int c = ::close(fd);
            fd = -1;
            if (c != 0) {
                throw chal_exception("Failed closing " + path + ": " + std::strerror(errno));
            }
            if (bytesWritten == 0 && fileCursor == 0) {
                std::remove(path.c_str());
            }
        }
    }
};

void convertSequenceFast(MafContext &ctx,
                         ExactMafBlockState &blockState,
                         OutputSink &sink,
                         const ChalSequence &refSeq,
                         hal_index_t startPosition,
                         hal_size_t length) {
    if (startPosition < 0 || startPosition >= static_cast<hal_index_t>(refSeq.length) ||
        static_cast<hal_size_t>(startPosition) + length > refSeq.length) {
        throw chal_exception("Invalid range specified for convertGenome");
    }
    if (length == 0) {
        length = refSeq.length - static_cast<hal_size_t>(startPosition);
    }
    if (length == 0) {
        throw chal_exception("Cannot convert zero length sequence");
    }

    if (!ctx.opts.append && sink.shouldWriteHeaderPerHalRule()) {
        std::string hdr = "##maf version=1 scoring=N/A\n# hal " + ctx.aln.getNewickTree() + "\n\n";
        sink.writeBuffer(hdr.data(), hdr.size());
    }

    const hal_index_t globalFirst = refSeq.startPos + startPosition;
    const uint32_t refSortKey =
        ctx.genomeSeqToSortKey[static_cast<size_t>(ctx.refGenomeIdx)][static_cast<size_t>(refSeq.seqIdxInGenome)];

    // ------------------------------------------------------------------------
    // Phase 1: Parallel Interval-Run Extraction across OpenMP threads
    // ------------------------------------------------------------------------
    const hal_size_t minBasesPerThread = 65536;
    int nThreads = std::max(1, std::min(ctx.opts.numThreads,
                                        static_cast<int>((length + minBasesPerThread - 1) / minBasesPerThread)));

    std::vector<std::vector<IntervalRun>> threadRuns(static_cast<size_t>(nThreads));
    std::vector<std::vector<RunHit>> threadHits(static_cast<size_t>(nThreads));

#pragma omp parallel num_threads(nThreads) if (nThreads > 1)
    {
        int tid = omp_get_thread_num();
        int nt = omp_get_num_threads();
        hal_index_t chunkStart = globalFirst + static_cast<hal_index_t>((length * static_cast<hal_size_t>(tid)) /
                                                                        static_cast<hal_size_t>(nt));
        hal_index_t chunkEnd = globalFirst + static_cast<hal_index_t>((length * static_cast<hal_size_t>(tid + 1)) /
                                                                      static_cast<hal_size_t>(nt));

        auto &myRuns = threadRuns[static_cast<size_t>(tid)];
        auto &myHits = threadHits[static_cast<size_t>(tid)];
        IntervalRunExtractor extractor(ctx);

        hal_index_t pos = chunkStart;
        while (pos < chunkEnd) {
            uint32_t rLen = extractor.extractAt(ctx.refGenomeIdx, pos, chunkEnd - pos);
            uint32_t hBeg = static_cast<uint32_t>(myHits.size());
            myHits.insert(myHits.end(), extractor.tempHits.begin(), extractor.tempHits.end());
            myRuns.push_back({pos - refSeq.startPos, rLen, hBeg, static_cast<uint32_t>(extractor.tempHits.size())});
            pos += static_cast<hal_index_t>(rLen);
        }
    }

    // Flatten threadRuns and threadHits
    size_t totalRuns = 0;
    size_t totalHits = 0;
    for (int t = 0; t < nThreads; ++t) {
        totalRuns += threadRuns[static_cast<size_t>(t)].size();
        totalHits += threadHits[static_cast<size_t>(t)].size();
    }
    std::vector<IntervalRun> runs;
    std::vector<RunHit> allHits;
    runs.reserve(totalRuns);
    allHits.reserve(totalHits);

    for (int t = 0; t < nThreads; ++t) {
        uint32_t baseHitOff = static_cast<uint32_t>(allHits.size());
        const auto &th = threadHits[static_cast<size_t>(t)];
        allHits.insert(allHits.end(), th.begin(), th.end());
        for (IntervalRun r : threadRuns[static_cast<size_t>(t)]) {
            r.hitBegin += baseHitOff;
            runs.push_back(r);
        }
        std::vector<RunHit>().swap(threadHits[static_cast<size_t>(t)]);
        std::vector<IntervalRun>().swap(threadRuns[static_cast<size_t>(t)]);
    }

    // ------------------------------------------------------------------------
    // Phase 2: Exact Sequential MafBlock State Machine (pure integer metadata)
    // ------------------------------------------------------------------------
    std::vector<BlockSlice> allSlices;
    std::vector<BlockRowSpec> allRows;
    std::vector<MafBlockSpec> allBlocks;
    allSlices.reserve(totalRuns + 16);
    allBlocks.reserve(totalRuns / 2 + 16);
    allRows.reserve((totalRuns / 2 + 16) * ctx.aln.genomes.size());

    const size_t totalSeqKeys = ctx.seqMetaByKey.size();
    std::vector<uint8_t> colMapPresent(totalSeqKeys, 0);
    std::vector<uint32_t> presentKeysSorted;
    presentKeysSorted.reserve(64);

    auto markRunInColMap = [&](const RunHit *hits, size_t nHits) {
        bool addedNew = false;
        for (size_t i = 0; i < nHits; ++i) {
            uint32_t k = hits[i].seqSortKey;
            if (!colMapPresent[k]) {
                colMapPresent[k] = 1;
                presentKeysSorted.push_back(k);
                addedNew = true;
            }
        }
        if (addedNew && presentKeysSorted.size() > 1) {
            std::sort(presentKeysSorted.begin(), presentKeysSorted.end());
        }
    };

    auto defragmentColMap = [&](const RunHit *curHits, size_t nCurHits) {
        // Erase keys from _colMap whose DNASet in the CURRENT column is empty
        size_t hIdx = 0;
        size_t outIdx = 0;
        for (uint32_t k : presentKeysSorted) {
            while (hIdx < nCurHits && curHits[hIdx].seqSortKey < k) {
                ++hIdx;
            }
            if (hIdx < nCurHits && curHits[hIdx].seqSortKey == k) {
                presentKeysSorted[outIdx++] = k;
            } else {
                colMapPresent[k] = 0;
            }
        }
        presentKeysSorted.resize(outIdx);
    };

    bool hasOpenBlock = false;
    uint32_t curSliceBegin = 0;
    uint32_t curBlockCols = 0;
    size_t numBlocks = 0;

    for (uint32_t rIdx = 0; rIdx < runs.size(); ++rIdx) {
        const IntervalRun &run = runs[rIdx];
        const RunHit *hits = allHits.data() + run.hitBegin;
        const size_t nHits = run.hitCount;
        markRunInColMap(hits, nHits);

        uint32_t off = 0;
        while (off < run.runLen) {
            uint32_t rem = run.runLen - off;
            if (!hasOpenBlock) {
                blockState.initBlock(hits, nHits, off, refSortKey,
                                     run.refSeqPos + static_cast<hal_index_t>(off),
                                     colMapPresent, presentKeysSorted);
                curSliceBegin = static_cast<uint32_t>(allSlices.size());
                curBlockCols = 0;
                hasOpenBlock = true;
            }

            uint32_t take = blockState.maxAppendableCols(hits, nHits, off, rem);
            if (take == 0) {
                // Flush current block, run periodic defragment(), and init new block at `off`
                if (numBlocks++ % 1000 == 0) {
                    defragmentColMap(hits, nHits);
                }
                uint32_t sliceCnt = static_cast<uint32_t>(allSlices.size()) - curSliceBegin;
                blockState.emitBlockSpec(curSliceBegin, sliceCnt, curBlockCols, allRows, allBlocks);

                blockState.initBlock(hits, nHits, off, refSortKey,
                                     run.refSeqPos + static_cast<hal_index_t>(off),
                                     colMapPresent, presentKeysSorted);
                curSliceBegin = static_cast<uint32_t>(allSlices.size());
                curBlockCols = 0;
                take = blockState.maxAppendableCols(hits, nHits, off, rem);
                assert(take >= 1);
            }

            blockState.appendRunSlice(hits, nHits, off, take);
            allSlices.push_back({rIdx, off, take});
            curBlockCols += take;
            off += take;
        }
    }

    if (hasOpenBlock && curBlockCols > 0) {
        uint32_t sliceCnt = static_cast<uint32_t>(allSlices.size()) - curSliceBegin;
        blockState.emitBlockSpec(curSliceBegin, sliceCnt, curBlockCols, allRows, allBlocks);
    }

    // ------------------------------------------------------------------------
    // Phase 3: Parallel MAF Block Formatting & Buffered Write
    // ------------------------------------------------------------------------
    const size_t nBlocks = allBlocks.size();
    if (nBlocks == 0) {
        return;
    }

    if (ctx.streamingShards) {
        std::vector<int32_t> needDnaGenomes;
        std::vector<uint8_t> seenGen(ctx.aln.genomes.size(), 0);
        for (const BlockRowSpec &rs : allRows) {
            int32_t gIdx = ctx.seqMetaByKey[rs.seqSortKey].genomeIdx;
            if (gIdx >= 0 && !seenGen[static_cast<size_t>(gIdx)]) {
                seenGen[static_cast<size_t>(gIdx)] = 1;
                if (ctx.dnaState[static_cast<size_t>(gIdx)].load(std::memory_order_acquire) != 2) {
                    needDnaGenomes.push_back(gIdx);
                }
            }
        }
        if (!needDnaGenomes.empty()) {
            int loadT = std::max(1, std::min(ctx.opts.numThreads, static_cast<int>(needDnaGenomes.size())));
            int innerT = std::max(1, ctx.opts.numThreads / loadT);
#pragma omp parallel for num_threads(loadT) schedule(dynamic, 1) if (loadT > 1)
            for (size_t k = 0; k < needDnaGenomes.size(); ++k) {
                ctx.ensureGenomeDna(needDnaGenomes[k], innerT);
            }
        }
    }

    int fmtThreads = std::max(1, std::min(ctx.opts.numThreads, static_cast<int>((nBlocks + 63) / 64)));
    // Process in batches of up to 32,768 blocks to bound peak output buffer RAM (~64-256 MiB)
    const size_t batchBlocks = 32768;
    std::vector<std::vector<char>> threadOutBufs(static_cast<size_t>(fmtThreads));

    for (size_t bBase = 0; bBase < nBlocks; bBase += batchBlocks) {
        size_t bCount = std::min(batchBlocks, nBlocks - bBase);
        int activeT = std::max(1, std::min(fmtThreads, static_cast<int>(bCount)));

#pragma omp parallel num_threads(activeT) if (activeT > 1)
        {
            int tid = omp_get_thread_num();
            int nt = omp_get_num_threads();
            size_t subStart = bBase + (bCount * static_cast<size_t>(tid)) / static_cast<size_t>(nt);
            size_t subEnd = bBase + (bCount * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nt);

            std::vector<char> &outBuf = threadOutBufs[static_cast<size_t>(tid)];
            outBuf.clear();
            std::vector<char> scratch;

            for (size_t bi = subStart; bi < subEnd; ++bi) {
                const MafBlockSpec &blk = allBlocks[bi];
                formatSingleBlock(ctx, blk, allRows.data() + blk.rowBegin,
                                  allSlices.data(), runs.data(), allHits.data(),
                                  scratch, outBuf);
            }
        }

        for (int t = 0; t < activeT; ++t) {
            const auto &buf = threadOutBufs[static_cast<size_t>(t)];
            if (!buf.empty()) {
                sink.writeBuffer(buf.data(), buf.size());
            }
        }
    }
}

// ============================================================================
// Exact General ColumnIterator Fallback (--unique, --maxRefGap > 0, --global, --printTree)
// ============================================================================
class GenomeBitset {
  public:
    void ensureSize(hal_size_t nBits) {
        size_t words = (nBits + 63) >> 6;
        if (_words.size() < words) {
            _words.resize(words, 0);
        }
    }

    inline bool test(hal_index_t idx) const {
        size_t u = static_cast<size_t>(idx);
        size_t w = u >> 6;
        if (w >= _words.size()) {
            return false;
        }
        return ((_words[w] >> (u & 63)) & 1ULL) != 0;
    }

    // Returns true if newly inserted, false if already present
    inline bool insert(hal_index_t idx) {
        size_t u = static_cast<size_t>(idx);
        size_t w = u >> 6;
        if (w >= _words.size()) {
            _words.resize(w + 1, 0);
        }
        uint64_t mask = 1ULL << (u & 63);
        if (_words[w] & mask) {
            return false;
        }
        _words[w] |= mask;
        return true;
    }

    void clear() {
        std::fill(_words.begin(), _words.end(), 0ULL);
    }

  private:
    std::vector<uint64_t> _words;
};

struct GeneralTreeNode {
    std::string label;
    int rowEntryIdx = -1;
    GeneralTreeNode *parent = nullptr;
    std::vector<std::unique_ptr<GeneralTreeNode>> children;
};

bool treeEquals(const GeneralTreeNode *a, const GeneralTreeNode *b) {
    if (a == nullptr || b == nullptr) {
        return a == b;
    }
    if (a->label != b->label || a->children.size() != b->children.size()) {
        return false;
    }
    for (size_t i = 0; i < a->children.size(); ++i) {
        if (!treeEquals(a->children[i].get(), b->children[i].get())) {
            return false;
        }
    }
    return true;
}

void prioritizeNode(GeneralTreeNode *node) {
    if (node == nullptr || node->parent == nullptr) {
        return;
    }
    GeneralTreeNode *p = node->parent;
    for (size_t i = 0; i < p->children.size(); ++i) {
        if (p->children[i].get() == node) {
            if (i != 0) {
                std::swap(p->children[0], p->children[i]);
            }
            break;
        }
    }
    prioritizeNode(p);
}

void formatGeneralNewickRec(const GeneralTreeNode *n, bool isRoot, std::string &out) {
    if (!n->children.empty()) {
        out.push_back('(');
        for (size_t i = 0; i < n->children.size(); ++i) {
            if (i > 0) {
                out.push_back(',');
            }
            formatGeneralNewickRec(n->children[i].get(), false, out);
        }
        out.push_back(')');
    }
    out.append(n->label);
    if (isRoot) {
        out.push_back(';');
    }
}

class GeneralColumnIterator {
  public:
    struct StackFrame {
        int32_t genomeIdx;
        hal_index_t seqIdx;
        hal_index_t firstIndex;
        hal_index_t index;
        hal_index_t lastIndex;
        hal_size_t cumulativeSize;
        bool reversed;
    };

    const MafContext &ctx;
    std::vector<GenomeBitset> visitCache;
    std::vector<StackFrame> stack;
    std::vector<StackFrame> deletionStack;
    std::vector<StackFrame> insertionStack;

    std::vector<RunHit> curHits;
    std::vector<uint8_t> colMapPresent;
    std::vector<uint32_t> presentKeysSorted;

    int32_t prevRefGenomeIdx = -1;
    hal_index_t prevRefSeqIdx = 0;
    hal_index_t prevRefSeqPos = 0;
    hal_index_t leftmostRefPos = 0;
    bool uniqueMode = false;
    bool breakFlag = false;

    GeneralColumnIterator(const MafContext &c, int32_t refGIdx, hal_index_t firstGenomePos, hal_index_t lastGenomePos,
                          bool uniqueOverride, std::vector<GenomeBitset> *sharedVisit = nullptr)
        : ctx(c), colMapPresent(c.seqMetaByKey.size(), 0), uniqueMode(uniqueOverride) {
        if (sharedVisit != nullptr) {
            visitCache = *sharedVisit;
        } else {
            visitCache.resize(c.aln.genomes.size());
        }
        const ChalSequence *seq = c.aln.genomes[static_cast<size_t>(refGIdx)].getSequenceBySite(firstGenomePos);
        assert(seq != nullptr);
        stack.push_back({refGIdx, seq->seqIdxInGenome, firstGenomePos, firstGenomePos, lastGenomePos, 0, false});
        toRight();
    }

    bool topInBounds() const {
        const StackFrame &f = stack.back();
        return f.index >= f.firstIndex && f.index <= f.lastIndex;
    }

    bool pastEnd() const {
        const StackFrame &f = stack.back();
        return f.reversed ? (f.index < f.firstIndex) : (f.index > f.lastIndex);
    }

    bool lastColumn() const {
        return stack.size() == 1 && pastEnd();
    }

    bool isCanonicalOnRef() const {
        return leftmostRefPos >= stack[0].firstIndex && leftmostRefPos <= stack[0].lastIndex;
    }

    void nextFreeIndex() {
        StackFrame &f = stack.back();
        if (uniqueMode || stack.size() > 1) {
            const GenomeBitset &bs = visitCache[static_cast<size_t>(f.genomeIdx)];
            if (f.reversed) {
                // Note: upstream ColumnIterator::nextFreeIndex always increments `++index` (lines 757-760)
                while (f.index <= f.lastIndex && bs.test(f.index)) {
                    ++f.index;
                }
            } else {
                while (f.index <= f.lastIndex && bs.test(f.index)) {
                    ++f.index;
                }
            }
        }
    }

    void defragment() {
        size_t hIdx = 0;
        size_t outIdx = 0;
        for (uint32_t k : presentKeysSorted) {
            while (hIdx < curHits.size() && curHits[hIdx].seqSortKey < k) {
                ++hIdx;
            }
            if (hIdx < curHits.size() && curHits[hIdx].seqSortKey == k) {
                presentKeysSorted[outIdx++] = k;
            } else {
                colMapPresent[k] = 0;
            }
        }
        presentKeysSorted.resize(outIdx);
    }

    void toRight() {
        const ChalGenome &rg0 = ctx.aln.genomes[static_cast<size_t>(stack[0].genomeIdx)];
        prevRefGenomeIdx = stack[0].genomeIdx;
        prevRefSeqIdx = stack[0].seqIdx;
        prevRefSeqPos = stack[0].index - rg0.sequences[static_cast<size_t>(stack[0].seqIdx)].startPos;

        if (stack.size() == 1 && !topInBounds()) {
            return;
        }

        do {
            nextFreeIndex();
            while (stack.size() > 1 && !topInBounds()) {
                stack.pop_back();
                nextFreeIndex();
            }
            if (stack.size() == 1 && !topInBounds()) {
                return;
            }

            deletionStack.clear();
            insertionStack.clear();
            recursiveUpdate();

            StackFrame &top = stack.back();
            if (top.reversed) {
                --top.index;
            } else {
                ++top.index;
            }

            if (stack.size() == 1) {
                const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(top.genomeIdx)];
                const ChalSequence &seq = g.sequences[static_cast<size_t>(top.seqIdx)];
                if (top.index >= 0 && top.index < static_cast<hal_index_t>(g.totalSequenceLength) &&
                    (top.index < seq.startPos || top.index >= seq.startPos + static_cast<hal_index_t>(seq.length))) {
                    const ChalSequence *nseq = g.getSequenceBySite(top.index);
                    if (nseq != nullptr) {
                        top.seqIdx = nseq->seqIdxInGenome;
                    }
                }
            }
        } while (breakFlag);

        for (int64_t i = static_cast<int64_t>(deletionStack.size()) - 1; i >= 0; --i) {
            stack.push_back(deletionStack[static_cast<size_t>(i)]);
        }
        deletionStack.clear();
        for (const auto &ins : insertionStack) {
            stack.push_back(ins);
        }
        insertionStack.clear();

        nextFreeIndex();
        while (stack.size() > 1 && !topInBounds()) {
            stack.pop_back();
            nextFreeIndex();
        }
    }

  private:
    bool colMapInsert(int32_t gIdx, hal_index_t dnaPos, bool rev) {
        bool updateCache = (gIdx == stack[0].genomeIdx);
        if (ctx.opts.maxRefGap == 0) {
            updateCache = updateCache && (stack.back().firstIndex < dnaPos);
        }
        for (size_t i = 1; i < stack.size() && !updateCache; ++i) {
            if (gIdx == stack[i].genomeIdx) {
                updateCache = true;
            }
        }
        if (!uniqueMode && ctx.opts.maxRefGap == 0) {
            updateCache = false;
        }

        bool found = false;
        GenomeBitset &bs = visitCache[static_cast<size_t>(gIdx)];
        if (updateCache) {
            found = !bs.insert(dnaPos);
        } else {
            found = bs.test(dnaPos);
        }

        if (!found && ctx.emitMask[static_cast<size_t>(gIdx)]) {
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            const ChalSequence *seq = g.getSequenceBySite(dnaPos);
            assert(seq != nullptr);
            uint32_t sk = ctx.genomeSeqToSortKey[static_cast<size_t>(gIdx)][static_cast<size_t>(seq->seqIdxInGenome)];
            curHits.push_back({sk, static_cast<uint8_t>(rev ? 1 : 0), dnaPos - seq->startPos});
            if (!colMapPresent[sk]) {
                colMapPresent[sk] = 1;
                presentKeysSorted.push_back(sk);
                if (presentKeysSorted.size() > 1) {
                    std::sort(presentKeysSorted.begin(), presentKeysSorted.end());
                }
            }
        }

        if (gIdx == stack[0].genomeIdx) {
            leftmostRefPos = std::min(leftmostRefPos, dnaPos);
        }
        return !found;
    }

    inline bool isCanonParalog(int32_t gIdx, hal_index_t tIdx) const {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) {
            return false;
        }
        ctx.ensureGenomeSegs(g.parentGenomeIdx);
        const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(g.parentGenomeIdx)];
        int32_t slot = pg.getChildSlot(gIdx);
        return slot >= 0 && pg.botChildIndex(pBotIdx, static_cast<uint32_t>(slot)) == tIdx;
    }

    // Atomic deletion check from left breakpoint (halColumnIterator.cpp:357-380 + halRearrangement.cpp:446-508)
    void handleDeletion(int32_t gIdx, hal_index_t tIdx, hal_index_t tPos, bool tRev) {
        if (ctx.opts.maxRefGap == 0) {
            return;
        }
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) {
            return;
        }
        hal_index_t tStart = g.topStart[static_cast<size_t>(tIdx)];
        hal_index_t tEnd = g.topStart[static_cast<size_t>(tIdx) + 1];
        // endOffset == 0 means we are at the last base of this topSegment in traversal direction
        bool atEndOfSeg = tRev ? (tPos == tStart) : (tPos == tEnd - 1);
        if (!atEndOfSeg) {
            return;
        }

        const ChalSequence *seq = g.getSequenceBySite(tStart);
        assert(seq != nullptr);
        hal_index_t seqFirstTop = seq->topSegStart;
        hal_index_t seqLastTop = seq->topSegStart + static_cast<hal_index_t>(seq->numTopSegs) - 1;
        bool isFirst = !tRev ? (tIdx == seqFirstTop) : (tIdx == seqLastTop);
        bool isLast = !tRev ? (tIdx == seqLastTop) : (tIdx == seqFirstTop);
        if (isFirst && isLast) {
            return;
        }

        int32_t pGIdx = g.parentGenomeIdx;
        ctx.ensureGenomeSegs(pGIdx);
        const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(pGIdx)];
        const ChalSequence *pSeq = pg.getSequenceBySite(pg.botStart[static_cast<size_t>(pBotIdx)]);
        assert(pSeq != nullptr);
        hal_index_t pSeqFirstBot = pSeq->botSegStart;
        hal_index_t pSeqLastBot = pSeq->botSegStart + static_cast<hal_index_t>(pSeq->numBotSegs) - 1;
        bool pRev = tRev ^ (g.topParentRev[static_cast<size_t>(tIdx)] != 0);

        hal_index_t candBotIdx = NULL_INDEX;
        if (isLast) {
            bool lpFirst = !pRev ? (pBotIdx == pSeqFirstBot) : (pBotIdx == pSeqLastBot);
            bool lpLast = !pRev ? (pBotIdx == pSeqLastBot) : (pBotIdx == pSeqFirstBot);
            if (!lpFirst) {
                candBotIdx = !pRev ? (pBotIdx - 1) : (pBotIdx + 1);
            } else if (!lpLast) {
                candBotIdx = !pRev ? (pBotIdx + 1) : (pBotIdx - 1);
            }
        } else {
            hal_index_t rightTopIdx = !tRev ? (tIdx + 1) : (tIdx - 1);
            hal_index_t rightParBotIdx = g.topParent[static_cast<size_t>(rightTopIdx)];
            if (rightParBotIdx != NULL_INDEX) {
                const ChalSequence *rpSeq = pg.getSequenceBySite(pg.botStart[static_cast<size_t>(rightParBotIdx)]);
                if (rpSeq == pSeq) {
                    hal_index_t loB = std::min(pBotIdx, rightParBotIdx);
                    hal_index_t hiB = std::max(pBotIdx, rightParBotIdx);
                    if (loB < pSeqLastBot && loB + 1 == hiB - 1) {
                        candBotIdx = loB + 1;
                    }
                }
            }
        }

        if (candBotIdx == NULL_INDEX) {
            return;
        }
        // Verify candidate parent bottom segment has no child in THIS child genome (GappedBottomSegmentIterator::hasChild(_childIndex))
        int32_t childSlotInParent = pg.getChildSlot(gIdx);
        if (childSlotInParent < 0 || pg.botChildIndex(candBotIdx, static_cast<uint32_t>(childSlotInParent)) != NULL_INDEX) {
            return;
        }
        hal_index_t delFirst = pg.botStart[static_cast<size_t>(candBotIdx)];
        hal_index_t delLast = pg.botStart[static_cast<size_t>(candBotIdx) + 1] - 1;
        hal_size_t delLen = static_cast<hal_size_t>(delLast - delFirst + 1);
        if (delLen + stack.back().cumulativeSize <= ctx.opts.maxRefGap) {
            hal_size_t cum = stack.back().cumulativeSize + delLen;
            deletionStack.push_back({pGIdx, pSeq->seqIdxInGenome, delFirst, pRev ? delLast : delFirst, delLast, cum, pRev});
        }
    }

    // Atomic insertion check from left breakpoint (halColumnIterator.cpp:382-401 + halRearrangement.cpp:368-441)
    void handleInsertion(int32_t gIdx, hal_index_t tIdx, hal_index_t tPos, bool tRev) {
        if (ctx.opts.maxRefGap == 0) {
            return;
        }
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        if (g.topParent[static_cast<size_t>(tIdx)] == NULL_INDEX || g.parentGenomeIdx < 0) {
            return;
        }
        hal_index_t tStart = g.topStart[static_cast<size_t>(tIdx)];
        hal_index_t tEnd = g.topStart[static_cast<size_t>(tIdx) + 1];
        bool atEndOfSeg = tRev ? (tPos == tStart) : (tPos == tEnd - 1);
        if (!atEndOfSeg) {
            return;
        }

        const ChalSequence *seq = g.getSequenceBySite(tStart);
        assert(seq != nullptr);
        hal_index_t seqFirstTop = seq->topSegStart;
        hal_index_t seqLastTop = seq->topSegStart + static_cast<hal_index_t>(seq->numTopSegs) - 1;
        bool isLast = !tRev ? (tIdx == seqLastTop) : (tIdx == seqFirstTop);
        if (isLast) {
            return;
        }

        hal_index_t curIns = !tRev ? (tIdx + 1) : (tIdx - 1);
        if (g.topParent[static_cast<size_t>(curIns)] != NULL_INDEX) {
            return;
        }
        hal_index_t endIns = curIns;
        while (true) {
            bool atEndSeq = !tRev ? (endIns == seqLastTop) : (endIns == seqFirstTop);
            if (atEndSeq) {
                break;
            }
            hal_index_t nxt = !tRev ? (endIns + 1) : (endIns - 1);
            if (g.topParent[static_cast<size_t>(nxt)] == NULL_INDEX) {
                endIns = nxt;
            } else {
                break;
            }
        }

        hal_index_t loIdx = std::min(curIns, endIns);
        hal_index_t hiIdx = std::max(curIns, endIns);
        bool firstInSeq = (loIdx == seqFirstTop);
        bool lastInSeq = (hiIdx == seqLastTop);
        if (firstInSeq && lastInSeq) {
            return;
        }

        bool validInsertion = false;
        if (firstInSeq || lastInSeq) {
            validInsertion = true;
        } else {
            hal_index_t leftN = loIdx - 1;
            hal_index_t rightN = hiIdx + 1;
            hal_index_t lp = g.topParent[static_cast<size_t>(leftN)];
            hal_index_t rp = g.topParent[static_cast<size_t>(rightN)];
            if (lp != NULL_INDEX && rp != NULL_INDEX) {
                ctx.ensureGenomeSegs(g.parentGenomeIdx);
                const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(g.parentGenomeIdx)];
                const ChalSequence *lps = pg.getSequenceBySite(pg.botStart[static_cast<size_t>(lp)]);
                const ChalSequence *rps = pg.getSequenceBySite(pg.botStart[static_cast<size_t>(rp)]);
                if (lps == rps) {
                    if (std::abs(lp - rp) == 1 ||
                        lp == lps->botSegStart || lp == lps->botSegStart + static_cast<hal_index_t>(lps->numBotSegs) - 1 ||
                        rp == rps->botSegStart || rp == rps->botSegStart + static_cast<hal_index_t>(rps->numBotSegs) - 1) {
                        validInsertion = true;
                    }
                }
            }
        }

        if (!validInsertion) {
            return;
        }

        hal_index_t insFirst = g.topStart[static_cast<size_t>(loIdx)];
        hal_index_t insLast = g.topStart[static_cast<size_t>(hiIdx) + 1] - 1;
        hal_size_t insLen = static_cast<hal_size_t>(insLast - insFirst + 1);
        if (insLen + stack.back().cumulativeSize <= ctx.opts.maxRefGap) {
            hal_size_t cum = stack.back().cumulativeSize + insLen;
            insertionStack.push_back({gIdx, seq->seqIdxInGenome, insFirst, tRev ? insLast : insFirst, insLast, cum, tRev});
        }
    }

    void recursiveUpdate() {
        curHits.clear();
        breakFlag = false;
        leftmostRefPos = stack[0].index;

        const StackFrame &top = stack.back();
        int32_t gIdx = top.genomeIdx;
        hal_index_t pos = top.index;
        bool rev = top.reversed;
        ctx.ensureGenomeSegs(gIdx);
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];

        if (g.numTopSegs > 0) {
            hal_index_t tIdx = g.findTopSegAtSite(pos);
            if (!colMapInsert(gIdx, pos, rev)) {
                breakFlag = true;
                return;
            }
            handleDeletion(gIdx, tIdx, pos, rev);
            updateParent(gIdx, tIdx, pos, rev);
            if (!ctx.opts.onlyOrthologs) {
                updateNextTopDup(gIdx, tIdx, pos, rev);
            }
            updateParseDown(gIdx, tIdx, pos, rev);
        } else {
            hal_index_t bIdx = g.findBotSegAtSite(pos);
            if (!colMapInsert(gIdx, pos, rev)) {
                breakFlag = true;
                return;
            }
            for (uint32_t c = 0; c < g.botNumChildren; ++c) {
                updateChild(gIdx, bIdx, pos, rev, c);
            }
        }

        if (!breakFlag && curHits.size() > 1) {
            std::stable_sort(curHits.begin(), curHits.end(), [](const RunHit &a, const RunHit &b) {
                return a.seqSortKey < b.seqSortKey;
            });
        }
    }

    void updateParent(int32_t gIdx, hal_index_t tIdx, hal_index_t tPos, bool tRev) {
        if (breakFlag) return;
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) return;
        int32_t pGIdx = g.parentGenomeIdx;
        if (!ctx.scopeMask[static_cast<size_t>(pGIdx)]) return;
        if (ctx.opts.noDupes && !isCanonParalog(gIdx, tIdx)) return;

        ctx.ensureGenomeSegs(pGIdx);
        const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(pGIdx)];
        hal_index_t startOff = tRev ? (g.topStart[static_cast<size_t>(tIdx) + 1] - 1 - tPos)
                                    : (tPos - g.topStart[static_cast<size_t>(tIdx)]);
        bool pRev = tRev ^ (g.topParentRev[static_cast<size_t>(tIdx)] != 0);
        hal_index_t pPos = pRev ? (pg.botStart[static_cast<size_t>(pBotIdx) + 1] - 1 - startOff)
                                : (pg.botStart[static_cast<size_t>(pBotIdx)] + startOff);

        if (!colMapInsert(pGIdx, pPos, pRev)) {
            breakFlag = true;
            return;
        }
        updateParseUp(pGIdx, pBotIdx, pPos, pRev);
        if (pg.botTopParse[static_cast<size_t>(pBotIdx)] != NULL_INDEX) {
            hal_index_t ptIdx = pg.botTopParse[static_cast<size_t>(pBotIdx)];
            while (pPos >= pg.topStart[static_cast<size_t>(ptIdx) + 1]) ++ptIdx;
            handleDeletion(pGIdx, ptIdx, pPos, pRev);
        }
        for (uint32_t c = 0; c < pg.botNumChildren; ++c) {
            if (pg.childGenomeIdxs[c] != gIdx) {
                updateChild(pGIdx, pBotIdx, pPos, pRev, c);
            }
        }
    }

    void updateChild(int32_t gIdx, hal_index_t bIdx, hal_index_t bPos, bool bRev, uint32_t cSlot) {
        if (breakFlag) return;
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        int32_t cGIdx = g.childGenomeIdxs[cSlot];
        if (!ctx.scopeMask[static_cast<size_t>(cGIdx)]) return;
        hal_index_t cTopIdx = g.botChildIndex(bIdx, cSlot);
        if (cTopIdx == NULL_INDEX) return;

        ctx.ensureGenomeSegs(cGIdx);
        const ChalGenome &cg = ctx.aln.genomes[static_cast<size_t>(cGIdx)];
        hal_index_t startOff = bRev ? (g.botStart[static_cast<size_t>(bIdx) + 1] - 1 - bPos)
                                    : (bPos - g.botStart[static_cast<size_t>(bIdx)]);
        bool cRev = bRev ^ g.botChildReversed(bIdx, cSlot);
        hal_index_t cPos = cRev ? (cg.topStart[static_cast<size_t>(cTopIdx) + 1] - 1 - startOff)
                                : (cg.topStart[static_cast<size_t>(cTopIdx)] + startOff);

        if (!colMapInsert(cGIdx, cPos, cRev)) {
            breakFlag = true;
            return;
        }
        handleInsertion(cGIdx, cTopIdx, cPos, cRev);
        updateNextTopDup(cGIdx, cTopIdx, cPos, cRev);
        updateParseDown(cGIdx, cTopIdx, cPos, cRev);
    }

    void updateNextTopDup(int32_t gIdx, hal_index_t firstTopIdx, hal_index_t firstPos, bool firstRev) {
        if (breakFlag || ctx.opts.noDupes) return;
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        if (g.parentGenomeIdx < 0 || !ctx.scopeMask[static_cast<size_t>(g.parentGenomeIdx)]) return;
        if (g.topNextParalogy[static_cast<size_t>(firstTopIdx)] == NULL_INDEX) return;

        hal_index_t curIdx = firstTopIdx;
        hal_index_t curPos = firstPos;
        bool curRev = firstRev;
        do {
            hal_index_t dupIdx = g.topNextParalogy[static_cast<size_t>(curIdx)];
            hal_index_t startOff = curRev ? (g.topStart[static_cast<size_t>(curIdx) + 1] - 1 - curPos)
                                          : (curPos - g.topStart[static_cast<size_t>(curIdx)]);
            bool curParRev = g.topParentRev[static_cast<size_t>(curIdx)] != 0;
            bool dupParRev = g.topParentRev[static_cast<size_t>(dupIdx)] != 0;
            bool dupRev = curRev ^ (curParRev != dupParRev);
            hal_index_t dupPos = dupRev ? (g.topStart[static_cast<size_t>(dupIdx) + 1] - 1 - startOff)
                                        : (g.topStart[static_cast<size_t>(dupIdx)] + startOff);

            if (!colMapInsert(gIdx, dupPos, dupRev)) {
                breakFlag = true;
                return;
            }
            handleInsertion(gIdx, dupIdx, dupPos, dupRev);
            updateParseDown(gIdx, dupIdx, dupPos, dupRev);

            curIdx = dupIdx;
            curPos = dupPos;
            curRev = dupRev;
        } while (!breakFlag && g.topNextParalogy[static_cast<size_t>(curIdx)] != NULL_INDEX &&
                 g.topNextParalogy[static_cast<size_t>(curIdx)] != firstTopIdx);
    }

    void updateParseUp(int32_t gIdx, hal_index_t bIdx, hal_index_t pos, bool rev) {
        if (breakFlag) return;
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t tIdx = g.botTopParse[static_cast<size_t>(bIdx)];
        if (tIdx == NULL_INDEX) return;
        while (pos >= g.topStart[static_cast<size_t>(tIdx) + 1]) ++tIdx;
        updateParent(gIdx, tIdx, pos, rev);
        if (!ctx.opts.onlyOrthologs) {
            updateNextTopDup(gIdx, tIdx, pos, rev);
        }
    }

    void updateParseDown(int32_t gIdx, hal_index_t tIdx, hal_index_t pos, bool rev) {
        if (breakFlag) return;
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t bIdx = g.topBottomParse[static_cast<size_t>(tIdx)];
        if (bIdx == NULL_INDEX) return;
        while (pos >= g.botStart[static_cast<size_t>(bIdx) + 1]) ++bIdx;
        for (uint32_t c = 0; c < g.botNumChildren; ++c) {
            updateChild(gIdx, bIdx, pos, rev, c);
        }
    }
};

struct GeneralMafBlock {
    struct RowEntry {
        uint32_t seqSortKey = 0;
        int16_t lastUsed = 0;
        char strand = '+';
        bool active = false;
        hal_index_t start = NULL_INDEX;
        hal_index_t length = 0;
        std::string seq;
        GeneralTreeNode *treeNode = nullptr;
    };

    const MafContext &ctx;
    std::vector<RowEntry> entries;
    size_t refIdx = 0;
    hal_index_t refFallbackPos = NULL_INDEX;
    std::unique_ptr<GeneralTreeNode> tree;

    explicit GeneralMafBlock(const MafContext &c) : ctx(c) {}

    void resetEntries() {
        size_t out = 0;
        for (size_t i = 0; i < entries.size(); ++i) {
            RowEntry &e = entries[i];
            if (!e.active) {
                if (e.lastUsed > 10) continue;
                ++e.lastUsed;
            } else {
                e.lastUsed = 0;
            }
            e.active = false;
            e.strand = '+';
            e.start = NULL_INDEX;
            e.length = 0;
            e.seq.clear();
            e.treeNode = nullptr;
            entries[out++] = std::move(e);
        }
        entries.resize(out);
    }

    hal_index_t hitMafPos(const RunHit &h) const {
        const SeqMeta &sm = ctx.seqMetaByKey[h.seqSortKey];
        return h.rev ? (static_cast<hal_index_t>(sm.srcLength) - 1 - h.seqRelPos) : h.seqRelPos;
    }

    std::unique_ptr<GeneralTreeNode> makeTreeNode(int32_t gIdx, hal_index_t gPos, bool modifyEntries) {
        auto ret = std::make_unique<GeneralTreeNode>();
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        const ChalSequence *seq = g.getSequenceBySite(gPos);
        assert(seq != nullptr);
        uint32_t sk = ctx.genomeSeqToSortKey[static_cast<size_t>(gIdx)][static_cast<size_t>(seq->seqIdxInGenome)];
        hal_index_t rel = gPos - seq->startPos;

        int foundIdx = -1;
        for (size_t i = 0; i < entries.size(); ++i) {
            if (entries[i].seqSortKey != sk) continue;
            hal_index_t curPos = entries[i].start + entries[i].length;
            if (entries[i].strand == '-') {
                curPos = static_cast<hal_index_t>(ctx.seqMetaByKey[sk].srcLength) - 1 - curPos;
            }
            if (!entries[i].active || curPos == rel) {
                foundIdx = static_cast<int>(i);
                break;
            }
        }
        if (foundIdx >= 0) {
            ret->rowEntryIdx = foundIdx;
            ret->label = ctx.seqMetaByKey[sk].displayName;
            if (modifyEntries) {
                entries[static_cast<size_t>(foundIdx)].treeNode = ret.get();
            }
        } else {
            ret->rowEntryIdx = -1;
            ret->label = g.name;
        }
        return ret;
    }

    void buildTreeR(int32_t gIdx, hal_index_t bIdx, hal_index_t bPos, bool bRev,
                    GeneralTreeNode *parentNode, bool modifyEntries) {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t startOff = bRev ? (g.botStart[static_cast<size_t>(bIdx) + 1] - 1 - bPos)
                                    : (bPos - g.botStart[static_cast<size_t>(bIdx)]);
        for (uint32_t c = 0; c < g.botNumChildren; ++c) {
            hal_index_t cTopIdx = g.botChildIndex(bIdx, c);
            if (cTopIdx == NULL_INDEX) continue;
            int32_t cGIdx = g.childGenomeIdxs[c];
            ctx.ensureGenomeSegs(cGIdx);
            const ChalGenome &cg = ctx.aln.genomes[static_cast<size_t>(cGIdx)];
            bool cRev = bRev ^ g.botChildReversed(bIdx, c);
            hal_index_t cPos = cRev ? (cg.topStart[static_cast<size_t>(cTopIdx) + 1] - 1 - startOff)
                                    : (cg.topStart[static_cast<size_t>(cTopIdx)] + startOff);

            auto canonNode = makeTreeNode(cGIdx, cPos, modifyEntries);
            canonNode->parent = parentNode;
            GeneralTreeNode *canonPtr = canonNode.get();
            parentNode->children.push_back(std::move(canonNode));

            if (cg.topBottomParse[static_cast<size_t>(cTopIdx)] != NULL_INDEX) {
                hal_index_t cbIdx = cg.topBottomParse[static_cast<size_t>(cTopIdx)];
                while (cPos >= cg.botStart[static_cast<size_t>(cbIdx) + 1]) ++cbIdx;
                buildTreeR(cGIdx, cbIdx, cPos, cRev, canonPtr, modifyEntries);
            }

            hal_index_t curIdx = cTopIdx;
            hal_index_t curPos = cPos;
            bool curRev = cRev;
            while (cg.topNextParalogy[static_cast<size_t>(curIdx)] != NULL_INDEX &&
                   cg.topNextParalogy[static_cast<size_t>(curIdx)] != cTopIdx) {
                hal_index_t dupIdx = cg.topNextParalogy[static_cast<size_t>(curIdx)];
                hal_index_t sOff = curRev ? (cg.topStart[static_cast<size_t>(curIdx) + 1] - 1 - curPos)
                                          : (curPos - cg.topStart[static_cast<size_t>(curIdx)]);
                bool dupRev = curRev ^ ((cg.topParentRev[static_cast<size_t>(curIdx)] != 0) !=
                                        (cg.topParentRev[static_cast<size_t>(dupIdx)] != 0));
                hal_index_t dupPos = dupRev ? (cg.topStart[static_cast<size_t>(dupIdx) + 1] - 1 - sOff)
                                            : (cg.topStart[static_cast<size_t>(dupIdx)] + sOff);

                auto pNode = makeTreeNode(cGIdx, dupPos, modifyEntries);
                pNode->parent = parentNode;
                GeneralTreeNode *pPtr = pNode.get();
                parentNode->children.push_back(std::move(pNode));

                if (cg.topBottomParse[static_cast<size_t>(dupIdx)] != NULL_INDEX) {
                    hal_index_t dbIdx = cg.topBottomParse[static_cast<size_t>(dupIdx)];
                    while (dupPos >= cg.botStart[static_cast<size_t>(dbIdx) + 1]) ++dbIdx;
                    buildTreeR(cGIdx, dbIdx, dupPos, dupRev, pPtr, modifyEntries);
                }
                curIdx = dupIdx;
                curPos = dupPos;
                curRev = dupRev;
            }
        }
    }

    std::unique_ptr<GeneralTreeNode> buildColumnTree(const GeneralColumnIterator &colIt, bool modifyEntries) {
        assert(!colIt.curHits.empty());
        const RunHit &firstHit = colIt.curHits[0];
        const SeqMeta &sm = ctx.seqMetaByKey[firstHit.seqSortKey];
        int32_t gIdx = sm.genomeIdx;
        hal_index_t gPos = sm.seqStartPos + firstHit.seqRelPos;

        int32_t curG = gIdx;
        hal_index_t curPos = gPos;
        bool curRev = false;
        hal_index_t rootBotIdx = NULL_INDEX;
        int32_t rootG = -1;

        ctx.ensureGenomeSegs(curG);
        const ChalGenome &g0 = ctx.aln.genomes[static_cast<size_t>(curG)];
        if (g0.numTopSegs == 0) {
            rootG = curG;
            rootBotIdx = g0.findBotSegAtSite(curPos);
        } else {
            hal_index_t tIdx = g0.findTopSegAtSite(curPos);
            if (g0.topParent[static_cast<size_t>(tIdx)] == NULL_INDEX && g0.numBotSegs == 0) {
                return makeTreeNode(curG, curPos, modifyEntries);
            }
            while (true) {
                ctx.ensureGenomeSegs(curG);
                const ChalGenome &cg = ctx.aln.genomes[static_cast<size_t>(curG)];
                hal_index_t ct = cg.findTopSegAtSite(curPos);
                hal_index_t pBot = cg.topParent[static_cast<size_t>(ct)];
                if (pBot == NULL_INDEX || cg.parentGenomeIdx < 0) {
                    rootG = curG;
                    rootBotIdx = cg.findBotSegAtSite(curPos);
                    break;
                }
                int32_t pG = cg.parentGenomeIdx;
                ctx.ensureGenomeSegs(pG);
                const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(pG)];
                hal_index_t sOff = curRev ? (cg.topStart[static_cast<size_t>(ct) + 1] - 1 - curPos)
                                          : (curPos - cg.topStart[static_cast<size_t>(ct)]);
                bool pRev = curRev ^ (cg.topParentRev[static_cast<size_t>(ct)] != 0);
                hal_index_t pPos = pRev ? (pg.botStart[static_cast<size_t>(pBot) + 1] - 1 - sOff)
                                        : (pg.botStart[static_cast<size_t>(pBot)] + sOff);
                curG = pG;
                curPos = pPos;
                curRev = pRev;
                if (pg.parentGenomeIdx < 0 || pg.botTopParse[static_cast<size_t>(pBot)] == NULL_INDEX) {
                    rootG = pG;
                    rootBotIdx = pBot;
                    break;
                }
            }
        }

        auto rootNode = makeTreeNode(rootG, curPos, modifyEntries);
        buildTreeR(rootG, rootBotIdx, curPos, curRev, rootNode.get(), modifyEntries);
        return rootNode;
    }

    void initBlock(const GeneralColumnIterator &colIt) {
        resetEntries();
        std::vector<RowEntry> newEntries;
        size_t eIdx = 0;
        size_t hIdx = 0;
        const auto &hits = colIt.curHits;

        for (uint32_t key : colIt.presentKeysSorted) {
            if (!colIt.colMapPresent[key]) continue;
            while (eIdx < entries.size() && entries[eIdx].seqSortKey < key) {
                newEntries.push_back(std::move(entries[eIdx++]));
            }
            size_t hStart = hIdx;
            while (hIdx < hits.size() && hits[hIdx].seqSortKey == key) ++hIdx;
            size_t cnt = hIdx - hStart;
            if (cnt == 0) {
                if (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                    while (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                        newEntries.push_back(std::move(entries[eIdx++]));
                    }
                } else {
                    RowEntry re;
                    re.seqSortKey = key;
                    newEntries.push_back(std::move(re));
                }
            } else {
                for (size_t m = 0; m < cnt; ++m) {
                    RowEntry re;
                    if (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                        re = std::move(entries[eIdx++]);
                    } else {
                        re.seqSortKey = key;
                    }
                    re.active = true;
                    re.strand = hits[hStart + m].rev ? '-' : '+';
                    re.start = hitMafPos(hits[hStart + m]);
                    re.length = 0;
                    re.seq.clear();
                    newEntries.push_back(std::move(re));
                }
                while (eIdx < entries.size() && entries[eIdx].seqSortKey == key) {
                    newEntries.push_back(std::move(entries[eIdx++]));
                }
            }
        }
        while (eIdx < entries.size()) {
            newEntries.push_back(std::move(entries[eIdx++]));
        }
        entries.swap(newEntries);

        uint32_t refKey =
            ctx.genomeSeqToSortKey[static_cast<size_t>(colIt.prevRefGenomeIdx)][static_cast<size_t>(colIt.prevRefSeqIdx)];
        refIdx = 0;
        refFallbackPos = NULL_INDEX;
        for (size_t i = 0; i < entries.size(); ++i) {
            if (entries[i].seqSortKey >= refKey) {
                if (entries[i].seqSortKey == refKey) {
                    refIdx = i;
                    refFallbackPos = colIt.prevRefSeqPos;
                }
                break;
            }
        }
        if (ctx.opts.printTree && !colIt.curHits.empty()) {
            tree = buildColumnTree(colIt, true);
        }
    }

    bool canAppendColumn(const GeneralColumnIterator &colIt) {
        size_t eIdx = 0;
        for (const RunHit &h : colIt.curHits) {
            while (eIdx < entries.size() && entries[eIdx].seqSortKey != h.seqSortKey) ++eIdx;
            if (eIdx == entries.size()) return false;
            const RowEntry &e = entries[eIdx];
            if (e.active) {
                char hs = h.rev ? '-' : '+';
                if (e.length >= ctx.effectiveMaxBlockLen || (e.length > 0 && e.strand != hs)) {
                    return false;
                }
                if (hitMafPos(h) - e.start != e.length) {
                    return false;
                }
            }
            ++eIdx;
        }
        if (ctx.opts.printTree && !colIt.curHits.empty()) {
            auto cand = buildColumnTree(colIt, false);
            return treeEquals(cand.get(), tree.get());
        }
        return true;
    }

    void appendColumn(const GeneralColumnIterator &colIt) {
        size_t eIdx = 0;
        for (const RunHit &h : colIt.curHits) {
            while (eIdx < entries.size() && entries[eIdx].seqSortKey != h.seqSortKey) {
                entries[eIdx].seq.push_back('-');
                ++eIdx;
            }
            assert(eIdx < entries.size());
            RowEntry &e = entries[eIdx];
            if (!e.active) {
                e.active = true;
                e.strand = h.rev ? '-' : '+';
                e.start = hitMafPos(h);
                e.length = 0;
            }
            ++e.length;
            const SeqMeta &hSm = ctx.seqMetaByKey[h.seqSortKey];
            char base;
            if (hSm.dnaAscii != nullptr) {
                base = hSm.dnaAscii[h.seqRelPos];
            } else {
                ctx.ensureGenomeDna(hSm.genomeIdx, 1);
                base = dnaUnpackBase(ctx.aln.genomes[static_cast<size_t>(hSm.genomeIdx)].dnaPacked.data(),
                                     hSm.seqStartPos + h.seqRelPos);
            }
            if (h.rev) {
                base = static_cast<char>(kRevCompAscii[static_cast<uint8_t>(base)]);
            }
            e.seq.push_back(base);
            ++eIdx;
        }
        for (; eIdx < entries.size(); ++eIdx) {
            entries[eIdx].seq.push_back('-');
        }
    }

    bool referenceIsAllGaps() const {
        if (refIdx >= entries.size()) return true;
        for (char c : entries[refIdx].seq) {
            if (c != '-') return false;
        }
        return true;
    }

    void formatEntry(const RowEntry &e, hal_index_t startOverride, std::vector<char> &out) const {
        const SeqMeta &sm = ctx.seqMetaByKey[e.seqSortKey];
        appendBytesVec(out, "s\t", 2);
        appendBytesVec(out, sm.displayName.data(), sm.displayName.size());
        out.push_back('\t');
        appendU64Vec(out, static_cast<uint64_t>(startOverride));
        out.push_back('\t');
        appendU64Vec(out, static_cast<uint64_t>(e.length));
        out.push_back('\t');
        out.push_back(e.strand);
        out.push_back('\t');
        appendU64Vec(out, sm.srcLength);
        out.push_back('\t');
        appendBytesVec(out, e.seq.data(), e.seq.size());
        out.push_back('\n');
    }

    void printTreeEntriesRec(const GeneralTreeNode *n, std::vector<char> &out) const {
        for (const auto &ch : n->children) {
            printTreeEntriesRec(ch.get(), out);
        }
        if (n->rowEntryIdx >= 0) {
            const RowEntry &e = entries[static_cast<size_t>(n->rowEntryIdx)];
            if (e.active) {
                formatEntry(e, e.start, out);
            }
        }
    }

    void writeToSink(OutputSink &sink) {
        std::vector<char> out;
        out.reserve(entries.size() * 128);
        if (ctx.opts.printTree && tree) {
            if (refIdx < entries.size() && entries[refIdx].treeNode != nullptr) {
                prioritizeNode(entries[refIdx].treeNode);
            }
            std::string nw;
            formatGeneralNewickRec(tree.get(), true, nw);
            std::string aLine = "a tree=\"" + nw + "\"\n";
            appendBytesVec(out, aLine.data(), aLine.size());
            printTreeEntriesRec(tree.get(), out);
        } else {
            appendBytesVec(out, "a\n", 2);
            if (refIdx < entries.size()) {
                const RowEntry &re = entries[refIdx];
                if (re.active) {
                    formatEntry(re, re.start, out);
                } else if (refFallbackPos != NULL_INDEX) {
                    formatEntry(re, refFallbackPos, out);
                }
            }
            for (size_t i = 0; i < entries.size(); ++i) {
                if (i != refIdx && entries[i].active) {
                    formatEntry(entries[i], entries[i].start, out);
                }
            }
        }
        out.push_back('\n');
        sink.writeBuffer(out.data(), out.size());
    }
};

void convertSequenceGeneral(MafContext &ctx,
                            GeneralMafBlock &mafBlock,
                            OutputSink &sink,
                            const ChalSequence &refSeq,
                            hal_index_t startPosition,
                            hal_size_t length) {
    if (startPosition < 0 || startPosition >= static_cast<hal_index_t>(refSeq.length) ||
        static_cast<hal_size_t>(startPosition) + length > refSeq.length) {
        throw chal_exception("Invalid range specified for convertGenome");
    }
    if (length == 0) {
        length = refSeq.length - static_cast<hal_size_t>(startPosition);
    }
    if (length == 0) {
        throw chal_exception("Cannot convert zero length sequence");
    }

    if (!ctx.opts.append && sink.shouldWriteHeaderPerHalRule()) {
        std::string hdr = "##maf version=1 scoring=N/A\n# hal " + ctx.aln.getNewickTree() + "\n\n";
        sink.writeBuffer(hdr.data(), hdr.size());
    }

    hal_index_t gFirst = refSeq.startPos + startPosition;
    hal_index_t gLast = gFirst + static_cast<hal_index_t>(length) - 1;
    GeneralColumnIterator colIt(ctx, ctx.refGenomeIdx, gFirst, gLast, ctx.opts.unique);

    hal_size_t appendCount = 0;
    if (!ctx.opts.unique || colIt.isCanonicalOnRef()) {
        mafBlock.initBlock(colIt);
        mafBlock.appendColumn(colIt);
        ++appendCount;
    }

    size_t numBlocks = 0;
    while (!colIt.lastColumn()) {
        colIt.toRight();
        if (!ctx.opts.unique || colIt.isCanonicalOnRef()) {
            if (appendCount == 0) {
                mafBlock.initBlock(colIt);
            }
            if (!mafBlock.canAppendColumn(colIt)) {
                if (numBlocks++ % 1000 == 0) {
                    colIt.defragment();
                }
                if (appendCount > 0 && (ctx.opts.keepEmptyRefBlocks || !mafBlock.referenceIsAllGaps())) {
                    mafBlock.writeToSink(sink);
                }
                mafBlock.initBlock(colIt);
            }
            mafBlock.appendColumn(colIt);
            ++appendCount;
        }
    }

    if (appendCount > 0 && (ctx.opts.keepEmptyRefBlocks || !mafBlock.referenceIsAllGaps())) {
        mafBlock.writeToSink(sink);
    }
}

void convertEntireAlignmentGlobal(MafContext &ctx, OutputSink &sink) {
    if (sink.shouldWriteHeaderPerHalRule()) {
        std::string hdr = "##maf version=1 scoring=N/A\n# hal " + ctx.aln.getNewickTree() + "\n\n";
        sink.writeBuffer(hdr.data(), hdr.size());
    }

    GeneralMafBlock mafBlock(ctx);
    std::vector<int32_t> leafGenomes = ctx.aln.getLeafGenomesBelow(ctx.aln.rootGenomeIdx);
    if (leafGenomes.empty() && ctx.aln.rootGenomeIdx >= 0) {
        leafGenomes.push_back(ctx.aln.rootGenomeIdx);
    }

    std::vector<GenomeBitset> sharedVisit(ctx.aln.genomes.size());
    hal_size_t appendCount = 0;
    size_t numBlocks = 0;

    for (int32_t gIdx : leafGenomes) {
        const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
        if (g.totalSequenceLength == 0) continue;

        GeneralColumnIterator colIt(ctx, gIdx, 0, static_cast<hal_index_t>(g.totalSequenceLength) - 1, true, &sharedVisit);
        if (colIt.lastColumn() && colIt.curHits.empty()) {
            sharedVisit = colIt.visitCache;
            continue;
        }
        for (;;) {
            if (appendCount == 0) {
                mafBlock.initBlock(colIt);
            }
            if (!mafBlock.canAppendColumn(colIt)) {
                if (numBlocks++ % 1000 == 0) {
                    colIt.defragment();
                }
                if (appendCount > 0) {
                    mafBlock.writeToSink(sink);
                }
                mafBlock.initBlock(colIt);
            }
            mafBlock.appendColumn(colIt);
            ++appendCount;
            if (colIt.lastColumn()) {
                break;
            }
            colIt.toRight();
        }
        sharedVisit = std::move(colIt.visitCache);
    }

    if (appendCount > 0) {
        mafBlock.writeToSink(sink);
    }
}

} // namespace

// ============================================================================
// Top-Level Entry: runChal2Maf
// ============================================================================
void runChal2Maf(ChalAlignment &aln, const ChalMafOptions &opts) {
    if (aln.genomes.empty()) {
        throw chal_exception("hal alignment is empty");
    }

    MafContext ctx(aln, opts);
    ctx.init();

    const ChalGenome &refGenome = aln.genomes[static_cast<size_t>(ctx.refGenomeIdx)];
    const ChalSequence *refSequence = nullptr;
    if (!opts.refSequenceName.empty()) {
        refSequence = refGenome.getSequence(opts.refSequenceName);
        if (refSequence == nullptr) {
            throw chal_exception("Reference sequence, " + opts.refSequenceName + ", not found in reference genome, " +
                                 refGenome.name);
        }
    }

    OutputSink sink(opts.mafPath, opts.append);
    const bool useFastIntervalPath = !opts.unique && (opts.maxRefGap == 0) && !opts.global && !opts.printTree;

    ExactMafBlockState fastState(ctx);
    GeneralMafBlock generalBlock(ctx);

    auto exportRange = [&](const ChalSequence &seq, hal_index_t s, hal_size_t l) {
        if (useFastIntervalPath) {
            convertSequenceFast(ctx, fastState, sink, seq, s, l);
        } else {
            convertSequenceGeneral(ctx, generalBlock, sink, seq, s, l);
        }
        ctx.evictStreamingCachesIfNeeded();
    };

    if (!opts.refTargetsPath.empty()) {
        std::ifstream bedFile;
        if (opts.refTargetsPath != "stdin") {
            bedFile.open(opts.refTargetsPath);
            if (!bedFile) {
                throw chal_exception("Error opening " + opts.refTargetsPath);
            }
        }
        std::istream &bedIn = (opts.refTargetsPath == "stdin") ? std::cin : bedFile;
        std::string line;
        size_t lineNo = 0;
        while (std::getline(bedIn, line)) {
            ++lineNo;
            size_t first = line.find_first_not_of(" \t\r\n");
            if (first == std::string::npos || line[first] == '#') continue;
            if (line.compare(first, 5, "track") == 0 || line.compare(first, 7, "browser") == 0) continue;

            std::istringstream iss(line);
            std::vector<std::string> cols;
            std::string tok;
            while (iss >> tok) cols.push_back(tok);
            if (cols.size() < 3) continue;

            const ChalSequence *bSeq = refGenome.getSequence(cols[0]);
            if (bSeq == nullptr) {
                std::cerr << "Line " << lineNo << ": BED sequence " << cols[0] << " not found in genome "
                          << refGenome.name << '\n';
                continue;
            }
            hal_index_t bStart = std::stoll(cols[1]);
            hal_index_t bEnd = std::stoll(cols[2]);
            if (cols.size() <= 9) {
                if (bEnd <= bStart || bEnd > static_cast<hal_index_t>(bSeq->length)) {
                    std::cerr << "Line " << lineNo << ": BED coordinates invalid\n";
                } else {
                    exportRange(*bSeq, bStart, static_cast<hal_size_t>(bEnd - bStart));
                }
            } else if (cols.size() >= 12) {
                std::vector<std::string> bSizes = splitChar(cols[10], ',');
                std::vector<std::string> bStarts = splitChar(cols[11], ',');
                size_t nb = std::min(bSizes.size(), bStarts.size());
                for (size_t i = 0; i < nb; ++i) {
                    if (bSizes[i].empty() || bStarts[i].empty()) continue;
                    hal_index_t subLen = std::stoll(bSizes[i]);
                    hal_index_t subOff = std::stoll(bStarts[i]);
                    if (subLen <= 0 || bStart + subOff + subLen > static_cast<hal_index_t>(bSeq->length)) {
                        std::cerr << "Line " << lineNo << ", block " << i << ": BED coordinates invalid\n";
                    } else {
                        exportRange(*bSeq, bStart + subOff, static_cast<hal_size_t>(subLen));
                    }
                }
            }
        }
    } else if (opts.global) {
        convertEntireAlignmentGlobal(ctx, sink);
    } else if (refSequence != nullptr) {
        exportRange(*refSequence, opts.start, opts.length);
    } else {
        for (const ChalSequence &seq : refGenome.sequences) {
            exportRange(seq, opts.start, opts.length);
        }
    }

    sink.closeAndFinalize();
}

struct ChalMafBatchExporter::Impl {
    ChalMafOptions opts;
    MafContext ctx;
    Impl(ChalAlignment &aln, const ChalMafOptions &baseOpts, int initThreads)
        : opts(baseOpts), ctx(aln, opts) {
        opts.numThreads = std::max(1, initThreads);
        ctx.init();
        opts.numThreads = 1;
        opts.append = false;
    }
};

ChalMafBatchExporter::ChalMafBatchExporter(ChalAlignment &aln, const ChalMafOptions &baseOpts, int initThreads) {
    impl_ = new Impl(aln, baseOpts, initThreads);
}

ChalMafBatchExporter::~ChalMafBatchExporter() {
    delete impl_;
}

void ChalMafBatchExporter::exportChunkToBuffer(const std::string &refSeqName,
                                               hal_index_t start,
                                               hal_size_t length,
                                               int innerThreads,
                                               std::vector<char> &outBuf) const {
    (void)innerThreads;
    outBuf.clear();
    const ChalGenome &refGenome = impl_->ctx.aln.genomes[static_cast<size_t>(impl_->ctx.refGenomeIdx)];
    const ChalSequence *seq = refGenome.getSequence(refSeqName);
    if (!seq) {
        throw chal_exception("Reference sequence not found: " + refSeqName);
    }
    OutputSink sink(&outBuf);
    if (!impl_->opts.unique && (impl_->opts.maxRefGap == 0) && !impl_->opts.global && !impl_->opts.printTree) {
        ExactMafBlockState fastState(impl_->ctx);
        convertSequenceFast(impl_->ctx, fastState, sink, *seq, start, length);
    } else {
        GeneralMafBlock generalBlock(impl_->ctx);
        convertSequenceGeneral(impl_->ctx, generalBlock, sink, *seq, start, length);
    }
}

bool ChalMafBatchExporter::isStreamingMode() const {
    return impl_->ctx.streamingShards;
}

void ChalMafBatchExporter::evictStreamingCachesIfNeeded() const {
    impl_->ctx.evictStreamingCachesIfNeeded();
}

} // namespace chal
