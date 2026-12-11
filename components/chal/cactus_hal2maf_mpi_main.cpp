#include "chal_cli.h"
#include "chal_maf_export.h"
#include "chal_taffy_bridge.h"
#include "../engine/rc_mpi_transport.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <span>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace chal;
using namespace rc_engine;

namespace {

struct ChunkRange {
    std::string seqName;
    int64_t     start = 0;
    int64_t     end   = 0;
};

static void collectPreorderDfs(const ChalAlignment &aln, int32_t u, std::vector<std::string> &outNames) {
    if (u < 0 || static_cast<size_t>(u) >= aln.genomes.size()) return;
    const ChalGenome &g = aln.genomes[static_cast<size_t>(u)];
    outNames.push_back(g.name);
    for (int32_t c : g.childGenomeIdxs) {
        collectPreorderDfs(aln, c, outNames);
    }
}

static std::vector<std::string> computeGenomeSortList(const ChalAlignment &aln, const std::string &refGenome) {
    std::vector<std::string> preorder;
    collectPreorderDfs(aln, aln.rootGenomeIdx, preorder);
    int64_t refRank = 0;
    for (size_t i = 0; i < preorder.size(); ++i) {
        if (preorder[i] == refGenome) {
            refRank = static_cast<int64_t>(i);
            break;
        }
    }
    std::vector<size_t> idxs(preorder.size());
    std::iota(idxs.begin(), idxs.end(), 0u);
    std::stable_sort(idxs.begin(), idxs.end(), [&](size_t a, size_t b) {
        return std::llabs(static_cast<int64_t>(a) - refRank) <
               std::llabs(static_cast<int64_t>(b) - refRank);
    });
    std::vector<std::string> sorted;
    sorted.reserve(preorder.size());
    for (size_t idx : idxs) sorted.push_back(preorder[idx]);
    return sorted;
}

static std::vector<ChunkRange> splitIntoCactusChunks(const std::vector<ChunkRange> &rawIntervals, int64_t chunkSize) {
    std::vector<ChunkRange> chunks;
    if (chunkSize <= 0) chunkSize = 1000000;
    for (const auto &iv : rawIntervals) {
        const int64_t span = iv.end - iv.start;
        if (span <= 0) continue;
        int64_t numChunks = std::max<int64_t>(1, span / chunkSize);
        int64_t lastSize  = span - (numChunks - 1) * chunkSize;
        if (static_cast<double>(lastSize) > static_cast<double>(chunkSize) * 1.5 && numChunks > 0) {
            numChunks += 1;
            lastSize   = span - (numChunks - 1) * chunkSize;
        }
        for (int64_t i = 0; i < numChunks; ++i) {
            int64_t cSize  = (i < numChunks - 1) ? chunkSize : lastSize;
            int64_t cStart = iv.start + i * chunkSize;
            chunks.push_back({iv.seqName, cStart, cStart + cSize});
        }
    }
    return chunks;
}

static bool endsWith(const std::string &s, const std::string &suf) {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

} // namespace

int main(int argc, char **argv) {
    MpiTransport mpi(&argc, &argv);

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "-h") == 0 || std::strcmp(argv[i], "--help") == 0) {
            if (mpi.rank() == 0) {
                std::cerr << "rabbit-cactus-hal2maf-mpi [<jobStore>] <halFile> <outputMAF> --refGenome <name> [options]\n"
                          << "Distributed MPI + OpenMP CHAL0001 -> taffy norm/sort -> parallel BGZF -> MPI_File_write_at_all.\n";
            }
            return 0;
        }
    }

    std::vector<std::string> posArgs;
    std::string refGenome, rootGenome, targetGenomes, bedRangesPath, logFilePath;
    std::string outType       = "norm";
    std::vector<std::string> refSequences;
    std::vector<int64_t> starts, lengths;
    int64_t chunkSize         = 1000000;
    int64_t maxBlockMerge     = 200;
    int64_t maxGapLen         = 30;
    float   fracSharedRows    = 0.0f;
    bool    filterGapDupes    = false;
    bool    onlyOrthologs     = false;
    bool    noAncestors       = false;
    int64_t batchCount        = 0;
    int64_t batchSize         = 0;
    int     maxCores          = 0;

    try {
        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            auto nextVal = [&]() -> std::string {
                if (i + 1 >= argc) throw chal_exception("Missing value for option " + arg);
                return argv[++i];
            };

            if (arg == "--refGenome")                    refGenome = nextVal();
            else if (arg == "--rootGenome")              rootGenome = nextVal();
            else if (arg == "--targetGenomes")           targetGenomes = nextVal();
            else if (arg == "--refSequence") {
                while (i + 1 < argc && argv[i + 1][0] != '-') refSequences.push_back(argv[++i]);
            } else if (arg == "--start") {
                while (i + 1 < argc && argv[i + 1][0] != '-') starts.push_back(std::stoll(argv[++i]));
            } else if (arg == "--length") {
                while (i + 1 < argc && argv[i + 1][0] != '-') lengths.push_back(std::stoll(argv[++i]));
            } else if (arg == "--bedRanges")             bedRangesPath = nextVal();
            else if (arg == "--outType")                 outType = nextVal();
            else if (arg == "--chunkSize")               chunkSize = std::stoll(nextVal());
            else if (arg == "--maximumBlockLengthToMerge") maxBlockMerge = std::stoll(nextVal());
            else if (arg == "--maximumGapLength")        maxGapLen = std::stoll(nextVal());
            else if (arg == "--fractionSharedRows")      fracSharedRows = std::stof(nextVal());
            else if (arg == "--filterGapCausingDupes")   filterGapDupes = true;
            else if (arg == "--onlyOrthologs")           onlyOrthologs = true;
            else if (arg == "--noAncestors")             noAncestors = true;
            else if (arg == "--batchCount")              batchCount = std::stoll(nextVal());
            else if (arg == "--batchSize")               batchSize = std::stoll(nextVal());
            else if (arg == "--maxCores" || arg == "--threads") maxCores = std::stoi(nextVal());
            else if (arg == "--logFile")                 logFilePath = nextVal();
            else if (arg == "--validate" || arg == "--stats" || arg == "--index" || arg == "--coverage") {
            } else if (arg == "--binariesMode" || arg == "--batchSystem" || arg == "--maxMemory" ||
                       arg == "--workDir" || arg == "--coordinationDir" || arg == "--clean" ||
                       arg == "--realTimeLogging" || arg == "--batchCores" || arg == "--batchMemory" ||
                       arg == "--batchParallelHal2maf" || arg == "--batchParallelTaf" || arg == "--logLevel") {
                if (i + 1 < argc && argv[i + 1][0] != '-') ++i;
            } else if (!arg.empty() && arg[0] != '-') {
                posArgs.push_back(arg);
            } else if (posArgs.size() >= 3 && i + 1 < argc && argv[i + 1][0] != '-') {
                ++i;
            }
        }

        if (posArgs.size() < 2) {
            if (mpi.rank() == 0) std::cerr << "Error: requires [<jobStore>] <halFile> <outputMAF>\n";
            return 1;
        }
        const std::string &halPath   = (posArgs.size() == 2) ? posArgs[0] : posArgs[1];
        const std::string &outputMaf = (posArgs.size() == 2) ? posArgs[1] : posArgs[2];

        const int nodeCores = (maxCores > 0)
            ? maxCores
            : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        const int threadsPerRank = std::max(1, nodeCores / std::max(1, mpi.node_local_size()));

        /* Share raw .chal bytes once per physical node via MPI_Win_allocate_shared, or open directly!
         * Note: ChalAlignment::open already uses parallel ZSTD decompression into compact arrays (~4 MB on pilot2),
         * and each rank only needs threadsPerRank OpenMP threads! */
        ChalAlignment aln = ChalAlignment::open(halPath, /*loadAll=*/false, threadsPerRank);
        if (refGenome.empty()) {
            refGenome = aln.genomes[static_cast<size_t>(aln.rootGenomeIdx)].name;
        }
        const ChalGenome *refG = aln.openGenome(refGenome);
        if (!refG) throw chal_exception("Reference genome not found in .chal: " + refGenome);

        std::vector<ChunkRange> rawIntervals;
        if (!starts.empty()) {
            for (size_t k = 0; k < refSequences.size(); ++k) {
                rawIntervals.push_back({refSequences[k], starts[k], starts[k] + lengths[k]});
            }
        } else if (!bedRangesPath.empty()) {
            std::ifstream bedIn(bedRangesPath);
            if (!bedIn) throw chal_exception("Cannot open --bedRanges: " + bedRangesPath);
            std::string line;
            while (std::getline(bedIn, line)) {
                if (line.empty() || line[0] == '#') continue;
                std::istringstream iss(line);
                std::string sName;
                int64_t bStart = 0, bEnd = 0;
                if (iss >> sName >> bStart >> bEnd) rawIntervals.push_back({sName, bStart, bEnd});
            }
        } else if (!refSequences.empty()) {
            for (const auto &sName : refSequences) {
                const ChalSequence *sq = refG->getSequence(sName);
                if (!sq) throw chal_exception("Reference sequence not found: " + sName);
                if (sq->length > 0) rawIntervals.push_back({sName, 0, static_cast<int64_t>(sq->length)});
            }
        } else {
            for (const ChalSequence &sq : refG->sequences) {
                if (sq.length > 0) rawIntervals.push_back({sq.name, 0, static_cast<int64_t>(sq.length)});
            }
        }

        std::vector<ChunkRange> chunks = splitIntoCactusChunks(rawIntervals, chunkSize);
        std::vector<std::string> genomeList = computeGenomeSortList(aln, refGenome);

        int64_t numBatches = batchCount > 0 ? batchCount : 1;
        if (batchCount <= 0 && batchSize > 0) {
            numBatches = (static_cast<int64_t>(chunks.size()) + batchSize - 1) / batchSize;
        }
        const int64_t effBatchSize = batchSize > 0
            ? batchSize
            : std::max<int64_t>(1, (static_cast<int64_t>(chunks.size()) + numBatches - 1) / numBatches);

        /* Partition contiguous chunk range `[cBegin, cEnd)` balanced by reference bases across `world_size` ranks!
         * Because each rank owns a contiguous slice of `chunks[0..nChunks-1]` AND compresses each chunk
         * independently into BGZF blocks, `MPI_Exscan` + `MPI_File_write_at_all` produces a 100.000%
         * uncompressed SHA-256 rank-invariant `.maf.gz` file with ZERO cross-rank data shuffling! */
        const size_t nChunks = chunks.size();
        const int W = mpi.world_size();
        const int R = mpi.rank();

        std::vector<int64_t> prefixBp(nChunks + 1, 0);
        for (size_t i = 0; i < nChunks; ++i) {
            prefixBp[i + 1] = prefixBp[i] + (chunks[i].end - chunks[i].start);
        }
        const int64_t totalBp = prefixBp[nChunks];

        auto rankSplitIdx = [&](int r) -> size_t {
            if (r <= 0) return 0;
            if (r >= W) return nChunks;
            int64_t target = (totalBp * r) / W;
            auto it = std::lower_bound(prefixBp.begin(), prefixBp.end(), target);
            return static_cast<size_t>(std::distance(prefixBp.begin(), it));
        };
        const size_t cBegin = rankSplitIdx(R);
        const size_t cEnd   = rankSplitIdx(R + 1);
        const size_t myCount = (cEnd > cBegin) ? (cEnd - cBegin) : 0;

        ChalMafOptions baseMafOpts;
        baseMafOpts.halPath        = halPath;
        baseMafOpts.refGenomeName  = refGenome;
        baseMafOpts.rootGenomeName = rootGenome;
        baseMafOpts.targetGenomes  = targetGenomes;
        baseMafOpts.maxBlockLen    = 10000;
        baseMafOpts.onlyOrthologs  = onlyOrthologs;
        baseMafOpts.noAncestors    = noAncestors;
        baseMafOpts.numThreads     = threadsPerRank;

        const bool isGzip = endsWith(outputMaf, ".gz");
        std::vector<uint8_t> myFlatPayload;

        if (myCount > 0) {
            ChalMafBatchExporter batchExporter(aln, baseMafOpts, threadsPerRank);
            std::vector<std::vector<uint8_t>> localParts(myCount);

            const size_t waveSize = batchExporter.isStreamingMode()
                ? std::max<size_t>(1, static_cast<size_t>(threadsPerRank) * 2)
                : std::max<size_t>(1, myCount);

            for (size_t wBase = 0; wBase < myCount; wBase += waveSize) {
                const size_t wEnd = std::min(myCount, wBase + waveSize);
                #pragma omp parallel num_threads(threadsPerRank)
                {
                    std::vector<char> rawMaf;
                    std::vector<char> normMaf;

                    #pragma omp for schedule(dynamic, 1)
                    for (size_t loc = wBase; loc < wEnd; ++loc) {
                        const size_t ci = cBegin + loc;
                        const ChunkRange &cr = chunks[ci];
                        batchExporter.exportChunkToBuffer(cr.seqName, cr.start,
                                                          static_cast<hal_size_t>(cr.end - cr.start),
                                                          1, rawMaf);
                        if (outType == "raw") {
                            const char *p   = rawMaf.data();
                            const char *end = p + rawMaf.size();
                            if (ci > 0) {
                                while (p < end) {
                                    const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
                                    const char *next = nl ? (nl + 1) : end;
                                    if (p[0] != '#') break;
                                    p = next;
                                }
                            }
                            size_t rem = static_cast<size_t>(end - p);
                            if (isGzip) {
                                compressBgzfBlocks(p, rem, 6, localParts[loc]);
                            } else {
                                localParts[loc].assign(reinterpret_cast<const uint8_t *>(p),
                                                       reinterpret_cast<const uint8_t *>(end));
                            }
                        } else {
                            MafNormOptions normOpts;
                            normOpts.maxBlockLengthToMerge = maxBlockMerge;
                            normOpts.maxGapLength          = maxGapLen;
                            normOpts.fractionSharedRows    = fracSharedRows;
                            normOpts.filterGapCausingDupes = filterGapDupes;
                            normOpts.emitHeader            = ((static_cast<int64_t>(ci) % effBatchSize) == 0);

                            normalizeAndSortMafChunkInMemory(aln, rawMaf.data(), rawMaf.size(),
                                                             genomeList, normOpts, normMaf);
                            if (isGzip) {
                                compressBgzfBlocks(normMaf.data(), normMaf.size(), 6, localParts[loc]);
                            } else {
                                localParts[loc].assign(reinterpret_cast<const uint8_t *>(normMaf.data()),
                                                       reinterpret_cast<const uint8_t *>(normMaf.data() + normMaf.size()));
                            }
                        }
                    }
                }
                if (batchExporter.isStreamingMode()) {
                    batchExporter.evictStreamingCachesIfNeeded();
                }
            }

            size_t sumBytes = 0;
            for (const auto &v : localParts) sumBytes += v.size();
            myFlatPayload.reserve(sumBytes);
            for (auto &v : localParts) {
                myFlatPayload.insert(myFlatPayload.end(), v.begin(), v.end());
                v.clear();
            }
        }

        std::vector<uint8_t> eofBlk;
        if (isGzip) appendBgzfEofBlock(eofBlk);

        mpi.write_ordered_at_all(
            outputMaf,
            std::span<const uint8_t>(myFlatPayload.data(), myFlatPayload.size()),
            std::span<const uint8_t>{},
            std::span<const uint8_t>(eofBlk.data(), eofBlk.size()));

        if (mpi.rank() == 0 && !logFilePath.empty()) {
            std::ofstream lf(logFilePath, std::ios::out | std::ios::app);
            lf << "[rabbit-cactus-hal2maf-mpi] Exported " << nChunks << " chunks across "
               << mpi.world_size() << " MPI ranks x " << threadsPerRank << " threads to " << outputMaf << "\n";
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[Rank " << mpi.rank() << "] rabbit-cactus-hal2maf-mpi error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
}
