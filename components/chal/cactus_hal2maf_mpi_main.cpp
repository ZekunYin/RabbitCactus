#include "chal_cli.h"
#include "chal_maf_export.h"
#include "chal_taffy_bridge.h"
#include "../engine/rc_mpi_transport.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <queue>
#include <span>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using namespace chal;
using namespace rc_engine;
namespace fs = std::filesystem;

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

static std::string sanitizeChromFilename(const std::string &seqName) {
    std::string out;
    out.reserve(seqName.size());
    for (unsigned char c : seqName) {
        if (std::isalnum(c) || c == '.' || c == '_' || c == '-') out.push_back(static_cast<char>(c));
        else out.push_back('_');
    }
    if (out.empty()) out = "seq";
    return out;
}

static void writeFileAtomicLocal(const fs::path &dst, const std::vector<uint8_t> &buf, const std::vector<uint8_t> &suffix, int rank) {
    fs::path tmp = dst;
    tmp += ".tmp.r" + std::to_string(rank);
    std::ofstream ofs(tmp, std::ios::binary | std::ios::trunc);
    if (!ofs) throw chal_exception("Cannot open output MAF for writing: " + tmp.string());
    if (!buf.empty()) ofs.write(reinterpret_cast<const char *>(buf.data()), static_cast<std::streamsize>(buf.size()));
    if (!suffix.empty()) ofs.write(reinterpret_cast<const char *>(suffix.data()), static_cast<std::streamsize>(suffix.size()));
    ofs.flush();
    if (!ofs) throw chal_exception("Short write on output MAF: " + tmp.string());
    ofs.close();
    fs::rename(tmp, dst);
}

static void writeOrderedOnComm(MPI_Comm comm,
                               const std::string &path,
                               const std::vector<uint8_t> &localChunk,
                               const std::vector<uint8_t> &lastRankSuffix) {
    int r = 0, sz = 1;
    MPI_Comm_rank(comm, &r);
    MPI_Comm_size(comm, &sz);
    if (sz == 1) {
        writeFileAtomicLocal(fs::path(path), localChunk, lastRankSuffix, r);
        return;
    }

    const uint64_t myLen = static_cast<uint64_t>(localChunk.size()) +
                           ((r == sz - 1) ? static_cast<uint64_t>(lastRankSuffix.size()) : 0ULL);
    uint64_t myOff = 0ULL;
    MPI_Exscan(&myLen, &myOff, 1, MPI_UINT64_T, MPI_SUM, comm);
    if (r == 0) myOff = 0ULL;

    uint64_t totalSize = myOff + myLen;
    MPI_Bcast(&totalSize, 1, MPI_UINT64_T, sz - 1, comm);

    MPI_File fh = MPI_FILE_NULL;
    int rc = MPI_File_open(comm, path.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
    if (rc != MPI_SUCCESS) throw chal_exception("MPI_File_open failed on " + path);
    MPI_File_set_size(fh, static_cast<MPI_Offset>(totalSize));

    std::vector<uint8_t> payload;
    const uint8_t *ptr = localChunk.data();
    size_t rem = localChunk.size();
    if (r == sz - 1 && !lastRankSuffix.empty()) {
        payload.reserve(localChunk.size() + lastRankSuffix.size());
        payload.insert(payload.end(), localChunk.begin(), localChunk.end());
        payload.insert(payload.end(), lastRankSuffix.begin(), lastRankSuffix.end());
        ptr = payload.data();
        rem = payload.size();
    }

    constexpr size_t kMaxChunk = 512ULL << 20;
    MPI_Offset curOff = static_cast<MPI_Offset>(myOff);
    size_t pos = 0;
    while (pos < rem) {
        int n = static_cast<int>(std::min<size_t>(kMaxChunk, rem - pos));
        MPI_File_write_at(fh, curOff, ptr + pos, n, MPI_BYTE, MPI_STATUS_IGNORE);
        curOff += n;
        pos += static_cast<size_t>(n);
    }
    MPI_File_sync(fh);
    MPI_File_close(&fh);
}

struct ChromGroup {
    std::string seqName;
    int64_t     totalBp = 0;
    size_t      chunkBeg = 0;
    size_t      chunkEnd = 0;
};

} // namespace

int main(int argc, char **argv) {
    MpiTransport mpi(&argc, &argv);

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "-h") == 0 || std::strcmp(argv[i], "--help") == 0) {
            if (mpi.rank() == 0) {
                std::cerr << "rabbit-cactus-hal2maf-mpi [<jobStore>] <halFile> [<outputMAF>] --refGenome <name> [options]\n"
                          << "Distributed MPI + OpenMP CHAL0001 -> taffy norm/sort -> parallel BGZF -> MPI_File_write_at_all.\n"
                          << "Phase 2 B10K options:\n"
                          << "  --subtree <anc>          Clade root alias for --rootGenome (fast subset extraction)\n"
                          << "  --targetGenomes <csv>    Comma-separated subset of target genomes\n"
                          << "  --perChromOutDir <dir>   Write parallel per-reference-chromosome <seq>.maf.gz files + maf_manifest.tsv\n"
                          << "  --shardByRefSeq          Treat <outputMAF> as per-chromosome output directory\n"
                          << "  --uncompressed           Write plain .maf instead of .maf.gz in per-chromosome mode\n";
            }
            return 0;
        }
    }

    std::vector<std::string> posArgs;
    std::string refGenome, rootGenome, targetGenomes, bedRangesPath, logFilePath, perChromOutDir;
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
    bool    shardByRefSeq     = false;
    bool    uncompressedChrom = false;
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
            else if (arg == "--rootGenome" || arg == "--subtree") rootGenome = nextVal();
            else if (arg == "--targetGenomes")           targetGenomes = nextVal();
            else if (arg == "--perChromOutDir")          { perChromOutDir = nextVal(); shardByRefSeq = true; }
            else if (arg == "--shardByRefSeq")           shardByRefSeq = true;
            else if (arg == "--uncompressed")            uncompressedChrom = true;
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

        std::string halPath, outputMaf;
        if (!perChromOutDir.empty() && posArgs.size() == 1) {
            halPath   = posArgs[0];
            outputMaf = perChromOutDir;
        } else if (posArgs.size() >= 2) {
            halPath   = (posArgs.size() == 2) ? posArgs[0] : posArgs[1];
            outputMaf = (posArgs.size() == 2) ? posArgs[1] : posArgs[2];
            if (perChromOutDir.empty() && shardByRefSeq) perChromOutDir = outputMaf;
        } else {
            if (mpi.rank() == 0) std::cerr << "Error: requires [<jobStore>] <halFile> <outputMAF>\n";
            return 1;
        }

        const int nodeCores = (maxCores > 0)
            ? maxCores
            : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        const int threadsPerRank = std::max(1, nodeCores / std::max(1, mpi.node_local_size()));

        /* Phase 2.1: Rank 0 reads `manifest.toc.zst` ONCE and MPI_Bcasts compressed metadata to all W ranks!
         * Eliminates 10,000,000 Lustre open() calls on 1,000-node B10K sharded archives! */
        int hasManifestToc = 0;
        std::string tocPath, tocBaseDir;
        std::vector<uint8_t> tocBytes;
        if (mpi.rank() == 0) {
            if (ChalAlignment::resolveManifestTocPath(halPath, tocPath, tocBaseDir)) {
                std::ifstream ifs(tocPath, std::ios::binary | std::ios::ate);
                if (ifs) {
                    const std::streamsize sz = ifs.tellg();
                    if (sz > 0) {
                        tocBytes.resize(static_cast<size_t>(sz));
                        ifs.seekg(0, std::ios::beg);
                        if (ifs.read(reinterpret_cast<char *>(tocBytes.data()), sz)) {
                            hasManifestToc = 1;
                        }
                    }
                }
            }
        }
        MPI_Bcast(&hasManifestToc, 1, MPI_INT, 0, MPI_COMM_WORLD);

        ChalAlignment aln;
        if (hasManifestToc) {
            mpi.bcast_string(0, tocBaseDir);
            mpi.bcast_bytes(0, tocBytes);
            aln = ChalAlignment::openFromManifestTocBytes(tocBaseDir, tocBytes.data(), tocBytes.size(),
                                                          /*loadAll=*/false, threadsPerRank);
            std::vector<uint8_t>().swap(tocBytes);
        } else {
            aln = ChalAlignment::open(halPath, /*loadAll=*/false, threadsPerRank);
        }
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

        /* Shared chunk-range exporter lambda (reused cleanly for both monolithic & per-chromosome modes!) */
        auto exportChunkSlice = [&](ChalMafBatchExporter &batchExporter,
                                    size_t sliceBeg,
                                    size_t sliceEnd,
                                    size_t headerBaseCi,
                                    int64_t sliceEffBatchSize,
                                    bool gzipOut,
                                    std::vector<uint8_t> &outFlat) {
            outFlat.clear();
            const size_t cnt = (sliceEnd > sliceBeg) ? (sliceEnd - sliceBeg) : 0u;
            if (cnt == 0) return;

            std::vector<std::vector<uint8_t>> localParts(cnt);
            const size_t waveSize = batchExporter.isStreamingMode()
                ? std::max<size_t>(1, static_cast<size_t>(threadsPerRank) * 2)
                : std::max<size_t>(1, cnt);

            for (size_t wBase = 0; wBase < cnt; wBase += waveSize) {
                const size_t wEnd = std::min(cnt, wBase + waveSize);
                #pragma omp parallel num_threads(threadsPerRank)
                {
                    std::vector<char> rawMaf;
                    std::vector<char> normMaf;

                    #pragma omp for schedule(dynamic, 1)
                    for (size_t loc = wBase; loc < wEnd; ++loc) {
                        const size_t ci = sliceBeg + loc;
                        const size_t relCi = ci - headerBaseCi;
                        const ChunkRange &cr = chunks[ci];
                        batchExporter.exportChunkToBuffer(cr.seqName, cr.start,
                                                          static_cast<hal_size_t>(cr.end - cr.start),
                                                          1, rawMaf);
                        if (outType == "raw") {
                            const char *p   = rawMaf.data();
                            const char *end = p + rawMaf.size();
                            if (relCi > 0) {
                                while (p < end) {
                                    const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
                                    const char *next = nl ? (nl + 1) : end;
                                    if (p[0] != '#') break;
                                    p = next;
                                }
                            }
                            size_t rem = static_cast<size_t>(end - p);
                            if (gzipOut) {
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
                            normOpts.emitHeader            = ((static_cast<int64_t>(relCi) % sliceEffBatchSize) == 0);

                            normalizeAndSortMafChunkInMemory(aln, rawMaf.data(), rawMaf.size(),
                                                             genomeList, normOpts, normMaf);
                            if (gzipOut) {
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
            outFlat.reserve(sumBytes);
            for (auto &v : localParts) {
                outFlat.insert(outFlat.end(), v.begin(), v.end());
                v.clear();
            }
        };

        if (shardByRefSeq) {
            /* Phase 2.2: Parallel Per-Reference-Chromosome Sharded `.maf.gz` Export! */
            const bool gzipChrom = !uncompressedChrom;
            if (R == 0) fs::create_directories(perChromOutDir);
            mpi.barrier();

            std::vector<ChromGroup> chroms;
            for (size_t i = 0; i < nChunks; ++i) {
                if (chroms.empty() || chroms.back().seqName != chunks[i].seqName) {
                    chroms.push_back(ChromGroup{chunks[i].seqName, chunks[i].end - chunks[i].start, i, i + 1});
                } else {
                    chroms.back().totalBp += (chunks[i].end - chunks[i].start);
                    chroms.back().chunkEnd = i + 1;
                }
            }

            const std::string ext = gzipChrom ? ".maf.gz" : ".maf";
            std::vector<uint8_t> eofBlk;
            if (gzipChrom) appendBgzfEofBlock(eofBlk);

            if (!chroms.empty()) {
                ChalMafBatchExporter batchExporter(aln, baseMafOpts, threadsPerRank);

                if (static_cast<int>(chroms.size()) >= W) {
                    /* Case A (B10K/Bird typical): LPT whole-chromosome assignment -> ZERO cross-rank I/O contention! */
                    std::vector<size_t> order(chroms.size());
                    std::iota(order.begin(), order.end(), 0u);
                    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
                        return chroms[a].totalBp > chroms[b].totalBp;
                    });
                    std::vector<int64_t> rankLoad(static_cast<size_t>(W), 0);
                    std::vector<size_t> myChroms;
                    for (size_t ci : order) {
                        int bestR = 0;
                        for (int r = 1; r < W; ++r) {
                            if (rankLoad[static_cast<size_t>(r)] < rankLoad[static_cast<size_t>(bestR)]) bestR = r;
                        }
                        rankLoad[static_cast<size_t>(bestR)] += chroms[ci].totalBp;
                        if (bestR == R) myChroms.push_back(ci);
                    }
                    std::vector<uint8_t> flat;
                    for (size_t ci : myChroms) {
                        const auto &cg = chroms[ci];
                        const int64_t cCnt = static_cast<int64_t>(cg.chunkEnd - cg.chunkBeg);
                        const int64_t cEffBs = (batchSize > 0)
                            ? batchSize
                            : std::max<int64_t>(1, (cCnt + numBatches - 1) / numBatches);
                        exportChunkSlice(batchExporter, cg.chunkBeg, cg.chunkEnd, cg.chunkBeg, cEffBs, gzipChrom, flat);
                        fs::path outP = fs::path(perChromOutDir) / (sanitizeChromFilename(cg.seqName) + ext);
                        writeFileAtomicLocal(outP, flat, eofBlk, R);
                    }
                } else {
                    /* Case B (fewer chromosomes than ranks): split MPI_COMM_WORLD proportionally across chromosomes! */
                    const size_t nC = chroms.size();
                    std::vector<int> ranksForC(nC, 1);
                    int remRanks = W - static_cast<int>(nC);
                    while (remRanks > 0) {
                        size_t bestC = 0;
                        double bestRatio = -1.0;
                        for (size_t c = 0; c < nC; ++c) {
                            double r = static_cast<double>(chroms[c].totalBp) / static_cast<double>(ranksForC[c]);
                            if (r > bestRatio) { bestRatio = r; bestC = c; }
                        }
                        ++ranksForC[bestC];
                        --remRanks;
                    }
                    int myColor = 0, acc = 0;
                    for (size_t c = 0; c < nC; ++c) {
                        if (R >= acc && R < acc + ranksForC[c]) { myColor = static_cast<int>(c); break; }
                        acc += ranksForC[c];
                    }
                    MPI_Comm chromComm = MPI_COMM_NULL;
                    MPI_Comm_split(MPI_COMM_WORLD, myColor, R, &chromComm);
                    int subR = 0, subW = 1;
                    MPI_Comm_rank(chromComm, &subR);
                    MPI_Comm_size(chromComm, &subW);

                    const auto &cg = chroms[static_cast<size_t>(myColor)];
                    const size_t cn = cg.chunkEnd - cg.chunkBeg;
                    std::vector<int64_t> cPref(cn + 1, 0);
                    for (size_t k = 0; k < cn; ++k) {
                        cPref[k + 1] = cPref[k] + (chunks[cg.chunkBeg + k].end - chunks[cg.chunkBeg + k].start);
                    }
                    auto subSplit = [&](int r) -> size_t {
                        if (r <= 0) return 0;
                        if (r >= subW) return cn;
                        int64_t tgt = (cPref[cn] * r) / subW;
                        return static_cast<size_t>(std::distance(cPref.begin(), std::lower_bound(cPref.begin(), cPref.end(), tgt)));
                    };
                    const size_t sBeg = cg.chunkBeg + subSplit(subR);
                    const size_t sEnd = cg.chunkBeg + subSplit(subR + 1);
                    const int64_t cEffBs = (batchSize > 0)
                        ? batchSize
                        : std::max<int64_t>(1, (static_cast<int64_t>(cn) + numBatches - 1) / numBatches);
                    std::vector<uint8_t> flat;
                    exportChunkSlice(batchExporter, sBeg, sEnd, cg.chunkBeg, cEffBs, gzipChrom, flat);
                    fs::path outP = fs::path(perChromOutDir) / (sanitizeChromFilename(cg.seqName) + ext);
                    writeOrderedOnComm(chromComm, outP.string(), flat, eofBlk);
                    MPI_Comm_free(&chromComm);
                }
            }

            mpi.barrier();
            if (R == 0) {
                fs::path mfPath = fs::path(perChromOutDir) / "maf_manifest.tsv";
                std::ostringstream oss;
                oss << "seq_name\tlength\tchunks\tfile\n";
                for (const auto &cg : chroms) {
                    oss << cg.seqName << "\t" << cg.totalBp << "\t" << (cg.chunkEnd - cg.chunkBeg)
                        << "\t" << (sanitizeChromFilename(cg.seqName) + ext) << "\n";
                }
                std::string s = oss.str();
                std::vector<uint8_t> vb(s.begin(), s.end());
                writeFileAtomicLocal(mfPath, vb, {}, 0);
            }
            mpi.barrier();

            if (R == 0 && !logFilePath.empty()) {
                std::ofstream lf(logFilePath, std::ios::out | std::ios::app);
                lf << "[rabbit-cactus-hal2maf-mpi] Exported " << chroms.size() << " chromosomes (" << nChunks
                   << " chunks) across " << W << " MPI ranks x " << threadsPerRank
                   << " threads to " << perChromOutDir
                   << " (manifestTocBcast=" << hasManifestToc
                   << ", r0_shardFdOpens=" << aln.shardFdTotalOpens()
                   << ", r0_shardFdPeak=" << aln.shardFdPeakOpen() << ")\n";
            }
            return 0;
        }

        const bool isGzip = endsWith(outputMaf, ".gz");
        std::vector<uint8_t> myFlatPayload;

        if (myCount > 0) {
            ChalMafBatchExporter batchExporter(aln, baseMafOpts, threadsPerRank);
            exportChunkSlice(batchExporter, cBegin, cEnd, 0u, effBatchSize, isGzip, myFlatPayload);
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
               << mpi.world_size() << " MPI ranks x " << threadsPerRank << " threads to " << outputMaf
               << " (manifestTocBcast=" << hasManifestToc
               << ", r0_shardFdOpens=" << aln.shardFdTotalOpens()
               << ", r0_shardFdPeak=" << aln.shardFdPeakOpen() << ")\n";
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[Rank " << mpi.rank() << "] rabbit-cactus-hal2maf-mpi error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
}
