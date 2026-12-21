#include "chal_cli.h"
#include "chal_maf_export.h"
#include "chal_taffy_bridge.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

using namespace chal;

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

/* Exact replica of cactus_hal2maf.py lines 346-353:
 * Genomes sorted by abs(preorder_rank[g] - preorder_rank[refGenome]), stable on preorder rank! */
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
        int64_t da = std::llabs(static_cast<int64_t>(a) - refRank);
        int64_t db = std::llabs(static_cast<int64_t>(b) - refRank);
        return da < db;
    });
    std::vector<std::string> sorted;
    sorted.reserve(preorder.size());
    for (size_t idx : idxs) {
        sorted.push_back(preorder[idx]);
    }
    return sorted;
}

/* Exact replica of cactus_hal2maf.py lines 328-341 chunking formula */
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

static void writeAllFd(int fd, const void *buf, size_t len, const std::string &path) {
    const uint8_t *p = static_cast<const uint8_t *>(buf);
    size_t done = 0;
    while (done < len) {
        ssize_t w = ::write(fd, p + done, len - done);
        if (w < 0) {
            if (errno == EINTR) continue;
            throw chal_exception("Write failed on " + path + ": " + std::strerror(errno));
        }
        done += static_cast<size_t>(w);
    }
}

} // namespace

int main(int argc, char *argv[]) {
    if (argc == 2 && (std::strcmp(argv[1], "-h") == 0 || std::strcmp(argv[1], "--help") == 0)) {
        std::cerr << "rabbit-cactus-hal2maf <jobStore> <halFile> <outputMAF> --refGenome <name> [options]\n"
                  << "Single-process OpenMP CHAL0001 -> Interval-Run MAF -> taffy norm/sort -> parallel BGZF exporter.\n";
        return 0;
    }

    /* Parse positional args (<jobStore> <halFile> <outputMAF>) and all cactus-hal2maf flags */
    std::vector<std::string> posArgs;
    std::string refGenome;
    std::string rootGenome;
    std::string targetGenomes;
    std::vector<std::string> refSequences;
    std::vector<int64_t> starts;
    std::vector<int64_t> lengths;
    std::string bedRangesPath;
    std::string outType       = "norm";
    std::string logFilePath;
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

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto nextVal = [&]() -> std::string {
            if (i + 1 >= argc) throw chal_exception("Missing value for option " + arg);
            return argv[++i];
        };

        if (arg == "--refGenome") {
            refGenome = nextVal();
        } else if (arg == "--rootGenome" || arg == "--subtree") {
            rootGenome = nextVal();
        } else if (arg == "--targetGenomes") {
            targetGenomes = nextVal();
        } else if (arg == "--refSequence") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                refSequences.push_back(argv[++i]);
            }
        } else if (arg == "--start") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                starts.push_back(std::stoll(argv[++i]));
            }
        } else if (arg == "--length") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                lengths.push_back(std::stoll(argv[++i]));
            }
        } else if (arg == "--bedRanges") {
            bedRangesPath = nextVal();
        } else if (arg == "--outType") {
            outType = nextVal();
        } else if (arg == "--chunkSize") {
            chunkSize = std::stoll(nextVal());
        } else if (arg == "--maximumBlockLengthToMerge") {
            maxBlockMerge = std::stoll(nextVal());
        } else if (arg == "--maximumGapLength") {
            maxGapLen = std::stoll(nextVal());
        } else if (arg == "--fractionSharedRows") {
            fracSharedRows = std::stof(nextVal());
        } else if (arg == "--filterGapCausingDupes") {
            filterGapDupes = true;
        } else if (arg == "--onlyOrthologs") {
            onlyOrthologs = true;
        } else if (arg == "--noAncestors") {
            noAncestors = true;
        } else if (arg == "--batchCount") {
            batchCount = std::stoll(nextVal());
        } else if (arg == "--batchSize") {
            batchSize = std::stoll(nextVal());
        } else if (arg == "--maxCores" || arg == "--threads") {
            maxCores = std::stoi(nextVal());
        } else if (arg == "--logFile") {
            logFilePath = nextVal();
        } else if (arg == "--validate" || arg == "--stats" || arg == "--index" || arg == "--coverage") {
            /* Boolean Toil/post flags without argument */
        } else if (arg == "--binariesMode" || arg == "--batchSystem" || arg == "--maxMemory" ||
                   arg == "--workDir" || arg == "--coordinationDir" || arg == "--clean" ||
                   arg == "--realTimeLogging" || arg == "--batchCores" || arg == "--batchMemory" ||
                   arg == "--batchParallelHal2maf" || arg == "--batchParallelTaf" || arg == "--logLevel") {
            /* Consume Toil orchestration value argument */
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                ++i;
            }
        } else if (!arg.empty() && arg[0] != '-') {
            posArgs.push_back(arg);
        } else {
            /* Unknown option: if next token is non-flag and we already have 3 posArgs, consume it safely */
            if (posArgs.size() >= 3 && i + 1 < argc && argv[i + 1][0] != '-') {
                ++i;
            }
        }
    }

    if (posArgs.size() < 3) {
        std::cerr << "Error: cactus-hal2maf requires <jobStore> <halFile> <outputMAF>\n";
        return 1;
    }

    const std::string &halPath   = posArgs[1];
    const std::string &outputMaf = posArgs[2];

    /* Transparently delegate legacy HDF5 .hal files or unsupported outTypes (single/consensus/taf) to stock cactus-hal2maf! */
    if (detectAlignmentFormat(halPath) != AlignmentFileFormat::CHAL ||
        (outType != "norm" && outType != "raw") ||
        endsWith(outputMaf, ".taf") || endsWith(outputMaf, ".taf.gz")) {
        execStockHalTool("cactus-hal2maf", argc, argv);
    }

    try {
        int threads = resolveThreadCount(maxCores);
        ChalAlignment aln = ChalAlignment::open(halPath, /*loadAll=*/false, threads);
        if (aln.genomes.empty()) {
            throw chal_exception("Empty .chal archive: " + halPath);
        }
        if (refGenome.empty()) {
            refGenome = aln.genomes[static_cast<size_t>(aln.rootGenomeIdx)].name;
        }
        const ChalGenome *refG = aln.openGenome(refGenome);
        if (!refG) {
            throw chal_exception("Reference genome not found in .chal: " + refGenome);
        }

        /* Build raw intervals matching hal2maf_ranges() */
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
                if (iss >> sName >> bStart >> bEnd) {
                    rawIntervals.push_back({sName, bStart, bEnd});
                }
            }
        } else if (!refSequences.empty()) {
            for (const auto &sName : refSequences) {
                const ChalSequence *sq = refG->getSequence(sName);
                if (!sq) throw chal_exception("Reference sequence not found: " + sName);
                if (sq->length > 0) {
                    rawIntervals.push_back({sName, 0, static_cast<int64_t>(sq->length)});
                }
            }
        } else {
            for (const ChalSequence &sq : refG->sequences) {
                if (sq.length > 0) {
                    rawIntervals.push_back({sq.name, 0, static_cast<int64_t>(sq.length)});
                }
            }
        }

        std::vector<ChunkRange> chunks = splitIntoCactusChunks(rawIntervals, chunkSize);
        std::vector<std::string> genomeList = computeGenomeSortList(aln, refGenome);

        /* Compute batchSize exactly as cactus_hal2maf.py lines 357-370 so header placement matches 100%! */
        int64_t numBatches = batchCount > 0 ? batchCount : 1;
        if (batchCount <= 0 && batchSize > 0) {
            numBatches = (static_cast<int64_t>(chunks.size()) + batchSize - 1) / batchSize;
        }
        int64_t effBatchSize = batchSize > 0
            ? batchSize
            : std::max<int64_t>(1, (static_cast<int64_t>(chunks.size()) + numBatches - 1) / numBatches);

        ChalMafOptions baseMafOpts;
        baseMafOpts.halPath       = halPath;
        baseMafOpts.refGenomeName = refGenome;
        baseMafOpts.rootGenomeName = rootGenome;
        baseMafOpts.targetGenomes = targetGenomes;
        baseMafOpts.maxBlockLen   = 10000; /* Exact match to cactus_hal2maf.py line 456! */
        baseMafOpts.onlyOrthologs = onlyOrthologs;
        baseMafOpts.noAncestors   = noAncestors;
        baseMafOpts.numThreads    = threads;

        ChalMafBatchExporter batchExporter(aln, baseMafOpts, threads);

        const bool isGzip = endsWith(outputMaf, ".gz");
        const size_t nChunks = chunks.size();
        std::vector<std::vector<uint8_t>> compressedChunks(isGzip ? nChunks : 0);
        std::vector<std::vector<char>>    plainChunks(isGzip ? 0 : nChunks);

        const size_t waveSize = batchExporter.isStreamingMode()
            ? std::max<size_t>(1, static_cast<size_t>(threads) * 2)
            : std::max<size_t>(1, nChunks);

        for (size_t wBase = 0; wBase < nChunks; wBase += waveSize) {
            const size_t wEnd = std::min(nChunks, wBase + waveSize);
            #pragma omp parallel num_threads(threads)
            {
                std::vector<char> rawMaf;
                std::vector<char> normMaf;

                #pragma omp for schedule(dynamic, 1)
                for (size_t ci = wBase; ci < wEnd; ++ci) {
                    const ChunkRange &cr = chunks[ci];
                    batchExporter.exportChunkToBuffer(cr.seqName, cr.start,
                                                      static_cast<hal_size_t>(cr.end - cr.start),
                                                      1, rawMaf);
                    if (outType == "raw") {
                        const char *p   = rawMaf.data();
                        const char *end = p + rawMaf.size();
                        if (ci > 0) {
                            /* Strip leading '#' lines on chunks > 0 */
                            while (p < end) {
                                const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
                                const char *next = nl ? (nl + 1) : end;
                                if (p[0] != '#') break;
                                p = next;
                            }
                        }
                        const size_t rem = static_cast<size_t>(end - p);
                        if (isGzip) {
                            compressBgzfBlocks(p, rem, 6, compressedChunks[ci]);
                        } else {
                            plainChunks[ci].assign(p, end);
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
                            compressBgzfBlocks(normMaf.data(), normMaf.size(), 6, compressedChunks[ci]);
                        } else {
                            plainChunks[ci] = std::move(normMaf);
                        }
                    }
                }
            }
            if (batchExporter.isStreamingMode()) {
                batchExporter.evictStreamingCachesIfNeeded();
            }
        }

        int outFd = ::open(outputMaf.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0664);
        if (outFd < 0) {
            throw chal_exception("Unable to open output MAF " + outputMaf + ": " + std::strerror(errno));
        }
        for (size_t ci = 0; ci < nChunks; ++ci) {
            if (isGzip) {
                if (!compressedChunks[ci].empty()) {
                    writeAllFd(outFd, compressedChunks[ci].data(), compressedChunks[ci].size(), outputMaf);
                }
            } else {
                if (!plainChunks[ci].empty()) {
                    writeAllFd(outFd, plainChunks[ci].data(), plainChunks[ci].size(), outputMaf);
                }
            }
        }
        if (isGzip) {
            std::vector<uint8_t> eofBlk;
            appendBgzfEofBlock(eofBlk);
            writeAllFd(outFd, eofBlk.data(), eofBlk.size(), outputMaf);
        }
        if (::close(outFd) != 0) {
            throw chal_exception("Failed closing output MAF " + outputMaf);
        }

        if (!logFilePath.empty()) {
            std::ofstream lf(logFilePath, std::ios::out | std::ios::app);
            lf << "[rabbit-cactus-hal2maf] Exported " << nChunks << " chunks from " << halPath
               << " to " << outputMaf << " using " << threads << " OpenMP threads.\n";
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "rabbit-cactus-hal2maf error: " << e.what() << std::endl;
        return 1;
    }
}
