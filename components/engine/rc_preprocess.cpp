#include "rc_preprocess.h"
#include "../../include/rc_core/rc_red_api.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <omp.h>
#include <sstream>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <unordered_set>
#include <vector>
#include <zlib.h>

namespace rc_engine {

namespace {

struct RawFastaRecord {
    std::string header;
    std::string seq;
};

static bool endsWithIgnoreCase(const std::string &s, const char *suffix) {
    size_t sl = std::strlen(suffix);
    if (s.size() < sl) return false;
    for (size_t i = 0; i < sl; ++i) {
        if (std::tolower(static_cast<unsigned char>(s[s.size() - sl + i])) !=
            std::tolower(static_cast<unsigned char>(suffix[i]))) {
            return false;
        }
    }
    return true;
}

static void readSingleFastaUncompressedFast(const std::string &path,
                                            std::vector<RawFastaRecord> &records,
                                            int threads) {
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        throw std::runtime_error("Unable to open input FASTA file: " + path);
    }
    struct stat st{};
    if (::fstat(fd, &st) != 0) {
        ::close(fd);
        throw std::runtime_error("Unable to stat input FASTA file: " + path);
    }
    if (st.st_size == 0) {
        ::close(fd);
        return;
    }
    const size_t fsize = static_cast<size_t>(st.st_size);
    void *mp = ::mmap(nullptr, fsize, PROT_READ, MAP_PRIVATE, fd, 0);
    ::close(fd);
    if (mp == MAP_FAILED) {
        throw std::runtime_error("mmap failed for FASTA file: " + path);
    }
    const char *buf = static_cast<const char *>(mp);
    const char *end = buf + fsize;

    struct Span {
        size_t hdrStart, hdrEnd;
        size_t bodyStart, bodyEnd;
    };
    std::vector<Span> spans;
    const char *p = buf;
    while (p < end) {
        while (p < end && (*p == '\r' || *p == '\n' || *p == ' ' || *p == '\t')) ++p;
        if (p >= end) break;
        if (*p != '>') {
            const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
            p = nl ? (nl + 1) : end;
            continue;
        }
        size_t hs = static_cast<size_t>((p + 1) - buf);
        const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
        size_t he = nl ? static_cast<size_t>(nl - buf) : fsize;
        while (he > hs && (buf[he - 1] == '\r' || buf[he - 1] == '\n')) --he;
        size_t bs = nl ? static_cast<size_t>((nl + 1) - buf) : fsize;
        /* Find next '\n>' */
        const char *q = buf + bs;
        size_t be = fsize;
        while (q < end) {
            const char *gt = static_cast<const char *>(std::memchr(q, '>', static_cast<size_t>(end - q)));
            if (!gt) break;
            if (gt == buf || *(gt - 1) == '\n') {
                be = static_cast<size_t>(gt - buf);
                break;
            }
            q = gt + 1;
        }
        spans.push_back(Span{hs, he, bs, be});
        p = buf + be;
    }

    const size_t baseIdx = records.size();
    const size_t nNew = spans.size();
    records.resize(baseIdx + nNew);
    for (size_t i = 0; i < nNew; ++i) {
        records[baseIdx + i].header.assign(buf + spans[i].hdrStart, spans[i].hdrEnd - spans[i].hdrStart);
    }
    const int useT = std::max(1, threads);
    #pragma omp parallel for num_threads(useT) schedule(dynamic, 1) if(nNew >= 2 && useT > 1)
    for (size_t i = 0; i < nNew; ++i) {
        const char *bp = buf + spans[i].bodyStart;
        const char *bend = buf + spans[i].bodyEnd;
        const size_t rawLen = static_cast<size_t>(bend - bp);
        std::string &out = records[baseIdx + i].seq;
        out.resize(rawLen);
        size_t w = 0;
        const char *cur = bp;
        while (cur < bend) {
            const char *nl = static_cast<const char *>(std::memchr(cur, '\n', static_cast<size_t>(bend - cur)));
            const char *le = nl ? nl : bend;
            size_t len = static_cast<size_t>(le - cur);
            while (len > 0 && (cur[len - 1] == '\r' || cur[len - 1] == ' ' || cur[len - 1] == '\t')) --len;
            /* Fast check for leading/interior spaces rare in FASTA */
            const char *sp = static_cast<const char *>(std::memchr(cur, ' ', len));
            const char *tb = static_cast<const char *>(std::memchr(cur, '\t', len));
            if (!sp && !tb) {
                if (len > 0) {
                    std::memcpy(&out[w], cur, len);
                    w += len;
                }
            } else {
                for (size_t k = 0; k < len; ++k) {
                    unsigned char ch = static_cast<unsigned char>(cur[k]);
                    if (!std::isspace(ch)) out[w++] = static_cast<char>(ch);
                }
            }
            cur = nl ? (nl + 1) : bend;
        }
        out.resize(w);
    }
    ::munmap(mp, fsize);
}

static void readSingleFastaMaybeGz(const std::string &path,
                                   std::vector<RawFastaRecord> &records,
                                   int threads) {
    if (!endsWithIgnoreCase(path, ".gz")) {
        readSingleFastaUncompressedFast(path, records, threads);
        return;
    }
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) {
        throw std::runtime_error("Unable to open input FASTA file: " + path);
    }
    gzbuffer(gz, 1u << 20);

    std::vector<char> lineBuf(1u << 20);
    RawFastaRecord *cur = nullptr;
    std::string pendingLine;

    while (gzgets(gz, lineBuf.data(), static_cast<int>(lineBuf.size())) != nullptr) {
        size_t len = std::strlen(lineBuf.data());
        bool hasNewline = (len > 0 && lineBuf[len - 1] == '\n');
        pendingLine.append(lineBuf.data(), len);
        if (!hasNewline && !gzeof(gz)) {
            continue;
        }
        while (!pendingLine.empty() && (pendingLine.back() == '\n' || pendingLine.back() == '\r')) {
            pendingLine.pop_back();
        }
        if (pendingLine.empty()) {
            continue;
        }
        if (pendingLine[0] == '>') {
            records.push_back(RawFastaRecord{pendingLine.substr(1), {}});
            cur = &records.back();
        } else if (cur != nullptr) {
            for (char c : pendingLine) {
                if (!std::isspace(static_cast<unsigned char>(c))) {
                    cur->seq.push_back(c);
                }
            }
        }
        pendingLine.clear();
    }
    int gzErr = Z_OK;
    const char *errMsg = gzerror(gz, &gzErr);
    if (gzErr != Z_OK && gzErr != Z_STREAM_END) {
        std::string msg = errMsg ? errMsg : "gzip read error";
        gzclose(gz);
        throw std::runtime_error("Error reading FASTA " + path + ": " + msg);
    }
    gzclose(gz);
}

static std::vector<RawFastaRecord> loadRawFastaOrDir(const std::string &path, int threads) {
    std::vector<RawFastaRecord> recs;
    if (std::filesystem::is_directory(path)) {
        std::vector<std::string> entries;
        for (const auto &ent : std::filesystem::directory_iterator(path)) {
            if (ent.is_regular_file() || ent.is_symlink()) {
                entries.push_back(ent.path().string());
            }
        }
        std::sort(entries.begin(), entries.end());
        for (const auto &ep : entries) {
            readSingleFastaMaybeGz(ep, recs, threads);
        }
    } else {
        readSingleFastaMaybeGz(path, recs, threads);
    }
    return recs;
}

static bool isValidAssemblyHubChar(char c) {
    return std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == ':' || c == '.';
}

struct SanitizeLut {
    uint8_t tbl[256];
    constexpr SanitizeLut() : tbl{} {
        const char *keep = "ACGTNacgtn";
        for (int i = 0; keep[i]; ++i) tbl[static_cast<uint8_t>(keep[i])] = static_cast<uint8_t>(keep[i]);
        const char *upIupac = "RYSWKMBDHVU";
        for (int i = 0; upIupac[i]; ++i) tbl[static_cast<uint8_t>(upIupac[i])] = 'N';
        const char *loIupac = "ryswkmbdhvu";
        for (int i = 0; loIupac[i]; ++i) tbl[static_cast<uint8_t>(loIupac[i])] = 'n';
    }
};
static constexpr SanitizeLut kSanitizeLut{};

static void sanitizeRecordsInPlace(const std::string &eventName,
                                   const CactusConfig &config,
                                   std::vector<RawFastaRecord> &recs,
                                   int threads) {
    std::unordered_set<std::string> seen;
    const std::string idPrefix = "id=" + eventName + "|";
    const size_t nRecs = recs.size();
    std::vector<std::string> baseNames(nRecs);

    for (size_t ri = 0; ri < nRecs; ++ri) {
        auto &r = recs[ri];
        std::string h = r.header;
        if (config.cutHeadersActive) {
            if (!config.cutAfter.empty()) {
                size_t pos = h.find_first_of(config.cutAfter);
                if (pos != std::string::npos) {
                    h.erase(pos);
                }
            }
            if (!config.cutBefore.empty()) {
                size_t pos = h.find_last_of(config.cutBefore);
                if (pos != std::string::npos) {
                    h.erase(0, pos + 1);
                }
            }
        } else {
            size_t ws = 0;
            while (ws < h.size() && !std::isspace(static_cast<unsigned char>(h[ws]))) ++ws;
            h.erase(ws);
        }

        std::string baseName = h;
        if (baseName.rfind("id=", 0) == 0) {
            size_t bar = baseName.find('|');
            if (bar != std::string::npos && bar > 3) {
                baseName = baseName.substr(bar + 1);
            }
        }
        if (baseName.empty()) {
            throw std::runtime_error("Empty FASTA contig header in genome '" + eventName + "'");
        }

        if (config.checkUniqueHeadersActive) {
            if (config.checkAssemblyHub) {
                for (char c : baseName) {
                    if (!isValidAssemblyHubChar(c)) {
                        throw std::runtime_error("Invalid character in FASTA header '" + baseName +
                                                 "' for event '" + eventName + "'");
                    }
                }
            }
            if (!seen.insert(baseName).second) {
                throw std::runtime_error("Duplicate FASTA contig header '" + baseName +
                                         "' in event '" + eventName + "'");
            }
        }

        r.header = idPrefix + baseName;
        baseNames[ri] = std::move(baseName);
    }

    std::atomic<size_t> firstErrRec{nRecs};
    std::vector<size_t> errPos(nRecs, 0);
    std::vector<char> errChar(nRecs, 0);
    const int useT = std::max(1, threads);
    #pragma omp parallel for num_threads(useT) schedule(dynamic, 1) if(nRecs >= 2 && useT > 1)
    for (size_t ri = 0; ri < nRecs; ++ri) {
        if (firstErrRec.load(std::memory_order_relaxed) < ri) continue;
        std::string &seq = recs[ri].seq;
        uint8_t *p = reinterpret_cast<uint8_t *>(seq.data());
        const size_t len = seq.size();
        for (size_t pos = 0; pos < len; ++pos) {
            uint8_t mapped = kSanitizeLut.tbl[p[pos]];
            if (mapped == 0) {
                errPos[ri] = pos;
                errChar[ri] = static_cast<char>(p[pos]);
                size_t curMin = firstErrRec.load(std::memory_order_relaxed);
                while (ri < curMin && !firstErrRec.compare_exchange_weak(curMin, ri, std::memory_order_relaxed)) {}
                break;
            }
            p[pos] = mapped;
        }
    }
    const size_t errIdx = firstErrRec.load();
    if (errIdx < nRecs) {
        throw std::runtime_error(
            std::string("Non-ACGTN (or IUPAC) character '") + errChar[errIdx] +
            "' found at position " + std::to_string(errPos[errIdx]) +
            " of FASTA sequence " + baseNames[errIdx] + " in event " + eventName);
    }
}

static uint64_t buildSeqStoreFromSanitizedRecords(const std::vector<RawFastaRecord> &recs,
                                                  bool unmaskSoft,
                                                  int threads,
                                                  RcSeqStore *outStore) {
    std::memset(outStore, 0, sizeof(*outStore));
    const uint32_t nContigs = static_cast<uint32_t>(recs.size());
    outStore->num_contigs = nContigs;
    outStore->owns_buffers = 1;
    if (nContigs == 0) return 0;

    outStore->contigs = static_cast<RcContigMeta *>(
        rc_aligned_calloc(nContigs, sizeof(RcContigMeta), RC_MEM_DDR_DEFAULT));
    size_t arenaBytes = 0;
    uint64_t totalBases = 0;
    for (uint32_t c = 0; c < nContigs; ++c) {
        outStore->contigs[c].name_offset = static_cast<uint32_t>(arenaBytes);
        outStore->contigs[c].name_len    = static_cast<uint32_t>(recs[c].header.size());
        outStore->contigs[c].base_offset = totalBases;
        outStore->contigs[c].length      = recs[c].seq.size();
        arenaBytes += recs[c].header.size() + 1u;
        totalBases += recs[c].seq.size();
    }
    outStore->total_bases      = totalBases;
    outStore->name_arena_bytes = arenaBytes;
    outStore->name_arena       = static_cast<char *>(rc_aligned_alloc(arenaBytes, RC_MEM_DDR_DEFAULT));
    for (uint32_t c = 0; c < nContigs; ++c) {
        std::memcpy(outStore->name_arena + outStore->contigs[c].name_offset,
                    recs[c].header.c_str(), recs[c].header.size() + 1u);
    }

    const size_t dnaBytes  = static_cast<size_t>((totalBases + 3ULL) / 4ULL) + RC_SENTINEL_PAD_BYTES;
    const size_t maskWords = static_cast<size_t>((totalBases + 63ULL) / 64ULL) + 8u;
    outStore->dna_2bit      = static_cast<uint8_t *>(rc_aligned_calloc(dnaBytes, 1, RC_MEM_HBM_HOT));
    outStore->softmask_1bit = static_cast<uint64_t *>(rc_aligned_calloc(maskWords, sizeof(uint64_t), RC_MEM_HBM_HOT));
    outStore->ambig_1bit    = static_cast<uint64_t *>(rc_aligned_calloc(maskWords, sizeof(uint64_t), RC_MEM_HBM_HOT));

    const int useT = std::max(1, threads);
    #pragma omp parallel for num_threads(useT) schedule(dynamic, 1) if(nContigs >= 2 && useT > 1)
    for (uint32_t c = 0; c < nContigs; ++c) {
        const uint64_t baseOff = outStore->contigs[c].base_offset;
        const char *seq = recs[c].seq.data();
        const size_t len = recs[c].seq.size();
        uint64_t pos = baseOff;
        size_t i = 0;

        /* Edge prefix until pos is 64-base aligned */
        while (i < len && (pos & 63ULL) != 0) {
            unsigned char ch = static_cast<unsigned char>(seq[i]);
            bool isLower = (ch >= 'a');
            unsigned char up = isLower ? static_cast<unsigned char>(ch - 32) : ch;
            uint8_t code = (up == 'C') ? 1u : ((up == 'G') ? 2u : ((up == 'T') ? 3u : 0u));
            bool isAmb = (up == 'N');
            if (code) {
                __atomic_fetch_or(&outStore->dna_2bit[pos >> 2],
                                  static_cast<uint8_t>(code << ((pos & 3ULL) * 2ULL)),
                                  __ATOMIC_RELAXED);
            }
            if (isLower && !unmaskSoft) {
                __atomic_fetch_or(&outStore->softmask_1bit[pos >> 6], 1ULL << (pos & 63ULL), __ATOMIC_RELAXED);
            }
            if (isAmb) {
                __atomic_fetch_or(&outStore->ambig_1bit[pos >> 6], 1ULL << (pos & 63ULL), __ATOMIC_RELAXED);
            }
            ++i;
            ++pos;
        }

        /* Interior 64-base aligned words: lock-free direct register pack! */
        while (i + 64u <= len) {
            uint64_t smWord = 0;
            uint64_t amWord = 0;
            uint8_t *dnaDst = outStore->dna_2bit + (pos >> 2);
            for (int w = 0; w < 16; ++w) {
                uint8_t b = 0;
                for (int q = 0; q < 4; ++q) {
                    const int bitIdx = (w << 2) + q;
                    unsigned char ch = static_cast<unsigned char>(seq[i + bitIdx]);
                    bool isLower = (ch >= 'a');
                    unsigned char up = isLower ? static_cast<unsigned char>(ch - 32) : ch;
                    uint8_t code = (up == 'C') ? 1u : ((up == 'G') ? 2u : ((up == 'T') ? 3u : 0u));
                    b |= static_cast<uint8_t>(code << (q * 2));
                    if (isLower && !unmaskSoft) smWord |= (1ULL << bitIdx);
                    if (up == 'N') amWord |= (1ULL << bitIdx);
                }
                dnaDst[w] = b;
            }
            if (smWord) outStore->softmask_1bit[pos >> 6] = smWord;
            if (amWord) outStore->ambig_1bit[pos >> 6] = amWord;
            i += 64u;
            pos += 64ULL;
        }

        /* Edge suffix */
        while (i < len) {
            unsigned char ch = static_cast<unsigned char>(seq[i]);
            bool isLower = (ch >= 'a');
            unsigned char up = isLower ? static_cast<unsigned char>(ch - 32) : ch;
            uint8_t code = (up == 'C') ? 1u : ((up == 'G') ? 2u : ((up == 'T') ? 3u : 0u));
            bool isAmb = (up == 'N');
            if (code) {
                __atomic_fetch_or(&outStore->dna_2bit[pos >> 2],
                                  static_cast<uint8_t>(code << ((pos & 3ULL) * 2ULL)),
                                  __ATOMIC_RELAXED);
            }
            if (isLower && !unmaskSoft) {
                __atomic_fetch_or(&outStore->softmask_1bit[pos >> 6], 1ULL << (pos & 63ULL), __ATOMIC_RELAXED);
            }
            if (isAmb) {
                __atomic_fetch_or(&outStore->ambig_1bit[pos >> 6], 1ULL << (pos & 63ULL), __ATOMIC_RELAXED);
            }
            ++i;
            ++pos;
        }
    }
    return totalBases;
}

static uint64_t queryMemAvailableBytesPp() {
    std::ifstream mf("/proc/meminfo");
    std::string key;
    uint64_t val = 0;
    std::string unit;
    while (mf >> key >> val >> unit) {
        if (key == "MemAvailable:") return val * 1024ULL;
    }
    return 0ULL;
}

static RcRedOptions parseRedOptsString(const std::string &redOptsStr, int threads) {
    RcRedOptions opts;
    rc_red_options_init_default(&opts);
    opts.threads = threads;

    std::istringstream iss(redOptsStr);
    std::vector<std::string> toks;
    std::string t;
    while (iss >> t) toks.push_back(t);

    for (size_t i = 0; i < toks.size(); ++i) {
        const std::string &k = toks[i];
        auto next = [&]() -> std::string {
            return (i + 1 < toks.size()) ? toks[++i] : "";
        };
        if (k == "-len")         opts.word_len    = std::stoi(next());
        else if (k == "-ord")    opts.bg_order    = std::stoi(next());
        else if (k == "-gau")    opts.gaussian_hw = std::stoi(next());
        else if (k == "-thr")    opts.threshold   = std::stod(next());
        else if (k == "-min")    opts.min_obs     = std::stoi(next());
        else if (k == "-mincopy")opts.min_copy    = std::stoi(next());
        else if (k == "-cap")    opts.cap_pct     = std::stod(next());
        else if (k == "-sketch") opts.use_sketch  = std::stoi(next());
    }
    return opts;
}

static uint64_t writeRecordsToFastaFile(const std::vector<RawFastaRecord> &recs,
                                        const std::string &outPath,
                                        size_t lineWidth = 60) {
    FILE *fp = std::fopen(outPath.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Unable to write FASTA file: " + outPath);
    }
    uint64_t totalBp = 0;
    for (const auto &r : recs) {
        std::fprintf(fp, ">%s\n", r.header.c_str());
        const size_t n = r.seq.size();
        totalBp += n;
        for (size_t i = 0; i < n; i += lineWidth) {
            size_t chunk = std::min(lineWidth, n - i);
            if (std::fwrite(r.seq.data() + i, 1, chunk, fp) != chunk || std::fputc('\n', fp) == EOF) {
                std::fclose(fp);
                throw std::runtime_error("Failed writing FASTA data to " + outPath);
            }
        }
    }
    if (std::fclose(fp) != 0) {
        throw std::runtime_error("Failed closing FASTA file: " + outPath);
    }
    return totalBp;
}

} // namespace

std::unordered_map<std::string, PreprocessedGenomeInfo> preprocessInputGenomes(
    const std::unordered_map<std::string, std::string> &inputSeqMap,
    const CactusConfig &config,
    bool skipPreprocessor,
    const std::string &outDir,
    int totalThreads,
    bool allowForkParallel,
    const std::function<void(const std::string &eventName)> &onGenomeDone) {
    std::filesystem::create_directories(outDir);

    std::vector<std::pair<std::string, std::string>> sortedInputs(inputSeqMap.begin(), inputSeqMap.end());
    std::sort(sortedInputs.begin(), sortedInputs.end());

    const int nGenomes = static_cast<int>(sortedInputs.size());
    if (nGenomes == 0) return {};

    /* Sort descending by compressed/raw input file size (LPT) so largest genomes launch first */
    std::sort(sortedInputs.begin(), sortedInputs.end(), [](const auto &a, const auto &b) {
        std::error_code ec1, ec2;
        uint64_t s1 = std::filesystem::is_regular_file(a.second, ec1) ? std::filesystem::file_size(a.second, ec1) : 0ULL;
        uint64_t s2 = std::filesystem::is_regular_file(b.second, ec2) ? std::filesystem::file_size(b.second, ec2) : 0ULL;
        if (s1 != s2) return s1 > s2;
        return a.first < b.first;
    });

    /* Process-isolated concurrent leaf preprocessing via fork() BEFORE parent touches OpenMP:
     *   - On 72 cores with 10 genomes: 4 concurrent children x 18 OpenMP threads each (~3.5x faster than serial 72t,
     *     and 100% of Red's 5.5 GiB heap is returned to OS kernel immediately upon child _exit(0)!). */
    const int effTotal = std::min(72, std::max(1, totalThreads));
    int maxConcurrent = 1;
    if (allowForkParallel && nGenomes > 1) {
        const uint64_t availRam = queryMemAvailableBytesPp();
        const int ramCap = (availRam > 0) ? std::max<int>(1, static_cast<int>(availRam / (6500ULL << 20))) : 4;
        if (effTotal >= 36) maxConcurrent = std::min({nGenomes, ramCap, std::max(4, effTotal / 8)});
        else if (effTotal >= 12) maxConcurrent = std::min({nGenomes, ramCap, std::max(2, effTotal / 4)});
        else if (effTotal >= 8) maxConcurrent = std::min({nGenomes, ramCap, 2});
    }
    const int childThreads = std::max(1, effTotal / maxConcurrent);

    auto processOneGenome = [&](int gi) {
        const auto &[ev, inPath] = sortedInputs[static_cast<size_t>(gi)];
        auto recs = loadRawFastaOrDir(inPath, childThreads);
        sanitizeRecordsInPlace(ev, config, recs, childThreads);
        std::string sanPath  = (std::filesystem::path(outDir) / (ev + ".fa")).string();
        std::string metaPath = (std::filesystem::path(outDir) / (ev + ".meta")).string();
        uint32_t nContigs = static_cast<uint32_t>(recs.size());
        uint64_t bp = 0;
        for (const auto &r : recs) bp += r.seq.size();

        if (!skipPreprocessor && config.redActive && bp > 0) {
            RcSeqStore store{};
            (void)buildSeqStoreFromSanitizedRecords(recs, config.redUnmask, childThreads, &store);
            recs.clear();
            recs.shrink_to_fit();

            RcRedOptions redOpts = parseRedOptsString(config.redOpts, childThreads);
            uint64_t newlyMasked = 0;
            if (rc_red_mask_mem(&store, &redOpts, &newlyMasked) != 0) {
                rc_seqstore_destroy(&store);
                throw std::runtime_error("rc_red_mask_mem failed on genome " + ev);
            }
            /* Match redMasking.py extract_masking_bed (cactus_softmask2hardmask -b): N runs become lowercase 'n' */
            size_t maskWords = static_cast<size_t>((store.total_bases + 63ULL) / 64ULL) + 8u;
            for (size_t w = 0; w < maskWords; ++w) {
                store.softmask_1bit[w] |= store.ambig_1bit[w];
            }
            if (rc_seqstore_write_fasta(&store, sanPath.c_str(), 60) != 0) {
                rc_seqstore_destroy(&store);
                throw std::runtime_error("rc_seqstore_write_fasta failed on " + sanPath);
            }
            rc_seqstore_destroy(&store);
        } else {
            (void)writeRecordsToFastaFile(recs, sanPath, 60);
            recs.clear();
            recs.shrink_to_fit();
        }

        std::ofstream mf(metaPath);
        mf << bp << " " << nContigs << "\n";
    };

    if (maxConcurrent <= 1) {
        for (int gi = 0; gi < nGenomes; ++gi) {
            processOneGenome(gi);
            if (onGenomeDone) onGenomeDone(sortedInputs[static_cast<size_t>(gi)].first);
        }
    } else {
        int nextGi = 0;
        int active = 0;
        bool anyFailed = false;
        std::unordered_map<pid_t, int> pidToGi;
        while (nextGi < nGenomes || active > 0) {
            while (!anyFailed && nextGi < nGenomes && active < maxConcurrent) {
                int gi = nextGi++;
                pid_t pid = ::fork();
                if (pid < 0) {
                    throw std::runtime_error("fork() failed in preprocessInputGenomes");
                }
                if (pid == 0) {
                    try {
                        processOneGenome(gi);
                        ::_exit(0);
                    } catch (const std::exception &e) {
                        std::fprintf(stderr, "[rabbit-cactus preprocess] Error: %s\n", e.what());
                        ::_exit(1);
                    }
                }
                pidToGi[pid] = gi;
                ++active;
            }
            if (active > 0) {
                int status = 0;
                pid_t done = ::waitpid(-1, &status, 0);
                --active;
                if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                    anyFailed = true;
                } else if (onGenomeDone) {
                    auto itP = pidToGi.find(done);
                    if (itP != pidToGi.end()) onGenomeDone(sortedInputs[static_cast<size_t>(itP->second)].first);
                }
            }
        }
        if (anyFailed) {
            throw std::runtime_error("Leaf genome preprocessing child failed");
        }
    }
    if (onGenomeDone) {
        return {}; /* Streaming mode: caller collects each genome via collectPreprocessedGenome() */
    }

    std::unordered_map<std::string, PreprocessedGenomeInfo> out;
    for (int gi = 0; gi < nGenomes; ++gi) {
        const auto &[ev, _] = sortedInputs[static_cast<size_t>(gi)];
        std::string sanPath  = (std::filesystem::path(outDir) / (ev + ".fa")).string();
        std::string metaPath = (std::filesystem::path(outDir) / (ev + ".meta")).string();
        uint64_t bp = 0;
        uint32_t nContigs = 0;
        {
            std::ifstream mf(metaPath);
            mf >> bp >> nContigs;
        }
        std::error_code ec;
        std::filesystem::remove(metaPath, ec);
        PreprocessedGenomeInfo inf;
        inf.eventName  = ev;
        inf.fastaPath  = sanPath;
        inf.totalBases = bp;
        inf.numContigs = nContigs;
        inf.fileBytes  = std::filesystem::file_size(sanPath);
        out.emplace(ev, std::move(inf));
    }
    return out;
}

PreprocessedGenomeInfo collectPreprocessedGenome(const std::string &eventName, const std::string &outDir) {
    std::string sanPath  = (std::filesystem::path(outDir) / (eventName + ".fa")).string();
    std::string metaPath = (std::filesystem::path(outDir) / (eventName + ".meta")).string();
    uint64_t bp = 0;
    uint32_t nContigs = 0;
    {
        std::ifstream mf(metaPath);
        mf >> bp >> nContigs;
    }
    std::error_code ec;
    std::filesystem::remove(metaPath, ec);
    PreprocessedGenomeInfo inf;
    inf.eventName  = eventName;
    inf.fastaPath  = sanPath;
    inf.totalBases = bp;
    inf.numContigs = nContigs;
    inf.fileBytes  = std::filesystem::file_size(sanPath);
    return inf;
}

std::string maybeUnmaskIngroupFasta(const std::string &eventName,
                                    const std::string &inFastaPath,
                                    const CactusConfig &config,
                                    const std::string &outDir,
                                    int threads) {
    if (config.unmaskAction == "none" || config.unmaskAction.empty()) {
        return inFastaPath;
    }

    auto recs = loadRawFastaOrDir(inFastaPath, threads);
    std::vector<uint8_t> tooMasked(recs.size(), 0);
    size_t numTriggered = 0;

    #pragma omp parallel for num_threads(std::max(1, threads)) reduction(+:numTriggered)
    for (size_t i = 0; i < recs.size(); ++i) {
        const std::string &seq = recs[i].seq;
        const int64_t len = static_cast<int64_t>(seq.size());
        if (len < config.unmaskMinLength) continue;

        int64_t thresh = std::max(config.unmaskThresholdBp,
                                  static_cast<int64_t>(config.unmaskThreshold * static_cast<double>(len)));
        thresh = std::min(thresh, len);
        int64_t upperCnt = 0;
        bool overMasked = true;
        for (char c : seq) {
            if (c >= 'A' && c <= 'Z') {
                if (++upperCnt >= thresh) {
                    overMasked = false;
                    break;
                }
            }
        }
        if (overMasked) {
            tooMasked[i] = 1;
            ++numTriggered;
        }
    }

    if (numTriggered == 0) {
        return inFastaPath;
    }

    std::filesystem::create_directories(outDir);
    std::string outPath = (std::filesystem::path(outDir) / (eventName + ".unmask.fa")).string();

    if (config.unmaskAction == "unmask") {
        #pragma omp parallel for num_threads(std::max(1, threads))
        for (size_t i = 0; i < recs.size(); ++i) {
            if (!tooMasked[i]) continue;
            for (char &c : recs[i].seq) {
                if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
            }
        }
        writeRecordsToFastaFile(recs, outPath, 60);
        return outPath;
    }

    /* action == "remask": unmask whole genome copy, run Red, splice too-masked contigs after normal contigs
     * (matches merge_fa in cactus/preprocessor/unmasking.py!) */
    std::string tmpCopy = (std::filesystem::path(outDir) / (eventName + ".remask_tmp.fa")).string();
    writeRecordsToFastaFile(recs, tmpCopy, 60);

    if (config.redActive) {
        RcSeqStore store{};
        if (rc_seqstore_load_fasta(tmpCopy.c_str(), threads, &store) != 0) {
            throw std::runtime_error("rc_seqstore_load_fasta failed during remask on " + tmpCopy);
        }
        size_t maskWords = static_cast<size_t>((store.total_bases + 63ULL) / 64ULL) + 8u;
        std::memset(store.softmask_1bit, 0, maskWords * sizeof(uint64_t));
        RcRedOptions redOpts = parseRedOptsString(config.redOpts, threads);
        uint64_t newlyMasked = 0;
        if (rc_red_mask_mem(&store, &redOpts, &newlyMasked) != 0) {
            rc_seqstore_destroy(&store);
            throw std::runtime_error("rc_red_mask_mem failed during remask");
        }
        rc_seqstore_write_fasta(&store, tmpCopy.c_str(), 60);
        rc_seqstore_destroy(&store);
    }

    auto remaskedRecs = loadRawFastaOrDir(tmpCopy, threads);
    std::filesystem::remove(tmpCopy);

    std::vector<RawFastaRecord> merged;
    merged.reserve(recs.size());
    for (size_t i = 0; i < recs.size(); ++i) {
        if (!tooMasked[i]) merged.push_back(std::move(recs[i]));
    }
    for (size_t i = 0; i < remaskedRecs.size(); ++i) {
        if (tooMasked[i]) merged.push_back(std::move(remaskedRecs[i]));
    }
    writeRecordsToFastaFile(merged, outPath, 60);
    return outPath;
}

} // namespace rc_engine
