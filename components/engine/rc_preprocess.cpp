#include "rc_preprocess.h"
#include "../../include/rc_core/rc_red_api.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <omp.h>
#include <sstream>
#include <stdexcept>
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

static void readSingleFastaMaybeGz(const std::string &path, std::vector<RawFastaRecord> &records) {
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
        /* Strip trailing \r\n */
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

static std::vector<RawFastaRecord> loadRawFastaOrDir(const std::string &path) {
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
            readSingleFastaMaybeGz(ep, recs);
        }
    } else {
        readSingleFastaMaybeGz(path, recs);
    }
    return recs;
}

static bool isValidAssemblyHubChar(char c) {
    return std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == ':' || c == '.';
}

static void sanitizeRecordsInPlace(const std::string &eventName,
                                   const CactusConfig &config,
                                   std::vector<RawFastaRecord> &recs) {
    std::unordered_set<std::string> seen;
    const std::string idPrefix = "id=" + eventName + "|";

    for (auto &r : recs) {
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
            /* sanitize_fasta_header always takes first whitespace token */
            size_t ws = 0;
            while (ws < h.size() && !std::isspace(static_cast<unsigned char>(h[ws]))) ++ws;
            h.erase(ws);
        }

        /* Strip existing id=...| prefix before uniqueness & character check */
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

        /* Match upstream `cactus_sanitizeFastaHeaders` base sanitization 100%:
         *   - A,C,G,T,N / a,c,g,t,n : preserved verbatim
         *   - IUPAC ambiguity codes {R,Y,S,W,K,M,B,D,H,V,U} -> 'N', lowercase -> 'n'
         *   - Any other non-ACGTN character -> error */
        for (size_t pos = 0; pos < r.seq.size(); ++pos) {
            const char ch = r.seq[pos];
            switch (ch) {
                case 'A': case 'C': case 'G': case 'T': case 'N':
                case 'a': case 'c': case 'g': case 't': case 'n':
                    break;
                case 'R': case 'Y': case 'S': case 'W': case 'K': case 'M':
                case 'B': case 'D': case 'H': case 'V': case 'U':
                    r.seq[pos] = 'N';
                    break;
                case 'r': case 'y': case 's': case 'w': case 'k': case 'm':
                case 'b': case 'd': case 'h': case 'v': case 'u':
                    r.seq[pos] = 'n';
                    break;
                default:
                    throw std::runtime_error(
                        std::string("Non-ACGTN (or IUPAC) character '") + ch +
                        "' found at position " + std::to_string(pos) +
                        " of FASTA sequence " + baseName + " in event " + eventName);
            }
        }
    }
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
    bool allowForkParallel) {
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
    const int effTotal = std::max(1, totalThreads);
    int maxConcurrent = 1;
    if (allowForkParallel && nGenomes > 1) {
        if (effTotal >= 36) maxConcurrent = std::min(nGenomes, effTotal / 18);
        else if (effTotal >= 8) maxConcurrent = std::min(nGenomes, 2);
    }
    const int childThreads = std::max(1, effTotal / maxConcurrent);

    auto processOneGenome = [&](int gi) {
        const auto &[ev, inPath] = sortedInputs[static_cast<size_t>(gi)];
        auto recs = loadRawFastaOrDir(inPath);
        sanitizeRecordsInPlace(ev, config, recs);
        std::string sanPath  = (std::filesystem::path(outDir) / (ev + ".fa")).string();
        std::string metaPath = (std::filesystem::path(outDir) / (ev + ".meta")).string();
        uint64_t bp = writeRecordsToFastaFile(recs, sanPath, 60);
        uint32_t nContigs = static_cast<uint32_t>(recs.size());
        recs.clear();
        recs.shrink_to_fit();

        if (!skipPreprocessor && config.redActive && bp > 0) {
            RcSeqStore store{};
            if (rc_seqstore_load_fasta(sanPath.c_str(), childThreads, &store) != 0) {
                throw std::runtime_error("rc_seqstore_load_fasta failed on " + sanPath);
            }
            if (config.redUnmask) {
                size_t maskWords = static_cast<size_t>((store.total_bases + 63ULL) / 64ULL) + 8u;
                std::memset(store.softmask_1bit, 0, maskWords * sizeof(uint64_t));
            }
            RcRedOptions redOpts = parseRedOptsString(config.redOpts, childThreads);
            uint64_t newlyMasked = 0;
            if (rc_red_mask_mem(&store, &redOpts, &newlyMasked) != 0) {
                rc_seqstore_destroy(&store);
                throw std::runtime_error("rc_red_mask_mem failed on genome " + ev);
            }
            /* Match redMasking.py extract_masking_bed (cactus_softmask2hardmask -b): N runs become lowercase 'n' */
            {
                size_t maskWords = static_cast<size_t>((store.total_bases + 63ULL) / 64ULL) + 8u;
                for (size_t w = 0; w < maskWords; ++w) {
                    store.softmask_1bit[w] |= store.ambig_1bit[w];
                }
            }
            if (rc_seqstore_write_fasta(&store, sanPath.c_str(), 60) != 0) {
                rc_seqstore_destroy(&store);
                throw std::runtime_error("rc_seqstore_write_fasta failed on " + sanPath);
            }
            rc_seqstore_destroy(&store);
        }

        std::ofstream mf(metaPath);
        mf << bp << " " << nContigs << "\n";
    };

    if (maxConcurrent <= 1) {
        for (int gi = 0; gi < nGenomes; ++gi) {
            processOneGenome(gi);
        }
    } else {
        int nextGi = 0;
        int active = 0;
        bool anyFailed = false;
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
                ++active;
            }
            if (active > 0) {
                int status = 0;
                ::waitpid(-1, &status, 0);
                --active;
                if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                    anyFailed = true;
                }
            }
        }
        if (anyFailed) {
            throw std::runtime_error("Leaf genome preprocessing child failed");
        }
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

std::string maybeUnmaskIngroupFasta(const std::string &eventName,
                                    const std::string &inFastaPath,
                                    const CactusConfig &config,
                                    const std::string &outDir,
                                    int threads) {
    if (config.unmaskAction == "none" || config.unmaskAction.empty()) {
        return inFastaPath;
    }

    auto recs = loadRawFastaOrDir(inFastaPath);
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

    auto remaskedRecs = loadRawFastaOrDir(tmpCopy);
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
