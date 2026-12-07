#include "rc_dag_scheduler.h"

#include "../../include/rc_core/rc_lastz_api.h"
#include "../../include/rc_core/rc_paffy_api.h"
#include "../chal/chal_format.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <mutex>
#include <omp.h>
#include <sched.h>
#include <sstream>
#include <stdexcept>
#include <sys/statvfs.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

extern char **environ;

namespace rc_engine {

namespace fs = std::filesystem;

EngineBinPaths EngineBinPaths::discover(const char *argv0) {
    std::vector<fs::path> searchDirs;
    /* 1. Read /proc/self/exe directory first (handles symlinks like dropin/cactus -> ../bin/rabbit-cactus!) */
    char exeBuf[4096];
    ssize_t n = ::readlink("/proc/self/exe", exeBuf, sizeof(exeBuf) - 1);
    if (n > 0) {
        exeBuf[n] = '\0';
        fs::path exeDir = fs::path(exeBuf).parent_path();
        searchDirs.push_back(exeDir);
        searchDirs.push_back(exeDir.parent_path() / "bin");
        searchDirs.push_back(exeDir.parent_path() / "dropin");
    }
    if (argv0 && argv0[0]) {
        fs::path aDir = fs::absolute(fs::path(argv0)).parent_path();
        searchDirs.push_back(aDir);
        searchDirs.push_back(aDir.parent_path() / "bin");
    }

    auto findOne = [&](const std::vector<std::string> &names) -> std::string {
        for (const auto &d : searchDirs) {
            for (const auto &nm : names) {
                fs::path cand = d / nm;
                if (fs::exists(cand) && ::access(cand.c_str(), X_OK) == 0) {
                    return cand.string();
                }
            }
        }
        throw std::runtime_error("Could not locate RabbitCactus binary '" + names.front() + "' near executable");
    };

    EngineBinPaths bp;
    bp.lastzBin        = findOne({"rabbitlastz", "lastz"});
    bp.paffyBin        = findOne({"rabbit-paffy", "paffy"});
    bp.faffyBin        = findOne({"rabbit-faffy", "faffy"});
    bp.consolidatedBin = findOne({"rabbit-consolidated", "cactus_consolidated"});
    return bp;
}

namespace {

static double nowSec() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static std::string base64Encode(const std::string &in) {
    static const char kTbl[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    out.reserve(((in.size() + 2) / 3) * 4);
    size_t i = 0;
    while (i + 3 <= in.size()) {
        uint32_t v = (static_cast<uint32_t>(static_cast<uint8_t>(in[i])) << 16) |
                     (static_cast<uint32_t>(static_cast<uint8_t>(in[i + 1])) << 8) |
                     static_cast<uint32_t>(static_cast<uint8_t>(in[i + 2]));
        out.push_back(kTbl[(v >> 18) & 63]);
        out.push_back(kTbl[(v >> 12) & 63]);
        out.push_back(kTbl[(v >> 6) & 63]);
        out.push_back(kTbl[v & 63]);
        i += 3;
    }
    if (i < in.size()) {
        uint32_t v = static_cast<uint32_t>(static_cast<uint8_t>(in[i])) << 16;
        if (i + 1 < in.size()) v |= static_cast<uint32_t>(static_cast<uint8_t>(in[i + 1])) << 8;
        out.push_back(kTbl[(v >> 18) & 63]);
        out.push_back(kTbl[(v >> 12) & 63]);
        out.push_back((i + 1 < in.size()) ? kTbl[(v >> 6) & 63] : '=');
        out.push_back('=');
    }
    return out;
}

/* Thread-safe subprocess runner via fork/execv with optional cwd, extra env, stdin/stdout capture or file redirect */
struct SubprocResult {
    int         exitCode = 0;
    std::string stdoutBytes;
    std::string stderrBytes;
};

static SubprocResult runSubprocess(const std::vector<std::string> &args,
                                   const std::string &cwd = "",
                                   const std::vector<std::pair<std::string, std::string>> &extraEnv = {},
                                   const std::string *stdinData = nullptr,
                                   const std::string &stdoutFilePath = "",
                                   bool appendStdout = false,
                                   bool checkZero = true,
                                   const std::vector<int> *pinCpus = nullptr) {
    int inPipe[2]  = {-1, -1};
    int outPipe[2] = {-1, -1};
    int errPipe[2] = {-1, -1};

    if (stdinData && ::pipe2(inPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(inPipe) failed");
    if (stdoutFilePath.empty() && ::pipe2(outPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(outPipe) failed");
    if (::pipe2(errPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(errPipe) failed");

    pid_t pid = ::fork();
    if (pid < 0) {
        throw std::runtime_error("fork() failed running " + args.front());
    }
    if (pid == 0) {
        if (pinCpus && !pinCpus->empty()) {
            cpu_set_t cs;
            CPU_ZERO(&cs);
            for (int c : *pinCpus) {
                if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
            }
            (void)::sched_setaffinity(0, sizeof(cs), &cs);
        }
        if (!cwd.empty()) {
            if (::chdir(cwd.c_str()) != 0) ::_exit(126);
        }
        for (const auto &kv : extraEnv) {
            ::setenv(kv.first.c_str(), kv.second.c_str(), 1);
        }
        if (stdinData) {
            ::close(inPipe[1]);
            ::dup2(inPipe[0], STDIN_FILENO);
            ::close(inPipe[0]);
        }
        if (!stdoutFilePath.empty()) {
            int flags = O_WRONLY | O_CREAT | (appendStdout ? O_APPEND : O_TRUNC);
            int fd = ::open(stdoutFilePath.c_str(), flags, 0644);
            if (fd < 0) ::_exit(125);
            ::dup2(fd, STDOUT_FILENO);
            ::close(fd);
        } else {
            ::close(outPipe[0]);
            ::dup2(outPipe[1], STDOUT_FILENO);
            ::close(outPipe[1]);
        }
        ::close(errPipe[0]);
        ::dup2(errPipe[1], STDERR_FILENO);
        ::close(errPipe[1]);

        std::vector<char *> cargs;
        cargs.reserve(args.size() + 1);
        for (const auto &s : args) cargs.push_back(const_cast<char *>(s.c_str()));
        cargs.push_back(nullptr);
        ::execv(args[0].c_str(), cargs.data());
        ::_exit(127);
    }

    if (stdinData) ::close(inPipe[0]);
    if (stdoutFilePath.empty()) ::close(outPipe[1]);
    ::close(errPipe[1]);

    std::thread writerThread;
    if (stdinData) {
        writerThread = std::thread([fd = inPipe[1], stdinData]() {
            const char *p = stdinData->data();
            size_t rem = stdinData->size();
            while (rem > 0) {
                ssize_t w = ::write(fd, p, std::min<size_t>(rem, 1u << 20));
                if (w < 0) {
                    if (errno == EINTR) continue;
                    break;
                }
                p += w;
                rem -= static_cast<size_t>(w);
            }
            ::close(fd);
        });
    }

    auto drainFd = [](int fd, std::string &dst) {
        char buf[65536];
        for (;;) {
            ssize_t r = ::read(fd, buf, sizeof(buf));
            if (r < 0) {
                if (errno == EINTR) continue;
                break;
            }
            if (r == 0) break;
            dst.append(buf, static_cast<size_t>(r));
        }
        ::close(fd);
    };

    SubprocResult res;
    std::thread errThread(drainFd, errPipe[0], std::ref(res.stderrBytes));
    if (stdoutFilePath.empty()) {
        drainFd(outPipe[0], res.stdoutBytes);
    }
    if (writerThread.joinable()) writerThread.join();
    errThread.join();

    int status = 0;
    ::waitpid(pid, &status, 0);
    res.exitCode = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
    if (checkZero && res.exitCode != 0) {
        std::ostringstream oss;
        oss << "Subprocess failed (rc=" << res.exitCode << "):";
        for (const auto &a : args) oss << " " << a;
        if (!res.stderrBytes.empty()) oss << "\nSTDERR:\n" << res.stderrBytes;
        throw std::runtime_error(oss.str());
    }
    return res;
}

static std::string slurpFile(const std::string &path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) throw std::runtime_error("Cannot open file for reading: " + path);
    ifs.seekg(0, std::ios::end);
    size_t sz = static_cast<size_t>(ifs.tellg());
    ifs.seekg(0, std::ios::beg);
    std::string out(sz, '\0');
    if (sz > 0) ifs.read(&out[0], static_cast<std::streamsize>(sz));
    return out;
}

static void writeBytesToFile(const std::string &path, const char *data, size_t len) {
    FILE *fp = std::fopen(path.c_str(), "wb");
    if (!fp) throw std::runtime_error("Cannot open file for writing: " + path);
    if (len > 0 && std::fwrite(data, 1, len, fp) != len) {
        std::fclose(fp);
        throw std::runtime_error("Short write to " + path);
    }
    if (std::fclose(fp) != 0) {
        throw std::runtime_error("Failed closing " + path);
    }
}

/* Parse `--step=<k>` and `--notransition` from lastz parameter list */
static void extractLastzSeedMeta(const std::vector<std::string> &lzArgs, int &outStep, int &outWithTrans) {
    outStep = 1;
    outWithTrans = 1;
    for (const auto &a : lzArgs) {
        if (a.rfind("--step=", 0) == 0) {
            outStep = std::max(1, std::stoi(a.substr(7)));
        } else if (a == "--notransition") {
            outWithTrans = 0;
        }
    }
}

struct CpuSocketInfo {
    int              nodeId = 0;
    int              numThreads = 1;
    std::vector<int> cpus;
};

static std::vector<CpuSocketInfo> discoverNumaSockets(int totalCores) {
    cpu_set_t allowed;
    CPU_ZERO(&allowed);
    std::vector<int> activeCpus;
    if (::sched_getaffinity(0, sizeof(allowed), &allowed) == 0) {
        for (int c = 0; c < CPU_SETSIZE; ++c) {
            if (CPU_ISSET(c, &allowed)) activeCpus.push_back(c);
        }
    }

    std::vector<std::pair<int, std::vector<int>>> nodeBuckets;
    for (int c : activeCpus) {
        int foundNode = 0;
        for (int n = 0; n < 16; ++n) {
            std::error_code ec;
            if (fs::exists("/sys/devices/system/node/node" + std::to_string(n) + "/cpu" + std::to_string(c), ec)) {
                foundNode = n;
                break;
            }
        }
        bool placed = false;
        for (auto &nb : nodeBuckets) {
            if (nb.first == foundNode) {
                nb.second.push_back(c);
                placed = true;
                break;
            }
        }
        if (!placed) {
            nodeBuckets.push_back({foundNode, {c}});
        }
    }
    std::sort(nodeBuckets.begin(), nodeBuckets.end(), [](const auto &a, const auto &b) {
        return a.first < b.first;
    });

    std::vector<CpuSocketInfo> sockets;
    if (nodeBuckets.size() >= 2 && totalCores >= static_cast<int>(nodeBuckets.size()) * 2) {
        int nSock = static_cast<int>(nodeBuckets.size());
        int baseT = totalCores / nSock;
        int remT  = totalCores % nSock;
        for (int s = 0; s < nSock; ++s) {
            int wantT = baseT + (s < remT ? 1 : 0);
            std::vector<int> subCpus = nodeBuckets[static_cast<size_t>(s)].second;
            if (static_cast<int>(subCpus.size()) > wantT) {
                subCpus.resize(static_cast<size_t>(wantT));
            }
            sockets.push_back(CpuSocketInfo{
                nodeBuckets[static_cast<size_t>(s)].first,
                std::max(1, std::min(64, wantT)),
                std::move(subCpus)
            });
        }
    } else if (totalCores > 64) {
        int t0 = totalCores / 2;
        int t1 = totalCores - t0;
        std::vector<int> c0, c1;
        if (static_cast<int>(activeCpus.size()) >= totalCores) {
            c0.assign(activeCpus.begin(), activeCpus.begin() + t0);
            c1.assign(activeCpus.begin() + t0, activeCpus.begin() + totalCores);
        }
        sockets.push_back(CpuSocketInfo{0, std::min(64, t0), std::move(c0)});
        sockets.push_back(CpuSocketInfo{0, std::min(64, t1), std::move(c1)});
    } else {
        std::vector<int> c0 = activeCpus;
        if (static_cast<int>(c0.size()) > totalCores) c0.resize(static_cast<size_t>(totalCores));
        sockets.push_back(CpuSocketInfo{
            nodeBuckets.empty() ? 0 : nodeBuckets[0].first,
            std::max(1, std::min(64, totalCores)),
            std::move(c0)
        });
    }
    return sockets;
}

static uint64_t queryMemAvailableBytes() {
    std::ifstream ifs("/proc/meminfo");
    std::string key, unit;
    uint64_t valKb = 0;
    uint64_t fallbackFreeKb = 0;
    while (ifs >> key >> valKb) {
        std::getline(ifs, unit);
        if (key == "MemAvailable:") return valKb * 1024ULL;
        if (key == "MemFree:") fallbackFreeKb = valKb;
    }
    return (fallbackFreeKb > 0) ? (fallbackFreeKb * 1024ULL) : (64ULL << 30);
}

static bool readPipeExact(int fd, void *dst, size_t len) {
    uint8_t *p = static_cast<uint8_t *>(dst);
    size_t rem = len;
    while (rem > 0) {
        ssize_t r = ::read(fd, p, std::min<size_t>(rem, 1u << 20));
        if (r < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        if (r == 0) return false;
        p += r;
        rem -= static_cast<size_t>(r);
    }
    return true;
}

static bool writePipeExact(int fd, const void *src, size_t len) {
    const uint8_t *p = static_cast<const uint8_t *>(src);
    size_t rem = len;
    while (rem > 0) {
        ssize_t w = ::write(fd, p, rem);
        if (w < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        p += w;
        rem -= static_cast<size_t>(w);
    }
    return true;
}

static std::string dechunkQueryOnlyMem(const std::string &inPaf, int threads) {
    if (inPaf.empty()) return {};
    char *outBuf = nullptr;
    size_t outLen = 0;
    if (rc_paffy_left_align_dechunk_mem(inPaf.data(), inPaf.size(),
                                        nullptr, nullptr,
                                        RC_PAFFY_NO_ALIGN,
                                        /*dechunk_query=*/true,
                                        /*dechunk_target=*/false,
                                        threads, &outBuf, &outLen) != 0) {
        throw std::runtime_error("rc_paffy_left_align_dechunk_mem(query-only) failed");
    }
    std::string res;
    if (outBuf && outLen > 0) res.assign(outBuf, outLen);
    std::free(outBuf);
    return res;
}

/* Cached chunked FASTA + HitMeter for one `(fastaPath)` */
struct ChunkedGenomeEntry {
    std::string fastaPath;
    std::vector<std::string> chunkPaths;
    std::mutex meterMutex;
    std::unordered_map<int, std::vector<RcLastzHitMeter *>> metersByStep;

    ~ChunkedGenomeEntry() {
        clearMeters();
    }

    void clearMeters() {
        std::lock_guard<std::mutex> lk(meterMutex);
        for (auto &kv : metersByStep) {
            for (RcLastzHitMeter *m : kv.second) {
                if (m) rc_lastz_meter_destroy(m);
            }
        }
        metersByStep.clear();
    }

    const std::vector<RcLastzHitMeter *> &getOrBuildMeters(int step, int threads) {
        std::lock_guard<std::mutex> lk(meterMutex);
        auto it = metersByStep.find(step);
        if (it != metersByStep.end()) return it->second;
        auto &vec = metersByStep[step];
        const size_t nC = chunkPaths.size();
        vec.resize(nC, nullptr);
        #pragma omp parallel for num_threads(std::max(1, std::min<int>(threads, static_cast<int>(nC)))) schedule(dynamic, 1)
        for (size_t i = 0; i < nC; ++i) {
            std::string cb = slurpFile(chunkPaths[i]);
            /* Sampled target step (>= step, capped so 90 Mbp builds in ~15 ms) for LPT cost ranking */
            int effTgtStep = std::max(step, static_cast<int>(cb.size() / 3000000ULL));
            vec[i] = rc_lastz_meter_create_from_fasta(cb.data(), cb.size(), effTgtStep, 1, 1);
        }
        return vec;
    }
};

/* Exact PAF key matching add_secondary_alignments() in local_alignment.py:309-313:
 *   paf_key = (qName, qStart, qEnd, strand, tName, tStart, tEnd, cgTag) */
static std::string extractPafDedupeKey(const char *line, size_t len) {
    /* Extract fields 0, 2, 3, 4, 5, 7, 8 + cg:Z:... */
    const char *p   = line;
    const char *end = line + len;
    const char *tokStart[12];
    size_t      tokLen[12];
    int col = 0;
    std::string cg;
    while (p < end) {
        const char *tab = static_cast<const char *>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
        const char *te  = tab ? tab : end;
        size_t l = static_cast<size_t>(te - p);
        if (col < 12) {
            tokStart[col] = p;
            tokLen[col]   = l;
        } else if (l >= 5 && std::memcmp(p, "cg:Z:", 5) == 0) {
            cg.assign(p, l);
        }
        ++col;
        p = tab ? (tab + 1) : end;
    }
    if (col < 9) return std::string(line, len);
    std::string key;
    key.reserve(64 + cg.size());
    for (int idx : {0, 2, 3, 4, 5, 7, 8}) {
        key.append(tokStart[idx], tokLen[idx]);
        key.push_back('\t');
    }
    key += cg;
    return key;
}

/* Run `chain_tile_trim_filter_one_contig` on a single PAF buffer via `rc_paffy_pipeline_mem` */
static std::string runCactusChainTileTrimFilterMem(const char *pafData,
                                                   size_t pafLen,
                                                   const CactusConfig &config,
                                                   int threads) {
    if (pafLen == 0) return {};
    RcPaffyChainParams pp;
    rc_paffy_params_init_default(&pp);
    pp.max_gap_length              = config.chainMaxGapLength;
    pp.chain_gap_open              = config.chainGapOpen;
    pp.chain_gap_extend            = config.chainGapExtend;
    pp.trim_fraction_chain         = config.chainTrimFraction;
    pp.do_tile                     = true;
    pp.do_trim_tails               = true;
    pp.trim_by_identity            = true;
    pp.trim_identity_frac          = config.pafTrimIdentity;
    pp.trim_end_frac               = 1.0f;
    pp.cactus_filter_mode          = true;
    pp.output_secondary_alignments = config.outputSecondaryAlignments;
    pp.min_primary_chain_score     = config.minPrimaryChainScore;
    pp.threads                     = threads;

    char *outBuf = nullptr;
    size_t outLen = 0;
    if (rc_paffy_pipeline_mem(pafData, pafLen, &pp, &outBuf, &outLen) != 0) {
        throw std::runtime_error("rc_paffy_pipeline_mem(cactus_filter_mode) failed");
    }
    std::string out;
    if (outBuf && outLen > 0) {
        out.assign(outBuf, outLen);
    }
    std::free(outBuf);
    return out;
}

/* Exact replica of `chain_alignments(...)` in local_alignment.py:536-588 */
static std::string runChainAlignmentsGroup(const std::vector<std::string> &pafBuffers,
                                           bool includeInvertedAlignments,
                                           const CactusConfig &config,
                                           const EngineBinPaths &bins,
                                           const fs::path &scratchDir,
                                           const std::string &tag,
                                           int threads) {
    size_t totalBytes = 0;
    for (const auto &b : pafBuffers) totalBytes += b.size();
    if (totalBytes == 0) return {};

    std::string merged;
    merged.reserve(includeInvertedAlignments ? (totalBytes * 2 + 1024) : totalBytes);
    for (const auto &b : pafBuffers) merged += b;

    if (includeInvertedAlignments && !merged.empty()) {
        SubprocResult inv = runSubprocess({bins.paffyBin, "invert"}, "", {}, &merged);
        merged += inv.stdoutBytes;
    }

    if (static_cast<int64_t>(merged.size()) <= config.chainSplitMinSize) {
        return runCactusChainTileTrimFilterMem(merged.data(), merged.size(), config, threads);
    }

    /* Large PAF (> 1 GB): split by query contig via `paffy split_file` and process shards in parallel! */
    fs::path splitDir = scratchDir / ("split_" + tag);
    fs::create_directories(splitDir);
    fs::path mergedFile = splitDir / "merged.paf";
    writeBytesToFile(mergedFile.string(), merged.data(), merged.size());
    merged.clear();
    merged.shrink_to_fit();

    std::string prefix = (splitDir / "part_").string();
    runSubprocess({
        bins.paffyBin, "split_file",
        "--inputFile", mergedFile.string(),
        "--query",
        "--prefix", prefix,
        "--minLength", std::to_string(config.chainContigGroupSize),
        "--logLevel", "CRITICAL"
    });
    fs::remove(mergedFile);

    std::vector<std::string> shardPaths;
    for (const auto &ent : fs::directory_iterator(splitDir)) {
        if (ent.is_regular_file() && ent.path().extension() == ".paf") {
            shardPaths.push_back(ent.path().string());
        }
    }
    std::sort(shardPaths.begin(), shardPaths.end());

    const int nShards = static_cast<int>(shardPaths.size());
    std::vector<std::string> shardOuts(nShards);
    const int outerThreads = std::min(nShards, std::max(1, threads / 2));
    const int innerThreads = std::max(1, threads / std::max(1, outerThreads));
    std::string errMsg;

    #pragma omp parallel for num_threads(outerThreads) schedule(dynamic, 1)
    for (int i = 0; i < nShards; ++i) {
        try {
            std::string sBytes = slurpFile(shardPaths[static_cast<size_t>(i)]);
            fs::remove(shardPaths[static_cast<size_t>(i)]);
            shardOuts[static_cast<size_t>(i)] =
                runCactusChainTileTrimFilterMem(sBytes.data(), sBytes.size(), config, innerThreads);
        } catch (const std::exception &e) {
            #pragma omp critical
            {
                if (errMsg.empty()) errMsg = e.what();
            }
        }
    }
    fs::remove_all(splitDir);
    if (!errMsg.empty()) throw std::runtime_error(errMsg);

    size_t outSize = 0;
    for (const auto &s : shardOuts) outSize += s.size();
    std::string finalOut;
    finalOut.reserve(outSize);
    for (auto &s : shardOuts) {
        finalOut += s;
        s.clear();
    }
    return finalOut;
}

/* Validate CHAL0001 leaf sequences against sanitized input FASTAs (`--validate`) */
static void validateChalGenomes(const std::string &chalPath,
                                const std::unordered_map<std::string, PreprocessedGenomeInfo> &leafInfos,
                                int threads) {
    chal::ChalAlignment aln = chal::ChalAlignment::open(chalPath, /*loadAll=*/false, threads);
    for (const auto &[evName, inf] : leafInfos) {
        int32_t gIdx = aln.getGenomeIdx(evName);
        if (gIdx < 0) continue; /* External outgroup above --root is not stored in output HAL */
        aln.loadGenomeDna(gIdx, threads);
        const chal::ChalGenome &cg = aln.genomes[static_cast<size_t>(gIdx)];

        /* Read expected sequences from inf.fastaPath */
        std::ifstream ifs(inf.fastaPath);
        if (!ifs) throw std::runtime_error("Validation cannot open " + inf.fastaPath);
        std::string line, curName, curSeq;
        size_t checkedSeqs = 0;

        auto verifyOne = [&]() {
            if (curName.empty()) return;
            const chal::ChalSequence *sq = cg.getSequence(curName);
            if (!sq) {
                throw std::runtime_error("HAL validation failed: missing sequence '" + curName + "' in " + evName);
            }
            if (sq->length != curSeq.size()) {
                throw std::runtime_error("HAL validation failed: length mismatch on " + evName + "." + curName);
            }
            std::string unpacked(sq->length, '\0');
            if (!cg.dnaAscii.empty()) {
                std::memcpy(&unpacked[0], cg.dnaAscii.data() + sq->startPos, sq->length);
            } else {
                chal::unpackDnaSlice(cg.dnaPacked.data(), sq->startPos, sq->length, &unpacked[0]);
            }
            for (size_t i = 0; i < sq->length; ++i) {
                if (std::toupper(static_cast<unsigned char>(unpacked[i])) !=
                    std::toupper(static_cast<unsigned char>(curSeq[i]))) {
                    throw std::runtime_error("HAL validation failed: base mismatch in " + evName + "." + curName +
                                             " at pos " + std::to_string(i));
                }
            }
            ++checkedSeqs;
        };

        while (std::getline(ifs, line)) {
            while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                verifyOne();
                std::string h = line.substr(1);
                size_t bar = h.find('|');
                curName = (h.rfind("id=", 0) == 0 && bar != std::string::npos) ? h.substr(bar + 1) : h;
                curSeq.clear();
            } else {
                curSeq += line;
            }
        }
        verifyOne();
        if (checkedSeqs != cg.sequences.size()) {
            throw std::runtime_error("HAL validation failed: sequence count mismatch in " + evName);
        }
    }
}

} // namespace

EngineRunStats executeProgressiveWorkflow(const EngineRunOptions &opts, const EngineBinPaths &bins) {
    ::signal(SIGPIPE, SIG_IGN);
    const double tStart = nowSec();
    EngineRunStats stats{};

    const int totalCores = (opts.maxCores > 0)
        ? opts.maxCores
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    const int consCores = (opts.consCores > 0) ? std::min(opts.consCores, totalCores) : totalCores;
    const std::vector<CpuSocketInfo> sockets = discoverNumaSockets(totalCores);

    /* 1. Load XML config + apply CLI overrides + build ProgressivePlan */
    const double tPlan0 = nowSec();
    CactusConfig config = CactusConfig::load(opts.configPath);
    if (opts.maxOutgroups >= 0) {
        if (XmlNode *mc = config.root->findChild("multi_cactus")) {
            if (XmlNode *og = mc->findChild("outgroup")) {
                og->setAttr("max_num_outgroups", std::to_string(opts.maxOutgroups));
            }
        }
    }
    if (opts.maskMode != "default" && !opts.maskMode.empty()) {
        for (XmlNode *pp : config.root->findChildren("preprocessor")) {
            std::string pj = pp->getAttr("preprocessJob");
            if (pj == "red")             pp->setAttr("active", opts.maskMode == "red" ? "1" : "0");
            else if (pj == "lastzRepeatMask") pp->setAttr("active", opts.maskMode == "lastz" ? "1" : "0");
            else if (pj == "fastan")     pp->setAttr("active", opts.maskMode == "fastan" ? "1" : "0");
            else if (pj == "dna-brnn")   pp->setAttr("active", "0");
        }
    }
    if (opts.remask) {
        if (XmlNode *b = config.root->findChild("blast")) {
            if (XmlNode *um = b->findChild("unmask")) {
                um->setAttr("action", "remask");
            }
        }
    }
    config.refreshFromDom();

    ProgressivePlan plan = buildProgressivePlan(opts.seqFilePath, config, opts.rootEvent,
                                                opts.branchScale, opts.chromInfoPath);
    stats.planSeconds = nowSec() - tPlan0;

    /* Choose fast staging directory:
     *   - If `--workDir` is explicitly given, honor it for bulk files (pp/chunks/c2h/refs) so large whole-genome
     *     runs (e.g. 10-bird 11.2 Gbp -> ~130 GB intermediate .c2h/.fa) never overflow `/dev/shm` tmpfs, while
     *     still placing `shmIdxDir` (`RABBITLASTZ_SHM_DIR`) in `/dev/shm` and wiping it after each wave!
     *   - Otherwise use `/dev/shm` when input footprint fits comfortably (`36x` compressed `.gz` / `16x` raw). */
    uint64_t approxInputBytes = 0;
    bool anyGzipInput = false;
    for (const auto &kv : plan.inputSeqMap) {
        std::error_code ec;
        if (fs::is_regular_file(kv.second, ec)) {
            approxInputBytes += fs::file_size(kv.second, ec);
        }
        if (kv.second.size() >= 3 && kv.second.compare(kv.second.size() - 3, 3, ".gz") == 0) {
            anyGzipInput = true;
        }
    }

    fs::path baseStage;
    uint64_t shmFreeBytes = 0;
    struct statvfs shmVfs{};
    if (::statvfs("/dev/shm", &shmVfs) == 0) {
        shmFreeBytes = static_cast<uint64_t>(shmVfs.f_bavail) * static_cast<uint64_t>(shmVfs.f_frsize);
    }
    const uint64_t shmSafetyMul = anyGzipInput ? 48ULL : 16ULL;
    if (opts.workDir.empty() && shmFreeBytes > std::max<uint64_t>(8ULL << 30, approxInputBytes * shmSafetyMul)) {
        baseStage = "/dev/shm";
    }
    if (baseStage.empty()) {
        baseStage = !opts.workDir.empty() ? fs::path(opts.workDir) : fs::temp_directory_path();
    }
    const std::string sessionTag = std::to_string(::getpid()) + "_" +
                                   std::to_string(static_cast<uint64_t>(tStart * 1000.0));
    fs::path stageRoot = baseStage / ("rc_engine_" + sessionTag);
    fs::path shmIdxDir = (shmFreeBytes >= (16ULL << 30))
        ? (fs::path("/dev/shm") / ("rc_lzidx_" + sessionTag))
        : (stageRoot / "lastz_idx");
    fs::create_directories(stageRoot);
    fs::create_directories(shmIdxDir);

    struct StageCleaner {
        fs::path p1;
        fs::path p2;
        ~StageCleaner() {
            std::error_code ec;
            if (!p1.empty()) fs::remove_all(p1, ec);
            if (!p2.empty()) fs::remove_all(p2, ec);
        }
    } cleaner{stageRoot, shmIdxDir};

    auto logProgress = [&](const std::string &msg) {
        const double el = nowSec() - tStart;
        std::fprintf(stderr, "[rabbit-cactus +%.1fs] %s\n", el, msg.c_str());
        std::fflush(stderr);
        if (!opts.logFilePath.empty()) {
            std::ofstream lf(opts.logFilePath, std::ios::out | std::ios::app);
            lf << "[rabbit-cactus +" << el << "s] " << msg << "\n";
        }
    };

    logProgress("Starting progressive workflow: " + std::to_string(plan.inputSeqMap.size()) +
                " leaves, " + std::to_string(plan.subproblemsPostOrder.size()) +
                " ancestors, sockets=" + std::to_string(sockets.size()) +
                " (" + std::to_string(sockets[0].numThreads) + "T/socket, stage=" + stageRoot.string() + ")");

    /* 2. Sanitize & preprocess all required leaf genomes via native C++ + librc_red */
    const double tPp0 = nowSec();
    auto leafInfos = preprocessInputGenomes(plan.inputSeqMap, config, opts.skipPreprocessor,
                                            (stageRoot / "pp").string(), totalCores);
    stats.preprocessSeconds = nowSec() - tPp0;
    logProgress("Leaf preprocessing (Red masking) finished in " + std::to_string(stats.preprocessSeconds) + "s");

    /* 3. Progressive Cross-Layer Barrier-Free DAG Execution */
    const double tDag0 = nowSec();
    const size_t nAnc  = plan.subproblemsPostOrder.size();

    /* Genome readiness map: eventName -> fastaPath */
    std::unordered_map<std::string, std::string> readyFasta;
    std::unordered_map<std::string, uint64_t>    genomeFileBytes;
    for (const auto &[ev, inf] : leafInfos) {
        readyFasta[ev]      = inf.fastaPath;
        genomeFileBytes[ev] = inf.fileBytes;
    }

    /* Global chunk cache: fastaPath -> shared_ptr<ChunkedGenomeEntry> */
    std::mutex chunkCacheMutex;
    std::unordered_map<std::string, std::shared_ptr<ChunkedGenomeEntry>> chunkCache;
    std::atomic<uint64_t> chunkDirSeq{0};

    auto getChunkedGenome = [&](const std::string &faPath) -> std::shared_ptr<ChunkedGenomeEntry> {
        {
            std::lock_guard<std::mutex> lk(chunkCacheMutex);
            auto it = chunkCache.find(faPath);
            if (it != chunkCache.end()) return it->second;
        }
        auto entry = std::make_shared<ChunkedGenomeEntry>();
        entry->fastaPath = faPath;
        uint64_t id = chunkDirSeq.fetch_add(1);
        fs::path cDir = stageRoot / "chunks" / ("cg_" + std::to_string(id));
        fs::create_directories(cDir);

        SubprocResult cr = runSubprocess({
            bins.faffyBin, "chunk",
            "-c", std::to_string(config.chunkSize),
            "-o", std::to_string(config.overlapSize),
            "--dir", cDir.string(),
            faPath
        });
        std::istringstream iss(cr.stdoutBytes);
        std::string cp;
        while (iss >> cp) {
            entry->chunkPaths.push_back(cp);
        }

        std::lock_guard<std::mutex> lk(chunkCacheMutex);
        auto [it, inserted] = chunkCache.emplace(faPath, entry);
        return it->second;
    };

    /* Per-ancestor state machine */
    struct IngroupOgChainState {
        std::string ingroupName;
        std::string curQueryFasta;     /* Initially ingroupFasta, trimmed after each outgroup when trimIngroups=1 */
        size_t      nextOgIdx = 0;     /* 0 .. outgroups.size() */
        bool        inFlight  = false;
        bool        exhausted = false; /* True if unaligned remainder became empty */
        std::vector<std::string> stageDechunkedPafs;
        std::string finalOutgroupPaf;  /* Inverted when trimIngroups=1 */
    };

    struct AncestorRuntimeState {
        bool   ingroupsUnmasked = false;
        bool   alignmentsDone   = false;
        bool   consolidatedDone = false;
        std::unordered_map<std::string, std::string> effectiveIngroupFasta;

        std::vector<bool>        ingroupPairLaunched;
        std::vector<bool>        ingroupPairDone;
        std::vector<std::string> ingroupPairPafs;

        std::vector<IngroupOgChainState> ogChains;

        fs::path c2hPath;
        fs::path c2hFaPath;
        fs::path refFaPath;
        fs::path halNwPath;
    };

    std::vector<AncestorRuntimeState> ancStates(nAnc);
    for (size_t ai = 0; ai < nAnc; ++ai) {
        const auto &sp = plan.subproblemsPostOrder[ai];
        auto &st = ancStates[ai];
        st.ingroupPairLaunched.assign(sp.ingroupPairs.size(), false);
        st.ingroupPairDone.assign(sp.ingroupPairs.size(), false);
        st.ingroupPairPafs.resize(sp.ingroupPairs.size());
        st.ogChains.resize(sp.ingroups.size());
        for (size_t k = 0; k < sp.ingroups.size(); ++k) {
            st.ogChains[k].ingroupName = sp.ingroups[k];
        }
    }

    /* Fine-grained chunk-pair alignment descriptor for global LPT + Target-Pinned batch execution */
    struct PairBatchOwner {
        size_t ancIdx = 0;
        bool   isIngroupPair = true;
        size_t slotIdx = 0;     /* index into ingroupPairs or ogChains */
        size_t ogStage = 0;     /* for ogChains when trimIngroups=0 or 1 */
        std::string targetFasta;
        std::string queryFasta;
        double      distance = 0.0;
        size_t      numChunksA = 0;
        size_t      numChunksB = 0;
        std::vector<std::string> dechunkedPieces;
    };

    struct ChunkJob {
        size_t   ownerIdx = 0;
        size_t   chunkAIdx = 0;
        size_t   chunkBIdx = 0;
        size_t   pieceSlot = 0;
        std::string chunkAPath;
        std::string chunkBPath;
        std::vector<std::string> lzArgs;
        uint64_t estHits = 0;
    };

    size_t completedAncestors = 0;
    while (completedAncestors < nAnc) {
        /* A. Refresh ingroup unmasking & collect all newly runnable pairwise alignment batches across ALL layers! */
        std::vector<PairBatchOwner> runnablePairs;

        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            if (st.consolidatedDone) continue;

            /* Unmask any ready ingroup once */
            for (const auto &ig : sp.ingroups) {
                if (!st.effectiveIngroupFasta.count(ig) && readyFasta.count(ig)) {
                    std::string umFa = maybeUnmaskIngroupFasta(
                        ig, readyFasta.at(ig), config,
                        (stageRoot / ("unmask_" + sp.eventName)).string(), totalCores);
                    st.effectiveIngroupFasta[ig] = umFa;
                    /* Seed ogChain initial query FASTA */
                    for (auto &oc : st.ogChains) {
                        if (oc.ingroupName == ig && oc.curQueryFasta.empty()) {
                            oc.curQueryFasta = umFa;
                        }
                    }
                }
            }

            /* Check ingroup-vs-ingroup pairs */
            for (size_t pi = 0; pi < sp.ingroupPairs.size(); ++pi) {
                if (st.ingroupPairLaunched[pi]) continue;
                const auto &pr = sp.ingroupPairs[pi];
                if (st.effectiveIngroupFasta.count(pr.eventA) && st.effectiveIngroupFasta.count(pr.eventB)) {
                    st.ingroupPairLaunched[pi] = true;
                    runnablePairs.push_back(PairBatchOwner{
                        ai, true, pi, 0,
                        st.effectiveIngroupFasta.at(pr.eventA),
                        st.effectiveIngroupFasta.at(pr.eventB),
                        pr.distance, 0, 0, {}
                    });
                }
            }

            /* Check ingroup-vs-outgroup pairs */
            for (size_t ki = 0; ki < st.ogChains.size(); ++ki) {
                auto &oc = st.ogChains[ki];
                if (!st.effectiveIngroupFasta.count(oc.ingroupName)) continue;
                if (sp.outgroups.empty() || oc.exhausted) continue;

                if (config.trimIngroups) {
                    if (!oc.inFlight && oc.nextOgIdx < sp.outgroups.size()) {
                        const std::string &ogName = sp.outgroups[oc.nextOgIdx];
                        if (readyFasta.count(ogName)) {
                            oc.inFlight = true;
                            const auto &spec = sp.ingroupOutgroupChains.at(oc.ingroupName)[oc.nextOgIdx];
                            /* Note: With trimIngroups=1, outgroup is TARGET and ingroup is QUERY! */
                            runnablePairs.push_back(PairBatchOwner{
                                ai, false, ki, oc.nextOgIdx,
                                readyFasta.at(ogName),
                                oc.curQueryFasta,
                                spec.distance, 0, 0, {}
                            });
                        }
                    }
                } else {
                    /* trimIngroups=0: launch all ready outgroups in parallel (ingroup is TARGET, outgroup is QUERY) */
                    while (oc.nextOgIdx < sp.outgroups.size()) {
                        const std::string &ogName = sp.outgroups[oc.nextOgIdx];
                        if (!readyFasta.count(ogName)) break;
                        const auto &spec = sp.ingroupOutgroupChains.at(oc.ingroupName)[oc.nextOgIdx];
                        runnablePairs.push_back(PairBatchOwner{
                            ai, false, ki, oc.nextOgIdx,
                            st.effectiveIngroupFasta.at(oc.ingroupName),
                            readyFasta.at(ogName),
                            spec.distance, 0, 0, {}
                        });
                        ++oc.nextOgIdx;
                    }
                }
            }
        }

        /* B. Execute all runnable chunk-pair alignments across all tree layers using Hit-Metered LPT + Target-Pinning! */
        if (!runnablePairs.empty()) {
            /* 1. Chunk all unique FASTAs referenced in this wave in parallel! */
            {
                std::unordered_set<std::string> uniqSet;
                for (const auto &ow : runnablePairs) {
                    uniqSet.insert(ow.targetFasta);
                    uniqSet.insert(ow.queryFasta);
                }
                std::vector<std::string> uniqFastas(uniqSet.begin(), uniqSet.end());
                std::sort(uniqFastas.begin(), uniqFastas.end());
                std::string chunkErr;
                #pragma omp parallel for num_threads(std::min<int>(totalCores, std::max<int>(1, static_cast<int>(uniqFastas.size())))) schedule(dynamic, 1)
                for (size_t ui = 0; ui < uniqFastas.size(); ++ui) {
                    try {
                        (void)getChunkedGenome(uniqFastas[ui]);
                    } catch (const std::exception &e) {
                        #pragma omp critical
                        {
                            if (chunkErr.empty()) chunkErr = e.what();
                        }
                    }
                }
                if (!chunkErr.empty()) throw std::runtime_error(chunkErr);
            }

            /* 2. Build HitMeters per target & collect ChunkJobs, then score all ChunkJobs in parallel via OpenMP! */
            std::vector<ChunkJob> jobs;
            std::vector<const RcLastzHitMeter *> jobMeters;
            std::vector<int> jobWithTrans;
            std::unordered_set<std::string> uniqQueryChunkSet;

            for (size_t oi = 0; oi < runnablePairs.size(); ++oi) {
                auto &ow = runnablePairs[oi];
                auto cgA = getChunkedGenome(ow.targetFasta);
                auto cgB = getChunkedGenome(ow.queryFasta);
                ow.numChunksA = cgA->chunkPaths.size();
                ow.numChunksB = cgB->chunkPaths.size();
                ow.dechunkedPieces.resize(ow.numChunksA * ow.numChunksB);

                auto lzArgs = config.getLastzArgsForDistance(ow.distance);
                int step = 1, withTrans = 1;
                extractLastzSeedMeta(lzArgs, step, withTrans);
                const auto &meters = cgA->getOrBuildMeters(step, totalCores);

                for (const auto &qp : cgB->chunkPaths) uniqQueryChunkSet.insert(qp);

                for (size_t ia = 0; ia < ow.numChunksA; ++ia) {
                    for (size_t ib = 0; ib < ow.numChunksB; ++ib) {
                        jobs.push_back(ChunkJob{
                            oi, ia, ib, ia * ow.numChunksB + ib,
                            cgA->chunkPaths[ia],
                            cgB->chunkPaths[ib],
                            lzArgs,
                            1000ULL
                        });
                        jobMeters.push_back(meters[ia]);
                        jobWithTrans.push_back(withTrans);
                    }
                }
            }

            /* Load unique query chunks once into a wave-local map, score all jobs across all cores, then free immediately! */
            {
                std::vector<std::string> uniqQPaths(uniqQueryChunkSet.begin(), uniqQueryChunkSet.end());
                std::vector<std::string> uniqQData(uniqQPaths.size());
                #pragma omp parallel for num_threads(std::min<int>(totalCores, std::max<int>(1, static_cast<int>(uniqQPaths.size())))) schedule(dynamic, 1)
                for (size_t qi = 0; qi < uniqQPaths.size(); ++qi) {
                    uniqQData[qi] = slurpFile(uniqQPaths[qi]);
                }
                std::unordered_map<std::string, size_t> qIdxMap;
                qIdxMap.reserve(uniqQPaths.size() * 2);
                for (size_t qi = 0; qi < uniqQPaths.size(); ++qi) qIdxMap.emplace(uniqQPaths[qi], qi);

                #pragma omp parallel for num_threads(totalCores) schedule(dynamic, 16)
                for (size_t ji = 0; ji < jobs.size(); ++ji) {
                    const RcLastzHitMeter *m = jobMeters[ji];
                    if (m != nullptr) {
                        const std::string &qb = uniqQData[qIdxMap.at(jobs[ji].chunkBPath)];
                        /* Uniformly sample ~500k k-mers per query chunk (exact step=1 on <=500 kb chunks) */
                        int sampleQStep = std::max(1, static_cast<int>(qb.size() / 500000ULL));
                        jobs[ji].estHits += rc_lastz_count_hits(
                            m, qb.data(), qb.size(), sampleQStep, jobWithTrans[ji], 1, nullptr, 0, nullptr);
                    }
                }
            }

            /* Sort LPT (descending estHits), breaking ties by target chunk path for /dev/shm index locality! */
            std::sort(jobs.begin(), jobs.end(), [](const ChunkJob &x, const ChunkJob &y) {
                if (x.estHits != y.estHits) return x.estHits > y.estHits;
                if (x.chunkAPath != y.chunkAPath) return x.chunkAPath < y.chunkAPath;
                return x.chunkBPath < y.chunkBPath;
            });

            const size_t nJobs = jobs.size();
            stats.totalChunkPairsAligned += nJobs;
            const double tWave0 = nowSec();

            if (nJobs > 0) {
                /* Group chunk-pairs by (targetChunk, lzArgs) so each NUMA socket builds a target CSR + 4-bit t_cls4
                 * index ONCE in socket-local RAM (0 /dev/shm thrashing, 0 cross-socket UPI!) and streams all queries
                 * against that warm L3-resident target via RABBITLASTZ_BATCH_PIPE + fused in-memory paffy! */
                struct TargetBatchGroup {
                    std::string              chunkAPath;
                    std::vector<std::string> lzArgs;
                    uint64_t                 totalEstHits = 0;
                    std::vector<size_t>      jobIndices;
                };

                std::vector<TargetBatchGroup> groups;
                {
                    std::unordered_map<std::string, size_t> gMap;
                    for (size_t ji = 0; ji < nJobs; ++ji) {
                        std::string key = jobs[ji].chunkAPath;
                        for (const auto &a : jobs[ji].lzArgs) {
                            key.push_back('\x1f');
                            key += a;
                        }
                        auto [it, ins] = gMap.emplace(key, groups.size());
                        if (ins) {
                            groups.push_back(TargetBatchGroup{jobs[ji].chunkAPath, jobs[ji].lzArgs, 0ULL, {}});
                        }
                        auto &g = groups[it->second];
                        g.totalEstHits += jobs[ji].estHits;
                        g.jobIndices.push_back(ji);
                    }
                }

                /* Determine max NUMA-local sub-socket worker slots (~6 cores/worker, capped by MemAvailable)
                 * so single-contig macrochromosome gapped_extend never starves 35 sibling cores on a 36-core socket! */
                int maxPerSock = 1;
                if (!sockets.empty()) {
                    int sCores = sockets[0].numThreads;
                    if (sCores >= 12)     maxPerSock = sCores / 6;
                    else if (sCores >= 8) maxPerSock = 2;
                }
                {
                    uint64_t availRam = queryMemAvailableBytes();
                    size_t maxByRam = (availRam > (18ULL << 30))
                        ? std::max<size_t>(sockets.size(), static_cast<size_t>((availRam - (16ULL << 30)) / (2560ULL << 20)))
                        : std::max<size_t>(1u, sockets.size());
                    int ramPerSock = std::max(1, static_cast<int>(maxByRam / std::max<size_t>(1u, sockets.size())));
                    maxPerSock = std::min(maxPerSock, ramPerSock);
                }
                const size_t targetMaxWorkers = std::max<size_t>(1u, sockets.size() * static_cast<size_t>(maxPerSock));

                /* Split large multi-query groups when a wave has fewer groups than workers (require >=4 queries
                 * after filling physical sockets so target index build always amortizes over >=2 queries!). */
                while (groups.size() < targetMaxWorkers * 2u) {
                    const size_t minSplitQueries = (groups.size() < sockets.size()) ? 2u : 4u;
                    size_t bestIdx = groups.size();
                    size_t bestCnt = minSplitQueries - 1u;
                    for (size_t gi = 0; gi < groups.size(); ++gi) {
                        if (groups[gi].jobIndices.size() > bestCnt) {
                            bestCnt = groups[gi].jobIndices.size();
                            bestIdx = gi;
                        }
                    }
                    if (bestIdx == groups.size()) break;
                    TargetBatchGroup orig = std::move(groups[bestIdx]);
                    TargetBatchGroup gA{orig.chunkAPath, orig.lzArgs, 0ULL, {}};
                    TargetBatchGroup gB{orig.chunkAPath, orig.lzArgs, 0ULL, {}};
                    for (size_t k = 0; k < orig.jobIndices.size(); ++k) {
                        size_t jIdx = orig.jobIndices[k];
                        if ((k & 1u) == 0u) { gA.jobIndices.push_back(jIdx); gA.totalEstHits += jobs[jIdx].estHits; }
                        else                { gB.jobIndices.push_back(jIdx); gB.totalEstHits += jobs[jIdx].estHits; }
                    }
                    groups[bestIdx] = std::move(gA);
                    groups.push_back(std::move(gB));
                }

                std::sort(groups.begin(), groups.end(), [](const TargetBatchGroup &x, const TargetBatchGroup &y) {
                    if (x.totalEstHits != y.totalEstHits) return x.totalEstHits > y.totalEstHits;
                    if (x.chunkAPath != y.chunkAPath) return x.chunkAPath < y.chunkAPath;
                    return x.jobIndices.size() > y.jobIndices.size();
                });

                /* Release HitMeters before launching NUMA target servers so alignment workers have maximum free RAM! */
                {
                    std::lock_guard<std::mutex> lk(chunkCacheMutex);
                    for (auto &kv : chunkCache) kv.second->clearMeters();
                }

                const int alignMode = (config.leftAlign == "canonical")
                                          ? RC_PAFFY_CANONICAL_ALIGN
                                          : ((config.leftAlign == "left") ? RC_PAFFY_LEFT_ALIGN : RC_PAFFY_NO_ALIGN);

                /* Partition each physical NUMA socket into NUMA-pinned sub-socket workers proportional to active groups! */
                std::vector<CpuSocketInfo> execSockets;
                if (groups.size() == 1 && sockets.size() >= 2) {
                    CpuSocketInfo fullNode;
                    fullNode.nodeId     = 0;
                    fullNode.numThreads = std::max(1, std::min(64, totalCores));
                    execSockets         = {fullNode};
                } else {
                    int perSock = std::clamp(static_cast<int>(groups.size() / std::max<size_t>(1u, sockets.size())), 1, maxPerSock);
                    for (const auto &phys : sockets) {
                        int subN = std::min(perSock, std::max(1, phys.numThreads));
                        int baseT = phys.numThreads / subN;
                        int remT  = phys.numThreads % subN;
                        size_t cpuCur = 0;
                        for (int w = 0; w < subN; ++w) {
                            int wT = baseT + (w < remT ? 1 : 0);
                            std::vector<int> subCpus;
                            if (!phys.cpus.empty() && cpuCur < phys.cpus.size()) {
                                size_t take = std::min<size_t>(static_cast<size_t>(wT), phys.cpus.size() - cpuCur);
                                subCpus.assign(phys.cpus.begin() + static_cast<std::ptrdiff_t>(cpuCur),
                                               phys.cpus.begin() + static_cast<std::ptrdiff_t>(cpuCur + take));
                                cpuCur += take;
                            }
                            execSockets.push_back(CpuSocketInfo{
                                phys.nodeId,
                                std::max(1, std::min(64, wT)),
                                std::move(subCpus)
                            });
                        }
                    }
                }

                logProgress("Aligning wave of " + std::to_string(nJobs) + " chunk-pairs (" +
                            std::to_string(groups.size()) + " target batches across " +
                            std::to_string(execSockets.size()) + " NUMA socket workers)...");

                std::atomic<size_t> nextGroup{0};
                std::mutex errMutex;
                std::string workerErr;

                auto runOneGroupOnSocket = [&](const TargetBatchGroup &grp, const CpuSocketInfo &sock) {
                    RcPaffySeqMap *targetMap = nullptr;
                    if (alignMode != RC_PAFFY_NO_ALIGN) {
                        targetMap = rc_paffy_seqmap_load_fasta(grp.chunkAPath.c_str());
                        if (!targetMap) throw std::runtime_error("Failed loading target FASTA for left_align: " + grp.chunkAPath);
                    }
                    struct SeqMapGuard {
                        RcPaffySeqMap *m;
                        ~SeqMapGuard() { if (m) rc_paffy_seqmap_destroy(m); }
                    } tGuard{targetMap};

                    int inPipe[2]  = {-1, -1};
                    int outPipe[2] = {-1, -1};
                    int errPipe[2] = {-1, -1};
                    if (::pipe2(inPipe, O_CLOEXEC) != 0 ||
                        ::pipe2(outPipe, O_CLOEXEC) != 0 ||
                        ::pipe2(errPipe, O_CLOEXEC) != 0) {
                        throw std::runtime_error("pipe2 failed launching RABBITLASTZ_BATCH_PIPE");
                    }

                    const ChunkJob &firstJob = jobs[grp.jobIndices[0]];
                    std::vector<std::string> lzCmd = {
                        bins.lastzBin,
                        grp.chunkAPath + "[multiple][nameparse=darkspace]",
                        firstJob.chunkBPath + "[nameparse=darkspace]",
                        "--threads=" + std::to_string(sock.numThreads),
                        "--format=paf:wfmash"
                    };
                    lzCmd.insert(lzCmd.end(), grp.lzArgs.begin(), grp.lzArgs.end());

                    pid_t pid = ::fork();
                    if (pid < 0) throw std::runtime_error("fork() failed launching rabbitlastz batch worker");
                    if (pid == 0) {
                        if (!sock.cpus.empty()) {
                            cpu_set_t cs;
                            CPU_ZERO(&cs);
                            for (int c : sock.cpus) {
                                if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
                            }
                            (void)::sched_setaffinity(0, sizeof(cs), &cs);
                        }
                        ::setenv("RABBITLASTZ_BATCH_PIPE", "1", 1);
                        ::setenv("RABBITLASTZ_SHM_CACHE", "0", 1);
                        ::close(inPipe[1]);
                        ::dup2(inPipe[0], STDIN_FILENO);
                        ::close(inPipe[0]);
                        ::close(outPipe[0]);
                        ::dup2(outPipe[1], STDOUT_FILENO);
                        ::close(outPipe[1]);
                        ::close(errPipe[0]);
                        ::dup2(errPipe[1], STDERR_FILENO);
                        ::close(errPipe[1]);

                        std::vector<char *> cargs;
                        cargs.reserve(lzCmd.size() + 1);
                        for (const auto &s : lzCmd) cargs.push_back(const_cast<char *>(s.c_str()));
                        cargs.push_back(nullptr);
                        ::execv(lzCmd[0].c_str(), cargs.data());
                        ::_exit(127);
                    }

                    ::close(inPipe[0]);
                    ::close(outPipe[1]);
                    ::close(errPipe[1]);

                    std::string errBytes;
                    std::thread errThread([fd = errPipe[0], &errBytes]() {
                        char buf[16384];
                        for (;;) {
                            ssize_t r = ::read(fd, buf, sizeof(buf));
                            if (r < 0) {
                                if (errno == EINTR) continue;
                                break;
                            }
                            if (r == 0) break;
                            errBytes.append(buf, static_cast<size_t>(r));
                        }
                        ::close(fd);
                    });

                    std::string rawPaf;
                    const int paffyThreads = std::max(1, std::min(18, sock.numThreads));
                    bool ioFailed = false;
                    std::string ioErrMsg;

                    for (size_t k = 0; k < grp.jobIndices.size(); ++k) {
                        const ChunkJob &cj = jobs[grp.jobIndices[k]];
                        if (k > 0) {
                            std::string nextLine = cj.chunkBPath + "[nameparse=darkspace]\n";
                            if (!writePipeExact(inPipe[1], nextLine.data(), nextLine.size())) {
                                ioFailed = true;
                                ioErrMsg = "Failed writing next query spec to rabbitlastz batch pipe";
                                break;
                            }
                        }

                        uint64_t pktHdr[2] = {0, 0};
                        if (!readPipeExact(outPipe[0], pktHdr, sizeof(pktHdr)) ||
                            pktHdr[0] != 0x524C5A5041463031ULL) {
                            ioFailed = true;
                            ioErrMsg = "Invalid or truncated packet header from rabbitlastz batch pipe";
                            break;
                        }
                        const size_t pafLen = static_cast<size_t>(pktHdr[1]);
                        rawPaf.resize(pafLen);
                        if (pafLen > 0 && !readPipeExact(outPipe[0], &rawPaf[0], pafLen)) {
                            ioFailed = true;
                            ioErrMsg = "Truncated PAF payload from rabbitlastz batch pipe";
                            break;
                        }

                        if (pafLen > 0) {
                            RcPaffySeqMap *queryMap = nullptr;
                            if (alignMode != RC_PAFFY_NO_ALIGN && cj.chunkBPath != grp.chunkAPath) {
                                queryMap = rc_paffy_seqmap_load_fasta(cj.chunkBPath.c_str());
                                if (!queryMap) {
                                    ioFailed = true;
                                    ioErrMsg = "Failed loading query FASTA for left_align: " + cj.chunkBPath;
                                    break;
                                }
                            }
                            struct QGuard {
                                RcPaffySeqMap *m;
                                ~QGuard() { if (m) rc_paffy_seqmap_destroy(m); }
                            } qGuard{queryMap};

                            char *outBuf = nullptr;
                            size_t outLen = 0;
                            int rc = rc_paffy_left_align_dechunk_mem(
                                rawPaf.data(), rawPaf.size(),
                                targetMap,
                                (cj.chunkBPath == grp.chunkAPath) ? targetMap : queryMap,
                                alignMode,
                                /*dechunk_query=*/true,
                                /*dechunk_target=*/true,
                                paffyThreads,
                                &outBuf, &outLen);
                            if (rc != 0) {
                                std::free(outBuf);
                                ioFailed = true;
                                ioErrMsg = "rc_paffy_left_align_dechunk_mem failed (rc=" + std::to_string(rc) + ")";
                                break;
                            }
                            std::string finalPaf;
                            if (outBuf && outLen > 0) finalPaf.assign(outBuf, outLen);
                            std::free(outBuf);
                            runnablePairs[cj.ownerIdx].dechunkedPieces[cj.pieceSlot] = std::move(finalPaf);
                        } else {
                            runnablePairs[cj.ownerIdx].dechunkedPieces[cj.pieceSlot].clear();
                        }
                    }

                    if (!ioFailed) {
                        (void)writePipeExact(inPipe[1], "QUIT\n", 5);
                    }
                    ::close(inPipe[1]);
                    ::close(outPipe[0]);
                    errThread.join();

                    int status = 0;
                    ::waitpid(pid, &status, 0);
                    int rc = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
                    if (ioFailed || rc != 0) {
                        std::ostringstream oss;
                        oss << (ioFailed ? ioErrMsg : "rabbitlastz batch worker failed")
                            << " (rc=" << rc << ", target=" << grp.chunkAPath << ")";
                        if (!errBytes.empty()) oss << "\nSTDERR:\n" << errBytes;
                        throw std::runtime_error(oss.str());
                    }
                };

                auto socketCoordFn = [&](size_t sockIdx) {
                    const CpuSocketInfo &sock = execSockets[sockIdx];
                    for (;;) {
                        size_t gi = nextGroup.fetch_add(1);
                        if (gi >= groups.size()) break;
                        {
                            std::lock_guard<std::mutex> lk(errMutex);
                            if (!workerErr.empty()) return;
                        }
                        try {
                            runOneGroupOnSocket(groups[gi], sock);
                        } catch (const std::exception &e) {
                            std::lock_guard<std::mutex> lk(errMutex);
                            if (workerErr.empty()) workerErr = e.what();
                            return;
                        }
                    }
                };

                if (execSockets.size() == 1) {
                    socketCoordFn(0);
                } else {
                    std::vector<std::thread> pool;
                    pool.reserve(execSockets.size());
                    for (size_t s = 0; s < execSockets.size(); ++s) pool.emplace_back(socketCoordFn, s);
                    for (auto &th : pool) th.join();
                }

                if (!workerErr.empty()) throw std::runtime_error(workerErr);
                logProgress("Alignment wave (" + std::to_string(nJobs) + " chunk-pairs, " +
                            std::to_string(groups.size()) + " target batches) done in " +
                            std::to_string(nowSec() - tWave0) + "s");
            }

            /* Harvest finished PairBatchOwners and advance trimIngroups cascades! */
            for (auto &ow : runnablePairs) {
                size_t totalLen = 0;
                for (const auto &pc : ow.dechunkedPieces) totalLen += pc.size();
                std::string combined;
                combined.reserve(totalLen);
                for (auto &pc : ow.dechunkedPieces) {
                    combined += pc;
                    pc.clear();
                }

                auto &st = ancStates[ow.ancIdx];
                const auto &sp = plan.subproblemsPostOrder[ow.ancIdx];

                if (ow.isIngroupPair) {
                    st.ingroupPairPafs[ow.slotIdx] = std::move(combined);
                    st.ingroupPairDone[ow.slotIdx] = true;
                } else {
                    auto &oc = st.ogChains[ow.slotIdx];
                    if (config.trimIngroups) {
                        /* Apply `ogStage` passes of `paffy dechunk --query` to map nested subseq coords back to full ingroup! */
                        std::string mappedToOrig = combined;
                        for (size_t d = 0; d < ow.ogStage && !mappedToOrig.empty(); ++d) {
                            mappedToOrig = dechunkQueryOnlyMem(mappedToOrig, std::min(16, totalCores));
                        }
                        oc.stageDechunkedPafs.push_back(std::move(mappedToOrig));
                        oc.inFlight = false;
                        ++oc.nextOgIdx;

                        if (oc.nextOgIdx < sp.outgroups.size()) {
                            /* Extract remaining unaligned intervals on `oc.curQueryFasta` (`combined` is in curQueryFasta coords!) */
                            fs::path trimDir = stageRoot / ("trim_ig_" + sp.eventName + "_" + oc.ingroupName + "_" + std::to_string(oc.nextOgIdx));
                            fs::create_directories(trimDir);
                            fs::path pafTmp = trimDir / "aln.paf";
                            writeBytesToFile(pafTmp.string(), combined.data(), combined.size());
                            SubprocResult bedRes = runSubprocess({
                                bins.paffyBin, "to_bed",
                                "--excludeAligned", "--binary",
                                "--minSize", std::to_string(config.trimMinSize),
                                "-i", pafTmp.string(),
                                "--queryFastaFile", oc.curQueryFasta,
                                "--logLevel", "CRITICAL"
                            });
                            fs::path bedTmp = trimDir / "unaligned.bed";
                            writeBytesToFile(bedTmp.string(), bedRes.stdoutBytes.data(), bedRes.stdoutBytes.size());
                            fs::path subFa = trimDir / "subseq.fa";
                            runSubprocess({
                                bins.faffyBin, "extract",
                                "-i", bedTmp.string(),
                                oc.curQueryFasta,
                                "--flank", std::to_string(config.trimFlanking),
                                "--logLevel", "CRITICAL"
                            }, "", {}, nullptr, subFa.string());
                            fs::remove(pafTmp);
                            fs::remove(bedTmp);

                            if (fs::file_size(subFa) == 0) {
                                oc.exhausted = true;
                            } else {
                                oc.curQueryFasta = subFa.string();
                            }
                        }
                    } else {
                        oc.stageDechunkedPafs.push_back(std::move(combined));
                    }
                }
            }
            /* Loop immediately to launch any next-stage `trimIngroups` outgroup pairs before consolidating! */
            continue;
        }

        /* C. Find all ancestors whose alignments are 100% complete and reconstruct (up to 2 sibling ancestors concurrently across NUMA sockets!) */
        std::vector<size_t> readyAncs;
        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            const auto &st = ancStates[ai];
            if (st.consolidatedDone) continue;

            bool allIgDone = std::all_of(st.ingroupPairDone.begin(), st.ingroupPairDone.end(), [](bool v) { return v; });
            if (!allIgDone) continue;

            bool allOgDone = true;
            for (const auto &oc : st.ogChains) {
                if (!sp.outgroups.empty() && !oc.exhausted && oc.nextOgIdx < sp.outgroups.size()) {
                    allOgDone = false;
                    break;
                }
                if (oc.inFlight) {
                    allOgDone = false;
                    break;
                }
            }
            if (allOgDone) readyAncs.push_back(ai);
        }

        if (readyAncs.empty()) {
            throw std::runtime_error("Internal DAG deadlock: no runnable alignments or ancestors found");
        }

        auto estimateAncestorRamBytes = [&](size_t ai) -> uint64_t {
            const auto &sp = plan.subproblemsPostOrder[ai];
            uint64_t seqSum = 0;
            for (const auto &ig : sp.ingroups) {
                auto it = genomeFileBytes.find(ig);
                if (it != genomeFileBytes.end()) seqSum += it->second;
            }
            for (const auto &og : sp.outgroups) {
                auto it = genomeFileBytes.find(og);
                if (it != genomeFileBytes.end()) seqSum += it->second;
            }
            return seqSum * 13ULL + (2ULL << 30);
        };

        bool runTwoConcurrent = false;
        if (readyAncs.size() >= 2 && totalCores >= 8 && consCores >= 8) {
            uint64_t availRam = queryMemAvailableBytes();
            uint64_t needRam  = estimateAncestorRamBytes(readyAncs[0]) +
                                estimateAncestorRamBytes(readyAncs[1]) +
                                (16ULL << 30);
            if (needRam <= availRam) {
                runTwoConcurrent = true;
            }
        }

        const size_t batchAncCount = runTwoConcurrent ? 2u : 1u;
        std::vector<CpuSocketInfo> ancSlots(batchAncCount);
        if (batchAncCount == 2u) {
            if (sockets.size() >= 2) {
                ancSlots[0] = sockets[0];
                ancSlots[1] = sockets[1];
                ancSlots[0].numThreads = std::max(1, std::min(ancSlots[0].numThreads, consCores / 2));
                ancSlots[1].numThreads = std::max(1, std::min(ancSlots[1].numThreads, consCores - ancSlots[0].numThreads));
            } else {
                ancSlots[0] = CpuSocketInfo{0, consCores / 2, {}};
                ancSlots[1] = CpuSocketInfo{0, consCores - consCores / 2, {}};
            }
        } else {
            ancSlots[0] = CpuSocketInfo{0, consCores, {}};
        }

        std::mutex chainOmpMutex;
        std::mutex logMutex;

        auto buildOneAncestorFn = [&](size_t slotIdx, size_t ai, double *outElapsed) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            const CpuSocketInfo &slot = ancSlots[slotIdx];
            const std::vector<int> *pinPtr = slot.cpus.empty() ? nullptr : &slot.cpus;
            const double tAnc0 = nowSec();

            {
                std::lock_guard<std::mutex> lk(logMutex);
                logProgress("Reconstructing ancestor " + sp.eventName + " (" +
                            std::to_string(completedAncestors + slotIdx + 1) + "/" + std::to_string(nAnc) +
                            ", ingroups=" + std::to_string(sp.ingroups.size()) +
                            ", outgroups=" + std::to_string(sp.outgroups.size()) +
                            ", consCores=" + std::to_string(slot.numThreads) +
                            (batchAncCount == 2u ? (", socket=" + std::to_string(slot.nodeId)) : "") + ")...");
            }

            /* Finalize per-ingroup outgroup PAFs (invert if trimIngroups=1) */
            std::vector<std::string> ogPafBuffers;
            for (auto &oc : st.ogChains) {
                if (oc.stageDechunkedPafs.empty()) continue;
                size_t sz = 0;
                for (const auto &s : oc.stageDechunkedPafs) sz += s.size();
                std::string mergedOg;
                mergedOg.reserve(sz);
                for (auto &s : oc.stageDechunkedPafs) {
                    mergedOg += s;
                    s.clear();
                }
                oc.stageDechunkedPafs.clear();
                if (config.trimIngroups && !mergedOg.empty()) {
                    mergedOg = runSubprocess({bins.paffyBin, "invert"}, "", {}, &mergedOg, "", false, true, pinPtr).stdoutBytes;
                }
                ogPafBuffers.push_back(std::move(mergedOg));
            }

            /* Run chaining (`chain_alignments_splitting_ingroups_and_outgroups` or `chain_alignments`).
             * Serialize the brief (~2s) OpenMP chaining step at full totalCores to avoid nested libgomp pools! */
            fs::path ancDir = stageRoot / ("anc_" + sp.eventName);
            fs::create_directories(ancDir);

            std::string chainedFinalPaf;
            const bool pairSecs = config.useMultifurcationPairSecondaries(sp.ingroups.size()) &&
                                  !config.outputSecondaryAlignments;

            {
                std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                if (config.pickIngroupPrimarySeparately) {
                    std::vector<std::string> pairSecondaryBufs;
                    if (pairSecs) {
                        std::vector<size_t> order(sp.ingroupPairs.size());
                        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
                        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
                            if (sp.ingroupPairs[a].distance != sp.ingroupPairs[b].distance) {
                                return sp.ingroupPairs[a].distance < sp.ingroupPairs[b].distance;
                            }
                            std::string na = sp.eventName + "-" + sp.ingroupPairs[a].eventA + "_vs_" + sp.ingroupPairs[a].eventB;
                            std::string nb = sp.eventName + "-" + sp.ingroupPairs[b].eventA + "_vs_" + sp.ingroupPairs[b].eventB;
                            return na < nb;
                        });
                        for (size_t idx : order) {
                            pairSecondaryBufs.push_back(runChainAlignmentsGroup(
                                {st.ingroupPairPafs[idx]}, true, config, bins, ancDir,
                                "pairsec_" + std::to_string(idx), totalCores));
                        }
                    }

                    std::string chainedIg = runChainAlignmentsGroup(
                        st.ingroupPairPafs, /*includeInverted=*/true, config, bins, ancDir, "ig", totalCores);
                    std::string chainedOg = runChainAlignmentsGroup(
                        ogPafBuffers, /*includeInverted=*/false, config, bins, ancDir, "og", totalCores);

                    for (auto &s : st.ingroupPairPafs) { s.clear(); s.shrink_to_fit(); }
                    ogPafBuffers.clear();

                    chainedFinalPaf.reserve(chainedIg.size() + chainedOg.size());
                    chainedFinalPaf += chainedIg;
                    chainedFinalPaf += chainedOg;
                    chainedIg.clear();
                    chainedOg.clear();

                    if (!pairSecondaryBufs.empty()) {
                        std::unordered_set<std::string> seenKeys;
                        {
                            const char *p = chainedFinalPaf.data();
                            const char *end = p + chainedFinalPaf.size();
                            while (p < end) {
                                const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
                                const char *le = nl ? nl : end;
                                if (le > p) seenKeys.insert(extractPafDedupeKey(p, static_cast<size_t>(le - p)));
                                p = nl ? (nl + 1) : end;
                            }
                        }
                        for (const auto &secBuf : pairSecondaryBufs) {
                            const char *p = secBuf.data();
                            const char *end = p + secBuf.size();
                            while (p < end) {
                                const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
                                const char *le = nl ? nl : end;
                                size_t len = static_cast<size_t>(le - p);
                                if (len > 0 && seenKeys.insert(extractPafDedupeKey(p, len)).second) {
                                    std::string ln(p, len);
                                    size_t tpPos = ln.find("\ttp:A:");
                                    if (tpPos != std::string::npos && tpPos + 6 < ln.size()) {
                                        ln[tpPos + 6] = 'S';
                                    } else {
                                        ln += "\ttp:A:S";
                                    }
                                    ln.push_back('\n');
                                    chainedFinalPaf += ln;
                                }
                                p = nl ? (nl + 1) : end;
                            }
                        }
                    }
                } else {
                    std::vector<std::string> allBufs = std::move(st.ingroupPairPafs);
                    for (auto &b : ogPafBuffers) allBufs.push_back(std::move(b));
                    chainedFinalPaf = runChainAlignmentsGroup(
                        allBufs, /*includeInverted=*/true, config, bins, ancDir, "all", totalCores);
                }
            }

            std::unordered_map<std::string, std::string> subSeqMap;
            for (const auto &ig : sp.ingroups) subSeqMap[ig] = readyFasta.at(ig);
            for (const auto &og : sp.outgroups) subSeqMap[og] = readyFasta.at(og);

            if (!sp.outgroups.empty() && config.trimOutgroups) {
                fs::path untrimmedPaf = ancDir / "untrimmed.paf";
                writeBytesToFile(untrimmedPaf.string(), chainedFinalPaf.data(), chainedFinalPaf.size());
                chainedFinalPaf.clear();

                fs::path covBed = ancDir / "og_cov.bed";
                runSubprocess({
                    bins.paffyBin, "to_bed",
                    "--binary", "--excludeUnaligned", "--includeInverted",
                    "-i", untrimmedPaf.string(),
                    "--logLevel", "CRITICAL"
                }, "", {}, nullptr, covBed.string(), false, true, pinPtr);

                std::vector<std::string> trimmedOgFiles;
                for (size_t oi = 0; oi < sp.outgroups.size(); ++oi) {
                    const std::string &ogName = sp.outgroups[oi];
                    fs::path tOg = ancDir / ("og_" + std::to_string(oi) + ".trim.fa");
                    runSubprocess({
                        bins.faffyBin, "extract",
                        "-i", covBed.string(),
                        subSeqMap.at(ogName),
                        "--skipMissing", "--minSize", "1",
                        "--flank", std::to_string(config.trimOutgroupFlanking),
                        "--logLevel", "CRITICAL"
                    }, "", {}, nullptr, tOg.string(), false, true, pinPtr);
                    subSeqMap[ogName] = tOg.string();
                    trimmedOgFiles.push_back(tOg.string());
                }

                std::vector<std::string> upCmd = {
                    bins.paffyBin, "upconvert",
                    "-i", untrimmedPaf.string(),
                    "--logLevel", "CRITICAL"
                };
                upCmd.insert(upCmd.end(), trimmedOgFiles.begin(), trimmedOgFiles.end());
                chainedFinalPaf = runSubprocess(upCmd, "", {}, nullptr, "", false, true, pinPtr).stdoutBytes;
                fs::remove(untrimmedPaf);
                fs::remove(covBed);
            }

            fs::path primPaf = ancDir / (sp.eventName + "_primary.paf");
            fs::path secPaf  = ancDir / (sp.eventName + "_secondary.paf");
            fs::path conPaf  = ancDir / (sp.eventName + "_constraint.paf");
            const bool useSec = config.outputSecondaryAlignments ||
                                config.useMultifurcationPairSecondaries(sp.ingroups.size());
            bool hasConstraints = false;
            {
                FILE *fpPrim = std::fopen(primPaf.c_str(), "wb");
                FILE *fpSec  = useSec ? std::fopen(secPaf.c_str(), "wb") : nullptr;
                FILE *fpCon  = nullptr;

                const char *p = chainedFinalPaf.data();
                const char *end = p + chainedFinalPaf.size();
                while (p < end) {
                    const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
                    const char *le = nl ? (nl + 1) : end;
                    size_t len = static_cast<size_t>(le - p);
                    std::string_view sv(p, len);

                    bool isSec = (sv.find("tp:A:S") != std::string_view::npos);
                    bool isCon = (sv.find("\tct:i:1\t") != std::string_view::npos ||
                                  sv.find("\tct:i:1\n") != std::string_view::npos ||
                                  sv.find("\tct:i:1\r") != std::string_view::npos);
                    if (isCon) {
                        if (!fpCon) fpCon = std::fopen(conPaf.c_str(), "wb");
                        std::fwrite(p, 1, len, fpCon);
                        hasConstraints = true;
                    } else if (isSec) {
                        if (fpSec) std::fwrite(p, 1, len, fpSec);
                    } else {
                        std::fwrite(p, 1, len, fpPrim);
                    }
                    p = le;
                }
                std::fclose(fpPrim);
                if (fpSec) std::fclose(fpSec);
                if (fpCon) std::fclose(fpCon);
            }
            chainedFinalPaf.clear();
            chainedFinalPaf.shrink_to_fit();

            uint64_t maxGBytes = 0;
            for (const auto &kv : subSeqMap) {
                std::error_code ec;
                uint64_t b = fs::file_size(kv.second, ec);
                if (b > maxGBytes) maxGBytes = b;
            }
            fs::path ancCfg = ancDir / (sp.eventName + ".config.xml");
            std::string cfgXml = config.buildAncestorConfigXml(
                static_cast<int>(sp.ingroups.size()), sp.ingroupMaxTwoBranchDivergence, maxGBytes);
            writeBytesToFile(ancCfg.string(), cfgXml.data(), cfgXml.size());

            fs::path ancSeqFile = ancDir / (sp.eventName + ".seqfile");
            {
                std::ostringstream sfs;
                sfs << sp.scaledSpanningNewick << "\n";
                for (const auto &ig : sp.ingroups) sfs << ig << "\t" << subSeqMap.at(ig) << "\n";
                for (const auto &og : sp.outgroups) sfs << og << "\t" << subSeqMap.at(og) << "\n";
                std::string sfText = sfs.str();
                writeBytesToFile(ancSeqFile.string(), sfText.data(), sfText.size());
            }

            st.c2hPath   = stageRoot / "hal_parts" / (sp.eventName + ".c2h");
            st.c2hFaPath = stageRoot / "hal_parts" / (sp.eventName + ".c2h.fa");
            st.refFaPath = stageRoot / "refs" / (sp.eventName + ".ref.fa");
            st.halNwPath = stageRoot / "hal_parts" / (sp.eventName + ".nw");
            fs::create_directories(st.c2hPath.parent_path());
            fs::create_directories(st.refFaPath.parent_path());
            writeBytesToFile(st.halNwPath.string(),
                             sp.unscaledHalSubtreeNewick.data(), sp.unscaledHalSubtreeNewick.size());

            std::string ogSpaceSep;
            for (size_t i = 0; i < sp.outgroups.size(); ++i) {
                if (i > 0) ogSpaceSep.push_back(' ');
                ogSpaceSep += sp.outgroups[i];
            }

            std::vector<std::string> consCmd = {
                bins.consolidatedBin,
                "--seqFile", ancSeqFile.string(),
                "--logLevel", "CRITICAL",
                "--alignments", primPaf.string(),
                "--params", ancCfg.string(),
                "--outputFile", st.c2hPath.string(),
                "--outputHalFastaFile", st.c2hFaPath.string(),
                "--outputReferenceFile", st.refFaPath.string(),
                "--outgroupEvents", ogSpaceSep,
                "--referenceEvent", sp.eventName,
                "--threads", std::to_string(slot.numThreads)
            };
            if (useSec) {
                consCmd.push_back("--secondaryAlignments");
                consCmd.push_back(secPaf.string());
            }
            if (hasConstraints) {
                consCmd.push_back("--constraintAlignments");
                consCmd.push_back(conPaf.string());
            }

            runSubprocess(consCmd, ancDir.string(), {}, nullptr, "", false, true, pinPtr);
            fs::remove_all(ancDir);
            *outElapsed = nowSec() - tAnc0;
        };

        double ancElapsed[2] = {0.0, 0.0};
        if (batchAncCount == 1u) {
            buildOneAncestorFn(0, readyAncs[0], &ancElapsed[0]);
        } else {
            std::string ancErr0, ancErr1;
            std::thread th0([&]() {
                try { buildOneAncestorFn(0, readyAncs[0], &ancElapsed[0]); }
                catch (const std::exception &e) { ancErr0 = e.what(); }
            });
            std::thread th1([&]() {
                try { buildOneAncestorFn(1, readyAncs[1], &ancElapsed[1]); }
                catch (const std::exception &e) { ancErr1 = e.what(); }
            });
            th0.join();
            th1.join();
            if (!ancErr0.empty()) throw std::runtime_error(ancErr0);
            if (!ancErr1.empty()) throw std::runtime_error(ancErr1);
        }

        for (size_t s = 0; s < batchAncCount; ++s) {
            size_t ai = readyAncs[s];
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            readyFasta[sp.eventName]      = st.refFaPath.string();
            genomeFileBytes[sp.eventName] = fs::file_size(st.refFaPath);
            st.consolidatedDone           = true;
            ++completedAncestors;
            ++stats.totalAncestorsBuilt;
            logProgress("Ancestor " + sp.eventName + " (" + std::to_string(completedAncestors) + "/" +
                        std::to_string(nAnc) + ") completed in " + std::to_string(ancElapsed[s]) + "s");
        }
    }
    stats.alignAndConsSeconds = nowSec() - tDag0;

    /* 4. Single-pass in-memory CHAL0001 assembly + metadata + optional validation! */
    const double tHal0 = nowSec();
    {
        fs::path outHal(opts.outputHalPath);
        if (outHal.has_parent_path()) {
            fs::create_directories(outHal.parent_path());
        }

        chal::ChalAlignment finalAln;
        for (size_t poIdx : plan.bfsOrderIndices) {
            const auto &sp = plan.subproblemsPostOrder[poIdx];
            const auto &st = ancStates[poIdx];
            chal::appendCactusSubtree(finalAln,
                                      st.c2hPath.string(),
                                      st.c2hFaPath.string(),
                                      st.halNwPath.string(),
                                      sp.outgroups,
                                      totalCores);
            /* Free c2h disk/shm space immediately after importing into finalAln */
            fs::remove(st.c2hPath);
            fs::remove(st.c2hFaPath);
        }

        finalAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
        finalAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
        finalAln.save(opts.outputHalPath, /*updateInPlace=*/false, totalCores, /*zstdLevel=*/3);
    }

    if (opts.validateHal) {
        validateChalGenomes(opts.outputHalPath, leafInfos, totalCores);
    }
    stats.halExportSeconds = nowSec() - tHal0;
    stats.totalWallSeconds = nowSec() - tStart;

    if (!opts.logFilePath.empty()) {
        std::ofstream lf(opts.logFilePath, std::ios::out | std::ios::app);
        lf << "[rabbit-cactus] Finished " << stats.totalAncestorsBuilt << " ancestors ("
           << stats.totalChunkPairsAligned << " chunk pairs) in " << stats.totalWallSeconds << "s "
           << "(plan=" << stats.planSeconds << "s, pp=" << stats.preprocessSeconds
           << "s, dag=" << stats.alignAndConsSeconds << "s, hal=" << stats.halExportSeconds << "s)\n";
    }
    return stats;
}

} // namespace rc_engine
