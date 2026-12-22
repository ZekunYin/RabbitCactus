#include "rc_dag_scheduler.h"

#include "../../include/rc_core/rc_lastz_api.h"
#include "../../include/rc_core/rc_paffy_api.h"
#include "../chal/chal_format.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <omp.h>
#include <sched.h>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/socket.h>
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
                                   const std::vector<int> *pinCpus = nullptr,
                                   const std::vector<int> *inheritFds = nullptr) {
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
        if (inheritFds) {
            for (int fd : *inheritFds) {
                if (fd >= 0) (void)::fcntl(fd, F_SETFD, 0);
            }
        }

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
    if (inheritFds) {
        for (int fd : *inheritFds) {
            if (fd >= 0) ::close(fd);
        }
    }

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
    int              nodeId        = 0;
    int              numThreads    = 1; /* Physical cores assigned on this socket (used by BAR/paffy/consolidated) */
    int              numSmtThreads = 1; /* Active LASTZ threads on those cores (= numThreads unless SMT opted in) */
    std::vector<int> cpus;              /* 1 primary logical CPU per physical core */
    std::vector<int> hwSmtCpus;         /* All hardware logical CPUs (physical + SMT siblings) of those physical cores */
    std::vector<int> smtCpus;           /* Active LASTZ CPUs (= cpus by default; = hwSmtCpus if SMT opted in) */
    std::vector<int> halfSmtCpus[2];    /* Disjoint half-socket core sets (physical by default; SMT if opted in) */
    int              halfSmtThreads[2] = {0, 0};
};

static bool isSmtOptIn(const char *specificEnv) {
    if (specificEnv) {
        if (const char *v = std::getenv(specificEnv); v && v[0] != '\0') {
            return std::atoi(v) != 0;
        }
    }
    if (const char *g = std::getenv("RC_ENABLE_SMT"); g && g[0] != '\0') {
        return std::atoi(g) != 0;
    }
    return false; /* Default OFF: physical cores only (auto-detected via sysfs topology) */
}

static int readCpuTopologyCoreId(int cpu) {
    std::ifstream ifs("/sys/devices/system/cpu/cpu" + std::to_string(cpu) + "/topology/core_id");
    int cid = cpu;
    if (ifs >> cid) return cid;
    return cpu;
}

static std::vector<CpuSocketInfo> discoverNumaSockets(int totalCores) {
    cpu_set_t allowed;
    CPU_ZERO(&allowed);
    std::vector<int> activeCpus;
    if (::sched_getaffinity(0, sizeof(allowed), &allowed) == 0) {
        for (int c = 0; c < CPU_SETSIZE; ++c) {
            if (CPU_ISSET(c, &allowed)) activeCpus.push_back(c);
        }
    }

    struct NodeCoreGroup {
        int nodeId = 0;
        std::vector<std::pair<int, std::vector<int>>> cores; /* (core_id, sorted logical CPUs) */
    };

    std::vector<NodeCoreGroup> nodeBuckets;
    for (int c : activeCpus) {
        int foundNode = 0;
        for (int n = 0; n < 16; ++n) {
            std::error_code ec;
            if (fs::exists("/sys/devices/system/node/node" + std::to_string(n) + "/cpu" + std::to_string(c), ec)) {
                foundNode = n;
                break;
            }
        }
        int cid = readCpuTopologyCoreId(c);
        NodeCoreGroup *ng = nullptr;
        for (auto &nb : nodeBuckets) {
            if (nb.nodeId == foundNode) {
                ng = &nb;
                break;
            }
        }
        if (!ng) {
            nodeBuckets.push_back(NodeCoreGroup{foundNode, {}});
            ng = &nodeBuckets.back();
        }
        bool placedCore = false;
        for (auto &cg : ng->cores) {
            if (cg.first == cid) {
                cg.second.push_back(c);
                placedCore = true;
                break;
            }
        }
        if (!placedCore) {
            ng->cores.push_back({cid, {c}});
        }
    }
    std::sort(nodeBuckets.begin(), nodeBuckets.end(), [](const auto &a, const auto &b) {
        return a.nodeId < b.nodeId;
    });
    size_t totPhysAvail = 0;
    for (auto &nb : nodeBuckets) {
        std::sort(nb.cores.begin(), nb.cores.end(), [](const auto &a, const auto &b) {
            return a.first < b.first;
        });
        for (auto &cg : nb.cores) {
            std::sort(cg.second.begin(), cg.second.end());
        }
        totPhysAvail += nb.cores.size();
    }

    const bool useSmtOptIn = isSmtOptIn("RC_LASTZ_SMT");

    auto buildSockFromCores = [&](int nodeId,
                                  const std::vector<std::pair<int, std::vector<int>>> &coreVec,
                                  int wantPhys) -> CpuSocketInfo {
        CpuSocketInfo info{};
        info.nodeId = nodeId;
        const int takeCores = std::max(1, std::min<int>(wantPhys, static_cast<int>(coreVec.size())));
        const bool useSmt = useSmtOptIn;

        for (int i = 0; i < takeCores && i < static_cast<int>(coreVec.size()); ++i) {
            const auto &sibs = coreVec[static_cast<size_t>(i)].second;
            if (!sibs.empty()) info.cpus.push_back(sibs[0]);
            for (int lc : sibs) {
                if (static_cast<int>(info.hwSmtCpus.size()) < 128) info.hwSmtCpus.push_back(lc);
            }
            if (useSmt) {
                for (int lc : sibs) {
                    if (static_cast<int>(info.smtCpus.size()) < 128) info.smtCpus.push_back(lc);
                }
            } else if (!sibs.empty()) {
                if (static_cast<int>(info.smtCpus.size()) < 128) info.smtCpus.push_back(sibs[0]);
            }
        }
        info.numThreads    = std::max(1, std::min(128, static_cast<int>(info.cpus.empty() ? takeCores : info.cpus.size())));
        info.numSmtThreads = std::max(info.numThreads, std::min(128, static_cast<int>(info.smtCpus.size())));

        int wpsOverride = 0;
        if (const char *wpsEnv = std::getenv("RC_WORKERS_PER_SOCKET")) {
            wpsOverride = std::atoi(wpsEnv);
        }
        if (wpsOverride != 1 && (takeCores >= 18 || (wpsOverride >= 2 && takeCores >= 4))) {
            const int h0Cores = takeCores / 2;
            for (int i = 0; i < takeCores && i < static_cast<int>(coreVec.size()); ++i) {
                int halfIdx = (i < h0Cores) ? 0 : 1;
                const auto &sibs = coreVec[static_cast<size_t>(i)].second;
                if (useSmt) {
                    for (int lc : sibs) {
                        if (static_cast<int>(info.halfSmtCpus[halfIdx].size()) < 128) {
                            info.halfSmtCpus[halfIdx].push_back(lc);
                        }
                    }
                } else if (!sibs.empty()) {
                    info.halfSmtCpus[halfIdx].push_back(sibs[0]);
                }
            }
            info.halfSmtThreads[0] = static_cast<int>(info.halfSmtCpus[0].size());
            info.halfSmtThreads[1] = static_cast<int>(info.halfSmtCpus[1].size());
        }
        return info;
    };

    std::vector<CpuSocketInfo> sockets;
    if (nodeBuckets.size() >= 2 && totalCores >= static_cast<int>(nodeBuckets.size()) * 2) {
        const int nSock    = static_cast<int>(nodeBuckets.size());
        const int physPool = std::min(totalCores, static_cast<int>(totPhysAvail));
        const int baseP    = physPool / nSock;
        const int remP     = physPool % nSock;
        for (int s = 0; s < nSock; ++s) {
            int wantP = baseP + (s < remP ? 1 : 0);
            sockets.push_back(buildSockFromCores(
                nodeBuckets[static_cast<size_t>(s)].nodeId,
                nodeBuckets[static_cast<size_t>(s)].cores,
                wantP));
        }
    } else if (!nodeBuckets.empty()) {
        const char *synthEnv = std::getenv("RC_SYNTH_SOCKETS");
        const int synthSocks = synthEnv ? std::atoi(synthEnv) : 0;
        const auto &allCores = nodeBuckets[0].cores;
        const int wantP = std::min(totalCores, static_cast<int>(allCores.size()));
        if (synthSocks >= 2 && wantP >= synthSocks * 2) {
            for (int s = 0; s < synthSocks; ++s) {
                const size_t b = (allCores.size() * static_cast<size_t>(s)) / static_cast<size_t>(synthSocks);
                const size_t e = (allCores.size() * static_cast<size_t>(s + 1)) / static_cast<size_t>(synthSocks);
                std::vector<std::pair<int, std::vector<int>>> subVec(
                    allCores.begin() + static_cast<std::ptrdiff_t>(b),
                    allCores.begin() + static_cast<std::ptrdiff_t>(e));
                const int subWant = (wantP / synthSocks) + (s < (wantP % synthSocks) ? 1 : 0);
                sockets.push_back(buildSockFromCores(s, subVec, subWant));
            }
        } else {
            sockets.push_back(buildSockFromCores(nodeBuckets[0].nodeId, allCores, wantP));
        }
    } else {
        CpuSocketInfo fallback{};
        fallback.nodeId        = 0;
        fallback.numThreads    = std::max(1, std::min(128, totalCores));
        fallback.numSmtThreads = fallback.numThreads;
        sockets.push_back(std::move(fallback));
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

/* In-memory virtual chunked genome (exact replica of faffy chunk, zero disk/shm chunk files!) */
struct RcVirtualGenome {
    uint64_t                 genomeId = 0;
    std::string              fastaPath;
    std::vector<std::string> chunkFastas;

    std::mutex               seqMapMutex;
    std::vector<RcPaffySeqMap *> seqMaps;

    std::mutex               meterMutex;
    std::unordered_map<int, std::vector<RcLastzHitMeter *>> metersByStep;

    ~RcVirtualGenome() {
        clearCaches();
    }

    void clearCaches() {
        {
            std::lock_guard<std::mutex> lk(meterMutex);
            for (auto &kv : metersByStep) {
                for (RcLastzHitMeter *m : kv.second) {
                    if (m) rc_lastz_meter_destroy(m);
                }
            }
            metersByStep.clear();
        }
        {
            std::lock_guard<std::mutex> lk(seqMapMutex);
            for (RcPaffySeqMap *sm : seqMaps) {
                if (sm) rc_paffy_seqmap_destroy(sm);
            }
            seqMaps.clear();
        }
    }

    static std::shared_ptr<RcVirtualGenome> buildFromFastaFile(uint64_t id,
                                                               const std::string &faPath,
                                                               int64_t chunkSize,
                                                               int64_t overlapSize) {
        if (chunkSize <= overlapSize) {
            throw std::runtime_error("Invalid chunkSize <= overlapSize in RcVirtualGenome");
        }
        auto g = std::make_shared<RcVirtualGenome>();
        g->genomeId  = id;
        g->fastaPath = faPath;

        FILE *fp = std::fopen(faPath.c_str(), "rb");
        if (!fp) throw std::runtime_error("Cannot open FASTA for virtual chunking: " + faPath);

        std::string curChunk;
        bool        chunkOpen      = false;
        int64_t     chunkRemaining = 0;

        auto emitSequence = [&](const std::string &hdr, const std::string &seq) {
            const int64_t seqLen = static_cast<int64_t>(seq.size());
            for (int64_t i = 0; i < seqLen; i += chunkSize) {
                if (!chunkOpen) {
                    curChunk.clear();
                    curChunk.reserve(static_cast<size_t>(std::min<int64_t>(seqLen - i + 256, chunkSize + overlapSize + 4096)));
                    chunkRemaining = chunkSize;
                    chunkOpen      = true;
                }
                const int64_t j        = std::min<int64_t>(i + chunkSize + overlapSize, seqLen);
                const int64_t sliceLen = j - i;

                curChunk.push_back('>');
                curChunk.append(hdr);
                curChunk.push_back('|');
                curChunk.append(std::to_string(seqLen));
                curChunk.push_back('|');
                curChunk.append(std::to_string(i));
                curChunk.push_back('\n');
                curChunk.append(seq.data() + i, static_cast<size_t>(sliceLen));
                curChunk.push_back('\n');

                chunkRemaining -= sliceLen;
                if (chunkRemaining <= 0) {
                    g->chunkFastas.push_back(std::move(curChunk));
                    curChunk.clear();
                    chunkOpen = false;
                }
            }
        };

        enum { kBeforeFirst, kInHeader, kInSeq } state = kBeforeFirst;
        std::string curHdr;
        std::string curSeq;
        char buf[1 << 16];
        for (;;) {
            size_t nr = std::fread(buf, 1, sizeof(buf), fp);
            if (nr == 0) break;
            size_t idx = 0;
            while (idx < nr) {
                char c = buf[idx];
                if (state == kBeforeFirst) {
                    if (c == '>') {
                        state = kInHeader;
                        curHdr.clear();
                        curSeq.clear();
                    }
                    ++idx;
                } else if (state == kInHeader) {
                    if (c == '\n') {
                        if (!curHdr.empty() && curHdr.back() == '\r') curHdr.pop_back();
                        state = kInSeq;
                    } else {
                        curHdr.push_back(c);
                    }
                    ++idx;
                } else {
                    if (c == '>') {
                        emitSequence(curHdr, curSeq);
                        curHdr.clear();
                        curSeq.clear();
                        state = kInHeader;
                        ++idx;
                    } else if (c == '\n' || c == '\r' || c == ' ' || c == '\t') {
                        ++idx;
                    } else {
                        size_t j = idx + 1;
                        while (j < nr && buf[j] != '\n' && buf[j] != '\r' &&
                               buf[j] != ' ' && buf[j] != '\t' && buf[j] != '>') {
                            ++j;
                        }
                        curSeq.append(buf + idx, j - idx);
                        idx = j;
                    }
                }
            }
        }
        std::fclose(fp);
        if (state != kBeforeFirst) {
            if (state == kInHeader && !curHdr.empty() && curHdr.back() == '\r') curHdr.pop_back();
            emitSequence(curHdr, curSeq);
        }
        if (chunkOpen) {
            g->chunkFastas.push_back(std::move(curChunk));
            curChunk.clear();
        }
        return g;
    }

    const RcPaffySeqMap *getOrBuildSeqMap(size_t chunkIdx) {
        std::lock_guard<std::mutex> lk(seqMapMutex);
        if (seqMaps.empty()) {
            seqMaps.assign(chunkFastas.size(), nullptr);
        }
        if (!seqMaps[chunkIdx]) {
            const std::string &cb = chunkFastas[chunkIdx];
            seqMaps[chunkIdx] = rc_paffy_seqmap_from_mem(cb.data(), cb.size());
        }
        return seqMaps[chunkIdx];
    }

    const std::vector<RcLastzHitMeter *> &getOrBuildMeters(int step, int threads) {
        std::lock_guard<std::mutex> lk(meterMutex);
        auto it = metersByStep.find(step);
        if (it != metersByStep.end()) return it->second;
        auto &vec = metersByStep[step];
        const size_t nC = chunkFastas.size();
        vec.resize(nC, nullptr);
        #pragma omp parallel for num_threads(std::max(1, std::min<int>(threads, static_cast<int>(nC)))) schedule(dynamic, 1)
        for (size_t i = 0; i < nC; ++i) {
            const std::string &cb = chunkFastas[i];
            int effTgtStep = std::max(step, static_cast<int>(cb.size() / 3000000ULL));
            vec[i] = rc_lastz_meter_create_from_fasta(cb.data(), cb.size(), effTgtStep, 1, 1);
        }
        return vec;
    }
};

/* Zero-exec, zero-/dev/shm-file NUMA-pinned companion process for Socket >= 1 in-process librc_lastz */
enum CompanionCmd : uint32_t {
    kCompCmdSetTarget  = 1u,
    kCompCmdAlignQuery = 2u,
    kCompCmdDropTarget = 3u,
    kCompCmdQuit       = 4u
};

struct CompanionReqHdr {
    uint32_t cmd          = 0;
    int32_t  threads      = 1;
    int32_t  extShmMode   = 0; /* 0 = off, 1 = publish into socket shared arena, 2 = attach readonly */
    int32_t  affinityMode = 0; /* 0 = full socket smtCpus, 1 = half socket halfSmtCpus */
    uint64_t payloadLen   = 0;
    uint32_t viaShm       = 0;
    uint32_t numArgs      = 0;
    uint64_t keyLen       = 0;
};

struct CompanionBpafRespHdr {
    int32_t  status        = 0;
    uint32_t viaShm        = 0;
    uint64_t totalWireSize = 0;
    uint64_t numRecords    = 0;
    uint64_t numCigarOps   = 0;
    uint64_t numNames      = 0;
    uint64_t nameBytes     = 0;
};

static inline size_t alignUp8(size_t x) {
    return (x + 7u) & ~static_cast<size_t>(7u);
}

static size_t computeBpafWireBytes(const RcBpafBlock &b) {
    return alignUp8(b.num_records * sizeof(RcBpafRecord)) +
           alignUp8(b.num_cigar_ops * sizeof(uint32_t)) +
           alignUp8(b.num_names * sizeof(uint32_t)) +
           b.name_bytes;
}

static void packBpafToWire(const RcBpafBlock &b, uint8_t *dst) {
    size_t off = 0;
    const size_t szRec = b.num_records * sizeof(RcBpafRecord);
    if (szRec > 0) std::memcpy(dst + off, b.records, szRec);
    off += alignUp8(szRec);

    const size_t szCig = b.num_cigar_ops * sizeof(uint32_t);
    if (szCig > 0) std::memcpy(dst + off, b.cigar_pool, szCig);
    off += alignUp8(szCig);

    const size_t szNoff = b.num_names * sizeof(uint32_t);
    if (szNoff > 0) std::memcpy(dst + off, b.name_offsets, szNoff);
    off += alignUp8(szNoff);

    if (b.name_bytes > 0) std::memcpy(dst + off, b.name_arena, b.name_bytes);
}

static RcBpafBlock viewBpafFromWire(const CompanionBpafRespHdr &hdr, uint8_t *src) {
    RcBpafBlock v{};
    size_t off = 0;
    v.num_records = static_cast<size_t>(hdr.numRecords);
    v.records     = (v.num_records > 0) ? reinterpret_cast<RcBpafRecord *>(src + off) : nullptr;
    off += alignUp8(v.num_records * sizeof(RcBpafRecord));

    v.num_cigar_ops = static_cast<size_t>(hdr.numCigarOps);
    v.cigar_pool    = (v.num_cigar_ops > 0) ? reinterpret_cast<uint32_t *>(src + off) : nullptr;
    off += alignUp8(v.num_cigar_ops * sizeof(uint32_t));

    v.num_names    = static_cast<uint32_t>(hdr.numNames);
    v.name_offsets = (v.num_names > 0) ? reinterpret_cast<uint32_t *>(src + off) : nullptr;
    off += alignUp8(static_cast<size_t>(v.num_names) * sizeof(uint32_t));

    v.name_bytes = static_cast<size_t>(hdr.nameBytes);
    v.name_arena     = (v.name_bytes > 0) ? reinterpret_cast<char *>(src + off) : nullptr;
    return v;
}

static bool isKernelShmemThpEnabled() {
    std::ifstream ifs("/sys/kernel/mm/transparent_hugepage/shmem_enabled");
    std::string line;
    if (!std::getline(ifs, line)) return false;
    if (line.find("[never]") != std::string::npos || line.find("[deny]") != std::string::npos) {
        return false;
    }
    return (line.find("[always]") != std::string::npos ||
            line.find("[within_size]") != std::string::npos ||
            line.find("[advise]") != std::string::npos ||
            line.find("[force]") != std::string::npos);
}

/* Allocate a 2 MiB-aligned MAP_PRIVATE|MAP_ANONYMOUS THP arena and touch every 2 MiB page on the
 * caller's NUMA node immediately at worker startup so 100% of PMD hugepages are locked in before
 * runtime memory fragmentation. Returns nullptr on failure for graceful fallback. */
static void *allocPreTouchedPrivateThpArena(size_t capBytes) {
    const char *env = std::getenv("RC_DISABLE_PRIV_THP");
    if (env && env[0] == '1') return nullptr;
    constexpr size_t kHuge = 2ULL << 20;
    const size_t alignedCap = (capBytes + kHuge - 1ULL) & ~(kHuge - 1ULL);
    const size_t overAlloc  = alignedCap + kHuge;
    uint8_t *raw = static_cast<uint8_t *>(
        ::mmap(nullptr, overAlloc, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0));
    if (raw == MAP_FAILED) return nullptr;

    const uintptr_t addr = reinterpret_cast<uintptr_t>(raw);
    const uintptr_t alignedAddr = (addr + (kHuge - 1ULL)) & ~static_cast<uintptr_t>(kHuge - 1ULL);
    const size_t headTrim = static_cast<size_t>(alignedAddr - addr);
    const size_t tailTrim = kHuge - headTrim;
    if (headTrim > 0) (void)::munmap(raw, headTrim);
    uint8_t *base = reinterpret_cast<uint8_t *>(alignedAddr);
    if (tailTrim > 0) (void)::munmap(base + alignedCap, tailTrim);

#ifdef MADV_HUGEPAGE
    (void)::madvise(base, alignedCap, MADV_HUGEPAGE);
#endif
    // Touch one byte at the start of every 2 MiB PMD frame on the worker's pinned NUMA node
    for (size_t off = 0; off < alignedCap; off += kHuge) {
        *reinterpret_cast<volatile uint8_t *>(base + off) = 0u;
    }
    return base;
}

static void runNumaCompanionLoop(int sockFd,
                                 uint8_t *shmBuf,
                                 size_t shmCap,
                                 void *idxShmPtr,
                                 size_t idxShmCap,
                                 bool needPrivThp,
                                 const std::vector<int> &fullCpus,
                                 const std::vector<int> &halfCpus) {
    void  *privThpPtr = nullptr;
    size_t privThpCap = 0;
    if (needPrivThp && idxShmCap > 0) {
        constexpr size_t kHuge = 2ULL << 20;
        const size_t alignedCap = (idxShmCap + kHuge - 1ULL) & ~(kHuge - 1ULL);
        privThpPtr = allocPreTouchedPrivateThpArena(alignedCap);
        if (privThpPtr != nullptr) {
            privThpCap = alignedCap;
            rc_lastz_bind_private_thp_arena(privThpPtr, privThpCap);
        }
    }
    std::string         cachedKey;
    RcLastzTargetIndex *cachedIdx = nullptr;
    int                 cachedShmMode = -1;
    int                 curAffMode    = -1;
    RcBpafBlock         bpaf;
    rc_bpaf_block_init(&bpaf);
    std::string         dynBuf;

    auto applyAffinityMode = [&](int mode) {
        if (mode == curAffMode) return;
        const std::vector<int> &cp = (mode == 1 && !halfCpus.empty()) ? halfCpus : fullCpus;
        if (!cp.empty()) {
            rc_lastz_set_pool_affinity(cp.data(), static_cast<int>(cp.size()));
        }
        curAffMode = mode;
    };

    for (;;) {
        CompanionReqHdr req{};
        if (!readPipeExact(sockFd, &req, sizeof(req))) break;
        if (req.cmd == kCompCmdQuit) break;

        if (req.cmd == kCompCmdDropTarget) {
            if (cachedIdx) {
                rc_lastz_target_index_destroy(cachedIdx);
                cachedIdx = nullptr;
            }
            cachedKey.clear();
            cachedShmMode = -1;
            int32_t ack = 0;
            if (!writePipeExact(sockFd, &ack, sizeof(ack))) break;
            continue;
        }

        if (req.cmd == kCompCmdSetTarget) {
            applyAffinityMode(req.affinityMode);
            std::string key(static_cast<size_t>(req.keyLen), '\0');
            if (req.keyLen > 0 && !readPipeExact(sockFd, &key[0], key.size())) break;

            std::vector<std::string> args(req.numArgs);
            for (uint32_t i = 0; i < req.numArgs; ++i) {
                uint32_t alen = 0;
                if (!readPipeExact(sockFd, &alen, sizeof(alen))) goto out_loop;
                args[i].resize(alen);
                if (alen > 0 && !readPipeExact(sockFd, &args[i][0], alen)) goto out_loop;
            }

            const char *tPtr = nullptr;
            const size_t tLen = static_cast<size_t>(req.payloadLen);
            if (req.viaShm) {
                tPtr = reinterpret_cast<const char *>(shmBuf);
            } else {
                dynBuf.resize(tLen);
                if (tLen > 0 && !readPipeExact(sockFd, &dynBuf[0], tLen)) break;
                tPtr = dynBuf.data();
            }

            int32_t ack = 0;
            if (key != cachedKey || cachedIdx == nullptr || req.extShmMode != cachedShmMode) {
                if (cachedIdx) {
                    rc_lastz_target_index_destroy(cachedIdx);
                    cachedIdx = nullptr;
                }
                rc_lastz_bind_shared_target_arena(idxShmPtr, idxShmCap, req.extShmMode);
                std::vector<const char *> cargs;
                cargs.reserve(args.size());
                for (const auto &s : args) cargs.push_back(s.c_str());
                cachedIdx = rc_lastz_target_index_build(
                    tPtr, tLen, cargs.data(), static_cast<int>(cargs.size()), req.threads);
                if (!cachedIdx) {
                    cachedKey.clear();
                    cachedShmMode = -1;
                    ack = -1;
                } else {
                    cachedKey     = std::move(key);
                    cachedShmMode = req.extShmMode;
                }
            }
            dynBuf.clear();
            if (!writePipeExact(sockFd, &ack, sizeof(ack))) break;
        } else if (req.cmd == kCompCmdAlignQuery) {
            applyAffinityMode(req.affinityMode);
            const char *qPtr = nullptr;
            const size_t qLen = static_cast<size_t>(req.payloadLen);
            if (req.viaShm) {
                qPtr = reinterpret_cast<const char *>(shmBuf);
            } else {
                dynBuf.resize(qLen);
                if (qLen > 0 && !readPipeExact(sockFd, &dynBuf[0], qLen)) break;
                qPtr = dynBuf.data();
            }

            int rc = cachedIdx
                         ? rc_lastz_align_bpaf(cachedIdx, qPtr, qLen, req.threads, &bpaf)
                         : -2;
            dynBuf.clear();

            CompanionBpafRespHdr resp{};
            resp.status = rc;
            if (rc == 0 && bpaf.num_records > 0) {
                const size_t wireBytes = computeBpafWireBytes(bpaf);
                resp.totalWireSize = wireBytes;
                resp.numRecords    = bpaf.num_records;
                resp.numCigarOps   = bpaf.num_cigar_ops;
                resp.numNames      = bpaf.num_names;
                resp.nameBytes     = bpaf.name_bytes;
                if (wireBytes <= shmCap) {
                    resp.viaShm = 1u;
                    packBpafToWire(bpaf, shmBuf);
                    if (!writePipeExact(sockFd, &resp, sizeof(resp))) break;
                } else {
                    resp.viaShm = 0u;
                    std::vector<uint8_t> tmp(wireBytes);
                    packBpafToWire(bpaf, tmp.data());
                    if (!writePipeExact(sockFd, &resp, sizeof(resp))) break;
                    if (!writePipeExact(sockFd, tmp.data(), wireBytes)) break;
                }
            } else {
                if (!writePipeExact(sockFd, &resp, sizeof(resp))) break;
            }
        }
    }

out_loop:
    if (cachedIdx) rc_lastz_target_index_destroy(cachedIdx);
    rc_bpaf_block_free(&bpaf);
    if (privThpPtr != nullptr && privThpCap > 0) {
        rc_lastz_bind_private_thp_arena(nullptr, 0);
        (void)::munmap(privThpPtr, privThpCap);
    }
    ::close(sockFd);
}

struct NumaCompanionHandle {
    pid_t    pid    = -1;
    int      sockFd = -1;
    uint8_t *shmBuf = nullptr;
    size_t   shmCap = 0;

    void shutdown() {
        if (sockFd >= 0) {
            CompanionReqHdr q{};
            q.cmd = kCompCmdQuit;
            (void)writePipeExact(sockFd, &q, sizeof(q));
            ::close(sockFd);
            sockFd = -1;
        }
        if (pid > 0) {
            int st = 0;
            (void)::waitpid(pid, &st, 0);
            pid = -1;
        }
        if (shmBuf && shmBuf != MAP_FAILED && shmCap > 0) {
            ::munmap(shmBuf, shmCap);
            shmBuf = nullptr;
            shmCap = 0;
        }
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
        char *invBuf = nullptr;
        size_t invLen = 0;
        if (rc_paffy_invert_mem(merged.data(), merged.size(), threads, &invBuf, &invLen) != 0) {
            std::free(invBuf);
            throw std::runtime_error("rc_paffy_invert_mem failed in runChainAlignmentsGroup");
        }
        if (invBuf && invLen > 0) merged.append(invBuf, invLen);
        std::free(invBuf);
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
    /* v8-W3a: validate independent leaves concurrently (read-only check; output bytes untouched) */
    std::vector<std::pair<std::string, const PreprocessedGenomeInfo *>> work;
    for (const auto &[evName, inf] : leafInfos) {
        if (aln.getGenomeIdx(evName) >= 0) work.emplace_back(evName, &inf);
    }
    std::sort(work.begin(), work.end(), [](const auto &a, const auto &b) {
        if (a.second->totalBases != b.second->totalBases) return a.second->totalBases > b.second->totalBases;
        return a.first < b.first;
    });
    const int nWorkers = std::max(1, std::min<int>(static_cast<int>(work.size()), std::max(1, threads / 4)));
    const int innerThreads = std::max(1, threads / nWorkers);
    std::atomic<size_t> nextIdx{0};
    std::mutex errMtx;
    std::string firstErr;
    auto validateOne = [&](const std::string &evName, const PreprocessedGenomeInfo &inf) {
        int32_t gIdx = aln.getGenomeIdx(evName);
        aln.loadGenomeDna(gIdx, innerThreads);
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
        std::vector<uint8_t>().swap(aln.genomes[static_cast<size_t>(gIdx)].dnaPacked);
        aln.genomes[static_cast<size_t>(gIdx)].dnaLoaded = false;
    };
    std::vector<std::thread> pool;
    for (int w = 0; w < nWorkers; ++w) {
        pool.emplace_back([&]() {
            for (;;) {
                size_t i = nextIdx.fetch_add(1);
                if (i >= work.size()) break;
                {
                    std::lock_guard<std::mutex> lk(errMtx);
                    if (!firstErr.empty()) break;
                }
                try {
                    validateOne(work[i].first, *work[i].second);
                } catch (const std::exception &e) {
                    std::lock_guard<std::mutex> lk(errMtx);
                    if (firstErr.empty()) firstErr = e.what();
                }
            }
        });
    }
    for (auto &t : pool) t.join();
    if (!firstErr.empty()) throw std::runtime_error(firstErr);
}

} // namespace

EngineRunStats executeProgressiveWorkflow(const EngineRunOptions &opts, const EngineBinPaths &bins) {
    ::signal(SIGPIPE, SIG_IGN);
    const double tStart = nowSec();
    EngineRunStats stats{};

    const int reqCores = (opts.maxCores > 0)
        ? opts.maxCores
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    const std::vector<CpuSocketInfo> sockets = discoverNumaSockets(reqCores);
    int discoveredPhysCores = 0;
    for (const auto &sk : sockets) discoveredPhysCores += std::max(1, sk.numThreads);
    const int totalCores = (opts.maxCores > 0)
        ? opts.maxCores
        : std::max(1, discoveredPhysCores);
    const int consCores = (opts.consCores > 0) ? std::min(opts.consCores, totalCores) : totalCores;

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
    fs::create_directories(stageRoot);

    struct StageCleaner {
        fs::path p1;
        ~StageCleaner() {
            std::error_code ec;
            if (!p1.empty()) fs::remove_all(p1, ec);
        }
    } cleaner{stageRoot};

    cpu_set_t origAffinity;
    CPU_ZERO(&origAffinity);
    const bool haveOrigAffinity = (::sched_getaffinity(0, sizeof(origAffinity), &origAffinity) == 0);

    /* Spawn lightweight NUMA-pinned companion alignment workers BEFORE OpenMP initialization so each
     * companion forks cleanly with <10 MiB RSS, 100% NUMA-local memory allocation, and shared L3
     * MAP_SHARED target index arena across 2 disjoint half-socket SMT sub-workers per physical socket! */
    const size_t nPhysSocks = std::max<size_t>(1u, sockets.size());
    const size_t nWorkers   = nPhysSocks;
    const uint64_t initAvailRam = queryMemAvailableBytes();

    struct SocketCompanionPair {
        bool                dualSub   = false;
        void               *idxShmPtr = nullptr;
        size_t              idxShmCap = 0;
        NumaCompanionHandle sub[2];
        std::string         subCachedKey[2];

        void shutdown() {
            sub[0].shutdown();
            sub[1].shutdown();
            if (idxShmPtr && idxShmPtr != MAP_FAILED && idxShmCap > 0) {
                ::munmap(idxShmPtr, idxShmCap);
                idxShmPtr = nullptr;
                idxShmCap = 0;
            }
        }
    };

    std::vector<SocketCompanionPair> sockComps(nPhysSocks);
    struct SockCompPoolGuard {
        std::vector<SocketCompanionPair> &vec;
        ~SockCompPoolGuard() {
            for (auto &sc : vec) sc.shutdown();
        }
    } compGuard{sockComps};

    const bool kernelShmemThp = isKernelShmemThpEnabled();
    for (size_t ps = 0; ps < nPhysSocks; ++ps) {
        const CpuSocketInfo &phys = sockets[ps];
        const bool canDual = (phys.halfSmtThreads[0] >= 2 && phys.halfSmtThreads[1] >= 2 &&
                              initAvailRam >= (20ULL << 30));
        sockComps[ps].dualSub = canDual;
        bool idxShmIsHuge = false;
        if (canDual) {
            const size_t kIdxCap = 896ULL << 20; /* 896 MiB NUMA-local shared target CSR + t_cls4 window */
            void *idxPtr = MAP_FAILED;
#ifdef MAP_HUGETLB
            idxPtr = ::mmap(nullptr, kIdxCap, PROT_READ | PROT_WRITE,
                            MAP_SHARED | MAP_ANONYMOUS | MAP_HUGETLB, -1, 0);
            if (idxPtr != MAP_FAILED) {
                idxShmIsHuge = true;
            }
#endif
            if (idxPtr == MAP_FAILED) {
                idxPtr = ::mmap(nullptr, kIdxCap, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
                if (idxPtr == MAP_FAILED) {
                    throw std::runtime_error("mmap(MAP_SHARED|MAP_ANONYMOUS) failed for socket target index arena");
                }
#ifdef MADV_HUGEPAGE
                if (kernelShmemThp) {
                    (void)::madvise(idxPtr, kIdxCap, MADV_HUGEPAGE);
                    idxShmIsHuge = true;
                }
#endif
            }
            sockComps[ps].idxShmPtr = idxPtr;
            sockComps[ps].idxShmCap = kIdxCap;
        }
        uint64_t sockLlcBytes = 54ULL << 20;
        if (std::ifstream l3f("/sys/devices/system/cpu/cpu0/cache/index3/size"); l3f) {
            unsigned long long v = 0; char u = 0;
            if ((l3f >> v) && v > 0) {
                l3f >> u;
                if (u == 'K' || u == 'k') sockLlcBytes = v * 1024ULL;
                else if (u == 'M' || u == 'm') sockLlcBytes = v * 1024ULL * 1024ULL;
                else sockLlcBytes = v;
            }
        }
        const char *dualThpEnv = std::getenv("RC_DUALSUB_PRIV_THP");
        const bool allowDualPrivThp = (dualThpEnv && dualThpEnv[0] != '\0')
                                          ? (dualThpEnv[0] == '1')
                                          : (sockLlcBytes >= (128ULL << 20));
        const bool needWorkerPrivThp = canDual && !idxShmIsHuge && allowDualPrivThp && (initAvailRam >= (24ULL << 30));

        const int nSub = canDual ? 2 : 1;
        for (int subIdx = 0; subIdx < nSub; ++subIdx) {
            const size_t kShmCap = 256ULL << 20; /* 256 MiB anonymous zero-copy query/BPAF window */
            void *shmPtr = ::mmap(nullptr, kShmCap, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
            if (shmPtr == MAP_FAILED) {
                throw std::runtime_error("mmap(MAP_SHARED|MAP_ANONYMOUS) failed for NUMA companion worker");
            }
            int sv[2] = {-1, -1};
            if (::socketpair(AF_UNIX, SOCK_STREAM, 0, sv) != 0) {
                ::munmap(shmPtr, kShmCap);
                throw std::runtime_error("socketpair() failed for NUMA companion worker");
            }
            (void)::fcntl(sv[0], F_SETFD, FD_CLOEXEC);
            (void)::fcntl(sv[1], F_SETFD, FD_CLOEXEC);

            pid_t cpid = ::fork();
            if (cpid < 0) {
                ::close(sv[0]);
                ::close(sv[1]);
                ::munmap(shmPtr, kShmCap);
                throw std::runtime_error("fork() failed spawning NUMA companion worker");
            }
            if (cpid == 0) {
                ::close(sv[0]);
                for (size_t p = 0; p <= ps; ++p) {
                    for (int k = 0; k < 2; ++k) {
                        if (sockComps[p].sub[k].sockFd >= 0) ::close(sockComps[p].sub[k].sockFd);
                    }
                }
                const std::vector<int> &initPin = (canDual && !phys.halfSmtCpus[subIdx].empty())
                                                      ? phys.halfSmtCpus[subIdx]
                                                      : (!phys.smtCpus.empty() ? phys.smtCpus : phys.cpus);
                rc_lastz_set_workers_per_socket(nSub);
                rc_lastz_bind_numa_companion(phys.nodeId, subIdx, nSub, static_cast<int>(nPhysSocks));
                if (!initPin.empty()) {
                    cpu_set_t cs;
                    CPU_ZERO(&cs);
                    for (int c : initPin) {
                        if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
                    }
                    (void)::sched_setaffinity(0, sizeof(cs), &cs);
                }
                const std::vector<int> &fullVec = !phys.smtCpus.empty() ? phys.smtCpus : phys.cpus;
                runNumaCompanionLoop(sv[1], static_cast<uint8_t *>(shmPtr), kShmCap,
                                     sockComps[ps].idxShmPtr, sockComps[ps].idxShmCap,
                                     needWorkerPrivThp,
                                     fullVec, phys.halfSmtCpus[subIdx]);
                ::_exit(0);
            }
            ::close(sv[1]);
            sockComps[ps].sub[subIdx].pid    = cpid;
            sockComps[ps].sub[subIdx].sockFd = sv[0];
            sockComps[ps].sub[subIdx].shmBuf = static_cast<uint8_t *>(shmPtr);
            sockComps[ps].sub[subIdx].shmCap = kShmCap;
        }
    }

    std::vector<int> allNodePhysCpus;
    std::vector<int> allNodeSmtCpus;
    int totPhysAvail = 0;
    for (const auto &sk : sockets) {
        totPhysAvail += std::max(1, sk.numThreads);
        allNodePhysCpus.insert(allNodePhysCpus.end(), sk.cpus.begin(), sk.cpus.end());
        const auto &svec = !sk.hwSmtCpus.empty() ? sk.hwSmtCpus : sk.cpus;
        allNodeSmtCpus.insert(allNodeSmtCpus.end(), svec.begin(), svec.end());
    }
    const bool smtPolicy = isSmtOptIn("RC_BAR_SMT");
    const bool allowFullSmtBar = smtPolicy &&
                                 (opts.consCores <= 0 || consCores >= totPhysAvail) &&
                                 (static_cast<int>(allNodeSmtCpus.size()) > totPhysAvail);
    const int physConsCores  = std::max(1, std::min(consCores, totPhysAvail));
    const int fullBarThreads = allowFullSmtBar
                                   ? std::max(consCores, static_cast<int>(allNodeSmtCpus.size()))
                                   : physConsCores;
    const std::vector<int> &fullBarCpus = allowFullSmtBar ? allNodeSmtCpus : allNodePhysCpus;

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
                " (" + std::to_string(sockets[0].numThreads) + "C/" +
                std::to_string(sockets[0].numSmtThreads) + "T per socket, dualSub=" +
                std::to_string(sockComps[0].dualSub ? 2 : 1) + ", stage=" + stageRoot.string() + ")");

    /* 2. Sanitize & preprocess all required leaf genomes via native C++ + librc_red.
     * v8-W6: by default a preprocessing manager process is forked HERE (before the parent ever initializes OpenMP),
     * and each finished leaf genome is streamed back over a pipe so its Wave-1 LASTZ pairs start while the
     * remaining (straggler) genomes are still being Red-masked. Per-genome outputs are identical either way. */
    const double tPp0 = nowSec();
    const std::string ppDir = (stageRoot / "pp").string();
    const char *streamPpEnv = std::getenv("RC_STREAM_PREPROCESS");
    const bool streamPp = !(streamPpEnv != nullptr && streamPpEnv[0] == '0') && !plan.inputSeqMap.empty();
    std::unordered_map<std::string, PreprocessedGenomeInfo> leafInfos;
    int   ppReadFd = -1;
    pid_t ppPid    = -1;
    if (streamPp) {
        int pfd[2] = {-1, -1};
        if (::pipe2(pfd, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(preprocess) failed");
        ppPid = ::fork();
        if (ppPid < 0) throw std::runtime_error("fork() failed for preprocessing manager");
        if (ppPid == 0) {
            ::close(pfd[0]);
            const int wfd = pfd[1];
            auto writeLine = [wfd](const std::string &ln) {
                const char *p = ln.data();
                size_t rem = ln.size();
                while (rem > 0) {
                    ssize_t w = ::write(wfd, p, rem);
                    if (w < 0) {
                        if (errno == EINTR) continue;
                        return;
                    }
                    p += w;
                    rem -= static_cast<size_t>(w);
                }
            };
            int rc = 0;
            try {
                (void)preprocessInputGenomes(plan.inputSeqMap, config, opts.skipPreprocessor, ppDir, totalCores, true,
                                             [&](const std::string &ev) { writeLine(ev + "\n"); });
            } catch (const std::exception &e) {
                writeLine(std::string("!") + e.what() + "\n");
                rc = 1;
            }
            ::close(wfd);
            ::_exit(rc);
        }
        ::close(pfd[1]);
        ppReadFd = pfd[0];
        for (const auto &kv : plan.inputSeqMap) {
            PreprocessedGenomeInfo inf;
            inf.eventName = kv.first;
            inf.fastaPath = (fs::path(ppDir) / (kv.first + ".fa")).string();
            leafInfos.emplace(kv.first, std::move(inf));
        }
        logProgress("Leaf preprocessing streaming via manager pid " + std::to_string(ppPid) + " (" +
                    std::to_string(plan.inputSeqMap.size()) + " genomes)");
    } else {
        leafInfos = preprocessInputGenomes(plan.inputSeqMap, config, opts.skipPreprocessor, ppDir, totalCores);
        stats.preprocessSeconds = nowSec() - tPp0;
        logProgress("Leaf preprocessing (Red masking) finished in " + std::to_string(stats.preprocessSeconds) + "s");
    }

    /* 3. Progressive Cross-Layer Barrier-Free DAG Execution */
    const double tDag0 = nowSec();
    const size_t nAnc  = plan.subproblemsPostOrder.size();
    const bool wantMonolithicHal = !opts.noMonolithicHal && !opts.outputHalPath.empty() &&
                                   (opts.shardSubtreesDir.empty() || opts.outputHalPath != opts.shardSubtreesDir);
    if (!opts.shardSubtreesDir.empty()) {
        fs::create_directories(opts.shardSubtreesDir);
    }

    /* Static consumer reference counts across all progressive subproblems for exact sequence & shm/cache GC */
    std::unordered_map<std::string, int> remainingConsumers;
    for (const auto &sp : plan.subproblemsPostOrder) {
        /* Self-pin (+1) keeps <event>.ref.fa alive until sp's own consWorkerThread exits, preventing early-release GC races */
        ++remainingConsumers[sp.eventName];
        std::set<std::string> usedBySubproblem;
        for (const auto &ig : sp.ingroups) usedBySubproblem.insert(ig);
        for (const auto &og : sp.outgroups) usedBySubproblem.insert(og);
        for (const auto &ev : usedBySubproblem) {
            ++remainingConsumers[ev];
        }
    }
    std::atomic<size_t> reclaimedSeqEventsAtomic{0};

    /* Genome readiness map: eventName -> fastaPath */
    std::unordered_map<std::string, std::string> readyFasta;
    std::unordered_map<std::string, uint64_t>    genomeFileBytes;
    for (const auto &[ev, inf] : leafInfos) {
        if (!streamPp) readyFasta[ev] = inf.fastaPath;
        genomeFileBytes[ev] = inf.fileBytes; /* pre-populated keys: streaming only overwrites values */
    }
    std::atomic<int> pendingLeaves{streamPp ? static_cast<int>(leafInfos.size()) : 0};

    /* Global in-memory virtual genome cache: fastaPath -> shared_ptr<RcVirtualGenome> */
    std::mutex chunkCacheMutex;
    std::unordered_map<std::string, std::shared_ptr<RcVirtualGenome>> chunkCache;
    std::atomic<uint64_t> virtualGenomeSeq{0};

    auto getChunkedGenome = [&](const std::string &faPath) -> std::shared_ptr<RcVirtualGenome> {
        {
            std::lock_guard<std::mutex> lk(chunkCacheMutex);
            auto it = chunkCache.find(faPath);
            if (it != chunkCache.end()) return it->second;
        }
        uint64_t gid = virtualGenomeSeq.fetch_add(1, std::memory_order_relaxed) + 1ULL;
        auto entry = RcVirtualGenome::buildFromFastaFile(gid, faPath, config.chunkSize, config.overlapSize);

        std::lock_guard<std::mutex> lk(chunkCacheMutex);
        auto [it, inserted] = chunkCache.emplace(faPath, entry);
        return it->second;
    };

    /* Per-ancestor state machine */
    struct IngroupOgChainState {
        std::string ingroupName;
        std::string curQueryFasta;     /* Initially ingroupFasta, trimmed after each outgroup when trimIngroups=1 */
        size_t      nextOgIdx        = 0; /* 0 .. outgroups.size() */
        size_t      completedOgCount = 0; /* Used when trimIngroups=0 (parallel outgroup stages) */
        bool        inFlight         = false;
        bool        exhausted        = false; /* True if unaligned remainder became empty */
        std::vector<std::string> stageDechunkedPafs;
    };

    struct AncestorRuntimeState {
        bool   consQueued       = false;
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
            st.ogChains[k].stageDechunkedPafs.resize(sp.outgroups.size());
        }
    }

    /* Fine-grained chunk-pair alignment descriptor for event-driven LPT + Target-Pinned async execution */
    struct PairBatchOwner {
        size_t ancIdx = 0;
        bool   isIngroupPair = true;
        size_t slotIdx = 0;     /* index into ingroupPairs or ogChains */
        size_t ogStage = 0;     /* outgroup index 0 .. outgroups.size()-1 */
        std::string targetFasta;
        std::string queryFasta;
        double      distance = 0.0;
        size_t      numChunksA = 0;
        size_t      numChunksB = 0;
        std::atomic<size_t>      remainingJobs{0};
        std::vector<std::string> dechunkedPieces;
    };

    struct ChunkJob {
        std::shared_ptr<PairBatchOwner>  owner;
        std::shared_ptr<RcVirtualGenome> genomeA;
        std::shared_ptr<RcVirtualGenome> genomeB;
        size_t   chunkAIdx = 0;
        size_t   chunkBIdx = 0;
        size_t   pieceSlot = 0;
        std::vector<std::string> lzArgs;
        uint64_t estHits = 0;
    };

    /* Compute bottom-up tree height (0 = leaf-only ingroups) AND top-down critical-path remaining depth
     * (`ancDistToRoot`, largest = longest spine to root) so critical-spine ancestors and their
     * dependencies always preempt non-critical branches! */
    std::vector<size_t> ancTreeHeight(nAnc, 0);
    std::vector<size_t> ancDistToRoot(nAnc, 0);
    {
        std::unordered_map<std::string, size_t> eventHeight;
        std::unordered_map<std::string, size_t> eventToAncIdx;
        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            size_t h = 0;
            for (const auto &ig : sp.ingroups) {
                auto it = eventHeight.find(ig);
                if (it != eventHeight.end()) {
                    h = std::max(h, it->second + 1u);
                }
            }
            ancTreeHeight[ai] = h;
            eventHeight[sp.eventName] = h;
            eventToAncIdx[sp.eventName] = ai;
        }
        for (size_t ai = nAnc; ai > 0; ) {
            --ai;
            const auto &sp = plan.subproblemsPostOrder[ai];
            for (const auto &ig : sp.ingroups) {
                auto it = eventToAncIdx.find(ig);
                if (it != eventToAncIdx.end()) {
                    ancDistToRoot[it->second] = std::max(ancDistToRoot[it->second], ancDistToRoot[ai] + 1u);
                }
            }
        }
    }

    struct TargetBatchGroup {
        std::string                      targetCacheKey;
        std::shared_ptr<RcVirtualGenome> genomeA;
        size_t                           chunkAIdx = 0;
        std::vector<std::string>         lzArgs;
        size_t                           minTreeHeight = 0;
        size_t                           maxDistToRoot = 0;
        size_t                           minAncIdx = 0;
        uint64_t                         totalEstHits = 0;
        std::vector<ChunkJob>            jobs;
    };

    const int alignMode = (config.leftAlign == "canonical")
                              ? RC_PAFFY_CANONICAL_ALIGN
                              : ((config.leftAlign == "left") ? RC_PAFFY_LEFT_ALIGN : RC_PAFFY_NO_ALIGN);

    /* Lock hierarchy: discoverMtx -> chainOmpMutex -> dagMtx (never acquire discoverMtx while holding dagMtx!) */
    std::mutex              discoverMtx;
    std::mutex              chainOmpMutex;
    std::mutex              logMutex;
    std::mutex              dagMtx;
    std::condition_variable dagCv;

    /* Forward `[M::rc_cons_timing]` JSON lines from consolidated stderr into the engine log (RC_CONS_TIMING=1) */
    const bool consTimingOn = (std::getenv("RC_CONS_TIMING") != nullptr && std::getenv("RC_CONS_TIMING")[0] == '1');
    auto forwardConsTiming = [&](const std::string &errBytes) {
        if (!consTimingOn || errBytes.empty()) return;
        size_t p = 0;
        while (p < errBytes.size()) {
            size_t nl = errBytes.find('\n', p);
            if (nl == std::string::npos) nl = errBytes.size();
            if (errBytes.compare(p, 19, "[M::rc_cons_timing]") == 0) {
                std::lock_guard<std::mutex> lk(logMutex);
                logProgress(errBytes.substr(p, nl - p));
            }
            p = nl + 1;
        }
    };

    std::vector<TargetBatchGroup> alignQueue; /* .back() pops smallest (minTreeHeight, minAncIdx), then LPT largest */
    std::deque<size_t>            readyAncQueue;
    std::vector<bool>             workerAlignBusy(nWorkers, false);
    std::vector<int>              physSockConsReserved(nPhysSocks, 0);
    std::vector<int>              physSockConsAssigned(nPhysSocks, 0);
    std::vector<int>              physSockBarWaiters  (nPhysSocks, 0);
    std::vector<std::string>      workerWarmTargetKey(nWorkers);
    bool                          fullNodeAlignBusy   = false;
    bool                          fullNodeConsBusy    = false;
    size_t                        inFlightAlignCount  = 0;
    size_t                        activeAlignPostproc = 0;
    size_t                        inFlightConsCount   = 0;
    size_t                        inFlightPreBarCount = 0;
    size_t                        activePostproc      = 0;
    size_t                        completedAncestors  = 0;
    std::atomic<size_t>           launchedAncSeq{0};
    std::atomic<uint64_t>         totalAlignedJobsAtomic{0};
    std::string                   fatalErr;

    auto anyAlignBusyOnPhysSockLocked = [&](size_t ps) -> bool {
        return ps < nWorkers && workerAlignBusy[ps];
    };

    auto isAlignDrainedLocked = [&]() -> bool {
        return alignQueue.empty() && inFlightAlignCount == 0 && activeAlignPostproc == 0;
    };

    auto sortAlignQueueLocked = [&]() {
        std::sort(alignQueue.begin(), alignQueue.end(), [](const TargetBatchGroup &x, const TargetBatchGroup &y) {
            /* Ascending priority so alignQueue.back() pops:
             *   1. Largest maxDistToRoot (critical-spine ancestors & dependencies first!)
             *   2. Smallest minTreeHeight (bottom-level dependencies within equal remaining depth!)
             *   3. Smallest minAncIdx
             *   4. Largest totalEstHits (LPT straggler elimination!) */
            if (x.maxDistToRoot != y.maxDistToRoot) return x.maxDistToRoot < y.maxDistToRoot;
            if (x.minTreeHeight != y.minTreeHeight) return x.minTreeHeight > y.minTreeHeight;
            if (x.minAncIdx != y.minAncIdx) return x.minAncIdx > y.minAncIdx;
            if (x.totalEstHits != y.totalEstHits) return x.totalEstHits < y.totalEstHits;
            if (x.targetCacheKey != y.targetCacheKey) return x.targetCacheKey > y.targetCacheKey;
            return x.jobs.size() < y.jobs.size();
        });
    };

    /* Scan ancStates under discoverMtx for any newly runnable PairBatchOwners & ready ancestors,
     * chunk/score any new pairs, and push directly into live alignQueue & readyAncQueue! */
    auto discoverAndEnqueueLocked = [&](int helperThreads) {
        std::unordered_map<std::string, std::string> snapReadyFasta;
        {
            std::lock_guard<std::mutex> lk(dagMtx);
            snapReadyFasta = readyFasta;
        }

        std::vector<std::shared_ptr<PairBatchOwner>> newOwners;
        std::vector<size_t> newlyReadyAncs;

        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            if (st.consQueued || st.consolidatedDone) continue;

            /* 1. Unmask any newly ready ingroup once */
            for (const auto &ig : sp.ingroups) {
                if (!st.effectiveIngroupFasta.count(ig) && snapReadyFasta.count(ig)) {
                    std::string umFa;
                    {
                        std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                        umFa = maybeUnmaskIngroupFasta(
                            ig, snapReadyFasta.at(ig), config,
                            (stageRoot / ("unmask_" + sp.eventName)).string(), helperThreads);
                    }
                    st.effectiveIngroupFasta[ig] = umFa;
                    for (auto &oc : st.ogChains) {
                        if (oc.ingroupName == ig && oc.curQueryFasta.empty()) {
                            oc.curQueryFasta = umFa;
                        }
                    }
                }
            }

            /* 2. Check ingroup-vs-ingroup pairs */
            for (size_t pi = 0; pi < sp.ingroupPairs.size(); ++pi) {
                if (st.ingroupPairLaunched[pi]) continue;
                const auto &pr = sp.ingroupPairs[pi];
                if (st.effectiveIngroupFasta.count(pr.eventA) && st.effectiveIngroupFasta.count(pr.eventB)) {
                    st.ingroupPairLaunched[pi] = true;
                    auto ow = std::make_shared<PairBatchOwner>();
                    ow->ancIdx        = ai;
                    ow->isIngroupPair = true;
                    ow->slotIdx       = pi;
                    ow->ogStage       = 0;
                    ow->targetFasta   = st.effectiveIngroupFasta.at(pr.eventA);
                    ow->queryFasta    = st.effectiveIngroupFasta.at(pr.eventB);
                    ow->distance      = pr.distance;
                    newOwners.push_back(std::move(ow));
                }
            }

            /* 3. Check ingroup-vs-outgroup pairs */
            for (size_t ki = 0; ki < st.ogChains.size(); ++ki) {
                auto &oc = st.ogChains[ki];
                if (!st.effectiveIngroupFasta.count(oc.ingroupName)) continue;
                if (sp.outgroups.empty() || oc.exhausted) continue;

                if (config.trimIngroups) {
                    if (!oc.inFlight && oc.nextOgIdx < sp.outgroups.size()) {
                        const std::string &ogName = sp.outgroups[oc.nextOgIdx];
                        if (snapReadyFasta.count(ogName)) {
                            oc.inFlight = true;
                            const auto &spec = sp.ingroupOutgroupChains.at(oc.ingroupName)[oc.nextOgIdx];
                            auto ow = std::make_shared<PairBatchOwner>();
                            ow->ancIdx        = ai;
                            ow->isIngroupPair = false;
                            ow->slotIdx       = ki;
                            ow->ogStage       = oc.nextOgIdx;
                            ow->targetFasta   = snapReadyFasta.at(ogName);
                            ow->queryFasta    = oc.curQueryFasta;
                            ow->distance      = spec.distance;
                            newOwners.push_back(std::move(ow));
                        }
                    }
                } else {
                    while (oc.nextOgIdx < sp.outgroups.size()) {
                        const std::string &ogName = sp.outgroups[oc.nextOgIdx];
                        if (!snapReadyFasta.count(ogName)) break;
                        const auto &spec = sp.ingroupOutgroupChains.at(oc.ingroupName)[oc.nextOgIdx];
                        auto ow = std::make_shared<PairBatchOwner>();
                        ow->ancIdx        = ai;
                        ow->isIngroupPair = false;
                        ow->slotIdx       = ki;
                        ow->ogStage       = oc.nextOgIdx;
                        ow->targetFasta   = st.effectiveIngroupFasta.at(oc.ingroupName);
                        ow->queryFasta    = snapReadyFasta.at(ogName);
                        ow->distance      = spec.distance;
                        newOwners.push_back(std::move(ow));
                        ++oc.nextOgIdx;
                    }
                }
            }

            /* 4. Check if all pairwise alignments for this ancestor are 100% done! */
            bool allIgDone = std::all_of(st.ingroupPairDone.begin(), st.ingroupPairDone.end(), [](bool v) { return v; });
            if (allIgDone) {
                bool allOgDone = true;
                for (const auto &oc : st.ogChains) {
                    if (sp.outgroups.empty()) continue;
                    if (config.trimIngroups) {
                        if (!oc.exhausted && (oc.inFlight || oc.nextOgIdx < sp.outgroups.size())) {
                            allOgDone = false;
                            break;
                        }
                    } else {
                        if (oc.completedOgCount < sp.outgroups.size()) {
                            allOgDone = false;
                            break;
                        }
                    }
                }
                if (allOgDone) {
                    bool allSeqsReady = true;
                    for (const auto &ig : sp.ingroups) {
                        if (!snapReadyFasta.count(ig)) { allSeqsReady = false; break; }
                    }
                    if (allSeqsReady) {
                        for (const auto &og : sp.outgroups) {
                            if (!snapReadyFasta.count(og)) { allSeqsReady = false; break; }
                        }
                    }
                    if (allSeqsReady) {
                        st.consQueued = true;
                        newlyReadyAncs.push_back(ai);
                    }
                }
            }
        }

        std::vector<TargetBatchGroup> newGroups;
        size_t nNewJobs = 0;

        if (!newOwners.empty()) {
            /* Chunk all newly referenced FASTAs */
            std::unordered_set<std::string> uniqSet;
            for (const auto &ow : newOwners) {
                uniqSet.insert(ow->targetFasta);
                uniqSet.insert(ow->queryFasta);
            }
            std::vector<std::string> uniqFastas(uniqSet.begin(), uniqSet.end());
            std::sort(uniqFastas.begin(), uniqFastas.end());
            {
                std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                std::string chunkErr;
                int cThreads = std::min<int>(helperThreads, std::max<int>(1, static_cast<int>(uniqFastas.size())));
                #pragma omp parallel for num_threads(cThreads) schedule(dynamic, 1)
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

            std::vector<ChunkJob> jobs;
            std::vector<const RcLastzHitMeter *> jobMeters;
            std::vector<int> jobWithTrans;
            std::vector<std::shared_ptr<PairBatchOwner>> zeroJobOwners;

            for (auto &ow : newOwners) {
                auto cgA = getChunkedGenome(ow->targetFasta);
                auto cgB = getChunkedGenome(ow->queryFasta);
                ow->numChunksA = cgA->chunkFastas.size();
                ow->numChunksB = cgB->chunkFastas.size();
                const size_t pairTotal = ow->numChunksA * ow->numChunksB;
                ow->dechunkedPieces.resize(pairTotal);
                ow->remainingJobs.store(pairTotal, std::memory_order_relaxed);

                if (pairTotal == 0) {
                    zeroJobOwners.push_back(ow);
                    continue;
                }

                auto lzArgs = config.getLastzArgsForDistance(ow->distance);
                int step = 1, withTrans = 1;
                extractLastzSeedMeta(lzArgs, step, withTrans);
                const auto *metersPtr = [&]() -> const std::vector<RcLastzHitMeter *> * {
                    std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                    return &cgA->getOrBuildMeters(step, helperThreads);
                }();
                const auto &meters = *metersPtr;

                for (size_t ia = 0; ia < ow->numChunksA; ++ia) {
                    for (size_t ib = 0; ib < ow->numChunksB; ++ib) {
                        jobs.push_back(ChunkJob{
                            ow, cgA, cgB, ia, ib, ia * ow->numChunksB + ib,
                            lzArgs,
                            1000ULL
                        });
                        jobMeters.push_back(meters[ia]);
                        jobWithTrans.push_back(withTrans);
                    }
                }
            }

            if (!jobs.empty()) {
                std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                #pragma omp parallel for num_threads(std::max(1, helperThreads)) schedule(dynamic, 16)
                for (size_t ji = 0; ji < jobs.size(); ++ji) {
                    const RcLastzHitMeter *m = jobMeters[ji];
                    if (m != nullptr) {
                        const std::string &qb = jobs[ji].genomeB->chunkFastas[jobs[ji].chunkBIdx];
                        int sampleQStep = std::max(1, static_cast<int>(qb.size() / 500000ULL));
                        jobs[ji].estHits += rc_lastz_count_hits(
                            m, qb.data(), qb.size(), sampleQStep, jobWithTrans[ji], 1, nullptr, 0, nullptr);
                    }
                }
            }

            std::sort(jobs.begin(), jobs.end(), [](const ChunkJob &x, const ChunkJob &y) {
                if (x.estHits != y.estHits) return x.estHits > y.estHits;
                if (x.genomeA->fastaPath != y.genomeA->fastaPath) return x.genomeA->fastaPath < y.genomeA->fastaPath;
                if (x.chunkAIdx != y.chunkAIdx) return x.chunkAIdx < y.chunkAIdx;
                if (x.genomeB->fastaPath != y.genomeB->fastaPath) return x.genomeB->fastaPath < y.genomeB->fastaPath;
                return x.chunkBIdx < y.chunkBIdx;
            });

            nNewJobs = jobs.size();
            totalAlignedJobsAtomic.fetch_add(nNewJobs, std::memory_order_relaxed);

            {
                std::unordered_map<std::string, size_t> gMap;
                for (auto &cj : jobs) {
                    const size_t cjAnc = cj.owner->ancIdx;
                    const size_t cjH   = ancTreeHeight[cjAnc];
                    const size_t cjD   = ancDistToRoot[cjAnc];
                    std::string cacheKey = cj.genomeA->fastaPath + "#" + std::to_string(cj.chunkAIdx);
                    for (const auto &a : cj.lzArgs) {
                        cacheKey.push_back('\x1f');
                        cacheKey += a;
                    }
                    std::string grpKey = std::to_string(cjH) + ":" + std::to_string(cjAnc) + ":" + cacheKey;
                    auto [it, ins] = gMap.emplace(grpKey, newGroups.size());
                    if (ins) {
                        newGroups.push_back(TargetBatchGroup{
                            cacheKey, cj.genomeA, cj.chunkAIdx, cj.lzArgs, cjH, cjD, cjAnc, 0ULL, {}
                        });
                    }
                    auto &g = newGroups[it->second];
                    g.totalEstHits += cj.estHits;
                    g.jobs.push_back(std::move(cj));
                }
            }

            /* Handle degenerate 0-chunk owners (e.g. empty FASTA) cleanly */
            for (auto &zow : zeroJobOwners) {
                auto &st = ancStates[zow->ancIdx];
                if (zow->isIngroupPair) {
                    st.ingroupPairDone[zow->slotIdx] = true;
                } else {
                    auto &oc = st.ogChains[zow->slotIdx];
                    if (config.trimIngroups) {
                        oc.inFlight = false;
                        ++oc.nextOgIdx;
                        oc.exhausted = true;
                    } else {
                        ++oc.completedOgCount;
                    }
                }
            }
        }

        if (!newGroups.empty() || !newlyReadyAncs.empty()) {
            size_t curQueuedGroups = 0;
            {
                std::lock_guard<std::mutex> lk(dagMtx);
                curQueuedGroups = alignQueue.size();
            }
            while (curQueuedGroups + newGroups.size() < nWorkers * 2u) {
                const size_t minSplitQueries = (curQueuedGroups + newGroups.size() < sockets.size()) ? 2u : 4u;
                size_t bestIdx = newGroups.size();
                size_t bestCnt = minSplitQueries - 1u;
                for (size_t gi = 0; gi < newGroups.size(); ++gi) {
                    if (newGroups[gi].jobs.size() > bestCnt) {
                        bestCnt = newGroups[gi].jobs.size();
                        bestIdx = gi;
                    }
                }
                if (bestIdx == newGroups.size()) break;
                TargetBatchGroup orig = std::move(newGroups[bestIdx]);
                TargetBatchGroup gA{orig.targetCacheKey, orig.genomeA, orig.chunkAIdx, orig.lzArgs,
                                    orig.minTreeHeight, orig.maxDistToRoot, orig.minAncIdx, 0ULL, {}};
                TargetBatchGroup gB{orig.targetCacheKey, orig.genomeA, orig.chunkAIdx, orig.lzArgs,
                                    orig.minTreeHeight, orig.maxDistToRoot, orig.minAncIdx, 0ULL, {}};
                for (size_t k = 0; k < orig.jobs.size(); ++k) {
                    if ((k & 1u) == 0u) {
                        gA.totalEstHits += orig.jobs[k].estHits;
                        gA.jobs.push_back(std::move(orig.jobs[k]));
                    } else {
                        gB.totalEstHits += orig.jobs[k].estHits;
                        gB.jobs.push_back(std::move(orig.jobs[k]));
                    }
                }
                newGroups[bestIdx] = std::move(gA);
                newGroups.push_back(std::move(gB));
            }

            if (!newGroups.empty()) {
                std::lock_guard<std::mutex> lk(logMutex);
                logProgress("Enqueued " + std::to_string(nNewJobs) + " chunk-pairs (" +
                            std::to_string(newGroups.size()) + " target batches across " +
                            std::to_string(nWorkers) + " NUMA socket workers)");
            }

            {
                std::lock_guard<std::mutex> lk(dagMtx);
                for (auto &g : newGroups) alignQueue.push_back(std::move(g));
                if (!newGroups.empty()) sortAlignQueueLocked();
                for (size_t ai : newlyReadyAncs) readyAncQueue.push_back(ai);
                if (!newlyReadyAncs.empty() && readyAncQueue.size() > 1) {
                    std::sort(readyAncQueue.begin(), readyAncQueue.end(), [&](size_t a, size_t b) {
                        if (ancDistToRoot[a] != ancDistToRoot[b]) return ancDistToRoot[a] > ancDistToRoot[b];
                        if (ancTreeHeight[a] != ancTreeHeight[b]) return ancTreeHeight[a] < ancTreeHeight[b];
                        return a < b;
                    });
                }
                dagCv.notify_all();
            }
        }
    };

    /* Called immediately when the final ChunkJob of a PairBatchOwner finishes (`remainingJobs == 0`):
     * performs lock-free dechunk/trimIngroups extraction, then advances DAG state without wave barriers! */
    auto handlePairOwnerCompletion = [&](const std::shared_ptr<PairBatchOwner> &ow) {
        size_t totalLen = 0;
        for (const auto &pc : ow->dechunkedPieces) totalLen += pc.size();
        std::string combined;
        combined.reserve(totalLen);
        for (auto &pc : ow->dechunkedPieces) {
            combined += pc;
            pc.clear();
        }
        ow->dechunkedPieces.clear();

        const auto &sp = plan.subproblemsPostOrder[ow->ancIdx];
        std::string mappedToOrig;
        std::string nextTrimSubFa;
        bool        trimExhausted = false;

        if (!ow->isIngroupPair && config.trimIngroups) {
            const int helperT = (totalCores >= 16) ? std::min(32, std::max(8, totalCores / 2)) : std::min(8, totalCores);
            mappedToOrig = combined;
            for (size_t d = 0; d < ow->ogStage && !mappedToOrig.empty(); ++d) {
                mappedToOrig = dechunkQueryOnlyMem(mappedToOrig, helperT);
            }
            if (ow->ogStage + 1 < sp.outgroups.size()) {
                const std::string &igName = sp.ingroups[ow->slotIdx];
                char *subBuf = nullptr;
                size_t subLen = 0;
                int trc = rc_paffy_trim_ingroups_extract_mem(
                    combined.data(), combined.size(), ow->queryFasta.c_str(),
                    config.trimMinSize, config.trimFlanking, helperT,
                    &subBuf, &subLen);
                if (trc != 0) {
                    std::free(subBuf);
                    throw std::runtime_error("rc_paffy_trim_ingroups_extract_mem failed (rc=" + std::to_string(trc) + ")");
                }
                if (subLen == 0) {
                    std::free(subBuf);
                    trimExhausted = true;
                } else {
                    fs::path trimDir = stageRoot / ("trim_ig_" + sp.eventName + "_" + igName + "_" + std::to_string(ow->ogStage + 1));
                    fs::create_directories(trimDir);
                    fs::path subFa = trimDir / "subseq.fa";
                    writeBytesToFile(subFa.string(), subBuf, subLen);
                    std::free(subBuf);
                    nextTrimSubFa = subFa.string();
                }
            }
        }

        std::lock_guard<std::mutex> dlk(discoverMtx);
        auto &st = ancStates[ow->ancIdx];
        if (ow->isIngroupPair) {
            st.ingroupPairPafs[ow->slotIdx] = std::move(combined);
            st.ingroupPairDone[ow->slotIdx] = true;
        } else {
            auto &oc = st.ogChains[ow->slotIdx];
            if (config.trimIngroups) {
                oc.stageDechunkedPafs[ow->ogStage] = std::move(mappedToOrig);
                oc.inFlight = false;
                ++oc.nextOgIdx;
                if (oc.nextOgIdx < sp.outgroups.size()) {
                    if (trimExhausted) oc.exhausted = true;
                    else               oc.curQueryFasta = std::move(nextTrimSubFa);
                }
            } else {
                oc.stageDechunkedPafs[ow->ogStage] = std::move(combined);
                ++oc.completedOgCount;
            }
        }

        const int midHelperThreads = (totalCores >= 16)
                                           ? std::min(32, std::max(4, totalCores / 2))
                                           : std::max(1, std::min(8, totalCores / 2));
        discoverAndEnqueueLocked(midHelperThreads);
    };

    auto sendSetTargetToCompanion = [&](NumaCompanionHandle &comp,
                                        const TargetBatchGroup &grp,
                                        const std::string &targetChunkFa,
                                        int threads,
                                        int extShmMode,
                                        int affinityMode) {
        CompanionReqHdr req{};
        req.cmd          = kCompCmdSetTarget;
        req.threads      = threads;
        req.extShmMode   = extShmMode;
        req.affinityMode = affinityMode;
        req.payloadLen   = targetChunkFa.size();
        req.viaShm       = (targetChunkFa.size() <= comp.shmCap) ? 1u : 0u;
        req.numArgs      = static_cast<uint32_t>(grp.lzArgs.size() + 1u);
        req.keyLen       = grp.targetCacheKey.size();

        if (req.viaShm && !targetChunkFa.empty()) {
            std::memcpy(comp.shmBuf, targetChunkFa.data(), targetChunkFa.size());
        }
        if (!writePipeExact(comp.sockFd, &req, sizeof(req)) ||
            (req.keyLen > 0 && !writePipeExact(comp.sockFd, grp.targetCacheKey.data(), grp.targetCacheKey.size()))) {
            throw std::runtime_error("Failed sending SetTarget to NUMA companion worker");
        }
        const std::string fmtArg = "--format=paf:wfmash";
        uint32_t flen = static_cast<uint32_t>(fmtArg.size());
        if (!writePipeExact(comp.sockFd, &flen, sizeof(flen)) ||
            !writePipeExact(comp.sockFd, fmtArg.data(), flen)) {
            throw std::runtime_error("Failed sending format arg to NUMA companion worker");
        }
        for (const auto &a : grp.lzArgs) {
            uint32_t alen = static_cast<uint32_t>(a.size());
            if (!writePipeExact(comp.sockFd, &alen, sizeof(alen)) ||
                (alen > 0 && !writePipeExact(comp.sockFd, a.data(), alen))) {
                throw std::runtime_error("Failed sending lastz arg to NUMA companion worker");
            }
        }
        if (!req.viaShm && !targetChunkFa.empty() &&
            !writePipeExact(comp.sockFd, targetChunkFa.data(), targetChunkFa.size())) {
            throw std::runtime_error("Failed streaming oversized target FASTA to NUMA companion worker");
        }
        int32_t ack = -1;
        if (!readPipeExact(comp.sockFd, &ack, sizeof(ack)) || ack != 0) {
            throw std::runtime_error("NUMA companion rc_lastz_target_index_build failed on " + grp.targetCacheKey);
        }
    };

    auto runOneGroupOnSocket = [&](size_t ps,
                                   const TargetBatchGroup &grp,
                                   const CpuSocketInfo &sock,
                                   std::vector<std::shared_ptr<PairBatchOwner>> &completedOwners) {
        const RcPaffySeqMap *targetMap = (alignMode != RC_PAFFY_NO_ALIGN)
                                             ? grp.genomeA->getOrBuildSeqMap(grp.chunkAIdx)
                                             : nullptr;
        const std::string &targetChunkFa = grp.genomeA->chunkFastas[grp.chunkAIdx];
        SocketCompanionPair &sc = sockComps[ps];
        const size_t nJobs = grp.jobs.size();
        const bool useDual = sc.dualSub && (nJobs >= 2u) && (sock.halfSmtThreads[0] >= 2) && (sock.halfSmtThreads[1] >= 2);

        /* 1. Build target CSR + 4-bit t_cls4 ONCE on Socket `ps` across all full-socket SMT threads */
        if (sc.subCachedKey[0] != grp.targetCacheKey) {
            sendSetTargetToCompanion(
                sc.sub[0], grp, targetChunkFa, sock.numSmtThreads,
                sc.dualSub ? RC_LASTZ_EXT_SHM_PUBLISH : RC_LASTZ_EXT_SHM_OFF,
                /*affinityMode=*/0);
            sc.subCachedKey[0] = grp.targetCacheKey;
            sc.subCachedKey[1].clear();
        }
        if (useDual && sc.subCachedKey[1] != grp.targetCacheKey) {
            sendSetTargetToCompanion(
                sc.sub[1], grp, targetChunkFa, sock.halfSmtThreads[1],
                RC_LASTZ_EXT_SHM_ATTACH,
                /*affinityMode=*/1);
            sc.subCachedKey[1] = grp.targetCacheKey;
        }

        /* 2. Dynamically dispatch queries across 1 (72T-SMT) or 2 (2x36T-SMT sharing L3 target!) sub-workers,
         *    with intra-batch BAR preemption so `BAR` waits at most ~4-8s when CAF completes! */
        std::mutex jobMtx;
        size_t nextJobIdx = 0;
        bool   preempted  = false;
        bool   subBusy[2] = {false, false};
        std::vector<std::shared_ptr<PairBatchOwner>> subCompleted[2];
        std::string subErr[2];

        auto subWorkerFn = [&](int subIdx) {
            const std::vector<int> &pinVec = (useDual && !sock.halfSmtCpus[subIdx].empty())
                                                 ? sock.halfSmtCpus[subIdx]
                                                 : (!sock.smtCpus.empty() ? sock.smtCpus : sock.cpus);
            if (!pinVec.empty()) {
                cpu_set_t cs;
                CPU_ZERO(&cs);
                for (int c : pinVec) {
                    if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
                }
                (void)::pthread_setaffinity_np(::pthread_self(), sizeof(cs), &cs);
            } else if (haveOrigAffinity) {
                (void)::pthread_setaffinity_np(::pthread_self(), sizeof(origAffinity), &origAffinity);
            }

            NumaCompanionHandle &comp = sc.sub[subIdx];
            std::vector<uint8_t> localWireFallback;

            for (;;) {
                size_t ji = nJobs;
                bool runFullSock = !useDual;
                {
                    std::lock_guard<std::mutex> jlk(jobMtx);
                    subBusy[subIdx] = false;
                    if (preempted || nextJobIdx >= nJobs) return;
                    /* Check intra-batch BAR preemption after at least 1 query has started */
                    if (nextJobIdx > 0) {
                        std::lock_guard<std::mutex> dlk(dagMtx);
                        if (!fatalErr.empty() || fullNodeConsBusy ||
                            physSockConsReserved[ps] > 0 || physSockBarWaiters[ps] > 0) {
                            preempted = true;
                            return;
                        }
                    }
                    ji = nextJobIdx++;
                    subBusy[subIdx] = true;
                    if (useDual && nextJobIdx >= nJobs && !subBusy[1 - subIdx]) {
                        runFullSock = true; /* Final solo query widens to full 72T-SMT socket! */
                    }
                }

                try {
                    const ChunkJob &cj = grp.jobs[ji];
                    const std::string &queryChunkFa = cj.genomeB->chunkFastas[cj.chunkBIdx];
                    CompanionReqHdr req{};
                    req.cmd          = kCompCmdAlignQuery;
                    req.threads      = runFullSock ? sock.numSmtThreads : sock.halfSmtThreads[subIdx];
                    req.affinityMode = runFullSock ? 0 : 1;
                    req.payloadLen   = queryChunkFa.size();
                    req.viaShm       = (queryChunkFa.size() <= comp.shmCap) ? 1u : 0u;
                    if (req.viaShm && !queryChunkFa.empty()) {
                        std::memcpy(comp.shmBuf, queryChunkFa.data(), queryChunkFa.size());
                    }
                    if (!writePipeExact(comp.sockFd, &req, sizeof(req)) ||
                        (!req.viaShm && !queryChunkFa.empty() &&
                         !writePipeExact(comp.sockFd, queryChunkFa.data(), queryChunkFa.size()))) {
                        throw std::runtime_error("Failed sending AlignQuery to NUMA companion worker");
                    }

                    CompanionBpafRespHdr resp{};
                    if (!readPipeExact(comp.sockFd, &resp, sizeof(resp)) || resp.status != 0) {
                        throw std::runtime_error("NUMA companion rc_lastz_align_bpaf failed (rc=" +
                                                 std::to_string(resp.status) + ")");
                    }

                    if (resp.numRecords > 0) {
                        uint8_t *wirePtr = comp.shmBuf;
                        if (!resp.viaShm) {
                            localWireFallback.resize(static_cast<size_t>(resp.totalWireSize));
                            if (!readPipeExact(comp.sockFd, localWireFallback.data(), localWireFallback.size())) {
                                throw std::runtime_error("Truncated oversized BPAF wire payload from NUMA companion");
                            }
                            wirePtr = localWireFallback.data();
                        }
                        RcBpafBlock view = viewBpafFromWire(resp, wirePtr);
                        const bool sameChunk = (cj.genomeB.get() == grp.genomeA.get() && cj.chunkBIdx == grp.chunkAIdx);
                        const RcPaffySeqMap *queryMap = (alignMode == RC_PAFFY_NO_ALIGN)
                                                            ? nullptr
                                                            : (sameChunk ? targetMap : cj.genomeB->getOrBuildSeqMap(cj.chunkBIdx));
                        const int paffyThreads = std::max(1, std::min(18, runFullSock ? sock.numThreads : std::max(1, sock.numThreads / 2)));
                        char *outBuf = nullptr;
                        size_t outLen = 0;
                        int prc = rc_paffy_left_align_dechunk_bpaf(
                            &view, targetMap, queryMap, alignMode,
                            /*dechunk_query=*/true, /*dechunk_target=*/true,
                            paffyThreads, &outBuf, &outLen);
                        if (prc != 0) {
                            std::free(outBuf);
                            throw std::runtime_error("rc_paffy_left_align_dechunk_bpaf failed (rc=" + std::to_string(prc) + ")");
                        }
                        std::string finalPaf;
                        if (outBuf && outLen > 0) finalPaf.assign(outBuf, outLen);
                        std::free(outBuf);
                        cj.owner->dechunkedPieces[cj.pieceSlot] = std::move(finalPaf);
                    } else {
                        cj.owner->dechunkedPieces[cj.pieceSlot].clear();
                    }

                    if (cj.owner->remainingJobs.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                        subCompleted[subIdx].push_back(cj.owner);
                    }
                } catch (const std::exception &e) {
                    std::lock_guard<std::mutex> jlk(jobMtx);
                    subBusy[subIdx] = false;
                    preempted       = true;
                    if (subErr[subIdx].empty()) subErr[subIdx] = e.what();
                    return;
                }
            }
        };

        if (useDual) {
            std::thread sub1Thread(subWorkerFn, 1);
            subWorkerFn(0);
            sub1Thread.join();
        } else {
            subWorkerFn(0);
        }

        if (!subErr[0].empty()) throw std::runtime_error(subErr[0]);
        if (!subErr[1].empty()) throw std::runtime_error(subErr[1]);

        for (int k = 0; k < 2; ++k) {
            for (auto &ow : subCompleted[k]) completedOwners.push_back(std::move(ow));
        }

        /* Re-queue any unstarted queries back onto `alignQueue` if BAR preempted this socket mid-batch! */
        if (nextJobIdx < nJobs) {
            TargetBatchGroup remGrp{
                grp.targetCacheKey, grp.genomeA, grp.chunkAIdx, grp.lzArgs,
                grp.minTreeHeight, grp.minAncIdx, 0ULL, {}
            };
            remGrp.jobs.reserve(nJobs - nextJobIdx);
            for (size_t k = nextJobIdx; k < nJobs; ++k) {
                remGrp.totalEstHits += grp.jobs[k].estHits;
                remGrp.jobs.push_back(grp.jobs[k]);
            }
            std::lock_guard<std::mutex> dlk(dagMtx);
            alignQueue.push_back(std::move(remGrp));
            sortAlignQueueLocked();
            dagCv.notify_all();
        }
    };

    auto estimateAncestorRamBytes = [&](size_t ai) -> uint64_t {
        std::lock_guard<std::mutex> lk(dagMtx);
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

    struct RcConsBarGrantWire {
        int32_t granted_threads = 0;
        int32_t num_cpus        = 0;
        int32_t cpus[256]       = {0};
        int32_t post_threads    = 0;
        int32_t post_num_cpus   = 0;
        int32_t post_cpus[256]  = {0};
        int32_t bar_team_size   = 0;
    };

    struct RcConsLiveLeaseWire {
        uint32_t seq            = 0;
        int32_t  caf_threads    = 0;
        int32_t  caf_num_cpus   = 0;
        int32_t  caf_cpus[256]  = {0};
        int32_t  post_threads   = 0;
        int32_t  post_num_cpus  = 0;
        int32_t  post_cpus[256] = {0};
    };

    auto writeLiveLease = [](RcConsLiveLeaseWire *lw,
                             int32_t cafT, const std::vector<int> &cafCpus,
                             int32_t postT, const std::vector<int> &postCpus) {
        if (!lw) return;
        uint32_t s = __atomic_load_n(&lw->seq, __ATOMIC_RELAXED);
        __atomic_store_n(&lw->seq, s + 1u, __ATOMIC_RELEASE);
        lw->caf_threads = cafT;
        const int nc = std::min<int>(256, static_cast<int>(cafCpus.size()));
        lw->caf_num_cpus = nc;
        for (int i = 0; i < nc; ++i) lw->caf_cpus[i] = cafCpus[static_cast<size_t>(i)];
        lw->post_threads = postT;
        const int np = std::min<int>(256, static_cast<int>(postCpus.size()));
        lw->post_num_cpus = np;
        for (int i = 0; i < np; ++i) lw->post_cpus[i] = postCpus[static_cast<size_t>(i)];
        __atomic_store_n(&lw->seq, s + 2u, __ATOMIC_RELEASE);
    };

    auto buildOneAncestorFn = [&](size_t ai,
                                  const CpuSocketInfo &slot,
                                  int targetPhysSock,
                                  bool pinnedSocket,
                                  bool isFullNode,
                                  bool deferredBarLease,
                                  bool &holdsFullNode,
                                  int &holdsAssignedSock,
                                  int &holdsReservedSock,
                                  bool &holdsPreBar,
                                  bool &outEarlyRefPublished,
                                  uint64_t &outRefBytes) -> double {
        const auto &sp = plan.subproblemsPostOrder[ai];
        auto &st = ancStates[ai];
        /* Float deferredBarLease CAF across all node CPUs while LASTZ runs; pin full-node CAF to 1 NUMA socket
         * on multi-socket servers (>=16C/socket) to avoid cross-socket UPI latency on pointer/graph sweeps, then
         * expand to full dual-socket 144T/72C at the BAR handshake! */
        const bool numaLocalFullCaf = (nPhysSocks >= 2 && sockets.size() >= 2 && sockets[0].numThreads >= 16);
        const size_t cafFullSockIdx = (targetPhysSock >= 0 && static_cast<size_t>(targetPhysSock) < sockets.size())
                                          ? static_cast<size_t>(targetPhysSock)
                                          : 0u;
        const int fullNodeCafThreads = (isFullNode && numaLocalFullCaf)
                                           ? std::max(1, std::min(physConsCores, sockets[cafFullSockIdx].numThreads))
                                           : std::max(1, slot.numThreads);
        const std::vector<int> &fullNodeCafCpus =
            (isFullNode && numaLocalFullCaf && !sockets[cafFullSockIdx].cpus.empty())
                ? sockets[cafFullSockIdx].cpus
                : slot.cpus;
        const std::vector<int> *pinPtr = (deferredBarLease || fullNodeCafCpus.empty()) ? nullptr : &fullNodeCafCpus;
        const int chainThreads = deferredBarLease
                                     ? std::max(1, std::min(12, slot.numThreads))
                                     : std::max(1, slot.numThreads);
        const double tAnc0 = nowSec();
        const size_t ordNum = launchedAncSeq.fetch_add(1) + 1;

        {
            std::lock_guard<std::mutex> lk(logMutex);
            logProgress("Reconstructing ancestor " + sp.eventName + " (" +
                        std::to_string(ordNum) + "/" + std::to_string(nAnc) +
                        ", ingroups=" + std::to_string(sp.ingroups.size()) +
                        ", outgroups=" + std::to_string(sp.outgroups.size()) +
                        ", consCores=" + std::to_string(slot.numThreads) +
                        (deferredBarLease ? ", elasticCAF->BAR" : "") +
                        (pinnedSocket ? (", socket=" + std::to_string(slot.nodeId)) : "") + ")...");
        }

        /* Finalize per-ingroup outgroup PAFs (parallel in-memory invert if trimIngroups=1) */
        std::vector<std::string> ogPafBuffers;
        for (auto &oc : st.ogChains) {
            size_t sz = 0;
            for (const auto &s : oc.stageDechunkedPafs) sz += s.size();
            if (sz == 0) {
                oc.stageDechunkedPafs.clear();
                continue;
            }
            std::string mergedOg;
            mergedOg.reserve(sz);
            for (auto &s : oc.stageDechunkedPafs) {
                mergedOg += s;
                s.clear();
            }
            oc.stageDechunkedPafs.clear();
            if (config.trimIngroups && !mergedOg.empty()) {
                std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                char *invBuf = nullptr;
                size_t invLen = 0;
                if (rc_paffy_invert_mem(mergedOg.data(), mergedOg.size(), chainThreads, &invBuf, &invLen) != 0) {
                    std::free(invBuf);
                    throw std::runtime_error("rc_paffy_invert_mem failed on outgroup PAF");
                }
                mergedOg.assign(invBuf ? invBuf : "", invLen);
                std::free(invBuf);
            }
            ogPafBuffers.push_back(std::move(mergedOg));
        }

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
                            "pairsec_" + std::to_string(idx), chainThreads));
                    }
                }

                std::string chainedIg = runChainAlignmentsGroup(
                    st.ingroupPairPafs, /*includeInverted=*/true, config, bins, ancDir, "ig", chainThreads);
                std::string chainedOg = runChainAlignmentsGroup(
                    ogPafBuffers, /*includeInverted=*/false, config, bins, ancDir, "og", chainThreads);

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
                    allBufs, /*includeInverted=*/true, config, bins, ancDir, "all", chainThreads);
            }
        }

        std::unordered_map<std::string, std::string> subSeqMap;
        {
            std::lock_guard<std::mutex> lk(dagMtx);
            for (const auto &ig : sp.ingroups) subSeqMap[ig] = readyFasta.at(ig);
            for (const auto &og : sp.outgroups) subSeqMap[og] = readyFasta.at(og);
        }

        if (!sp.outgroups.empty() && config.trimOutgroups) {
            std::vector<std::string> ogInPaths(sp.outgroups.size());
            std::vector<std::string> ogOutPaths(sp.outgroups.size());
            std::vector<const char *> ogInPtrs(sp.outgroups.size());
            std::vector<const char *> ogOutPtrs(sp.outgroups.size());
            for (size_t oi = 0; oi < sp.outgroups.size(); ++oi) {
                const std::string &ogName = sp.outgroups[oi];
                ogInPaths[oi]  = subSeqMap.at(ogName);
                ogOutPaths[oi] = (ancDir / ("og_" + std::to_string(oi) + ".trim.fa")).string();
                ogInPtrs[oi]   = ogInPaths[oi].c_str();
                ogOutPtrs[oi]  = ogOutPaths[oi].c_str();
                subSeqMap[ogName] = ogOutPaths[oi];
            }
            char *upBuf = nullptr;
            size_t upLen = 0;
            {
                std::lock_guard<std::mutex> ompLk(chainOmpMutex);
                int urc = rc_paffy_trim_outgroups_upconvert_mem(
                    chainedFinalPaf.data(), chainedFinalPaf.size(),
                    ogInPtrs.data(), ogOutPtrs.data(), sp.outgroups.size(),
                    config.trimOutgroupFlanking, chainThreads, &upBuf, &upLen);
                if (urc != 0) {
                    std::free(upBuf);
                    throw std::runtime_error("rc_paffy_trim_outgroups_upconvert_mem failed (rc=" + std::to_string(urc) + ")");
                }
            }
            chainedFinalPaf.assign(upBuf ? upBuf : "", upLen);
            std::free(upBuf);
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

        const int initConsThreads = deferredBarLease
                                        ? std::max(1, std::min(8, slot.numThreads))
                                        : fullNodeCafThreads;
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
            "--threads", std::to_string(initConsThreads)
        };
        if (useSec) {
            consCmd.push_back("--secondaryAlignments");
            consCmd.push_back(secPaf.string());
        }
        if (hasConstraints) {
            consCmd.push_back("--constraintAlignments");
            consCmd.push_back(conPaf.string());
        }

        const char *earlyRefEnv = std::getenv("RC_EARLY_REF_RELEASE");
        const bool allowEarlyRef = !(earlyRefEnv && std::string(earlyRefEnv) == "0");
        bool wantEarlyRef = false;
        if (allowEarlyRef) {
            std::lock_guard<std::mutex> lk(dagMtx);
            auto itRc = remainingConsumers.find(sp.eventName);
            wantEarlyRef = (itRc != remainingConsumers.end() && itRc->second > 1);
        }

        const bool useHandshake = deferredBarLease || (isFullNode && (allowFullSmtBar || numaLocalFullCaf));
        if (useHandshake || wantEarlyRef) {
            int notifyPipe[2] = {-1, -1};
            int ackPipe[2]    = {-1, -1};
            int refPipe[2]    = {-1, -1};
            std::vector<std::pair<std::string, std::string>> consEnv;
            std::vector<int> passFds;

            if (useHandshake) {
                if (::pipe2(notifyPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(notifyPipe) failed");
                if (::pipe2(ackPipe, O_CLOEXEC) != 0) {
                    ::close(notifyPipe[0]); ::close(notifyPipe[1]);
                    throw std::runtime_error("pipe2(ackPipe) failed");
                }
                consEnv.emplace_back("RC_CONS_BAR_NOTIFY_FD", std::to_string(notifyPipe[1]));
                consEnv.emplace_back("RC_CONS_BAR_ACK_FD",    std::to_string(ackPipe[0]));
                passFds.push_back(notifyPipe[1]);
                passFds.push_back(ackPipe[0]);
            }

            if (wantEarlyRef) {
                if (::pipe2(refPipe, O_CLOEXEC) == 0) {
                    consEnv.emplace_back("RC_CONS_REF_READY_FD", std::to_string(refPipe[1]));
                    passFds.push_back(refPipe[1]);
                } else {
                    wantEarlyRef = false;
                }
            }

            /* Shared live lease page so elastic CAF scales immediately when LASTZ drains
             * and full-node consolidated can narrow to 1 socket during c2h upon early .ref.fa release */
            int leaseFd = -1;
            RcConsLiveLeaseWire *leasePtr = nullptr;
            if (useHandshake || (wantEarlyRef && nPhysSocks >= 2 && !sockets.empty())) {
                fs::path lp = ancDir / ".rc_live_lease";
                leaseFd = ::open(lp.c_str(), O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
                if (leaseFd >= 0) {
                    (void)::unlink(lp.c_str());
                    if (::ftruncate(leaseFd, 4096) == 0) {
                        void *mp = ::mmap(nullptr, 4096, PROT_READ | PROT_WRITE, MAP_SHARED, leaseFd, 0);
                        if (mp != MAP_FAILED) {
                            leasePtr = static_cast<RcConsLiveLeaseWire *>(mp);
                            std::memset(leasePtr, 0, sizeof(*leasePtr));
                            writeLiveLease(leasePtr, initConsThreads,
                                           deferredBarLease ? std::vector<int>{} : fullNodeCafCpus,
                                           isFullNode ? physConsCores : 0,
                                           isFullNode ? allNodePhysCpus : std::vector<int>{});
                            consEnv.emplace_back("RC_CONS_LEASE_FD", std::to_string(leaseFd));
                            passFds.push_back(leaseFd);
                        } else {
                            ::close(leaseFd);
                            leaseFd = -1;
                        }
                    } else {
                        ::close(leaseFd);
                        leaseFd = -1;
                    }
                }
            }

            bool leaseStop = false;
            std::thread leaseWatcher;
            if (leasePtr != nullptr && deferredBarLease) {
                leaseWatcher = std::thread([&]() {
                    std::unique_lock<std::mutex> lk(dagMtx);
                    bool cafExpandedFull = false;
                    bool cafExpandedSock = false;
                    while (!leaseStop) {
                        bool upgradedToFull = false;
                        bool upgradedToSock = false;
                        int  upCafTLog      = physConsCores;
                        /* Expand CAF threads opportunistically WITHOUT setting fullNodeConsBusy so late-arriving
                         * outgroup/early-ref LASTZ batches are NEVER blocked behind a CAF phase! */
                        if (!cafExpandedFull &&
                            isAlignDrainedLocked() &&
                            inFlightConsCount == 1 && readyAncQueue.empty() &&
                            !fullNodeAlignBusy && !fullNodeConsBusy) {
                            cafExpandedFull = true;
                            upgradedToFull  = true;
                            const int upCafT = numaLocalFullCaf
                                                   ? std::max(1, std::min(physConsCores, sockets[cafFullSockIdx].numThreads))
                                                   : physConsCores;
                            upCafTLog = upCafT;
                            const std::vector<int> &upCafCpus =
                                (numaLocalFullCaf && !sockets[cafFullSockIdx].cpus.empty())
                                    ? sockets[cafFullSockIdx].cpus
                                    : allNodePhysCpus;
                            writeLiveLease(leasePtr, upCafT, upCafCpus,
                                           physConsCores, allNodePhysCpus);
                        } else if (!cafExpandedFull && !cafExpandedSock &&
                                   targetPhysSock >= 0 && static_cast<size_t>(targetPhysSock) < nPhysSocks &&
                                   isAlignDrainedLocked() &&
                                   physSockConsReserved[static_cast<size_t>(targetPhysSock)] == 0 &&
                                   !anyAlignBusyOnPhysSockLocked(static_cast<size_t>(targetPhysSock))) {
                            cafExpandedSock = true;
                            upgradedToSock  = true;
                            writeLiveLease(leasePtr, std::max(1, slot.numThreads), slot.cpus,
                                           std::max(1, slot.numThreads), slot.cpus);
                        }
                        if (upgradedToFull || upgradedToSock) {
                            std::lock_guard<std::mutex> llk(logMutex);
                            logProgress("Elastic CAF live lease upgrade for " + sp.eventName + ": " +
                                        (upgradedToFull
                                             ? (numaLocalFullCaf
                                                    ? ("expanded to NUMA-local CAF (" + std::to_string(upCafTLog) +
                                                       "C) + full-node post (" + std::to_string(physConsCores) + "C)")
                                                    : ("expanded to full node (" + std::to_string(physConsCores) + "C)"))
                                             : ("expanded to socket " + std::to_string(targetPhysSock) + " (" +
                                                std::to_string(std::max(1, slot.numThreads)) + "C)")));
                        }
                        if (cafExpandedFull) break;
                        dagCv.wait(lk, [&]() {
                            if (leaseStop) return true;
                            if (!cafExpandedFull &&
                                isAlignDrainedLocked() &&
                                inFlightConsCount == 1 && readyAncQueue.empty() &&
                                !fullNodeAlignBusy && !fullNodeConsBusy) {
                                return true;
                            }
                            if (!cafExpandedFull && !cafExpandedSock &&
                                targetPhysSock >= 0 && static_cast<size_t>(targetPhysSock) < nPhysSocks &&
                                isAlignDrainedLocked() &&
                                physSockConsReserved[static_cast<size_t>(targetPhysSock)] == 0 &&
                                !anyAlignBusyOnPhysSockLocked(static_cast<size_t>(targetPhysSock))) {
                                return true;
                            }
                            return false;
                        });
                    }
                });
            }

            std::thread barLeaseWaiter;
            if (useHandshake) {
                barLeaseWaiter = std::thread([&, rfd = notifyPipe[0], wfd = ackPipe[1]]() {
                    uint8_t tag = 0;
                    if (readPipeExact(rfd, &tag, 1) && tag == static_cast<uint8_t>('B')) {
                        RcConsBarGrantWire grant{};
                        int grantedT = std::max(1, slot.numThreads);
                        bool upgradedFull = false;
                        bool usedSmtBar   = false;
                        int  chosenSock   = targetPhysSock;
                        {
                            std::unique_lock<std::mutex> lk(dagMtx);
                            /* CAF has finished: stop elastic CAF watcher so it never touches leasePtr during Ref/c2h! */
                            leaseStop = true;
                            dagCv.notify_all();

                            auto canUpgradeFullLocked = [&]() -> bool {
                                return holdsFullNode ||
                                       (isAlignDrainedLocked() && inFlightConsCount == 1 &&
                                        readyAncQueue.empty() && !fullNodeAlignBusy && !fullNodeConsBusy);
                            };

                            if (!canUpgradeFullLocked() &&
                                targetPhysSock >= 0 && static_cast<size_t>(targetPhysSock) < nPhysSocks) {
                                const size_t prefPs = static_cast<size_t>(targetPhysSock);
                                ++physSockBarWaiters[prefPs];
                                dagCv.notify_all();
                                dagCv.wait(lk, [&]() {
                                    if (!fatalErr.empty()) return true;
                                    if (canUpgradeFullLocked()) return true;
                                    if (!fullNodeConsBusy &&
                                        (holdsReservedSock == static_cast<int>(prefPs) ||
                                         (physSockConsReserved[prefPs] == 0 && !anyAlignBusyOnPhysSockLocked(prefPs)))) {
                                        return true;
                                    }
                                    if (!fullNodeConsBusy && isAlignDrainedLocked()) {
                                        for (size_t ps = 0; ps < nPhysSocks; ++ps) {
                                            if (physSockConsReserved[ps] == 0 && !anyAlignBusyOnPhysSockLocked(ps)) {
                                                return true;
                                            }
                                        }
                                    }
                                    return false;
                                });
                                --physSockBarWaiters[prefPs];
                            }

                            if (fatalErr.empty() && canUpgradeFullLocked()) {
                                /* Full-node critical path BAR! Expand up to 144T SMT when unrestricted! */
                                if (!holdsFullNode) {
                                    if (holdsReservedSock >= 0) {
                                        --physSockConsReserved[static_cast<size_t>(holdsReservedSock)];
                                        holdsReservedSock = -1;
                                    }
                                    if (holdsAssignedSock >= 0) {
                                        --physSockConsAssigned[static_cast<size_t>(holdsAssignedSock)];
                                        holdsAssignedSock = -1;
                                    }
                                    fullNodeConsBusy = true;
                                    holdsFullNode    = true;
                                }
                                upgradedFull        = true;
                                usedSmtBar          = allowFullSmtBar;
                                grantedT            = fullBarThreads;
                                grant.granted_threads = grantedT;
                                const int ncp = std::min<int>(256, static_cast<int>(fullBarCpus.size()));
                                grant.num_cpus = ncp;
                                for (int i = 0; i < ncp; ++i) grant.cpus[i] = fullBarCpus[static_cast<size_t>(i)];
                                grant.post_threads = physConsCores;
                                const int npp = std::min<int>(256, static_cast<int>(allNodePhysCpus.size()));
                                grant.post_num_cpus = npp;
                                for (int i = 0; i < npp; ++i) grant.post_cpus[i] = allNodePhysCpus[static_cast<size_t>(i)];
                                writeLiveLease(leasePtr, physConsCores, allNodePhysCpus,
                                               physConsCores, allNodePhysCpus);
                            } else if (fatalErr.empty() &&
                                       targetPhysSock >= 0 && static_cast<size_t>(targetPhysSock) < nPhysSocks) {
                                size_t usePs = static_cast<size_t>(targetPhysSock);
                                if (holdsReservedSock >= 0) {
                                    usePs = static_cast<size_t>(holdsReservedSock);
                                } else if (physSockConsReserved[usePs] > 0 || anyAlignBusyOnPhysSockLocked(usePs)) {
                                    for (size_t ps = 0; ps < nPhysSocks; ++ps) {
                                        if (physSockConsReserved[ps] == 0 && !anyAlignBusyOnPhysSockLocked(ps)) {
                                            usePs = ps;
                                            break;
                                        }
                                    }
                                }
                                chosenSock = static_cast<int>(usePs);
                                if (holdsAssignedSock != chosenSock) {
                                    if (holdsAssignedSock >= 0) {
                                        --physSockConsAssigned[static_cast<size_t>(holdsAssignedSock)];
                                    }
                                    ++physSockConsAssigned[usePs];
                                    holdsAssignedSock = chosenSock;
                                }
                                if (holdsReservedSock < 0) {
                                    ++physSockConsReserved[usePs];
                                    holdsReservedSock = chosenSock;
                                }
                                const CpuSocketInfo &useSlot = (usePs < sockets.size()) ? sockets[usePs] : slot;
                                grantedT = std::max(1, std::min(useSlot.numThreads, std::max(1, consCores / 2)));
                                grant.granted_threads = grantedT;
                                const int ncp = std::min<int>(256, static_cast<int>(useSlot.cpus.size()));
                                grant.num_cpus = ncp;
                                for (int i = 0; i < ncp; ++i) grant.cpus[i] = useSlot.cpus[static_cast<size_t>(i)];
                                writeLiveLease(leasePtr, grantedT, useSlot.cpus, grantedT, useSlot.cpus);
                            } else {
                                grant.granted_threads = grantedT;
                                grant.num_cpus        = 0;
                            }

                            if (holdsPreBar) {
                                --inFlightPreBarCount;
                                holdsPreBar = false;
                            }
                            dagCv.notify_all();
                        }
                        {
                            std::lock_guard<std::mutex> lk(logMutex);
                            logProgress("BAR phase lease for " + sp.eventName + ": granted " +
                                        std::to_string(grantedT) + (usedSmtBar ? " SMT threads" : " cores") +
                                        (upgradedFull
                                             ? " (full node critical path!)"
                                             : (chosenSock >= 0 ? (" (socket " + std::to_string(chosenSock) + ")") : "")));
                        }
                        (void)writePipeExact(wfd, &grant, sizeof(grant));
                    }
                    ::close(rfd);
                    ::close(wfd);
                });
            }

            std::thread refReadyWaiter;
            if (wantEarlyRef) {
                refReadyWaiter = std::thread([&, rrfd = refPipe[0]]() {
                    uint8_t rtag = 0;
                    const bool gotR = readPipeExact(rrfd, &rtag, 1) && rtag == static_cast<uint8_t>('R');
                    ::close(rrfd);
                    if (!gotR) return;
                    bool countedPostproc = false;
                    try {
                        const uint64_t rb = fs::file_size(st.refFaPath);
                        bool publish = false;
                        {
                            std::lock_guard<std::mutex> lk(dagMtx);
                            if (!fatalErr.empty()) return;
                            outRefBytes = rb;
                            genomeFileBytes[sp.eventName] = rb;
                            auto itSelf = remainingConsumers.find(sp.eventName);
                            if (itSelf != remainingConsumers.end() && itSelf->second > 1) {
                                readyFasta[sp.eventName] = st.refFaPath.string();
                                outEarlyRefPublished     = true;
                                publish                  = true;
                                ++activeAlignPostproc;
                                countedPostproc          = true;
                            }
                        }
                        if (!publish) return;

                        const int earlyThreads = (totalCores >= 16)
                                                     ? std::min(24, std::max(8, totalCores / 3))
                                                     : std::max(1, std::min(8, totalCores));
                        {
                            std::lock_guard<std::mutex> dlk(discoverMtx);
                            discoverAndEnqueueLocked(earlyThreads);
                        }

                        /* If full-node consolidated unlocked new LASTZ batches during its final c2h tail,
                         * narrow consolidated to Socket (nPhysSocks-1) so Socket 0 starts aligning immediately! */
                        bool narrowed = false;
                        size_t keepPs = 0;
                        {
                            std::lock_guard<std::mutex> lk(dagMtx);
                            if (countedPostproc) {
                                --activeAlignPostproc;
                                countedPostproc = false;
                            }
                            if (fatalErr.empty() && !alignQueue.empty() && holdsFullNode &&
                                nPhysSocks >= 2 && sockets.size() >= nPhysSocks) {
                                keepPs = nPhysSocks - 1;
                                if (physSockConsAssigned[keepPs] == 0 && physSockConsReserved[keepPs] == 0) {
                                    const auto &ks = sockets[keepPs];
                                    if (leasePtr != nullptr) {
                                        writeLiveLease(leasePtr, ks.numThreads, ks.cpus, ks.numThreads, ks.cpus);
                                    }
                                    fullNodeConsBusy = false;
                                    holdsFullNode    = false;
                                    ++physSockConsAssigned[keepPs];
                                    ++physSockConsReserved[keepPs];
                                    holdsAssignedSock = static_cast<int>(keepPs);
                                    holdsReservedSock = static_cast<int>(keepPs);
                                    narrowed          = true;
                                }
                            }
                            dagCv.notify_all();
                        }
                        {
                            std::lock_guard<std::mutex> llk(logMutex);
                            logProgress("Early reference release for " + sp.eventName +
                                        ": downstream LASTZ staged during c2h" +
                                        (narrowed ? (" (Socket 0 freed for LASTZ, Socket " +
                                                     std::to_string(keepPs) + " finishing c2h)")
                                                  : ""));
                        }
                    } catch (const std::exception &e) {
                        std::lock_guard<std::mutex> lk(dagMtx);
                        if (countedPostproc) {
                            --activeAlignPostproc;
                            countedPostproc = false;
                        }
                        if (fatalErr.empty()) fatalErr = std::string("Early reference release failed: ") + e.what();
                        dagCv.notify_all();
                    }
                });
            }

            std::exception_ptr subEx;
            try {
                SubprocResult cres = runSubprocess(consCmd, ancDir.string(), consEnv, nullptr, "", false, true, pinPtr, &passFds);
                forwardConsTiming(cres.stderrBytes);
            } catch (...) {
                subEx = std::current_exception();
            }
            {
                std::lock_guard<std::mutex> lk(dagMtx);
                leaseStop = true;
                dagCv.notify_all();
            }
            if (leaseWatcher.joinable()) leaseWatcher.join();
            if (barLeaseWaiter.joinable()) barLeaseWaiter.join();
            if (refReadyWaiter.joinable()) refReadyWaiter.join();
            if (leasePtr != nullptr) {
                ::munmap(leasePtr, 4096);
            }
            if (subEx) std::rethrow_exception(subEx);
        } else {
            SubprocResult cres = runSubprocess(consCmd, ancDir.string(), {}, nullptr, "", false, true, pinPtr);
            forwardConsTiming(cres.stderrBytes);
        }
        fs::remove_all(ancDir);
        return nowSec() - tAnc0;
    };

    /* Seed initial Wave-0 alignments across all leaf genomes at full totalCores */
    {
        std::lock_guard<std::mutex> dlk(discoverMtx);
        discoverAndEnqueueLocked(totalCores);
    }

    /* v8-W6: streaming leaf-preprocessing reader — publishes each finished leaf and discovers its pairs at once */
    std::thread ppReader;
    if (ppReadFd >= 0) {
        ppReader = std::thread([&]() {
            const size_t nLeaves = leafInfos.size();
            const int ppHelperThreads = std::max(8, totalCores / 4);
            std::string buf;
            char tmp[4096];
            bool failed = false;
            for (;;) {
                ssize_t r = ::read(ppReadFd, tmp, sizeof(tmp));
                if (r < 0 && errno == EINTR) continue;
                if (r <= 0) break;
                buf.append(tmp, static_cast<size_t>(r));
                size_t nl;
                while ((nl = buf.find('\n')) != std::string::npos) {
                    std::string ev = buf.substr(0, nl);
                    buf.erase(0, nl + 1);
                    if (ev.empty()) continue;
                    if (ev[0] == '!') {
                        failed = true;
                        std::lock_guard<std::mutex> lk(dagMtx);
                        if (fatalErr.empty()) fatalErr = "Leaf genome preprocessing failed: " + ev.substr(1);
                        dagCv.notify_all();
                        continue;
                    }
                    try {
                        PreprocessedGenomeInfo inf = collectPreprocessedGenome(ev, ppDir);
                        auto &slot = leafInfos.at(ev);
                        slot.totalBases = inf.totalBases;
                        slot.numContigs = inf.numContigs;
                        slot.fileBytes  = inf.fileBytes;
                        {
                            std::lock_guard<std::mutex> lk(dagMtx);
                            readyFasta[ev]      = inf.fastaPath;
                            genomeFileBytes[ev] = inf.fileBytes;
                        }
                        const int left = --pendingLeaves;
                        {
                            std::lock_guard<std::mutex> llk(logMutex);
                            logProgress("Leaf genome " + ev + " preprocessed (" +
                                        std::to_string(nLeaves - static_cast<size_t>(left)) + "/" +
                                        std::to_string(nLeaves) + ")");
                            if (left == 0) {
                                stats.preprocessSeconds = nowSec() - tPp0;
                                logProgress("Leaf preprocessing (Red masking) finished in " +
                                            std::to_string(stats.preprocessSeconds) + "s");
                            }
                        }
                        {
                            std::lock_guard<std::mutex> dlk(discoverMtx);
                            discoverAndEnqueueLocked(ppHelperThreads);
                        }
                    } catch (const std::exception &e) {
                        failed = true;
                        std::lock_guard<std::mutex> lk(dagMtx);
                        if (fatalErr.empty()) fatalErr = std::string("Leaf genome publish failed: ") + e.what();
                    }
                    {
                        std::lock_guard<std::mutex> lk(dagMtx);
                        dagCv.notify_all();
                    }
                }
            }
            ::close(ppReadFd);
            int st = 0;
            (void)::waitpid(ppPid, &st, 0);
            if (!failed && (pendingLeaves.load() != 0 || !WIFEXITED(st) || WEXITSTATUS(st) != 0)) {
                std::lock_guard<std::mutex> lk(dagMtx);
                if (fatalErr.empty()) fatalErr = "Leaf genome preprocessing manager exited abnormally";
            }
            std::lock_guard<std::mutex> lk(dagMtx);
            dagCv.notify_all();
        });
    }

    /* Launch persistent NUMA socket alignment coordinators */
    std::vector<std::thread> alignWorkers;
    alignWorkers.reserve(nWorkers);
    for (size_t s = 0; s < nWorkers; ++s) {
        alignWorkers.emplace_back([&, s]() {
            for (;;) {
                TargetBatchGroup grp;
                CpuSocketInfo runSock = sockets[s];
                bool useFullNode = false;
                {
                    std::unique_lock<std::mutex> lk(dagMtx);
                    const size_t myPhys = s;
                    dagCv.wait(lk, [&]() {
                        if (!fatalErr.empty() || completedAncestors >= nAnc) return true;
                        if (fullNodeConsBusy || fullNodeAlignBusy ||
                            physSockConsReserved[myPhys] > 0 || physSockBarWaiters[myPhys] > 0) {
                            return false;
                        }
                        return !alignQueue.empty();
                    });
                    if (!fatalErr.empty() || completedAncestors >= nAnc) return;

                    /* Prefer a queued batch matching this socket's warm NUMA target index within the active tree height! */
                    size_t pickIdx = alignQueue.size() - 1u;
                    const size_t topD = alignQueue.back().maxDistToRoot;
                    const size_t topH = alignQueue.back().minTreeHeight;
                    if (!workerWarmTargetKey[s].empty()) {
                        for (size_t qi = alignQueue.size(); qi > 0; ) {
                            --qi;
                            if (alignQueue[qi].maxDistToRoot != topD || alignQueue[qi].minTreeHeight != topH) break;
                            if (alignQueue[qi].targetCacheKey == workerWarmTargetKey[s]) {
                                pickIdx = qi;
                                break;
                            }
                        }
                    }
                    grp = std::move(alignQueue[pickIdx]);
                    alignQueue.erase(alignQueue.begin() + static_cast<std::ptrdiff_t>(pickIdx));
                    workerWarmTargetKey[s] = grp.targetCacheKey;

                    if (nWorkers == 1 && inFlightConsCount > 0 && totalCores >= 4) {
                        runSock.numThreads    = std::max(1, totalCores / 2);
                        runSock.numSmtThreads = std::max(runSock.numThreads, runSock.numSmtThreads / 2);
                        runSock.cpus.clear();
                        runSock.smtCpus.clear();
                    }
                    workerAlignBusy[s] = true;
                    ++inFlightAlignCount;
                    ++activeAlignPostproc;
                    ++activePostproc;
                }

                std::vector<std::shared_ptr<PairBatchOwner>> completedOwners;
                try {
                    runOneGroupOnSocket(s, grp, runSock, completedOwners);
                } catch (const std::exception &e) {
                    std::lock_guard<std::mutex> lk(dagMtx);
                    if (fatalErr.empty()) fatalErr = e.what();
                }

                /* Release alignment core lease before cascading owner completions so newly ready ancestors see 0 active aligners! */
                {
                    std::lock_guard<std::mutex> lk(dagMtx);
                    workerAlignBusy[s] = false;
                    if (useFullNode) fullNodeAlignBusy = false;
                    --inFlightAlignCount;
                    dagCv.notify_all();
                }

                if (!completedOwners.empty()) {
                    try {
                        for (const auto &doneOw : completedOwners) {
                            handlePairOwnerCompletion(doneOw);
                        }
                    } catch (const std::exception &e) {
                        std::lock_guard<std::mutex> lk(dagMtx);
                        if (fatalErr.empty()) fatalErr = e.what();
                    }
                }

                {
                    std::lock_guard<std::mutex> lk(dagMtx);
                    --activeAlignPostproc;
                    --activePostproc;
                    dagCv.notify_all();
                }
            }
        });
    }

    /* Async ancestor reconstruction launcher: supports both immediate socket/full-node reservation
     * and v5 Two-Phase Elastic CAF->BAR lease (keeping LASTZ at 100% dual-socket speed during CAF!) */
    std::vector<std::thread> consWorkerThreads;
    auto spawnAsyncAncestor = [&](size_t ai,
                                  CpuSocketInfo slot,
                                  int assignedPhysSock,
                                  bool isFullNode,
                                  bool deferredBarLease) {
        ++inFlightConsCount;
        ++activePostproc;
        const bool initHoldsFull   = isFullNode;
        const bool initHoldsPreBar = deferredBarLease;
        const int  initAssigned    = (!isFullNode && assignedPhysSock >= 0) ? assignedPhysSock : -1;
        const int  initReserved    = (!isFullNode && !deferredBarLease && assignedPhysSock >= 0) ? assignedPhysSock : -1;
        if (initHoldsFull) fullNodeConsBusy = true;
        if (initHoldsPreBar) ++inFlightPreBarCount;
        if (initAssigned >= 0) ++physSockConsAssigned[static_cast<size_t>(initAssigned)];
        if (initReserved >= 0) ++physSockConsReserved[static_cast<size_t>(initReserved)];

        consWorkerThreads.emplace_back([&, ai, slot, assignedPhysSock, isFullNode, deferredBarLease,
                                        initHoldsFull, initHoldsPreBar, initAssigned, initReserved]() {
            double elapsed = 0.0;
            bool ok = false;
            bool holdsFullNode     = initHoldsFull;
            bool holdsPreBar       = initHoldsPreBar;
            int  holdsAssignedSock = initAssigned;
            int  holdsReservedSock = initReserved;
            bool earlyRefPublished = false;
            uint64_t earlyRefBytes = 0;
            try {
                elapsed = buildOneAncestorFn(
                    ai, slot, assignedPhysSock,
                    assignedPhysSock >= 0 && !isFullNode,
                    isFullNode,
                    deferredBarLease,
                    holdsFullNode, holdsAssignedSock, holdsReservedSock, holdsPreBar,
                    earlyRefPublished, earlyRefBytes);
                ok = true;
            } catch (const std::exception &e) {
                std::lock_guard<std::mutex> lk(dagMtx);
                if (fatalErr.empty()) fatalErr = e.what();
            }

            /* Immediately release BAR socket / full-node lease BEFORE post-discovery so LASTZ resumes at once! */
            {
                std::lock_guard<std::mutex> lk(dagMtx);
                if (holdsPreBar) {
                    --inFlightPreBarCount;
                    holdsPreBar = false;
                }
                if (holdsFullNode) {
                    fullNodeConsBusy = false;
                    holdsFullNode    = false;
                }
                if (holdsReservedSock >= 0) {
                    --physSockConsReserved[static_cast<size_t>(holdsReservedSock)];
                    holdsReservedSock = -1;
                }
                if (holdsAssignedSock >= 0) {
                    --physSockConsAssigned[static_cast<size_t>(holdsAssignedSock)];
                    holdsAssignedSock = -1;
                }
                --inFlightConsCount;
                dagCv.notify_all();
            }

            if (ok) {
                try {
                    const auto &sp = plan.subproblemsPostOrder[ai];
                    auto &st = ancStates[ai];
                    const uint64_t refBytes = earlyRefPublished ? earlyRefBytes : fs::file_size(st.refFaPath);

                    if (!opts.shardSubtreesDir.empty()) {
                        chal::ChalAlignment shardAln;
                        chal::appendCactusSubtree(shardAln,
                                                  st.c2hPath.string(),
                                                  st.c2hFaPath.string(),
                                                  st.halNwPath.string(),
                                                  sp.outgroups,
                                                  std::max(1, slot.numThreads));
                        if (sp.eventName == plan.rootEvent) {
                            shardAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
                            shardAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
                        }
                        fs::path shardOut = fs::path(opts.shardSubtreesDir) / (sp.eventName + ".chal");
                        shardAln.save(shardOut.string(), false, std::max(1, slot.numThreads), 3);
                        if (!wantMonolithicHal) {
                            std::error_code ec;
                            fs::remove(st.c2hPath, ec);
                            fs::remove(st.c2hFaPath, ec);
                            fs::remove(st.halNwPath, ec);
                        }
                    }

                    size_t doneNow = 0;
                    std::vector<std::pair<std::string, std::string>> newlyDeadEvents;
                    std::vector<std::string> unmaskedScratchPaths;
                    {
                        std::lock_guard<std::mutex> lk(dagMtx);
                        if (!earlyRefPublished) {
                            auto itSelf = remainingConsumers.find(sp.eventName);
                            const bool selfHasDownstream = (itSelf != remainingConsumers.end() && itSelf->second > 1);
                            genomeFileBytes[sp.eventName] = refBytes;
                            if (selfHasDownstream) {
                                readyFasta[sp.eventName] = st.refFaPath.string();
                            }
                        }

                        for (const auto &[ig, umFa] : st.effectiveIngroupFasta) {
                            auto itR = readyFasta.find(ig);
                            if (itR == readyFasta.end() || umFa != itR->second) {
                                unmaskedScratchPaths.push_back(umFa);
                            }
                        }
                        st.effectiveIngroupFasta.clear();

                        std::set<std::string> consumedBySp;
                        consumedBySp.insert(sp.eventName); /* release self-pin (+1) */
                        for (const auto &ig : sp.ingroups) consumedBySp.insert(ig);
                        for (const auto &og : sp.outgroups) consumedBySp.insert(og);
                        for (const auto &ev : consumedBySp) {
                            auto itRc = remainingConsumers.find(ev);
                            if (itRc != remainingConsumers.end() && itRc->second > 0) {
                                --itRc->second;
                                if (itRc->second == 0) {
                                    auto itFa = readyFasta.find(ev);
                                    std::string deadPath = (itFa != readyFasta.end())
                                                               ? itFa->second
                                                               : ((ev == sp.eventName) ? st.refFaPath.string() : std::string());
                                    const bool keepForVal = opts.validateHal && (leafInfos.count(ev) > 0);
                                    if (!keepForVal) {
                                        readyFasta.erase(ev);
                                    }
                                    newlyDeadEvents.emplace_back(ev, std::move(deadPath));
                                }
                            }
                        }

                        st.consolidatedDone = true;
                        doneNow             = ++completedAncestors;
                    }

                    /* Reclaim dead virtual chunks and temporary .ref.fa files immediately outside dagMtx */
                    {
                        std::error_code ec;
                        fs::remove_all(stageRoot / ("unmask_" + sp.eventName), ec);
                    }
                    if (!unmaskedScratchPaths.empty() || !newlyDeadEvents.empty()) {
                        std::lock_guard<std::mutex> clk(chunkCacheMutex);
                        for (const auto &up : unmaskedScratchPaths) {
                            chunkCache.erase(up);
                        }
                        for (const auto &[ev, deadPath] : newlyDeadEvents) {
                            if (!deadPath.empty()) {
                                chunkCache.erase(deadPath);
                            }
                        }
                    }
                    for (const auto &[ev, deadPath] : newlyDeadEvents) {
                        const bool keepForVal = opts.validateHal && (leafInfos.count(ev) > 0);
                        if (!keepForVal && !deadPath.empty()) {
                            std::error_code ec;
                            fs::remove(deadPath, ec);
                        }
                        reclaimedSeqEventsAtomic.fetch_add(1, std::memory_order_relaxed);
                    }
                    {
                        std::lock_guard<std::mutex> lk(logMutex);
                        logProgress("Ancestor " + sp.eventName + " (" + std::to_string(doneNow) + "/" +
                                    std::to_string(nAnc) + ") completed in " + std::to_string(elapsed) + "s");
                    }
                    {
                        std::lock_guard<std::mutex> dlk(discoverMtx);
                        const int midThreads = (totalCores >= 16)
                                                   ? std::min(32, std::max(8, totalCores / 2))
                                                   : std::max(1, std::min(16, totalCores));
                        discoverAndEnqueueLocked(midThreads);
                    }
                } catch (const std::exception &e) {
                    std::lock_guard<std::mutex> lk(dagMtx);
                    if (fatalErr.empty()) fatalErr = e.what();
                }
            }

            {
                std::lock_guard<std::mutex> lk(dagMtx);
                --activePostproc;
                dagCv.notify_all();
            }
        });
    };

    /* Event-driven coordinator loop: dispatches ready ancestors concurrently with lastz or across sibling sockets */
    {
        std::unique_lock<std::mutex> lk(dagMtx);
        while (fatalErr.empty() && completedAncestors < nAnc) {
            bool launchedAny = false;

            if (!readyAncQueue.empty() && !fullNodeConsBusy && !fullNodeAlignBusy) {
                const bool alignActive = !isAlignDrainedLocked();

                if (alignActive) {
                    /* Two-Phase Pipelined Elastic CAF->BAR overlap:
                     *  1. First ready ancestor launches CAF immediately without halting either socket's LASTZ workers.
                     *  2. On dual-socket nodes, once that ancestor enters BAR on Socket 1 (inFlightPreBarCount == 0),
                     *     a second ready ancestor pipelines its ~1.3-core m2b+CAF in the background so Socket 1 BAR
                     *     never stalls behind a 350s serial CAF bubble (keeping Socket 0 100% dedicated to LASTZ!). */
                    const size_t maxOverlapCons = (nPhysSocks >= 2 && totalCores >= 16 && consCores >= 8) ? 2u : 1u;
                    if (inFlightPreBarCount == 0 && inFlightConsCount < maxOverlapCons &&
                        totalCores >= 4 && consCores >= 2) {
                        size_t candAi = readyAncQueue.front();
                        const uint64_t marginBytes = (inFlightConsCount > 0) ? (18ULL << 30) : (10ULL << 30);
                        lk.unlock();
                        uint64_t needRam  = estimateAncestorRamBytes(candAi) + marginBytes;
                        uint64_t availRam = queryMemAvailableBytes();
                        lk.lock();

                        if (fatalErr.empty() && !readyAncQueue.empty() && readyAncQueue.front() == candAi &&
                            inFlightPreBarCount == 0 && inFlightConsCount < maxOverlapCons &&
                            !fullNodeAlignBusy && !fullNodeConsBusy && needRam <= availRam) {
                            readyAncQueue.pop_front();
                            if (nPhysSocks >= 2 && !sockets.empty()) {
                                const size_t consPs = nPhysSocks - 1;
                                CpuSocketInfo slot = sockets[consPs];
                                slot.numThreads = std::max(1, std::min(slot.numThreads, std::max(1, consCores / 2)));
                                spawnAsyncAncestor(candAi, slot, static_cast<int>(consPs),
                                                   /*isFullNode=*/false, /*deferredBarLease=*/true);
                            } else {
                                CpuSocketInfo slot{};
                                slot.nodeId     = 0;
                                slot.numThreads = std::max(1, consCores / 2);
                                spawnAsyncAncestor(candAi, slot, -1,
                                                   /*isFullNode=*/false, /*deferredBarLease=*/true);
                            }
                            launchedAny = true;
                        }
                    }
                } else {
                    /* No lastz work queued, running, or in postproc: run 2 concurrent sibling ancestors across sockets or 1 full-node! */
                    if (inFlightConsCount == 0) {
                        bool canRunTwo = false;
                        if (readyAncQueue.size() >= 2 && totalCores >= 8 && consCores >= 8) {
                            size_t a0 = readyAncQueue[0];
                            size_t a1 = readyAncQueue[1];
                            lk.unlock();
                            uint64_t needRam  = estimateAncestorRamBytes(a0) + estimateAncestorRamBytes(a1) + (16ULL << 30);
                            uint64_t availRam = queryMemAvailableBytes();
                            lk.lock();
                            if (needRam <= availRam && readyAncQueue.size() >= 2 &&
                                inFlightConsCount == 0 && isAlignDrainedLocked()) {
                                canRunTwo = true;
                            }
                        }

                        if (!fatalErr.empty()) break;

                        if (canRunTwo) {
                            size_t a0 = readyAncQueue.front(); readyAncQueue.pop_front();
                            size_t a1 = readyAncQueue.front(); readyAncQueue.pop_front();
                            if (nPhysSocks >= 2 && sockets.size() >= 2) {
                                CpuSocketInfo s0 = sockets[0];
                                CpuSocketInfo s1 = sockets[nPhysSocks - 1];
                                s0.numThreads = std::max(1, std::min(s0.numThreads, consCores / 2));
                                s1.numThreads = std::max(1, std::min(s1.numThreads, consCores - s0.numThreads));
                                spawnAsyncAncestor(a0, s0, 0, false, false);
                                spawnAsyncAncestor(a1, s1, static_cast<int>(nPhysSocks - 1), false, false);
                            } else {
                                CpuSocketInfo s0{}; s0.numThreads = std::max(1, consCores / 2);
                                CpuSocketInfo s1{}; s1.numThreads = std::max(1, consCores - consCores / 2);
                                spawnAsyncAncestor(a0, s0, -1, false, false);
                                spawnAsyncAncestor(a1, s1, -1, false, false);
                            }
                            launchedAny = true;
                        } else if (!readyAncQueue.empty() && inFlightConsCount == 0 &&
                                   isAlignDrainedLocked()) {
                            size_t a0 = readyAncQueue.front();
                            readyAncQueue.pop_front();
                            CpuSocketInfo fullSlot{};
                            fullSlot.nodeId     = 0;
                            fullSlot.numThreads = physConsCores;
                            fullSlot.cpus       = allNodePhysCpus;
                            spawnAsyncAncestor(a0, fullSlot, -1, true, false);
                            launchedAny = true;
                        }
                    } else if (inFlightConsCount == 1 && nPhysSocks >= 2 && !sockets.empty() &&
                               totalCores >= 8 && consCores >= 8) {
                        /* One physical socket is already reconstructing an ancestor and a second physical socket is free! */
                        int freePs = -1;
                        for (size_t ps = 0; ps < nPhysSocks; ++ps) {
                            if (physSockConsAssigned[ps] == 0 && physSockConsReserved[ps] == 0 &&
                                physSockBarWaiters[ps] == 0 && !anyAlignBusyOnPhysSockLocked(ps)) {
                                freePs = static_cast<int>(ps);
                                break;
                            }
                        }
                        if (freePs >= 0) {
                            size_t candAi = readyAncQueue.front();
                            lk.unlock();
                            uint64_t needRam  = estimateAncestorRamBytes(candAi) + (16ULL << 30);
                            uint64_t availRam = queryMemAvailableBytes();
                            lk.lock();
                            if (fatalErr.empty() && !readyAncQueue.empty() && readyAncQueue.front() == candAi &&
                                !fullNodeConsBusy && isAlignDrainedLocked() &&
                                physSockConsAssigned[static_cast<size_t>(freePs)] == 0 &&
                                physSockConsReserved[static_cast<size_t>(freePs)] == 0 &&
                                physSockBarWaiters[static_cast<size_t>(freePs)] == 0 &&
                                !anyAlignBusyOnPhysSockLocked(static_cast<size_t>(freePs)) && needRam <= availRam) {
                                readyAncQueue.pop_front();
                                CpuSocketInfo slot = sockets[static_cast<size_t>(freePs)];
                                slot.numThreads = std::max(1, std::min(slot.numThreads, std::max(1, consCores / 2)));
                                spawnAsyncAncestor(candAi, slot, freePs, false, false);
                                launchedAny = true;
                            }
                        }
                    }
                }
            }

            if (launchedAny) continue;
            if (!fatalErr.empty() || completedAncestors >= nAnc) break;

            if (inFlightAlignCount == 0 && inFlightConsCount == 0 && activePostproc == 0 &&
                alignQueue.empty() && readyAncQueue.empty() && completedAncestors < nAnc &&
                pendingLeaves.load() == 0) {
                fatalErr = "Internal DAG deadlock: no runnable alignments or ancestors found";
                break;
            }

            dagCv.wait(lk);
        }
        dagCv.notify_all();
    }

    for (auto &th : alignWorkers) {
        if (th.joinable()) th.join();
    }
    for (auto &th : consWorkerThreads) {
        if (th.joinable()) th.join();
    }
    if (ppReader.joinable()) {
        if (!fatalErr.empty() && ppPid > 0) (void)::kill(ppPid, SIGTERM);
        ppReader.join();
    }
    /* Release in-memory virtual genome caches and NUMA companion processes before CHAL export */
    {
        std::lock_guard<std::mutex> lk(chunkCacheMutex);
        chunkCache.clear();
    }
    for (auto &sc : sockComps) sc.shutdown();
    if (haveOrigAffinity) {
        (void)::pthread_setaffinity_np(::pthread_self(), sizeof(origAffinity), &origAffinity);
    }
    if (!fatalErr.empty()) {
        throw std::runtime_error(fatalErr);
    }

    stats.totalChunkPairsAligned = totalAlignedJobsAtomic.load(std::memory_order_relaxed);
    stats.totalAncestorsBuilt    = completedAncestors;
    stats.reclaimedSeqEvents     = reclaimedSeqEventsAtomic.load(std::memory_order_relaxed);
    stats.alignAndConsSeconds    = nowSec() - tDag0;

    /* 4. Clade-shard manifest + optional single-pass in-memory CHAL0001 assembly + validation! */
    const double tHal0 = nowSec();
    if (!opts.shardSubtreesDir.empty()) {
        fs::path mfPath = fs::path(opts.shardSubtreesDir) / "manifest.json";
        std::ostringstream mjs;
        mjs << "{\n  \"root\": \"" << plan.rootEvent << "\",\n"
            << "  \"tree\": \"" << plan.origTree.toNewick() << "\",\n"
            << "  \"shards\": [\n";
        for (size_t i = 0; i < plan.bfsOrderIndices.size(); ++i) {
            const auto &sp = plan.subproblemsPostOrder[plan.bfsOrderIndices[i]];
            mjs << "    {\"ancestor\": \"" << sp.eventName << "\", \"file\": \"" << sp.eventName << ".chal\"}"
                << (i + 1 < plan.bfsOrderIndices.size() ? "," : "") << "\n";
        }
        mjs << "  ]\n}\n";
        std::string ms = mjs.str();
        writeBytesToFile(mfPath.string(), ms.data(), ms.size());
        /* Phase 2.1: Build unified compressed binary `manifest.toc.zst` in parallel! */
        chal::ChalAlignment::buildShardedManifestToc(mfPath.string(), totalCores, 3);
    }

    if (wantMonolithicHal) {
        fs::path outHal(opts.outputHalPath);
        if (outHal.has_parent_path()) {
            fs::create_directories(outHal.parent_path());
        }

        chal::ChalAlignment finalAln;
        for (size_t poIdx : plan.bfsOrderIndices) {
            const auto &sp = plan.subproblemsPostOrder[poIdx];
            const auto &st = ancStates[poIdx];
            const double tA = nowSec();
            chal::appendCactusSubtree(finalAln,
                                      st.c2hPath.string(),
                                      st.c2hFaPath.string(),
                                      st.halNwPath.string(),
                                      sp.outgroups,
                                      totalCores);
            if (consTimingOn) {
                logProgress("[export] appendCactusSubtree " + sp.eventName + " " + std::to_string(nowSec() - tA) + "s");
            }
            /* Free c2h disk/shm space immediately after importing into finalAln */
            fs::remove(st.c2hPath);
            fs::remove(st.c2hFaPath);
        }

        finalAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
        finalAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
        const double tS = nowSec();
        finalAln.save(opts.outputHalPath, /*updateInPlace=*/false, totalCores, /*zstdLevel=*/3);
        if (consTimingOn) logProgress("[export] save " + std::to_string(nowSec() - tS) + "s");
    }

    if (opts.validateHal) {
        const std::string &valTarget = wantMonolithicHal ? opts.outputHalPath : opts.shardSubtreesDir;
        if (!valTarget.empty()) {
            const double tV = nowSec();
            validateChalGenomes(valTarget, leafInfos, totalCores);
            if (consTimingOn) logProgress("[export] validate " + std::to_string(nowSec() - tV) + "s");
        }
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
