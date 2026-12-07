#include "rc_mpi_runner.h"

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

namespace rc_engine {

namespace fs = std::filesystem;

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

struct SubprocResult {
    int         exitCode = 0;
    std::string stdoutBytes;
    std::string stderrBytes;
};

static SubprocResult runSubprocessMpiSafe(const std::vector<std::string> &args,
                                          const std::string &cwd = "",
                                          const std::vector<std::pair<std::string, std::string>> &extraEnv = {},
                                          const std::string *stdinData = nullptr,
                                          const std::string &stdoutFilePath = "",
                                          bool appendStdout = false,
                                          bool checkZero = true) {
    int inPipe[2]  = {-1, -1};
    int outPipe[2] = {-1, -1};
    int errPipe[2] = {-1, -1};

    if (stdinData && ::pipe2(inPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(inPipe) failed");
    if (stdoutFilePath.empty() && ::pipe2(outPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(outPipe) failed");
    if (::pipe2(errPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(errPipe) failed");

    pid_t pid = ::fork();
    if (pid < 0) throw std::runtime_error("fork() failed running " + args.front());
    if (pid == 0) {
        /* Clear OpenMPI child-process environment vars so non-MPI tools never touch parent's PMIx/UCX state! */
        ::unsetenv("OMPI_COMM_WORLD_RANK");
        ::unsetenv("OMPI_COMM_WORLD_SIZE");
        ::unsetenv("PMIX_NAMESPACE");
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
    if (std::fclose(fp) != 0) throw std::runtime_error("Failed closing " + path);
}

static void extractLastzSeedMeta(const std::vector<std::string> &lzArgs, int &outStep, int &outWithTrans) {
    outStep = 1;
    outWithTrans = 1;
    for (const auto &a : lzArgs) {
        if (a.rfind("--step=", 0) == 0) outStep = std::max(1, std::stoi(a.substr(7)));
        else if (a == "--notransition") outWithTrans = 0;
    }
}

static bool readPipeExactMpi(int fd, void *dst, size_t len) {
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

static bool writePipeExactMpi(int fd, const void *src, size_t len) {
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

static std::string dechunkQueryOnlyMemMpi(const std::string &inPaf, int threads) {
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

static std::string extractPafDedupeKey(const char *line, size_t len) {
    const char *p = line;
    const char *end = line + len;
    const char *tokStart[12];
    size_t tokLen[12];
    int col = 0;
    std::string cg;
    while (p < end) {
        const char *tab = static_cast<const char *>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
        const char *te  = tab ? tab : end;
        size_t l = static_cast<size_t>(te - p);
        if (col < 12) { tokStart[col] = p; tokLen[col] = l; }
        else if (l >= 5 && std::memcmp(p, "cg:Z:", 5) == 0) cg.assign(p, l);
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
    if (outBuf && outLen > 0) out.assign(outBuf, outLen);
    std::free(outBuf);
    return out;
}

static std::string runChainAlignmentsGroupMpi(const std::vector<std::string> &pafBuffers,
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
        SubprocResult inv = runSubprocessMpiSafe({bins.paffyBin, "invert"}, "", {}, &merged);
        merged += inv.stdoutBytes;
    }

    if (static_cast<int64_t>(merged.size()) <= config.chainSplitMinSize) {
        return runCactusChainTileTrimFilterMem(merged.data(), merged.size(), config, threads);
    }

    fs::path splitDir = scratchDir / ("split_" + tag);
    fs::create_directories(splitDir);
    fs::path mergedFile = splitDir / "merged.paf";
    writeBytesToFile(mergedFile.string(), merged.data(), merged.size());
    merged.clear();
    merged.shrink_to_fit();

    std::string prefix = (splitDir / "part_").string();
    runSubprocessMpiSafe({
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
    for (auto &s : shardOuts) { finalOut += s; s.clear(); }
    return finalOut;
}

/* Node-shared sequence view allocated once per physical node via `MPI_Win_allocate_shared` */
struct NodeSharedSeqView {
    MpiTransport *mpi = nullptr;
    void *winHandle   = nullptr;
    char *basePtr     = nullptr;
    size_t byteLen    = 0;

    NodeSharedSeqView() = default;
    NodeSharedSeqView(const NodeSharedSeqView &) = delete;
    NodeSharedSeqView &operator=(const NodeSharedSeqView &) = delete;

    NodeSharedSeqView(NodeSharedSeqView &&o) noexcept
        : mpi(o.mpi), winHandle(o.winHandle), basePtr(o.basePtr), byteLen(o.byteLen) {
        o.winHandle = nullptr;
        o.basePtr = nullptr;
        o.byteLen = 0;
    }

    ~NodeSharedSeqView() {
        if (mpi && winHandle) {
            mpi->free_node_shared(basePtr, byteLen, winHandle);
        }
    }
};

struct NodeChunkedGenome {
    std::string fastaPath;
    std::vector<std::string> chunkPaths;
    std::unordered_map<int, std::vector<RcLastzHitMeter *>> metersByStep;

    ~NodeChunkedGenome() {
        for (auto &kv : metersByStep) {
            for (auto *m : kv.second) {
                if (m) rc_lastz_meter_destroy(m);
            }
        }
    }
};

static void validateChalGenomesRank0(const std::string &chalPath,
                                     const std::unordered_map<std::string, std::string> &leafFastaPaths,
                                     int threads) {
    chal::ChalAlignment aln = chal::ChalAlignment::open(chalPath, /*loadAll=*/false, threads);
    for (const auto &[evName, faPath] : leafFastaPaths) {
        int32_t gIdx = aln.getGenomeIdx(evName);
        if (gIdx < 0) continue;
        aln.loadGenomeDna(gIdx, threads);
        const chal::ChalGenome &cg = aln.genomes[static_cast<size_t>(gIdx)];

        std::ifstream ifs(faPath);
        if (!ifs) throw std::runtime_error("Validation cannot open " + faPath);
        std::string line, curName, curSeq;
        size_t checkedSeqs = 0;

        auto verifyOne = [&]() {
            if (curName.empty()) return;
            const chal::ChalSequence *sq = cg.getSequence(curName);
            if (!sq || sq->length != curSeq.size()) {
                throw std::runtime_error("HAL validation failed on " + evName + "." + curName);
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
                    throw std::runtime_error("HAL validation base mismatch in " + evName + "." + curName);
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
            throw std::runtime_error("HAL validation sequence count mismatch in " + evName);
        }
    }
}

} // namespace

EngineRunStats executeMpiProgressiveWorkflow(MpiTransport &mpi,
                                             const MpiEngineOptions &mopts,
                                             const EngineBinPaths &bins) {
    ::signal(SIGPIPE, SIG_IGN);
    const auto &opts = mopts.base;
    const double tStart = nowSec();
    EngineRunStats stats{};

    const int W = mpi.world_size();
    const int R = mpi.rank();
    const int nodeLocalRank = mpi.node_local_rank();
    const int nodeLocalSize = mpi.node_local_size();

    const int nodeCores = (opts.maxCores > 0)
        ? opts.maxCores
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    const int maxConsCores = (opts.consCores > 0) ? std::min(opts.consCores, nodeCores) : nodeCores;

    /* 1. Deterministic config & progressive tree plan on all ranks */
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
            if (XmlNode *um = b->findChild("unmask")) um->setAttr("action", "remask");
        }
    }
    config.refreshFromDom();

    ProgressivePlan plan = buildProgressivePlan(opts.seqFilePath, config, opts.rootEvent,
                                                opts.branchScale, opts.chromInfoPath);
    stats.planSeconds = nowSec() - tPlan0;

    /* Broadcast unique job session ID from Rank 0 so ranks on the same physical node share ONE /dev/shm dir! */
    uint64_t jobUid = (R == 0)
        ? (static_cast<uint64_t>(::getpid()) * 1000000ULL + static_cast<uint64_t>(tStart * 1000.0) % 1000000ULL)
        : 0ULL;
    MPI_Bcast(&jobUid, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);

    uint64_t approxInputBytes = 0;
    for (const auto &kv : plan.inputSeqMap) {
        std::error_code ec;
        if (fs::is_regular_file(kv.second, ec)) approxInputBytes += fs::file_size(kv.second, ec);
    }

    int useShmFlag = 0;
    if (nodeLocalRank == 0) {
        struct statvfs shmVfs{};
        if (::statvfs("/dev/shm", &shmVfs) == 0) {
            uint64_t freeBytes = static_cast<uint64_t>(shmVfs.f_bavail) * static_cast<uint64_t>(shmVfs.f_frsize);
            if (freeBytes > std::max<uint64_t>(8ULL << 30, approxInputBytes * 6ULL)) {
                useShmFlag = 1;
            }
        }
    }
    MPI_Bcast(&useShmFlag, 1, MPI_INT, 0, mpi.node_comm());

    fs::path baseStage = useShmFlag
        ? fs::path("/dev/shm")
        : (!opts.workDir.empty() ? fs::path(opts.workDir) : fs::temp_directory_path());
    fs::path nodeSharedDir = baseStage / ("rc_mpi_" + std::to_string(jobUid) + "_n" + std::to_string(mpi.node_id()));
    fs::path rankPrivateDir = nodeSharedDir / ("rank_" + std::to_string(R));
    fs::path shmIdxDir = nodeSharedDir / "lastz_idx";

    if (nodeLocalRank == 0) {
        fs::create_directories(shmIdxDir);
        fs::create_directories(nodeSharedDir / "pp");
        fs::create_directories(nodeSharedDir / "refs");
        fs::create_directories(nodeSharedDir / "chunks");
    }
    mpi.node_barrier();
    fs::create_directories(rankPrivateDir);

    struct NodeCleaner {
        MpiTransport *m;
        fs::path p;
        ~NodeCleaner() {
            if (m) m->node_barrier();
            if (m && m->node_local_rank() == 0 && !p.empty()) {
                std::error_code ec;
                fs::remove_all(p, ec);
            }
        }
    } cleaner{&mpi, nodeSharedDir};

    /* 2. Distributed LPT Leaf Genome Preprocessing (`Red`) + `MPI_Win_allocate_shared` Node RAM Sharing! */
    const double tPp0 = nowSec();
    struct LeafAssign {
        std::string eventName;
        std::string srcPath;
        uint64_t    srcSize = 0;
    };
    std::vector<LeafAssign> orderedLeaves;
    for (const auto &kv : plan.inputSeqMap) {
        std::error_code ec;
        uint64_t sz = fs::is_regular_file(kv.second, ec) ? fs::file_size(kv.second, ec) : 0ULL;
        orderedLeaves.push_back({kv.first, kv.second, sz});
    }
    std::sort(orderedLeaves.begin(), orderedLeaves.end(), [](const LeafAssign &a, const LeafAssign &b) {
        if (a.srcSize != b.srcSize) return a.srcSize > b.srcSize;
        return a.eventName < b.eventName;
    });

    std::unordered_map<std::string, std::string> myInputSubset;
    for (size_t gi = 0; gi < orderedLeaves.size(); ++gi) {
        if (static_cast<int>(gi % static_cast<size_t>(W)) == R) {
            myInputSubset.emplace(orderedLeaves[gi].eventName, orderedLeaves[gi].srcPath);
        }
    }

    /* Count how many ranks on this physical node actually received leaf genomes so active ranks get full node cores! */
    int myHasLeafWork = myInputSubset.empty() ? 0 : 1;
    int activeLeafRanksOnNode = 0;
    MPI_Allreduce(&myHasLeafWork, &activeLeafRanksOnNode, 1, MPI_INT, MPI_SUM, mpi.node_comm());
    const int leafPpThreads = std::max(1, nodeCores / std::max(1, activeLeafRanksOnNode));

    std::unordered_map<std::string, PreprocessedGenomeInfo> myLeafDone;
    if (!myInputSubset.empty()) {
        myLeafDone = preprocessInputGenomes(myInputSubset, config, opts.skipPreprocessor,
                                            (rankPrivateDir / "pp_own").string(), leafPpThreads,
                                            /*allowForkParallel=*/false);
    }

    /* Broadcast preprocessed leaf FASTAs & place in `MPI_Win_allocate_shared` + node-shared `/dev/shm` once per node! */
    std::unordered_map<std::string, std::string> readyFasta;
    std::vector<NodeSharedSeqView> nodeSharedSeqs;
    nodeSharedSeqs.reserve(orderedLeaves.size() + plan.subproblemsPostOrder.size());

    for (size_t gi = 0; gi < orderedLeaves.size(); ++gi) {
        const std::string &ev = orderedLeaves[gi].eventName;
        const int ownerRank = static_cast<int>(gi % static_cast<size_t>(W));

        std::string fastaBytes;
        if (R == ownerRank) {
            fastaBytes = slurpFile(myLeafDone.at(ev).fastaPath);
            fs::remove(myLeafDone.at(ev).fastaPath);
        }
        mpi.bcast_string(ownerRank, fastaBytes);

        /* Allocate ONCE per physical node in MPI_Win_allocate_shared & write ONCE per node to nodeSharedDir! */
        NodeSharedSeqView view;
        view.mpi     = &mpi;
        view.byteLen = fastaBytes.size();
        view.basePtr = static_cast<char *>(mpi.alloc_node_shared(view.byteLen, &view.winHandle));
        fs::path sharedFaPath = nodeSharedDir / "pp" / (ev + ".fa");
        if (nodeLocalRank == 0) {
            if (view.byteLen > 0) {
                std::memcpy(view.basePtr, fastaBytes.data(), view.byteLen);
            }
            writeBytesToFile(sharedFaPath.string(), fastaBytes.data(), fastaBytes.size());
        }
        /* Free rank-local std::string immediately so only 1 shared copy remains in RAM per node! */
        fastaBytes.clear();
        fastaBytes.shrink_to_fit();
        MPI_Win_fence(0, *static_cast<MPI_Win *>(view.winHandle));

        readyFasta[ev] = sharedFaPath.string();
        nodeSharedSeqs.push_back(std::move(view));
    }
    mpi.node_barrier();
    stats.preprocessSeconds = nowSec() - tPp0;

    /* 3. Distributed Cross-Layer Alignment + Concurrent Multi-Rank Ancestor Reconstruction */
    const double tDag0 = nowSec();
    const size_t nAnc  = plan.subproblemsPostOrder.size();

    /* Node-shared chunk cache (`node_local_rank == 0` chunks once into `nodeSharedDir/chunks`, all ranks read) */
    std::unordered_map<std::string, std::shared_ptr<NodeChunkedGenome>> chunkCache;
    uint64_t nextChunkId = 0;

    auto getNodeChunkedGenome = [&](const std::string &faPath, int stepNeeded) -> std::shared_ptr<NodeChunkedGenome> {
        auto it = chunkCache.find(faPath);
        if (it == chunkCache.end()) {
            uint64_t cid = nextChunkId++;
            fs::path cDir = nodeSharedDir / "chunks" / ("cg_" + std::to_string(cid));
            std::string listBlob;
            if (nodeLocalRank == 0) {
                fs::create_directories(cDir);
                SubprocResult cr = runSubprocessMpiSafe({
                    bins.faffyBin, "chunk",
                    "-c", std::to_string(config.chunkSize),
                    "-o", std::to_string(config.overlapSize),
                    "--dir", cDir.string(),
                    faPath
                });
                listBlob = std::move(cr.stdoutBytes);
            }
            uint64_t lbLen = (nodeLocalRank == 0) ? listBlob.size() : 0ULL;
            MPI_Bcast(&lbLen, 1, MPI_UINT64_T, 0, mpi.node_comm());
            if (nodeLocalRank != 0) listBlob.resize(static_cast<size_t>(lbLen));
            if (lbLen > 0) MPI_Bcast(&listBlob[0], static_cast<int>(lbLen), MPI_CHAR, 0, mpi.node_comm());
            mpi.node_barrier();

            auto entry = std::make_shared<NodeChunkedGenome>();
            entry->fastaPath = faPath;
            std::istringstream iss(listBlob);
            std::string cp;
            while (iss >> cp) entry->chunkPaths.push_back(cp);
            it = chunkCache.emplace(faPath, std::move(entry)).first;
        }
        auto &entry = it->second;
        /* Rank 0 builds HitMeters per step in parallel with adaptive sampling step to score LPT cost in milliseconds */
        if (R == 0 && stepNeeded > 0 && !entry->metersByStep.count(stepNeeded)) {
            const size_t nC = entry->chunkPaths.size();
            auto &vec = entry->metersByStep[stepNeeded];
            vec.assign(nC, nullptr);
            #pragma omp parallel for num_threads(std::max(1, std::min<int>(nodeCores, static_cast<int>(nC)))) schedule(dynamic, 1)
            for (size_t i = 0; i < nC; ++i) {
                std::string cb = slurpFile(entry->chunkPaths[i]);
                int effTgtStep = std::max(stepNeeded, static_cast<int>(cb.size() / 3000000ULL));
                vec[i] = rc_lastz_meter_create_from_fasta(cb.data(), cb.size(), effTgtStep, 1, 1);
            }
        }
        return entry;
    };

    struct IngroupOgChainState {
        std::string ingroupName;
        std::string curQueryFasta;
        size_t      nextOgIdx = 0;
        bool        inFlight  = false;
        bool        exhausted = false;
        std::vector<std::string> stageDechunkedPafs; /* Stored on all ranks via collective gather or on Rank 0 / owner */
    };

    struct AncestorRuntimeState {
        bool consolidatedDone = false;
        int  ownerRank        = 0;
        std::unordered_map<std::string, std::string> effectiveIngroupFasta;

        std::vector<bool>        ingroupPairLaunched;
        std::vector<bool>        ingroupPairDone;
        std::vector<std::string> ingroupPairPafs;
        std::vector<IngroupOgChainState> ogChains;

        std::string c2hBytes;   /* Kept on ownerRank until final export (or written to shardSubtreesDir!) */
        std::string c2hFaBytes;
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

    struct PairBatchOwner {
        size_t ancIdx = 0;
        bool   isIngroupPair = true;
        size_t slotIdx = 0;
        size_t ogStage = 0;
        std::string targetFasta;
        std::string queryFasta;
        double      distance = 0.0;
        size_t      numChunksA = 0;
        size_t      numChunksB = 0;
        std::vector<std::string> dechunkedPieces;
    };

    struct ChunkJob {
        size_t   ownerIdx = 0;
        size_t   pieceSlot = 0;
        std::string chunkAPath;
        std::string chunkBPath;
        std::vector<std::string> lzArgs;
        uint64_t estHits = 0;
        int      assignedRank = 0;
    };

    if (!mopts.shardSubtreesDir.empty() && R == 0) {
        fs::create_directories(mopts.shardSubtreesDir);
    }
    mpi.barrier();

    size_t completedAncestors = 0;
    while (completedAncestors < nAnc) {
        /* A. Collect all runnable pairwise alignments across all layers identically on all ranks */
        std::vector<PairBatchOwner> runnablePairs;

        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            if (st.consolidatedDone) continue;

            for (const auto &ig : sp.ingroups) {
                if (!st.effectiveIngroupFasta.count(ig) && readyFasta.count(ig)) {
                    fs::path umDir = nodeSharedDir / ("unmask_" + sp.eventName);
                    std::string umFa = readyFasta.at(ig);
                    if (config.unmaskAction != "none" && !config.unmaskAction.empty()) {
                        if (nodeLocalRank == 0) {
                            umFa = maybeUnmaskIngroupFasta(ig, readyFasta.at(ig), config, umDir.string(), nodeCores);
                        }
                        uint64_t pLen = (nodeLocalRank == 0) ? umFa.size() : 0ULL;
                        MPI_Bcast(&pLen, 1, MPI_UINT64_T, 0, mpi.node_comm());
                        if (nodeLocalRank != 0) umFa.resize(static_cast<size_t>(pLen));
                        MPI_Bcast(&umFa[0], static_cast<int>(pLen), MPI_CHAR, 0, mpi.node_comm());
                        mpi.node_barrier();
                    }
                    st.effectiveIngroupFasta[ig] = umFa;
                    for (auto &oc : st.ogChains) {
                        if (oc.ingroupName == ig && oc.curQueryFasta.empty()) oc.curQueryFasta = umFa;
                    }
                }
            }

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
                            runnablePairs.push_back(PairBatchOwner{
                                ai, false, ki, oc.nextOgIdx,
                                readyFasta.at(ogName),
                                oc.curQueryFasta,
                                spec.distance, 0, 0, {}
                            });
                        }
                    }
                } else {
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

        /* B. Distributed Hit-Metered LPT + Target-Pinned `lastz` Execution Across All `W` MPI Ranks */
        if (!runnablePairs.empty()) {
            std::vector<ChunkJob> jobs;
            std::vector<const RcLastzHitMeter *> jobMeters;
            std::vector<int> jobWithTrans;
            std::unordered_set<std::string> uniqQSet;

            for (size_t oi = 0; oi < runnablePairs.size(); ++oi) {
                auto &ow = runnablePairs[oi];
                auto lzArgs = config.getLastzArgsForDistance(ow.distance);
                int step = 1, withTrans = 1;
                extractLastzSeedMeta(lzArgs, step, withTrans);

                auto cgA = getNodeChunkedGenome(ow.targetFasta, step);
                auto cgB = getNodeChunkedGenome(ow.queryFasta, 0);
                ow.numChunksA = cgA->chunkPaths.size();
                ow.numChunksB = cgB->chunkPaths.size();
                ow.dechunkedPieces.resize(ow.numChunksA * ow.numChunksB);
                if (R == 0) {
                    for (const auto &qp : cgB->chunkPaths) uniqQSet.insert(qp);
                }

                for (size_t ia = 0; ia < ow.numChunksA; ++ia) {
                    for (size_t ib = 0; ib < ow.numChunksB; ++ib) {
                        jobs.push_back(ChunkJob{
                            oi, ia * ow.numChunksB + ib,
                            cgA->chunkPaths[ia],
                            cgB->chunkPaths[ib],
                            lzArgs,
                            1000ULL,
                            0
                        });
                        if (R == 0) {
                            const auto &mVec = cgA->metersByStep.at(step);
                            jobMeters.push_back((ia < mVec.size()) ? mVec[ia] : nullptr);
                            jobWithTrans.push_back(withTrans);
                        }
                    }
                }
            }

            if (R == 0 && !jobs.empty()) {
                std::vector<std::string> uniqQPaths(uniqQSet.begin(), uniqQSet.end());
                std::vector<std::string> uniqQData(uniqQPaths.size());
                #pragma omp parallel for num_threads(std::min<int>(nodeCores, std::max<int>(1, static_cast<int>(uniqQPaths.size())))) schedule(dynamic, 1)
                for (size_t qi = 0; qi < uniqQPaths.size(); ++qi) uniqQData[qi] = slurpFile(uniqQPaths[qi]);
                std::unordered_map<std::string, size_t> qMap;
                for (size_t qi = 0; qi < uniqQPaths.size(); ++qi) qMap.emplace(uniqQPaths[qi], qi);

                #pragma omp parallel for num_threads(nodeCores) schedule(dynamic, 16)
                for (size_t ji = 0; ji < jobs.size(); ++ji) {
                    if (jobMeters[ji] != nullptr) {
                        const std::string &qb = uniqQData[qMap.at(jobs[ji].chunkBPath)];
                        int sampleQStep = std::max(1, static_cast<int>(qb.size() / 500000ULL));
                        jobs[ji].estHits += rc_lastz_count_hits(
                            jobMeters[ji], qb.data(), qb.size(), sampleQStep, jobWithTrans[ji], 1, nullptr, 0, nullptr);
                    }
                }
            }

            const size_t nJobs = jobs.size();
            stats.totalChunkPairsAligned += nJobs;

            if (nJobs > 0) {
                /* Broadcast exact seed-hit costs from Rank 0 & compute Target-Pinned LPT bin-packing across `W` ranks! */
                std::vector<uint64_t> allHits(nJobs, 0);
                if (R == 0) {
                    for (size_t j = 0; j < nJobs; ++j) allHits[j] = jobs[j].estHits;
                }
                MPI_Bcast(allHits.data(), static_cast<int>(nJobs), MPI_UINT64_T, 0, MPI_COMM_WORLD);
                for (size_t j = 0; j < nJobs; ++j) jobs[j].estHits = allHits[j];

                std::vector<size_t> lptOrder(nJobs);
                for (size_t j = 0; j < nJobs; ++j) lptOrder[j] = j;
                std::sort(lptOrder.begin(), lptOrder.end(), [&](size_t a, size_t b) {
                    if (jobs[a].estHits != jobs[b].estHits) return jobs[a].estHits > jobs[b].estHits;
                    if (jobs[a].ownerIdx != jobs[b].ownerIdx) return jobs[a].ownerIdx < jobs[b].ownerIdx;
                    return jobs[a].pieceSlot < jobs[b].pieceSlot;
                });

                /* Greedy LPT load balancing across `W` ranks with Target-Pinned affinity */
                std::vector<double> rankLoad(W, 0.0);
                std::unordered_map<std::string, int> targetPreferredNode;
                for (size_t jIdx : lptOrder) {
                    ChunkJob &cj = jobs[jIdx];
                    int prefNode = -1;
                    auto itP = targetPreferredNode.find(cj.chunkAPath);
                    if (itP != targetPreferredNode.end()) prefNode = itP->second;

                    int bestRank = 0;
                    double bestEffLoad = 1e300;
                    for (int r = 0; r < W; ++r) {
                        int rNode = r / std::max(1, nodeLocalSize);
                        double eff = rankLoad[r];
                        if (prefNode >= 0 && rNode != prefNode) {
                            eff = eff * 1.10 + 5000.0; /* Prefer node already holding target index in /dev/shm! */
                        }
                        if (eff < bestEffLoad) {
                            bestEffLoad = eff;
                            bestRank = r;
                        }
                    }
                    cj.assignedRank = bestRank;
                    rankLoad[bestRank] += static_cast<double>(cj.estHits);
                    if (prefNode < 0) {
                        targetPreferredNode[cj.chunkAPath] = bestRank / std::max(1, nodeLocalSize);
                    }
                }

                std::vector<size_t> myJobIdxs;
                for (size_t jIdx : lptOrder) {
                    if (jobs[jIdx].assignedRank == R) myJobIdxs.push_back(jIdx);
                }

                /* Reclaim idle cores on this physical node when `nJobs < nodeLocalSize` (e.g. tail or small pilot)! */
                int myActive = myJobIdxs.empty() ? 0 : 1;
                int activeRanksOnNode = 0;
                MPI_Allreduce(&myActive, &activeRanksOnNode, 1, MPI_INT, MPI_SUM, mpi.node_comm());
                const int myBudgetCores = std::max(1, nodeCores / std::max(1, activeRanksOnNode));

                std::vector<std::string> jobOutputs(nJobs);
                if (!myJobIdxs.empty()) {
                    struct MpiTargetGroup {
                        std::string              chunkAPath;
                        std::vector<std::string> lzArgs;
                        uint64_t                 totalEstHits = 0;
                        std::vector<size_t>      jobIndices;
                    };

                    std::vector<MpiTargetGroup> groups;
                    {
                        std::unordered_map<std::string, size_t> gMap;
                        for (size_t jIdx : myJobIdxs) {
                            std::string key = jobs[jIdx].chunkAPath;
                            for (const auto &a : jobs[jIdx].lzArgs) {
                                key.push_back('\x1f');
                                key += a;
                            }
                            auto [it, ins] = gMap.emplace(key, groups.size());
                            if (ins) {
                                groups.push_back(MpiTargetGroup{jobs[jIdx].chunkAPath, jobs[jIdx].lzArgs, 0ULL, {}});
                            }
                            groups[it->second].totalEstHits += jobs[jIdx].estHits;
                            groups[it->second].jobIndices.push_back(jIdx);
                        }
                    }

                    std::sort(groups.begin(), groups.end(), [](const MpiTargetGroup &x, const MpiTargetGroup &y) {
                        if (x.totalEstHits != y.totalEstHits) return x.totalEstHits > y.totalEstHits;
                        return x.chunkAPath < y.chunkAPath;
                    });

                    const int alignMode = (config.leftAlign == "canonical")
                                              ? RC_PAFFY_CANONICAL_ALIGN
                                              : ((config.leftAlign == "left") ? RC_PAFFY_LEFT_ALIGN : RC_PAFFY_NO_ALIGN);
                    const int lzThreads = std::max(1, std::min(64, myBudgetCores));
                    const int paffyThreads = std::max(1, std::min(18, lzThreads));

                    for (const auto &grp : groups) {
                        RcPaffySeqMap *targetMap = nullptr;
                        if (alignMode != RC_PAFFY_NO_ALIGN) {
                            targetMap = rc_paffy_seqmap_load_fasta(grp.chunkAPath.c_str());
                            if (!targetMap) throw std::runtime_error("Failed loading target FASTA: " + grp.chunkAPath);
                        }
                        struct TGuard {
                            RcPaffySeqMap *m;
                            ~TGuard() { if (m) rc_paffy_seqmap_destroy(m); }
                        } tGuard{targetMap};

                        int inPipe[2]  = {-1, -1};
                        int outPipe[2] = {-1, -1};
                        int errPipe[2] = {-1, -1};
                        if (::pipe2(inPipe, O_CLOEXEC) != 0 ||
                            ::pipe2(outPipe, O_CLOEXEC) != 0 ||
                            ::pipe2(errPipe, O_CLOEXEC) != 0) {
                            throw std::runtime_error("pipe2 failed in MPI RABBITLASTZ_BATCH_PIPE");
                        }

                        const ChunkJob &firstJob = jobs[grp.jobIndices[0]];
                        std::vector<std::string> lzCmd = {
                            bins.lastzBin,
                            grp.chunkAPath + "[multiple][nameparse=darkspace]",
                            firstJob.chunkBPath + "[nameparse=darkspace]",
                            "--threads=" + std::to_string(lzThreads),
                            "--format=paf:wfmash"
                        };
                        lzCmd.insert(lzCmd.end(), grp.lzArgs.begin(), grp.lzArgs.end());

                        pid_t pid = ::fork();
                        if (pid < 0) throw std::runtime_error("fork() failed in MPI RABBITLASTZ_BATCH_PIPE");
                        if (pid == 0) {
                            ::unsetenv("OMPI_COMM_WORLD_RANK");
                            ::unsetenv("OMPI_COMM_WORLD_SIZE");
                            ::unsetenv("PMIX_NAMESPACE");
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
                        bool ioFailed = false;
                        std::string ioErrMsg;

                        for (size_t k = 0; k < grp.jobIndices.size(); ++k) {
                            const size_t jIdx = grp.jobIndices[k];
                            const ChunkJob &cj = jobs[jIdx];
                            if (k > 0) {
                                std::string nextLine = cj.chunkBPath + "[nameparse=darkspace]\n";
                                if (!writePipeExactMpi(inPipe[1], nextLine.data(), nextLine.size())) {
                                    ioFailed = true;
                                    ioErrMsg = "Failed writing next query spec in MPI batch pipe";
                                    break;
                                }
                            }
                            uint64_t pktHdr[2] = {0, 0};
                            if (!readPipeExactMpi(outPipe[0], pktHdr, sizeof(pktHdr)) ||
                                pktHdr[0] != 0x524C5A5041463031ULL) {
                                ioFailed = true;
                                ioErrMsg = "Invalid packet header from MPI rabbitlastz batch pipe";
                                break;
                            }
                            const size_t pafLen = static_cast<size_t>(pktHdr[1]);
                            rawPaf.resize(pafLen);
                            if (pafLen > 0 && !readPipeExactMpi(outPipe[0], &rawPaf[0], pafLen)) {
                                ioFailed = true;
                                ioErrMsg = "Truncated PAF payload from MPI rabbitlastz batch pipe";
                                break;
                            }

                            if (pafLen > 0) {
                                RcPaffySeqMap *queryMap = nullptr;
                                if (alignMode != RC_PAFFY_NO_ALIGN && cj.chunkBPath != grp.chunkAPath) {
                                    queryMap = rc_paffy_seqmap_load_fasta(cj.chunkBPath.c_str());
                                    if (!queryMap) {
                                        ioFailed = true;
                                        ioErrMsg = "Failed loading query FASTA: " + cj.chunkBPath;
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
                                    ioErrMsg = "rc_paffy_left_align_dechunk_mem failed in MPI";
                                    break;
                                }
                                std::string finalPaf;
                                if (outBuf && outLen > 0) finalPaf.assign(outBuf, outLen);
                                std::free(outBuf);
                                jobOutputs[jIdx] = std::move(finalPaf);
                            } else {
                                jobOutputs[jIdx].clear();
                            }
                        }

                        if (!ioFailed) {
                            (void)writePipeExactMpi(inPipe[1], "QUIT\n", 5);
                        }
                        ::close(inPipe[1]);
                        ::close(outPipe[0]);
                        errThread.join();

                        int status = 0;
                        ::waitpid(pid, &status, 0);
                        int rc = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
                        if (ioFailed || rc != 0) {
                            std::ostringstream oss;
                            oss << (ioFailed ? ioErrMsg : "MPI rabbitlastz batch worker failed")
                                << " (rc=" << rc << ")";
                            if (!errBytes.empty()) oss << "\nSTDERR:\n" << errBytes;
                            throw std::runtime_error(oss.str());
                        }
                    }
                }

                /* Synchronize dechunked PAF pieces in exact canonical `(ownerIdx, pieceSlot)` order! */
                for (size_t j = 0; j < nJobs; ++j) {
                    mpi.bcast_string(jobs[j].assignedRank, jobOutputs[j]);
                    runnablePairs[jobs[j].ownerIdx].dechunkedPieces[jobs[j].pieceSlot] = std::move(jobOutputs[j]);
                }
            }

            /* Harvest finished PairBatchOwners & advance `trimIngroups` identically across nodes */
            for (auto &ow : runnablePairs) {
                size_t totalLen = 0;
                for (const auto &pc : ow.dechunkedPieces) totalLen += pc.size();
                std::string combined;
                combined.reserve(totalLen);
                for (auto &pc : ow.dechunkedPieces) { combined += pc; pc.clear(); }

                auto &st = ancStates[ow.ancIdx];
                const auto &sp = plan.subproblemsPostOrder[ow.ancIdx];

                if (ow.isIngroupPair) {
                    st.ingroupPairPafs[ow.slotIdx] = std::move(combined);
                    st.ingroupPairDone[ow.slotIdx] = true;
                } else {
                    auto &oc = st.ogChains[ow.slotIdx];
                    if (config.trimIngroups) {
                        std::string mappedToOrig;
                        if (R == 0) {
                            mappedToOrig = combined;
                            for (size_t d = 0; d < ow.ogStage && !mappedToOrig.empty(); ++d) {
                                mappedToOrig = dechunkQueryOnlyMemMpi(mappedToOrig, std::min(16, nodeCores));
                            }
                        }
                        mpi.bcast_string(0, mappedToOrig);
                        oc.stageDechunkedPafs.push_back(std::move(mappedToOrig));
                        oc.inFlight = false;
                        ++oc.nextOgIdx;

                        if (oc.nextOgIdx < sp.outgroups.size()) {
                            std::string subFaBytes;
                            if (R == 0) {
                                fs::path trimDir = rankPrivateDir / ("trim_ig_" + sp.eventName + "_" + oc.ingroupName + "_" + std::to_string(oc.nextOgIdx));
                                fs::create_directories(trimDir);
                                fs::path pafTmp = trimDir / "aln.paf";
                                writeBytesToFile(pafTmp.string(), combined.data(), combined.size());
                                SubprocResult bedRes = runSubprocessMpiSafe({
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
                                runSubprocessMpiSafe({
                                    bins.faffyBin, "extract",
                                    "-i", bedTmp.string(),
                                    oc.curQueryFasta,
                                    "--flank", std::to_string(config.trimFlanking),
                                    "--logLevel", "CRITICAL"
                                }, "", {}, nullptr, subFa.string());
                                subFaBytes = slurpFile(subFa.string());
                                fs::remove_all(trimDir);
                            }
                            mpi.bcast_string(0, subFaBytes);
                            if (subFaBytes.empty()) {
                                oc.exhausted = true;
                            } else {
                                fs::path sharedSubFa = nodeSharedDir / "chunks" /
                                    ("subseq_" + sp.eventName + "_" + oc.ingroupName + "_" + std::to_string(oc.nextOgIdx) + ".fa");
                                if (nodeLocalRank == 0) {
                                    writeBytesToFile(sharedSubFa.string(), subFaBytes.data(), subFaBytes.size());
                                }
                                mpi.node_barrier();
                                oc.curQueryFasta = sharedSubFa.string();
                            }
                        }
                    } else {
                        oc.stageDechunkedPafs.push_back(std::move(combined));
                    }
                }
            }
            continue;
        }

        /* C. Collect ALL ready ancestors in this wave and reconstruct them CONCURRENTLY across MPI ranks! */
        std::vector<size_t> readyAncIdxs;
        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            const auto &st = ancStates[ai];
            if (st.consolidatedDone) continue;
            bool allIg = std::all_of(st.ingroupPairDone.begin(), st.ingroupPairDone.end(), [](bool v) { return v; });
            if (!allIg) continue;
            bool allOg = true;
            for (const auto &oc : st.ogChains) {
                if (!sp.outgroups.empty() && !oc.exhausted && oc.nextOgIdx < sp.outgroups.size()) { allOg = false; break; }
                if (oc.inFlight) { allOg = false; break; }
            }
            if (allOg) readyAncIdxs.push_back(ai);
        }

        if (readyAncIdxs.empty()) {
            throw std::runtime_error("Internal MPI DAG deadlock: no runnable alignments or ancestors");
        }

        /* Assign ready ancestors across distinct MPI ranks (`wIdx % W`) */
        std::vector<size_t> myAncWave;
        for (size_t wIdx = 0; wIdx < readyAncIdxs.size(); ++wIdx) {
            size_t ai = readyAncIdxs[wIdx];
            int owner = static_cast<int>(wIdx % static_cast<size_t>(W));
            ancStates[ai].ownerRank = owner;
            if (owner == R) {
                myAncWave.push_back(ai);
            } else {
                /* Non-owner ranks immediately free raw PAF buffers for `ai`! */
                for (auto &s : ancStates[ai].ingroupPairPafs) { s.clear(); s.shrink_to_fit(); }
                for (auto &oc : ancStates[ai].ogChains) { oc.stageDechunkedPafs.clear(); }
            }
        }

        int myHasAnc = myAncWave.empty() ? 0 : 1;
        int activeAncRanksOnNode = 0;
        MPI_Allreduce(&myHasAnc, &activeAncRanksOnNode, 1, MPI_INT, MPI_SUM, mpi.node_comm());
        const int myConsThreads = std::max(1, std::min(maxConsCores, nodeCores / std::max(1, activeAncRanksOnNode)));

        /* Execute owned ancestors in parallel across MPI ranks! */
        for (size_t ai : myAncWave) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];

            std::vector<std::string> ogPafBuffers;
            for (auto &oc : st.ogChains) {
                if (oc.stageDechunkedPafs.empty()) continue;
                size_t sz = 0;
                for (const auto &s : oc.stageDechunkedPafs) sz += s.size();
                std::string mergedOg;
                mergedOg.reserve(sz);
                for (auto &s : oc.stageDechunkedPafs) { mergedOg += s; s.clear(); }
                oc.stageDechunkedPafs.clear();
                if (config.trimIngroups && !mergedOg.empty()) {
                    mergedOg = runSubprocessMpiSafe({bins.paffyBin, "invert"}, "", {}, &mergedOg).stdoutBytes;
                }
                ogPafBuffers.push_back(std::move(mergedOg));
            }

            fs::path ancDir = rankPrivateDir / ("anc_" + sp.eventName);
            fs::create_directories(ancDir);

            std::string chainedFinalPaf;
            const bool pairSecs = config.useMultifurcationPairSecondaries(sp.ingroups.size()) &&
                                  !config.outputSecondaryAlignments;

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
                        pairSecondaryBufs.push_back(runChainAlignmentsGroupMpi(
                            {st.ingroupPairPafs[idx]}, true, config, bins, ancDir,
                            "pairsec_" + std::to_string(idx), myConsThreads));
                    }
                }

                std::string chainedIg = runChainAlignmentsGroupMpi(
                    st.ingroupPairPafs, true, config, bins, ancDir, "ig", myConsThreads);
                std::string chainedOg = runChainAlignmentsGroupMpi(
                    ogPafBuffers, false, config, bins, ancDir, "og", myConsThreads);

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
                                if (tpPos != std::string::npos && tpPos + 6 < ln.size()) ln[tpPos + 6] = 'S';
                                else ln += "\ttp:A:S";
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
                chainedFinalPaf = runChainAlignmentsGroupMpi(
                    allBufs, true, config, bins, ancDir, "all", myConsThreads);
            }

            std::unordered_map<std::string, std::string> subSeqMap;
            for (const auto &ig : sp.ingroups) subSeqMap[ig] = readyFasta.at(ig);
            for (const auto &og : sp.outgroups) subSeqMap[og] = readyFasta.at(og);

            if (!sp.outgroups.empty() && config.trimOutgroups) {
                fs::path untrimmedPaf = ancDir / "untrimmed.paf";
                writeBytesToFile(untrimmedPaf.string(), chainedFinalPaf.data(), chainedFinalPaf.size());
                chainedFinalPaf.clear();

                fs::path covBed = ancDir / "og_cov.bed";
                runSubprocessMpiSafe({
                    bins.paffyBin, "to_bed",
                    "--binary", "--excludeUnaligned", "--includeInverted",
                    "-i", untrimmedPaf.string(),
                    "--logLevel", "CRITICAL"
                }, "", {}, nullptr, covBed.string());

                std::vector<std::string> trimmedOgFiles;
                for (size_t oi = 0; oi < sp.outgroups.size(); ++oi) {
                    const std::string &ogName = sp.outgroups[oi];
                    fs::path tOg = ancDir / ("og_" + std::to_string(oi) + ".trim.fa");
                    runSubprocessMpiSafe({
                        bins.faffyBin, "extract",
                        "-i", covBed.string(),
                        subSeqMap.at(ogName),
                        "--skipMissing", "--minSize", "1",
                        "--flank", std::to_string(config.trimOutgroupFlanking),
                        "--logLevel", "CRITICAL"
                    }, "", {}, nullptr, tOg.string());
                    subSeqMap[ogName] = tOg.string();
                    trimmedOgFiles.push_back(tOg.string());
                }

                std::vector<std::string> upCmd = {
                    bins.paffyBin, "upconvert",
                    "-i", untrimmedPaf.string(),
                    "--logLevel", "CRITICAL"
                };
                upCmd.insert(upCmd.end(), trimmedOgFiles.begin(), trimmedOgFiles.end());
                chainedFinalPaf = runSubprocessMpiSafe(upCmd).stdoutBytes;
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

            fs::path outC2h   = ancDir / (sp.eventName + ".c2h");
            fs::path outC2hFa = ancDir / (sp.eventName + ".c2h.fa");
            fs::path outRef   = ancDir / (sp.eventName + ".ref.fa");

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
                "--outputFile", outC2h.string(),
                "--outputHalFastaFile", outC2hFa.string(),
                "--outputReferenceFile", outRef.string(),
                "--outgroupEvents", ogSpaceSep,
                "--referenceEvent", sp.eventName,
                "--threads", std::to_string(myConsThreads)
            };
            if (useSec) {
                consCmd.push_back("--secondaryAlignments");
                consCmd.push_back(secPaf.string());
            }
            if (hasConstraints) {
                consCmd.push_back("--constraintAlignments");
                consCmd.push_back(conPaf.string());
            }

            runSubprocessMpiSafe(consCmd, ancDir.string());

            /* Optional B10K distributed clade-sharded `.chal` export directly on owning rank! */
            if (!mopts.shardSubtreesDir.empty()) {
                fs::path nwTmp = ancDir / (sp.eventName + ".nw");
                writeBytesToFile(nwTmp.string(), sp.unscaledHalSubtreeNewick.data(), sp.unscaledHalSubtreeNewick.size());
                chal::ChalAlignment shardAln;
                chal::appendCactusSubtree(shardAln, outC2h.string(), outC2hFa.string(),
                                          nwTmp.string(), sp.outgroups, myConsThreads);
                fs::path shardOut = fs::path(mopts.shardSubtreesDir) / (sp.eventName + ".chal");
                shardAln.save(shardOut.string(), false, myConsThreads, 3);
            }

            if (!opts.outputHalPath.empty()) {
                st.c2hBytes   = slurpFile(outC2h.string());
                st.c2hFaBytes = slurpFile(outC2hFa.string());
            }
            std::string refBytes = slurpFile(outRef.string());
            fs::remove_all(ancDir);

            /* Temporarily stash refBytes in c2h's companion map? Broadcast right below! */
            fs::path myRefTmp = rankPrivateDir / (sp.eventName + ".ref.tmp");
            writeBytesToFile(myRefTmp.string(), refBytes.data(), refBytes.size());
        }

        /* Broadcast each reconstructed ancestor's `.ref.fa` to `MPI_Win_allocate_shared` + `nodeSharedDir/refs`! */
        for (size_t ai : readyAncIdxs) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            std::string refBytes;
            if (R == st.ownerRank) {
                fs::path myRefTmp = rankPrivateDir / (sp.eventName + ".ref.tmp");
                refBytes = slurpFile(myRefTmp.string());
                fs::remove(myRefTmp);
            }
            mpi.bcast_string(st.ownerRank, refBytes);

            NodeSharedSeqView view;
            view.mpi     = &mpi;
            view.byteLen = refBytes.size();
            view.basePtr = static_cast<char *>(mpi.alloc_node_shared(view.byteLen, &view.winHandle));
            fs::path sharedRef = nodeSharedDir / "refs" / (sp.eventName + ".ref.fa");
            if (nodeLocalRank == 0) {
                if (view.byteLen > 0) std::memcpy(view.basePtr, refBytes.data(), view.byteLen);
                writeBytesToFile(sharedRef.string(), refBytes.data(), refBytes.size());
            }
            refBytes.clear();
            refBytes.shrink_to_fit();
            MPI_Win_fence(0, *static_cast<MPI_Win *>(view.winHandle));

            readyFasta[sp.eventName] = sharedRef.string();
            nodeSharedSeqs.push_back(std::move(view));
            st.consolidatedDone = true;
            ++completedAncestors;
            ++stats.totalAncestorsBuilt;
        }
        mpi.node_barrier();
    }
    stats.alignAndConsSeconds = nowSec() - tDag0;

    /* 4. Finalize Monolithic CHAL0001 Archive + Optional Clade-Shard Manifest! */
    const double tHal0 = nowSec();
    if (!mopts.shardSubtreesDir.empty() && R == 0) {
        fs::path mfPath = fs::path(mopts.shardSubtreesDir) / "manifest.json";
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
    }

    if (!opts.outputHalPath.empty()) {
        constexpr int kTagC2h   = 500;
        constexpr int kTagC2hFa = 502;

        chal::ChalAlignment finalAln;
        for (size_t poIdx : plan.bfsOrderIndices) {
            const auto &sp = plan.subproblemsPostOrder[poIdx];
            auto &st = ancStates[poIdx];

            std::string c2hData, faData;
            if (st.ownerRank == 0) {
                if (R == 0) {
                    c2hData = std::move(st.c2hBytes);
                    faData  = std::move(st.c2hFaBytes);
                }
            } else {
                if (R == st.ownerRank) {
                    mpi.send_string(0, kTagC2h, st.c2hBytes);
                    mpi.send_string(0, kTagC2hFa, st.c2hFaBytes);
                    st.c2hBytes.clear(); st.c2hBytes.shrink_to_fit();
                    st.c2hFaBytes.clear(); st.c2hFaBytes.shrink_to_fit();
                } else if (R == 0) {
                    c2hData = mpi.recv_string(st.ownerRank, kTagC2h);
                    faData  = mpi.recv_string(st.ownerRank, kTagC2hFa);
                }
            }

            if (R == 0) {
                fs::path tmpDir = rankPrivateDir / "hal_export";
                fs::create_directories(tmpDir);
                fs::path pC2h = tmpDir / (sp.eventName + ".c2h");
                fs::path pFa  = tmpDir / (sp.eventName + ".c2h.fa");
                fs::path pNw  = tmpDir / (sp.eventName + ".nw");
                writeBytesToFile(pC2h.string(), c2hData.data(), c2hData.size());
                writeBytesToFile(pFa.string(), faData.data(), faData.size());
                writeBytesToFile(pNw.string(), sp.unscaledHalSubtreeNewick.data(), sp.unscaledHalSubtreeNewick.size());
                c2hData.clear();
                faData.clear();

                chal::appendCactusSubtree(finalAln, pC2h.string(), pFa.string(),
                                          pNw.string(), sp.outgroups, nodeCores);
                fs::remove(pC2h);
                fs::remove(pFa);
                fs::remove(pNw);
            }
        }

        if (R == 0) {
            fs::path outHal(opts.outputHalPath);
            if (outHal.has_parent_path()) fs::create_directories(outHal.parent_path());
            finalAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
            finalAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
            finalAln.save(opts.outputHalPath, false, nodeCores, 3);

            if (opts.validateHal) {
                std::unordered_map<std::string, std::string> leafFaPaths;
                for (const auto &lf : orderedLeaves) leafFaPaths[lf.eventName] = readyFasta.at(lf.eventName);
                validateChalGenomesRank0(opts.outputHalPath, leafFaPaths, nodeCores);
            }
        }
        mpi.barrier();
    }

    stats.halExportSeconds = nowSec() - tHal0;
    stats.totalWallSeconds = nowSec() - tStart;

    if (R == 0 && !opts.logFilePath.empty()) {
        std::ofstream lf(opts.logFilePath, std::ios::out | std::ios::app);
        lf << "[rabbit-cactus-mpi] Finished " << stats.totalAncestorsBuilt << " ancestors across "
           << W << " MPI ranks (" << mpi.num_nodes() << " nodes) in " << stats.totalWallSeconds << "s\n";
    }
    return stats;
}

} // namespace rc_engine
