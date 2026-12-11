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
#include <memory>
#include <mutex>
#include <omp.h>
#include <sched.h>
#include <set>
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

constexpr size_t kMaxMpiChunkBytes = 1ULL << 30; /* 1 GiB chunking for >2GB MPI safety */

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
        p += static_cast<size_t>(r);
        rem -= static_cast<size_t>(r);
    }
    return true;
}

static bool writePipeExactMpi(int fd, const void *src, size_t len) {
    const uint8_t *p = static_cast<const uint8_t *>(src);
    size_t rem = len;
    while (rem > 0) {
        ssize_t w = ::write(fd, p, std::min<size_t>(rem, 1u << 20));
        if (w < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        p += static_cast<size_t>(w);
        rem -= static_cast<size_t>(w);
    }
    return true;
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
                                          bool checkZero = true,
                                          const std::vector<int> *pinCpus = nullptr) {
    int inPipe[2]  = {-1, -1};
    int outPipe[2] = {-1, -1};
    int errPipe[2] = {-1, -1};

    if (stdinData && ::pipe2(inPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(inPipe) failed");
    if (stdoutFilePath.empty() && ::pipe2(outPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(outPipe) failed");
    if (::pipe2(errPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(errPipe) failed");

    pid_t pid = ::fork();
    if (pid < 0) throw std::runtime_error("fork() failed running " + args.front());
    if (pid == 0) {
        ::unsetenv("OMPI_COMM_WORLD_RANK");
        ::unsetenv("OMPI_COMM_WORLD_SIZE");
        ::unsetenv("PMIX_NAMESPACE");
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
            (void)writePipeExactMpi(fd, stdinData->data(), stdinData->size());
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

struct MpiCpuSocketInfo {
    int              nodeId = 0;
    std::vector<int> cpus;
};

static std::vector<MpiCpuSocketInfo> discoverNodeSocketsMpi(const cpu_set_t &allowedMask) {
    std::vector<int> activeCpus;
    for (int c = 0; c < CPU_SETSIZE; ++c) {
        if (CPU_ISSET(c, &allowedMask)) activeCpus.push_back(c);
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
        if (!placed) nodeBuckets.push_back({foundNode, {c}});
    }
    std::sort(nodeBuckets.begin(), nodeBuckets.end(), [](const auto &a, const auto &b) {
        return a.first < b.first;
    });

    std::vector<MpiCpuSocketInfo> out;
    for (auto &nb : nodeBuckets) {
        out.push_back(MpiCpuSocketInfo{nb.first, std::move(nb.second)});
    }
    return out;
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

    NodeSharedSeqView &operator=(NodeSharedSeqView &&o) noexcept {
        if (this != &o) {
            if (mpi && winHandle) {
                mpi->free_node_shared(basePtr, byteLen, winHandle);
            }
            mpi       = o.mpi;
            winHandle = o.winHandle;
            basePtr   = o.basePtr;
            byteLen   = o.byteLen;
            o.winHandle = nullptr;
            o.basePtr   = nullptr;
            o.byteLen   = 0;
        }
        return *this;
    }

    ~NodeSharedSeqView() {
        if (mpi && winHandle) {
            mpi->free_node_shared(basePtr, byteLen, winHandle);
        }
    }
};

/* In-memory virtual chunked genome built zero-copy from MPI_Win_allocate_shared or memory buffer! */
struct MpiVirtualGenome {
    std::string              fastaPath;
    std::vector<std::string> chunkFastas;
    std::vector<RcPaffySeqMap *> seqMaps;
    std::unordered_map<int, std::vector<RcLastzHitMeter *>> metersByStep;

    ~MpiVirtualGenome() {
        for (auto &kv : metersByStep) {
            for (auto *m : kv.second) {
                if (m) rc_lastz_meter_destroy(m);
            }
        }
        for (auto *sm : seqMaps) {
            if (sm) rc_paffy_seqmap_destroy(sm);
        }
    }

    static std::shared_ptr<MpiVirtualGenome> buildFromBuffer(const std::string &keyPath,
                                                             const char *buf,
                                                             size_t len,
                                                             int64_t chunkSize,
                                                             int64_t overlapSize) {
        auto g = std::make_shared<MpiVirtualGenome>();
        g->fastaPath = keyPath;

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
        size_t idx = 0;
        while (idx < len) {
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
                    while (j < len && buf[j] != '\n' && buf[j] != '\r' &&
                           buf[j] != ' ' && buf[j] != '\t' && buf[j] != '>') {
                        ++j;
                    }
                    curSeq.append(buf + idx, j - idx);
                    idx = j;
                }
            }
        }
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
        if (seqMaps.empty()) {
            seqMaps.assign(chunkFastas.size(), nullptr);
        }
        if (!seqMaps[chunkIdx]) {
            const std::string &cb = chunkFastas[chunkIdx];
            seqMaps[chunkIdx] = rc_paffy_seqmap_from_mem(cb.data(), cb.size());
        }
        return seqMaps[chunkIdx];
    }
};

struct RcBarWireFrameHdr {
    uint32_t destSlot     = 0;
    uint32_t nSubTasks    = 0;
    uint64_t payloadBytes = 0;
};

static void sendMpiBytesChunked(int dstRank, int tag, const void *ptr, size_t len) {
    const uint8_t *p = static_cast<const uint8_t *>(ptr);
    size_t off = 0;
    while (off < len) {
        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, len - off));
        MPI_Send(p + off, chunk, MPI_BYTE, dstRank, tag, MPI_COMM_WORLD);
        off += static_cast<size_t>(chunk);
    }
}

static void recvMpiBytesChunked(int srcRank, int tag, void *ptr, size_t len) {
    uint8_t *p = static_cast<uint8_t *>(ptr);
    size_t off = 0;
    while (off < len) {
        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, len - off));
        MPI_Recv(p + off, chunk, MPI_BYTE, srcRank, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        off += static_cast<size_t>(chunk);
    }
}

/* Run `rabbit-consolidated` on ownerRank while relaying Stage-A BAR tasks over MPI to `teamRanks[1..K-1]` */
static void runOwnerConsolidatedWithDistBar(const std::vector<std::string> &consCmd,
                                            const std::string &cwd,
                                            const std::string &cfgXml,
                                            const std::vector<int> &teamRanks,
                                            const std::vector<int> *pinCpus) {
    constexpr int kTagBarCfg  = 405;
    constexpr int kTagBarTask = 410;
    constexpr int kTagBarRes  = 412;

    /* Send config XML once to each helper rank in our BAR team */
    for (size_t sl = 1; sl < teamRanks.size(); ++sl) {
        uint64_t clen = cfgXml.size();
        MPI_Send(&clen, 1, MPI_UINT64_T, teamRanks[sl], kTagBarCfg, MPI_COMM_WORLD);
        if (clen > 0) sendMpiBytesChunked(teamRanks[sl], kTagBarCfg + 1, cfgXml.data(), cfgXml.size());
    }

    int coordToParent[2] = {-1, -1};
    int parentToCoord[2] = {-1, -1};
    int errPipe[2]       = {-1, -1};
    if (::pipe(coordToParent) != 0 || ::pipe(parentToCoord) != 0 || ::pipe2(errPipe, O_CLOEXEC) != 0) {
        throw std::runtime_error("pipe() failed setting up distributed BAR coordinator");
    }
    /* Keep child-facing ends inheritable across execv; mark parent-only ends FD_CLOEXEC */
    (void)::fcntl(coordToParent[0], F_SETFD, FD_CLOEXEC);
    (void)::fcntl(parentToCoord[1], F_SETFD, FD_CLOEXEC);

    pid_t pid = ::fork();
    if (pid < 0) throw std::runtime_error("fork() failed launching distributed BAR owner consolidated");
    if (pid == 0) {
        ::unsetenv("OMPI_COMM_WORLD_RANK");
        ::unsetenv("OMPI_COMM_WORLD_SIZE");
        ::unsetenv("PMIX_NAMESPACE");
        if (pinCpus && !pinCpus->empty()) {
            cpu_set_t cs;
            CPU_ZERO(&cs);
            for (int c : *pinCpus) {
                if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
            }
            (void)::sched_setaffinity(0, sizeof(cs), &cs);
        }
        if (!cwd.empty() && ::chdir(cwd.c_str()) != 0) ::_exit(126);

        ::setenv("RC_BAR_TEAM_SIZE", std::to_string(teamRanks.size()).c_str(), 1);
        ::setenv("RC_BAR_COORD_OUT_FD", std::to_string(coordToParent[1]).c_str(), 1);
        ::setenv("RC_BAR_COORD_IN_FD", std::to_string(parentToCoord[0]).c_str(), 1);

        ::close(errPipe[0]);
        ::dup2(errPipe[1], STDERR_FILENO);
        ::close(errPipe[1]);

        std::vector<char *> cargs;
        cargs.reserve(consCmd.size() + 1);
        for (const auto &s : consCmd) cargs.push_back(const_cast<char *>(s.c_str()));
        cargs.push_back(nullptr);
        ::execv(consCmd[0].c_str(), cargs.data());
        ::_exit(127);
    }

    ::close(coordToParent[1]);
    ::close(parentToCoord[0]);
    ::close(errPipe[1]);

    std::string errBytes;
    std::thread errThread([fd = errPipe[0], &errBytes]() {
        char buf[32768];
        for (;;) {
            ssize_t r = ::read(fd, buf, sizeof(buf));
            if (r < 0) { if (errno == EINTR) continue; break; }
            if (r == 0) break;
            errBytes.append(buf, static_cast<size_t>(r));
        }
        ::close(fd);
    });

    /* Relay Stage-A BAR task frames to MPI helper ranks and gather results back */
    std::vector<uint8_t> buf;
    std::vector<uint32_t> waveActiveSlots;
    for (;;) {
        RcBarWireFrameHdr fhdr{};
        if (!readPipeExactMpi(coordToParent[0], &fhdr, sizeof(fhdr))) break;
        if (fhdr.destSlot == 0 && fhdr.nSubTasks == 0 && fhdr.payloadBytes == 0) {
            break;
        }
        if (fhdr.destSlot == 0xFFFFFFFFu) {
            /* End of wave dispatch: collect results from all active remote slots in this wave */
            for (uint32_t sl : waveActiveSlots) {
                const int helperRank = teamRanks[sl];
                RcBarWireFrameHdr rhdr{};
                MPI_Recv(&rhdr, sizeof(rhdr), MPI_BYTE, helperRank, kTagBarRes, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                buf.resize(static_cast<size_t>(rhdr.payloadBytes));
                if (rhdr.payloadBytes > 0) {
                    recvMpiBytesChunked(helperRank, kTagBarRes + 1, buf.data(), buf.size());
                }
                if (!writePipeExactMpi(parentToCoord[1], &rhdr, sizeof(rhdr)) ||
                    (rhdr.payloadBytes > 0 && !writePipeExactMpi(parentToCoord[1], buf.data(), buf.size()))) {
                    throw std::runtime_error("Failed writing distributed BAR results back to consolidated");
                }
            }
            waveActiveSlots.clear();
            continue;
        }

        buf.resize(static_cast<size_t>(fhdr.payloadBytes));
        if (fhdr.payloadBytes > 0 && !readPipeExactMpi(coordToParent[0], buf.data(), buf.size())) {
            throw std::runtime_error("Truncated distributed BAR task payload from consolidated");
        }
        const int helperRank = teamRanks[fhdr.destSlot];
        MPI_Send(&fhdr, sizeof(fhdr), MPI_BYTE, helperRank, kTagBarTask, MPI_COMM_WORLD);
        if (fhdr.payloadBytes > 0) {
            sendMpiBytesChunked(helperRank, kTagBarTask + 1, buf.data(), buf.size());
        }
        waveActiveSlots.push_back(fhdr.destSlot);
    }

    /* Broadcast BAR EOF sentinel to all helper ranks in our team */
    RcBarWireFrameHdr eofHdr{0u, 0u, 0ULL};
    for (size_t sl = 1; sl < teamRanks.size(); ++sl) {
        MPI_Send(&eofHdr, sizeof(eofHdr), MPI_BYTE, teamRanks[sl], kTagBarTask, MPI_COMM_WORLD);
    }

    ::close(coordToParent[0]);
    ::close(parentToCoord[1]);
    errThread.join();

    int status = 0;
    ::waitpid(pid, &status, 0);
    int rc = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
    if (rc != 0) {
        throw std::runtime_error("Distributed BAR consolidated failed (rc=" + std::to_string(rc) + "):\n" + errBytes);
    }
}

/* Helper rank loop executing Stage-A BAR tasks on behalf of `ownerRank` */
static void runHelperDistBarLoop(int ownerRank,
                                 const EngineBinPaths &bins,
                                 const fs::path &rankPrivateDir,
                                 int helperThreads,
                                 const std::vector<int> *pinCpus) {
    constexpr int kTagBarCfg  = 405;
    constexpr int kTagBarTask = 410;
    constexpr int kTagBarRes  = 412;

    uint64_t clen = 0;
    MPI_Recv(&clen, 1, MPI_UINT64_T, ownerRank, kTagBarCfg, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    std::string cfgXml(static_cast<size_t>(clen), '\0');
    if (clen > 0) recvMpiBytesChunked(ownerRank, kTagBarCfg + 1, &cfgXml[0], cfgXml.size());

    fs::path cfgPath = rankPrivateDir / ("dist_bar_helper_" + std::to_string(ownerRank) + ".xml");
    writeBytesToFile(cfgPath.string(), cfgXml.data(), cfgXml.size());

    int inPipe[2]  = {-1, -1};
    int outPipe[2] = {-1, -1};
    int errPipe[2] = {-1, -1};
    if (::pipe2(inPipe, O_CLOEXEC) != 0 || ::pipe2(outPipe, O_CLOEXEC) != 0 || ::pipe2(errPipe, O_CLOEXEC) != 0) {
        throw std::runtime_error("pipe2 failed in runHelperDistBarLoop");
    }

    pid_t pid = ::fork();
    if (pid < 0) throw std::runtime_error("fork() failed in runHelperDistBarLoop");
    if (pid == 0) {
        ::unsetenv("OMPI_COMM_WORLD_RANK");
        ::unsetenv("OMPI_COMM_WORLD_SIZE");
        ::unsetenv("PMIX_NAMESPACE");
        if (pinCpus && !pinCpus->empty()) {
            cpu_set_t cs;
            CPU_ZERO(&cs);
            for (int c : *pinCpus) {
                if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
            }
            (void)::sched_setaffinity(0, sizeof(cs), &cs);
        }
        ::setenv("RC_BAR_WORKER_MODE", "1", 1);
        ::close(inPipe[1]);
        ::dup2(inPipe[0], STDIN_FILENO);
        ::close(inPipe[0]);
        ::close(outPipe[0]);
        ::dup2(outPipe[1], STDOUT_FILENO);
        ::close(outPipe[1]);
        ::close(errPipe[0]);
        ::dup2(errPipe[1], STDERR_FILENO);
        ::close(errPipe[1]);

        std::string thStr = std::to_string(std::max(1, helperThreads));
        std::string pStr  = cfgPath.string();
        char *cargs[] = {
            const_cast<char *>(bins.consolidatedBin.c_str()),
            const_cast<char *>("--params"),
            const_cast<char *>(pStr.c_str()),
            const_cast<char *>("--threads"),
            const_cast<char *>(thStr.c_str()),
            nullptr
        };
        ::execv(cargs[0], cargs);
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
            if (r < 0) { if (errno == EINTR) continue; break; }
            if (r == 0) break;
            errBytes.append(buf, static_cast<size_t>(r));
        }
        ::close(fd);
    });

    std::vector<uint8_t> buf;
    for (;;) {
        RcBarWireFrameHdr fhdr{};
        MPI_Recv(&fhdr, sizeof(fhdr), MPI_BYTE, ownerRank, kTagBarTask, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        if (fhdr.destSlot == 0 && fhdr.nSubTasks == 0 && fhdr.payloadBytes == 0) break;

        buf.resize(static_cast<size_t>(fhdr.payloadBytes));
        if (fhdr.payloadBytes > 0) {
            recvMpiBytesChunked(ownerRank, kTagBarTask + 1, buf.data(), buf.size());
        }
        if (!writePipeExactMpi(inPipe[1], &fhdr, sizeof(fhdr)) ||
            (fhdr.payloadBytes > 0 && !writePipeExactMpi(inPipe[1], buf.data(), buf.size()))) {
            throw std::runtime_error("Failed writing task frame to BAR helper worker");
        }

        RcBarWireFrameHdr rhdr{};
        if (!readPipeExactMpi(outPipe[0], &rhdr, sizeof(rhdr))) {
            throw std::runtime_error("Failed reading result header from BAR helper worker");
        }
        buf.resize(static_cast<size_t>(rhdr.payloadBytes));
        if (rhdr.payloadBytes > 0 && !readPipeExactMpi(outPipe[0], buf.data(), buf.size())) {
            throw std::runtime_error("Failed reading result payload from BAR helper worker");
        }

        MPI_Send(&rhdr, sizeof(rhdr), MPI_BYTE, ownerRank, kTagBarRes, MPI_COMM_WORLD);
        if (rhdr.payloadBytes > 0) {
            sendMpiBytesChunked(ownerRank, kTagBarRes + 1, buf.data(), buf.size());
        }
    }

    ::close(inPipe[1]);
    ::close(outPipe[0]);
    errThread.join();

    int status = 0;
    ::waitpid(pid, &status, 0);
    fs::remove(cfgPath);
    int rc = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
    if (rc != 0) {
        throw std::runtime_error("BAR helper worker failed (rc=" + std::to_string(rc) + "):\n" + errBytes);
    }
}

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
        /* Release packed DNA immediately so validating 10,000 leaves takes O(1) RAM */
        std::vector<uint8_t>().swap(aln.genomes[static_cast<size_t>(gIdx)].dnaPacked);
        aln.genomes[static_cast<size_t>(gIdx)].dnaLoaded = false;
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

    /* Capture node-wide CPU mask & discover physical NUMA sockets (`1 Socket = 1 MPI Rank` affinity!) */
    cpu_set_t origNodeAffinity;
    CPU_ZERO(&origNodeAffinity);
    const bool haveOrigAffinity = (::sched_getaffinity(0, sizeof(origNodeAffinity), &origNodeAffinity) == 0);
    std::vector<int> mySocketCpus;
    if (haveOrigAffinity && nodeLocalSize >= 2) {
        auto nodeSockets = discoverNodeSocketsMpi(origNodeAffinity);
        if (nodeSockets.size() >= static_cast<size_t>(nodeLocalSize)) {
            mySocketCpus = nodeSockets[static_cast<size_t>(nodeLocalRank)].cpus;
            const int perRankCap = std::max(1, nodeCores / nodeLocalSize);
            if (static_cast<int>(mySocketCpus.size()) > perRankCap) {
                mySocketCpus.resize(static_cast<size_t>(perRankCap));
            }
        }
    }

    auto setRankAffinity = [&](bool useDedicatedSocket) {
        if (useDedicatedSocket && !mySocketCpus.empty()) {
            cpu_set_t cs;
            CPU_ZERO(&cs);
            for (int c : mySocketCpus) {
                if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
            }
            (void)::sched_setaffinity(0, sizeof(cs), &cs);
        } else if (haveOrigAffinity) {
            (void)::sched_setaffinity(0, sizeof(origNodeAffinity), &origNodeAffinity);
        }
    };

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
            if (pj == "red")                  pp->setAttr("active", opts.maskMode == "red" ? "1" : "0");
            else if (pj == "lastzRepeatMask") pp->setAttr("active", opts.maskMode == "lastz" ? "1" : "0");
            else if (pj == "fastan")          pp->setAttr("active", opts.maskMode == "fastan" ? "1" : "0");
            else if (pj == "dna-brnn")        pp->setAttr("active", "0");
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

    uint64_t jobUid = (R == 0)
        ? (static_cast<uint64_t>(::getpid()) * 1000000ULL + static_cast<uint64_t>(tStart * 1000.0) % 1000000ULL)
        : 0ULL;
    MPI_Bcast(&jobUid, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);

    uint64_t approxInputBytes = 0;
    bool anyGzipInput = false;
    for (const auto &kv : plan.inputSeqMap) {
        std::error_code ec;
        if (fs::is_regular_file(kv.second, ec)) approxInputBytes += fs::file_size(kv.second, ec);
        if (kv.second.size() >= 3 && kv.second.compare(kv.second.size() - 3, 3, ".gz") == 0) anyGzipInput = true;
    }

    int useShmFlag = 0;
    if (opts.workDir.empty() && nodeLocalRank == 0) {
        struct statvfs shmVfs{};
        if (::statvfs("/dev/shm", &shmVfs) == 0) {
            uint64_t freeBytes = static_cast<uint64_t>(shmVfs.f_bavail) * static_cast<uint64_t>(shmVfs.f_frsize);
            const uint64_t mul = anyGzipInput ? 48ULL : 16ULL;
            if (freeBytes > std::max<uint64_t>(8ULL << 30, approxInputBytes * mul)) {
                useShmFlag = 1;
            }
        }
    }
    MPI_Bcast(&useShmFlag, 1, MPI_INT, 0, mpi.node_comm());

    fs::path baseStage = useShmFlag
        ? fs::path("/dev/shm")
        : (!opts.workDir.empty() ? fs::path(opts.workDir) : fs::temp_directory_path());
    fs::path nodeSharedDir  = baseStage / ("rc_mpi_" + std::to_string(jobUid) + "_n" + std::to_string(mpi.node_id()));
    fs::path rankPrivateDir = nodeSharedDir / ("rank_" + std::to_string(R));

    if (nodeLocalRank == 0) {
        fs::create_directories(nodeSharedDir / "pp");
        fs::create_directories(nodeSharedDir / "refs");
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

    int myHasLeafWork = myInputSubset.empty() ? 0 : 1;
    int activeLeafRanksOnNode = 0;
    MPI_Allreduce(&myHasLeafWork, &activeLeafRanksOnNode, 1, MPI_INT, MPI_SUM, mpi.node_comm());
    setRankAffinity(activeLeafRanksOnNode >= 2);
    const int leafPpThreads = std::max(1, nodeCores / std::max(1, activeLeafRanksOnNode));

    std::unordered_map<std::string, PreprocessedGenomeInfo> myLeafDone;
    if (!myInputSubset.empty()) {
        myLeafDone = preprocessInputGenomes(myInputSubset, config, opts.skipPreprocessor,
                                            (rankPrivateDir / "pp_own").string(), leafPpThreads,
                                            /*allowForkParallel=*/false);
    }

    const std::string effectiveShardDir = !mopts.shardSubtreesDir.empty() ? mopts.shardSubtreesDir : opts.shardSubtreesDir;
    const bool wantMonolithicHal = !opts.noMonolithicHal && !opts.outputHalPath.empty() &&
                                   (effectiveShardDir.empty() || opts.outputHalPath != effectiveShardDir);

    /* Compute static consumer reference counts across all progressive subproblems for exact sequence & /dev/shm GC */
    std::unordered_set<std::string> isInputLeafEvent;
    for (const auto &lf : orderedLeaves) {
        isInputLeafEvent.insert(lf.eventName);
    }
    std::unordered_map<std::string, int> remainingConsumers;
    for (const auto &sp : plan.subproblemsPostOrder) {
        std::set<std::string> usedBySubproblem;
        for (const auto &ig : sp.ingroups) usedBySubproblem.insert(ig);
        for (const auto &og : sp.outgroups) usedBySubproblem.insert(og);
        for (const auto &ev : usedBySubproblem) {
            ++remainingConsumers[ev];
        }
    }

    /* Query /dev/shm window budget once per node so B10K (10,000+ genomes) never exhausts /dev/shm */
    uint64_t shmWindowBudgetBytes = 0;
    if (nodeLocalRank == 0) {
        if (const char *envB = std::getenv("RC_MPI_SHM_BUDGET_BYTES")) {
            shmWindowBudgetBytes = std::strtoull(envB, nullptr, 10);
        } else {
            struct statvfs shmVfs{};
            if (::statvfs("/dev/shm", &shmVfs) == 0) {
                uint64_t avail = static_cast<uint64_t>(shmVfs.f_bavail) * static_cast<uint64_t>(shmVfs.f_frsize);
                shmWindowBudgetBytes = avail / 2ULL;
            }
        }
    }
    MPI_Bcast(&shmWindowBudgetBytes, 1, MPI_UINT64_T, 0, mpi.node_comm());
    uint64_t activeShmWindowBytes = 0;
    uint64_t peakShmWindowBytes   = 0;
    size_t   reclaimedSeqEvents   = 0;

    std::unordered_map<std::string, std::string> readyFasta;
    std::unordered_map<std::string, NodeSharedSeqView> nodeSharedSeqByEvent;
    std::unordered_map<std::string, std::pair<const char *, size_t>> sharedMemByPath;
    std::unordered_map<std::string, std::string> virtualSubseqBlobs;

    /* Node-leader deduplicated sequence publisher (1 network copy per physical node + /dev/shm budget guard) */
    auto publishEventFastaToNode = [&](const std::string &ev,
                                       int ownerRank,
                                       std::string &&ownerBytes,
                                       const fs::path &sharedFaPath,
                                       bool needForAlign,
                                       bool needFileOnDisk) {
        if (!needForAlign && !needFileOnDisk) {
            ownerBytes.clear();
            ownerBytes.shrink_to_fit();
            return;
        }

        int meta[2] = {0, 0};
        if (R == ownerRank) {
            meta[0] = mpi.node_id();
            meta[1] = nodeLocalRank;
        }
        MPI_Bcast(meta, 2, MPI_INT, ownerRank, MPI_COMM_WORLD);
        const int ownerNodeId    = meta[0];
        const int ownerNodeLocal = meta[1];

        std::string leaderBuf;
        if (R == ownerRank && ownerNodeLocal == 0) {
            leaderBuf = std::move(ownerBytes);
        } else if (mpi.node_id() == ownerNodeId && ownerNodeLocal != 0) {
            constexpr int kTagIntraLen  = 410;
            constexpr int kTagIntraBody = 411;
            if (nodeLocalRank == ownerNodeLocal) {
                uint64_t ln = ownerBytes.size();
                MPI_Send(&ln, 1, MPI_UINT64_T, 0, kTagIntraLen, mpi.node_comm());
                size_t off = 0;
                while (off < ln) {
                    int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, static_cast<size_t>(ln) - off));
                    MPI_Send(ownerBytes.data() + off, chunk, MPI_CHAR, 0, kTagIntraBody, mpi.node_comm());
                    off += static_cast<size_t>(chunk);
                }
                ownerBytes.clear();
                ownerBytes.shrink_to_fit();
            } else if (nodeLocalRank == 0) {
                uint64_t ln = 0;
                MPI_Recv(&ln, 1, MPI_UINT64_T, ownerNodeLocal, kTagIntraLen, mpi.node_comm(), MPI_STATUS_IGNORE);
                leaderBuf.resize(static_cast<size_t>(ln));
                size_t off = 0;
                while (off < ln) {
                    int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, static_cast<size_t>(ln) - off));
                    MPI_Recv(&leaderBuf[0] + off, chunk, MPI_CHAR, ownerNodeLocal, kTagIntraBody, mpi.node_comm(), MPI_STATUS_IGNORE);
                    off += static_cast<size_t>(chunk);
                }
            }
        }
        ownerBytes.clear();
        ownerBytes.shrink_to_fit();

        uint64_t byteLen = 0;
        if (nodeLocalRank == 0) {
            byteLen = leaderBuf.size();
            if (mpi.num_nodes() > 1) {
                MPI_Bcast(&byteLen, 1, MPI_UINT64_T, ownerNodeId, mpi.node_roots_comm());
                if (mpi.node_id() != ownerNodeId) {
                    leaderBuf.resize(static_cast<size_t>(byteLen));
                }
                size_t off = 0;
                while (off < byteLen) {
                    int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, static_cast<size_t>(byteLen) - off));
                    MPI_Bcast(&leaderBuf[0] + off, chunk, MPI_CHAR, ownerNodeId, mpi.node_roots_comm());
                    off += static_cast<size_t>(chunk);
                }
            }
            writeBytesToFile(sharedFaPath.string(), leaderBuf.data(), leaderBuf.size());
        }
        MPI_Bcast(&byteLen, 1, MPI_UINT64_T, 0, mpi.node_comm());

        const bool allocInShmWin = needForAlign && (activeShmWindowBytes + byteLen <= shmWindowBudgetBytes);
        if (allocInShmWin) {
            NodeSharedSeqView view;
            view.mpi     = &mpi;
            view.byteLen = static_cast<size_t>(byteLen);
            view.basePtr = static_cast<char *>(mpi.alloc_node_shared(view.byteLen, &view.winHandle));
            if (nodeLocalRank == 0 && view.byteLen > 0) {
                std::memcpy(view.basePtr, leaderBuf.data(), view.byteLen);
            }
            MPI_Win_fence(0, *static_cast<MPI_Win *>(view.winHandle));
            sharedMemByPath[sharedFaPath.string()] = {view.basePtr, view.byteLen};
            nodeSharedSeqByEvent[ev] = std::move(view);
            activeShmWindowBytes += byteLen;
            if (activeShmWindowBytes > peakShmWindowBytes) {
                peakShmWindowBytes = activeShmWindowBytes;
            }
        }
        leaderBuf.clear();
        leaderBuf.shrink_to_fit();
        readyFasta[ev] = sharedFaPath.string();
    };

    for (size_t gi = 0; gi < orderedLeaves.size(); ++gi) {
        const std::string &ev = orderedLeaves[gi].eventName;
        const int ownerRank = static_cast<int>(gi % static_cast<size_t>(W));

        std::string fastaBytes;
        if (R == ownerRank) {
            fastaBytes = slurpFile(myLeafDone.at(ev).fastaPath);
            fs::remove(myLeafDone.at(ev).fastaPath);
        }
        const bool needAlign = (remainingConsumers[ev] > 0);
        const bool needFile  = needAlign || opts.validateHal;
        fs::path sharedFaPath = nodeSharedDir / "pp" / (ev + ".fa");
        publishEventFastaToNode(ev, ownerRank, std::move(fastaBytes), sharedFaPath, needAlign, needFile);
    }
    mpi.node_barrier();
    stats.preprocessSeconds = nowSec() - tPp0;

    /* 3. Phase 4 (v4.4) In-Process Zero-Copy Alignment + P2P Direct-to-Owner Routing + Distributed BAR */
    const double tDag0 = nowSec();
    const size_t nAnc  = plan.subproblemsPostOrder.size();

    std::unordered_map<std::string, std::shared_ptr<MpiVirtualGenome>> chunkCache;
    auto getVirtualGenome = [&](const std::string &faKey, int stepNeeded) -> std::shared_ptr<MpiVirtualGenome> {
        auto it = chunkCache.find(faKey);
        if (it == chunkCache.end()) {
            std::shared_ptr<MpiVirtualGenome> entry;
            auto itShm = sharedMemByPath.find(faKey);
            auto itSub = virtualSubseqBlobs.find(faKey);
            if (itShm != sharedMemByPath.end()) {
                entry = MpiVirtualGenome::buildFromBuffer(
                    faKey, itShm->second.first, itShm->second.second, config.chunkSize, config.overlapSize);
            } else if (itSub != virtualSubseqBlobs.end()) {
                entry = MpiVirtualGenome::buildFromBuffer(
                    faKey, itSub->second.data(), itSub->second.size(), config.chunkSize, config.overlapSize);
            } else {
                std::string raw = slurpFile(faKey);
                entry = MpiVirtualGenome::buildFromBuffer(
                    faKey, raw.data(), raw.size(), config.chunkSize, config.overlapSize);
            }
            it = chunkCache.emplace(faKey, std::move(entry)).first;
        }
        auto &entry = it->second;
        if (R == 0 && stepNeeded > 0 && !entry->metersByStep.count(stepNeeded)) {
            const size_t nC = entry->chunkFastas.size();
            auto &vec = entry->metersByStep[stepNeeded];
            vec.assign(nC, nullptr);
            #pragma omp parallel for num_threads(std::max(1, std::min<int>(nodeCores, static_cast<int>(nC)))) schedule(dynamic, 1)
            for (size_t i = 0; i < nC; ++i) {
                const std::string &cb = entry->chunkFastas[i];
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
        std::vector<std::string> stageDechunkedPafs; /* Kept ONLY on ancStates[ai].ownerRank! */
    };

    struct AncestorRuntimeState {
        bool consolidatedDone = false;
        int  ownerRank        = 0;
        int  treeHeight       = 0;
        std::unordered_map<std::string, std::string> effectiveIngroupFasta;

        std::vector<bool>        ingroupPairLaunched;
        std::vector<bool>        ingroupPairDone;
        std::vector<std::string> ingroupPairPafs; /* Kept ONLY on ownerRank! */
        std::vector<IngroupOgChainState> ogChains;

        std::string c2hBytes;
        std::string c2hFaBytes;
    };

    /* Pre-assign ancestor ownerRank per tree height so sibling clades land on distinct ranks and
     * completed PAF alignments stream directly via P2P MPI_Isend to ownerRank without global MPI_Bcast! */
    std::vector<AncestorRuntimeState> ancStates(nAnc);
    {
        std::unordered_map<std::string, int> evHeight;
        std::unordered_map<int, int> levelCursor;
        for (size_t ai = 0; ai < nAnc; ++ai) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            int h = 0;
            for (const auto &ig : sp.ingroups) {
                auto itH = evHeight.find(ig);
                if (itH != evHeight.end()) h = std::max(h, itH->second + 1);
            }
            evHeight[sp.eventName] = h;
            st.treeHeight = h;
            if (ai + 1 == nAnc) {
                st.ownerRank = 0; /* Root ancestor owned by Rank 0 */
            } else {
                st.ownerRank = (levelCursor[h]++) % W;
            }
            st.ingroupPairLaunched.assign(sp.ingroupPairs.size(), false);
            st.ingroupPairDone.assign(sp.ingroupPairs.size(), false);
            st.ingroupPairPafs.resize(sp.ingroupPairs.size());
            st.ogChains.resize(sp.ingroups.size());
            for (size_t k = 0; k < sp.ingroups.size(); ++k) {
                st.ogChains[k].ingroupName = sp.ingroups[k];
            }
        }
    }

    /* Persistent per-rank NUMA-local TargetIndex & RcBpafBlock reused across batches and waves! */
    RcLastzTargetIndex *rankCachedTargetIdx = nullptr;
    std::string         rankCachedTargetKey;
    RcBpafBlock         rankBpaf;
    rc_bpaf_block_init(&rankBpaf);
    struct RankLzCleaner {
        RcLastzTargetIndex *&idx;
        RcBpafBlock &bpaf;
        ~RankLzCleaner() {
            if (idx) {
                rc_lastz_target_index_destroy(idx);
                idx = nullptr;
            }
            rc_bpaf_block_free(&bpaf);
        }
    } lzCleaner{rankCachedTargetIdx, rankBpaf};

    std::unordered_map<std::string, int> globalTargetWarmRank;

    struct PairBatchOwner {
        size_t ancIdx = 0;
        bool   isIngroupPair = true;
        size_t slotIdx = 0;
        size_t ogStage = 0;
        int    ownerRank = 0;
        std::string targetFasta;
        std::string queryFasta;
        double      distance = 0.0;
        size_t      numChunksA = 0;
        size_t      numChunksB = 0;
        std::vector<std::string> dechunkedPieces; /* Populated ONLY on ownerRank! */
    };

    struct ChunkJob {
        size_t                           ownerIdx = 0;
        size_t                           pieceSlot = 0;
        std::shared_ptr<MpiVirtualGenome> genomeA;
        std::shared_ptr<MpiVirtualGenome> genomeB;
        size_t                           chunkAIdx = 0;
        size_t                           chunkBIdx = 0;
        std::string                      targetKey;
        std::vector<std::string>         lzArgs;
        uint64_t                         estHits = 0;
        int                              assignedRank = 0;
        int                              destOwnerRank = 0;
    };

    if (!effectiveShardDir.empty() && R == 0) {
        fs::create_directories(effectiveShardDir);
    }
    mpi.barrier();

    /* Collective resource releaser invoked identically on all ranks when remainingConsumers[ev] reaches 0 */
    auto releaseEventResources = [&](const std::string &ev) {
        auto itFa = readyFasta.find(ev);
        const std::string faPath = (itFa != readyFasta.end()) ? itFa->second : std::string();
        if (!faPath.empty()) {
            chunkCache.erase(faPath);
            const std::string prefix = faPath + "#";
            if (!rankCachedTargetKey.empty() && rankCachedTargetKey.rfind(prefix, 0) == 0) {
                if (rankCachedTargetIdx) {
                    rc_lastz_target_index_destroy(rankCachedTargetIdx);
                    rankCachedTargetIdx = nullptr;
                }
                rankCachedTargetKey.clear();
            }
            for (auto itW = globalTargetWarmRank.begin(); itW != globalTargetWarmRank.end(); ) {
                if (itW->first.rfind(prefix, 0) == 0) {
                    itW = globalTargetWarmRank.erase(itW);
                } else {
                    ++itW;
                }
            }
            sharedMemByPath.erase(faPath);
        }

        mpi.node_barrier();
        auto itWin = nodeSharedSeqByEvent.find(ev);
        if (itWin != nodeSharedSeqByEvent.end()) {
            const uint64_t freed = static_cast<uint64_t>(itWin->second.byteLen);
            activeShmWindowBytes = (activeShmWindowBytes >= freed) ? (activeShmWindowBytes - freed) : 0ULL;
            nodeSharedSeqByEvent.erase(itWin); /* Collective MPI_Win_fence + MPI_Win_free across nodeComm_ */
        }

        const bool keepFileForValidate = opts.validateHal && (isInputLeafEvent.count(ev) > 0);
        if (!keepFileForValidate && !faPath.empty()) {
            if (nodeLocalRank == 0) {
                std::error_code ec;
                fs::remove(faPath, ec);
            }
            readyFasta.erase(ev);
        }
        ++reclaimedSeqEvents;
    };

    const int alignMode = (config.leftAlign == "canonical")
                              ? RC_PAFFY_CANONICAL_ALIGN
                              : ((config.leftAlign == "left") ? RC_PAFFY_LEFT_ALIGN : RC_PAFFY_NO_ALIGN);
    const bool forceDistBar = (std::getenv("RC_MPI_DIST_BAR") != nullptr &&
                               std::getenv("RC_MPI_DIST_BAR")[0] == '1');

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
                        if (pLen > 0) MPI_Bcast(&umFa[0], static_cast<int>(pLen), MPI_CHAR, 0, mpi.node_comm());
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
                        ai, true, pi, 0, st.ownerRank,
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
                                ai, false, ki, oc.nextOgIdx, st.ownerRank,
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
                            ai, false, ki, oc.nextOgIdx, st.ownerRank,
                            st.effectiveIngroupFasta.at(oc.ingroupName),
                            readyFasta.at(ogName),
                            spec.distance, 0, 0, {}
                        });
                        ++oc.nextOgIdx;
                    }
                }
            }
        }

        /* B. In-Process `librc_lastz -> RcBpafBlock -> librc_paffy` + P2P Async `MPI_Isend` to `ownerRank`! */
        if (!runnablePairs.empty()) {
            std::vector<ChunkJob> jobs;
            std::vector<const RcLastzHitMeter *> jobMeters;
            std::vector<int> jobWithTrans;

            for (size_t oi = 0; oi < runnablePairs.size(); ++oi) {
                auto &ow = runnablePairs[oi];
                auto lzArgs = config.getLastzArgsForDistance(ow.distance);
                int step = 1, withTrans = 1;
                extractLastzSeedMeta(lzArgs, step, withTrans);

                auto cgA = getVirtualGenome(ow.targetFasta, step);
                auto cgB = getVirtualGenome(ow.queryFasta, 0);
                ow.numChunksA = cgA->chunkFastas.size();
                ow.numChunksB = cgB->chunkFastas.size();
                if (R == ow.ownerRank) {
                    ow.dechunkedPieces.resize(ow.numChunksA * ow.numChunksB);
                }

                for (size_t ia = 0; ia < ow.numChunksA; ++ia) {
                    std::string tKey = cgA->fastaPath + "#" + std::to_string(ia);
                    for (const auto &a : lzArgs) {
                        tKey.push_back('\x1f');
                        tKey += a;
                    }
                    for (size_t ib = 0; ib < ow.numChunksB; ++ib) {
                        jobs.push_back(ChunkJob{
                            oi, ia * ow.numChunksB + ib,
                            cgA, cgB, ia, ib,
                            tKey, lzArgs,
                            1000ULL, 0, ow.ownerRank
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
                setRankAffinity(false);
                #pragma omp parallel for num_threads(nodeCores) schedule(dynamic, 16)
                for (size_t ji = 0; ji < jobs.size(); ++ji) {
                    if (jobMeters[ji] != nullptr) {
                        const std::string &qb = jobs[ji].genomeB->chunkFastas[jobs[ji].chunkBIdx];
                        int sampleQStep = std::max(1, static_cast<int>(qb.size() / 500000ULL));
                        jobs[ji].estHits += rc_lastz_count_hits(
                            jobMeters[ji], qb.data(), qb.size(), sampleQStep, jobWithTrans[ji], 1, nullptr, 0, nullptr);
                    }
                }
            }

            const size_t nJobs = jobs.size();
            stats.totalChunkPairsAligned += nJobs;

            if (nJobs > 0) {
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

                /* Greedy LPT load balancing with persistent cross-wave NUMA rank affinity! */
                std::vector<double> rankLoad(W, 0.0);
                for (size_t jIdx : lptOrder) {
                    ChunkJob &cj = jobs[jIdx];
                    int prefRank = -1;
                    auto itW = globalTargetWarmRank.find(cj.targetKey);
                    if (itW != globalTargetWarmRank.end()) prefRank = itW->second;

                    int bestRank = 0;
                    double bestEffLoad = 1e300;
                    for (int r = 0; r < W; ++r) {
                        double eff = rankLoad[r];
                        if (prefRank >= 0 && r != prefRank) {
                            eff = eff * 1.15 + 8000.0; /* Prefer rank already holding target index in L3/NUMA RAM */
                        } else if (prefRank < 0 && r == cj.destOwnerRank) {
                            eff = eff * 0.98; /* Slight tie-breaker favoring ownerRank to avoid P2P send */
                        }
                        if (eff < bestEffLoad) {
                            bestEffLoad = eff;
                            bestRank = r;
                        }
                    }
                    cj.assignedRank = bestRank;
                    rankLoad[bestRank] += static_cast<double>(cj.estHits);
                    if (prefRank < 0) {
                        globalTargetWarmRank[cj.targetKey] = bestRank;
                    }
                }

                std::vector<size_t> myJobIdxs;
                size_t expectedRemoteRecvs = 0;
                for (size_t j = 0; j < nJobs; ++j) {
                    if (jobs[j].assignedRank == R) myJobIdxs.push_back(j);
                    if (jobs[j].destOwnerRank == R && jobs[j].assignedRank != R) ++expectedRemoteRecvs;
                }

                int myActive = myJobIdxs.empty() ? 0 : 1;
                int activeRanksOnNode = 0;
                MPI_Allreduce(&myActive, &activeRanksOnNode, 1, MPI_INT, MPI_SUM, mpi.node_comm());
                setRankAffinity(activeRanksOnNode >= 2);
                const int myBudgetCores = std::max(1, nodeCores / std::max(1, activeRanksOnNode));

                /* P2P async send/recv state (overlaps computation with network delivery to ownerRank!) */
                constexpr int kTagPafHdr  = 310;
                constexpr int kTagPafBody = 311;
                struct PafPktHdr {
                    uint64_t jobIdx  = 0;
                    uint64_t byteLen = 0;
                };
                struct OutgoingP2PPaf {
                    PafPktHdr                hdr;
                    std::string              body;
                    std::vector<MPI_Request> reqs;
                };
                std::vector<std::unique_ptr<OutgoingP2PPaf>> outFlight;
                size_t receivedRemoteCount = 0;

                auto drainIncomingP2P = [&](bool blockForOne) {
                    while (receivedRemoteCount < expectedRemoteRecvs) {
                        if (!blockForOne) {
                            int flag = 0;
                            MPI_Iprobe(MPI_ANY_SOURCE, kTagPafHdr, MPI_COMM_WORLD, &flag, MPI_STATUS_IGNORE);
                            if (!flag) break;
                        }
                        MPI_Status st{};
                        PafPktHdr phdr{};
                        MPI_Recv(&phdr, sizeof(phdr), MPI_BYTE, MPI_ANY_SOURCE, kTagPafHdr, MPI_COMM_WORLD, &st);
                        const int srcRank = st.MPI_SOURCE;
                        std::string pafStr(static_cast<size_t>(phdr.byteLen), '\0');
                        size_t off = 0;
                        while (off < phdr.byteLen) {
                            int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, static_cast<size_t>(phdr.byteLen) - off));
                            MPI_Recv(&pafStr[0] + off, chunk, MPI_CHAR, srcRank, kTagPafBody, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                            off += static_cast<size_t>(chunk);
                        }
                        const ChunkJob &rj = jobs[static_cast<size_t>(phdr.jobIdx)];
                        runnablePairs[rj.ownerIdx].dechunkedPieces[rj.pieceSlot] = std::move(pafStr);
                        ++receivedRemoteCount;
                        if (blockForOne) break;
                    }
                };

                auto progressOutgoingP2P = [&]() {
                    for (auto &pkt : outFlight) {
                        for (MPI_Request &rq : pkt->reqs) {
                            if (rq != MPI_REQUEST_NULL) {
                                int done = 0;
                                MPI_Test(&rq, &done, MPI_STATUS_IGNORE);
                            }
                        }
                    }
                };

                if (!myJobIdxs.empty()) {
                    struct MpiTargetGroup {
                        std::string                      targetKey;
                        std::shared_ptr<MpiVirtualGenome> genomeA;
                        size_t                           chunkAIdx = 0;
                        std::vector<std::string>         lzArgs;
                        uint64_t                         totalEstHits = 0;
                        std::vector<size_t>              jobIndices;
                    };

                    std::vector<MpiTargetGroup> groups;
                    {
                        std::unordered_map<std::string, size_t> gMap;
                        for (size_t jIdx : myJobIdxs) {
                            const auto &cj = jobs[jIdx];
                            auto [it, ins] = gMap.emplace(cj.targetKey, groups.size());
                            if (ins) {
                                groups.push_back(MpiTargetGroup{cj.targetKey, cj.genomeA, cj.chunkAIdx, cj.lzArgs, 0ULL, {}});
                            }
                            groups[it->second].totalEstHits += cj.estHits;
                            groups[it->second].jobIndices.push_back(jIdx);
                        }
                    }

                    /* Execute warm target group first (0.000s target rebuild!), then descending LPT! */
                    std::sort(groups.begin(), groups.end(), [&](const MpiTargetGroup &x, const MpiTargetGroup &y) {
                        const bool xWarm = (!rankCachedTargetKey.empty() && x.targetKey == rankCachedTargetKey);
                        const bool yWarm = (!rankCachedTargetKey.empty() && y.targetKey == rankCachedTargetKey);
                        if (xWarm != yWarm) return xWarm > yWarm;
                        if (x.totalEstHits != y.totalEstHits) return x.totalEstHits > y.totalEstHits;
                        return x.targetKey < y.targetKey;
                    });

                    const int lzThreads    = std::max(1, std::min(64, myBudgetCores));
                    const int paffyThreads = std::max(1, std::min(18, lzThreads));

                    for (const auto &grp : groups) {
                        const RcPaffySeqMap *targetMap = (alignMode != RC_PAFFY_NO_ALIGN)
                                                             ? grp.genomeA->getOrBuildSeqMap(grp.chunkAIdx)
                                                             : nullptr;
                        const std::string &targetChunkFa = grp.genomeA->chunkFastas[grp.chunkAIdx];

                        if (grp.targetKey != rankCachedTargetKey || rankCachedTargetIdx == nullptr) {
                            if (rankCachedTargetIdx) {
                                rc_lastz_target_index_destroy(rankCachedTargetIdx);
                                rankCachedTargetIdx = nullptr;
                            }
                            std::vector<const char *> cargs;
                            cargs.reserve(grp.lzArgs.size() + 1);
                            cargs.push_back("--format=paf:wfmash");
                            for (const auto &s : grp.lzArgs) cargs.push_back(s.c_str());
                            rankCachedTargetIdx = rc_lastz_target_index_build(
                                targetChunkFa.data(), targetChunkFa.size(),
                                cargs.data(), static_cast<int>(cargs.size()), lzThreads);
                            if (!rankCachedTargetIdx) {
                                rankCachedTargetKey.clear();
                                throw std::runtime_error("MPI rc_lastz_target_index_build failed on " + grp.targetKey);
                            }
                            rankCachedTargetKey = grp.targetKey;
                        }

                        for (size_t jIdx : grp.jobIndices) {
                            const ChunkJob &cj = jobs[jIdx];
                            const std::string &queryChunkFa = cj.genomeB->chunkFastas[cj.chunkBIdx];
                            rc_bpaf_block_clear(&rankBpaf);
                            int lrc = rc_lastz_align_bpaf(
                                rankCachedTargetIdx, queryChunkFa.data(), queryChunkFa.size(), lzThreads, &rankBpaf);
                            if (lrc != 0) {
                                throw std::runtime_error("MPI rc_lastz_align_bpaf failed (rc=" + std::to_string(lrc) + ")");
                            }

                            std::string finalPaf;
                            if (rankBpaf.num_records > 0) {
                                const bool sameChunk = (cj.genomeB.get() == grp.genomeA.get() && cj.chunkBIdx == grp.chunkAIdx);
                                const RcPaffySeqMap *queryMap = (alignMode == RC_PAFFY_NO_ALIGN)
                                                                    ? nullptr
                                                                    : (sameChunk ? targetMap : cj.genomeB->getOrBuildSeqMap(cj.chunkBIdx));
                                char *outBuf = nullptr;
                                size_t outLen = 0;
                                int prc = rc_paffy_left_align_dechunk_bpaf(
                                    &rankBpaf, targetMap, queryMap, alignMode,
                                    /*dechunk_query=*/true, /*dechunk_target=*/true,
                                    paffyThreads, &outBuf, &outLen);
                                if (prc != 0) {
                                    std::free(outBuf);
                                    throw std::runtime_error("MPI rc_paffy_left_align_dechunk_bpaf failed");
                                }
                                if (outBuf && outLen > 0) finalPaf.assign(outBuf, outLen);
                                std::free(outBuf);
                            }

                            if (cj.destOwnerRank == R) {
                                runnablePairs[cj.ownerIdx].dechunkedPieces[cj.pieceSlot] = std::move(finalPaf);
                            } else {
                                auto pkt = std::make_unique<OutgoingP2PPaf>();
                                pkt->hdr.jobIdx  = jIdx;
                                pkt->hdr.byteLen = finalPaf.size();
                                pkt->body        = std::move(finalPaf);

                                MPI_Request rHdr = MPI_REQUEST_NULL;
                                MPI_Isend(&pkt->hdr, sizeof(pkt->hdr), MPI_BYTE,
                                          cj.destOwnerRank, kTagPafHdr, MPI_COMM_WORLD, &rHdr);
                                pkt->reqs.push_back(rHdr);

                                size_t off = 0;
                                while (off < pkt->hdr.byteLen) {
                                    int chunk = static_cast<int>(std::min<size_t>(
                                        kMaxMpiChunkBytes, static_cast<size_t>(pkt->hdr.byteLen) - off));
                                    MPI_Request rBody = MPI_REQUEST_NULL;
                                    MPI_Isend(pkt->body.data() + off, chunk, MPI_CHAR,
                                              cj.destOwnerRank, kTagPafBody, MPI_COMM_WORLD, &rBody);
                                    pkt->reqs.push_back(rBody);
                                    off += static_cast<size_t>(chunk);
                                }
                                outFlight.push_back(std::move(pkt));
                            }

                            drainIncomingP2P(/*blockForOne=*/false);
                            progressOutgoingP2P();
                        }
                    }
                }

                /* Finish receiving any remaining P2P packets destined for our owned ancestors & wait on our sends */
                while (receivedRemoteCount < expectedRemoteRecvs) {
                    progressOutgoingP2P();
                    drainIncomingP2P(/*blockForOne=*/true);
                }
                for (auto &pkt : outFlight) {
                    if (!pkt->reqs.empty()) {
                        MPI_Waitall(static_cast<int>(pkt->reqs.size()), pkt->reqs.data(), MPI_STATUSES_IGNORE);
                    }
                }
                outFlight.clear();
            }

            /* Harvest finished PairBatchOwners directly on each `ow.ownerRank` (parallel trimIngroups across owners!) */
            struct NextTrimResult {
                size_t      pairIdx = 0;
                int         ownerRank = 0;
                std::string subFaBytes;
            };
            std::vector<NextTrimResult> pendingTrims;

            for (size_t oi = 0; oi < runnablePairs.size(); ++oi) {
                auto &ow = runnablePairs[oi];
                auto &st = ancStates[ow.ancIdx];
                const auto &sp = plan.subproblemsPostOrder[ow.ancIdx];

                std::string combined;
                if (R == ow.ownerRank) {
                    size_t totalLen = 0;
                    for (const auto &pc : ow.dechunkedPieces) totalLen += pc.size();
                    combined.reserve(totalLen);
                    for (auto &pc : ow.dechunkedPieces) { combined += pc; pc.clear(); }
                    ow.dechunkedPieces.clear();
                }

                if (ow.isIngroupPair) {
                    if (R == ow.ownerRank) {
                        st.ingroupPairPafs[ow.slotIdx] = std::move(combined);
                    }
                    st.ingroupPairDone[ow.slotIdx] = true;
                } else {
                    auto &oc = st.ogChains[ow.slotIdx];
                    if (config.trimIngroups) {
                        if (R == ow.ownerRank) {
                            std::string mappedToOrig = combined;
                            for (size_t d = 0; d < ow.ogStage && !mappedToOrig.empty(); ++d) {
                                mappedToOrig = dechunkQueryOnlyMemMpi(mappedToOrig, std::min(16, nodeCores));
                            }
                            oc.stageDechunkedPafs.push_back(std::move(mappedToOrig));
                        }
                        oc.inFlight = false;
                        ++oc.nextOgIdx;

                        if (oc.nextOgIdx < sp.outgroups.size()) {
                            std::string subFaBytes;
                            if (R == ow.ownerRank) {
                                std::string prevQPath = oc.curQueryFasta;
                                bool tempQCreated = false;
                                auto itSub = virtualSubseqBlobs.find(oc.curQueryFasta);
                                if (itSub != virtualSubseqBlobs.end()) {
                                    fs::path tmpQ = rankPrivateDir / ("prev_q_" + std::to_string(oi) + ".fa");
                                    writeBytesToFile(tmpQ.string(), itSub->second.data(), itSub->second.size());
                                    prevQPath = tmpQ.string();
                                    tempQCreated = true;
                                }
                                fs::path trimDir = rankPrivateDir /
                                    ("trim_ig_" + sp.eventName + "_" + oc.ingroupName + "_" + std::to_string(oc.nextOgIdx));
                                fs::create_directories(trimDir);
                                fs::path pafTmp = trimDir / "aln.paf";
                                writeBytesToFile(pafTmp.string(), combined.data(), combined.size());
                                SubprocResult bedRes = runSubprocessMpiSafe({
                                    bins.paffyBin, "to_bed",
                                    "--excludeAligned", "--binary",
                                    "--minSize", std::to_string(config.trimMinSize),
                                    "-i", pafTmp.string(),
                                    "--queryFastaFile", prevQPath,
                                    "--logLevel", "CRITICAL"
                                });
                                fs::path bedTmp = trimDir / "unaligned.bed";
                                writeBytesToFile(bedTmp.string(), bedRes.stdoutBytes.data(), bedRes.stdoutBytes.size());
                                fs::path subFa = trimDir / "subseq.fa";
                                runSubprocessMpiSafe({
                                    bins.faffyBin, "extract",
                                    "-i", bedTmp.string(),
                                    prevQPath,
                                    "--flank", std::to_string(config.trimFlanking),
                                    "--logLevel", "CRITICAL"
                                }, "", {}, nullptr, subFa.string());
                                subFaBytes = slurpFile(subFa.string());
                                fs::remove_all(trimDir);
                                if (tempQCreated) fs::remove(prevQPath);
                            }
                            pendingTrims.push_back(NextTrimResult{oi, ow.ownerRank, std::move(subFaBytes)});
                        }
                    } else {
                        if (R == ow.ownerRank) {
                            oc.stageDechunkedPafs.push_back(std::move(combined));
                        }
                    }
                }
            }

            /* Sync compact trimmed unaligned query sub-FASTAs purely in memory (zero disk files!) */
            for (auto &tr : pendingTrims) {
                const auto &ow = runnablePairs[tr.pairIdx];
                auto &st       = ancStates[ow.ancIdx];
                const auto &sp = plan.subproblemsPostOrder[ow.ancIdx];
                auto &oc       = st.ogChains[ow.slotIdx];

                mpi.bcast_string(tr.ownerRank, tr.subFaBytes);
                /* Evict previous trimmed virtual genome if it was an in-memory subseq */
                if (virtualSubseqBlobs.erase(oc.curQueryFasta) > 0) {
                    chunkCache.erase(oc.curQueryFasta);
                }
                if (tr.subFaBytes.empty()) {
                    oc.exhausted = true;
                } else {
                    std::string vKey = "mem://subseq_" + sp.eventName + "_" + oc.ingroupName + "_" + std::to_string(oc.nextOgIdx);
                    virtualSubseqBlobs[vKey] = std::move(tr.subFaBytes);
                    oc.curQueryFasta = vKey;
                }
            }
            continue;
        }

        /* C. Reconstruct all ready ancestors concurrently across owners (+ cross-rank BAR helpers when < W active!) */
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
            if (allOg) {
                bool allSeqsReady = true;
                for (const auto &ig : sp.ingroups) {
                    if (!readyFasta.count(ig)) { allSeqsReady = false; break; }
                }
                if (allSeqsReady) {
                    for (const auto &og : sp.outgroups) {
                        if (!readyFasta.count(og)) { allSeqsReady = false; break; }
                    }
                }
                if (allSeqsReady) readyAncIdxs.push_back(ai);
            }
        }

        if (readyAncIdxs.empty()) {
            throw std::runtime_error("Internal MPI DAG deadlock: no runnable alignments or ancestors");
        }

        std::vector<size_t> myAncWave;
        std::unordered_set<int> busyOwnerRanks;
        for (size_t ai : readyAncIdxs) {
            busyOwnerRanks.insert(ancStates[ai].ownerRank);
            if (ancStates[ai].ownerRank == R) myAncWave.push_back(ai);
        }

        /* Form cross-rank BAR helper teams when multi-node (or RC_MPI_DIST_BAR=1) and idle ranks exist! */
        const bool enableDistBar = (mpi.num_nodes() > 1 || forceDistBar) &&
                                   (busyOwnerRanks.size() < static_cast<size_t>(W)) &&
                                   (readyAncIdxs.size() == busyOwnerRanks.size());
        std::unordered_map<size_t, std::vector<int>> ancBarTeams;
        int myHelperForOwner = -1;

        if (enableDistBar) {
            for (size_t ai : readyAncIdxs) {
                ancBarTeams[ai].push_back(ancStates[ai].ownerRank);
            }
            size_t rr = 0;
            for (int r = 0; r < W; ++r) {
                if (busyOwnerRanks.count(r)) continue;
                size_t targetAi = readyAncIdxs[rr % readyAncIdxs.size()];
                ancBarTeams[targetAi].push_back(r);
                if (r == R) myHelperForOwner = ancStates[targetAi].ownerRank;
                ++rr;
            }
        }

        int myParticipating = (!myAncWave.empty() || myHelperForOwner >= 0) ? 1 : 0;
        int activeConsRanksOnNode = 0;
        MPI_Allreduce(&myParticipating, &activeConsRanksOnNode, 1, MPI_INT, MPI_SUM, mpi.node_comm());
        const bool pinDedicatedSock = (activeConsRanksOnNode >= 2) && !mySocketCpus.empty();
        setRankAffinity(pinDedicatedSock);
        const std::vector<int> *pinPtr = pinDedicatedSock ? &mySocketCpus : nullptr;
        const int myConsThreads = std::max(1, std::min(maxConsCores, nodeCores / std::max(1, activeConsRanksOnNode)));

        if (myHelperForOwner >= 0) {
            runHelperDistBarLoop(myHelperForOwner, bins, rankPrivateDir, myConsThreads, pinPtr);
        }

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
                    mergedOg = runSubprocessMpiSafe({bins.paffyBin, "invert"}, "", {}, &mergedOg, "", false, true, pinPtr).stdoutBytes;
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
                }, "", {}, nullptr, covBed.string(), false, true, pinPtr);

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
                chainedFinalPaf = runSubprocessMpiSafe(upCmd, "", {}, nullptr, "", false, true, pinPtr).stdoutBytes;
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

            auto itTeam = ancBarTeams.find(ai);
            if (itTeam != ancBarTeams.end() && itTeam->second.size() >= 2) {
                runOwnerConsolidatedWithDistBar(consCmd, ancDir.string(), cfgXml, itTeam->second, pinPtr);
            } else {
                runSubprocessMpiSafe(consCmd, ancDir.string(), {}, nullptr, "", false, true, pinPtr);
            }

            if (!effectiveShardDir.empty()) {
                fs::path nwTmp = ancDir / (sp.eventName + ".nw");
                writeBytesToFile(nwTmp.string(), sp.unscaledHalSubtreeNewick.data(), sp.unscaledHalSubtreeNewick.size());
                chal::ChalAlignment shardAln;
                chal::appendCactusSubtree(shardAln, outC2h.string(), outC2hFa.string(),
                                          nwTmp.string(), sp.outgroups, myConsThreads);
                if (sp.eventName == plan.rootEvent) {
                    shardAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
                    shardAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
                }
                fs::path shardOut = fs::path(effectiveShardDir) / (sp.eventName + ".chal");
                shardAln.save(shardOut.string(), false, myConsThreads, 3);
            }

            if (wantMonolithicHal) {
                st.c2hBytes   = slurpFile(outC2h.string());
                st.c2hFaBytes = slurpFile(outC2hFa.string());
            }
            const bool selfHasConsumers = (remainingConsumers[sp.eventName] > 0);
            std::string refBytes;
            if (selfHasConsumers) {
                refBytes = slurpFile(outRef.string());
            }
            fs::remove_all(ancDir);

            if (selfHasConsumers) {
                fs::path myRefTmp = rankPrivateDir / (sp.eventName + ".ref.tmp");
                writeBytesToFile(myRefTmp.string(), refBytes.data(), refBytes.size());
            }
        }

        /* Publish reconstructed `.ref.fa` (only if downstream consumers exist!) + ref-counted GC! */
        for (size_t ai : readyAncIdxs) {
            const auto &sp = plan.subproblemsPostOrder[ai];
            auto &st = ancStates[ai];
            const bool selfHasConsumers = (remainingConsumers[sp.eventName] > 0);
            std::string refBytes;
            if (selfHasConsumers && R == st.ownerRank) {
                fs::path myRefTmp = rankPrivateDir / (sp.eventName + ".ref.tmp");
                refBytes = slurpFile(myRefTmp.string());
                fs::remove(myRefTmp);
            }
            if (selfHasConsumers) {
                fs::path sharedRef = nodeSharedDir / "refs" / (sp.eventName + ".ref.fa");
                publishEventFastaToNode(sp.eventName, st.ownerRank, std::move(refBytes),
                                        sharedRef, /*needForAlign=*/true, /*needFileOnDisk=*/true);
            } else {
                ++reclaimedSeqEvents;
            }

            /* Evict per-subproblem trimmed subsequence blobs and unmasked ingroup scratch */
            for (auto &oc : st.ogChains) {
                if (!oc.curQueryFasta.empty() && virtualSubseqBlobs.erase(oc.curQueryFasta) > 0) {
                    chunkCache.erase(oc.curQueryFasta);
                }
                oc.curQueryFasta.clear();
                std::vector<std::string>().swap(oc.stageDechunkedPafs);
            }
            for (const auto &[ig, umFa] : st.effectiveIngroupFasta) {
                auto itR = readyFasta.find(ig);
                if (itR == readyFasta.end() || umFa != itR->second) {
                    chunkCache.erase(umFa);
                }
            }
            st.effectiveIngroupFasta.clear();
            std::vector<std::string>().swap(st.ingroupPairPafs);
            if (nodeLocalRank == 0) {
                std::error_code ec;
                fs::remove_all(nodeSharedDir / ("unmask_" + sp.eventName), ec);
            }

            /* Decrement consumer ref-counts in deterministic sorted order across all MPI ranks */
            std::set<std::string> consumedBySp;
            for (const auto &ig : sp.ingroups) consumedBySp.insert(ig);
            for (const auto &og : sp.outgroups) consumedBySp.insert(og);
            for (const auto &ev : consumedBySp) {
                auto itRc = remainingConsumers.find(ev);
                if (itRc != remainingConsumers.end() && itRc->second > 0) {
                    --itRc->second;
                    if (itRc->second == 0) {
                        releaseEventResources(ev);
                    }
                }
            }

            st.consolidatedDone = true;
            ++completedAncestors;
            ++stats.totalAncestorsBuilt;
        }
        mpi.node_barrier();
    }

    /* Release any remaining virtual chunks & target index before final CHAL assembly */
    chunkCache.clear();
    virtualSubseqBlobs.clear();
    if (rankCachedTargetIdx) {
        rc_lastz_target_index_destroy(rankCachedTargetIdx);
        rankCachedTargetIdx = nullptr;
    }
    setRankAffinity(false);
    stats.alignAndConsSeconds = nowSec() - tDag0;
    stats.peakShmWindowBytes  = peakShmWindowBytes;
    stats.reclaimedSeqEvents  = reclaimedSeqEvents;

    /* 4. Finalize Clade-Shard Manifest + Optional Monolithic CHAL0001 Archive! */
    const double tHal0 = nowSec();
    if (!effectiveShardDir.empty() && R == 0) {
        fs::path mfPath = fs::path(effectiveShardDir) / "manifest.json";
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
    if (!effectiveShardDir.empty()) {
        mpi.barrier();
    }

    if (wantMonolithicHal) {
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
    } else if (!effectiveShardDir.empty() && opts.validateHal) {
        /* Distributed O(1)-RAM leaf validation directly against sharded CHAL directory! */
        std::unordered_map<std::string, std::string> myLeafFaPaths;
        for (size_t li = 0; li < orderedLeaves.size(); ++li) {
            if (static_cast<int>(li % static_cast<size_t>(W)) == R) {
                const auto &lf = orderedLeaves[li];
                myLeafFaPaths[lf.eventName] = readyFasta.at(lf.eventName);
            }
        }
        if (!myLeafFaPaths.empty()) {
            const int perRankValThreads = std::max(1, nodeCores / std::max(1, nodeLocalSize));
            validateChalGenomesRank0(effectiveShardDir, myLeafFaPaths, perRankValThreads);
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
