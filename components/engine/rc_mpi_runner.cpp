#include "rc_mpi_runner.h"

#include "rc_b10k_coord.h"
#include "rc_zygote.h"
#include "../../include/rc_core/rc_lastz_api.h"
#include "../../include/rc_core/rc_paffy_api.h"
#include "../chal/chal_format.h"
#include "../../deps/zstd/zstd.h"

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
#include <list>
#include <map>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <memory>
#include <mutex>
#include <omp.h>
#include <sched.h>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <sys/types.h>
#include <thread>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace rc_engine {

namespace fs = std::filesystem;

namespace {

constexpr size_t kMaxMpiChunkBytes   = 256ULL << 20; /* 256 MiB chunking for 32-bit MPI count safety */
constexpr int    kTagCtrlToCoord     = 600;
constexpr int    kTagCtrlToWorker    = 601;
constexpr int    kTagBarBlobHdr      = 610;
constexpr int    kTagBarBlobBody     = 611;

static double nowSec() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static inline void rcReleaseHeapToOs() noexcept {
#if defined(__GLIBC__)
    (void)::malloc_trim(0);
#endif
}

struct ScopedDirCleanup {
    fs::path dir;
    bool     active = false;
    ScopedDirCleanup() = default;
    ScopedDirCleanup(fs::path p, bool en) : dir(std::move(p)), active(en) {}
    ~ScopedDirCleanup() {
        if (active && !dir.empty()) {
            std::error_code ec;
            fs::remove_all(dir, ec);
        }
    }
    ScopedDirCleanup(const ScopedDirCleanup &) = delete;
    ScopedDirCleanup &operator=(const ScopedDirCleanup &) = delete;
};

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

static std::string slurpFile(const std::string &path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) throw std::runtime_error("Cannot open file for reading: " + path);
    ifs.seekg(0, std::ios::end);
    std::streamoff szOff = ifs.tellg();
    if (szOff < 0) throw std::runtime_error("Failed seeking file: " + path);
    size_t sz = static_cast<size_t>(szOff);
    ifs.seekg(0, std::ios::beg);
    std::string out(sz, '\0');
    if (sz > 0) {
        ifs.read(&out[0], static_cast<std::streamsize>(sz));
        if (!ifs) throw std::runtime_error("Short read on file: " + path);
    }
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

static std::atomic<uint64_t> g_tmpFileSeq{1};

/* Atomic publish onto shared Lustre/GPFS/ext4/tmpfs filesystem (`tmp -> rename`). */
static void writeFileAtomic(const fs::path &dstPath, const char *data, size_t len, int rank) {
    std::error_code ec;
    if (dstPath.has_parent_path()) fs::create_directories(dstPath.parent_path(), ec);
    uint64_t seq = g_tmpFileSeq.fetch_add(1, std::memory_order_relaxed);
    fs::path tmpPath = dstPath;
    tmpPath += ".tmp.r" + std::to_string(rank) + "." + std::to_string(seq);
    writeBytesToFile(tmpPath.string(), data, len);
    fs::rename(tmpPath, dstPath);
}

/* Move or atomically copy a file into `dstPath` (O(1) rename when on same mount). */
static void publishFileAtomic(const fs::path &srcPath, const fs::path &dstPath, int rank) {
    std::error_code ec;
    if (dstPath.has_parent_path()) fs::create_directories(dstPath.parent_path(), ec);
    uint64_t seq = g_tmpFileSeq.fetch_add(1, std::memory_order_relaxed);
    fs::path tmpPath = dstPath;
    tmpPath += ".tmp.r" + std::to_string(rank) + "." + std::to_string(seq);
    fs::rename(srcPath, tmpPath, ec);
    if (ec) {
        /* Cross-device fallback (e.g. /dev/shm -> Lustre): stream copy then atomic rename */
        std::ifstream ifs(srcPath, std::ios::binary);
        if (!ifs) throw std::runtime_error("publishFileAtomic cannot open src: " + srcPath.string());
        std::ofstream ofs(tmpPath, std::ios::binary | std::ios::trunc);
        if (!ofs) throw std::runtime_error("publishFileAtomic cannot open tmp: " + tmpPath.string());
        std::vector<char> buf(8u << 20);
        while (ifs) {
            ifs.read(buf.data(), static_cast<std::streamsize>(buf.size()));
            std::streamsize g = ifs.gcount();
            if (g > 0) ofs.write(buf.data(), g);
        }
        ofs.flush();
        if (!ofs) throw std::runtime_error("publishFileAtomic short write to " + tmpPath.string());
        ofs.close();
        fs::remove(srcPath, ec);
    }
    fs::rename(tmpPath, dstPath);
}

static std::string compressZstd(const char *data, size_t len, int level = 1) {
    if (len == 0) return {};
    size_t bound = ZSTD_compressBound(len);
    std::string out(bound, '\0');
    size_t csz = ZSTD_compress(&out[0], bound, data, len, level);
    if (ZSTD_isError(csz)) {
        throw std::runtime_error(std::string("ZSTD_compress failed: ") + ZSTD_getErrorName(csz));
    }
    out.resize(csz);
    return out;
}

static std::string decompressZstd(const char *data, size_t len) {
    if (len == 0) return {};
    unsigned long long origSz = ZSTD_getFrameContentSize(data, len);
    if (origSz == ZSTD_CONTENTSIZE_ERROR || origSz == ZSTD_CONTENTSIZE_UNKNOWN) {
        throw std::runtime_error("Invalid ZSTD frame header in PAF shard");
    }
    std::string out(static_cast<size_t>(origSz), '\0');
    if (origSz > 0) {
        size_t dsz = ZSTD_decompress(&out[0], static_cast<size_t>(origSz), data, len);
        if (ZSTD_isError(dsz) || dsz != static_cast<size_t>(origSz)) {
            throw std::runtime_error(std::string("ZSTD_decompress failed: ") + ZSTD_getErrorName(dsz));
        }
    }
    return out;
}

static void writeZstdFileAtomic(const fs::path &dstPath, const std::string &raw, int rank) {
    std::string z = compressZstd(raw.data(), raw.size(), 1);
    writeFileAtomic(dstPath, z.data(), z.size(), rank);
}

static std::string readZstdFile(const fs::path &srcPath) {
    std::string z = slurpFile(srcPath.string());
    if (z.empty()) return {};
    return decompressZstd(z.data(), z.size());
}

static uint64_t queryMemTotalGiB() {
    if (const char *ov = std::getenv("RC_MPI_NODE_MEM_GIB"); ov && ov[0] != '\0') {
        long long v = std::atoll(ov);
        if (v > 0) return static_cast<uint64_t>(v);
    }
    std::ifstream ifs("/proc/meminfo");
    std::string key, unit;
    uint64_t valKb = 0;
    while (ifs >> key >> valKb) {
        std::getline(ifs, unit);
        if (key == "MemTotal:") {
            return std::max<uint64_t>(1ULL, (valKb + (1ULL << 19)) >> 20);
        }
    }
    return 64ULL;
}

struct BarZstdWireHdr {
    uint32_t magic    = 0x5243425Au; /* "RCBZ" */
    uint32_t flags    = 0u;          /* bit 0: 1 = ZSTD compressed, 0 = raw */
    uint64_t rawBytes = 0ULL;
};

static std::vector<uint8_t> compressBarBlobZstd(const uint8_t *raw, size_t rawLen) {
    BarZstdWireHdr hdr{};
    hdr.magic    = 0x5243425Au;
    hdr.flags    = 0u;
    hdr.rawBytes = static_cast<uint64_t>(rawLen);
    if (rawLen >= 1024u) {
        const size_t bound = ZSTD_compressBound(rawLen);
        std::vector<uint8_t> out(sizeof(hdr) + bound);
        const size_t csz = ZSTD_compress(out.data() + sizeof(hdr), bound, raw, rawLen, 1);
        if (!ZSTD_isError(csz) && csz < rawLen) {
            hdr.flags = 1u;
            std::memcpy(out.data(), &hdr, sizeof(hdr));
            out.resize(sizeof(hdr) + csz);
            return out;
        }
    }
    std::vector<uint8_t> out(sizeof(hdr) + rawLen);
    std::memcpy(out.data(), &hdr, sizeof(hdr));
    if (rawLen > 0) std::memcpy(out.data() + sizeof(hdr), raw, rawLen);
    return out;
}

static std::vector<uint8_t> decompressBarBlobZstd(const std::vector<uint8_t> &wire) {
    if (wire.size() < sizeof(BarZstdWireHdr)) return wire;
    BarZstdWireHdr hdr{};
    std::memcpy(&hdr, wire.data(), sizeof(hdr));
    if (hdr.magic != 0x5243425Au) return wire; /* Backward-compatible raw fallback */
    const size_t payloadLen = wire.size() - sizeof(hdr);
    const size_t rawLen     = static_cast<size_t>(hdr.rawBytes);
    if ((hdr.flags & 1u) == 0u) {
        if (payloadLen != rawLen) {
            throw std::runtime_error("Corrupt raw Dist-BAR envelope length");
        }
        return std::vector<uint8_t>(wire.begin() + sizeof(hdr), wire.end());
    }
    std::vector<uint8_t> raw(rawLen);
    if (rawLen > 0) {
        const size_t dsz = ZSTD_decompress(raw.data(), rawLen, wire.data() + sizeof(hdr), payloadLen);
        if (ZSTD_isError(dsz) || dsz != rawLen) {
            throw std::runtime_error(std::string("Dist-BAR ZSTD_decompress failed: ") + ZSTD_getErrorName(dsz));
        }
    }
    return raw;
}

static void tryApplyLustreStripeZygote(const fs::path &dir, int stripeCount, const std::string &stripeSize) {
    if (!ZygoteClient::isActive()) return;
    static const char *kLfsPaths[] = {"/usr/bin/lfs", "/bin/lfs", "/usr/local/bin/lfs"};
    std::string lfsBin;
    for (const char *p : kLfsPaths) {
        if (::access(p, X_OK) == 0) { lfsBin = p; break; }
    }
    if (lfsBin.empty()) return;
    try {
        ZygoteSubprocRequest req;
        req.args = {lfsBin, "setstripe", "-c", std::to_string(stripeCount)};
        if (!stripeSize.empty()) {
            req.args.push_back("-S");
            req.args.push_back(stripeSize);
        }
        req.args.push_back(dir.string());
        req.checkZero = false;
        (void)ZygoteClient::runSubprocess(req);
    } catch (...) {
        /* Non-Lustre filesystem or restricted OSTs: silently ignore */
    }
}

static uint64_t queryMemAvailableBytes() {
    std::ifstream ifs("/proc/meminfo");
    std::string key, unit;
    uint64_t valKb = 0, freeKb = 0;
    while (ifs >> key >> valKb) {
        std::getline(ifs, unit);
        if (key == "MemAvailable:") return valKb * 1024ULL;
        if (key == "MemFree:") freeKb = valKb;
    }
    return (freeKb > 0) ? (freeKb * 1024ULL) : (64ULL << 30);
}

static bool isKernelShmemThpEnabled() {
    std::ifstream ifs("/sys/kernel/mm/transparent_hugepage/shmem_enabled");
    std::string line;
    if (!std::getline(ifs, line)) return false;
    if (line.find("[never]") != std::string::npos || line.find("[deny]") != std::string::npos) return false;
    return (line.find("[always]") != std::string::npos ||
            line.find("[within_size]") != std::string::npos ||
            line.find("[advise]") != std::string::npos ||
            line.find("[force]") != std::string::npos);
}

/* Compute exact Cactus chunk count of a FASTA file without allocating sequence chunk buffers. */
static uint32_t countFastaChunksFile(const std::string &fastaPath, int64_t chunkSize, int64_t overlapSize) {
    std::ifstream ifs(fastaPath, std::ios::binary);
    if (!ifs) throw std::runtime_error("Cannot open FASTA for chunk count: " + fastaPath);

    uint32_t nChunks = 0;
    bool chunkOpen = false;
    int64_t chunkRemaining = 0;
    auto emitLen = [&](int64_t seqLen) {
        for (int64_t i = 0; i < seqLen; i += chunkSize) {
            if (!chunkOpen) {
                chunkRemaining = chunkSize;
                chunkOpen = true;
            }
            const int64_t j = std::min<int64_t>(i + chunkSize + overlapSize, seqLen);
            chunkRemaining -= (j - i);
            if (chunkRemaining <= 0) {
                ++nChunks;
                chunkOpen = false;
            }
        }
    };

    std::vector<char> rbuf(1u << 20);
    enum { kBefore, kHeader, kSeq } st = kBefore;
    int64_t curLen = 0;
    while (ifs) {
        ifs.read(rbuf.data(), static_cast<std::streamsize>(rbuf.size()));
        std::streamsize n = ifs.gcount();
        for (std::streamsize i = 0; i < n; ++i) {
            char c = rbuf[static_cast<size_t>(i)];
            if (st == kBefore) {
                if (c == '>') { st = kHeader; curLen = 0; }
            } else if (st == kHeader) {
                if (c == '\n') st = kSeq;
            } else {
                if (c == '>') {
                    emitLen(curLen);
                    curLen = 0;
                    st = kHeader;
                } else if (c != '\n' && c != '\r' && c != ' ' && c != '\t') {
                    ++curLen;
                }
            }
        }
    }
    if (st != kBefore) emitLen(curLen);
    if (chunkOpen) ++nChunks;
    return std::max<uint32_t>(1u, nChunks);
}

static uint32_t countFastaChunksBuf(const char *buf, size_t len, int64_t chunkSize, int64_t overlapSize) {
    uint32_t nChunks = 0;
    bool chunkOpen = false;
    int64_t chunkRemaining = 0;
    auto emitLen = [&](int64_t seqLen) {
        for (int64_t i = 0; i < seqLen; i += chunkSize) {
            if (!chunkOpen) {
                chunkRemaining = chunkSize;
                chunkOpen = true;
            }
            const int64_t j = std::min<int64_t>(i + chunkSize + overlapSize, seqLen);
            chunkRemaining -= (j - i);
            if (chunkRemaining <= 0) {
                ++nChunks;
                chunkOpen = false;
            }
        }
    };
    enum { kBefore, kHeader, kSeq } st = kBefore;
    int64_t curLen = 0;
    for (size_t i = 0; i < len; ++i) {
        char c = buf[i];
        if (st == kBefore) {
            if (c == '>') { st = kHeader; curLen = 0; }
        } else if (st == kHeader) {
            if (c == '\n') st = kSeq;
        } else {
            if (c == '>') {
                emitLen(curLen);
                curLen = 0;
                st = kHeader;
            } else if (c != '\n' && c != '\r' && c != ' ' && c != '\t') {
                ++curLen;
            }
        }
    }
    if (st != kBefore) emitLen(curLen);
    if (chunkOpen) ++nChunks;
    return std::max<uint32_t>(1u, nChunks);
}

/* Exact physical core + SMT sibling + NUMA socket discovery (strict per-NUMA sub-worker isolation!) */
struct MpiRankCpuTopology {
    std::vector<int> physCpus;         /* 1 logical CPU per assigned physical core */
    std::vector<int> hwSmtCpus;        /* All hardware logical CPUs (physical + SMT siblings) of assigned cores */
    std::vector<int> smtCpus;          /* Active LASTZ CPUs (= physCpus by default; = hwSmtCpus if SMT opted in) */
    int              numPhys       = 1;
    int              numSmt        = 1;
    int              nodePhysCores = 1; /* Physical cores available on this node (capped by --maxCores) */
    int              brokerCpu     = -1; /* Phase 1.1: Dedicated physical core for Rank 0 MpiCommBroker (-1 = shared) */
    /* Disjoint sub-worker groups strictly within NUMA boundaries (zero cross-UPI TargetIndex lookups!) */
    std::vector<std::vector<int>> subSmtCpus;        /* Active CPUs for sub-worker s */
    std::vector<int>              subNumaGroup;      /* Dense NUMA group index [0..numaGroupSmtCpus.size()-1] */
    std::vector<std::vector<int>> numaGroupSmtCpus;  /* Full active CPUs of each NUMA group */
    std::vector<std::vector<int>> numaGroupPhysCpus; /* Physical CPUs of each owned NUMA domain (for NUMA-local CAF!) */

    bool hasMultiNumaCaf() const noexcept {
        if (const char *e = std::getenv("RC_MPI_CAF_NUMA_LOCAL"); e && e[0] != '\0') {
            if (std::strcmp(e, "force") == 0) return physCpus.size() >= 2u;
            if (std::atoi(e) == 0) return false;
        }
        return numaGroupPhysCpus.size() >= 2u && numaGroupPhysCpus[0].size() >= 4u;
    }

    std::vector<int> cafPinCpus() const {
        if (numaGroupPhysCpus.size() >= 2u && numaGroupPhysCpus[0].size() >= 4u) {
            return numaGroupPhysCpus[0];
        }
        if (const char *e = std::getenv("RC_MPI_CAF_NUMA_LOCAL");
            e && std::strcmp(e, "force") == 0 && physCpus.size() >= 2u) {
            return std::vector<int>(physCpus.begin(),
                                    physCpus.begin() + static_cast<ptrdiff_t>(physCpus.size() / 2u));
        }
        return physCpus;
    }
};

static bool isSmtOptInMpi(const char *specificEnv) {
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

static std::vector<int> parseCpuListString(const std::string &s) {
    std::vector<int> out;
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && (s[i] == ',' || s[i] == ' ' || s[i] == '\n' || s[i] == '\r')) ++i;
        if (i >= s.size()) break;
        size_t j = i;
        while (j < s.size() && s[j] != ',' && s[j] != '\n' && s[j] != '\r') ++j;
        std::string tok = s.substr(i, j - i);
        size_t dash = tok.find('-');
        if (dash == std::string::npos) {
            out.push_back(std::stoi(tok));
        } else {
            int lo = std::stoi(tok.substr(0, dash));
            int hi = std::stoi(tok.substr(dash + 1));
            for (int c = lo; c <= hi; ++c) out.push_back(c);
        }
        i = j;
    }
    return out;
}

static MpiRankCpuTopology discoverRankTopology(int nodeLocalRank, int nodeLocalSize, int nodeCoresArg,
                                               bool reserveBrokerCore = false) {
    MpiRankCpuTopology topo;
    cpu_set_t mask;
    CPU_ZERO(&mask);
    if (::sched_getaffinity(0, sizeof(mask), &mask) != 0) {
        int hw = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
        int cap = (nodeCoresArg > 0) ? std::min(nodeCoresArg, hw) : hw;
        int mine = std::max(1, cap / std::max(1, nodeLocalSize));
        topo.numPhys       = mine;
        topo.numSmt        = mine;
        topo.nodePhysCores = cap;
        return topo;
    }

    std::vector<int> allowed;
    for (int c = 0; c < CPU_SETSIZE; ++c) {
        if (CPU_ISSET(c, &mask)) allowed.push_back(c);
    }
    if (allowed.empty()) {
        topo.numPhys = topo.numSmt = topo.nodePhysCores = 1;
        return topo;
    }
    std::unordered_set<int> allowedSet(allowed.begin(), allowed.end());

    /* Group logical CPUs into physical cores (canonical lowest sibling ID) per NUMA node */
    struct NumaGroup {
        int nodeId = 0;
        std::vector<std::pair<int, std::vector<int>>> cores; /* (canonCpu, allAllowedSiblings) */
    };
    std::map<int, std::map<int, std::vector<int>>> numaCoreMap;

    for (int c : allowed) {
        int nid = 0;
        for (int n = 0; n < 64; ++n) {
            std::error_code ec;
            if (fs::exists("/sys/devices/system/node/node" + std::to_string(n) + "/cpu" + std::to_string(c), ec)) {
                nid = n;
                break;
            }
        }
        int canon = c;
        std::ifstream ifs("/sys/devices/system/cpu/cpu" + std::to_string(c) + "/topology/thread_siblings_list");
        std::string sibStr;
        if (ifs && std::getline(ifs, sibStr)) {
            auto sibs = parseCpuListString(sibStr);
            for (int sc : sibs) {
                if (allowedSet.count(sc)) canon = std::min(canon, sc);
            }
        }
        numaCoreMap[nid][canon].push_back(c);
    }

    std::vector<NumaGroup> numaGroups;
    size_t totalNodePhys = 0;
    for (auto &nk : numaCoreMap) {
        NumaGroup ng;
        ng.nodeId = nk.first;
        for (auto &ck : nk.second) {
            std::sort(ck.second.begin(), ck.second.end());
            ng.cores.emplace_back(ck.first, std::move(ck.second));
            ++totalNodePhys;
        }
        numaGroups.push_back(std::move(ng));
    }

    const int effNodePhysCap = (nodeCoresArg > 0)
                                   ? std::min<int>(nodeCoresArg, static_cast<int>(totalNodePhys))
                                   : static_cast<int>(totalNodePhys);

    /* Assign physical cores to this rank cleanly along NUMA boundaries, preserving each core's NUMA node! */
    struct AssignedCore {
        int              numaId = 0;
        std::vector<int> siblings;
    };
    std::vector<AssignedCore> myCores;
    if (nodeLocalSize <= 1) {
        /* Single rank owns the whole node (e.g. nc-e 2x24C, p3 2x36C, or 192C/256C Zen 4/5) */
        int rem = effNodePhysCap;
        for (const auto &ng : numaGroups) {
            for (const auto &pr : ng.cores) {
                if (rem-- <= 0) break;
                myCores.push_back(AssignedCore{ng.nodeId, pr.second});
            }
            if (rem <= 0) break;
        }
    } else if (numaGroups.size() >= static_cast<size_t>(nodeLocalSize)) {
        /* 1+ dedicated NUMA sockets per rank (e.g., p3 np=2 -> Rank 0 = NUMA 0 [36C], Rank 1 = NUMA 1 [36C]) */
        const size_t nNuma = numaGroups.size();
        const size_t b = (nNuma * static_cast<size_t>(nodeLocalRank)) / static_cast<size_t>(nodeLocalSize);
        const size_t e = (nNuma * static_cast<size_t>(nodeLocalRank + 1)) / static_cast<size_t>(nodeLocalSize);
        const int perRankCap = std::max(1, (effNodePhysCap / nodeLocalSize) +
                                               (nodeLocalRank < (effNodePhysCap % nodeLocalSize) ? 1 : 0));
        int rem = perRankCap;
        for (size_t ni = b; ni < e && rem > 0; ++ni) {
            for (const auto &pr : numaGroups[ni].cores) {
                if (rem-- <= 0) break;
                myCores.push_back(AssignedCore{numaGroups[ni].nodeId, pr.second});
            }
        }
    } else {
        /* More ranks than NUMA nodes on this machine (e.g., np=4 on 1-2 socket box): slice physical cores evenly */
        std::vector<AssignedCore> flat;
        flat.reserve(static_cast<size_t>(effNodePhysCap));
        for (const auto &ng : numaGroups) {
            for (const auto &pr : ng.cores) {
                if (static_cast<int>(flat.size()) >= effNodePhysCap) break;
                flat.push_back(AssignedCore{ng.nodeId, pr.second});
            }
        }
        const size_t b = (flat.size() * static_cast<size_t>(nodeLocalRank)) / static_cast<size_t>(nodeLocalSize);
        const size_t e = (flat.size() * static_cast<size_t>(nodeLocalRank + 1)) / static_cast<size_t>(nodeLocalSize);
        for (size_t i = b; i < e; ++i) myCores.push_back(flat[i]);
        if (myCores.empty() && !flat.empty()) myCores.push_back(flat[static_cast<size_t>(nodeLocalRank) % flat.size()]);
    }

    if (reserveBrokerCore && myCores.size() >= 2u) {
        topo.brokerCpu = myCores.front().siblings[0];
        myCores.erase(myCores.begin());
    }

    const bool useSmt = isSmtOptInMpi("RC_LASTZ_SMT");

    std::map<int, std::vector<AssignedCore>> byNuma;
    for (const auto &ac : myCores) {
        topo.physCpus.push_back(ac.siblings[0]);
        for (int lc : ac.siblings) topo.hwSmtCpus.push_back(lc);
        if (useSmt) {
            for (int lc : ac.siblings) topo.smtCpus.push_back(lc);
        } else {
            topo.smtCpus.push_back(ac.siblings[0]);
        }
        byNuma[ac.numaId].push_back(ac);
    }
    topo.numPhys       = std::max<int>(1, static_cast<int>(topo.physCpus.size()));
    topo.numSmt        = std::max<int>(1, static_cast<int>(topo.smtCpus.size()));
    topo.nodePhysCores = std::max<int>(1, effNodePhysCap);

    /*
     * Decide internal LASTZ companion sub-worker layout STRICTLY WITHIN NUMA BOUNDARIES (Phase 0.1):
     *  - nc-e 1 rank/node (2 NUMA x 24C): 2 NUMA-local companions (1 per Socket, ZERO cross-UPI TargetIndex!)
     *  - p3 2 ranks/node (1 NUMA x 36C): 2 half-socket companions sharing local NUMA 0 TargetIndex!
     *  - p3 1 rank/node (2 NUMA x 36C): 4 companions (2 per Socket, each Socket shares its own local TargetIndex!)
     *  - 192C/256C EPYC multi-NPS node: 1..2 companions per NUMA domain (up to 8 total), never crossing NUMA!
     *  - B10K 1000..10000 ranks (< 24C, 1 NUMA): 1 in-process slot (zero extra PIDs!)
     */
    const char *subEnv = std::getenv("RC_MPI_SUB_WORKERS");
    const bool hasSubOverride = (subEnv && subEnv[0] != '\0');
    const int  reqSubOverride = hasSubOverride ? std::clamp(std::atoi(subEnv), 1, 8) : 0;

    std::vector<std::vector<AssignedCore>> numaLists;
    numaLists.reserve(byNuma.size());
    for (auto &kv : byNuma) {
        if (!kv.second.empty()) numaLists.push_back(std::move(kv.second));
    }
    const size_t nNumaOwn = numaLists.size();
    topo.numaGroupPhysCpus.reserve(nNumaOwn);
    for (size_t g = 0; g < nNumaOwn; ++g) {
        std::vector<int> gPhys;
        gPhys.reserve(numaLists[g].size());
        for (const auto &ac : numaLists[g]) {
            gPhys.push_back(ac.siblings[0]);
        }
        if (!gPhys.empty()) topo.numaGroupPhysCpus.push_back(std::move(gPhys));
    }

    std::vector<int> perNumaSplits(nNumaOwn, 1);
    bool enableCompanions = false;
    if (hasSubOverride) {
        if (reqSubOverride >= 2 && topo.numPhys >= 4) {
            enableCompanions = true;
            if (nNumaOwn == 1u) {
                perNumaSplits[0] = std::min(reqSubOverride, std::max(1, topo.numPhys / 2));
            } else {
                int total = static_cast<int>(nNumaOwn);
                /* Start with 1 per NUMA (or cap to reqSubOverride if fewer) and split largest NUMAs up to reqSubOverride */
                while (total < reqSubOverride) {
                    size_t bestIdx = 0;
                    double bestScore = 0.0;
                    for (size_t g = 0; g < nNumaOwn; ++g) {
                        const int cPerSub = static_cast<int>(numaLists[g].size()) / (perNumaSplits[g] + 1);
                        if (cPerSub >= 2 && static_cast<double>(numaLists[g].size()) / perNumaSplits[g] > bestScore) {
                            bestScore = static_cast<double>(numaLists[g].size()) / perNumaSplits[g];
                            bestIdx = g;
                        }
                    }
                    if (bestScore <= 0.0) break;
                    ++perNumaSplits[bestIdx];
                    ++total;
                }
            }
        }
    } else if (nNumaOwn >= 2u && topo.numPhys >= 4) {
        enableCompanions = true;
        int total = 0;
        for (size_t g = 0; g < nNumaOwn; ++g) {
            const int nc = static_cast<int>(numaLists[g].size());
            int sp = (nc >= 36) ? std::clamp(nc / 18, 2, 4) : 1;
            perNumaSplits[g] = sp;
            total += sp;
        }
        /* Clamp total companions to <= 8 while keeping >= 1 per NUMA domain */
        while (total > 8) {
            size_t shrinkIdx = nNumaOwn;
            int maxSp = 1;
            for (size_t g = 0; g < nNumaOwn; ++g) {
                if (perNumaSplits[g] > maxSp) {
                    maxSp = perNumaSplits[g];
                    shrinkIdx = g;
                }
            }
            if (shrinkIdx >= nNumaOwn) break;
            --perNumaSplits[shrinkIdx];
            --total;
        }
    } else if (nNumaOwn == 1u && topo.numPhys >= 24) {
        enableCompanions = true;
        perNumaSplits[0] = (topo.numPhys >= 64) ? std::clamp(topo.numPhys / 32, 2, 8) : 2;
        if (perNumaSplits[0] > topo.numPhys / 2) perNumaSplits[0] = 1;
        if (perNumaSplits[0] < 2) enableCompanions = false;
    }

    if (enableCompanions) {
        for (size_t g = 0; g < nNumaOwn; ++g) {
            const auto &ncores = numaLists[g];
            std::vector<int> fullG;
            fullG.reserve(useSmt ? ncores.size() * 2u : ncores.size());
            for (const auto &ac : ncores) {
                if (useSmt) {
                    for (int lc : ac.siblings) fullG.push_back(lc);
                } else {
                    fullG.push_back(ac.siblings[0]);
                }
            }
            const int grpIdx = static_cast<int>(topo.numaGroupSmtCpus.size());
            topo.numaGroupSmtCpus.push_back(std::move(fullG));

            const int sp = std::max(1, perNumaSplits[g]);
            for (int s = 0; s < sp; ++s) {
                const size_t b = (ncores.size() * static_cast<size_t>(s)) / static_cast<size_t>(sp);
                const size_t e = (ncores.size() * static_cast<size_t>(s + 1)) / static_cast<size_t>(sp);
                if (e <= b) continue;
                std::vector<int> subC;
                subC.reserve(useSmt ? (e - b) * 2u : (e - b));
                for (size_t i = b; i < e; ++i) {
                    if (useSmt) {
                        for (int lc : ncores[i].siblings) subC.push_back(lc);
                    } else {
                        subC.push_back(ncores[i].siblings[0]);
                    }
                }
                topo.subSmtCpus.push_back(std::move(subC));
                topo.subNumaGroup.push_back(grpIdx);
            }
        }
        if (topo.subSmtCpus.size() < 2u) {
            topo.subSmtCpus.clear();
            topo.subNumaGroup.clear();
            topo.numaGroupSmtCpus.clear();
        }
    }
    return topo;
}

static void pinCurrentThreadCpus(const std::vector<int> &cpus) {
    if (cpus.empty()) return;
    cpu_set_t cs;
    CPU_ZERO(&cs);
    for (int c : cpus) {
        if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
    }
    (void)::pthread_setaffinity_np(::pthread_self(), sizeof(cs), &cs);
}

/* Virtual chunked genome loaded on-demand into per-rank bounded LRU cache. */
struct MpiVirtualGenome {
    std::string                  fastaPath;
    std::vector<std::string>     chunkFastas;
    std::vector<RcPaffySeqMap *> seqMaps;
    std::mutex                   seqMapMtx;
    size_t                       approxBytes = 0;

    ~MpiVirtualGenome() {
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
                    g->approxBytes += curChunk.size();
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
                if (c == '>') { state = kInHeader; curHdr.clear(); curSeq.clear(); }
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
            g->approxBytes += curChunk.size();
            g->chunkFastas.push_back(std::move(curChunk));
            curChunk.clear();
        }
        g->seqMaps.assign(g->chunkFastas.size(), nullptr);
        return g;
    }

    const RcPaffySeqMap *getOrBuildSeqMap(size_t chunkIdx) {
        std::lock_guard<std::mutex> lk(seqMapMtx);
        if (seqMaps.size() <= chunkIdx) seqMaps.resize(chunkIdx + 1, nullptr);
        if (!seqMaps[chunkIdx]) {
            const std::string &cb = chunkFastas[chunkIdx];
            seqMaps[chunkIdx] = rc_paffy_seqmap_from_mem(cb.data(), cb.size());
        }
        return seqMaps[chunkIdx];
    }
};

/* Bounded O(1)-RAM per-rank LRU genome cache (prevents B10K 10,000-genome memory explosion!). */
class BoundedGenomeCache {
public:
    BoundedGenomeCache(int64_t chunkSize, int64_t overlapSize, size_t maxBytes)
        : chunkSize_(chunkSize), overlapSize_(overlapSize), maxBytes_(maxBytes) {}

    std::shared_ptr<MpiVirtualGenome> getFromFile(const std::string &path) {
        {
            std::lock_guard<std::mutex> lk(mtx_);
            auto it = map_.find(path);
            if (it != map_.end()) {
                lru_.splice(lru_.begin(), lru_, it->second.lruIt);
                return it->second.genome;
            }
        }
        std::string raw = slurpFile(path);
        auto g = MpiVirtualGenome::buildFromBuffer(path, raw.data(), raw.size(), chunkSize_, overlapSize_);
        raw.clear();
        raw.shrink_to_fit();

        std::lock_guard<std::mutex> lk(mtx_);
        auto it = map_.find(path);
        if (it != map_.end()) {
            lru_.splice(lru_.begin(), lru_, it->second.lruIt);
            return it->second.genome;
        }
        lru_.push_front(path);
        map_[path] = Entry{g, lru_.begin()};
        curBytes_ += g->approxBytes;
        evictLocked();
        return g;
    }

    size_t evictPath(const std::string &path) {
        std::lock_guard<std::mutex> lk(mtx_);
        auto it = map_.find(path);
        if (it != map_.end() && it->second.genome.use_count() == 1) {
            const size_t freed = it->second.genome->approxBytes;
            curBytes_ = (curBytes_ >= freed) ? (curBytes_ - freed) : 0u;
            lru_.erase(it->second.lruIt);
            map_.erase(it);
            return freed;
        }
        return 0u;
    }

    void clear() {
        std::lock_guard<std::mutex> lk(mtx_);
        map_.clear();
        lru_.clear();
        curBytes_ = 0;
    }

private:
    struct Entry {
        std::shared_ptr<MpiVirtualGenome> genome;
        std::list<std::string>::iterator  lruIt;
    };

    void evictLocked() {
        auto it = lru_.rbegin();
        while (curBytes_ > maxBytes_ && it != lru_.rend()) {
            auto mit = map_.find(*it);
            if (mit != map_.end() && mit->second.genome.use_count() == 1) {
                curBytes_ = (curBytes_ >= mit->second.genome->approxBytes)
                                ? (curBytes_ - mit->second.genome->approxBytes)
                                : 0u;
                auto fwd = std::next(it).base();
                lru_.erase(fwd);
                map_.erase(mit);
                it = lru_.rbegin();
            } else {
                ++it;
            }
        }
    }

    int64_t                               chunkSize_;
    int64_t                               overlapSize_;
    size_t                                maxBytes_;
    size_t                                curBytes_ = 0;
    std::mutex                            mtx_;
    std::list<std::string>                lru_;
    std::unordered_map<std::string, Entry> map_;
};

/*
 * Per-Rank Local LASTZ Alignment Engine (Phase 0.1 NUMA-isolated TargetIndex):
 * - On multi-core / multi-NUMA ranks (e.g., nc-e 2x24C, p3 36C/72C, or 192C/256C Zen 4/5):
 *   Uses Pre-MPI Zygote persistent companions grouped strictly by NUMA domain:
 *     * Each NUMA domain builds its OWN local TargetIndex concurrently (ZERO cross-UPI lookups!).
 *     * Within a NUMA domain with >= 2 half-socket companions, only the NUMA leader publishes into
 *       a NUMA-local unlinked /dev/shm TargetIndex and same-NUMA siblings attach in 0.000s.
 *     * Within a NUMA domain with 1 companion (e.g., nc-e 2x24C), it builds directly into private
 *       local 2 MiB THP DRAM (zero /dev/shm TargetIndex footprint, zero cross-UPI traffic!).
 * - On smaller ranks (< 24 physical cores, 1 NUMA, e.g., B10K 1,000-10,000 ranks):
 *   Runs `librc_lastz` directly in-process with zero companion PID overhead!
 */
class RankAlignEngine {
public:
    RankAlignEngine(const MpiRankCpuTopology &topo, int alignMode, bool disableCompanions = false)
        : topo_(topo), alignMode_(alignMode) {
        rc_bpaf_block_init(&inProcBpaf_);
        const size_t nSub    = topo_.subSmtCpus.size();
        const size_t nGroups = topo_.numaGroupSmtCpus.size();
        const bool wantCompanions = (!disableCompanions && nSub >= 2u && nGroups >= 1u &&
                                     topo_.subNumaGroup.size() == nSub && ZygoteClient::isActive());
        if (wantCompanions) {
            constexpr size_t kIoCap  = 64ULL << 20;   /* 64 MiB per companion IO shm */
            constexpr size_t kIdxCap = 1664ULL << 20; /* 1.625 GiB per shared-NUMA TargetIndex arena */

            /* Determine TargetIndex sharing/isolation mode across NUMA domains:
             *   - "isolated" : per-NUMA independent build into NUMA-local pre-touched 2 MiB THP
             *                  (zero /dev/shm index traffic for 1-companion NUMAs, zero cross-UPI)
             *   - "replicate": single build by companion 0 into /dev/shm + local THP; remote NUMA
             *                  companions attach via fast ~20ms memcpy into their own local 2 MiB THP
             *   - "shared"   : single rank-wide shared /dev/shm index (zero extra builds) */
            std::string modeStr = "isolated";
            if (const char *me = std::getenv("RC_MPI_NUMA_INDEX_MODE"); me && me[0] != '\0') {
                modeStr = me;
            }
            const bool rankWideShm = (modeStr == "shared" || modeStr == "replicate");
            const bool replicateThp = (modeStr == "replicate");
            rankWideIndex_ = rankWideShm;

            const size_t nIdxGroups = rankWideShm ? 1u : nGroups;
            numaMembers_.assign(nIdxGroups, {});
            for (size_t s = 0; s < nSub; ++s) {
                const size_t g = rankWideShm ? 0u : static_cast<size_t>(topo_.subNumaGroup[s]);
                if (g < nIdxGroups) numaMembers_[g].push_back(s);
            }
            size_t sharedGroups = 0;
            for (size_t g = 0; g < nIdxGroups; ++g) {
                if (numaMembers_[g].size() >= 2u) ++sharedGroups;
            }

            struct statvfs sv{};
            size_t shmFree = 0;
            if (::statvfs("/dev/shm", &sv) == 0) {
                shmFree = static_cast<size_t>(sv.f_bavail) * static_cast<size_t>(sv.f_frsize);
            }
            const size_t needShm = sharedGroups * kIdxCap + nSub * kIoCap + (2ULL << 30);
            if (shmFree >= needShm) {
                numaIdxFds_.assign(nIdxGroups, -1);
                bool fdsOk = true;
                for (size_t g = 0; g < nIdxGroups; ++g) {
                    if (numaMembers_[g].size() >= 2u) {
                        std::string tag = "mpi_idx_n" + std::to_string(g);
                        numaIdxFds_[g] = createUnlinkedShmFd(kIdxCap, tag.c_str());
                        if (numaIdxFds_[g] < 0) { fdsOk = false; break; }
                    }
                }
                if (fdsOk) {
                    const bool kernelShmemThp = isKernelShmemThpEnabled();
                    companions_.resize(nSub);
                    bool allOk = true;
                    for (size_t s = 0; s < nSub; ++s) {
                        const size_t physG = static_cast<size_t>(topo_.subNumaGroup[s]);
                        const size_t idxG  = rankWideShm ? 0u : physG;
                        const bool isLeader = (!numaMembers_[idxG].empty() && numaMembers_[idxG][0] == s);
                        const bool groupShared = (numaMembers_[idxG].size() >= 2u);
                        const int  idxFd  = groupShared ? numaIdxFds_[idxG] : -1;
                        const size_t idxC = groupShared ? kIdxCap : 0u;
                        /* Only multi-companion shared-NUMA groups on non-THP /dev/shm (or explicit
                         * "replicate" mode) need a separate pre-touched private THP copy arena;
                         * single-companion NUMA groups already allocate native NUMA-local 2 MiB THP
                         * directly via cli_alloc64() with zero extra memcpy and -3.25 GiB/node RAM! */
                        const bool needPrivThp = replicateThp
                                                     ? true
                                                     : (isLeader && groupShared && !kernelShmemThp);

                        companions_[s] = std::make_unique<ZygoteLastzCompanion>();
                        if (!companions_[s]->start(kIoCap, idxFd, idxC, needPrivThp,
                                                   topo_.numaGroupSmtCpus[physG],
                                                   topo_.subSmtCpus[s],
                                                   topo_.smtCpus)) {
                            allOk = false;
                            break;
                        }
                    }
                    if (allOk) {
                        subReady_.assign(nSub, false);
                        useCompanions_ = true;
                    } else {
                        for (auto &c : companions_) if (c) c->shutdown();
                        companions_.clear();
                        for (int &fd : numaIdxFds_) {
                            if (fd >= 0) { ::close(fd); fd = -1; }
                        }
                        numaIdxFds_.clear();
                        numaMembers_.clear();
                    }
                } else {
                    for (int &fd : numaIdxFds_) {
                        if (fd >= 0) { ::close(fd); fd = -1; }
                    }
                    numaIdxFds_.clear();
                    numaMembers_.clear();
                }
            } else {
                numaMembers_.clear();
            }
        }
    }

    ~RankAlignEngine() {
        for (auto &c : companions_) if (c) c->shutdown();
        companions_.clear();
        for (int &fd : numaIdxFds_) {
            if (fd >= 0) { ::close(fd); fd = -1; }
        }
        numaIdxFds_.clear();
        if (inProcIdx_) { rc_lastz_target_index_destroy(inProcIdx_); inProcIdx_ = nullptr; }
        rc_bpaf_block_free(&inProcBpaf_);
    }

    bool usingCompanions() const noexcept { return useCompanions_; }
    size_t numSubWorkers() const noexcept { return useCompanions_ ? companions_.size() : 1u; }
    size_t numNumaGroups() const noexcept { return useCompanions_ ? numaMembers_.size() : 1u; }

    /* Pause hook so local BAR gets 100% of this rank's cores cleanly between chunk queries! */
    void setBarPause(bool paused) {
        std::lock_guard<std::mutex> lk(pauseMtx_);
        barPaused_ = paused;
        if (!paused) pauseCv_.notify_all();
    }

    void waitUntilAlignIdleForBar() {
        std::unique_lock<std::mutex> lk(pauseMtx_);
        barPaused_ = true;
        pauseCv_.wait(lk, [&]() { return activeInLastz_ == 0; });
    }

    bool isAlignIdle() {
        std::lock_guard<std::mutex> lk(pauseMtx_);
        return activeInLastz_ == 0;
    }

    void setIdleCallback(std::function<void()> cb) {
        std::lock_guard<std::mutex> lk(pauseMtx_);
        idleCb_ = std::move(cb);
    }

    /*
     * Align TargetChunk `chunkA` of `genomeA` against QueryChunks `[qBeg, qEnd)` of `genomeB`.
     * Populates `outPafs[0 .. (qEnd - qBeg) - 1]` in exact deterministic query chunk order!
     */
    void alignTargetBatch(const std::string &targetKey,
                          const std::shared_ptr<MpiVirtualGenome> &genomeA,
                          uint32_t chunkA,
                          const std::shared_ptr<MpiVirtualGenome> &genomeB,
                          uint32_t qBeg,
                          uint32_t qEnd,
                          const std::vector<std::string> &lzArgs,
                          std::vector<std::string> &outPafs) {
        const uint32_t qCount = (qEnd > qBeg) ? (qEnd - qBeg) : 0u;
        outPafs.assign(qCount, {});
        if (qCount == 0) return;

        const std::string &targetChunkFa = genomeA->chunkFastas.at(chunkA);
        const RcPaffySeqMap *targetMap   = (alignMode_ != RC_PAFFY_NO_ALIGN)
                                               ? genomeA->getOrBuildSeqMap(chunkA)
                                               : nullptr;

        std::vector<std::string> fullLzArgs;
        fullLzArgs.reserve(lzArgs.size() + 1u);
        fullLzArgs.push_back("--format=paf:wfmash");
        for (const auto &s : lzArgs) fullLzArgs.push_back(s);

        auto waitIfBarPaused = [&]() {
            std::unique_lock<std::mutex> lk(pauseMtx_);
            pauseCv_.wait(lk, [&]() { return !barPaused_; });
            ++activeInLastz_;
        };
        auto doneOneLastz = [&]() {
            std::lock_guard<std::mutex> lk(pauseMtx_);
            if (activeInLastz_ > 0) --activeInLastz_;
            if (activeInLastz_ == 0) {
                if (barPaused_) pauseCv_.notify_all();
                if (idleCb_) idleCb_();
            }
        };

        if (useCompanions_) {
            const size_t nSub    = companions_.size();
            const size_t nGroups = numaMembers_.size();
            const bool   usePar  = (qCount >= 2u && nSub >= 2u);
            const size_t activeSubs = usePar ? std::min<size_t>(nSub, qCount) : 1u;

            if (targetKey != cachedTargetKey_) {
                std::fill(subReady_.begin(), subReady_.end(), false);
                cachedTargetKey_ = targetKey;
            }

            /* 1. Prepare TargetIndex across active index groups (parallel per-NUMA or rank-wide shared) */
            std::vector<size_t> groupsToBuild;
            for (size_t g = 0; g < nGroups; ++g) {
                bool needGroup = false;
                for (size_t s : numaMembers_[g]) {
                    if (s < activeSubs && !subReady_[s]) { needGroup = true; break; }
                }
                if (needGroup) groupsToBuild.push_back(g);
            }

            if (!groupsToBuild.empty()) {
                waitIfBarPaused();
                std::mutex bErrMtx;
                std::string bFirstErr;

                auto prepGroup = [&](size_t g) {
                    const auto &mems = numaMembers_[g];
                    if (mems.empty()) return;
                    const size_t leader = mems[0];
                    const bool groupShared = (mems.size() >= 2u);
                    if (!subReady_[leader]) {
                        const size_t physG = static_cast<size_t>(topo_.subNumaGroup[leader]);
                        const bool useAllNodeBuild = (rankWideIndex_ || (groupsToBuild.size() == 1u && !usePar));
                        const int buildT = useAllNodeBuild
                                               ? std::max(1, topo_.numSmt)
                                               : std::max(1, static_cast<int>(topo_.numaGroupSmtCpus[physG].size()));
                        const int buildAff = useAllNodeBuild ? 2 : 0;
                        const int pubMode = groupShared ? RC_LASTZ_EXT_SHM_PUBLISH : RC_LASTZ_EXT_SHM_OFF;
                        int rcL = companions_[leader]->setTarget(
                            targetKey, fullLzArgs, targetChunkFa.data(), targetChunkFa.size(),
                            buildT, pubMode, buildAff);
                        if (rcL != 0) {
                            std::lock_guard<std::mutex> elk(bErrMtx);
                            if (bFirstErr.empty()) {
                                bFirstErr = "Zygote idxGroup[" + std::to_string(g) + "] leader setTarget failed on " + targetKey;
                            }
                            return;
                        }
                        subReady_[leader] = true;
                    }
                    if (groupShared) {
                        std::vector<size_t> toAttach;
                        for (size_t k = 1; k < mems.size(); ++k) {
                            const size_t s = mems[k];
                            if (s < activeSubs && !subReady_[s]) toAttach.push_back(s);
                        }
                        auto doAttach = [&](size_t s) {
                            const int attT = std::max(1, static_cast<int>(topo_.subSmtCpus[s].size()));
                            int rcs = companions_[s]->setTarget(
                                targetKey, fullLzArgs, targetChunkFa.data(), targetChunkFa.size(),
                                attT, RC_LASTZ_EXT_SHM_ATTACH, 1);
                            if (rcs != 0) {
                                std::lock_guard<std::mutex> elk(bErrMtx);
                                if (bFirstErr.empty()) {
                                    bFirstErr = "Zygote idxGroup[" + std::to_string(g) + "] attach failed on " + targetKey;
                                }
                                return;
                            }
                            subReady_[s] = true;
                        };
                        if (toAttach.size() == 1u) {
                            doAttach(toAttach[0]);
                        } else if (toAttach.size() > 1u) {
                            std::vector<std::thread> aThreads;
                            aThreads.reserve(toAttach.size() - 1u);
                            for (size_t i = 1; i < toAttach.size(); ++i) aThreads.emplace_back(doAttach, toAttach[i]);
                            doAttach(toAttach[0]);
                            for (auto &th : aThreads) th.join();
                        }
                    }
                };

                if (groupsToBuild.size() == 1u) {
                    prepGroup(groupsToBuild[0]);
                } else {
                    std::vector<std::thread> bThreads;
                    bThreads.reserve(groupsToBuild.size() - 1u);
                    for (size_t i = 1; i < groupsToBuild.size(); ++i) {
                        bThreads.emplace_back(prepGroup, groupsToBuild[i]);
                    }
                    prepGroup(groupsToBuild[0]);
                    for (auto &th : bThreads) th.join();
                }
                doneOneLastz();
                if (!bFirstErr.empty()) {
                    std::fill(subReady_.begin(), subReady_.end(), false);
                    cachedTargetKey_.clear();
                    throw std::runtime_error(bFirstErr);
                }
            }

            /* 2. Run query chunks dynamically across active companions (qCount==1 uses full node cores!) */
            std::atomic<uint32_t> nextIdx{0u};
            std::mutex errMtx;
            std::string firstErr;

            auto runSub = [&](size_t subIdx) {
                const bool useFullNode = (!usePar);
                const int lzT = useFullNode
                                    ? std::max(1, topo_.numSmt)
                                    : std::max(1, static_cast<int>(topo_.subSmtCpus[subIdx].size()));
                const int pfT = std::max(1, std::min(18, lzT));
                const int affMode = useFullNode ? 2 : 1;
                std::vector<uint8_t> dynBuf;

                for (;;) {
                    {
                        std::lock_guard<std::mutex> elk(errMtx);
                        if (!firstErr.empty()) break;
                    }
                    uint32_t rel = nextIdx.fetch_add(1u, std::memory_order_relaxed);
                    if (rel >= qCount) break;
                    const uint32_t chunkB = qBeg + rel;
                    const std::string &queryChunkFa = genomeB->chunkFastas.at(chunkB);

                    waitIfBarPaused();
                    ZygoteBpafRespHdr rhdr{};
                    RcBpafBlock bpafView{};
                    int lrc = companions_[subIdx]->alignQuery(
                        queryChunkFa.data(), queryChunkFa.size(), lzT, affMode, dynBuf, rhdr, bpafView);
                    doneOneLastz();

                    if (lrc != 0) {
                        std::lock_guard<std::mutex> elk(errMtx);
                        if (firstErr.empty()) firstErr = "Zygote LASTZ alignQuery failed (rc=" + std::to_string(lrc) + ")";
                        break;
                    }
                    if (bpafView.num_records > 0) {
                        const bool sameChunk = (genomeB.get() == genomeA.get() && chunkB == chunkA);
                        const RcPaffySeqMap *queryMap = (alignMode_ == RC_PAFFY_NO_ALIGN)
                                                            ? nullptr
                                                            : (sameChunk ? targetMap : genomeB->getOrBuildSeqMap(chunkB));
                        char *outBuf = nullptr;
                        size_t outLen = 0;
                        int prc = rc_paffy_left_align_dechunk_bpaf(
                            &bpafView, targetMap, queryMap, alignMode_,
                            /*dechunk_query=*/true, /*dechunk_target=*/true,
                            pfT, &outBuf, &outLen);
                        if (prc != 0) {
                            std::free(outBuf);
                            std::lock_guard<std::mutex> elk(errMtx);
                            if (firstErr.empty()) firstErr = "rc_paffy_left_align_dechunk_bpaf failed (rc=" + std::to_string(prc) + ")";
                            break;
                        }
                        if (outBuf && outLen > 0) outPafs[rel].assign(outBuf, outLen);
                        std::free(outBuf);
                    }
                }
            };

            if (activeSubs == 1u) {
                runSub(0u);
            } else {
                std::vector<std::thread> workers;
                workers.reserve(activeSubs - 1u);
                for (size_t s = 1; s < activeSubs; ++s) workers.emplace_back(runSub, s);
                runSub(0u);
                for (auto &th : workers) th.join();
            }
            if (!firstErr.empty()) throw std::runtime_error(firstErr);
        } else {
            /* Direct in-process mode for B10K 1,000-10,000 ranks (< 24 physical cores per rank) */
            const int lzT = std::max(1, std::min(64, topo_.numSmt));
            const int pfT = std::max(1, std::min(18, lzT));
            if (!topo_.smtCpus.empty()) {
                rc_lastz_set_pool_affinity(topo_.smtCpus.data(), static_cast<int>(topo_.smtCpus.size()));
            }
            if (targetKey != cachedTargetKey_ || inProcIdx_ == nullptr) {
                waitIfBarPaused();
                if (inProcIdx_) {
                    rc_lastz_target_index_destroy(inProcIdx_);
                    inProcIdx_ = nullptr;
                }
                std::vector<const char *> cargs;
                cargs.reserve(fullLzArgs.size());
                for (const auto &s : fullLzArgs) cargs.push_back(s.c_str());
                inProcIdx_ = rc_lastz_target_index_build(
                    targetChunkFa.data(), targetChunkFa.size(),
                    cargs.data(), static_cast<int>(cargs.size()), lzT);
                doneOneLastz();
                if (!inProcIdx_) {
                    cachedTargetKey_.clear();
                    throw std::runtime_error("In-process rc_lastz_target_index_build failed on " + targetKey);
                }
                cachedTargetKey_ = targetKey;
            }

            for (uint32_t rel = 0; rel < qCount; ++rel) {
                const uint32_t chunkB = qBeg + rel;
                const std::string &queryChunkFa = genomeB->chunkFastas.at(chunkB);
                waitIfBarPaused();
                rc_bpaf_block_clear(&inProcBpaf_);
                int lrc = rc_lastz_align_bpaf(inProcIdx_, queryChunkFa.data(), queryChunkFa.size(), lzT, &inProcBpaf_);
                doneOneLastz();
                if (lrc != 0) {
                    throw std::runtime_error("In-process rc_lastz_align_bpaf failed (rc=" + std::to_string(lrc) + ")");
                }
                if (inProcBpaf_.num_records > 0) {
                    const bool sameChunk = (genomeB.get() == genomeA.get() && chunkB == chunkA);
                    const RcPaffySeqMap *queryMap = (alignMode_ == RC_PAFFY_NO_ALIGN)
                                                        ? nullptr
                                                        : (sameChunk ? targetMap : genomeB->getOrBuildSeqMap(chunkB));
                    char *outBuf = nullptr;
                    size_t outLen = 0;
                    int prc = rc_paffy_left_align_dechunk_bpaf(
                        &inProcBpaf_, targetMap, queryMap, alignMode_,
                        /*dechunk_query=*/true, /*dechunk_target=*/true,
                        pfT, &outBuf, &outLen);
                    if (prc != 0) {
                        std::free(outBuf);
                        throw std::runtime_error("rc_paffy_left_align_dechunk_bpaf failed");
                    }
                    if (outBuf && outLen > 0) outPafs[rel].assign(outBuf, outLen);
                    std::free(outBuf);
                }
            }
        }
    }

private:
    MpiRankCpuTopology topo_;
    int                alignMode_     = RC_PAFFY_NO_ALIGN;
    bool               useCompanions_ = false;
    bool               rankWideIndex_ = false;
    std::vector<int>   numaIdxFds_;
    std::vector<std::vector<size_t>> numaMembers_;
    std::vector<bool>  subReady_;
    std::string        cachedTargetKey_;
    std::vector<std::unique_ptr<ZygoteLastzCompanion>> companions_;

    RcLastzTargetIndex *inProcIdx_ = nullptr;
    RcBpafBlock         inProcBpaf_{};

    std::mutex              pauseMtx_;
    std::condition_variable pauseCv_;
    bool                    barPaused_     = false;
    int                     activeInLastz_ = 0;
    std::function<void()>   idleCb_;
};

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
        std::free(outBuf);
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
        std::free(outBuf);
        throw std::runtime_error("rc_paffy_pipeline_mem(cactus_filter_mode) failed");
    }
    std::string out;
    if (outBuf && outLen > 0) out.assign(outBuf, outLen);
    std::free(outBuf);
    return out;
}

/* 100% Mode 1A exact chaining using in-process rc_paffy_invert_mem + Zygote split_file when > 1 GiB. */
static std::string runChainAlignmentsGroupMpi(const std::vector<std::string> &pafBuffers,
                                              bool includeInvertedAlignments,
                                              const CactusConfig &config,
                                              const EngineBinPaths &bins,
                                              const fs::path &scratchDir,
                                              const std::string &tag,
                                              int threads,
                                              const std::vector<int> &pinCpus) {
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
            throw std::runtime_error("rc_paffy_invert_mem failed in runChainAlignmentsGroupMpi");
        }
        if (invBuf && invLen > 0) merged.append(invBuf, invLen);
        std::free(invBuf);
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
    ZygoteSubprocRequest zreq;
    zreq.args = {
        bins.paffyBin, "split_file",
        "--inputFile", mergedFile.string(),
        "--query",
        "--prefix", prefix,
        "--minLength", std::to_string(config.chainContigGroupSize),
        "--logLevel", "CRITICAL"
    };
    zreq.pinCpus = pinCpus;
    (void)ZygoteClient::runSubprocess(zreq);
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

/* Exact wire structs matching v9 cactus_consolidated.c! */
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

struct RcBarWireFrameHdr {
    uint32_t destSlot     = 0;
    uint32_t nSubTasks    = 0;
    uint64_t payloadBytes = 0;
};

struct BarBlobWireHdr {
    uint64_t chanKey = 0;
    uint64_t byteLen = 0;
};

static inline void writeLiveLease(RcConsLiveLeaseWire *lw,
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
}

/*
 * Main-Thread MPI Communication Broker (100% MPI_THREAD_FUNNELED compliant!).
 * Only the main thread ever invokes MPI_* functions; compute threads push/pop lock-protected
 * queues. Supports W = 1..10,000 ranks with adaptive microsecond sleep (<0.2% idle CPU).
 */
class MpiCommBroker {
public:
    MpiCommBroker(int rank, int worldSize, B10kDagCoordinator *coordOrNull,
                  std::function<void(uint32_t)> onGcEvent)
        : rank_(rank), worldSize_(worldSize), coord_(coordOrNull), onGcEvent_(std::move(onGcEvent)) {}

    /* Called by compute threads (alignThread / consThread) */
    void sendCtrl(const RcCtrlMsg &m) {
        RcCtrlMsg copy = m;
        copy.src = rank_;
        std::lock_guard<std::mutex> lk(outMtx_);
        outCtrlQ_.push_back(copy);
    }

    RcCtrlMsg recvAlignAssign() {
        std::unique_lock<std::mutex> lk(inMtx_);
        alignCv_.wait(lk, [&]() { return !alignInbox_.empty() || aborted_; });
        if (alignInbox_.empty()) {
            RcCtrlMsg sm{};
            sm.type  = kCtrlAssignShutdown;
            sm.flags = 1u;
            return sm;
        }
        RcCtrlMsg m = alignInbox_.front();
        alignInbox_.pop_front();
        return m;
    }

    bool pollLocalConsOrRecvAssign(std::function<bool()> hasLocalJob, RcCtrlMsg &outMsg) {
        std::unique_lock<std::mutex> lk(inMtx_);
        consCv_.wait(lk, [&]() { return hasLocalJob() || !consInbox_.empty() || aborted_; });
        if (hasLocalJob()) return false; /* Caller should execute local Level-1 job first! */
        if (consInbox_.empty()) {
            outMsg = RcCtrlMsg{};
            outMsg.type  = kCtrlAssignShutdown;
            outMsg.flags = 1u;
            return true;
        }
        outMsg = consInbox_.front();
        consInbox_.pop_front();
        return true;
    }

    void wakeConsThread() {
        std::lock_guard<std::mutex> lk(inMtx_);
        consCv_.notify_all();
    }

    bool isAborted() const noexcept {
        return aborted_.load(std::memory_order_acquire);
    }

    std::vector<int> recvBarGrantTeam() {
        std::vector<int> helpers;
        uint32_t expectedTotal = UINT32_MAX;
        for (;;) {
            RcCtrlMsg m{};
            {
                std::unique_lock<std::mutex> lk(inMtx_);
                barGrantCv_.wait(lk, [&]() { return !barGrantInbox_.empty() || aborted_; });
                if (barGrantInbox_.empty()) return {};
                m = barGrantInbox_.front();
                barGrantInbox_.pop_front();
            }
            if (expectedTotal == UINT32_MAX) {
                expectedTotal = (m.c > 0u) ? std::min<uint32_t>(m.c, kMaxBarHelpers) : m.b;
                helpers.reserve(expectedTotal);
            }
            auto slice = unpackBarHelperRanks(m);
            for (int r : slice) helpers.push_back(r);
            if (helpers.size() >= expectedTotal || m.b == 0u) break;
        }
        return helpers;
    }

    /* P2P binary blob transfer for Dist-BAR (verified with MPI_Get_count on every chunk!) */
    void sendBarBlob(int dstRank, uint64_t chanKey, const void *data, size_t len) {
        auto item = std::make_shared<OutBlobItem>();
        item->dstRank     = dstRank;
        item->hdr.chanKey = chanKey;
        item->hdr.byteLen = len;
        if (len > 0) {
            item->data.resize(len);
            std::memcpy(item->data.data(), data, len);
        }
        {
            std::lock_guard<std::mutex> lk(outMtx_);
            outBlobQ_.push_back(item);
        }
        std::unique_lock<std::mutex> lk(item->mtx);
        item->cv.wait(lk, [&]() { return item->done || aborted_.load(std::memory_order_acquire); });
    }

    std::vector<uint8_t> recvBarBlob(int srcRank, uint64_t chanKey) {
        std::unique_lock<std::mutex> lk(barInMtx_);
        barInCv_.wait(lk, [&]() {
            if (aborted_.load(std::memory_order_acquire)) return true;
            auto it = barInQ_.find(chanKey);
            if (it == barInQ_.end()) return false;
            for (const auto &pr : it->second) {
                if (pr.first == srcRank) return true;
            }
            return false;
        });
        auto it = barInQ_.find(chanKey);
        if (it == barInQ_.end()) return {};
        for (auto dit = it->second.begin(); dit != it->second.end(); ++dit) {
            if (dit->first == srcRank) {
                std::vector<uint8_t> out = std::move(dit->second);
                it->second.erase(dit);
                if (it->second.empty()) barInQ_.erase(it);
                return out;
            }
        }
        return {};
    }

    std::pair<int, std::vector<uint8_t>> recvAnyBarBlob(uint64_t chanKey) {
        std::unique_lock<std::mutex> lk(barInMtx_);
        barInCv_.wait(lk, [&]() {
            if (aborted_.load(std::memory_order_acquire)) return true;
            auto it = barInQ_.find(chanKey);
            return it != barInQ_.end() && !it->second.empty();
        });
        auto it = barInQ_.find(chanKey);
        if (it == barInQ_.end() || it->second.empty()) return {-1, {}};
        auto pr = std::move(it->second.front());
        it->second.pop_front();
        if (it->second.empty()) barInQ_.erase(it);
        return pr;
    }

    void markLocalWorkersDone() {
        localWorkersDone_.store(true, std::memory_order_release);
    }

    void triggerFatalError(const std::string &err) {
        {
            std::lock_guard<std::mutex> lk(errMtx_);
            if (fatalErr_.empty()) fatalErr_ = err;
        }
        RcCtrlMsg fm{};
        fm.type = kCtrlFatalError;
        fm.a    = 1u;
        sendCtrl(fm);
        aborted_.store(true, std::memory_order_release);
        {
            std::lock_guard<std::mutex> lk(inMtx_);
            alignCv_.notify_all();
            consCv_.notify_all();
            barGrantCv_.notify_all();
        }
        {
            std::lock_guard<std::mutex> lk(barInMtx_);
            barInCv_.notify_all();
        }
    }

    std::string fatalError() {
        std::lock_guard<std::mutex> lk(errMtx_);
        return fatalErr_;
    }

    /* Main-thread event pump (ONLY thread calling MPI_*) */
    void runMainThreadLoop() {
        struct InFlightCtrl {
            RcCtrlMsg   msg;
            MPI_Request req = MPI_REQUEST_NULL;
        };
        struct InFlightBlob {
            std::shared_ptr<OutBlobItem> item;
            std::vector<MPI_Request>     reqs;
        };
        std::vector<std::unique_ptr<InFlightCtrl>> flyCtrl;
        std::vector<InFlightBlob>                  flyBlob;
        std::vector<uint32_t>                      gcEvents;

        auto routeLocalReply = [&](const RcCtrlMsg &m) {
            if (m.type == kCtrlGcEvent) {
                /* Phase 1.2: Targeted remote genome-cache GC without touching align/cons inboxes! */
                if (onGcEvent_) {
                    for (uint32_t evId : unpackGcEventBatch(m)) onGcEvent_(evId);
                }
                return;
            }
            std::lock_guard<std::mutex> lk(inMtx_);
            if (m.type == kCtrlAssignCons ||
                (m.type == kCtrlAssignShutdown && m.a == kTrackCons)) {
                consInbox_.push_back(m);
                consCv_.notify_all();
            } else if (m.type == kCtrlGrantBarHelpers) {
                barGrantInbox_.push_back(m);
                barGrantCv_.notify_all();
            } else {
                alignInbox_.push_back(m);
                alignCv_.notify_all();
            }
            if (m.type == kCtrlAssignShutdown && (m.flags & 1u)) {
                aborted_.store(true, std::memory_order_release);
                alignCv_.notify_all();
                consCv_.notify_all();
                barGrantCv_.notify_all();
                std::lock_guard<std::mutex> blk(barInMtx_);
                barInCv_.notify_all();
            }
        };

        auto dispatchCoordMsg = [&](int src, const RcCtrlMsg &m) {
            gcEvents.clear();
            auto replies = coord_->handleMessage(src, m, gcEvents);
            for (uint32_t evId : gcEvents) {
                if (onGcEvent_) onGcEvent_(evId);
            }
            for (const auto &rp : replies) {
                if (rp.first == 0) {
                    routeLocalReply(rp.second);
                } else {
                    auto fc = std::make_unique<InFlightCtrl>();
                    fc->msg = rp.second;
                    MPI_Isend(&fc->msg, sizeof(RcCtrlMsg), MPI_BYTE,
                              rp.first, kTagCtrlToWorker, MPI_COMM_WORLD, &fc->req);
                    flyCtrl.push_back(std::move(fc));
                }
            }
        };

        int backoffUs = 0;
        for (;;) {
            bool busy = false;

            /* 1. Drain local outbound control messages */
            std::deque<RcCtrlMsg> localOut;
            std::deque<std::shared_ptr<OutBlobItem>> localBlobs;
            {
                std::lock_guard<std::mutex> lk(outMtx_);
                if (!outCtrlQ_.empty()) localOut.swap(outCtrlQ_);
                if (!outBlobQ_.empty()) localBlobs.swap(outBlobQ_);
            }
            for (const auto &m : localOut) {
                busy = true;
                if (rank_ == 0) {
                    dispatchCoordMsg(0, m);
                } else {
                    auto fc = std::make_unique<InFlightCtrl>();
                    fc->msg = m;
                    MPI_Isend(&fc->msg, sizeof(RcCtrlMsg), MPI_BYTE,
                              0, kTagCtrlToCoord, MPI_COMM_WORLD, &fc->req);
                    flyCtrl.push_back(std::move(fc));
                }
            }
            for (auto &bitem : localBlobs) {
                busy = true;
                InFlightBlob fb;
                fb.item = bitem;
                MPI_Request rHdr = MPI_REQUEST_NULL;
                MPI_Isend(&bitem->hdr, sizeof(BarBlobWireHdr), MPI_BYTE,
                          bitem->dstRank, kTagBarBlobHdr, MPI_COMM_WORLD, &rHdr);
                fb.reqs.push_back(rHdr);
                size_t off = 0;
                while (off < bitem->data.size()) {
                    int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, bitem->data.size() - off));
                    MPI_Request rB = MPI_REQUEST_NULL;
                    MPI_Isend(bitem->data.data() + off, chunk, MPI_BYTE,
                              bitem->dstRank, kTagBarBlobBody, MPI_COMM_WORLD, &rB);
                    fb.reqs.push_back(rB);
                    off += static_cast<size_t>(chunk);
                }
                flyBlob.push_back(std::move(fb));
            }

            /* 2. Pump incoming MPI control messages (up to 64 per batch for 10,000-rank responsiveness!) */
            if (worldSize_ > 1) {
                const int wantTag = (rank_ == 0) ? kTagCtrlToCoord : kTagCtrlToWorker;
                const int wantSrc = (rank_ == 0) ? MPI_ANY_SOURCE  : 0;
                for (int iter = 0; iter < 64; ++iter) {
                    int flag = 0;
                    MPI_Status st{};
                    MPI_Iprobe(wantSrc, wantTag, MPI_COMM_WORLD, &flag, &st);
                    if (!flag) break;
                    busy = true;
                    RcCtrlMsg inc{};
                    MPI_Recv(&inc, sizeof(RcCtrlMsg), MPI_BYTE, st.MPI_SOURCE, wantTag, MPI_COMM_WORLD, &st);
                    if (rank_ == 0) {
                        dispatchCoordMsg(st.MPI_SOURCE, inc);
                    } else {
                        routeLocalReply(inc);
                    }
                }

                /* 3. Pump incoming Dist-BAR binary blobs with strict MPI_Get_count verification! */
                for (int iter = 0; iter < 8; ++iter) {
                    int flag = 0;
                    MPI_Status st{};
                    MPI_Iprobe(MPI_ANY_SOURCE, kTagBarBlobHdr, MPI_COMM_WORLD, &flag, &st);
                    if (!flag) break;
                    busy = true;
                    const int src = st.MPI_SOURCE;
                    BarBlobWireHdr bh{};
                    MPI_Recv(&bh, sizeof(bh), MPI_BYTE, src, kTagBarBlobHdr, MPI_COMM_WORLD, &st);
                    std::vector<uint8_t> payload(static_cast<size_t>(bh.byteLen));
                    size_t off = 0;
                    while (off < bh.byteLen) {
                        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunkBytes, static_cast<size_t>(bh.byteLen) - off));
                        MPI_Status bst{};
                        MPI_Recv(payload.data() + off, chunk, MPI_BYTE, src, kTagBarBlobBody, MPI_COMM_WORLD, &bst);
                        int got = 0;
                        MPI_Get_count(&bst, MPI_BYTE, &got);
                        if (got != chunk) {
                            throw std::runtime_error("Truncated MPI Dist-BAR chunk: expected " +
                                                     std::to_string(chunk) + ", got " + std::to_string(got));
                        }
                        off += static_cast<size_t>(chunk);
                    }
                    std::lock_guard<std::mutex> blk(barInMtx_);
                    barInQ_[bh.chanKey].emplace_back(src, std::move(payload));
                    barInCv_.notify_all();
                }
            }

            /* 4. Reap completed non-blocking sends */
            if (!flyCtrl.empty()) {
                size_t w = 0;
                for (size_t i = 0; i < flyCtrl.size(); ++i) {
                    int done = 0;
                    MPI_Test(&flyCtrl[i]->req, &done, MPI_STATUS_IGNORE);
                    if (!done) {
                        if (w != i) flyCtrl[w] = std::move(flyCtrl[i]);
                        ++w;
                    } else {
                        busy = true;
                    }
                }
                flyCtrl.resize(w);
            }
            if (!flyBlob.empty()) {
                size_t w = 0;
                for (size_t i = 0; i < flyBlob.size(); ++i) {
                    int allDone = 0;
                    MPI_Testall(static_cast<int>(flyBlob[i].reqs.size()),
                                flyBlob[i].reqs.data(), &allDone, MPI_STATUSES_IGNORE);
                    if (allDone) {
                        busy = true;
                        std::lock_guard<std::mutex> lk(flyBlob[i].item->mtx);
                        flyBlob[i].item->done = true;
                        flyBlob[i].item->cv.notify_all();
                    } else {
                        if (w != i) flyBlob[w] = std::move(flyBlob[i]);
                        ++w;
                    }
                }
                flyBlob.resize(w);
            }

            /* 5. Termination condition */
            const bool localDone = localWorkersDone_.load(std::memory_order_acquire);
            bool canExit = false;
            if (rank_ == 0) {
                canExit = localDone && (coord_->isAllDone() || coord_->hasFatalError()) &&
                          flyCtrl.empty() && flyBlob.empty();
                /* Keep servicing any late-arriving PULL_WORK from remote ranks until everyone has drained */
                if (canExit && worldSize_ > 1) {
                    int pendingFlag = 0;
                    MPI_Iprobe(MPI_ANY_SOURCE, kTagCtrlToCoord, MPI_COMM_WORLD, &pendingFlag, MPI_STATUS_IGNORE);
                    if (pendingFlag) canExit = false;
                }
            } else {
                canExit = localDone && flyCtrl.empty() && flyBlob.empty();
            }

            if (canExit) {
                /* Wait for all remote ranks to reach completion barrier cleanly (on Rank 0 keep pumping
                 * any trailing shutdown pulls during a non-blocking MPI_Ibarrier!) */
                MPI_Request ibar = MPI_REQUEST_NULL;
                MPI_Ibarrier(MPI_COMM_WORLD, &ibar);
                int barDone = 0;
                while (!barDone) {
                    MPI_Test(&ibar, &barDone, MPI_STATUS_IGNORE);
                    if (barDone) break;
                    if (rank_ == 0 && worldSize_ > 1) {
                        int flag = 0;
                        MPI_Status st{};
                        MPI_Iprobe(MPI_ANY_SOURCE, kTagCtrlToCoord, MPI_COMM_WORLD, &flag, &st);
                        if (flag) {
                            RcCtrlMsg inc{};
                            MPI_Recv(&inc, sizeof(RcCtrlMsg), MPI_BYTE, st.MPI_SOURCE, kTagCtrlToCoord, MPI_COMM_WORLD, &st);
                            dispatchCoordMsg(st.MPI_SOURCE, inc);
                        }
                        if (!flyCtrl.empty()) {
                            size_t w = 0;
                            for (size_t i = 0; i < flyCtrl.size(); ++i) {
                                int d = 0;
                                MPI_Test(&flyCtrl[i]->req, &d, MPI_STATUS_IGNORE);
                                if (!d) { if (w != i) flyCtrl[w] = std::move(flyCtrl[i]); ++w; }
                            }
                            flyCtrl.resize(w);
                        }
                    }
                    std::this_thread::sleep_for(std::chrono::microseconds(100));
                }
                /* Reap any final sends before returning */
                for (auto &fc : flyCtrl) {
                    if (fc->req != MPI_REQUEST_NULL) MPI_Wait(&fc->req, MPI_STATUS_IGNORE);
                }
                break;
            }

            if (busy) {
                backoffUs = 0;
            } else {
                backoffUs = (backoffUs == 0) ? 20 : std::min(150, backoffUs + 20);
                std::this_thread::sleep_for(std::chrono::microseconds(backoffUs));
            }
        }
    }

private:
    struct OutBlobItem {
        int                  dstRank = 0;
        BarBlobWireHdr       hdr{};
        std::vector<uint8_t> data;
        std::mutex           mtx;
        std::condition_variable cv;
        bool                 done = false;
    };

    int                          rank_;
    int                          worldSize_;
    B10kDagCoordinator          *coord_;
    std::function<void(uint32_t)> onGcEvent_;

    std::mutex                               outMtx_;
    std::deque<RcCtrlMsg>                    outCtrlQ_;
    std::deque<std::shared_ptr<OutBlobItem>> outBlobQ_;

    std::mutex              inMtx_;
    std::condition_variable alignCv_;
    std::condition_variable consCv_;
    std::condition_variable barGrantCv_;
    std::deque<RcCtrlMsg>   alignInbox_;
    std::deque<RcCtrlMsg>   consInbox_;
    std::deque<RcCtrlMsg>   barGrantInbox_;

    std::mutex                                                                barInMtx_;
    std::condition_variable                                                   barInCv_;
    std::unordered_map<uint64_t, std::deque<std::pair<int, std::vector<uint8_t>>>> barInQ_;

    std::atomic<bool> localWorkersDone_{false};
    std::atomic<bool> aborted_{false};
    std::mutex        errMtx_;
    std::string       fatalErr_;
};

/* Run `rabbit-consolidated` in Dist-BAR coordinator mode via Pre-MPI Zygote + MpiCommBroker!
 * On multi-NUMA ranks (e.g. nc-e 1 rank/node = 2x24C), pins CAF strictly to 1 NUMA domain so
 * PinchGraph/Cactus pages stay local (zero cross-UPI pointer chasing), then expands to full
 * rank physical/SMT CPUs at the BAR handshake right before extendFlowers + Dist-BAR + Ref + c2h! */
/* (Dist-BAR owner bridge is now unified inside Just-In-Time runUnifiedConsolidatedZygote below.) */

static void runHelperDistBarZygote(int ownerRank,
                                   uint32_t ancIdx,
                                   const EngineBinPaths &bins,
                                   const fs::path &localTmpDir,
                                   int helperThreads,
                                   const std::vector<int> &pinCpus,
                                   MpiCommBroker &broker) {
    const uint64_t chCfg  = (static_cast<uint64_t>(ancIdx) << 8) | 1ULL;
    const uint64_t chTask = (static_cast<uint64_t>(ancIdx) << 8) | 2ULL;
    const uint64_t chRes  = (static_cast<uint64_t>(ancIdx) << 8) | 3ULL;

    auto cfgBlob = broker.recvBarBlob(ownerRank, chCfg);
    fs::create_directories(localTmpDir);
    fs::path cfgPath = localTmpDir / ("dist_bar_helper_" + std::to_string(ancIdx) + "_" + std::to_string(ownerRank) + ".xml");
    writeBytesToFile(cfgPath.string(), reinterpret_cast<const char *>(cfgBlob.data()), cfgBlob.size());

    int inPipe[2]  = {-1, -1};
    int outPipe[2] = {-1, -1};
    int errPipe[2] = {-1, -1};
    if (::pipe2(inPipe, O_CLOEXEC) != 0 || ::pipe2(outPipe, O_CLOEXEC) != 0 || ::pipe2(errPipe, O_CLOEXEC) != 0) {
        throw std::runtime_error("pipe2 failed in runHelperDistBarZygote");
    }

    std::vector<std::string> cmd = {
        bins.consolidatedBin,
        "--params", cfgPath.string(),
        "--threads", std::to_string(std::max(1, helperThreads))
    };
    std::vector<std::pair<std::string, std::string>> env = {{"RC_BAR_WORKER_MODE", "1"}};

    ZygoteAsyncChild child = ZygoteClient::spawnAsync(
        cmd, "", env, pinCpus, inPipe[0], outPipe[1], errPipe[1], {});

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

    std::vector<uint8_t> resBuf;
    for (;;) {
        auto zTaskBlob = broker.recvBarBlob(ownerRank, chTask);
        if (zTaskBlob.empty()) break;
        auto taskBlob = decompressBarBlobZstd(zTaskBlob);
        if (taskBlob.size() < sizeof(RcBarWireFrameHdr)) break;
        RcBarWireFrameHdr fhdr{};
        std::memcpy(&fhdr, taskBlob.data(), sizeof(fhdr));
        if (fhdr.destSlot == 0 && fhdr.nSubTasks == 0 && fhdr.payloadBytes == 0) break;

        if (!writePipeExactMpi(inPipe[1], taskBlob.data(), taskBlob.size())) {
            throw std::runtime_error("Failed writing Dist-BAR task to helper worker");
        }
        RcBarWireFrameHdr rhdr{};
        if (!readPipeExactMpi(outPipe[0], &rhdr, sizeof(rhdr))) {
            throw std::runtime_error("Failed reading Dist-BAR result header from helper worker");
        }
        resBuf.resize(sizeof(rhdr) + static_cast<size_t>(rhdr.payloadBytes));
        std::memcpy(resBuf.data(), &rhdr, sizeof(rhdr));
        if (rhdr.payloadBytes > 0 &&
            !readPipeExactMpi(outPipe[0], resBuf.data() + sizeof(rhdr), static_cast<size_t>(rhdr.payloadBytes))) {
            throw std::runtime_error("Failed reading Dist-BAR result payload from helper worker");
        }
        auto zResBlob = compressBarBlobZstd(resBuf.data(), resBuf.size());
        broker.sendBarBlob(ownerRank, chRes, zResBlob.data(), zResBlob.size());
    }

    ::close(inPipe[1]);
    ::close(outPipe[0]);
    errThread.join();
    int rc = child.waitExit();
    std::error_code ec;
    fs::remove(cfgPath, ec);
    if (rc != 0) {
        throw std::runtime_error("BAR helper worker failed (rc=" + std::to_string(rc) + "):\n" + errBytes);
    }
}

/* Unified Elastic + Just-In-Time (Late-Binding) Dist-BAR execution of `rabbit-consolidated` via Zygote!
 * - CAF runs pinned to NUMA-0 (when multi-NUMA) with live lease auto-bumping to full NUMA-0 cores as soon as
 *   local LASTZ goes idle; zero remote helper ranks are held idle during CAF.
 * - Right when CAF finishes and BAR is about to begin ('B' handshake), requests Dist-BAR helpers from
 *   Coordinator, expands owner out of NUMA-0 pin to full node cores, and streams BAR tasks over ZSTD-1.
 * - Right when BAR finishes (before Reference + c2h), sends EOF to helpers so they return to LASTZ immediately! */
static std::string runUnifiedConsolidatedZygote(const std::vector<std::string> &consCmd,
                                                const std::string &cwd,
                                                const std::string &cfgXml,
                                                uint32_t ancIdx,
                                                int selfRank,
                                                bool canDistBar,
                                                uint32_t maxBarHelpers,
                                                int availPeers,
                                                const MpiRankCpuTopology &topo,
                                                int maxConsCores,
                                                RankAlignEngine &alignEngine,
                                                MpiCommBroker &broker,
                                                bool overlapWithAlign,
                                                const std::function<void()> &onEarlyRef,
                                                size_t &outTeamSize) {
    outTeamSize = 1u;
    int notifyPipe[2]    = {-1, -1};
    int ackPipe[2]       = {-1, -1};
    int refPipe[2]       = {-1, -1};
    int errPipe[2]       = {-1, -1};
    int coordToParent[2] = {-1, -1};
    int parentToCoord[2] = {-1, -1};

    if (::pipe2(errPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(errPipe) failed");
    const bool enableDistBar = canDistBar && (availPeers >= 1) && (maxBarHelpers >= 1u);
    const bool numaLocalCaf  = topo.hasMultiNumaCaf();
    const std::vector<int> cafPin = numaLocalCaf ? topo.cafPinCpus() : topo.physCpus;
    const int cafCap         = std::max(1, std::min(maxConsCores, static_cast<int>(cafPin.size())));
    const bool useHandshake  = enableDistBar || (overlapWithAlign && (topo.numPhys >= 4)) || numaLocalCaf;

    auto closeIfOpen = [](int &fd) {
        if (fd >= 0) { ::close(fd); fd = -1; }
    };

    if (useHandshake) {
        if (::pipe2(notifyPipe, O_CLOEXEC) != 0 || ::pipe2(ackPipe, O_CLOEXEC) != 0) {
            closeIfOpen(errPipe[0]); closeIfOpen(errPipe[1]);
            throw std::runtime_error("pipe2(handshake) failed");
        }
    }
    if (enableDistBar) {
        if (::pipe2(coordToParent, O_CLOEXEC) != 0 || ::pipe2(parentToCoord, O_CLOEXEC) != 0) {
            closeIfOpen(errPipe[0]); closeIfOpen(errPipe[1]);
            closeIfOpen(notifyPipe[0]); closeIfOpen(notifyPipe[1]);
            closeIfOpen(ackPipe[0]); closeIfOpen(ackPipe[1]);
            throw std::runtime_error("pipe2(distbar) failed");
        }
    }
    bool useRefPipe = static_cast<bool>(onEarlyRef);
    if (useRefPipe && ::pipe2(refPipe, O_CLOEXEC) != 0) useRefPipe = false;

    const int physGrant = std::max(1, std::min(maxConsCores, topo.numPhys));
    int leaseFd = -1;
    RcConsLiveLeaseWire *leasePtr = nullptr;
    if (useHandshake) {
        leaseFd = createUnlinkedShmFd(4096, "cons_lease");
        if (leaseFd >= 0) {
            void *mp = ::mmap(nullptr, 4096, PROT_READ | PROT_WRITE, MAP_SHARED, leaseFd, 0);
            if (mp != MAP_FAILED) {
                leasePtr = static_cast<RcConsLiveLeaseWire *>(mp);
                *leasePtr = RcConsLiveLeaseWire{};
                const bool idleNow = alignEngine.isAlignIdle();
                const int initT = (!overlapWithAlign || idleNow) ? cafCap : std::max(1, std::min(8, cafCap));
                writeLiveLease(leasePtr, initT, numaLocalCaf ? cafPin : std::vector<int>{},
                               physGrant, topo.physCpus);
            } else {
                closeIfOpen(leaseFd);
            }
        }
    }

    if (leasePtr && overlapWithAlign) {
        alignEngine.setIdleCallback([leasePtr, cafCap, numaLocalCaf, cafPin, physGrant, &topo]() {
            writeLiveLease(leasePtr, cafCap, numaLocalCaf ? cafPin : std::vector<int>{},
                           physGrant, topo.physCpus);
        });
    }

    std::vector<std::pair<std::string, int>> passFds;
    if (useHandshake) {
        passFds.emplace_back("RC_CONS_BAR_NOTIFY_FD", notifyPipe[1]);
        passFds.emplace_back("RC_CONS_BAR_ACK_FD",    ackPipe[0]);
        if (leaseFd >= 0) passFds.emplace_back("RC_CONS_LEASE_FD", leaseFd);
    }
    if (enableDistBar) {
        passFds.emplace_back("RC_BAR_COORD_OUT_FD", coordToParent[1]);
        passFds.emplace_back("RC_BAR_COORD_IN_FD",  parentToCoord[0]);
    }
    if (useRefPipe) passFds.emplace_back("RC_CONS_REF_READY_FD", refPipe[1]);

    ZygoteAsyncChild child = ZygoteClient::spawnAsync(
        consCmd, cwd, {}, cafPin, -1, -1, errPipe[1], passFds);

    closeIfOpen(errPipe[1]);
    if (useHandshake)  { closeIfOpen(notifyPipe[1]); closeIfOpen(ackPipe[0]); }
    if (enableDistBar) { closeIfOpen(coordToParent[1]); closeIfOpen(parentToCoord[0]); }
    if (useRefPipe)    { closeIfOpen(refPipe[1]); }
    closeIfOpen(leaseFd);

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

    std::atomic<bool> barPausedByUs{false};
    std::string pipeErr;
    std::string bridgeErr;
    std::thread distBridgeThread;
    std::thread barWaiter;

    if (useHandshake) {
        barWaiter = std::thread([&]() {
            uint8_t tag = 0;
            if (readPipeExactMpi(notifyPipe[0], &tag, 1) && tag == static_cast<uint8_t>('B')) {
                alignEngine.waitUntilAlignIdleForBar();
                barPausedByUs.store(true, std::memory_order_release);

                std::vector<int> barTeam = {selfRank};
                if (enableDistBar && !broker.isAborted()) {
                    RcCtrlMsg req{};
                    req.type = kCtrlReqBarHelpers;
                    req.a    = ancIdx;
                    req.b    = static_cast<uint32_t>(std::min<int>(availPeers, static_cast<int>(maxBarHelpers)));
                    broker.sendCtrl(req);
                    auto helpers = broker.recvBarGrantTeam();
                    for (int h : helpers) barTeam.push_back(h);
                }
                outTeamSize = barTeam.size();

                if (barTeam.size() >= 2u) {
                    const uint64_t chCfg  = (static_cast<uint64_t>(ancIdx) << 8) | 1ULL;
                    const uint64_t chTask = (static_cast<uint64_t>(ancIdx) << 8) | 2ULL;
                    const uint64_t chRes  = (static_cast<uint64_t>(ancIdx) << 8) | 3ULL;

                    for (size_t sl = 1; sl < barTeam.size(); ++sl) {
                        broker.sendBarBlob(barTeam[sl], chCfg, cfgXml.data(), cfgXml.size());
                    }

                    const int c2pFd = coordToParent[0];
                    const int p2cFd = parentToCoord[1];
                    coordToParent[0] = -1;
                    parentToCoord[1] = -1;

                    distBridgeThread = std::thread([teamRanks = barTeam, chTask, chRes, c2pFd, p2cFd,
                                                    &broker, &pipeErr, &bridgeErr]() {
                        const size_t nHelpers = teamRanks.size() - 1u;
                        std::unordered_map<int, size_t> rankToSlot;
                        rankToSlot.reserve(nHelpers * 2u + 1u);
                        std::deque<size_t> availSlotQ;
                        for (int depth = 0; depth < 2; ++depth) {
                            for (size_t sl = 1; sl < teamRanks.size(); ++sl) {
                                if (depth == 0) rankToSlot[teamRanks[sl]] = sl;
                                availSlotQ.push_back(sl);
                            }
                        }

                        std::mutex bridgeMtx;
                        std::condition_variable bridgeCv;
                        int64_t waveInFlight = 0;
                        int64_t pendingRecvs = 0;
                        bool    eofFromPipe  = false;

                        std::thread mpiToPipe([&]() {
                            try {
                                for (;;) {
                                    {
                                        std::unique_lock<std::mutex> lk(bridgeMtx);
                                        bridgeCv.wait(lk, [&]() {
                                            return pendingRecvs > 0 || eofFromPipe || broker.isAborted();
                                        });
                                        if (pendingRecvs == 0 && (eofFromPipe || broker.isAborted())) break;
                                    }
                                    auto [srcRank, zblob] = broker.recvAnyBarBlob(chRes);
                                    if (zblob.empty()) {
                                        if (broker.isAborted()) break;
                                        throw std::runtime_error("Empty Dist-BAR result blob from rank " + std::to_string(srcRank));
                                    }
                                    auto raw = decompressBarBlobZstd(zblob);
                                    if (raw.size() < sizeof(RcBarWireFrameHdr)) {
                                        throw std::runtime_error("Truncated Dist-BAR result blob from rank " + std::to_string(srcRank));
                                    }
                                    if (!writePipeExactMpi(p2cFd, raw.data(), raw.size())) {
                                        throw std::runtime_error("Failed writing Dist-BAR result to consolidated");
                                    }
                                    {
                                        std::lock_guard<std::mutex> lk(bridgeMtx);
                                        auto itSl = rankToSlot.find(srcRank);
                                        if (itSl != rankToSlot.end()) availSlotQ.push_back(itSl->second);
                                        if (pendingRecvs > 0) --pendingRecvs;
                                        if (waveInFlight > 0) --waveInFlight;
                                        bridgeCv.notify_all();
                                    }
                                }
                            } catch (const std::exception &e) {
                                std::lock_guard<std::mutex> lk(bridgeMtx);
                                if (bridgeErr.empty()) bridgeErr = e.what();
                                eofFromPipe = true;
                                bridgeCv.notify_all();
                            }
                        });

                        try {
                            std::vector<uint8_t> buf;
                            for (;;) {
                                RcBarWireFrameHdr fhdr{};
                                if (!readPipeExactMpi(c2pFd, &fhdr, sizeof(fhdr))) break;
                                if (fhdr.destSlot == 0 && fhdr.nSubTasks == 0 && fhdr.payloadBytes == 0) break;

                                if (fhdr.destSlot == 0xFFFFFFFFu) {
                                    std::unique_lock<std::mutex> lk(bridgeMtx);
                                    bridgeCv.wait(lk, [&]() {
                                        return waveInFlight == 0 || !bridgeErr.empty() || broker.isAborted();
                                    });
                                    if (!bridgeErr.empty()) throw std::runtime_error(bridgeErr);
                                    continue;
                                }

                                buf.resize(sizeof(RcBarWireFrameHdr) + static_cast<size_t>(fhdr.payloadBytes));
                                std::memcpy(buf.data(), &fhdr, sizeof(fhdr));
                                if (fhdr.payloadBytes > 0 &&
                                    !readPipeExactMpi(c2pFd, buf.data() + sizeof(fhdr), static_cast<size_t>(fhdr.payloadBytes))) {
                                    throw std::runtime_error("Truncated Dist-BAR task payload from consolidated");
                                }

                                size_t chosenSlot = 1u;
                                {
                                    std::unique_lock<std::mutex> lk(bridgeMtx);
                                    bridgeCv.wait(lk, [&]() {
                                        return !availSlotQ.empty() || !bridgeErr.empty() || broker.isAborted();
                                    });
                                    if (!bridgeErr.empty()) throw std::runtime_error(bridgeErr);
                                    if (broker.isAborted()) break;
                                    if (fhdr.destSlot == 0xFFFFFFFEu) {
                                        chosenSlot = availSlotQ.front();
                                        availSlotQ.pop_front();
                                    } else {
                                        chosenSlot = std::min<size_t>(static_cast<size_t>(fhdr.destSlot), nHelpers);
                                        auto it = std::find(availSlotQ.begin(), availSlotQ.end(), chosenSlot);
                                        if (it != availSlotQ.end()) availSlotQ.erase(it);
                                        else if (!availSlotQ.empty()) { chosenSlot = availSlotQ.front(); availSlotQ.pop_front(); }
                                    }
                                    ++waveInFlight;
                                    ++pendingRecvs;
                                    bridgeCv.notify_all();
                                }

                                auto zblob = compressBarBlobZstd(buf.data(), buf.size());
                                broker.sendBarBlob(teamRanks[chosenSlot], chTask, zblob.data(), zblob.size());
                            }
                        } catch (const std::exception &e) {
                            pipeErr = e.what();
                        }

                        {
                            std::unique_lock<std::mutex> lk(bridgeMtx);
                            if (pipeErr.empty() && bridgeErr.empty() && !broker.isAborted()) {
                                bridgeCv.wait(lk, [&]() { return waveInFlight == 0 || !bridgeErr.empty() || broker.isAborted(); });
                            }
                            eofFromPipe = true;
                            bridgeCv.notify_all();
                        }
                        if (mpiToPipe.joinable()) mpiToPipe.join();

                        RcBarWireFrameHdr eofHdr{0u, 0u, 0ULL};
                        auto zEof = compressBarBlobZstd(reinterpret_cast<const uint8_t *>(&eofHdr), sizeof(eofHdr));
                        for (size_t sl = 1; sl < teamRanks.size(); ++sl) {
                            broker.sendBarBlob(teamRanks[sl], chTask, zEof.data(), zEof.size());
                        }
                        ::close(c2pFd);
                        ::close(p2cFd);
                    });
                } else if (enableDistBar) {
                    closeIfOpen(coordToParent[0]);
                    closeIfOpen(parentToCoord[1]);
                }

                const bool allowSmtBar = isSmtOptInMpi("RC_BAR_SMT");
                const bool useSmtBar   = allowSmtBar &&
                                         (topo.hwSmtCpus.size() > topo.physCpus.size()) &&
                                         (topo.hwSmtCpus.size() <= 256u);

                RcConsBarGrantWire grant{};
                const int barGrant = useSmtBar ? std::min<int>(256, static_cast<int>(topo.hwSmtCpus.size())) : physGrant;
                grant.granted_threads = barGrant;
                const auto &barCpus   = useSmtBar ? topo.hwSmtCpus : topo.physCpus;
                grant.num_cpus        = std::min<int>(256, static_cast<int>(barCpus.size()));
                for (int i = 0; i < grant.num_cpus; ++i) grant.cpus[i] = barCpus[static_cast<size_t>(i)];

                grant.post_threads  = physGrant;
                grant.post_num_cpus = std::min<int>(256, static_cast<int>(topo.physCpus.size()));
                for (int i = 0; i < grant.post_num_cpus; ++i) grant.post_cpus[i] = topo.physCpus[static_cast<size_t>(i)];
                grant.bar_team_size = static_cast<int32_t>(barTeam.size());
                (void)writePipeExactMpi(ackPipe[1], &grant, sizeof(grant));
            } else if (enableDistBar) {
                closeIfOpen(coordToParent[0]);
                closeIfOpen(parentToCoord[1]);
            }
            closeIfOpen(notifyPipe[0]);
            closeIfOpen(ackPipe[1]);
        });
    }

    std::thread refWatcher;
    if (useRefPipe) {
        refWatcher = std::thread([fd = refPipe[0], onEarlyRef]() {
            uint8_t tag = 0;
            if (readPipeExactMpi(fd, &tag, 1) && tag == static_cast<uint8_t>('R')) {
                /* Reference finished -> immediately publish .ref.fa so ALL OTHER W-1 nodes start parent LASTZ!
                 * Keep THIS rank's alignEngine paused until consolidated exits (~10-15s) so 48T OpenMP c2h
                 * never collides with 48T LASTZ on the same physical cores! */
                onEarlyRef();
            }
            ::close(fd);
        });
    }

    errThread.join();
    if (barWaiter.joinable())        barWaiter.join();
    if (distBridgeThread.joinable()) distBridgeThread.join();
    if (refWatcher.joinable())       refWatcher.join();
    alignEngine.setIdleCallback({});
    if (barPausedByUs.exchange(false, std::memory_order_acq_rel)) {
        alignEngine.setBarPause(false);
    }
    closeIfOpen(coordToParent[0]);
    closeIfOpen(parentToCoord[1]);
    if (leasePtr) (void)::munmap(leasePtr, 4096);

    int rc = child.waitExit();
    if (!pipeErr.empty()) throw std::runtime_error(pipeErr);
    if (!bridgeErr.empty()) throw std::runtime_error(bridgeErr);
    if (rc != 0) {
        throw std::runtime_error("rabbit-consolidated failed (rc=" + std::to_string(rc) + "):\n" + errBytes);
    }
    return errBytes;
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
                char a = static_cast<char>(std::toupper(static_cast<unsigned char>(curSeq[i])));
                char b = static_cast<char>(std::toupper(static_cast<unsigned char>(unpacked[i])));
                if (a != b) {
                    throw std::runtime_error("HAL DNA mismatch on " + evName + "." + curName +
                                             " at pos " + std::to_string(i));
                }
            }
            ++checkedSeqs;
        };

        while (std::getline(ifs, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                verifyOne();
                size_t ws = line.find_first_of(" \t", 1);
                std::string h = (ws == std::string::npos) ? line.substr(1) : line.substr(1, ws - 1);
                size_t bar = h.find('|');
                curName = (h.rfind("id=", 0) == 0 && bar != std::string::npos) ? h.substr(bar + 1) : h;
                curSeq.clear();
            } else {
                curSeq += line;
            }
        }
        verifyOne();
        if (checkedSeqs != cg.sequences.size()) {
            throw std::runtime_error("HAL sequence count mismatch for " + evName);
        }
        std::vector<uint8_t>().swap(aln.genomes[static_cast<size_t>(gIdx)].dnaPacked);
        aln.genomes[static_cast<size_t>(gIdx)].dnaLoaded = false;
    }
}

/* Data passed from alignThread -> consThread locally when executing a Level-1 Clade-Sticky ancestor! */
struct LocalLevel1ConsJob {
    uint32_t                                     ancIdx = 0;
    uint32_t                                     chunkPairsAligned = 0;
    std::vector<std::string>                     ingroupPairPafs;
    std::vector<std::vector<std::string>>        ogStagePafs;
    std::unordered_map<std::string, std::string> effectiveIngroupFasta;
    fs::path                                     localUnmaskDir;
};

} // namespace

EngineRunStats executeMpiProgressiveWorkflow(MpiTransport &mpi,
                                             const MpiEngineOptions &mopts,
                                             const EngineBinPaths &bins) {
    ::signal(SIGPIPE, SIG_IGN);
    const auto &opts = mopts.base;
    const double tStart = nowSec();
    EngineRunStats stats{};

    const int W             = mpi.world_size();
    const int R             = mpi.rank();
    const int nodeLocalRank = mpi.node_local_rank();
    const int nodeLocalSize = mpi.node_local_size();

    const int nodeCores = (opts.maxCores > 0)
        ? opts.maxCores
        : std::max(1, static_cast<int>(std::thread::hardware_concurrency()));

    /* Phase 1.1: Dedicated Coordinator (`--dedicatedCoord` or W >= 256 auto) & Rank 0 dedicated broker core (W >= 32) */
    bool dedicatedCoord = false;
    if (W >= 2) {
        if (mopts.dedicatedCoord) {
            dedicatedCoord = true;
        } else if (const char *dcEnv = std::getenv("RC_MPI_DEDICATED_COORD"); dcEnv && dcEnv[0] != '\0') {
            dedicatedCoord = (std::atoi(dcEnv) != 0);
        } else if (W >= 256) {
            dedicatedCoord = true;
        }
    }
    bool reserveBrokerCore = false;
    if (R == 0 && !dedicatedCoord && W >= 2) {
        if (const char *bcEnv = std::getenv("RC_MPI_BROKER_DEDICATED_CORE"); bcEnv && bcEnv[0] != '\0') {
            reserveBrokerCore = (std::atoi(bcEnv) != 0);
        } else {
            reserveBrokerCore = (W >= 32);
        }
    }

    const MpiRankCpuTopology topo = discoverRankTopology(nodeLocalRank, nodeLocalSize, nodeCores, reserveBrokerCore);
    const int effNodeCores = std::max(1, std::min(nodeCores, topo.nodePhysCores));
    const int maxConsCores = (opts.consCores > 0) ? std::min(opts.consCores, effNodeCores) : effNodeCores;
    const int rankConsCap  = std::max(1, std::min(maxConsCores, topo.numPhys));
    const uint64_t nodeMemGiB = queryMemTotalGiB();

    /* 1. Deterministic config & O(N log N) B10K-ready progressive tree plan independently on all ranks */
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

    /* Deterministic LPT-sorted leaf list (identical across all W ranks!) */
    struct LeafMeta {
        std::string eventName;
        std::string srcPath;
        uint64_t    srcSize = 0;
    };
    std::vector<LeafMeta> orderedLeaves;
    orderedLeaves.reserve(plan.inputSeqMap.size());
    uint64_t approxInputBytes = 0;
    bool anyGzipInput = false;
    for (const auto &kv : plan.inputSeqMap) {
        std::error_code ec;
        uint64_t sz = fs::is_regular_file(kv.second, ec) ? fs::file_size(kv.second, ec) : 0ULL;
        approxInputBytes += sz;
        if (kv.second.size() >= 3 && kv.second.compare(kv.second.size() - 3, 3, ".gz") == 0) anyGzipInput = true;
        orderedLeaves.push_back({kv.first, kv.second, sz});
    }
    std::sort(orderedLeaves.begin(), orderedLeaves.end(), [](const LeafMeta &a, const LeafMeta &b) {
        if (a.srcSize != b.srcSize) return a.srcSize > b.srcSize;
        return a.eventName < b.eventName;
    });

    std::vector<std::pair<std::string, uint64_t>> leafCoordPairs;
    leafCoordPairs.reserve(orderedLeaves.size());
    std::unordered_set<std::string> isLeafSet;
    for (const auto &lf : orderedLeaves) {
        leafCoordPairs.emplace_back(lf.eventName, lf.srcSize);
        isLeafSet.insert(lf.eventName);
    }

    const std::string effectiveShardDir = !mopts.shardSubtreesDir.empty() ? mopts.shardSubtreesDir : opts.shardSubtreesDir;
    const bool wantMonolithicHal = !opts.noMonolithicHal && !opts.outputHalPath.empty() &&
                                   (effectiveShardDir.empty() || opts.outputHalPath != effectiveShardDir);
    const size_t nAnc = plan.subproblemsPostOrder.size();
    const bool useBucketedShards = (nAnc > 512u);

    /* 2. Establish ONE shared cluster working/checkpoint directory (zero N_nodes redundant FASTA copies!) */
    std::string sharedRootStr;
    if (R == 0) {
        uint64_t jobUid = static_cast<uint64_t>(::getpid()) * 1000000ULL +
                          static_cast<uint64_t>(tStart * 1000.0) % 1000000ULL;
        fs::path baseDir;
        if (!opts.workDir.empty()) {
            baseDir = fs::path(opts.workDir);
        } else if (const char *envShared = std::getenv("RC_MPI_SHARED_WORKDIR"); envShared && envShared[0] != '\0') {
            /* Phase 1.2: Burst Buffer / NVMe aggregation layer override */
            baseDir = fs::path(envShared);
        } else if (mpi.num_nodes() == 1) {
            struct statvfs shmVfs{};
            bool okShm = false;
            if (!mopts.resume && ::statvfs("/dev/shm", &shmVfs) == 0) {
                uint64_t freeB = static_cast<uint64_t>(shmVfs.f_bavail) * static_cast<uint64_t>(shmVfs.f_frsize);
                const uint64_t mul = anyGzipInput ? 48ULL : 16ULL;
                if (freeB > std::max<uint64_t>(8ULL << 30, approxInputBytes * mul)) okShm = true;
            }
            baseDir = okShm ? fs::path("/dev/shm") : fs::temp_directory_path();
        } else if (!effectiveShardDir.empty()) {
            baseDir = fs::path(effectiveShardDir).parent_path();
            if (baseDir.empty()) baseDir = ".";
        } else if (!opts.outputHalPath.empty()) {
            baseDir = fs::path(opts.outputHalPath).parent_path();
            if (baseDir.empty()) baseDir = ".";
        } else {
            baseDir = fs::current_path();
        }

        fs::path root = mopts.resume
                            ? (baseDir / "rc_dist_resume")
                            : (baseDir / ("rc_mpi_" + std::to_string(jobUid)));
        fs::create_directories(root / "seqs");
        fs::create_directories(root / "paf");
        fs::create_directories(root / "ckpt");
        fs::create_directories(root / "c2h");
        fs::create_directories(root / "tmp");
        if (!effectiveShardDir.empty()) fs::create_directories(effectiveShardDir);

        /* Phase 1.2: Non-fatal Lustre directory striping via Pre-MPI Zygote (zero post-MPI fork!) */
        const char *stripeEnv = std::getenv("RC_MPI_LUSTRE_STRIPE");
        const bool wantStripe = (stripeEnv && stripeEnv[0] != '\0') ? (std::atoi(stripeEnv) != 0) : (mpi.num_nodes() >= 2);
        if (wantStripe) {
            tryApplyLustreStripeZygote(root / "paf", 1, "");
            tryApplyLustreStripeZygote(root / "seqs", 4, "4M");
            tryApplyLustreStripeZygote(root / "c2h", 4, "4M");
            if (!effectiveShardDir.empty()) tryApplyLustreStripeZygote(fs::path(effectiveShardDir), 4, "4M");
        }
        sharedRootStr = root.string();
    }
    mpi.bcast_string(0, sharedRootStr);
    const fs::path sharedWorkRoot(sharedRootStr);

    /*
     * Phase 0.2: Auto-select node-local `/dev/shm` for rank-private scratch (`rankLocalTmp`) so
     * heavy `consolidated` PAF/c2h/ref writes run at RAM speed (~10-20s vs 110-190s on Lustre)
     * and never create MDS storms across 1,000 nodes; only final artifacts are atomically published
     * to `sharedWorkRoot`. RAII guard guarantees zero `/dev/shm/rc_*` residue even on error.
     */
    auto selectRankLocalTmp = [&]() -> std::pair<fs::path, bool> {
        const std::string tag = "rc_mpi_tmp_" + std::to_string(static_cast<unsigned long>(::getuid())) +
                                "_" + std::to_string(static_cast<unsigned long>(::getpid())) +
                                "_r" + std::to_string(R);
        if (const char *envTmp = std::getenv("RC_MPI_LOCAL_TMP"); envTmp && envTmp[0] != '\0') {
            std::error_code ec;
            fs::path p = fs::path(envTmp) / tag;
            fs::create_directories(p, ec);
            if (!ec) return {p, true};
        }
        struct statvfs sv{};
        if (::statvfs("/dev/shm", &sv) == 0) {
            const uint64_t shmFree = static_cast<uint64_t>(sv.f_bavail) * static_cast<uint64_t>(sv.f_frsize);
            const uint64_t perRankFree = shmFree / static_cast<uint64_t>(std::max(1, nodeLocalSize));
            if (perRankFree >= (8ULL << 30)) {
                std::error_code ec;
                fs::path p = fs::path("/dev/shm") / tag;
                fs::create_directories(p, ec);
                if (!ec) return {p, true};
            }
        }
        if (const char *sysTmp = std::getenv("TMPDIR"); sysTmp && sysTmp[0] != '\0') {
            std::error_code ec;
            fs::path p = fs::path(sysTmp) / tag;
            fs::create_directories(p, ec);
            if (!ec) return {p, true};
        }
        fs::path fallback = sharedWorkRoot / "tmp" / ("r" + std::to_string(R));
        fs::create_directories(fallback);
        return {fallback, false};
    };

    auto [rankLocalTmp, rankTmpIsLocal] = selectRankLocalTmp();
    ScopedDirCleanup localTmpGuard(rankLocalTmp, true);
    mpi.barrier();

    /* Deterministic 256-bucket path helpers (O(1) MDS directory sizes even at 10,000 genomes!) */
    auto seqPathOf = [&](const std::string &ev) -> fs::path {
        return sharedWorkRoot / "seqs" / eventBucketHex(ev) / (ev + ".fa");
    };
    auto seqMetaPathOf = [&](const std::string &ev) -> fs::path {
        return sharedWorkRoot / "seqs" / eventBucketHex(ev) / (ev + ".chunks");
    };
    auto pafAncDirOf = [&](const std::string &anc) -> fs::path {
        return sharedWorkRoot / "paf" / eventBucketHex(anc) / anc;
    };
    auto c2hPathOf = [&](const std::string &anc) -> fs::path {
        return sharedWorkRoot / "c2h" / eventBucketHex(anc) / (anc + ".c2h");
    };
    auto c2hFaPathOf = [&](const std::string &anc) -> fs::path {
        return sharedWorkRoot / "c2h" / eventBucketHex(anc) / (anc + ".c2h.fa");
    };
    auto ckptPathOf = [&](const std::string &anc) -> fs::path {
        return sharedWorkRoot / "ckpt" / eventBucketHex(anc) / (anc + ".done");
    };
    const fs::path monoShardDir = !effectiveShardDir.empty()
                                      ? fs::path(effectiveShardDir)
                                      : (sharedWorkRoot / "mono_shards");
    auto shardRelFileOf = [&](const std::string &anc) -> std::string {
        return useBucketedShards ? (eventBucketHex(anc) + "/" + anc + ".chal") : (anc + ".chal");
    };
    auto shardFullPathOf = [&](const std::string &anc) -> fs::path {
        return fs::path(effectiveShardDir) / shardRelFileOf(anc);
    };
    auto monoShardPathOf = [&](const std::string &anc) -> fs::path {
        return monoShardDir / shardRelFileOf(anc);
    };
    auto pairBatchPafPath = [&](const std::string &anc, bool isIg, uint32_t slotIdx, uint32_t stage, uint32_t ord) -> fs::path {
        std::string fn = (isIg ? "ig_" : "og_") + std::to_string(slotIdx) + "_s" + std::to_string(stage) +
                         "_b" + std::to_string(ord) + ".paf.zst";
        return pafAncDirOf(anc) / fn;
    };
    auto ogStageMergedPath = [&](const std::string &anc, uint32_t ogSlot, uint32_t stage) -> fs::path {
        return pafAncDirOf(anc) / ("og_merged_" + std::to_string(ogSlot) + "_s" + std::to_string(stage) + ".paf.zst");
    };
    auto ogSubseqPath = [&](const std::string &anc, uint32_t ogSlot, uint32_t stage) -> fs::path {
        return pafAncDirOf(anc) / ("subseq_" + std::to_string(ogSlot) + "_s" + std::to_string(stage) + ".fa");
    };
    auto unmaskFaPathOf = [&](const std::string &anc, const std::string &igName) -> fs::path {
        return pafAncDirOf(anc) / ("unmask_" + igName + ".fa");
    };

    /* Event-ID <-> Event-Name lookup built identically on all ranks */
    std::vector<std::string> allEventNames;
    allEventNames.reserve(orderedLeaves.size() + nAnc);
    for (const auto &lf : orderedLeaves) allEventNames.push_back(lf.eventName);
    for (const auto &sp : plan.subproblemsPostOrder) allEventNames.push_back(sp.eventName);

    std::unordered_map<std::string, int32_t> staticConsumerCount;
    for (const auto &sp : plan.subproblemsPostOrder) {
        std::set<std::string> uniq;
        for (const auto &ig : sp.ingroups) uniq.insert(ig);
        for (const auto &og : sp.outgroups) uniq.insert(og);
        for (const auto &ev : uniq) ++staticConsumerCount[ev];
    }

    /* 3. Initialize B10K Two-Level Asynchronous DAG Coordinator on Rank 0 (+ optional --resume scan!) */
    std::unique_ptr<B10kDagCoordinator> coord;
    const bool forceDistBar = (std::getenv("RC_MPI_DIST_BAR") != nullptr && std::getenv("RC_MPI_DIST_BAR")[0] == '1');
    const bool forceLevel1  = (std::getenv("RC_MPI_FORCE_L1") != nullptr && std::getenv("RC_MPI_FORCE_L1")[0] == '1');
    const bool forceLevel2  = (std::getenv("RC_MPI_FORCE_L2") != nullptr && std::getenv("RC_MPI_FORCE_L2")[0] == '1');
    const bool needUnmask   = (config.unmaskAction != "none" && !config.unmaskAction.empty());
    uint32_t maxBarHelpers  = 32u;
    if (const char *bhEnv = std::getenv("RC_MPI_DIST_BAR_MAX_HELPERS"); bhEnv && bhEnv[0] != '\0') {
        maxBarHelpers = static_cast<uint32_t>(std::clamp<int>(std::atoi(bhEnv), 1, static_cast<int>(kMaxBarHelpers)));
    }

    if (R == 0) {
        coord = std::make_unique<B10kDagCoordinator>();
        B10kCoordConfig ccfg;
        ccfg.worldSize       = W;
        ccfg.trimIngroups    = config.trimIngroups;
        ccfg.needUnmask      = needUnmask;
        ccfg.allowLevel1     = true;
        ccfg.forceLevel1     = forceLevel1;
        ccfg.forceLevel2     = forceLevel2;
        ccfg.forceDistBar    = forceDistBar;
        ccfg.allowOppDistBar = (W >= 2);
        ccfg.dedicatedCoord  = dedicatedCoord;
        ccfg.maxBarHelpers   = maxBarHelpers;
        if (const char *mcEnv = std::getenv("RC_MPI_MAX_CONS_PER_NODE"); mcEnv && mcEnv[0] != '\0') {
            int v = std::atoi(mcEnv);
            if (v > 0) ccfg.maxConsPerNode = static_cast<uint32_t>(v);
        }
        if (const char *cmEnv = std::getenv("RC_MPI_CONS_MEM_GIB"); cmEnv && cmEnv[0] != '\0') {
            int v = std::atoi(cmEnv);
            if (v > 0) ccfg.consMemSlotGiB = static_cast<uint32_t>(v);
        }
        if (const char *saEnv = std::getenv("RC_MPI_STOP_AFTER_ANC")) {
            ccfg.stopAfterAnc = static_cast<uint32_t>(std::max(0, std::atoi(saEnv)));
        }
        coord->init(plan, leafCoordPairs, ccfg);

        if (mopts.resume) {
            /* Scan committed leaves & ancestors atomically for instant checkpoint resume! */
            for (uint32_t li = 0; li < orderedLeaves.size(); ++li) {
                const std::string &ev = orderedLeaves[li].eventName;
                std::error_code ec;
                if (fs::is_regular_file(seqPathOf(ev), ec) && fs::is_regular_file(seqMetaPathOf(ev), ec)) {
                    std::ifstream mfs(seqMetaPathOf(ev));
                    uint32_t nCh = 0;
                    if (mfs >> nCh && nCh > 0) {
                        coord->markResumedLeaf(li, nCh);
                    }
                }
            }
            /* Two-pass checkpoint validation: an ancestor is resumable iff its .done + artifacts exist
             * AND (either its .ref.fa still exists on disk OR every downstream consumer is ALSO resumable). */
            std::vector<bool> ancResumable(nAnc, false);
            std::vector<uint32_t> ancRefChunks(nAnc, 1u);
            for (uint32_t ai = 0; ai < nAnc; ++ai) {
                const auto &sp = plan.subproblemsPostOrder[ai];
                std::error_code ec;
                if (!fs::is_regular_file(ckptPathOf(sp.eventName), ec)) continue;
                bool ok = true;
                if (!effectiveShardDir.empty() && !fs::is_regular_file(shardFullPathOf(sp.eventName), ec)) ok = false;
                if (wantMonolithicHal) {
                    const bool hasMonoShard = fs::is_regular_file(monoShardPathOf(sp.eventName), ec);
                    const bool hasLegacyC2h = fs::is_regular_file(c2hPathOf(sp.eventName), ec) &&
                                              fs::is_regular_file(c2hFaPathOf(sp.eventName), ec);
                    if (!hasMonoShard && !hasLegacyC2h) ok = false;
                }
                uint32_t refChunks = 1u;
                {
                    std::ifstream cfs(ckptPathOf(sp.eventName));
                    uint32_t tmpCh = 0;
                    if (cfs >> tmpCh && tmpCh > 0) refChunks = tmpCh;
                }
                ancResumable[ai] = ok;
                ancRefChunks[ai] = refChunks;
            }
            /* Fixed-point propagation in O(N) using reverse ancestor consumer adjacency list! */
            std::unordered_map<std::string, uint32_t> ancNameToIdx;
            ancNameToIdx.reserve(nAnc * 2u);
            for (uint32_t ai = 0; ai < nAnc; ++ai) ancNameToIdx[plan.subproblemsPostOrder[ai].eventName] = ai;
            std::vector<std::vector<uint32_t>> ancConsumers(nAnc);
            for (uint32_t aj = 0; aj < nAnc; ++aj) {
                const auto &sp2 = plan.subproblemsPostOrder[aj];
                for (const auto &ig : sp2.ingroups) {
                    auto it = ancNameToIdx.find(ig);
                    if (it != ancNameToIdx.end()) ancConsumers[it->second].push_back(aj);
                }
                for (const auto &og : sp2.outgroups) {
                    auto it = ancNameToIdx.find(og);
                    if (it != ancNameToIdx.end()) ancConsumers[it->second].push_back(aj);
                }
            }
            std::deque<uint32_t> invQ;
            for (uint32_t ai = 0; ai < nAnc; ++ai) {
                if (!ancResumable[ai]) continue;
                std::error_code ec;
                if (fs::is_regular_file(seqPathOf(plan.subproblemsPostOrder[ai].eventName), ec)) continue;
                for (uint32_t aj : ancConsumers[ai]) {
                    if (!ancResumable[aj]) {
                        ancResumable[ai] = false;
                        invQ.push_back(ai);
                        break;
                    }
                }
            }
            while (!invQ.empty()) {
                uint32_t bad = invQ.front();
                invQ.pop_front();
                const auto &spBad = plan.subproblemsPostOrder[bad];
                auto checkDep = [&](const std::string &depName) {
                    auto it = ancNameToIdx.find(depName);
                    if (it == ancNameToIdx.end()) return;
                    uint32_t depAi = it->second;
                    if (!ancResumable[depAi]) return;
                    std::error_code ec;
                    if (!fs::is_regular_file(seqPathOf(depName), ec)) {
                        ancResumable[depAi] = false;
                        invQ.push_back(depAi);
                    }
                };
                for (const auto &ig : spBad.ingroups) checkDep(ig);
                for (const auto &og : spBad.outgroups) checkDep(og);
            }
            for (uint32_t ai = 0; ai < nAnc; ++ai) {
                if (ancResumable[ai]) {
                    coord->markResumedAncestor(ai, ancRefChunks[ai], 0);
                }
            }
            /* Phase 3.2: Skip already-GC'd leaves whose consumers are ALL resumed so B10K resume
             * does not needlessly re-preprocess thousands of already-retired leaf genomes! */
            for (uint32_t li = 0; li < orderedLeaves.size(); ++li) {
                if (!coord->isEventReady(li) && coord->remainingConsumersOf(li) == 0 && !opts.validateHal) {
                    coord->markResumedLeaf(li, 1u);
                }
            }
            /* Phase 3.2: Purge stale partial crash artifacts from SIGKILL/node-failure runs:
             *  (a) Any `.tmp.` files in seqs/, c2h/, ckpt/, paf/, effectiveShardDir/, or outputHalPath;
             *  (b) Partial paf/<anc>/ shards, uncommitted earlyRef seqs/<anc>.fa, partial c2h/shard
             *      files belonging to NON-resumable ancestors. Resumable ancestors remain untouched. */
            auto purgeStaleTmp = [](const fs::path &dir, bool recursive) {
                std::error_code ec;
                if (!fs::exists(dir, ec)) return;
                auto checkEntry = [&](const fs::directory_entry &de) {
                    std::error_code iec;
                    if (!de.is_regular_file(iec)) return;
                    const std::string fn = de.path().filename().string();
                    if (fn.find(".tmp.") != std::string::npos) {
                        fs::remove(de.path(), iec);
                    }
                };
                if (recursive) {
                    for (const auto &de : fs::recursive_directory_iterator(dir, ec)) checkEntry(de);
                } else {
                    for (const auto &de : fs::directory_iterator(dir, ec)) checkEntry(de);
                }
            };
            purgeStaleTmp(sharedWorkRoot / "seqs", true);
            purgeStaleTmp(sharedWorkRoot / "c2h",  true);
            purgeStaleTmp(sharedWorkRoot / "ckpt", true);
            purgeStaleTmp(sharedWorkRoot / "paf",  true);
            purgeStaleTmp(monoShardDir, true);
            if (!effectiveShardDir.empty() && fs::path(effectiveShardDir) != monoShardDir) {
                purgeStaleTmp(fs::path(effectiveShardDir), true);
            }
            if (wantMonolithicHal && !opts.outputHalPath.empty()) {
                std::error_code ec;
                fs::path outHalP(opts.outputHalPath);
                if (outHalP.has_parent_path() && fs::exists(outHalP.parent_path(), ec)) {
                    const std::string prefix = outHalP.filename().string() + ".tmp.";
                    for (const auto &de : fs::directory_iterator(outHalP.parent_path(), ec)) {
                        std::error_code iec;
                        if (de.is_regular_file(iec) &&
                            de.path().filename().string().rfind(prefix, 0) == 0) {
                            fs::remove(de.path(), iec);
                        }
                    }
                }
            }
            for (uint32_t ai = 0; ai < nAnc; ++ai) {
                if (ancResumable[ai]) continue;
                const auto &sp = plan.subproblemsPostOrder[ai];
                std::error_code ec;
                fs::remove_all(pafAncDirOf(sp.eventName), ec);
                fs::remove(seqPathOf(sp.eventName), ec);
                fs::remove(seqMetaPathOf(sp.eventName), ec);
                fs::remove(c2hPathOf(sp.eventName), ec);
                fs::remove(c2hFaPathOf(sp.eventName), ec);
                fs::remove(ckptPathOf(sp.eventName), ec);
                fs::remove(monoShardPathOf(sp.eventName), ec);
                if (!effectiveShardDir.empty()) fs::remove(shardFullPathOf(sp.eventName), ec);
            }
        }
    }

    /* 4. Per-Rank Bounded O(1)-RAM Sequence LRU Cache & Multi-Slot LASTZ Engine */
    size_t seqCacheBudget = static_cast<size_t>(
        std::min<uint64_t>(16ULL << 30, std::max<uint64_t>(2ULL << 30, queryMemAvailableBytes() / (4ULL * static_cast<uint64_t>(std::max(1, nodeLocalSize))))));
    if (const char *envCap = std::getenv("RC_MPI_SEQ_CACHE_BYTES")) {
        uint64_t v = std::strtoull(envCap, nullptr, 10);
        if (v > 0) seqCacheBudget = static_cast<size_t>(v);
    } else if (const char *envShm = std::getenv("RC_MPI_SHM_BUDGET_BYTES")) {
        /* Honor legacy B10K tight-budget test env cleanly */
        uint64_t v = std::strtoull(envShm, nullptr, 10);
        if (v > 0) seqCacheBudget = std::max<size_t>(static_cast<size_t>(v), 64ULL << 20);
    }
    BoundedGenomeCache genomeCache(config.chunkSize, config.overlapSize, seqCacheBudget);

    const int alignMode = (config.leftAlign == "canonical")
                              ? RC_PAFFY_CANONICAL_ALIGN
                              : ((config.leftAlign == "left") ? RC_PAFFY_LEFT_ALIGN : RC_PAFFY_NO_ALIGN);
    RankAlignEngine alignEngine(topo, alignMode, /*disableCompanions=*/(dedicatedCoord && R == 0));

    /* Optional progress log writer */
    const bool consTimingOn = (std::getenv("RC_CONS_TIMING") != nullptr && std::getenv("RC_CONS_TIMING")[0] == '1');
    std::mutex logMtx;
    auto logMsg = [&](const std::string &line) {
        std::lock_guard<std::mutex> lk(logMtx);
        double dt = nowSec() - tStart;
        char ts[64];
        std::snprintf(ts, sizeof(ts), "[R%d +%8.1fs] ", R, dt);
        if (!opts.logFilePath.empty()) {
            std::ofstream ofs(opts.logFilePath, std::ios::out | std::ios::app);
            ofs << ts << line << "\n";
        } else if (consTimingOn) {
            std::cerr << ts << line << "\n";
        }
    };

    auto forwardConsTiming = [&](const std::string &errBytes) {
        if (!consTimingOn || errBytes.empty()) return;
        size_t p = 0;
        while (p < errBytes.size()) {
            size_t nl = errBytes.find('\n', p);
            if (nl == std::string::npos) nl = errBytes.size();
            if (errBytes.compare(p, 19, "[M::rc_cons_timing]") == 0) {
                logMsg(errBytes.substr(p, nl - p));
            }
            p = nl + 1;
        }
    };

    /* Zero-barrier GC callback: Rank 0 unlinks shared FASTA + evicts local cache;
     * remote ranks receive targeted kCtrlGcEvent (Phase 1.2) and evict dead genomes + trim heap! */
    std::atomic<size_t> gcFreedBytesAcc{0};
    auto onGcEvent = [&](uint32_t evId) {
        if (evId >= allEventNames.size()) return;
        const std::string &ev = allEventNames[evId];
        const bool keepLeafForVal = opts.validateHal && (isLeafSet.count(ev) > 0);
        if (R == 0 && !keepLeafForVal) {
            std::error_code ec;
            fs::remove(seqPathOf(ev), ec);
            fs::remove(seqMetaPathOf(ev), ec);
        }
        const size_t freed = genomeCache.evictPath(seqPathOf(ev).string());
        if (freed > 0) {
            if (gcFreedBytesAcc.fetch_add(freed, std::memory_order_relaxed) + freed >= (128ULL << 20)) {
                gcFreedBytesAcc.store(0, std::memory_order_relaxed);
                rcReleaseHeapToOs();
            }
        }
    };

    MpiCommBroker broker(R, W, coord.get(), onGcEvent);

    /* Phase 1.3: Register each rank's physical (nodeId, nodeMemGiB, physCores, nodeLocalSize) BEFORE pulling work! */
    {
        RcCtrlMsg reg{};
        reg.type = kCtrlRegisterRank;
        reg.a    = static_cast<uint32_t>(mpi.node_id());
        reg.b    = static_cast<uint32_t>(std::min<uint64_t>(nodeMemGiB, 0xFFFFFFFFULL));
        reg.c    = static_cast<uint32_t>(topo.numPhys);
        reg.d    = static_cast<uint32_t>(std::max(1, nodeLocalSize));
        broker.sendCtrl(reg);
    }

    /* Local Level-1 handoff queue between alignThread -> consThread on THIS rank */
    std::mutex localConsMtx;
    std::deque<LocalLevel1ConsJob> localConsQ;

    /* Helper: Run full consolidation (`chain -> trimOutgroups/upconvert -> Zygote consolidated + earlyRef -> commit`) */
    auto executeConsolidate = [&](uint32_t ancIdx,
                                  std::vector<std::string> &ingroupPairPafs,
                                  std::vector<std::vector<std::string>> &ogStagePafs,
                                  const std::unordered_map<std::string, std::string> &effectiveIgFa,
                                  bool allowDistBarHint,
                                  bool isLevel1,
                                  uint32_t &outRefNumChunks) {
        const auto &sp = plan.subproblemsPostOrder[ancIdx];
        const double tC0 = nowSec();
        fs::path ancDir = rankLocalTmp / ("anc_" + sp.eventName);
        fs::create_directories(ancDir);

        /* 1. Merge & optionally invert outgroup PAFs completely in-process (zero fork!) */
        const int chainT = std::max(1, std::min(18, rankConsCap));
        std::vector<std::string> ogPafBuffers;
        ogPafBuffers.reserve(ogStagePafs.size());
        for (auto &stVec : ogStagePafs) {
            if (stVec.empty()) continue;
            size_t sz = 0;
            for (const auto &s : stVec) sz += s.size();
            std::string mergedOg;
            mergedOg.reserve(sz);
            for (auto &s : stVec) { mergedOg += s; s.clear(); }
            stVec.clear();
            if (config.trimIngroups && !mergedOg.empty()) {
                char *invBuf = nullptr;
                size_t invLen = 0;
                if (rc_paffy_invert_mem(mergedOg.data(), mergedOg.size(), chainT, &invBuf, &invLen) != 0) {
                    std::free(invBuf);
                    throw std::runtime_error("rc_paffy_invert_mem failed on outgroup PAF for " + sp.eventName);
                }
                mergedOg.assign(invBuf ? invBuf : "", invLen);
                std::free(invBuf);
            }
            ogPafBuffers.push_back(std::move(mergedOg));
        }

        /* 2. Exact Mode 1A chaining/tiling/trimming/filtering */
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
                        {ingroupPairPafs[idx]}, true, config, bins, ancDir,
                        "pairsec_" + std::to_string(idx), chainT, topo.physCpus));
                }
            }

            std::string chainedIg = runChainAlignmentsGroupMpi(
                ingroupPairPafs, true, config, bins, ancDir, "ig", chainT, topo.physCpus);
            std::string chainedOg = runChainAlignmentsGroupMpi(
                ogPafBuffers, false, config, bins, ancDir, "og", chainT, topo.physCpus);

            for (auto &s : ingroupPairPafs) { s.clear(); s.shrink_to_fit(); }
            ogPafBuffers.clear();

            chainedFinalPaf.reserve(chainedIg.size() + chainedOg.size());
            chainedFinalPaf += chainedIg;
            chainedFinalPaf += chainedOg;
            chainedIg.clear(); chainedIg.shrink_to_fit();
            chainedOg.clear(); chainedOg.shrink_to_fit();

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
            std::vector<std::string> allBufs = std::move(ingroupPairPafs);
            for (auto &b : ogPafBuffers) allBufs.push_back(std::move(b));
            chainedFinalPaf = runChainAlignmentsGroupMpi(
                allBufs, true, config, bins, ancDir, "all", chainT, topo.physCpus);
        }

        /* 3. Fused in-process `trimOutgroups` + `upconvert` (ZERO subprocess fork()!) */
        std::unordered_map<std::string, std::string> subSeqMap;
        for (const auto &ig : sp.ingroups) {
            auto itEf = effectiveIgFa.find(ig);
            subSeqMap[ig] = (itEf != effectiveIgFa.end()) ? itEf->second : seqPathOf(ig).string();
        }
        for (const auto &og : sp.outgroups) subSeqMap[og] = seqPathOf(og).string();

        if (!sp.outgroups.empty() && config.trimOutgroups) {
            std::vector<std::string> ogInStrs, ogOutStrs;
            std::vector<const char *> ogInPtrs, ogOutPtrs;
            ogInStrs.reserve(sp.outgroups.size());
            ogOutStrs.reserve(sp.outgroups.size());
            for (size_t oi = 0; oi < sp.outgroups.size(); ++oi) {
                const std::string &ogName = sp.outgroups[oi];
                ogInStrs.push_back(subSeqMap.at(ogName));
                fs::path tOg = ancDir / ("og_" + std::to_string(oi) + ".trim.fa");
                ogOutStrs.push_back(tOg.string());
                subSeqMap[ogName] = tOg.string();
            }
            for (const auto &s : ogInStrs)  ogInPtrs.push_back(s.c_str());
            for (const auto &s : ogOutStrs) ogOutPtrs.push_back(s.c_str());

            char *upBuf = nullptr;
            size_t upLen = 0;
            int urc = rc_paffy_trim_outgroups_upconvert_mem(
                chainedFinalPaf.data(), chainedFinalPaf.size(),
                ogInPtrs.data(), ogOutPtrs.data(), sp.outgroups.size(),
                config.trimOutgroupFlanking, chainT, &upBuf, &upLen);
            if (urc != 0) {
                std::free(upBuf);
                throw std::runtime_error("rc_paffy_trim_outgroups_upconvert_mem failed on " + sp.eventName);
            }
            chainedFinalPaf.assign(upBuf ? upBuf : "", upLen);
            std::free(upBuf);
        }

        /* 4. Split primary / secondary / constraint PAFs for `rabbit-consolidated` */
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

        /* 5. Launch consolidated with Just-In-Time (Late-Binding) Dist-BAR recruitment at BAR entry! */
        const int  availPeers   = dedicatedCoord ? std::max(0, W - 2) : (W - 1);
        const bool canDistBar   = (W >= 2 && availPeers >= 1 && (forceDistBar || allowDistBarHint));
        const bool needRefDown  = (staticConsumerCount[sp.eventName] > 0);
        const bool numaLocalCaf = topo.hasMultiNumaCaf();
        const int  cafLocalCap  = numaLocalCaf
                                      ? std::max(1, std::min(rankConsCap, static_cast<int>(topo.cafPinCpus().size())))
                                      : rankConsCap;
        const bool alignIdleNow = alignEngine.isAlignIdle();
        const int  initThreads  = (alignIdleNow || topo.numPhys < 4)
                                      ? cafLocalCap
                                      : std::max(1, std::min(8, cafLocalCap));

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
            "--threads", std::to_string(initThreads)
        };
        if (useSec) {
            consCmd.push_back("--secondaryAlignments");
            consCmd.push_back(secPaf.string());
        }
        if (hasConstraints) {
            consCmd.push_back("--constraintAlignments");
            consCmd.push_back(conPaf.string());
        }

        /* Early .ref.fa release callback (unlocks parent LASTZ immediately before .c2h finishes!) */
        std::atomic<bool> earlyPublished{false};
        outRefNumChunks = 1u;
        auto publishRefNow = [&]() {
            if (!needRefDown || earlyPublished.exchange(true, std::memory_order_acq_rel)) return;
            fs::path dstRef = seqPathOf(sp.eventName);
            publishFileAtomic(outRef, dstRef, R);
            uint32_t rCh = countFastaChunksFile(dstRef.string(), config.chunkSize, config.overlapSize);
            outRefNumChunks = rCh;
            std::string metaStr = std::to_string(rCh) + "\n";
            writeFileAtomic(seqMetaPathOf(sp.eventName), metaStr.data(), metaStr.size(), R);

            RcCtrlMsg rm{};
            rm.type  = isLevel1 ? kCtrlLocalAncRef : kCtrlConsRefReady;
            rm.flags = isLevel1 ? 2u : 0u;
            rm.a     = ancIdx;
            rm.b     = rCh;
            broker.sendCtrl(rm);
        };

        const char *earlyRefEnv = std::getenv("RC_EARLY_REF_RELEASE");
        const bool allowEarlyRef = !(earlyRefEnv && earlyRefEnv[0] == '0');
        std::function<void()> earlyCb = (needRefDown && allowEarlyRef)
                                            ? std::function<void()>(publishRefNow)
                                            : std::function<void()>{};

        size_t actualBarTeamSize = 1u;
        std::string consErrBytes = runUnifiedConsolidatedZygote(
            consCmd, ancDir.string(), cfgXml, ancIdx, R,
            canDistBar, maxBarHelpers, availPeers, topo, rankConsCap,
            alignEngine, broker, /*overlapWithAlign=*/true, earlyCb, actualBarTeamSize);
        const bool useDistBar = (actualBarTeamSize >= 2u);
        forwardConsTiming(consErrBytes);

        /* Ensure .ref.fa published if earlyRef was off or missed */
        if (needRefDown && !earlyPublished.load(std::memory_order_acquire)) {
            publishRefNow();
        }

        /* 6. P1 Pipelined Shard Build: parse .c2h/.fa directly from /dev/shm and commit ZSTD-3 `.chal`
         *    shard in parallel across worker ranks (5x less Lustre write traffic; zero post-DAG .c2h re-parse!).
         *    When both --shardSubtrees and monolithic HAL are requested, the same shard serves both! */
        if (!effectiveShardDir.empty() || wantMonolithicHal) {
            fs::path nwTmp = ancDir / (sp.eventName + ".nw");
            writeBytesToFile(nwTmp.string(), sp.unscaledHalSubtreeNewick.data(), sp.unscaledHalSubtreeNewick.size());
            chal::ChalAlignment shardAln;
            chal::appendCactusSubtree(shardAln, outC2h.string(), outC2hFa.string(),
                                      nwTmp.string(), sp.outgroups, rankConsCap);
            if (sp.eventName == plan.rootEvent) {
                shardAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
                shardAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
            }
            fs::path shardDst = monoShardPathOf(sp.eventName);
            fs::create_directories(shardDst.parent_path());
            fs::path shardTmp = shardDst;
            shardTmp += ".tmp.r" + std::to_string(R);
            shardAln.save(shardTmp.string(), false, rankConsCap, 3);
            fs::rename(shardTmp, shardDst);
        }

        /* 7. Commit atomic ancestor checkpoint `.done` and delete temporary scratch + PAF shards! */
        std::string ckptStr = std::to_string(outRefNumChunks) + "\n";
        writeFileAtomic(ckptPathOf(sp.eventName), ckptStr.data(), ckptStr.size(), R);

        std::error_code ec;
        fs::remove_all(ancDir, ec);
        fs::remove_all(pafAncDirOf(sp.eventName), ec);
        rcReleaseHeapToOs();

        logMsg("Consolidated " + sp.eventName + " (" + (isLevel1 ? "L1" : "L2") +
               (useDistBar ? (", distBAR=" + std::to_string(actualBarTeamSize)) : "") +
               ") in " + std::to_string(static_cast<int>(nowSec() - tC0)) + "s");
    };

    if (R == 0) {
        const bool r0NumaCaf = topo.hasMultiNumaCaf();
        const size_t r0CafCpus = r0NumaCaf ? topo.cafPinCpus().size() : topo.physCpus.size();
        logMsg("[rabbit-cactus-mpi v10-B10K] Init " + std::to_string(W) + " ranks (" +
               std::to_string(mpi.num_nodes()) + " nodes): r0 phys=" + std::to_string(topo.numPhys) +
               "C, lastzT=" + std::to_string(topo.numSmt) + "T, companions=" +
               std::to_string(alignEngine.numSubWorkers()) + " across " +
               std::to_string(alignEngine.numNumaGroups()) + " NUMA group(s), cafNumaLocal=" +
               (r0NumaCaf ? "1" : "0") + "(" + std::to_string(r0CafCpus) + "C), nodeMem=" +
               std::to_string(nodeMemGiB) + "GiB, dedicatedCoord=" + (dedicatedCoord ? "1" : "0") +
               ", brokerCpu=" + std::to_string(topo.brokerCpu) +
               ", maxBarHelpers=" + std::to_string(maxBarHelpers) +
               ", localTmp=" + rankLocalTmp.string() + (rankTmpIsLocal ? " (node-local)" : " (shared)"));
    }

    /* 5. Launch Per-Rank Asynchronous `alignThread` and `consThread` (skipped on Rank 0 when --dedicatedCoord)! */
    const double tDag0 = nowSec();
    std::atomic<int> threadsDone{0};
    const bool runLocalWorkers = !(dedicatedCoord && R == 0);

    std::thread alignThread;
    std::thread consThread;
    if (!runLocalWorkers) {
        broker.markLocalWorkersDone();
    } else {
        alignThread = std::thread([&]() {
        try {
            pinCurrentThreadCpus(topo.smtCpus);
            uint32_t warmTgtEv = kNoEventId;
            uint32_t warmChA   = 0u;

            for (;;) {
                RcCtrlMsg pull{};
                pull.type = kCtrlPullWork;
                pull.a    = kTrackAlign;
                pull.b    = warmTgtEv;
                pull.c    = warmChA;
                pull.d    = static_cast<uint32_t>(topo.numSmt);
                broker.sendCtrl(pull);

                RcCtrlMsg task = broker.recvAlignAssign();
                if (task.type == kCtrlAssignShutdown) break;

                if (task.type == kCtrlAssignLeaf) {
                    const uint32_t li = task.a;
                    const auto &lf = orderedLeaves[li];
                    std::unordered_map<std::string, std::string> one = {{lf.eventName, lf.srcPath}};
                    fs::path ppTmpDir = rankLocalTmp / ("pp_" + lf.eventName);
                    auto doneMap = preprocessInputGenomes(
                        one, config, opts.skipPreprocessor, ppTmpDir.string(),
                        std::max(1, topo.numPhys), /*allowForkParallel=*/false);
                    fs::path dstFa = seqPathOf(lf.eventName);
                    publishFileAtomic(doneMap.at(lf.eventName).fastaPath, dstFa, R);
                    std::error_code ec;
                    fs::remove_all(ppTmpDir, ec);
                    uint32_t nCh = countFastaChunksFile(dstFa.string(), config.chunkSize, config.overlapSize);
                    std::string meta = std::to_string(nCh) + "\n";
                    writeFileAtomic(seqMetaPathOf(lf.eventName), meta.data(), meta.size(), R);

                    RcCtrlMsg dn{};
                    dn.type = kCtrlLeafDone;
                    dn.a    = li;
                    dn.b    = nCh;
                    broker.sendCtrl(dn);
                } else if (task.type == kCtrlAssignUnmask) {
                    const uint32_t ai = task.a;
                    const uint32_t k  = task.b;
                    const auto &sp = plan.subproblemsPostOrder[ai];
                    const std::string &igName = sp.ingroups[k];
                    fs::path umDir = rankLocalTmp / ("um_" + sp.eventName + "_" + igName);
                    std::string umOut = maybeUnmaskIngroupFasta(
                        igName, seqPathOf(igName).string(), config, umDir.string(), std::max(1, topo.numPhys));
                    fs::path dstUm = unmaskFaPathOf(sp.eventName, igName);
                    if (umOut == seqPathOf(igName).string()) {
                        std::string raw = slurpFile(umOut);
                        writeFileAtomic(dstUm, raw.data(), raw.size(), R);
                    } else {
                        publishFileAtomic(umOut, dstUm, R);
                    }
                    std::error_code ec;
                    fs::remove_all(umDir, ec);
                    uint32_t nCh = countFastaChunksFile(dstUm.string(), config.chunkSize, config.overlapSize);
                    RcCtrlMsg dn{};
                    dn.type = kCtrlUnmaskDone;
                    dn.a    = ai;
                    dn.b    = k;
                    dn.c    = nCh;
                    broker.sendCtrl(dn);
                } else if (task.type == kCtrlAssignBatch) {
                    const uint32_t batchId  = task.a;
                    const uint32_t ancIdx   = task.b;
                    bool isIg = false;
                    uint32_t slotIdx = 0, ogStage = 0;
                    decodePairSlot(task.c, isIg, slotIdx, ogStage);
                    const uint32_t chunkA   = task.d;
                    const uint32_t qBeg     = task.e;
                    const uint32_t qEnd     = task.f;
                    const uint32_t orderIdx = static_cast<uint32_t>(task.u0);
                    const uint32_t tgtEv    = static_cast<uint32_t>(task.u1);
                    const uint32_t qryEv    = static_cast<uint32_t>(task.u2);

                    const auto &sp = plan.subproblemsPostOrder[ancIdx];
                    double dist = 0.0;
                    std::string tgtPath, qryPath;
                    if (isIg) {
                        const auto &pr = sp.ingroupPairs[slotIdx];
                        dist    = pr.distance;
                        tgtPath = needUnmask ? unmaskFaPathOf(sp.eventName, pr.eventA).string() : seqPathOf(pr.eventA).string();
                        qryPath = needUnmask ? unmaskFaPathOf(sp.eventName, pr.eventB).string() : seqPathOf(pr.eventB).string();
                    } else {
                        const std::string &igName = sp.ingroups[slotIdx];
                        const auto &spec = sp.ingroupOutgroupChains.at(igName)[ogStage];
                        dist = spec.distance;
                        if (config.trimIngroups) {
                            tgtPath = seqPathOf(allEventNames[tgtEv]).string();
                            qryPath = (qryEv == kSubseqEventId)
                                          ? ogSubseqPath(sp.eventName, slotIdx, ogStage).string()
                                          : (needUnmask ? unmaskFaPathOf(sp.eventName, igName).string() : seqPathOf(igName).string());
                        } else {
                            tgtPath = needUnmask ? unmaskFaPathOf(sp.eventName, igName).string() : seqPathOf(igName).string();
                            qryPath = seqPathOf(allEventNames[qryEv]).string();
                        }
                    }

                    auto lzArgs = config.getLastzArgsForDistance(dist);
                    auto cgA = genomeCache.getFromFile(tgtPath);
                    auto cgB = (qryPath == tgtPath) ? cgA : genomeCache.getFromFile(qryPath);

                    std::string tKey = tgtPath + "#" + std::to_string(chunkA);
                    for (const auto &a : lzArgs) { tKey.push_back('\x1f'); tKey += a; }

                    std::vector<std::string> piecePafs;
                    alignEngine.alignTargetBatch(tKey, cgA, chunkA, cgB, qBeg, qEnd, lzArgs, piecePafs);

                    size_t tot = 0;
                    for (const auto &s : piecePafs) tot += s.size();
                    std::string batchCombined;
                    batchCombined.reserve(tot);
                    for (auto &s : piecePafs) { batchCombined += s; s.clear(); }

                    writeZstdFileAtomic(pairBatchPafPath(sp.eventName, isIg, slotIdx, ogStage, orderIdx), batchCombined, R);
                    batchCombined.clear();
                    batchCombined.shrink_to_fit();
                    piecePafs.clear();
                    piecePafs.shrink_to_fit();
                    warmTgtEv = tgtEv;
                    warmChA   = chunkA;

                    RcCtrlMsg dn{};
                    dn.type = kCtrlBatchDone;
                    dn.a    = batchId;
                    dn.b    = (qEnd > qBeg) ? (qEnd - qBeg) : 0u;
                    broker.sendCtrl(dn);
                } else if (task.type == kCtrlAssignPairTrim) {
                    const uint32_t ancIdx     = task.a;
                    const uint32_t ogSlot     = task.b;
                    const uint32_t stage      = task.c;
                    const uint32_t numBatches = task.d;
                    const auto &sp            = plan.subproblemsPostOrder[ancIdx];
                    const std::string &igName = sp.ingroups[ogSlot];

                    std::vector<std::string> parts(numBatches);
                    size_t tot = 0;
                    for (uint32_t b = 0; b < numBatches; ++b) {
                        fs::path bp = pairBatchPafPath(sp.eventName, false, ogSlot, stage, b);
                        parts[b] = readZstdFile(bp);
                        tot += parts[b].size();
                        std::error_code ec;
                        fs::remove(bp, ec);
                    }
                    std::string combined;
                    combined.reserve(tot);
                    for (auto &s : parts) { combined += s; s.clear(); }
                    parts.clear();

                    const int helperT = std::max(1, std::min(18, topo.numPhys));
                    std::string mapped = combined;
                    for (uint32_t d = 0; d < stage && !mapped.empty(); ++d) {
                        mapped = dechunkQueryOnlyMemMpi(mapped, helperT);
                    }
                    writeZstdFileAtomic(ogStageMergedPath(sp.eventName, ogSlot, stage), mapped, R);
                    mapped.clear();
                    mapped.shrink_to_fit();

                    uint32_t nextSubChunks = 0u;
                    if (stage + 1u < sp.outgroups.size()) {
                        std::string prevQPath = (stage == 0)
                                                    ? (needUnmask ? unmaskFaPathOf(sp.eventName, igName).string() : seqPathOf(igName).string())
                                                    : ogSubseqPath(sp.eventName, ogSlot, stage).string();
                        char *subBuf = nullptr;
                        size_t subLen = 0;
                        int trc = rc_paffy_trim_ingroups_extract_mem(
                            combined.data(), combined.size(), prevQPath.c_str(),
                            config.trimMinSize, config.trimFlanking, helperT,
                            &subBuf, &subLen);
                        if (trc != 0) {
                            std::free(subBuf);
                            throw std::runtime_error("rc_paffy_trim_ingroups_extract_mem failed on " + sp.eventName);
                        }
                        if (subBuf && subLen > 0) {
                            fs::path nextPath = ogSubseqPath(sp.eventName, ogSlot, stage + 1u);
                            writeFileAtomic(nextPath, subBuf, subLen, R);
                            nextSubChunks = countFastaChunksBuf(subBuf, subLen, config.chunkSize, config.overlapSize);
                        }
                        std::free(subBuf);
                        if (stage > 0) {
                            std::error_code ec;
                            fs::remove(prevQPath, ec);
                            genomeCache.evictPath(prevQPath);
                        }
                    }
                    combined.clear();
                    combined.shrink_to_fit();
                    rcReleaseHeapToOs();

                    RcCtrlMsg dn{};
                    dn.type = kCtrlPairTrimDone;
                    dn.a    = ancIdx;
                    dn.b    = ogSlot;
                    dn.c    = stage;
                    dn.d    = nextSubChunks;
                    broker.sendCtrl(dn);
                } else if (task.type == kCtrlAssignLocalAnc) {
                    /* Level 1: Run entire clade-sticky ancestor's LASTZ + trimIngroups 100% locally (ZERO shared PAF I/O!) */
                    const uint32_t ancIdx = task.a;
                    const auto &sp = plan.subproblemsPostOrder[ancIdx];
                    LocalLevel1ConsJob ljob;
                    ljob.ancIdx = ancIdx;
                    ljob.ingroupPairPafs.resize(sp.ingroupPairs.size());
                    ljob.ogStagePafs.resize(sp.ingroups.size());

                    if (needUnmask) {
                        ljob.localUnmaskDir = rankLocalTmp / ("l1_um_" + sp.eventName);
                        for (const auto &ig : sp.ingroups) {
                            ljob.effectiveIngroupFasta[ig] = maybeUnmaskIngroupFasta(
                                ig, seqPathOf(ig).string(), config, ljob.localUnmaskDir.string(), std::max(1, topo.numPhys));
                        }
                    } else {
                        for (const auto &ig : sp.ingroups) {
                            ljob.effectiveIngroupFasta[ig] = seqPathOf(ig).string();
                        }
                    }

                    auto alignFullPairLocal = [&](const std::string &tgtPath,
                                                  const std::string &qryPath,
                                                  double dist) -> std::string {
                        auto lzArgs = config.getLastzArgsForDistance(dist);
                        auto cgA = genomeCache.getFromFile(tgtPath);
                        auto cgB = (qryPath == tgtPath) ? cgA : genomeCache.getFromFile(qryPath);
                        const uint32_t nA = static_cast<uint32_t>(cgA->chunkFastas.size());
                        const uint32_t nB = static_cast<uint32_t>(cgB->chunkFastas.size());
                        ljob.chunkPairsAligned += nA * nB;

                        std::string pairOut;
                        for (uint32_t ia = 0; ia < nA; ++ia) {
                            std::string tKey = tgtPath + "#" + std::to_string(ia);
                            for (const auto &a : lzArgs) { tKey.push_back('\x1f'); tKey += a; }
                            std::vector<std::string> pcs;
                            alignEngine.alignTargetBatch(tKey, cgA, ia, cgB, 0u, nB, lzArgs, pcs);
                            for (auto &s : pcs) { pairOut += s; s.clear(); }
                        }
                        return pairOut;
                    };

                    for (size_t pi = 0; pi < sp.ingroupPairs.size(); ++pi) {
                        const auto &pr = sp.ingroupPairs[pi];
                        ljob.ingroupPairPafs[pi] = alignFullPairLocal(
                            ljob.effectiveIngroupFasta.at(pr.eventA),
                            ljob.effectiveIngroupFasta.at(pr.eventB),
                            pr.distance);
                    }

                    const int helperT = std::max(1, std::min(18, topo.numPhys));
                    for (size_t ki = 0; ki < sp.ingroups.size(); ++ki) {
                        const std::string &igName = sp.ingroups[ki];
                        if (sp.outgroups.empty()) continue;
                        if (config.trimIngroups) {
                            std::string curQPath = ljob.effectiveIngroupFasta.at(igName);
                            fs::path l1SubDir = rankLocalTmp / ("l1_sub_" + sp.eventName + "_" + std::to_string(ki));
                            for (size_t s = 0; s < sp.outgroups.size(); ++s) {
                                const std::string &ogName = sp.outgroups[s];
                                const auto &spec = sp.ingroupOutgroupChains.at(igName)[s];
                                std::string rawPaf = alignFullPairLocal(seqPathOf(ogName).string(), curQPath, spec.distance);

                                std::string mapped = rawPaf;
                                for (size_t d = 0; d < s && !mapped.empty(); ++d) {
                                    mapped = dechunkQueryOnlyMemMpi(mapped, helperT);
                                }
                                ljob.ogStagePafs[ki].push_back(std::move(mapped));

                                if (s + 1u < sp.outgroups.size()) {
                                    char *subBuf = nullptr;
                                    size_t subLen = 0;
                                    int trc = rc_paffy_trim_ingroups_extract_mem(
                                        rawPaf.data(), rawPaf.size(), curQPath.c_str(),
                                        config.trimMinSize, config.trimFlanking, helperT,
                                        &subBuf, &subLen);
                                    if (trc != 0) {
                                        std::free(subBuf);
                                        throw std::runtime_error("Level-1 rc_paffy_trim_ingroups_extract_mem failed");
                                    }
                                    if (s > 0) {
                                        std::error_code ec;
                                        fs::remove(curQPath, ec);
                                        genomeCache.evictPath(curQPath);
                                    }
                                    if (!subBuf || subLen == 0) {
                                        std::free(subBuf);
                                        break;
                                    }
                                    fs::create_directories(l1SubDir);
                                    fs::path nextSub = l1SubDir / ("s" + std::to_string(s + 1u) + ".fa");
                                    writeBytesToFile(nextSub.string(), subBuf, subLen);
                                    std::free(subBuf);
                                    curQPath = nextSub.string();
                                } else if (s > 0) {
                                    std::error_code ec;
                                    fs::remove(curQPath, ec);
                                    genomeCache.evictPath(curQPath);
                                }
                            }
                            std::error_code ec;
                            fs::remove_all(l1SubDir, ec);
                        } else {
                            for (size_t s = 0; s < sp.outgroups.size(); ++s) {
                                const std::string &ogName = sp.outgroups[s];
                                const auto &spec = sp.ingroupOutgroupChains.at(igName)[s];
                                ljob.ogStagePafs[ki].push_back(alignFullPairLocal(
                                    ljob.effectiveIngroupFasta.at(igName), seqPathOf(ogName).string(), spec.distance));
                            }
                        }
                    }

                    /* Hand off to local consThread AND immediately free alignThread to overlap next LASTZ! */
                    {
                        std::lock_guard<std::mutex> lk(localConsMtx);
                        localConsQ.push_back(std::move(ljob));
                    }
                    RcCtrlMsg ho{};
                    ho.type  = kCtrlLocalAncRef;
                    ho.flags = 1u; /* Hand off alignBusy -> consBusy */
                    ho.a     = ancIdx;
                    broker.sendCtrl(ho);
                    broker.wakeConsThread();
                } else if (task.type == kCtrlAssignBarHelper) {
                    const uint32_t ancIdx    = task.a;
                    const int      ownerRank = static_cast<int>(task.b);
                    runHelperDistBarZygote(ownerRank, ancIdx, bins, rankLocalTmp, rankConsCap, topo.physCpus, broker);
                    RcCtrlMsg dn{};
                    dn.type = kCtrlBarHelperDone;
                    dn.a    = ancIdx;
                    broker.sendCtrl(dn);
                }
            }
        } catch (const std::exception &e) {
            broker.triggerFatalError(std::string("alignThread: ") + e.what());
        }
        if (threadsDone.fetch_add(1, std::memory_order_acq_rel) == 1) {
            broker.markLocalWorkersDone();
        }
    });

    consThread = std::thread([&]() {
        try {
            pinCurrentThreadCpus(topo.physCpus);
            bool consPullOutstanding = false;

            auto hasLocalJob = [&]() -> bool {
                std::lock_guard<std::mutex> lk(localConsMtx);
                return !localConsQ.empty();
            };

            for (;;) {
                if (!consPullOutstanding) {
                    RcCtrlMsg pull{};
                    pull.type = kCtrlPullWork;
                    pull.a    = kTrackCons;
                    pull.d    = static_cast<uint32_t>(rankConsCap);
                    broker.sendCtrl(pull);
                    consPullOutstanding = true;
                }

                RcCtrlMsg task{};
                bool gotRemote = broker.pollLocalConsOrRecvAssign(hasLocalJob, task);

                if (!gotRemote) {
                    LocalLevel1ConsJob ljob;
                    {
                        std::lock_guard<std::mutex> lk(localConsMtx);
                        if (localConsQ.empty()) continue;
                        ljob = std::move(localConsQ.front());
                        localConsQ.pop_front();
                    }
                    uint32_t refChunks = 1u;
                    executeConsolidate(ljob.ancIdx, ljob.ingroupPairPafs, ljob.ogStagePafs,
                                       ljob.effectiveIngroupFasta, /*allowDistBarHint=*/false,
                                       /*isLevel1=*/true, refChunks);
                    if (!ljob.localUnmaskDir.empty()) {
                        std::error_code ec;
                        fs::remove_all(ljob.localUnmaskDir, ec);
                    }
                    RcCtrlMsg dn{};
                    dn.type = kCtrlLocalAncDone;
                    dn.a    = ljob.ancIdx;
                    dn.b    = refChunks;
                    dn.c    = ljob.chunkPairsAligned;
                    broker.sendCtrl(dn);
                    continue;
                }

                consPullOutstanding = false;
                if (task.type == kCtrlAssignShutdown) break;

                if (task.type == kCtrlAssignCons) {
                    const uint32_t ancIdx = task.a;
                    const bool distBarHint = (task.c != 0u);
                    const auto &sp = plan.subproblemsPostOrder[ancIdx];

                    uint32_t igBatches[4] = {
                        static_cast<uint32_t>(task.u0 >> 32), static_cast<uint32_t>(task.u0 & 0xFFFFFFFFULL),
                        static_cast<uint32_t>(task.u1 >> 32), static_cast<uint32_t>(task.u1 & 0xFFFFFFFFULL)
                    };

                    /* Load Level-2 ZSTD PAF shards in exact deterministic order & immediately unlink! */
                    std::vector<std::string> ingroupPairPafs(sp.ingroupPairs.size());
                    for (size_t pi = 0; pi < sp.ingroupPairs.size(); ++pi) {
                        uint32_t nb = (pi < 4u) ? igBatches[pi] : 0u;
                        std::string &dst = ingroupPairPafs[pi];
                        if (nb > 0) {
                            for (uint32_t b = 0; b < nb; ++b) {
                                fs::path bp = pairBatchPafPath(sp.eventName, true, static_cast<uint32_t>(pi), 0u, b);
                                dst += readZstdFile(bp);
                                std::error_code ec;
                                fs::remove(bp, ec);
                            }
                        } else if (pi >= 4u) {
                            for (uint32_t b = 0;; ++b) {
                                fs::path bp = pairBatchPafPath(sp.eventName, true, static_cast<uint32_t>(pi), 0u, b);
                                std::error_code ec;
                                if (!fs::is_regular_file(bp, ec)) break;
                                dst += readZstdFile(bp);
                                fs::remove(bp, ec);
                            }
                        }
                    }

                    std::vector<std::vector<std::string>> ogStagePafs(sp.ingroups.size());
                    for (size_t ki = 0; ki < sp.ingroups.size(); ++ki) {
                        if (sp.outgroups.empty()) continue;
                        const uint32_t nStages = (ki < 8u)
                                                     ? static_cast<uint32_t>((task.u2 >> (ki * 8u)) & 0xFFu)
                                                     : static_cast<uint32_t>(sp.outgroups.size());
                        if (config.trimIngroups) {
                            for (uint32_t s = 0; s < nStages; ++s) {
                                fs::path mp = ogStageMergedPath(sp.eventName, static_cast<uint32_t>(ki), s);
                                std::error_code ec;
                                if (fs::is_regular_file(mp, ec)) {
                                    ogStagePafs[ki].push_back(readZstdFile(mp));
                                    fs::remove(mp, ec);
                                }
                            }
                        } else {
                            for (uint32_t s = 0; s < sp.outgroups.size(); ++s) {
                                std::string stBuf;
                                for (uint32_t b = 0;; ++b) {
                                    fs::path bp = pairBatchPafPath(sp.eventName, false, static_cast<uint32_t>(ki), s, b);
                                    std::error_code ec;
                                    if (!fs::is_regular_file(bp, ec)) break;
                                    stBuf += readZstdFile(bp);
                                    fs::remove(bp, ec);
                                }
                                if (!stBuf.empty()) ogStagePafs[ki].push_back(std::move(stBuf));
                            }
                        }
                    }

                    std::unordered_map<std::string, std::string> efMap;
                    for (const auto &ig : sp.ingroups) {
                        efMap[ig] = needUnmask ? unmaskFaPathOf(sp.eventName, ig).string() : seqPathOf(ig).string();
                    }

                    uint32_t refChunks = 1u;
                    executeConsolidate(ancIdx, ingroupPairPafs, ogStagePafs, efMap,
                                       distBarHint, /*isLevel1=*/false, refChunks);

                    RcCtrlMsg dn{};
                    dn.type = kCtrlConsDone;
                    dn.a    = ancIdx;
                    dn.b    = refChunks;
                    broker.sendCtrl(dn);
                }
            }
        } catch (const std::exception &e) {
            broker.triggerFatalError(std::string("consThread: ") + e.what());
        }
        if (threadsDone.fetch_add(1, std::memory_order_acq_rel) == 1) {
            broker.markLocalWorkersDone();
        }
    });
    } /* if (runLocalWorkers) */

    /* Phase 1.1: Pin Rank 0 MpiCommBroker main thread to its dedicated physical core when reserved! */
    if (R == 0) {
        if (topo.brokerCpu >= 0) {
            pinCurrentThreadCpus({topo.brokerCpu});
        } else if (dedicatedCoord && !topo.physCpus.empty()) {
            pinCurrentThreadCpus({topo.physCpus[0]});
        }
    }

    /* Main thread pumps MPI_THREAD_FUNNELED control & Dist-BAR broker until all work completes! */
    broker.runMainThreadLoop();
    if (alignThread.joinable()) alignThread.join();
    if (consThread.joinable())  consThread.join();

    std::string myErr = broker.fatalError();
    int anyErr = myErr.empty() ? 0 : 1;
    int globalErr = 0;
    MPI_Allreduce(&anyErr, &globalErr, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (globalErr != 0) {
        throw std::runtime_error(myErr.empty() ? "Remote MPI rank failed during B10K distributed DAG execution" : myErr);
    }

    genomeCache.clear();
    rcReleaseHeapToOs();
    stats.alignAndConsSeconds = nowSec() - tDag0;
    if (R == 0 && coord) {
        stats.totalAncestorsBuilt    = coord->stats().totalAncestorsDone;
        stats.totalChunkPairsAligned = coord->stats().totalChunkPairs;
        stats.reclaimedSeqEvents     = coord->stats().gcEventsReclaimed;
    }

    int fullyComplete = (R == 0 && coord) ? (coord->isFullyComplete() ? 1 : 0) : 0;
    MPI_Bcast(&fullyComplete, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (!fullyComplete) {
        if (R == 0 && coord) {
            logMsg("[rabbit-cactus-mpi v10-B10K] Graceful checkpoint stop at " +
                   std::to_string(coord->stats().totalAncestorsDone) + "/" + std::to_string(nAnc) +
                   " ancestors; re-run with --resume to continue.");
        }
        stats.totalWallSeconds = nowSec() - tStart;
        return stats;
    }

    /* 6. Finalize Sharded CHAL Manifest + Optional Monolithic CHAL Assembly (from disk, 0 heap bloat!) */
    const double tHal0 = nowSec();
    if (!effectiveShardDir.empty() && R == 0) {
        fs::path mfPath = fs::path(effectiveShardDir) / "manifest.json";
        std::ostringstream mjs;
        mjs << "{\n  \"root\": \"" << plan.rootEvent << "\",\n"
            << "  \"tree\": \"" << plan.origTree.toNewick() << "\",\n"
            << "  \"shards\": [\n";
        for (size_t i = 0; i < plan.bfsOrderIndices.size(); ++i) {
            const auto &sp = plan.subproblemsPostOrder[plan.bfsOrderIndices[i]];
            mjs << "    {\"ancestor\": \"" << sp.eventName << "\", \"file\": \"" << shardRelFileOf(sp.eventName) << "\"}"
                << (i + 1 < plan.bfsOrderIndices.size() ? "," : "") << "\n";
        }
        mjs << "  ]\n}\n";
        std::string ms = mjs.str();
        writeFileAtomic(mfPath, ms.data(), ms.size(), R);
        /* Phase 2.1: Build unified compressed binary `manifest.toc.zst` in parallel so 1,000+ ranks
         * read sharded B10K metadata in ONE single Lustre open() + MPI_Bcast! */
        chal::ChalAlignment::buildShardedManifestToc(mfPath.string(), effNodeCores, 3);
    }
    if (!effectiveShardDir.empty()) mpi.barrier();

    if (wantMonolithicHal) {
        int allMonoShardsPresent = 0;
        if (R == 0) {
            allMonoShardsPresent = 1;
            std::error_code ec;
            for (size_t poIdx : plan.bfsOrderIndices) {
                const auto &sp = plan.subproblemsPostOrder[poIdx];
                if (!fs::is_regular_file(monoShardPathOf(sp.eventName), ec)) {
                    allMonoShardsPresent = 0;
                    break;
                }
            }
            if (allMonoShardsPresent && effectiveShardDir.empty()) {
                fs::path mfPath = monoShardDir / "manifest.json";
                std::ostringstream mjs;
                mjs << "{\n  \"root\": \"" << plan.rootEvent << "\",\n"
                    << "  \"tree\": \"" << plan.origTree.toNewick() << "\",\n"
                    << "  \"shards\": [\n";
                for (size_t i = 0; i < plan.bfsOrderIndices.size(); ++i) {
                    const auto &sp = plan.subproblemsPostOrder[plan.bfsOrderIndices[i]];
                    mjs << "    {\"ancestor\": \"" << sp.eventName << "\", \"file\": \"" << shardRelFileOf(sp.eventName) << "\"}"
                        << (i + 1 < plan.bfsOrderIndices.size() ? "," : "") << "\n";
                }
                mjs << "  ]\n}\n";
                std::string ms = mjs.str();
                writeFileAtomic(mfPath, ms.data(), ms.size(), R);
            }
        }
        MPI_Bcast(&allMonoShardsPresent, 1, MPI_INT, 0, MPI_COMM_WORLD);

        if (allMonoShardsPresent) {
            /* P1 Distributed Zero-Re-Parse Parallel Monolithic CHAL Assembly:
             * - Leaves + Root DNA/Top/Bot are ALREADY exact ZSTD-3 compressed in shards (raw copy only!).
             * - Internal ancestors' (Top, Bot) cross-linking & ZSTD-3 compression run in parallel across all W ranks!
             * - All W ranks pwrite disjoint byte ranges directly to outHalTmp concurrently -> 100% bit-exact SHA-256! */
            const fs::path mfPath = monoShardDir / "manifest.json";
            const int asmThreads = std::max(1, rankConsCap);
            chal::ChalAlignment aln = chal::ChalAlignment::open(mfPath.string(), /*loadAll=*/false, asmThreads);
            const size_t nGen = aln.genomes.size();

            /* Balance internal cross-link genomes and raw-copy genomes independently across 0..W-1 */
            std::vector<int> ownerOf(nGen, 0);
            int crossRR = 0, copyRR = 0;
            for (size_t gi = 0; gi < nGen; ++gi) {
                if (aln.genomes[gi].needsParseCrossLink) {
                    ownerOf[gi] = (crossRR++) % W;
                } else {
                    ownerOf[gi] = (copyRR++) % W;
                }
            }

            std::vector<chal::BlobLoc> srcDna(nGen), srcTop(nGen), srcBot(nGen);
            std::vector<bool> wasCrossLink(nGen, false);
            for (size_t gi = 0; gi < nGen; ++gi) {
                srcDna[gi] = aln.genomes[gi].dnaBlob;
                srcTop[gi] = aln.genomes[gi].topBlob;
                srcBot[gi] = aln.genomes[gi].botBlob;
                wasCrossLink[gi] = aln.genomes[gi].needsParseCrossLink;
            }

            std::vector<std::vector<uint8_t>> myTopComp(nGen), myBotComp(nGen);
            std::vector<uint64_t> localRaw(nGen * 3u, 0u), localComp(nGen * 3u, 0u);
            for (size_t gi = 0; gi < nGen; ++gi) {
                if (ownerOf[gi] != R) continue;
                localRaw[gi * 3u + 0u]  = srcDna[gi].rawSize;
                localComp[gi * 3u + 0u] = srcDna[gi].compSize;
                if (wasCrossLink[gi]) {
                    uint64_t tRaw = 0, bRaw = 0;
                    aln.buildCompressedTopAndBotBlobs(static_cast<int32_t>(gi), asmThreads, 3,
                                                      myTopComp[gi], tRaw, myBotComp[gi], bRaw);
                    localRaw[gi * 3u + 1u]  = tRaw;
                    localComp[gi * 3u + 1u] = myTopComp[gi].size();
                    localRaw[gi * 3u + 2u]  = bRaw;
                    localComp[gi * 3u + 2u] = myBotComp[gi].size();
                } else {
                    localRaw[gi * 3u + 1u]  = srcTop[gi].rawSize;
                    localComp[gi * 3u + 1u] = srcTop[gi].compSize;
                    localRaw[gi * 3u + 2u]  = srcBot[gi].rawSize;
                    localComp[gi * 3u + 2u] = srcBot[gi].compSize;
                }
            }

            std::vector<uint64_t> globalRaw(nGen * 3u, 0u), globalComp(nGen * 3u, 0u);
            MPI_Allreduce(localRaw.data(), globalRaw.data(), static_cast<int>(nGen * 3u),
                          MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(localComp.data(), globalComp.data(), static_cast<int>(nGen * 3u),
                          MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);

            /* Deterministic monolithic data layout starting immediately after 64-byte FileHeader */
            uint64_t cursor = 64ULL;
            for (size_t gi = 0; gi < nGen; ++gi) {
                auto assignLoc = [&](uint64_t rsz, uint64_t csz) -> chal::BlobLoc {
                    chal::BlobLoc loc{};
                    if (rsz > 0u) {
                        loc.offset   = cursor;
                        loc.compSize = csz;
                        loc.rawSize  = rsz;
                        cursor += csz;
                    }
                    return loc;
                };
                aln.genomes[gi].dnaBlob = assignLoc(globalRaw[gi * 3u + 0u], globalComp[gi * 3u + 0u]);
                aln.genomes[gi].topBlob = assignLoc(globalRaw[gi * 3u + 1u], globalComp[gi * 3u + 1u]);
                aln.genomes[gi].botBlob = assignLoc(globalRaw[gi * 3u + 2u], globalComp[gi * 3u + 2u]);
            }
            const uint64_t tocOffset = cursor;

            uint64_t r0Pid = (R == 0) ? static_cast<uint64_t>(::getpid()) : 0ULL;
            MPI_Bcast(&r0Pid, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);
            fs::path outHal(opts.outputHalPath);
            fs::path outHalTmp = outHal;
            outHalTmp += ".tmp.r0." + std::to_string(r0Pid);

            if (R == 0) {
                if (outHal.has_parent_path()) fs::create_directories(outHal.parent_path());
                int fd = ::open(outHalTmp.string().c_str(), O_RDWR | O_CREAT | O_TRUNC, 0664);
                if (fd < 0) {
                    throw std::runtime_error("Unable to create " + outHalTmp.string() + ": " + std::strerror(errno));
                }
                if (::ftruncate(fd, static_cast<off_t>(tocOffset)) != 0) {
                    ::close(fd);
                    throw std::runtime_error("ftruncate failed on " + outHalTmp.string() + ": " + std::strerror(errno));
                }
                ::close(fd);
            }
            mpi.barrier();

            /* All W ranks concurrently pwrite their disjoint genome blobs to outHalTmp! */
            bool hasMyWork = false;
            for (size_t gi = 0; gi < nGen; ++gi) {
                if (ownerOf[gi] == R) { hasMyWork = true; break; }
            }
            if (hasMyWork) {
                int dstFd = ::open(outHalTmp.string().c_str(), O_RDWR);
                if (dstFd < 0) {
                    throw std::runtime_error("Rank " + std::to_string(R) + " unable to open " +
                                             outHalTmp.string() + ": " + std::strerror(errno));
                }
                try {
                    for (size_t gi = 0; gi < nGen; ++gi) {
                        if (ownerOf[gi] != R) continue;
                        const auto &g = aln.genomes[gi];
                        if (g.dnaBlob.rawSize > 0u) {
                            chal::ChalAlignment::copyBlobRangeToFd(g.dnaShardPath, srcDna[gi], dstFd, g.dnaBlob.offset);
                        }
                        if (g.topBlob.rawSize > 0u) {
                            if (wasCrossLink[gi]) {
                                chal::ChalAlignment::writeBufferToFd(dstFd, myTopComp[gi].data(), myTopComp[gi].size(), g.topBlob.offset);
                                std::vector<uint8_t>().swap(myTopComp[gi]);
                            } else {
                                chal::ChalAlignment::copyBlobRangeToFd(g.topShardPath, srcTop[gi], dstFd, g.topBlob.offset);
                            }
                        }
                        if (g.botBlob.rawSize > 0u) {
                            if (wasCrossLink[gi]) {
                                chal::ChalAlignment::writeBufferToFd(dstFd, myBotComp[gi].data(), myBotComp[gi].size(), g.botBlob.offset);
                                std::vector<uint8_t>().swap(myBotComp[gi]);
                            } else {
                                chal::ChalAlignment::copyBlobRangeToFd(g.botShardPath, srcBot[gi], dstFd, g.botBlob.offset);
                            }
                        }
                    }
                } catch (...) {
                    ::close(dstFd);
                    throw;
                }
                if (::close(dstFd) != 0) {
                    throw std::runtime_error("Rank " + std::to_string(R) + " close failed on " + outHalTmp.string());
                }
            }
            mpi.barrier();

            if (R == 0) {
                aln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
                aln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
                aln.writeMonolithicTocAndHeader(outHalTmp.string(), tocOffset, effNodeCores, 3);
                fs::rename(outHalTmp, outHal);
            }
            mpi.barrier();
        } else {
            /* Legacy fallback (only when resuming a pre-v11 checkpoint with raw c2h/ files and no shards) */
            if (R == 0) {
                chal::ChalAlignment finalAln;
                fs::path tmpNwDir = rankLocalTmp / "hal_nw";
                fs::create_directories(tmpNwDir);
                for (size_t poIdx : plan.bfsOrderIndices) {
                    const auto &sp = plan.subproblemsPostOrder[poIdx];
                    fs::path pC2h = c2hPathOf(sp.eventName);
                    fs::path pFa  = c2hFaPathOf(sp.eventName);
                    fs::path pNw  = tmpNwDir / (sp.eventName + ".nw");
                    writeBytesToFile(pNw.string(), sp.unscaledHalSubtreeNewick.data(), sp.unscaledHalSubtreeNewick.size());
                    chal::appendCactusSubtree(finalAln, pC2h.string(), pFa.string(),
                                              pNw.string(), sp.outgroups, effNodeCores);
                    std::error_code ec;
                    fs::remove(pNw, ec);
                    if (!mopts.resume) {
                        fs::remove(pC2h, ec);
                        fs::remove(pFa, ec);
                    }
                }
                fs::path outHal(opts.outputHalPath);
                if (outHal.has_parent_path()) fs::create_directories(outHal.parent_path());
                finalAln.metaData["CACTUS_COMMIT"] = "94b1d5b6";
                finalAln.metaData["CACTUS_CONFIG"] = base64Encode(serializeXml(*config.root));
                fs::path outHalTmp = outHal;
                outHalTmp += ".tmp.r0." + std::to_string(static_cast<unsigned long>(::getpid()));
                finalAln.save(outHalTmp.string(), false, effNodeCores, 3);
                fs::rename(outHalTmp, outHal);
            }
            mpi.barrier();
        }

        /* P1 Distributed --validate across ALL W ranks (8x faster on 8 nodes instead of Rank 0 alone!) */
        if (opts.validateHal) {
            std::unordered_map<std::string, std::string> myLeafFaPaths;
            for (size_t li = 0; li < orderedLeaves.size(); ++li) {
                if (static_cast<int>(li % static_cast<size_t>(W)) == R) {
                    const auto &lf = orderedLeaves[li];
                    myLeafFaPaths[lf.eventName] = seqPathOf(lf.eventName).string();
                }
            }
            if (!myLeafFaPaths.empty()) {
                validateChalGenomesRank0(opts.outputHalPath, myLeafFaPaths, rankConsCap);
            }
            mpi.barrier();
        }
    } else if (!effectiveShardDir.empty() && opts.validateHal) {
        /* Distributed O(1)-RAM leaf validation across all W ranks! */
        std::unordered_map<std::string, std::string> myLeafFaPaths;
        for (size_t li = 0; li < orderedLeaves.size(); ++li) {
            if (static_cast<int>(li % static_cast<size_t>(W)) == R) {
                const auto &lf = orderedLeaves[li];
                myLeafFaPaths[lf.eventName] = seqPathOf(lf.eventName).string();
            }
        }
        if (!myLeafFaPaths.empty()) {
            validateChalGenomesRank0(effectiveShardDir, myLeafFaPaths, rankConsCap);
        }
        mpi.barrier();
    }

    /* Clean up shared scratch dir once outputs & validation are 100% committed */
    mpi.barrier();
    const bool keepWork = (std::getenv("RC_MPI_KEEP_WORKDIR") != nullptr &&
                           std::getenv("RC_MPI_KEEP_WORKDIR")[0] == '1');
    if (R == 0 && !keepWork) {
        std::error_code ec;
        fs::remove_all(sharedWorkRoot, ec);
    }
    mpi.barrier();

    stats.halExportSeconds = nowSec() - tHal0;
    stats.totalWallSeconds = nowSec() - tStart;

    if (R == 0 && coord) {
        const auto &cs = coord->stats();
        std::ostringstream oss;
        oss << "[rabbit-cactus-mpi v10-B10K] Finished " << stats.totalAncestorsBuilt
            << " ancestors across " << W << " MPI ranks (" << mpi.num_nodes() << " nodes) in "
            << stats.totalWallSeconds << "s (halExport=" << stats.halExportSeconds
            << "s, L1=" << cs.level1AncestorsRun
            << ", L2=" << cs.level2AncestorsRun << ", microBatches=" << cs.totalMicroBatches
            << ", warmTargetHits=" << cs.warmTargetHits << ", distBarGrants=" << cs.distBarGrants
            << ", distBarHelpers=" << cs.distBarHelperTotal
            << ", resumedAnc=" << cs.resumedAncestors << ", ctrlMsgs=" << cs.ctrlMessagesHandled
            << ", gcEvents=" << cs.gcEventsReclaimed << ", remoteGcMsgs=" << cs.remoteGcMsgsSent
            << ", nodeConsThrottles=" << cs.nodeConsThrottles << ")";
        logMsg(oss.str());
    }
    return stats;
}

} // namespace rc_engine
