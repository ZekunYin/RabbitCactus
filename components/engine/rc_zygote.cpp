#include "rc_zygote.h"

#include "../../include/rc_core/rc_lastz_api.h"

#include <algorithm>
#include <cerrno>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <poll.h>
#include <sched.h>
#include <stdexcept>
#include <sstream>
#include <sys/mman.h>
#include <sys/prctl.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <unordered_map>

namespace rc_engine {

namespace {

constexpr uint32_t kZygoteCmdExec        = 1u;
constexpr uint32_t kZygoteCmdLastzWorker = 2u;

enum CompCmd : uint32_t {
    kCompCmdSetTarget  = 1u,
    kCompCmdAlignQuery = 2u,
    kCompCmdDropTarget = 3u,
    kCompCmdQuit       = 4u
};

struct CompReqHdr {
    uint32_t cmd          = 0;
    int32_t  threads      = 1;
    int32_t  extShmMode   = 0;
    int32_t  affinityMode = 0;
    uint64_t payloadLen   = 0;
    uint32_t viaShm       = 0;
    uint32_t numArgs      = 0;
    uint64_t keyLen       = 0;
};

static int g_zygoteCtrlFd = -1;
static pid_t g_zygotePid  = -1;
static std::mutex g_zygoteMtx;

static int g_sigchldPipe[2] = {-1, -1};

static void sigchldHandler(int /*sig*/) {
    int saved = errno;
    uint8_t b = 1;
    if (g_sigchldPipe[1] >= 0) {
        ssize_t r = ::write(g_sigchldPipe[1], &b, 1);
        (void)r;
    }
    errno = saved;
}

static bool readAllExact(int fd, void *dst, size_t len) {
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

static bool writeAllExact(int fd, const void *src, size_t len) {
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

/* Send a framed RPC message (uint32 payloadLen + optional SCM_RIGHTS fds in first datagram + payload). */
static bool sendRpcWithFds(int sockFd,
                           const std::vector<uint8_t> &payload,
                           const std::vector<int> &fds) {
    struct RpcFraming {
        uint32_t payloadBytes;
        uint32_t numFds;
    } hdr{static_cast<uint32_t>(payload.size()), static_cast<uint32_t>(fds.size())};

    struct iovec iov{};
    iov.iov_base = &hdr;
    iov.iov_len  = sizeof(hdr);

    struct msghdr msg{};
    msg.msg_iov    = &iov;
    msg.msg_iovlen = 1;

    std::vector<char> cbuf;
    if (!fds.empty()) {
        const size_t fdBytes = fds.size() * sizeof(int);
        cbuf.resize(CMSG_SPACE(fdBytes), 0);
        msg.msg_control    = cbuf.data();
        msg.msg_controllen = cbuf.size();
        struct cmsghdr *cm = CMSG_FIRSTHDR(&msg);
        cm->cmsg_level = SOL_SOCKET;
        cm->cmsg_type  = SCM_RIGHTS;
        cm->cmsg_len   = CMSG_LEN(fdBytes);
        std::memcpy(CMSG_DATA(cm), fds.data(), fdBytes);
    }

    ssize_t sent = 0;
    do {
        sent = ::sendmsg(sockFd, &msg, MSG_NOSIGNAL);
    } while (sent < 0 && errno == EINTR);
    if (sent != static_cast<ssize_t>(sizeof(hdr))) {
        return false;
    }
    if (!payload.empty()) {
        return writeAllExact(sockFd, payload.data(), payload.size());
    }
    return true;
}

static bool recvRpcWithFds(int sockFd,
                           std::vector<uint8_t> &outPayload,
                           std::vector<int> &outFds) {
    outPayload.clear();
    outFds.clear();

    struct RpcFraming {
        uint32_t payloadBytes;
        uint32_t numFds;
    } hdr{0u, 0u};

    struct iovec iov{};
    iov.iov_base = &hdr;
    iov.iov_len  = sizeof(hdr);

    constexpr size_t kMaxFds = 64;
    alignas(struct cmsghdr) char cbuf[CMSG_SPACE(kMaxFds * sizeof(int))];
    std::memset(cbuf, 0, sizeof(cbuf));

    struct msghdr msg{};
    msg.msg_iov        = &iov;
    msg.msg_iovlen     = 1;
    msg.msg_control    = cbuf;
    msg.msg_controllen = sizeof(cbuf);

    ssize_t recvd = 0;
    do {
        recvd = ::recvmsg(sockFd, &msg, MSG_CMSG_CLOEXEC);
    } while (recvd < 0 && errno == EINTR);
    if (recvd <= 0) return false;

    for (struct cmsghdr *cm = CMSG_FIRSTHDR(&msg); cm != nullptr; cm = CMSG_NXTHDR(&msg, cm)) {
        if (cm->cmsg_level == SOL_SOCKET && cm->cmsg_type == SCM_RIGHTS) {
            const size_t dataLen = cm->cmsg_len - CMSG_LEN(0);
            const size_t n = dataLen / sizeof(int);
            const int *arr = reinterpret_cast<const int *>(CMSG_DATA(cm));
            for (size_t i = 0; i < n; ++i) outFds.push_back(arr[i]);
        }
    }

    if (static_cast<size_t>(recvd) < sizeof(hdr)) {
        if (!readAllExact(sockFd, reinterpret_cast<uint8_t *>(&hdr) + recvd, sizeof(hdr) - static_cast<size_t>(recvd))) {
            for (int fd : outFds) ::close(fd);
            outFds.clear();
            return false;
        }
    }

    if (hdr.numFds != outFds.size()) {
        for (int fd : outFds) ::close(fd);
        outFds.clear();
        return false;
    }

    outPayload.resize(hdr.payloadBytes);
    if (hdr.payloadBytes > 0 && !readAllExact(sockFd, outPayload.data(), hdr.payloadBytes)) {
        for (int fd : outFds) ::close(fd);
        outFds.clear();
        return false;
    }
    return true;
}

class BufWriter {
public:
    std::vector<uint8_t> buf;
    void putU8(uint8_t v) { buf.push_back(v); }
    void putU32(uint32_t v) {
        size_t o = buf.size();
        buf.resize(o + 4);
        std::memcpy(buf.data() + o, &v, 4);
    }
    void putI32(int32_t v) {
        size_t o = buf.size();
        buf.resize(o + 4);
        std::memcpy(buf.data() + o, &v, 4);
    }
    void putU64(uint64_t v) {
        size_t o = buf.size();
        buf.resize(o + 8);
        std::memcpy(buf.data() + o, &v, 8);
    }
    void putStr(const std::string &s) {
        putU32(static_cast<uint32_t>(s.size()));
        if (!s.empty()) {
            size_t o = buf.size();
            buf.resize(o + s.size());
            std::memcpy(buf.data() + o, s.data(), s.size());
        }
    }
    void putIntVec(const std::vector<int> &v) {
        putU32(static_cast<uint32_t>(v.size()));
        for (int x : v) putI32(x);
    }
};

class BufReader {
public:
    const uint8_t *p = nullptr;
    size_t         rem = 0;
    BufReader(const std::vector<uint8_t> &b) : p(b.data()), rem(b.size()) {}
    bool getU8(uint8_t &v) {
        if (rem < 1) return false;
        v = *p++; --rem;
        return true;
    }
    bool getU32(uint32_t &v) {
        if (rem < 4) return false;
        std::memcpy(&v, p, 4); p += 4; rem -= 4;
        return true;
    }
    bool getI32(int32_t &v) {
        if (rem < 4) return false;
        std::memcpy(&v, p, 4); p += 4; rem -= 4;
        return true;
    }
    bool getU64(uint64_t &v) {
        if (rem < 8) return false;
        std::memcpy(&v, p, 8); p += 8; rem -= 8;
        return true;
    }
    bool getStr(std::string &s) {
        uint32_t n = 0;
        if (!getU32(n) || rem < n) return false;
        s.assign(reinterpret_cast<const char *>(p), n);
        p += n; rem -= n;
        return true;
    }
    bool getIntVec(std::vector<int> &v) {
        uint32_t n = 0;
        if (!getU32(n)) return false;
        v.resize(n);
        for (uint32_t i = 0; i < n; ++i) {
            int32_t x = 0;
            if (!getI32(x)) return false;
            v[i] = x;
        }
        return true;
    }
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

static RcBpafBlock viewBpafFromWire(const ZygoteBpafRespHdr &hdr, uint8_t *src) {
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
    v.name_arena = (v.name_bytes > 0) ? reinterpret_cast<char *>(src + off) : nullptr;
    return v;
}

static void *allocPreTouchedPrivateThpArena(size_t capBytes) {
    const char *env = std::getenv("RC_DISABLE_PRIV_THP");
    if (env && env[0] == '1') return nullptr;
    constexpr size_t kHuge = 2ULL << 20;
    const size_t alignedCap = (capBytes + kHuge - 1ULL) & ~(kHuge - 1ULL);
    const size_t overAlloc  = alignedCap + kHuge;
    uint8_t *raw = static_cast<uint8_t *>(
        ::mmap(nullptr, overAlloc, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0));
    if (raw == MAP_FAILED) return nullptr;

    const uintptr_t addr        = reinterpret_cast<uintptr_t>(raw);
    const uintptr_t alignedAddr = (addr + (kHuge - 1ULL)) & ~static_cast<uintptr_t>(kHuge - 1ULL);
    const size_t headTrim       = static_cast<size_t>(alignedAddr - addr);
    const size_t tailTrim       = kHuge - headTrim;
    if (headTrim > 0) (void)::munmap(raw, headTrim);
    uint8_t *base = reinterpret_cast<uint8_t *>(alignedAddr);
    if (tailTrim > 0) (void)::munmap(base + alignedCap, tailTrim);

#ifdef MADV_HUGEPAGE
    (void)::madvise(base, alignedCap, MADV_HUGEPAGE);
#endif
    for (size_t off = 0; off < alignedCap; off += kHuge) {
        *reinterpret_cast<volatile uint8_t *>(base + off) = 0u;
    }
    return base;
}

static void runZygoteLastzCompanionLoop(int sockFd,
                                         uint8_t *shmBuf,
                                         size_t shmCap,
                                         void *idxShmPtr,
                                         size_t idxShmCap,
                                         bool needPrivThp,
                                         const std::vector<int> &fullCpus,
                                         const std::vector<int> &halfCpus,
                                         const std::vector<int> &nodeCpus) {
    void  *privThpPtr = nullptr;
    size_t privThpCap = 0;
    if (needPrivThp) {
        constexpr size_t kHuge = 2ULL << 20;
        const size_t reqCap     = (idxShmCap > 0) ? idxShmCap : (1664ULL << 20);
        const size_t alignedCap = (reqCap + kHuge - 1ULL) & ~(kHuge - 1ULL);
        privThpPtr = allocPreTouchedPrivateThpArena(alignedCap);
        if (privThpPtr != nullptr) {
            privThpCap = alignedCap;
            rc_lastz_bind_private_thp_arena(privThpPtr, privThpCap);
        }
    }

    std::string         cachedKey;
    RcLastzTargetIndex *cachedIdx     = nullptr;
    int                 cachedShmMode = -1;
    int                 curAffMode    = -1;
    RcBpafBlock         bpaf;
    rc_bpaf_block_init(&bpaf);
    std::string         dynBuf;

    auto applyAffinityMode = [&](int mode) {
        if (mode == curAffMode) return;
        const std::vector<int> &cp =
            (mode == 2 && !nodeCpus.empty())
                ? nodeCpus
                : ((mode == 1 && !halfCpus.empty()) ? halfCpus : fullCpus);
        if (!cp.empty()) {
            rc_lastz_set_pool_affinity(cp.data(), static_cast<int>(cp.size()));
        }
        curAffMode = mode;
    };

    for (;;) {
        CompReqHdr req{};
        if (!readAllExact(sockFd, &req, sizeof(req))) break;
        if (req.cmd == kCompCmdQuit) break;

        if (req.cmd == kCompCmdDropTarget) {
            if (cachedIdx) {
                rc_lastz_target_index_destroy(cachedIdx);
                cachedIdx = nullptr;
            }
            cachedKey.clear();
            cachedShmMode = -1;
            int32_t ack = 0;
            if (!writeAllExact(sockFd, &ack, sizeof(ack))) break;
            continue;
        }

        if (req.cmd == kCompCmdSetTarget) {
            applyAffinityMode(req.affinityMode);
            std::string key(static_cast<size_t>(req.keyLen), '\0');
            if (req.keyLen > 0 && !readAllExact(sockFd, &key[0], key.size())) break;

            std::vector<std::string> args(req.numArgs);
            bool argsOk = true;
            for (uint32_t i = 0; i < req.numArgs; ++i) {
                uint32_t alen = 0;
                if (!readAllExact(sockFd, &alen, sizeof(alen))) { argsOk = false; break; }
                args[i].resize(alen);
                if (alen > 0 && !readAllExact(sockFd, &args[i][0], alen)) { argsOk = false; break; }
            }
            if (!argsOk) break;

            const char *tPtr = nullptr;
            const size_t tLen = static_cast<size_t>(req.payloadLen);
            if (req.viaShm) {
                tPtr = reinterpret_cast<const char *>(shmBuf);
            } else {
                dynBuf.resize(tLen);
                if (tLen > 0 && !readAllExact(sockFd, &dynBuf[0], tLen)) break;
                tPtr = dynBuf.data();
            }

            int32_t ack = 0;
            if (key != cachedKey || cachedIdx == nullptr || req.extShmMode != cachedShmMode) {
                if (cachedIdx) {
                    rc_lastz_target_index_destroy(cachedIdx);
                    cachedIdx = nullptr;
                }
                if (idxShmPtr && idxShmCap > 0) {
                    rc_lastz_bind_shared_target_arena(idxShmPtr, idxShmCap, req.extShmMode);
                } else {
                    rc_lastz_bind_shared_target_arena(nullptr, 0, RC_LASTZ_EXT_SHM_OFF);
                }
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
            if (!writeAllExact(sockFd, &ack, sizeof(ack))) break;
        } else if (req.cmd == kCompCmdAlignQuery) {
            applyAffinityMode(req.affinityMode);
            const char *qPtr = nullptr;
            const size_t qLen = static_cast<size_t>(req.payloadLen);
            if (req.viaShm) {
                qPtr = reinterpret_cast<const char *>(shmBuf);
            } else {
                dynBuf.resize(qLen);
                if (qLen > 0 && !readAllExact(sockFd, &dynBuf[0], qLen)) break;
                qPtr = dynBuf.data();
            }

            rc_bpaf_block_clear(&bpaf);
            int rc = cachedIdx
                         ? rc_lastz_align_bpaf(cachedIdx, qPtr, qLen, req.threads, &bpaf)
                         : -2;
            dynBuf.clear();

            ZygoteBpafRespHdr resp{};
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
                    if (!writeAllExact(sockFd, &resp, sizeof(resp))) break;
                } else {
                    resp.viaShm = 0u;
                    std::vector<uint8_t> tmp(wireBytes);
                    packBpafToWire(bpaf, tmp.data());
                    if (!writeAllExact(sockFd, &resp, sizeof(resp))) break;
                    if (!writeAllExact(sockFd, tmp.data(), wireBytes)) break;
                }
            } else {
                if (!writeAllExact(sockFd, &resp, sizeof(resp))) break;
            }
        }
    }

    if (cachedIdx) rc_lastz_target_index_destroy(cachedIdx);
    rc_bpaf_block_free(&bpaf);
    if (privThpPtr != nullptr && privThpCap > 0) {
        rc_lastz_bind_private_thp_arena(nullptr, 0);
        (void)::munmap(privThpPtr, privThpCap);
    }
    if (shmBuf && shmBuf != MAP_FAILED && shmCap > 0) (void)::munmap(shmBuf, shmCap);
    if (idxShmPtr && idxShmPtr != MAP_FAILED && idxShmCap > 0) (void)::munmap(idxShmPtr, idxShmCap);
    ::close(sockFd);
}

static void unsetMpiChildEnv() {
    ::unsetenv("OMPI_COMM_WORLD_RANK");
    ::unsetenv("OMPI_COMM_WORLD_SIZE");
    ::unsetenv("OMPI_COMM_WORLD_LOCAL_RANK");
    ::unsetenv("OMPI_COMM_WORLD_LOCAL_SIZE");
    ::unsetenv("PMIX_NAMESPACE");
    ::unsetenv("PMIX_RANK");
    ::unsetenv("PMI_RANK");
    ::unsetenv("PMI_SIZE");
    ::unsetenv("I_MPI_RANK");
    ::unsetenv("I_MPI_SIZE");
    ::unsetenv("SLURM_MPI_TYPE");
}

static void applyCpuPin(const std::vector<int> &pinCpus) {
    if (pinCpus.empty()) return;
    cpu_set_t cs;
    CPU_ZERO(&cs);
    for (int c : pinCpus) {
        if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
    }
    (void)::sched_setaffinity(0, sizeof(cs), &cs);
}

static void clearCloexec(int fd) {
    int fl = ::fcntl(fd, F_GETFD, 0);
    if (fl >= 0) (void)::fcntl(fd, F_SETFD, fl & ~FD_CLOEXEC);
}

/* Main event loop inside the pre-MPI Zygote process (tiny RSS, zero MPI/IB contexts). */
static void runZygoteServer(int ctrlFd) {
    ::signal(SIGPIPE, SIG_IGN);
    (void)::prctl(PR_SET_PDEATHSIG, SIGTERM);

    if (::pipe2(g_sigchldPipe, O_NONBLOCK | O_CLOEXEC) != 0) {
        ::_exit(1);
    }
    struct sigaction sa{};
    sa.sa_handler = sigchldHandler;
    sa.sa_flags   = SA_RESTART | SA_NOCLDSTOP;
    ::sigemptyset(&sa.sa_mask);
    ::sigaction(SIGCHLD, &sa, nullptr);

    std::unordered_map<pid_t, int> activeChildren; /* child pid -> doneFd */

    auto reapFinished = [&]() {
        uint8_t drain[64];
        while (::read(g_sigchldPipe[0], drain, sizeof(drain)) > 0) {}
        for (;;) {
            int status = 0;
            pid_t p = ::waitpid(-1, &status, WNOHANG);
            if (p <= 0) break;
            auto it = activeChildren.find(p);
            if (it != activeChildren.end()) {
                int32_t exitCode = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
                (void)writeAllExact(it->second, &exitCode, sizeof(exitCode));
                ::close(it->second);
                activeChildren.erase(it);
            }
        }
    };

    for (;;) {
        struct pollfd pfds[2];
        pfds[0].fd      = ctrlFd;
        pfds[0].events  = POLLIN;
        pfds[0].revents = 0;
        pfds[1].fd      = g_sigchldPipe[0];
        pfds[1].events  = POLLIN;
        pfds[1].revents = 0;

        int pr = ::poll(pfds, 2, -1);
        if (pr < 0) {
            if (errno == EINTR) {
                reapFinished();
                continue;
            }
            break;
        }
        if (pfds[1].revents & POLLIN) {
            reapFinished();
        }
        if (pfds[0].revents & (POLLIN | POLLHUP | POLLERR)) {
            std::vector<uint8_t> payload;
            std::vector<int> fds;
            if (!recvRpcWithFds(ctrlFd, payload, fds)) {
                break; /* Parent closed control channel */
            }
            BufReader rd(payload);
            uint32_t cmd = 0;
            if (!rd.getU32(cmd) || fds.empty()) {
                for (int fd : fds) ::close(fd);
                continue;
            }

            if (cmd == kZygoteCmdExec) {
                std::string cwd;
                uint32_t nArgs = 0, nEnv = 0, nPass = 0;
                uint8_t fdFlags = 0;
                std::vector<int> pinCpus;
                bool ok = rd.getStr(cwd) && rd.getU32(nArgs);
                std::vector<std::string> args(nArgs);
                for (uint32_t i = 0; ok && i < nArgs; ++i) ok = rd.getStr(args[i]);
                ok = ok && rd.getU32(nEnv);
                std::vector<std::pair<std::string, std::string>> envVec(nEnv);
                for (uint32_t i = 0; ok && i < nEnv; ++i) {
                    ok = rd.getStr(envVec[i].first) && rd.getStr(envVec[i].second);
                }
                ok = ok && rd.getIntVec(pinCpus) && rd.getU8(fdFlags) && rd.getU32(nPass);
                std::vector<std::string> passNames(nPass);
                for (uint32_t i = 0; ok && i < nPass; ++i) ok = rd.getStr(passNames[i]);

                size_t fdPos = 0;
                int doneFd   = (fdPos < fds.size()) ? fds[fdPos++] : -1;
                int inFd     = ((fdFlags & 1u) && fdPos < fds.size()) ? fds[fdPos++] : -1;
                int outFd    = ((fdFlags & 2u) && fdPos < fds.size()) ? fds[fdPos++] : -1;
                int errFd    = ((fdFlags & 4u) && fdPos < fds.size()) ? fds[fdPos++] : -1;
                std::vector<int> extraFds;
                for (uint32_t i = 0; i < nPass && fdPos < fds.size(); ++i) extraFds.push_back(fds[fdPos++]);

                if (!ok || doneFd < 0 || args.empty() || extraFds.size() != nPass) {
                    if (doneFd >= 0) {
                        int32_t errCode = -127;
                        (void)writeAllExact(doneFd, &errCode, sizeof(errCode));
                    }
                    for (int fd : fds) ::close(fd);
                    continue;
                }

                pid_t pid = ::fork();
                if (pid < 0) {
                    int32_t errCode = -126;
                    (void)writeAllExact(doneFd, &errCode, sizeof(errCode));
                    for (int fd : fds) ::close(fd);
                    continue;
                }
                if (pid == 0) {
                    ::signal(SIGCHLD, SIG_DFL);
                    ::signal(SIGPIPE, SIG_DFL);
                    (void)::prctl(PR_SET_PDEATHSIG, SIGTERM);
                    unsetMpiChildEnv();
                    applyCpuPin(pinCpus);
                    if (!cwd.empty() && ::chdir(cwd.c_str()) != 0) ::_exit(126);

                    /* Move extraFds out of 0/1/2 if needed before dup2 */
                    for (size_t i = 0; i < extraFds.size(); ++i) {
                        if (extraFds[i] <= 2) {
                            int nfd = ::fcntl(extraFds[i], F_DUPFD, 3);
                            if (nfd < 0) ::_exit(125);
                            ::close(extraFds[i]);
                            extraFds[i] = nfd;
                        }
                    }
                    if (inFd >= 0)  { ::dup2(inFd,  STDIN_FILENO); }
                    if (outFd >= 0) { ::dup2(outFd, STDOUT_FILENO); }
                    if (errFd >= 0) { ::dup2(errFd, STDERR_FILENO); }

                    for (const auto &kv : envVec) {
                        ::setenv(kv.first.c_str(), kv.second.c_str(), 1);
                    }
                    for (size_t i = 0; i < extraFds.size(); ++i) {
                        clearCloexec(extraFds[i]);
                        ::setenv(passNames[i].c_str(), std::to_string(extraFds[i]).c_str(), 1);
                    }

                    std::vector<char *> cargs;
                    cargs.reserve(args.size() + 1);
                    for (const auto &s : args) cargs.push_back(const_cast<char *>(s.c_str()));
                    cargs.push_back(nullptr);
                    ::execv(args[0].c_str(), cargs.data());
                    ::_exit(127);
                }

                /* Zygote parent: keep doneFd, close all child-specific fds immediately */
                activeChildren[pid] = doneFd;
                if (inFd >= 0)  ::close(inFd);
                if (outFd >= 0) ::close(outFd);
                if (errFd >= 0) ::close(errFd);
                for (int fd : extraFds) ::close(fd);
            } else if (cmd == kZygoteCmdLastzWorker) {
                uint64_t ioShmCap = 0, idxShmCap = 0;
                uint8_t needPrivThp = 0;
                std::vector<int> fullCpus, halfCpus, nodeCpus;
                bool ok = rd.getU64(ioShmCap) && rd.getU64(idxShmCap) &&
                          rd.getU8(needPrivThp) && rd.getIntVec(fullCpus) && rd.getIntVec(halfCpus) &&
                          rd.getIntVec(nodeCpus);

                const size_t wantFds = (idxShmCap > 0) ? 4u : 3u;
                if (!ok || fds.size() < wantFds) {
                    if (!fds.empty() && fds[0] >= 0) {
                        int32_t errCode = -127;
                        (void)writeAllExact(fds[0], &errCode, sizeof(errCode));
                    }
                    for (int fd : fds) ::close(fd);
                    continue;
                }

                int doneFd     = fds[0];
                int compSockFd = fds[1];
                int ioShmFd    = fds[2];
                int idxShmFd   = (idxShmCap > 0) ? fds[3] : -1;

                pid_t pid = ::fork();
                if (pid < 0) {
                    int32_t errCode = -126;
                    (void)writeAllExact(doneFd, &errCode, sizeof(errCode));
                    for (int fd : fds) ::close(fd);
                    continue;
                }
                if (pid == 0) {
                    ::signal(SIGCHLD, SIG_DFL);
                    ::signal(SIGPIPE, SIG_IGN);
                    (void)::prctl(PR_SET_PDEATHSIG, SIGTERM);
                    ::close(ctrlFd);
                    ::close(g_sigchldPipe[0]);
                    ::close(g_sigchldPipe[1]);
                    ::close(doneFd);
                    for (const auto &kv : activeChildren) ::close(kv.second);

                    applyCpuPin(!halfCpus.empty() ? halfCpus : fullCpus);

                    uint8_t *shmBuf = static_cast<uint8_t *>(
                        ::mmap(nullptr, ioShmCap, PROT_READ | PROT_WRITE, MAP_SHARED, ioShmFd, 0));
                    ::close(ioShmFd);
                    if (shmBuf == MAP_FAILED) ::_exit(124);

                    void *idxShmPtr = nullptr;
                    if (idxShmFd >= 0 && idxShmCap > 0) {
                        idxShmPtr = ::mmap(nullptr, idxShmCap, PROT_READ | PROT_WRITE, MAP_SHARED, idxShmFd, 0);
                        ::close(idxShmFd);
                        if (idxShmPtr == MAP_FAILED) idxShmPtr = nullptr;
                    }

                    runZygoteLastzCompanionLoop(compSockFd, shmBuf, static_cast<size_t>(ioShmCap),
                                                 idxShmPtr, static_cast<size_t>(idxShmCap),
                                                 needPrivThp != 0, fullCpus, halfCpus, nodeCpus);
                    ::_exit(0);
                }

                activeChildren[pid] = doneFd;
                ::close(compSockFd);
                ::close(ioShmFd);
                if (idxShmFd >= 0) ::close(idxShmFd);
            } else {
                for (int fd : fds) ::close(fd);
            }
        }
    }

    for (const auto &kv : activeChildren) {
        (void)::kill(kv.first, SIGTERM);
    }
    for (const auto &kv : activeChildren) {
        int st = 0;
        (void)::waitpid(kv.first, &st, 0);
        ::close(kv.second);
    }
    ::close(ctrlFd);
    ::close(g_sigchldPipe[0]);
    ::close(g_sigchldPipe[1]);
    ::_exit(0);
}

} // namespace

int createUnlinkedShmFd(size_t bytes, const char *tag) {
    char tmpl[128];
    const char *dir = "/dev/shm";
    struct stat st{};
    if (::stat(dir, &st) != 0 || !S_ISDIR(st.st_mode)) dir = "/tmp";
    std::snprintf(tmpl, sizeof(tmpl), "%s/rc_%s_XXXXXX", dir, tag ? tag : "shm");
    int fd = ::mkostemp(tmpl, O_CLOEXEC);
    if (fd < 0 && std::strcmp(dir, "/tmp") != 0) {
        std::snprintf(tmpl, sizeof(tmpl), "/tmp/rc_%s_XXXXXX", tag ? tag : "shm");
        fd = ::mkostemp(tmpl, O_CLOEXEC);
    }
    if (fd < 0) return -1;
    (void)::unlink(tmpl); /* Immediately unlinked -> 0 leaked files guaranteed even on SIGKILL! */
    if (bytes > 0 && ::ftruncate(fd, static_cast<off_t>(bytes)) != 0) {
        ::close(fd);
        return -1;
    }
    return fd;
}

void ZygoteClient::initBeforeMpi() {
    /* Belt-and-suspenders IB/UCX fork safety before MPI_Init_thread */
    ::setenv("RDMAV_FORK_SAFE", "1", 0);
    ::setenv("IBV_FORK_SAFE", "1", 0);

    if (g_zygoteCtrlFd >= 0) return;
    int sv[2] = {-1, -1};
    if (::socketpair(AF_UNIX, SOCK_STREAM | SOCK_CLOEXEC, 0, sv) != 0) {
        throw std::runtime_error("Zygote socketpair() failed");
    }
    pid_t pid = ::fork();
    if (pid < 0) {
        ::close(sv[0]);
        ::close(sv[1]);
        throw std::runtime_error("Zygote pre-MPI fork() failed");
    }
    if (pid == 0) {
        ::close(sv[0]);
        runZygoteServer(sv[1]);
        ::_exit(0);
    }
    ::close(sv[1]);
    g_zygoteCtrlFd = sv[0];
    g_zygotePid    = pid;
}

bool ZygoteClient::isActive() noexcept {
    return g_zygoteCtrlFd >= 0;
}

void ZygoteClient::shutdown() {
    std::lock_guard<std::mutex> lk(g_zygoteMtx);
    if (g_zygoteCtrlFd >= 0) {
        ::close(g_zygoteCtrlFd);
        g_zygoteCtrlFd = -1;
    }
    if (g_zygotePid > 0) {
        int st = 0;
        (void)::waitpid(g_zygotePid, &st, 0);
        g_zygotePid = -1;
    }
}

int ZygoteAsyncChild::waitExit() {
    if (doneFd < 0) return -1;
    int32_t code = -1;
    if (!readAllExact(doneFd, &code, sizeof(code))) code = -1;
    ::close(doneFd);
    doneFd = -1;
    return static_cast<int>(code);
}

void ZygoteAsyncChild::closeFds() {
    if (doneFd >= 0) { ::close(doneFd); doneFd = -1; }
    if (errFd >= 0)  { ::close(errFd);  errFd  = -1; }
}

ZygoteAsyncChild ZygoteClient::spawnAsync(const std::vector<std::string> &args,
                                          const std::string &cwd,
                                          const std::vector<std::pair<std::string, std::string>> &extraEnv,
                                          const std::vector<int> &pinCpus,
                                          int stdinFd,
                                          int stdoutFd,
                                          int stderrFd,
                                          const std::vector<std::pair<std::string, int>> &passEnvFds) {
    if (g_zygoteCtrlFd < 0) {
        throw std::runtime_error("ZygoteClient::spawnAsync called before initBeforeMpi()");
    }
    int donePipe[2] = {-1, -1};
    if (::pipe2(donePipe, O_CLOEXEC) != 0) {
        throw std::runtime_error("pipe2(donePipe) failed in ZygoteClient::spawnAsync");
    }

    BufWriter wr;
    wr.putU32(kZygoteCmdExec);
    wr.putStr(cwd);
    wr.putU32(static_cast<uint32_t>(args.size()));
    for (const auto &a : args) wr.putStr(a);
    wr.putU32(static_cast<uint32_t>(extraEnv.size()));
    for (const auto &kv : extraEnv) { wr.putStr(kv.first); wr.putStr(kv.second); }
    wr.putIntVec(pinCpus);
    uint8_t fdFlags = 0;
    if (stdinFd >= 0)  fdFlags |= 1u;
    if (stdoutFd >= 0) fdFlags |= 2u;
    if (stderrFd >= 0) fdFlags |= 4u;
    wr.putU8(fdFlags);
    wr.putU32(static_cast<uint32_t>(passEnvFds.size()));
    for (const auto &pf : passEnvFds) wr.putStr(pf.first);

    std::vector<int> sendFds;
    sendFds.push_back(donePipe[1]);
    if (stdinFd >= 0)  sendFds.push_back(stdinFd);
    if (stdoutFd >= 0) sendFds.push_back(stdoutFd);
    if (stderrFd >= 0) sendFds.push_back(stderrFd);
    for (const auto &pf : passEnvFds) sendFds.push_back(pf.second);

    bool ok = false;
    {
        std::lock_guard<std::mutex> lk(g_zygoteMtx);
        ok = sendRpcWithFds(g_zygoteCtrlFd, wr.buf, sendFds);
    }
    ::close(donePipe[1]);
    if (!ok) {
        ::close(donePipe[0]);
        throw std::runtime_error("Failed sending spawn RPC to Zygote server");
    }

    ZygoteAsyncChild child;
    child.doneFd = donePipe[0];
    return child;
}

ZygoteSubprocResult ZygoteClient::runSubprocess(const ZygoteSubprocRequest &req) {
    int inPipe[2]  = {-1, -1};
    int outPipe[2] = {-1, -1};
    int errPipe[2] = {-1, -1};
    int outFileFd  = -1;

    if (req.stdinData && ::pipe2(inPipe, O_CLOEXEC) != 0) throw std::runtime_error("pipe2(inPipe) failed");
    if (!req.stdoutFilePath.empty()) {
        int fl = O_WRONLY | O_CREAT | O_CLOEXEC | (req.appendStdout ? O_APPEND : O_TRUNC);
        outFileFd = ::open(req.stdoutFilePath.c_str(), fl, 0644);
        if (outFileFd < 0) {
            if (inPipe[0] >= 0) { ::close(inPipe[0]); ::close(inPipe[1]); }
            throw std::runtime_error("Cannot open stdout file " + req.stdoutFilePath);
        }
    } else if (::pipe2(outPipe, O_CLOEXEC) != 0) {
        if (inPipe[0] >= 0) { ::close(inPipe[0]); ::close(inPipe[1]); }
        throw std::runtime_error("pipe2(outPipe) failed");
    }
    if (::pipe2(errPipe, O_CLOEXEC) != 0) {
        if (inPipe[0] >= 0) { ::close(inPipe[0]); ::close(inPipe[1]); }
        if (outPipe[0] >= 0) { ::close(outPipe[0]); ::close(outPipe[1]); }
        if (outFileFd >= 0) ::close(outFileFd);
        throw std::runtime_error("pipe2(errPipe) failed");
    }

    ZygoteAsyncChild child = spawnAsync(
        req.args, req.cwd, req.extraEnv, req.pinCpus,
        req.stdinData ? inPipe[0] : -1,
        (outFileFd >= 0) ? outFileFd : outPipe[1],
        errPipe[1],
        req.passEnvFds);

    if (inPipe[0] >= 0)  ::close(inPipe[0]);
    if (outPipe[1] >= 0) ::close(outPipe[1]);
    if (outFileFd >= 0)  ::close(outFileFd);
    ::close(errPipe[1]);

    std::thread writerThread;
    if (req.stdinData) {
        writerThread = std::thread([fd = inPipe[1], data = req.stdinData]() {
            (void)writeAllExact(fd, data->data(), data->size());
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

    ZygoteSubprocResult res;
    std::thread errThread(drainFd, errPipe[0], std::ref(res.stderrBytes));
    if (outPipe[0] >= 0) {
        drainFd(outPipe[0], res.stdoutBytes);
    }
    if (writerThread.joinable()) writerThread.join();
    errThread.join();

    res.exitCode = child.waitExit();
    if (req.checkZero && res.exitCode != 0) {
        std::ostringstream oss;
        oss << "Zygote subprocess failed (rc=" << res.exitCode << "):";
        for (const auto &a : req.args) oss << " " << a;
        if (!res.stderrBytes.empty()) oss << "\nSTDERR:\n" << res.stderrBytes;
        throw std::runtime_error(oss.str());
    }
    return res;
}

bool ZygoteClient::spawnLastzCompanionRaw(int compSockFd,
                                          int ioShmFd,
                                          size_t ioShmCap,
                                          int idxShmFd,
                                          size_t idxShmCap,
                                          bool needPrivThp,
                                          const std::vector<int> &fullCpus,
                                          const std::vector<int> &halfCpus,
                                          const std::vector<int> &nodeCpus,
                                          int &outDoneFd) {
    outDoneFd = -1;
    if (g_zygoteCtrlFd < 0) return false;

    int donePipe[2] = {-1, -1};
    if (::pipe2(donePipe, O_CLOEXEC) != 0) return false;

    BufWriter wr;
    wr.putU32(kZygoteCmdLastzWorker);
    wr.putU64(static_cast<uint64_t>(ioShmCap));
    wr.putU64(static_cast<uint64_t>(idxShmCap));
    wr.putU8(needPrivThp ? 1u : 0u);
    wr.putIntVec(fullCpus);
    wr.putIntVec(halfCpus);
    wr.putIntVec(nodeCpus);

    std::vector<int> sendFds = {donePipe[1], compSockFd, ioShmFd};
    if (idxShmCap > 0 && idxShmFd >= 0) sendFds.push_back(idxShmFd);

    bool ok = false;
    {
        std::lock_guard<std::mutex> lk(g_zygoteMtx);
        ok = sendRpcWithFds(g_zygoteCtrlFd, wr.buf, sendFds);
    }
    ::close(donePipe[1]);
    if (!ok) {
        ::close(donePipe[0]);
        return false;
    }
    outDoneFd = donePipe[0];
    return true;
}

bool ZygoteLastzCompanion::start(size_t ioShmCap,
                                 int idxShmFd,
                                 size_t idxShmCap,
                                 bool needPrivThp,
                                 const std::vector<int> &fullCpus,
                                 const std::vector<int> &halfCpus,
                                 const std::vector<int> &nodeCpus) {
    shutdown();
    int sv[2] = {-1, -1};
    if (::socketpair(AF_UNIX, SOCK_STREAM | SOCK_CLOEXEC, 0, sv) != 0) return false;

    int ioShmFd = createUnlinkedShmFd(ioShmCap, "lz_io");
    if (ioShmFd < 0) {
        ::close(sv[0]);
        ::close(sv[1]);
        return false;
    }
    void *mp = ::mmap(nullptr, ioShmCap, PROT_READ | PROT_WRITE, MAP_SHARED, ioShmFd, 0);
    if (mp == MAP_FAILED) {
        ::close(ioShmFd);
        ::close(sv[0]);
        ::close(sv[1]);
        return false;
    }

    int doneFd = -1;
    bool ok = ZygoteClient::spawnLastzCompanionRaw(
        sv[1], ioShmFd, ioShmCap, idxShmFd, idxShmCap, needPrivThp, fullCpus, halfCpus, nodeCpus, doneFd);
    ::close(sv[1]);
    ::close(ioShmFd);
    if (!ok) {
        ::munmap(mp, ioShmCap);
        ::close(sv[0]);
        return false;
    }

    sockFd_ = sv[0];
    doneFd_ = doneFd;
    shmBuf_ = static_cast<uint8_t *>(mp);
    shmCap_ = ioShmCap;
    return true;
}

int ZygoteLastzCompanion::setTarget(const std::string &key,
                                    const std::vector<std::string> &lzArgs,
                                    const char *targetFaData,
                                    size_t targetFaLen,
                                    int threads,
                                    int extShmMode,
                                    int affinityMode) {
    if (sockFd_ < 0) return -1;
    CompReqHdr req{};
    req.cmd          = kCompCmdSetTarget;
    req.threads      = threads;
    req.extShmMode   = extShmMode;
    req.affinityMode = affinityMode;
    req.payloadLen   = targetFaLen;
    req.viaShm       = (targetFaLen <= shmCap_) ? 1u : 0u;
    req.numArgs      = static_cast<uint32_t>(lzArgs.size());
    req.keyLen       = key.size();

    if (req.viaShm && targetFaLen > 0) {
        std::memcpy(shmBuf_, targetFaData, targetFaLen);
    }
    if (!writeAllExact(sockFd_, &req, sizeof(req))) return -1;
    if (!key.empty() && !writeAllExact(sockFd_, key.data(), key.size())) return -1;
    for (const auto &a : lzArgs) {
        uint32_t alen = static_cast<uint32_t>(a.size());
        if (!writeAllExact(sockFd_, &alen, sizeof(alen))) return -1;
        if (alen > 0 && !writeAllExact(sockFd_, a.data(), alen)) return -1;
    }
    if (!req.viaShm && targetFaLen > 0) {
        if (!writeAllExact(sockFd_, targetFaData, targetFaLen)) return -1;
    }

    int32_t ack = -1;
    if (!readAllExact(sockFd_, &ack, sizeof(ack))) return -1;
    return static_cast<int>(ack);
}

int ZygoteLastzCompanion::alignQuery(const char *queryFaData,
                                     size_t queryFaLen,
                                     int threads,
                                     int affinityMode,
                                     std::vector<uint8_t> &dynRespBuf,
                                     ZygoteBpafRespHdr &outRespHdr,
                                     RcBpafBlock &outBpafView) {
    outRespHdr  = ZygoteBpafRespHdr{};
    outBpafView = RcBpafBlock{};
    if (sockFd_ < 0) return -1;

    CompReqHdr req{};
    req.cmd          = kCompCmdAlignQuery;
    req.threads      = threads;
    req.affinityMode = affinityMode;
    req.payloadLen   = queryFaLen;
    req.viaShm       = (queryFaLen <= shmCap_) ? 1u : 0u;

    if (req.viaShm && queryFaLen > 0) {
        std::memcpy(shmBuf_, queryFaData, queryFaLen);
    }
    if (!writeAllExact(sockFd_, &req, sizeof(req))) return -1;
    if (!req.viaShm && queryFaLen > 0) {
        if (!writeAllExact(sockFd_, queryFaData, queryFaLen)) return -1;
    }

    if (!readAllExact(sockFd_, &outRespHdr, sizeof(outRespHdr))) return -1;
    if (outRespHdr.status != 0) return outRespHdr.status;

    if (outRespHdr.numRecords > 0) {
        if (outRespHdr.viaShm) {
            outBpafView = viewBpafFromWire(outRespHdr, shmBuf_);
        } else {
            dynRespBuf.resize(static_cast<size_t>(outRespHdr.totalWireSize));
            if (outRespHdr.totalWireSize > 0 && !readAllExact(sockFd_, dynRespBuf.data(), dynRespBuf.size())) {
                return -1;
            }
            outBpafView = viewBpafFromWire(outRespHdr, dynRespBuf.data());
        }
    }
    return 0;
}

void ZygoteLastzCompanion::dropTarget() {
    if (sockFd_ < 0) return;
    CompReqHdr req{};
    req.cmd = kCompCmdDropTarget;
    if (writeAllExact(sockFd_, &req, sizeof(req))) {
        int32_t ack = 0;
        (void)readAllExact(sockFd_, &ack, sizeof(ack));
    }
}

void ZygoteLastzCompanion::shutdown() {
    if (sockFd_ >= 0) {
        CompReqHdr q{};
        q.cmd = kCompCmdQuit;
        (void)writeAllExact(sockFd_, &q, sizeof(q));
        ::close(sockFd_);
        sockFd_ = -1;
    }
    if (doneFd_ >= 0) {
        int32_t code = 0;
        (void)readAllExact(doneFd_, &code, sizeof(code));
        ::close(doneFd_);
        doneFd_ = -1;
    }
    if (shmBuf_ && shmBuf_ != MAP_FAILED && shmCap_ > 0) {
        (void)::munmap(shmBuf_, shmCap_);
        shmBuf_ = nullptr;
        shmCap_ = 0;
    }
}

} // namespace rc_engine
