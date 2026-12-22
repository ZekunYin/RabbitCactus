#ifndef RC_ENGINE_ZYGOTE_H_
#define RC_ENGINE_ZYGOTE_H_

#include "../../include/rc_core/rc_types.h"

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace rc_engine {

struct ZygoteSubprocRequest {
    std::vector<std::string>                         args;
    std::string                                      cwd;
    std::vector<std::pair<std::string, std::string>> extraEnv;
    std::vector<int>                                 pinCpus;
    const std::string                               *stdinData      = nullptr;
    std::string                                      stdoutFilePath;
    bool                                             appendStdout   = false;
    bool                                             checkZero      = true;
    /* Extra fds to inherit into child, exposed via env var `<name>=<child_fd>` */
    std::vector<std::pair<std::string, int>>         passEnvFds;
};

struct ZygoteSubprocResult {
    int         exitCode = 0;
    std::string stdoutBytes;
    std::string stderrBytes;
};

/* Handle for an asynchronous spawned child (e.g., consolidated with handshake pipes or Dist-BAR). */
struct ZygoteAsyncChild {
    int doneFd = -1;
    int errFd  = -1;

    int waitExit();
    void closeFds();
    ~ZygoteAsyncChild() { closeFds(); }
    ZygoteAsyncChild() = default;
    ZygoteAsyncChild(const ZygoteAsyncChild &) = delete;
    ZygoteAsyncChild &operator=(const ZygoteAsyncChild &) = delete;
    ZygoteAsyncChild(ZygoteAsyncChild &&o) noexcept : doneFd(o.doneFd), errFd(o.errFd) {
        o.doneFd = -1;
        o.errFd  = -1;
    }
    ZygoteAsyncChild &operator=(ZygoteAsyncChild &&o) noexcept {
        if (this != &o) {
            closeFds();
            doneFd   = o.doneFd;
            errFd    = o.errFd;
            o.doneFd = -1;
            o.errFd  = -1;
        }
        return *this;
    }
};

/* Wire header for persistent LASTZ companion responses (matches v9 NumaCompanionHandle). */
struct ZygoteBpafRespHdr {
    int32_t  status        = 0;
    uint32_t viaShm        = 0;
    uint64_t totalWireSize = 0;
    uint64_t numRecords    = 0;
    uint64_t numCigarOps   = 0;
    uint64_t numNames      = 0;
    uint64_t nameBytes     = 0;
};

/* Create an immediately-unlinked shared-memory fd (zero /dev/shm file leaks even on SIGKILL!). */
int createUnlinkedShmFd(size_t bytes, const char *tag);

/* Persistent LASTZ companion worker spawned via Pre-MPI Zygote (zero fork() in MPI process!). */
class ZygoteLastzCompanion {
public:
    ZygoteLastzCompanion() = default;
    ~ZygoteLastzCompanion() { shutdown(); }
    ZygoteLastzCompanion(const ZygoteLastzCompanion &) = delete;
    ZygoteLastzCompanion &operator=(const ZygoteLastzCompanion &) = delete;

    bool start(size_t ioShmCap,
               int idxShmFd,
               size_t idxShmCap,
               bool needPrivThp,
               const std::vector<int> &fullCpus,
               const std::vector<int> &halfCpus,
               const std::vector<int> &nodeCpus = {});

    bool isRunning() const noexcept { return sockFd_ >= 0; }

    int setTarget(const std::string &key,
                  const std::vector<std::string> &lzArgs,
                  const char *targetFaData,
                  size_t targetFaLen,
                  int threads,
                  int extShmMode,
                  int affinityMode);

    int alignQuery(const char *queryFaData,
                   size_t queryFaLen,
                   int threads,
                   int affinityMode,
                   std::vector<uint8_t> &dynRespBuf,
                   ZygoteBpafRespHdr &outRespHdr,
                   RcBpafBlock &outBpafView);

    void dropTarget();
    void shutdown();

private:
    int      sockFd_   = -1;
    int      doneFd_   = -1;
    uint8_t *shmBuf_   = nullptr;
    size_t   shmCap_   = 0;
};

/*
 * Process-wide Pre-MPI Zygote client.
 * Call `initBeforeMpi()` as the VERY FIRST operation in `main()`, strictly BEFORE `MPI_Init_thread()`.
 * Thereafter, the MPI process NEVER calls `fork()` — eliminating InfiniBand UCX RDMA COW corruption
 * and multi-gigabyte PTE-copy latency across all supercomputer MPI stacks.
 */
class ZygoteClient {
public:
    static void initBeforeMpi();
    static bool isActive() noexcept;
    static void shutdown();

    static ZygoteSubprocResult runSubprocess(const ZygoteSubprocRequest &req);

    /* Spawn an external executable asynchronously (caller owns stdin/stdout/stderr/passFds). */
    static ZygoteAsyncChild spawnAsync(const std::vector<std::string> &args,
                                       const std::string &cwd,
                                       const std::vector<std::pair<std::string, std::string>> &extraEnv,
                                       const std::vector<int> &pinCpus,
                                       int stdinFd,
                                       int stdoutFd,
                                       int stderrFd,
                                       const std::vector<std::pair<std::string, int>> &passEnvFds);

    /* Internal helper used by ZygoteLastzCompanion::start */
    static bool spawnLastzCompanionRaw(int compSockFd,
                                       int ioShmFd,
                                       size_t ioShmCap,
                                       int idxShmFd,
                                       size_t idxShmCap,
                                       bool needPrivThp,
                                       const std::vector<int> &fullCpus,
                                       const std::vector<int> &halfCpus,
                                       const std::vector<int> &nodeCpus,
                                       int &outDoneFd);
};

} // namespace rc_engine

#endif /* RC_ENGINE_ZYGOTE_H_ */
