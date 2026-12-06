#ifndef RC_CORE_TRANSPORT_H_
#define RC_CORE_TRANSPORT_H_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace rc {

enum class TaskKind : uint8_t {
    kRedMask      = 1,
    kLastzTile    = 2,
    kPaffyChain   = 3,
    kConsCaf      = 4,
    kConsBarBatch = 5,
    kChalSubtree  = 6,
    kMafChunk     = 7
};

struct ScheduledTask {
    uint64_t task_id       = 0;
    TaskKind kind          = TaskKind::kLastzTile;
    uint32_t target_id     = 0;   /* Target genome/chunk ID for Target-Pinned affinity */
    uint32_t query_id      = 0;
    uint64_t q_begin       = 0;
    uint64_t q_end         = 0;
    uint64_t est_cost      = 0;   /* Seed hit count H or sum(L_i^2) for LPT ordering */
    uint8_t  mem_heavy     = 0;   /* 1 if task requires node CAF memory token */
    std::vector<uint8_t> payload;
};

/*
 * Pluggable execution & data transport layer shared identically between:
 *   - LocalTransport (`MPI=0` -> single-node `dropin/cactus` / `bin/rabbit-cactus`)
 *   - MpiTransport   (`MPI=1` -> cluster `bin/rabbit-cactus-mpi`)
 */
class RcTransport {
public:
    virtual ~RcTransport() = default;

    virtual int rank() const noexcept = 0;
    virtual int world_size() const noexcept = 0;
    virtual int node_local_rank() const noexcept = 0;
    virtual int node_local_size() const noexcept = 0;

    virtual void barrier() = 0;

    /* Broadcast variable-length binary blob (e.g. newly reconstructed `.ref` 2-bit store) from `root_rank`. */
    virtual void bcast_bytes(int root_rank, std::vector<uint8_t> &buf) = 0;

    /* Allocate read-only shared buffer across all ranks on the same physical node (`MPI_Win_allocate_shared` when MPI=1). */
    virtual void *alloc_node_shared(size_t bytes, void **win_handle_out) = 0;
    virtual void  free_node_shared(void *ptr, size_t bytes, void *win_handle) = 0;

    /* Collective offset-computed lock-free parallel file write (`pwrite` when MPI=0, `MPI_Exscan + MPI_File_write_at_all` when MPI=1). */
    virtual uint64_t write_ordered_at_all(const std::string &path,
                                          std::span<const uint8_t> local_chunk,
                                          std::span<const uint8_t> rank0_prefix,
                                          std::span<const uint8_t> last_rank_suffix) = 0;
};

std::unique_ptr<RcTransport> make_local_transport();

} // namespace rc

#endif /* RC_CORE_TRANSPORT_H_ */
