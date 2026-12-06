#ifndef RC_ENGINE_MPI_TRANSPORT_H_
#define RC_ENGINE_MPI_TRANSPORT_H_

#include "../../include/rc_core/rc_transport.h"

#ifndef OMPI_SKIP_MPICXX
#define OMPI_SKIP_MPICXX 1
#endif
#ifndef MPICH_SKIP_MPICXX
#define MPICH_SKIP_MPICXX 1
#endif
#include <mpi.h>
#include <cstdint>
#include <string>
#include <vector>

namespace rc_engine {

class MpiTransport final : public rc::RcTransport {
public:
    MpiTransport(int *argc, char ***argv);
    ~MpiTransport() override;

    int rank() const noexcept override { return worldRank_; }
    int world_size() const noexcept override { return worldSize_; }
    int node_local_rank() const noexcept override { return nodeRank_; }
    int node_local_size() const noexcept override { return nodeSize_; }

    int node_id() const noexcept { return nodeId_; }
    int num_nodes() const noexcept { return numNodes_; }
    MPI_Comm node_comm() const noexcept { return nodeComm_; }
    MPI_Comm node_roots_comm() const noexcept { return nodeRootsComm_; }

    void barrier() override;
    void node_barrier();

    void bcast_bytes(int root_rank, std::vector<uint8_t> &buf) override;
    void bcast_string(int root_rank, std::string &str);

    void *alloc_node_shared(size_t bytes, void **win_handle_out) override;
    void  free_node_shared(void *ptr, size_t bytes, void *win_handle) override;

    uint64_t write_ordered_at_all(const std::string &path,
                                  std::span<const uint8_t> local_chunk,
                                  std::span<const uint8_t> rank0_prefix,
                                  std::span<const uint8_t> last_rank_suffix) override;

    /* Send/Recv large arbitrary-length string point-to-point safely (chunked <= 1 GiB) */
    void send_string(int dst_rank, int tag, const std::string &s) const;
    std::string recv_string(int src_rank, int tag, int *actual_src_out = nullptr) const;

private:
    bool     ownsFinalize_  = false;
    int      worldRank_     = 0;
    int      worldSize_     = 1;
    int      nodeRank_      = 0;
    int      nodeSize_      = 1;
    int      nodeId_        = 0;
    int      numNodes_      = 1;
    MPI_Comm nodeComm_      = MPI_COMM_NULL;
    MPI_Comm nodeRootsComm_ = MPI_COMM_NULL;
};

} // namespace rc_engine

#endif /* RC_ENGINE_MPI_TRANSPORT_H_ */
