#include "rc_mpi_transport.h"

#include <algorithm>
#include <cstring>
#include <stdexcept>

namespace rc_engine {

namespace {
constexpr size_t kMaxMpiChunk = 1ULL << 30; /* 1 GiB per MPI call to avoid 32-bit int count overflow */
}

MpiTransport::MpiTransport(int *argc, char ***argv) {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
        int provided = 0;
        MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
        ownsFinalize_ = true;
    }

    MPI_Comm_rank(MPI_COMM_WORLD, &worldRank_);
    MPI_Comm_size(MPI_COMM_WORLD, &worldSize_);

    /* Split into shared-memory physical node communicators */
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, worldRank_, MPI_INFO_NULL, &nodeComm_);
    MPI_Comm_rank(nodeComm_, &nodeRank_);
    MPI_Comm_size(nodeComm_, &nodeSize_);

    /* Assign dense nodeId_ in [0, numNodes_) via communicator of node_local_rank == 0 leaders */
    int color = (nodeRank_ == 0) ? 0 : MPI_UNDEFINED;
    MPI_Comm_split(MPI_COMM_WORLD, color, worldRank_, &nodeRootsComm_);
    if (nodeRank_ == 0) {
        MPI_Comm_rank(nodeRootsComm_, &nodeId_);
        MPI_Comm_size(nodeRootsComm_, &numNodes_);
    }
    MPI_Bcast(&nodeId_, 1, MPI_INT, 0, nodeComm_);
    MPI_Bcast(&numNodes_, 1, MPI_INT, 0, nodeComm_);
}

MpiTransport::~MpiTransport() {
    if (nodeRootsComm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&nodeRootsComm_);
        nodeRootsComm_ = MPI_COMM_NULL;
    }
    if (nodeComm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&nodeComm_);
        nodeComm_ = MPI_COMM_NULL;
    }
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (ownsFinalize_ && !finalized) {
        MPI_Finalize();
    }
}

void MpiTransport::barrier() {
    MPI_Barrier(MPI_COMM_WORLD);
}

void MpiTransport::node_barrier() {
    MPI_Barrier(nodeComm_);
}

void MpiTransport::bcast_bytes(int root_rank, std::vector<uint8_t> &buf) {
    uint64_t totalLen = (worldRank_ == root_rank) ? static_cast<uint64_t>(buf.size()) : 0ULL;
    MPI_Bcast(&totalLen, 1, MPI_UINT64_T, root_rank, MPI_COMM_WORLD);
    if (worldRank_ != root_rank) {
        buf.resize(static_cast<size_t>(totalLen));
    }
    size_t off = 0;
    while (off < totalLen) {
        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunk, static_cast<size_t>(totalLen) - off));
        MPI_Bcast(buf.data() + off, chunk, MPI_BYTE, root_rank, MPI_COMM_WORLD);
        off += static_cast<size_t>(chunk);
    }
}

void MpiTransport::bcast_string(int root_rank, std::string &str) {
    uint64_t totalLen = (worldRank_ == root_rank) ? static_cast<uint64_t>(str.size()) : 0ULL;
    MPI_Bcast(&totalLen, 1, MPI_UINT64_T, root_rank, MPI_COMM_WORLD);
    if (worldRank_ != root_rank) {
        str.resize(static_cast<size_t>(totalLen));
    }
    size_t off = 0;
    while (off < totalLen) {
        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunk, static_cast<size_t>(totalLen) - off));
        MPI_Bcast(&str[0] + off, chunk, MPI_CHAR, root_rank, MPI_COMM_WORLD);
        off += static_cast<size_t>(chunk);
    }
}

void *MpiTransport::alloc_node_shared(size_t bytes, void **win_handle_out) {
    if (!win_handle_out) return nullptr;
    MPI_Win *winPtr = new MPI_Win(MPI_WIN_NULL);
    MPI_Aint localAlloc = (nodeRank_ == 0) ? static_cast<MPI_Aint>(std::max<size_t>(bytes, 1u)) : 0;
    void *basePtr = nullptr;

    int rc = MPI_Win_allocate_shared(localAlloc, 1, MPI_INFO_NULL, nodeComm_, &basePtr, winPtr);
    if (rc != MPI_SUCCESS) {
        delete winPtr;
        throw std::runtime_error("MPI_Win_allocate_shared failed");
    }

    if (nodeRank_ != 0) {
        MPI_Aint qSize = 0;
        int dispUnit = 1;
        MPI_Win_shared_query(*winPtr, 0, &qSize, &dispUnit, &basePtr);
    }
    MPI_Win_fence(0, *winPtr);
    *win_handle_out = winPtr;
    return basePtr;
}

void MpiTransport::free_node_shared(void * /*ptr*/, size_t /*bytes*/, void *win_handle) {
    if (!win_handle) return;
    MPI_Win *winPtr = static_cast<MPI_Win *>(win_handle);
    if (*winPtr != MPI_WIN_NULL) {
        MPI_Win_fence(0, *winPtr);
        MPI_Win_free(winPtr);
    }
    delete winPtr;
}

uint64_t MpiTransport::write_ordered_at_all(const std::string &path,
                                            std::span<const uint8_t> local_chunk,
                                            std::span<const uint8_t> rank0_prefix,
                                            std::span<const uint8_t> last_rank_suffix) {
    std::vector<uint8_t> combined;
    const bool hasPrefix = (worldRank_ == 0 && !rank0_prefix.empty());
    const bool hasSuffix = (worldRank_ == worldSize_ - 1 && !last_rank_suffix.empty());

    std::span<const uint8_t> payload = local_chunk;
    if (hasPrefix || hasSuffix) {
        combined.reserve((hasPrefix ? rank0_prefix.size() : 0) +
                         local_chunk.size() +
                         (hasSuffix ? last_rank_suffix.size() : 0));
        if (hasPrefix) combined.insert(combined.end(), rank0_prefix.begin(), rank0_prefix.end());
        combined.insert(combined.end(), local_chunk.begin(), local_chunk.end());
        if (hasSuffix) combined.insert(combined.end(), last_rank_suffix.begin(), last_rank_suffix.end());
        payload = std::span<const uint8_t>(combined.data(), combined.size());
    }

    const uint64_t myLen = static_cast<uint64_t>(payload.size());
    uint64_t myOffset    = 0;
    MPI_Exscan(&myLen, &myOffset, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (worldRank_ == 0) myOffset = 0;

    uint64_t totalBytes = myOffset + myLen;
    MPI_Bcast(&totalBytes, 1, MPI_UINT64_T, worldSize_ - 1, MPI_COMM_WORLD);

    /* Remove pre-existing file on rank 0 so truncation is exact */
    if (worldRank_ == 0) {
        MPI_File_delete(path.c_str(), MPI_INFO_NULL);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    MPI_File fh = MPI_FILE_NULL;
    int rc = MPI_File_open(MPI_COMM_WORLD, path.c_str(),
                           MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
    if (rc != MPI_SUCCESS) {
        throw std::runtime_error("MPI_File_open failed on " + path);
    }

    /* Collective write (chunked if > 1 GiB on any rank) */
    uint64_t maxMyLen = 0;
    MPI_Allreduce(&myLen, &maxMyLen, 1, MPI_UINT64_T, MPI_MAX, MPI_COMM_WORLD);
    const size_t nPasses = std::max<size_t>(1, (static_cast<size_t>(maxMyLen) + kMaxMpiChunk - 1) / kMaxMpiChunk);

    for (size_t pass = 0; pass < nPasses; ++pass) {
        size_t start = pass * kMaxMpiChunk;
        int count = 0;
        const uint8_t *ptr = payload.data();
        if (start < payload.size()) {
            count = static_cast<int>(std::min<size_t>(kMaxMpiChunk, payload.size() - start));
            ptr   = payload.data() + start;
        }
        MPI_Status st{};
        rc = MPI_File_write_at_all(fh, static_cast<MPI_Offset>(myOffset + start),
                                   ptr, count, MPI_BYTE, &st);
        if (rc != MPI_SUCCESS) {
            MPI_File_close(&fh);
            throw std::runtime_error("MPI_File_write_at_all failed on " + path);
        }
    }

    MPI_File_close(&fh);
    return totalBytes;
}

void MpiTransport::send_string(int dst_rank, int tag, const std::string &s) const {
    uint64_t len = static_cast<uint64_t>(s.size());
    MPI_Send(&len, 1, MPI_UINT64_T, dst_rank, tag, MPI_COMM_WORLD);
    size_t off = 0;
    while (off < len) {
        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunk, static_cast<size_t>(len) - off));
        MPI_Send(s.data() + off, chunk, MPI_CHAR, dst_rank, tag + 1, MPI_COMM_WORLD);
        off += static_cast<size_t>(chunk);
    }
}

std::string MpiTransport::recv_string(int src_rank, int tag, int *actual_src_out) const {
    MPI_Status st{};
    uint64_t len = 0;
    MPI_Recv(&len, 1, MPI_UINT64_T, src_rank, tag, MPI_COMM_WORLD, &st);
    const int realSrc = st.MPI_SOURCE;
    if (actual_src_out) *actual_src_out = realSrc;

    std::string out(static_cast<size_t>(len), '\0');
    size_t off = 0;
    while (off < len) {
        int chunk = static_cast<int>(std::min<size_t>(kMaxMpiChunk, static_cast<size_t>(len) - off));
        MPI_Recv(&out[0] + off, chunk, MPI_CHAR, realSrc, tag + 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        off += static_cast<size_t>(chunk);
    }
    return out;
}

} // namespace rc_engine
