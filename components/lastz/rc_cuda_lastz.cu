#include "rc_cuda_lastz.h"

#include <cuda_runtime.h>
#include <cub/cub.cuh>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr int      kMaxCudaGpus    = 8;
constexpr uint32_t kDiagHashSize   = 65536u;
constexpr uint32_t kDiagHashMask   = 65535u;
constexpr uint32_t kMaxStripSpanBp = 1048576u; /* Up to 1 Mbp per strip */

#define RC_CUDA_CHECK(call)                                                                      \
    do {                                                                                         \
        cudaError_t _err = (call);                                                               \
        if (_err != cudaSuccess) {                                                               \
            std::fprintf(stderr, "[E::rc_cuda_lastz] %s failed at %s:%d: %s\n",                  \
                         #call, __FILE__, __LINE__, cudaGetErrorString(_err));                   \
            return -1;                                                                           \
        }                                                                                        \
    } while (0)

struct GpuConstParams {
    uint32_t t_len;
    uint32_t q_len;
    uint32_t seed_len;
    uint32_t ry_bits;
    uint32_t ag_bits;
    uint32_t with_trans;
    int32_t  xDrop;
    int32_t  hsp_thresh;
    int32_t  max_sub;
    int32_t  has_sentinel;
    int32_t  self_mode;
    uint32_t n_q_parts;
    uint64_t opp_sum;
    uint8_t  ry_shifts[16];
    uint8_t  ag_shifts[16];
    uint16_t rank_to_ag_bit[16];
    uint8_t  u2b_128[128];
    int16_t  msub64[64];
};

struct GpuDeviceState {
    int               cuda_dev     = -1;
    cudaStream_t      stream       = nullptr;

    /* Cached target buffers in VRAM */
    uint64_t          tgt_key_lo   = 0;
    uint64_t          tgt_key_hi   = 0;
    uint32_t          t_len        = 0;
    uint32_t          n_t_seeds    = 0;
    uint32_t          csr_words    = 0;
    uint32_t          csr_groups   = 0;
    bool              tgt_valid    = false;

    uint8_t          *d_t_v        = nullptr; size_t t_v_cap        = 0;
    uint8_t          *d_t_cls_base = nullptr; size_t t_cls_cap      = 0;
    uint8_t          *d_t_cls      = nullptr; /* d_t_cls_base + 64 */
    uint64_t         *d_csr_bm     = nullptr; size_t csr_bm_cap     = 0;
    uint32_t         *d_csr_rank   = nullptr; size_t csr_rank_cap   = 0;
    uint32_t         *d_csr_off    = nullptr; size_t csr_off_cap    = 0;
    uint32_t         *d_pos_arr    = nullptr; size_t pos_arr_cap    = 0;
    int32_t          *d_raw_sub    = nullptr; /* [256 * 256] */

    /* Cached per-strand query buffers in VRAM */
    uint8_t          *d_q_v        = nullptr; size_t q_v_cap        = 0;
    uint8_t          *d_q_cls_base = nullptr; size_t q_cls_cap      = 0;
    uint8_t          *d_q_cls      = nullptr; /* d_q_cls_base + 64 */
    RcCudaPartitionRec *d_q_parts  = nullptr; size_t q_parts_cap    = 0;

    /* Per-strip working buffers */
    uint32_t         *d_qseed_pk   = nullptr; size_t strip_pos_cap  = 0;
    uint32_t         *d_qlim1      = nullptr;
    uint32_t         *d_hit_cnt    = nullptr;
    uint32_t         *d_hit_off    = nullptr;

    uint64_t         *d_hits_a     = nullptr; size_t hits_cap       = 0;
    uint64_t         *d_hits_b     = nullptr;

    uint32_t         *d_grid_buf   = nullptr; size_t grid_u32_cap   = 0;

    RcCudaReplayRec  *d_rep_raw    = nullptr; size_t rep_raw_cap    = 0;
    uint64_t         *d_ord_a      = nullptr;
    uint32_t         *d_idx_a      = nullptr;

    RcCudaReplayRec  *d_rep_sorted = nullptr; size_t rep_sort_cap   = 0;
    uint64_t         *d_ord_b      = nullptr;
    uint32_t         *d_idx_b      = nullptr;
    uint32_t         *d_rep_cnt    = nullptr;

    void             *d_cub_temp   = nullptr; size_t cub_temp_cap   = 0;

    /* Pinned host staging for fast async D2H */
    uint32_t         *h_pinned_cnt = nullptr;
    RcCudaReplayRec  *h_pinned_rep = nullptr; size_t h_pinned_cap   = 0;

    GpuConstParams    base_params{};
};

std::mutex                  g_init_mtx;
std::atomic<uint32_t>       g_dev_mask{0xFFFFFFFFu};
std::atomic<bool>           g_mask_overridden{false};
bool                        g_inited = false;
int                         g_num_gpus = 0;
GpuDeviceState              g_devs[kMaxCudaGpus];
GpuConstParams              g_cur_target_params{};
GpuConstParams              g_cur_query_params{};

template <typename T>
int ensureDeviceBuf(T **ptr, size_t *cap_elems, size_t need_elems) {
    if (need_elems <= *cap_elems) return 0;
    size_t nc = (*cap_elems > 0) ? *cap_elems : 4096u;
    while (nc < need_elems) nc *= 2u;
    if (*ptr != nullptr) {
        cudaFree(*ptr);
        *ptr = nullptr;
        *cap_elems = 0;
    }
    RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(ptr), nc * sizeof(T)));
    *cap_elems = nc;
    return 0;
}

int ensureCubTemp(GpuDeviceState &dev, size_t need_bytes) {
    if (need_bytes <= dev.cub_temp_cap) return 0;
    size_t nc = (dev.cub_temp_cap > 0) ? dev.cub_temp_cap : (4ULL << 20);
    while (nc < need_bytes) nc *= 2u;
    if (dev.d_cub_temp != nullptr) {
        cudaFree(dev.d_cub_temp);
        dev.d_cub_temp = nullptr;
        dev.cub_temp_cap = 0;
    }
    RC_CUDA_CHECK(cudaMalloc(&dev.d_cub_temp, nc));
    dev.cub_temp_cap = nc;
    return 0;
}

int ensurePinnedRep(GpuDeviceState &dev, size_t need_elems) {
    if (need_elems <= dev.h_pinned_cap) return 0;
    size_t nc = (dev.h_pinned_cap > 0) ? dev.h_pinned_cap : 65536u;
    while (nc < need_elems) nc *= 2u;
    if (dev.h_pinned_rep != nullptr) {
        cudaFreeHost(dev.h_pinned_rep);
        dev.h_pinned_rep = nullptr;
        dev.h_pinned_cap = 0;
    }
    RC_CUDA_CHECK(cudaMallocHost(reinterpret_cast<void **>(&dev.h_pinned_rep),
                                 nc * sizeof(RcCudaReplayRec)));
    dev.h_pinned_cap = nc;
    return 0;
}

uint32_t parseEnvDeviceMask() {
    const char *e = std::getenv("RABBITLASTZ_GPU_DEVICES");
    if (!e || !e[0]) return 0xFFFFFFFFu;
    uint32_t m = 0u;
    const char *p = e;
    while (*p) {
        while (*p == ' ' || *p == ',') ++p;
        if (!*p) break;
        char *endp = nullptr;
        long v = std::strtol(p, &endp, 10);
        if (endp == p) break;
        if (v >= 0 && v < 32) m |= (1u << static_cast<uint32_t>(v));
        p = endp;
    }
    return m;
}

void initCudaRuntimeLocked() {
    if (g_inited) return;
    g_inited = true;
    g_num_gpus = 0;

    const char *en = std::getenv("RABBITLASTZ_GPU");
    if (en && en[0] == '0') return;

    uint32_t mask = g_dev_mask.load(std::memory_order_relaxed);
    if (!g_mask_overridden.load(std::memory_order_relaxed)) {
        mask &= parseEnvDeviceMask();
    }
    if (mask == 0u) return;

    int raw_count = 0;
    if (cudaGetDeviceCount(&raw_count) != cudaSuccess || raw_count <= 0) {
        (void)cudaGetLastError();
        return;
    }

    std::vector<int> chosen;
    for (int d = 0; d < raw_count && static_cast<int>(chosen.size()) < kMaxCudaGpus; ++d) {
        if ((mask >> static_cast<uint32_t>(d)) & 1u) {
            chosen.push_back(d);
        }
    }
    if (chosen.empty()) return;

    std::vector<int> ok(chosen.size(), 0);
    std::vector<std::thread> init_threads;
    init_threads.reserve(chosen.size());
    for (size_t s = 0; s < chosen.size(); ++s) {
        init_threads.emplace_back([&, s]() {
            int dev_id = chosen[s];
            if (cudaSetDevice(dev_id) != cudaSuccess) return;
            GpuDeviceState &st = g_devs[s];
            st.cuda_dev = dev_id;
            if (cudaStreamCreateWithFlags(&st.stream, cudaStreamNonBlocking) != cudaSuccess) return;
            if (cudaMalloc(reinterpret_cast<void **>(&st.d_raw_sub), 256u * 256u * sizeof(int32_t)) != cudaSuccess) return;
            if (cudaMalloc(reinterpret_cast<void **>(&st.d_rep_cnt), sizeof(uint32_t)) != cudaSuccess) return;
            if (cudaMallocHost(reinterpret_cast<void **>(&st.h_pinned_cnt), 2 * sizeof(uint32_t)) != cudaSuccess) return;
            ok[s] = 1;
        });
    }
    for (auto &th : init_threads) th.join();

    for (size_t s = 0; s < chosen.size(); ++s) {
        if (!ok[s]) {
            g_num_gpus = 0;
            return;
        }
    }
    g_num_gpus = static_cast<int>(chosen.size());
}

/* ============================================================================
 * Device Helpers & Exact Mode 1A Kernels
 * ============================================================================ */

__device__ __forceinline__ uint32_t d_pext64(uint64_t w, const uint8_t shifts[16], uint32_t n_bits) {
    uint32_t out = 0u;
    #pragma unroll
    for (uint32_t b = 0u; b < 15u; ++b) {
        if (b < n_bits) {
            out |= static_cast<uint32_t>((w >> shifts[b]) & 1ULL) << b;
        }
    }
    return out;
}

__device__ __forceinline__ uint32_t d_csr_first_lt(
    const uint32_t * __restrict__ parr,
    uint32_t b, uint32_t e, uint32_t lim1
) {
    if (__ldg(&parr[e - 1u]) >= lim1) return e;
    if (__ldg(&parr[b]) < lim1)       return b;
    uint32_t lo = b, hi = e - 1u;
    while (hi - lo > 1u) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        if (__ldg(&parr[mid]) >= lim1) lo = mid;
        else                           hi = mid;
    }
    return hi;
}

__device__ __forceinline__ uint32_t d_self_lim1(
    uint32_t pos2,
    int32_t self_mode,
    uint64_t opp_sum,
    uint32_t seed_len,
    const RcCudaPartitionRec * __restrict__ pp,
    uint32_t n_part
) {
    if (self_mode == 1) return pos2;
    if (self_mode == 2) {
        uint64_t v = opp_sum - static_cast<uint64_t>(pos2);
        return (v > 0xFFFFFFFFULL) ? 0xFFFFFFFFu : static_cast<uint32_t>(v);
    }
    uint32_t s2 = pos2 - seed_len;
    uint32_t lo = 0u, hi = n_part;
    while (hi - lo > 1u) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        if (s2 < pp[mid].sep_before) hi = mid;
        else                         lo = mid;
    }
    uint64_t v = static_cast<uint64_t>(pp[lo].sep_before) +
                 static_cast<uint64_t>(pp[lo].sep_after) +
                 static_cast<uint64_t>(seed_len) -
                 static_cast<uint64_t>(s2);
    return (v > 0xFFFFFFFFULL) ? 0xFFFFFFFFu : static_cast<uint32_t>(v);
}

__global__ void k_count_strip_seeds(
    GpuConstParams par,
    const uint8_t * __restrict__ d_q_v,
    const uint64_t * __restrict__ d_csr_bm,
    const uint32_t * __restrict__ d_csr_rank,
    const uint32_t * __restrict__ d_csr_off,
    const uint32_t * __restrict__ d_pos_arr,
    const RcCudaPartitionRec * __restrict__ d_q_parts,
    uint32_t qs_beg,
    uint32_t span,
    uint32_t * __restrict__ d_qseed_pk,
    uint32_t * __restrict__ d_qlim1,
    uint32_t * __restrict__ d_hit_cnt
) {
    uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= span) return;

    uint32_t pos2 = qs_beg + idx + 1u;
    uint64_t w    = 0ULL;
    bool     ok   = (pos2 >= par.seed_len);
    if (ok) {
        for (uint32_t k = pos2 - par.seed_len; k < pos2; ++k) {
            uint8_t ch = __ldg(&d_q_v[k]);
            uint8_t b2 = (ch < 128u) ? par.u2b_128[ch] : 0xFFu;
            if (b2 == 0xFFu) {
                ok = false;
                break;
            }
            w = (w << 2) | static_cast<uint64_t>(b2);
        }
    }

    if (!ok) {
        d_qseed_pk[idx] = 0xFFFFFFFFu;
        d_hit_cnt[idx]  = 0u;
        if (idx + 1u == span) d_hit_cnt[span] = 0u;
        return;
    }

    uint32_t ry  = d_pext64(w, par.ry_shifts, par.ry_bits);
    uint32_t qag = d_pext64(w, par.ag_shifts, par.ag_bits);
    d_qseed_pk[idx] = (ry << 15) | qag;

    uint32_t lim1 = 0xFFFFFFFFu;
    if (par.self_mode != 0) {
        lim1 = d_self_lim1(pos2, par.self_mode, par.opp_sum, par.seed_len, d_q_parts, par.n_q_parts);
        d_qlim1[idx] = lim1;
    }

    const uint32_t n_probes = (par.with_trans == 1u) ? (1u + par.ag_bits) : 1u;
    const uint32_t ry_sh    = ry << par.ag_bits;
    uint32_t cnt = 0u;
    for (uint32_t pr = 0u; pr < n_probes; ++pr) {
        uint32_t k24  = ry_sh | ((pr == 0u) ? qag : (qag ^ static_cast<uint32_t>(par.rank_to_ag_bit[pr - 1u])));
        uint64_t word = __ldg(&d_csr_bm[k24 >> 6]);
        if ((word >> (k24 & 63u)) & 1ULL) {
            uint64_t m_lo = (1ULL << (k24 & 63u)) - 1ULL;
            uint32_t gid  = __ldg(&d_csr_rank[k24 >> 6]) + static_cast<uint32_t>(__popcll(word & m_lo));
            uint32_t tb   = __ldg(&d_csr_off[gid]);
            uint32_t te   = __ldg(&d_csr_off[gid + 1u]);
            if (par.self_mode != 0 && tb < te) {
                tb = d_csr_first_lt(d_pos_arr, tb, te, lim1);
            }
            cnt += (te - tb);
        }
    }
    d_hit_cnt[idx] = cnt;
    if (idx + 1u == span) d_hit_cnt[span] = 0u;
}

__global__ void k_emit_strip_hits(
    GpuConstParams par,
    const uint64_t * __restrict__ d_csr_bm,
    const uint32_t * __restrict__ d_csr_rank,
    const uint32_t * __restrict__ d_csr_off,
    const uint32_t * __restrict__ d_pos_arr,
    const uint32_t * __restrict__ d_qseed_pk,
    const uint32_t * __restrict__ d_qlim1,
    const uint32_t * __restrict__ d_hit_cnt,
    const uint32_t * __restrict__ d_hit_off,
    uint32_t span,
    uint64_t * __restrict__ d_hits_out
) {
    uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= span) return;
    uint32_t cnt = d_hit_cnt[idx];
    if (cnt == 0u) return;

    uint32_t pk   = d_qseed_pk[idx];
    uint32_t ry   = (pk >> 15) & 0x7FFFu;
    uint32_t qag  = pk & 0x7FFFu;
    uint32_t lim1 = (par.self_mode != 0) ? d_qlim1[idx] : 0xFFFFFFFFu;
    uint32_t dst  = d_hit_off[idx];

    const uint32_t n_probes = (par.with_trans == 1u) ? (1u + par.ag_bits) : 1u;
    const uint32_t ry_sh    = ry << par.ag_bits;
    const uint32_t kbase    = idx << 4;

    for (uint32_t pr = 0u; pr < n_probes; ++pr) {
        uint32_t k24  = ry_sh | ((pr == 0u) ? qag : (qag ^ static_cast<uint32_t>(par.rank_to_ag_bit[pr - 1u])));
        uint64_t word = __ldg(&d_csr_bm[k24 >> 6]);
        if ((word >> (k24 & 63u)) & 1ULL) {
            uint64_t m_lo = (1ULL << (k24 & 63u)) - 1ULL;
            uint32_t gid  = __ldg(&d_csr_rank[k24 >> 6]) + static_cast<uint32_t>(__popcll(word & m_lo));
            uint32_t tb   = __ldg(&d_csr_off[gid]);
            uint32_t te   = __ldg(&d_csr_off[gid + 1u]);
            if (par.self_mode != 0 && tb < te) {
                tb = d_csr_first_lt(d_pos_arr, tb, te, lim1);
            }
            uint32_t key = kbase | pr;
            for (uint32_t x = tb; x < te; ++x) {
                uint32_t pos1 = __ldg(&d_pos_arr[x]);
                d_hits_out[dst++] = (static_cast<uint64_t>(pos1) << 32) | static_cast<uint64_t>(key);
            }
        }
    }
}

__global__ void k_mark_strip_grid(
    const uint64_t * __restrict__ d_hits,
    uint32_t n_hits,
    uint32_t p2_base,
    uint32_t w_shift,
    uint32_t grid_words32,
    uint32_t * __restrict__ d_grid_s1,
    uint32_t * __restrict__ d_grid_s2,
    uint32_t * __restrict__ d_max_bin
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_hits) return;

    uint64_t pk   = d_hits[i];
    uint32_t pos1 = static_cast<uint32_t>(pk >> 32);
    uint32_t rel2 = static_cast<uint32_t>(pk) >> 4;
    uint32_t pos2 = p2_base + rel2;
    uint32_t hd   = static_cast<uint32_t>(static_cast<int32_t>(pos1) - static_cast<int32_t>(pos2)) & kDiagHashMask;
    uint32_t bin  = rel2 >> w_shift;

    uint32_t w_ix = hd * grid_words32 + (bin >> 5);
    uint32_t bit  = 1u << (bin & 31u);
    uint32_t old1 = atomicOr(&d_grid_s1[w_ix], bit);
    if ((old1 & bit) != 0u) {
        atomicOr(&d_grid_s2[w_ix], bit);
    }
    if (bin > d_max_bin[hd]) {
        atomicMax(&d_max_bin[hd], bin);
    }
}

__device__ __forceinline__ bool d_grid_has_neighbor(
    const uint32_t * __restrict__ d_grid_s1,
    const uint32_t * __restrict__ d_grid_s2,
    uint32_t grid_words32,
    uint32_t hd,
    uint32_t b,
    uint32_t n_bins
) {
    uint32_t row = hd * grid_words32;
    uint32_t w   = b >> 5;
    uint32_t sub = b & 31u;
    uint32_t s2  = __ldg(&d_grid_s2[row + w]);
    if ((s2 >> sub) & 1u) return true;
    uint32_t s1  = __ldg(&d_grid_s1[row + w]);
    if (sub > 0u && sub < 31u) {
        return (s1 & (5u << (sub - 1u))) != 0u;
    }
    if (sub == 0u) {
        if ((s1 & 2u) != 0u) return true;
        if (b > 0u && ((__ldg(&d_grid_s1[row + w - 1u]) >> 31) & 1u)) return true;
    } else {
        if (((s1 >> 30) & 1u) != 0u) return true;
        if (b + 1u < n_bins && (__ldg(&d_grid_s1[row + w + 1u]) & 1u)) return true;
    }
    return false;
}

__device__ __forceinline__ uint8_t d_tcls4(const uint8_t * __restrict__ d_t_cls, uint32_t idx) {
    return static_cast<uint8_t>(((static_cast<uint32_t>(__ldg(&d_t_cls[idx >> 1])) >> ((idx & 1u) << 2)) & 0x0Fu) << 3);
}

__device__ __noinline__ void d_eval_unclipped_scalar_sentinel(
    const uint8_t * __restrict__ d_t_v,
    const uint8_t * __restrict__ d_q_v,
    const int32_t * __restrict__ d_raw_sub,
    uint32_t pos1, uint32_t pos2,
    uint32_t max_r, uint32_t unclip_max_l,
    int32_t xDrop, int32_t hsp_s, int32_t max_sub,
    uint32_t *out_rscan, int *out_is_cand
) {
    int32_t rscore = 0, rrun = 0;
    uint32_t sc = 0u;
    while (sc < max_r && rrun >= rscore - xDrop) {
        uint8_t tc = __ldg(&d_t_v[pos1 + sc]);
        uint8_t qc = __ldg(&d_q_v[pos2 + sc]);
        rrun += __ldg(&d_raw_sub[(static_cast<uint32_t>(tc) << 8) | qc]);
        ++sc;
        if (rrun > rscore) rscore = rrun;
    }
    *out_rscan = sc;

    int32_t need_left = hsp_s - rscore;
    if (need_left <= 0) {
        *out_is_cand = 1;
        return;
    }
    if (static_cast<int64_t>(unclip_max_l) * static_cast<int64_t>(max_sub) < static_cast<int64_t>(need_left)) {
        *out_is_cand = 0;
        return;
    }
    int32_t lrun = 0, lbest = 0;
    for (uint32_t lsc = 0u; lsc < unclip_max_l && lrun >= lbest - xDrop; ++lsc) {
        uint8_t tc = __ldg(&d_t_v[pos1 - 1u - lsc]);
        uint8_t qc = __ldg(&d_q_v[pos2 - 1u - lsc]);
        lrun += __ldg(&d_raw_sub[(static_cast<uint32_t>(tc) << 8) | qc]);
        if (lrun > lbest) {
            lbest = lrun;
            if (lbest >= need_left) {
                *out_is_cand = 1;
                return;
            }
        }
    }
    *out_is_cand = 0;
}

/* 1-thread-per-hit word-unpacked (__funnelshift_r 8-base burst, 0 warp shuffles!) L2-tiled X-drop evaluator */
template <bool HasSent>
__global__ __launch_bounds__(256, 4) void k_eval_xdrop_pass1b(
    GpuConstParams par,
    const uint8_t * __restrict__ d_t_v,
    const uint8_t * __restrict__ d_t_cls,
    const uint8_t * __restrict__ d_q_v,
    const uint8_t * __restrict__ d_q_cls,
    const int32_t * __restrict__ d_raw_sub,
    const uint64_t * __restrict__ d_hits,
    uint32_t n_hits,
    uint32_t p2_base,
    uint32_t w_shift,
    uint32_t n_bins,
    uint32_t grid_words32,
    const uint32_t * __restrict__ d_grid_s1,
    const uint32_t * __restrict__ d_grid_s2,
    const uint32_t * __restrict__ d_max_bin,
    uint32_t rep_raw_cap,
    RcCudaReplayRec * __restrict__ d_rep_out,
    uint64_t * __restrict__ d_ord_out,
    uint32_t * __restrict__ d_idx_out,
    uint32_t * __restrict__ d_rep_cnt
) {
    __shared__ int16_t s_msub64[64];
    if (threadIdx.x < 64u) {
        s_msub64[threadIdx.x] = par.msub64[threadIdx.x];
    }
    __syncthreads();

    const uint32_t hit_idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (hit_idx >= n_hits) return;

    const uint64_t pk   = d_hits[hit_idx];
    const uint32_t pos1 = static_cast<uint32_t>(pk >> 32);
    const uint32_t key  = static_cast<uint32_t>(pk);
    const uint32_t rel2 = key >> 4;
    const uint32_t pos2 = p2_base + rel2;

    const int32_t  diag          = static_cast<int32_t>(pos1) - static_cast<int32_t>(pos2);
    const int64_t  rlim          = static_cast<int64_t>(par.q_len) + static_cast<int64_t>(diag);
    const uint32_t stop_r        = (static_cast<int64_t>(par.t_len) <= rlim) ? par.t_len : static_cast<uint32_t>(rlim);
    const uint32_t max_r         = stop_r - pos1;
    const uint32_t unclip_stop_l = (diag > 0) ? static_cast<uint32_t>(diag) : 0u;
    const uint32_t unclip_max_l  = pos1 - unclip_stop_l;
    const int32_t  xDrop         = par.xDrop;
    const int32_t  hsp_s         = par.hsp_thresh;

    const uint32_t * __restrict__ d_t_cls32 = reinterpret_cast<const uint32_t *>(d_t_cls);
    const uint32_t * __restrict__ d_q_cls32 = reinterpret_cast<const uint32_t *>(d_q_cls);

    uint32_t right_scanned = 0u;
    int32_t  right_score   = 0;
    int      is_cand       = 0;

    /* 1. Exact Rightward X-Drop (8 bases unpacked per aligned funnel-shift burst) */
    {
        int32_t  rrun = 0;
        uint32_t sc   = 0u;
        while (sc + 8u <= max_r) {
            uint32_t p1   = pos1 + sc;
            uint32_t tw   = p1 >> 3;
            uint32_t nib8 = __funnelshift_r(__ldg(&d_t_cls32[tw]), __ldg(&d_t_cls32[tw + 1u]), (p1 & 7u) << 2);

            uint32_t p2   = pos2 + sc;
            uint32_t qw   = p2 >> 2;
            uint32_t qsh  = (p2 & 3u) << 3;
            uint32_t qw0  = __ldg(&d_q_cls32[qw]);
            uint32_t qw1  = __ldg(&d_q_cls32[qw + 1u]);
            uint32_t qw2  = __ldg(&d_q_cls32[qw + 2u]);
            uint32_t qb0  = __funnelshift_r(qw0, qw1, qsh);
            uint32_t qb1  = __funnelshift_r(qw1, qw2, qsh);

            #pragma unroll
            for (uint32_t r = 0u; r < 4u; ++r) {
                int16_t sv = s_msub64[(((nib8 >> (r << 2)) & 0x7u) << 3) | ((qb0 >> (r << 3)) & 0x7u)];
                if (HasSent && sv > 16384) goto sentinel_fallback;
                rrun += static_cast<int32_t>(sv);
                ++sc;
                if (rrun > right_score) right_score = rrun;
                if (rrun < right_score - xDrop) goto right_done;
            }
            #pragma unroll
            for (uint32_t r = 0u; r < 4u; ++r) {
                int16_t sv = s_msub64[(((nib8 >> ((r + 4u) << 2)) & 0x7u) << 3) | ((qb1 >> (r << 3)) & 0x7u)];
                if (HasSent && sv > 16384) goto sentinel_fallback;
                rrun += static_cast<int32_t>(sv);
                ++sc;
                if (rrun > right_score) right_score = rrun;
                if (rrun < right_score - xDrop) goto right_done;
            }
        }
        while (sc < max_r && rrun >= right_score - xDrop) {
            int16_t sv = s_msub64[d_tcls4(d_t_cls, pos1 + sc) | __ldg(&d_q_cls[pos2 + sc])];
            if (HasSent && sv > 16384) goto sentinel_fallback;
            rrun += static_cast<int32_t>(sv);
            ++sc;
            if (rrun > right_score) right_score = rrun;
        }
    right_done:
        right_scanned = sc;
    }

    /* 2. Exact Unbounded Leftward X-Drop Filter (8 bases unpacked per aligned funnel-shift burst) */
    {
        int32_t need_left = hsp_s - right_score;
        if (need_left <= 0) {
            is_cand = 1;
        } else if (static_cast<int64_t>(unclip_max_l) * static_cast<int64_t>(par.max_sub) <
                   static_cast<int64_t>(need_left)) {
            is_cand = 0;
        } else {
            int32_t  lrun  = 0;
            int32_t  lbest = 0;
            uint32_t lsc   = 0u;
            while (lsc + 8u <= unclip_max_l) {
                /* Window covers [pos1 - lsc - 8 .. pos1 - lsc - 1] in reverse order */
                uint32_t p1_lo = pos1 - lsc - 8u;
                uint32_t tw    = p1_lo >> 3;
                uint32_t nib8  = __funnelshift_r(__ldg(&d_t_cls32[tw]), __ldg(&d_t_cls32[tw + 1u]), (p1_lo & 7u) << 2);

                uint32_t p2_lo = pos2 - lsc - 8u;
                uint32_t qw    = p2_lo >> 2;
                uint32_t qsh   = (p2_lo & 3u) << 3;
                uint32_t qw0   = __ldg(&d_q_cls32[qw]);
                uint32_t qw1   = __ldg(&d_q_cls32[qw + 1u]);
                uint32_t qw2   = __ldg(&d_q_cls32[qw + 2u]);
                uint32_t qb0   = __funnelshift_r(qw0, qw1, qsh); /* bases +0..+3 */
                uint32_t qb1   = __funnelshift_r(qw1, qw2, qsh); /* bases +4..+7 */

                /* Step backwards: +7, +6, +5, +4 (from qb1), then +3, +2, +1, +0 (from qb0) */
                #pragma unroll
                for (int r = 3; r >= 0; --r) {
                    int16_t sv = s_msub64[(((nib8 >> ((r + 4) << 2)) & 0x7u) << 3) | ((qb1 >> (r << 3)) & 0x7u)];
                    if (HasSent && sv > 16384) goto sentinel_fallback;
                    lrun += static_cast<int32_t>(sv);
                    ++lsc;
                    if (lrun > lbest) {
                        lbest = lrun;
                        if (lbest >= need_left) { is_cand = 1; goto left_done; }
                    }
                    if (lrun < lbest - xDrop) goto left_done;
                }
                #pragma unroll
                for (int r = 3; r >= 0; --r) {
                    int16_t sv = s_msub64[(((nib8 >> (r << 2)) & 0x7u) << 3) | ((qb0 >> (r << 3)) & 0x7u)];
                    if (HasSent && sv > 16384) goto sentinel_fallback;
                    lrun += static_cast<int32_t>(sv);
                    ++lsc;
                    if (lrun > lbest) {
                        lbest = lrun;
                        if (lbest >= need_left) { is_cand = 1; goto left_done; }
                    }
                    if (lrun < lbest - xDrop) goto left_done;
                }
            }
            for (; lsc < unclip_max_l && lrun >= lbest - xDrop; ++lsc) {
                int16_t sv = s_msub64[d_tcls4(d_t_cls, pos1 - 1u - lsc) | __ldg(&d_q_cls[pos2 - 1u - lsc])];
                if (HasSent && sv > 16384) goto sentinel_fallback;
                lrun += static_cast<int32_t>(sv);
                if (lrun > lbest) {
                    lbest = lrun;
                    if (lbest >= need_left) { is_cand = 1; break; }
                }
            }
        left_done:;
        }
    }
    goto check_keep;

sentinel_fallback:
    if (HasSent) {
        d_eval_unclipped_scalar_sentinel(
            d_t_v, d_q_v, d_raw_sub, pos1, pos2, max_r, unclip_max_l,
            xDrop, hsp_s, par.max_sub, &right_scanned, &is_cand);
    }

check_keep:
    uint32_t hd   = static_cast<uint32_t>(diag) & kDiagHashMask;
    uint32_t b    = rel2 >> w_shift;
    uint32_t w_sz = 1u << w_shift;
    bool     keep = (is_cand != 0) ||
                    (right_scanned + par.seed_len > w_sz) ||
                    (b == 0u) ||
                    (b + 1u >= n_bins) ||
                    (b == __ldg(&d_max_bin[hd])) ||
                    d_grid_has_neighbor(d_grid_s1, d_grid_s2, grid_words32, hd, b, n_bins);
    if (keep) {
        uint32_t slot = atomicAdd(d_rep_cnt, 1u);
        if (slot < rep_raw_cap) {
            RcCudaReplayRec rec;
            rec.key           = key;
            rec.pos1          = pos1;
            rec.right_scanned = right_scanned;
            rec.is_cand       = static_cast<uint8_t>(is_cand);
            rec.pad[0]        = 0u;
            rec.pad[1]        = 0u;
            rec.pad[2]        = 0u;
            d_rep_out[slot]   = rec;
            d_ord_out[slot]   = (static_cast<uint64_t>(key) << 32) |
                                static_cast<uint64_t>(0xFFFFFFFFu - pos1);
            d_idx_out[slot]   = slot;
        }
    }
}

__global__ void k_gather_sorted_replay(
    const RcCudaReplayRec * __restrict__ d_src,
    const uint32_t * __restrict__ d_sorted_idx,
    uint32_t n_rep,
    RcCudaReplayRec * __restrict__ d_dst
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_rep) return;
    uint32_t src_i = d_sorted_idx[i];
    *reinterpret_cast<uint4 *>(&d_dst[i]) = *reinterpret_cast<const uint4 *>(&d_src[src_i]);
}

void fillBitShifts(uint64_t mask, uint8_t out_shifts[16]) {
    std::memset(out_shifts, 0, 16);
    uint32_t k = 0;
    while (mask != 0ULL && k < 16u) {
        out_shifts[k++] = static_cast<uint8_t>(__builtin_ctzll(mask));
        mask &= (mask - 1ULL);
    }
}

} // namespace

/* ============================================================================
 * Public C API
 * ============================================================================ */

extern "C" {

void rc_cuda_set_device_mask(uint32_t mask) {
    g_dev_mask.store(mask, std::memory_order_relaxed);
    g_mask_overridden.store(true, std::memory_order_relaxed);
}

uint32_t rc_cuda_get_device_mask(void) {
    return g_dev_mask.load(std::memory_order_relaxed);
}

void rc_cuda_bind_numa_companion(int numa_node, int sub_idx, int subs_per_node, int total_sockets) {
    const char *en = std::getenv("RABBITLASTZ_GPU");
    if (en && en[0] == '0') {
        rc_cuda_set_device_mask(0u);
        return;
    }
    uint32_t env_mask = parseEnvDeviceMask();
    if (env_mask == 0u) {
        rc_cuda_set_device_mask(0u);
        return;
    }
    int raw_count = 0;
    if (cudaGetDeviceCount(&raw_count) != cudaSuccess || raw_count <= 0) {
        (void)cudaGetLastError();
        rc_cuda_set_device_mask(0u);
        return;
    }

    std::vector<int> local_devs;
    std::vector<int> any_devs;
    for (int d = 0; d < raw_count && d < 32; ++d) {
        if (((env_mask >> static_cast<uint32_t>(d)) & 1u) == 0u) continue;
        any_devs.push_back(d);
        char bdf[32] = {0};
        int dev_node = -1;
        if (cudaDeviceGetPCIBusId(bdf, sizeof(bdf), d) == cudaSuccess) {
            std::string lbdf;
            for (int i = 0; bdf[i] != '\0'; ++i) {
                lbdf.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(bdf[i]))));
            }
            std::ifstream nf("/sys/bus/pci/devices/" + lbdf + "/numa_node");
            if (!(nf >> dev_node)) dev_node = -1;
        }
        if (dev_node == numa_node || (dev_node < 0 && numa_node == 0) || total_sockets <= 1) {
            local_devs.push_back(d);
        }
    }

    /* Optional override: RABBITLASTZ_GPU_CROSS_NUMA=1 allows remote-socket companions to share GPUs */
    const char *cross_e = std::getenv("RABBITLASTZ_GPU_CROSS_NUMA");
    const std::vector<int> &pool = (!local_devs.empty())
                                       ? local_devs
                                       : ((cross_e && cross_e[0] == '1') ? any_devs : local_devs);
    if (pool.empty() || subs_per_node <= 0 || sub_idx < 0) {
        rc_cuda_set_device_mask(0u);
        return;
    }

    uint32_t my_mask = 0u;
    if (static_cast<int>(pool.size()) >= subs_per_node) {
        for (size_t i = static_cast<size_t>(sub_idx); i < pool.size(); i += static_cast<size_t>(subs_per_node)) {
            my_mask |= (1u << static_cast<uint32_t>(pool[i]));
        }
    } else {
        /* More companion sub-workers on this socket than local GPUs (e.g. 1 GPU on socket, 2 sub-workers):
         * dedicate GPU to sub_idx < pool.size() so sub-workers never thrash one GPU context, while sibling
         * sub-worker runs 100% pure AVX-512 CPU! */
        if (sub_idx < static_cast<int>(pool.size())) {
            my_mask = (1u << static_cast<uint32_t>(pool[static_cast<size_t>(sub_idx)]));
        } else {
            my_mask = 0u;
        }
    }
    rc_cuda_set_device_mask(my_mask);
}

int rc_cuda_get_num_gpus(void) {
    std::lock_guard<std::mutex> lk(g_init_mtx);
    initCudaRuntimeLocked();
    return g_num_gpus;
}

int rc_cuda_sync_target(const RcCudaTargetDesc *td) {
    if (!td || !td->t_cls || !td->csr_bm || !td->csr_rank || !td->csr_off || !td->pos_arr) {
        return -1;
    }
    int ng = rc_cuda_get_num_gpus();
    if (ng <= 0) return -1;

    GpuConstParams p{};
    p.t_len      = td->t_len;
    p.seed_len   = td->seed_len;
    p.ry_bits    = td->ry_bits;
    p.ag_bits    = td->ag_bits;
    p.with_trans = td->with_trans;
    p.max_sub    = td->max_sub;
    fillBitShifts(td->mask_ry, p.ry_shifts);
    fillBitShifts(td->mask_ag, p.ag_shifts);
    std::memcpy(p.rank_to_ag_bit, td->rank_to_ag_bit, 16 * sizeof(uint16_t));
    std::memcpy(p.u2b_128,        td->u2b_128,        128 * sizeof(uint8_t));
    std::memcpy(p.msub64,         td->msub64,         64 * sizeof(int16_t));
    g_cur_target_params = p;

    /* Fast O(1) host-side VRAM cache-hit check (ZERO std::thread spawn across multi-contig queries!) */
    bool all_cached = true;
    for (int s = 0; s < ng; ++s) {
        GpuDeviceState &dev = g_devs[s];
        dev.base_params = p;
        if (!dev.tgt_valid ||
            dev.tgt_key_lo != td->target_key_lo ||
            dev.tgt_key_hi != td->target_key_hi ||
            dev.t_len      != td->t_len ||
            dev.n_t_seeds  != td->n_t_seeds ||
            dev.csr_groups != td->csr_groups) {
            all_cached = false;
        }
    }
    if (all_cached) {
        if (td->raw_sub_flat != nullptr) {
            for (int s = 0; s < ng; ++s) {
                GpuDeviceState &dev = g_devs[s];
                RC_CUDA_CHECK(cudaSetDevice(dev.cuda_dev));
                RC_CUDA_CHECK(cudaMemcpyAsync(dev.d_raw_sub, td->raw_sub_flat,
                                              256u * 256u * sizeof(int32_t),
                                              cudaMemcpyHostToDevice, dev.stream));
            }
            for (int s = 0; s < ng; ++s) {
                RC_CUDA_CHECK(cudaSetDevice(g_devs[s].cuda_dev));
                RC_CUDA_CHECK(cudaStreamSynchronize(g_devs[s].stream));
            }
        }
        return 0;
    }

    std::vector<int> errs(static_cast<size_t>(ng), 0);
    std::vector<std::thread> workers;
    workers.reserve(static_cast<size_t>(ng));

    for (int s = 0; s < ng; ++s) {
        workers.emplace_back([&, s]() {
            GpuDeviceState &dev = g_devs[s];
            if (cudaSetDevice(dev.cuda_dev) != cudaSuccess) { errs[s] = -1; return; }

            size_t tcls_bytes = (static_cast<size_t>(td->t_len) >> 1) + 128u;
            if (ensureDeviceBuf(&dev.d_t_v,        &dev.t_v_cap,      static_cast<size_t>(td->t_len) + 64u) != 0 ||
                ensureDeviceBuf(&dev.d_t_cls_base, &dev.t_cls_cap,    tcls_bytes + 128u) != 0 ||
                ensureDeviceBuf(&dev.d_csr_bm,     &dev.csr_bm_cap,   static_cast<size_t>(td->csr_words) + 4u) != 0 ||
                ensureDeviceBuf(&dev.d_csr_rank,   &dev.csr_rank_cap, static_cast<size_t>(td->csr_words) + 4u) != 0 ||
                ensureDeviceBuf(&dev.d_csr_off,    &dev.csr_off_cap,  static_cast<size_t>(td->csr_groups) + 4u) != 0 ||
                ensureDeviceBuf(&dev.d_pos_arr,    &dev.pos_arr_cap,  static_cast<size_t>(td->n_t_seeds) + 64u) != 0) {
                errs[s] = -1;
                return;
            }
            dev.d_t_cls = dev.d_t_cls_base + 64u;

            /* Pre-warm common strip working buffers once at target build to avoid mid-strand cudaMalloc stalls */
            if (td->t_len >= (1u << 20)) {
                if (dev.hits_cap < (12ULL << 20)) {
                    size_t hc = 12ULL << 20;
                    if (dev.d_hits_a) cudaFree(dev.d_hits_a);
                    if (dev.d_hits_b) cudaFree(dev.d_hits_b);
                    if (cudaMalloc(reinterpret_cast<void **>(&dev.d_hits_a), hc * sizeof(uint64_t)) != cudaSuccess ||
                        cudaMalloc(reinterpret_cast<void **>(&dev.d_hits_b), hc * sizeof(uint64_t)) != cudaSuccess) {
                        errs[s] = -1;
                        return;
                    }
                    dev.hits_cap = hc;
                }
                if (dev.rep_raw_cap < (1ULL << 20)) {
                    size_t rc = 1ULL << 20;
                    if (dev.d_rep_raw) cudaFree(dev.d_rep_raw);
                    if (dev.d_ord_a)   cudaFree(dev.d_ord_a);
                    if (dev.d_idx_a)   cudaFree(dev.d_idx_a);
                    if (cudaMalloc(reinterpret_cast<void **>(&dev.d_rep_raw), rc * sizeof(RcCudaReplayRec)) != cudaSuccess ||
                        cudaMalloc(reinterpret_cast<void **>(&dev.d_ord_a),   rc * sizeof(uint64_t)) != cudaSuccess ||
                        cudaMalloc(reinterpret_cast<void **>(&dev.d_idx_a),   rc * sizeof(uint32_t)) != cudaSuccess) {
                        errs[s] = -1;
                        return;
                    }
                    dev.rep_raw_cap = rc;
                }
                if (ensureCubTemp(dev, 64ULL << 20) != 0 || ensurePinnedRep(dev, 524288u) != 0) {
                    errs[s] = -1;
                    return;
                }
            }

            if (cudaMemsetAsync(dev.d_t_cls_base, 0, 64u, dev.stream) != cudaSuccess ||
                cudaMemsetAsync(dev.d_t_cls + (td->t_len >> 1), 0, 128u, dev.stream) != cudaSuccess ||
                cudaMemcpyAsync(dev.d_t_v, td->t_v, td->t_len, cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
                cudaMemcpyAsync(dev.d_t_cls, td->t_cls, (td->t_len >> 1) + 1u, cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
                cudaMemcpyAsync(dev.d_csr_bm, td->csr_bm, static_cast<size_t>(td->csr_words) * sizeof(uint64_t), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
                cudaMemcpyAsync(dev.d_csr_rank, td->csr_rank, static_cast<size_t>(td->csr_words) * sizeof(uint32_t), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
                cudaMemcpyAsync(dev.d_csr_off, td->csr_off, static_cast<size_t>(td->csr_groups + 1u) * sizeof(uint32_t), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
                cudaMemcpyAsync(dev.d_pos_arr, td->pos_arr, static_cast<size_t>(td->n_t_seeds) * sizeof(uint32_t), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess) {
                errs[s] = -1;
                return;
            }
            if (td->raw_sub_flat != nullptr) {
                if (cudaMemcpyAsync(dev.d_raw_sub, td->raw_sub_flat,
                                    256u * 256u * sizeof(int32_t),
                                    cudaMemcpyHostToDevice, dev.stream) != cudaSuccess) {
                    errs[s] = -1;
                    return;
                }
            }
            if (cudaStreamSynchronize(dev.stream) != cudaSuccess) {
                errs[s] = -1;
                return;
            }

            dev.tgt_key_lo = td->target_key_lo;
            dev.tgt_key_hi = td->target_key_hi;
            dev.t_len      = td->t_len;
            dev.n_t_seeds  = td->n_t_seeds;
            dev.csr_words  = td->csr_words;
            dev.csr_groups = td->csr_groups;
            dev.tgt_valid  = true;
        });
    }
    for (auto &th : workers) th.join();
    for (int e : errs) {
        if (e != 0) return -1;
    }
    return 0;
}

int rc_cuda_prepare_query(const RcCudaQueryDesc *qd) {
    if (!qd || !qd->q_v || !qd->q_cls || qd->q_len == 0u) return -1;
    int ng = rc_cuda_get_num_gpus();
    if (ng <= 0) return -1;

    GpuConstParams qp = g_cur_target_params;
    qp.q_len        = qd->q_len;
    qp.xDrop        = qd->xDrop;
    qp.hsp_thresh   = qd->hsp_thresh;
    qp.has_sentinel = qd->q_has_sent;
    qp.self_mode    = qd->self_mode;
    qp.opp_sum      = qd->opp_sum;
    qp.n_q_parts    = (qd->self_mode == 3) ? qd->n_q_parts : 0u;
    g_cur_query_params = qp;

    /* Issue asynchronous H2D DMA across all active GPUs without spawning std::threads */
    for (int s = 0; s < ng; ++s) {
        GpuDeviceState &dev = g_devs[s];
        if (!dev.tgt_valid) return -1;
        RC_CUDA_CHECK(cudaSetDevice(dev.cuda_dev));
        dev.base_params = qp;
        if (ensureDeviceBuf(&dev.d_q_v,        &dev.q_v_cap,   static_cast<size_t>(qd->q_len) + 128u) != 0 ||
            ensureDeviceBuf(&dev.d_q_cls_base, &dev.q_cls_cap, static_cast<size_t>(qd->q_len) + 256u) != 0) {
            return -1;
        }
        dev.d_q_cls = dev.d_q_cls_base + 64u;

        RC_CUDA_CHECK(cudaMemsetAsync(dev.d_q_cls_base, 0, 64u, dev.stream));
        RC_CUDA_CHECK(cudaMemsetAsync(dev.d_q_cls + qd->q_len, 0, 128u, dev.stream));
        RC_CUDA_CHECK(cudaMemcpyAsync(dev.d_q_v,   qd->q_v,   qd->q_len, cudaMemcpyHostToDevice, dev.stream));
        RC_CUDA_CHECK(cudaMemcpyAsync(dev.d_q_cls, qd->q_cls, qd->q_len, cudaMemcpyHostToDevice, dev.stream));

        if (qd->self_mode == 3 && qd->q_parts != nullptr && qd->n_q_parts > 0u) {
            if (ensureDeviceBuf(&dev.d_q_parts, &dev.q_parts_cap, static_cast<size_t>(qd->n_q_parts) + 4u) != 0) {
                return -1;
            }
            RC_CUDA_CHECK(cudaMemcpyAsync(dev.d_q_parts, qd->q_parts,
                                          static_cast<size_t>(qd->n_q_parts) * sizeof(RcCudaPartitionRec),
                                          cudaMemcpyHostToDevice, dev.stream));
        }
        if (qd->raw_sub_flat != nullptr) {
            RC_CUDA_CHECK(cudaMemcpyAsync(dev.d_raw_sub, qd->raw_sub_flat,
                                          256u * 256u * sizeof(int32_t),
                                          cudaMemcpyHostToDevice, dev.stream));
        }
    }
    for (int s = 0; s < ng; ++s) {
        RC_CUDA_CHECK(cudaSetDevice(g_devs[s].cuda_dev));
        RC_CUDA_CHECK(cudaStreamSynchronize(g_devs[s].stream));
    }
    return 0;
}

int rc_cuda_eval_strip(int gpu_slot,
                       uint32_t qs_beg,
                       uint32_t qs_end,
                       uint32_t w_shift,
                       RcCudaReplayRec **io_host_buf,
                       uint32_t *out_len,
                       uint32_t *io_cap,
                       uint64_t *out_raw_hits) {
    if (!io_host_buf || !out_len || !io_cap) return -1;
    *out_len = 0u;
    if (out_raw_hits) *out_raw_hits = 0ULL;
    if (gpu_slot < 0 || gpu_slot >= g_num_gpus || qs_beg >= qs_end) return 0;

    GpuDeviceState &dev = g_devs[gpu_slot];
    RC_CUDA_CHECK(cudaSetDevice(dev.cuda_dev));

    const uint32_t span         = qs_end - qs_beg;
    if (span > kMaxStripSpanBp) return -1;
    const uint32_t p2_base      = qs_beg + 1u;
    const uint32_t n_bins       = ((qs_end - p2_base) >> w_shift) + 1u;
    const uint32_t grid_words32 = (n_bins + 31u) >> 5;

    /* Ensure all 4 per-position buffers cover span + 16 */
    {
        size_t need_pos = static_cast<size_t>(span) + 16u;
        if (dev.d_qseed_pk == nullptr || dev.d_qlim1 == nullptr ||
            dev.d_hit_cnt == nullptr || dev.d_hit_off == nullptr ||
            need_pos > dev.strip_pos_cap) {
            size_t nc = std::max<size_t>(dev.strip_pos_cap ? dev.strip_pos_cap * 2u : 262160u, need_pos);
            if (dev.d_qseed_pk) cudaFree(dev.d_qseed_pk);
            if (dev.d_qlim1)    cudaFree(dev.d_qlim1);
            if (dev.d_hit_cnt)  cudaFree(dev.d_hit_cnt);
            if (dev.d_hit_off)  cudaFree(dev.d_hit_off);
            RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_qseed_pk), nc * sizeof(uint32_t)));
            RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_qlim1),    nc * sizeof(uint32_t)));
            RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_hit_cnt),  nc * sizeof(uint32_t)));
            RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_hit_off),  nc * sizeof(uint32_t)));
            dev.strip_pos_cap = nc;
        }
    }

    /* 1. Count exact CSR seed hits per query offset in [qs_beg, qs_end) */
    const uint32_t blk256 = 256u;
    const uint32_t grd_pos = (span + blk256 - 1u) / blk256;
    k_count_strip_seeds<<<grd_pos, blk256, 0, dev.stream>>>(
        dev.base_params,
        dev.d_q_v,
        dev.d_csr_bm, dev.d_csr_rank, dev.d_csr_off, dev.d_pos_arr,
        dev.d_q_parts,
        qs_beg, span,
        dev.d_qseed_pk, dev.d_qlim1, dev.d_hit_cnt);
    RC_CUDA_CHECK(cudaGetLastError());

    size_t scan_temp_bytes = 0;
    RC_CUDA_CHECK(cub::DeviceScan::ExclusiveSum(
        nullptr, scan_temp_bytes, dev.d_hit_cnt, dev.d_hit_off, span + 1u, dev.stream));
    if (ensureCubTemp(dev, scan_temp_bytes) != 0) return -1;
    RC_CUDA_CHECK(cub::DeviceScan::ExclusiveSum(
        dev.d_cub_temp, scan_temp_bytes, dev.d_hit_cnt, dev.d_hit_off, span + 1u, dev.stream));

    RC_CUDA_CHECK(cudaMemcpyAsync(dev.h_pinned_cnt, dev.d_hit_off + span,
                                  sizeof(uint32_t), cudaMemcpyDeviceToHost, dev.stream));
    RC_CUDA_CHECK(cudaStreamSynchronize(dev.stream));

    const uint32_t n_hits = dev.h_pinned_cnt[0];
    if (out_raw_hits) *out_raw_hits = static_cast<uint64_t>(n_hits);
    if (n_hits == 0u) return 0;

    /* Ensure raw hit double-buffer (d_hits_a, d_hits_b) */
    if (static_cast<size_t>(n_hits) + 16u > dev.hits_cap) {
        size_t nc = std::max<size_t>(dev.hits_cap ? dev.hits_cap * 2u : (4ULL << 20),
                                     static_cast<size_t>(n_hits) + 16u);
        if (dev.d_hits_a) cudaFree(dev.d_hits_a);
        if (dev.d_hits_b) cudaFree(dev.d_hits_b);
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_hits_a), nc * sizeof(uint64_t)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_hits_b), nc * sizeof(uint64_t)));
        dev.hits_cap = nc;
    }

    /* Ensure grid_s1 + grid_s2 + max_bin combined buffer so ONE cudaMemsetAsync clears all three! */
    const size_t one_grid_u32  = static_cast<size_t>(kDiagHashSize) * grid_words32;
    const size_t total_grid_u32 = 2u * one_grid_u32 + kDiagHashSize;
    if (ensureDeviceBuf(&dev.d_grid_buf, &dev.grid_u32_cap, total_grid_u32) != 0) return -1;
    uint32_t *d_grid_s1 = dev.d_grid_buf;
    uint32_t *d_grid_s2 = dev.d_grid_buf + one_grid_u32;
    uint32_t *d_max_bin = dev.d_grid_buf + 2u * one_grid_u32;

    RC_CUDA_CHECK(cudaMemsetAsync(dev.d_grid_buf, 0, total_grid_u32 * sizeof(uint32_t), dev.stream));
    RC_CUDA_CHECK(cudaMemsetAsync(dev.d_rep_cnt,  0, sizeof(uint32_t),                  dev.stream));

    /* 2. Emit packed (pos1 << 32 | key) hits & mark 2-bit occupancy grid + per-hDiag max_bin */
    k_emit_strip_hits<<<grd_pos, blk256, 0, dev.stream>>>(
        dev.base_params,
        dev.d_csr_bm, dev.d_csr_rank, dev.d_csr_off, dev.d_pos_arr,
        dev.d_qseed_pk, dev.d_qlim1, dev.d_hit_cnt, dev.d_hit_off,
        span, dev.d_hits_a);
    RC_CUDA_CHECK(cudaGetLastError());

    const uint32_t grd_hits = (n_hits + blk256 - 1u) / blk256;
    k_mark_strip_grid<<<grd_hits, blk256, 0, dev.stream>>>(
        dev.d_hits_a, n_hits, p2_base, w_shift, grid_words32,
        d_grid_s1, d_grid_s2, d_max_bin);
    RC_CUDA_CHECK(cudaGetLastError());

    /* 3. Target-2D L1/L2-cache radix sort on pos1 >> 12 (4 Kbp..256 Kbp locality for 1-thread-per-hit warps!) */
    const uint64_t *d_eval_hits = dev.d_hits_a;
    if (dev.t_len > (1u << 18) && n_hits >= 16384u) {
        int end_bit = 32 + (32 - __builtin_clz(dev.t_len));
        if (end_bit > 63) end_bit = 63;
        int beg_bit = 32 + 12;
        if (end_bit > beg_bit) {
            size_t tile_sort_bytes = 0;
            RC_CUDA_CHECK(cub::DeviceRadixSort::SortKeys(
                nullptr, tile_sort_bytes, dev.d_hits_a, dev.d_hits_b,
                static_cast<int>(n_hits), beg_bit, end_bit, dev.stream));
            if (ensureCubTemp(dev, tile_sort_bytes) != 0) return -1;
            RC_CUDA_CHECK(cub::DeviceRadixSort::SortKeys(
                dev.d_cub_temp, tile_sort_bytes, dev.d_hits_a, dev.d_hits_b,
                static_cast<int>(n_hits), beg_bit, end_bit, dev.stream));
            d_eval_hits = dev.d_hits_b;
        }
    }

    /* 4. 1-thread-per-hit word-unpacked X-drop + exact P2 sparse keeping (auto-grows rep_raw_cap on overflow) */
    if (dev.rep_raw_cap < 262144u) {
        size_t rc = std::max<size_t>(262144u, static_cast<size_t>(n_hits / 4u) + 16384u);
        if (dev.d_rep_raw) cudaFree(dev.d_rep_raw);
        if (dev.d_ord_a)   cudaFree(dev.d_ord_a);
        if (dev.d_idx_a)   cudaFree(dev.d_idx_a);
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_rep_raw), rc * sizeof(RcCudaReplayRec)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_ord_a),   rc * sizeof(uint64_t)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_idx_a),   rc * sizeof(uint32_t)));
        dev.rep_raw_cap = rc;
    }

    uint32_t n_rep = 0u;
    for (;;) {
        const uint32_t grd_eval = (n_hits + blk256 - 1u) / blk256;
        if (dev.base_params.has_sentinel) {
            k_eval_xdrop_pass1b<true><<<grd_eval, blk256, 0, dev.stream>>>(
                dev.base_params,
                dev.d_t_v, dev.d_t_cls, dev.d_q_v, dev.d_q_cls, dev.d_raw_sub,
                d_eval_hits, n_hits,
                p2_base, w_shift, n_bins, grid_words32,
                d_grid_s1, d_grid_s2, d_max_bin,
                static_cast<uint32_t>(dev.rep_raw_cap),
                dev.d_rep_raw, dev.d_ord_a, dev.d_idx_a, dev.d_rep_cnt);
        } else {
            k_eval_xdrop_pass1b<false><<<grd_eval, blk256, 0, dev.stream>>>(
                dev.base_params,
                dev.d_t_v, dev.d_t_cls, dev.d_q_v, dev.d_q_cls, dev.d_raw_sub,
                d_eval_hits, n_hits,
                p2_base, w_shift, n_bins, grid_words32,
                d_grid_s1, d_grid_s2, d_max_bin,
                static_cast<uint32_t>(dev.rep_raw_cap),
                dev.d_rep_raw, dev.d_ord_a, dev.d_idx_a, dev.d_rep_cnt);
        }
        RC_CUDA_CHECK(cudaGetLastError());
        RC_CUDA_CHECK(cudaMemcpyAsync(&dev.h_pinned_cnt[1], dev.d_rep_cnt,
                                      sizeof(uint32_t), cudaMemcpyDeviceToHost, dev.stream));
        RC_CUDA_CHECK(cudaStreamSynchronize(dev.stream));
        n_rep = dev.h_pinned_cnt[1];
        if (n_rep <= dev.rep_raw_cap) break;

        /* Rare dense-repeat strip exceeded rep_raw_cap: grow to exact n_rep + 16384 and re-evaluate cleanly */
        size_t nc = static_cast<size_t>(n_rep) + 16384u;
        cudaFree(dev.d_rep_raw);
        cudaFree(dev.d_ord_a);
        cudaFree(dev.d_idx_a);
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_rep_raw), nc * sizeof(RcCudaReplayRec)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_ord_a),   nc * sizeof(uint64_t)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_idx_a),   nc * sizeof(uint32_t)));
        dev.rep_raw_cap = nc;
        RC_CUDA_CHECK(cudaMemsetAsync(dev.d_rep_cnt, 0, sizeof(uint32_t), dev.stream));
    }

    *out_len = n_rep;
    if (n_rep == 0u) return 0;

    if (static_cast<size_t>(n_rep) + 16u > dev.rep_sort_cap) {
        size_t sc = std::max<size_t>(dev.rep_sort_cap ? dev.rep_sort_cap * 2u : 262144u,
                                     static_cast<size_t>(n_rep) + 16u);
        if (dev.d_rep_sorted) cudaFree(dev.d_rep_sorted);
        if (dev.d_ord_b)      cudaFree(dev.d_ord_b);
        if (dev.d_idx_b)      cudaFree(dev.d_idx_b);
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_rep_sorted), sc * sizeof(RcCudaReplayRec)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_ord_b),      sc * sizeof(uint64_t)));
        RC_CUDA_CHECK(cudaMalloc(reinterpret_cast<void **>(&dev.d_idx_b),      sc * sizeof(uint32_t)));
        dev.rep_sort_cap = sc;
    }

    /* 5. Sort surviving P2ReplayRecs on GPU into strict ascending canonical ord64 = (key << 32) | ~pos1 */
    const RcCudaReplayRec *d_final_rep = dev.d_rep_raw;
    if (n_rep > 1u) {
        uint32_t max_key = ((qs_end - p2_base) << 4) | 15u;
        int end_ord_bit  = 32 + (max_key > 0u ? (32 - __builtin_clz(max_key)) : 1);
        if (end_ord_bit > 64) end_ord_bit = 64;
        size_t rep_sort_bytes = 0;
        RC_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
            nullptr, rep_sort_bytes,
            dev.d_ord_a, dev.d_ord_b, dev.d_idx_a, dev.d_idx_b,
            static_cast<int>(n_rep), 0, end_ord_bit, dev.stream));
        if (ensureCubTemp(dev, rep_sort_bytes) != 0) return -1;
        RC_CUDA_CHECK(cub::DeviceRadixSort::SortPairs(
            dev.d_cub_temp, rep_sort_bytes,
            dev.d_ord_a, dev.d_ord_b, dev.d_idx_a, dev.d_idx_b,
            static_cast<int>(n_rep), 0, end_ord_bit, dev.stream));

        const uint32_t grd_rep = (n_rep + blk256 - 1u) / blk256;
        k_gather_sorted_replay<<<grd_rep, blk256, 0, dev.stream>>>(
            dev.d_rep_raw, dev.d_idx_b, n_rep, dev.d_rep_sorted);
        RC_CUDA_CHECK(cudaGetLastError());
        d_final_rep = dev.d_rep_sorted;
    }

    /* 6. Fast pinned D2H transfer -> caller's host strip buffer */
    if (ensurePinnedRep(dev, n_rep) != 0) return -1;
    RC_CUDA_CHECK(cudaMemcpyAsync(dev.h_pinned_rep, d_final_rep,
                                  static_cast<size_t>(n_rep) * sizeof(RcCudaReplayRec),
                                  cudaMemcpyDeviceToHost, dev.stream));

    if (n_rep > *io_cap || *io_host_buf == nullptr) {
        uint32_t nc = (*io_cap > 0u) ? *io_cap : 16384u;
        while (nc < n_rep) nc *= 2u;
        RcCudaReplayRec *nb = static_cast<RcCudaReplayRec *>(
            std::realloc(*io_host_buf, static_cast<size_t>(nc) * sizeof(RcCudaReplayRec)));
        if (!nb) return -1;
        *io_host_buf = nb;
        *io_cap      = nc;
    }
    RC_CUDA_CHECK(cudaStreamSynchronize(dev.stream));
    std::memcpy(*io_host_buf, dev.h_pinned_rep, static_cast<size_t>(n_rep) * sizeof(RcCudaReplayRec));
    return 0;
}

void rc_cuda_cleanup(void) {
    /* Persistent VRAM pool is intentionally retained across queries/targets within a worker process
     * so target caching and workspace allocations have zero per-query cudaMalloc/cudaFree overhead. */
}

} // extern "C"
