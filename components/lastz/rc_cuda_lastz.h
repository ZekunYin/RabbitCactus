#ifndef RC_CUDA_LASTZ_H
#define RC_CUDA_LASTZ_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint32_t key;            /* ((pos2 - p2_base) << 4) | trans_rank */
    uint32_t pos1;
    uint32_t right_scanned;
    uint8_t  is_cand;
    uint8_t  pad[3];
} RcCudaReplayRec;

typedef struct {
    uint32_t sep_before;
    uint32_t sep_after;
} RcCudaPartitionRec;

typedef struct {
    const uint8_t  *t_v;
    const uint8_t  *t_cls;
    uint32_t        t_len;
    uint32_t        n_t_seeds;
    uint32_t        csr_words;
    uint32_t        csr_groups;
    const uint64_t *csr_bm;
    const uint32_t *csr_rank;
    const uint32_t *csr_off;
    const uint32_t *pos_arr;

    uint32_t        seed_len;
    uint32_t        ry_bits;
    uint32_t        ag_bits;
    uint32_t        with_trans;
    uint64_t        mask_ry;
    uint64_t        mask_ag;
    const uint16_t *rank_to_ag_bit; /* [16] */
    const uint8_t  *u2b_128;        /* [128] */
    const int16_t  *msub64;         /* [64] */
    const int32_t  *raw_sub_flat;   /* [256 * 256] when t_has_sent or q_has_sent may occur, else NULL */

    int             t_has_sent;
    int32_t         max_sub;
    uint64_t        target_key_lo;
    uint64_t        target_key_hi;
} RcCudaTargetDesc;

typedef struct {
    const uint8_t            *q_v;
    const uint8_t            *q_cls;
    uint32_t                  q_len;
    int                       q_has_sent;
    int32_t                   xDrop;
    int32_t                   hsp_thresh;
    int                       self_mode;
    uint64_t                  opp_sum;
    const RcCudaPartitionRec *q_parts;
    uint32_t                  n_q_parts;
    const int32_t            *raw_sub_flat; /* [256 * 256] if sentinels present */
} RcCudaQueryDesc;

/* Set bitmask of visible CUDA device indices allowed for this process (default: 0xFFFFFFFFu).
 * Mask == 0 disables GPU offload in this process (pure CPU mode). */
void rc_cuda_set_device_mask(uint32_t mask);
uint32_t rc_cuda_get_device_mask(void);

/* Post-fork NUMA-aware GPU assignment for multi-process companion workers:
 * Assigns NUMA-local visible GPUs round-robin across `subs_per_node` companion workers on `numa_node`
 * (and disables GPU on sockets with no local GPUs unless only 1 NUMA socket is active). */
void rc_cuda_bind_numa_companion(int numa_node, int sub_idx, int subs_per_node, int total_sockets);

/* Lazily probes CUDA runtime and returns number of active GPUs enabled for this process (0 if none). */
int rc_cuda_get_num_gpus(void);

/* Synchronizes target CSR index + 4-bit class sequence into all active GPUs in parallel.
 * Returns 0 on success (no-op O(1) cache hit when target_key matches), non-zero on fallback. */
int rc_cuda_sync_target(const RcCudaTargetDesc *td);

/* Uploads strand query buffers (q_v, q_cls, optional self_mode==3 partitions) to all active GPUs in parallel. */
int rc_cuda_prepare_query(const RcCudaQueryDesc *qd);

/* Evaluates one query super-strip (qs_beg, qs_end] (p2_base = qs_beg + 1) on active GPU `gpu_slot`
 * (0 <= gpu_slot < rc_cuda_get_num_gpus()), returning canonical ord64-sorted RcCudaReplayRecs.
 * Thread-safe across distinct `gpu_slot` indices running concurrently. */
int rc_cuda_eval_strip(int gpu_slot,
                       uint32_t qs_beg,
                       uint32_t qs_end,
                       uint32_t w_shift,
                       RcCudaReplayRec **io_host_buf,
                       uint32_t *out_len,
                       uint32_t *io_cap,
                       uint64_t *out_raw_hits);

/* Releases cached VRAM allocations (called at process exit / cleanup if requested). */
void rc_cuda_cleanup(void);

#ifdef __cplusplus
}
#endif

#endif /* RC_CUDA_LASTZ_H */
