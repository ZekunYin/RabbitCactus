#ifndef RC_CORE_LASTZ_API_H_
#define RC_CORE_LASTZ_API_H_

#include <stddef.h>
#include <stdint.h>
#include "rc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Fast Target-Pinned Seed Hit Pre-Meter (`~1.5 ms` per 10 Mbp query!)
 * Exact 12-of-19 (`1110100110010101111`) seed + 1-transition occurrence table
 * used by the Dynamic Load Balancer for:
 *   1. Exact cost estimation `est_cost = H` for LPT scheduling, and
 *   2. Automatic Query Fission (`H > 5e7`) into balanced equal-H sub-intervals
 *      with `10 kb` overlap (`librc_paffy` deduplicates boundary overlaps losslessly).
 */
typedef struct RcLastzHitMeter RcLastzHitMeter;

/* Build exact 12-of-19 target occurrence table from an ASCII FASTA buffer in memory.
 * Respects lowercase/N masking when `mask_lowercase != 0` (`--ambiguous=iupac` / `C=0` semantics). */
RcLastzHitMeter *rc_lastz_meter_create_from_fasta(const char *target_fasta,
                                                  size_t target_len,
                                                  int step,
                                                  int mask_lowercase,
                                                  int threads);

void rc_lastz_meter_destroy(RcLastzHitMeter *meter);

/* Count exact seed hits (both + and - strands, optionally with 1 transition) of `query_fasta`
 * against `meter` in ~1.5 ms. Optionally fills `bin_hits_out[0 .. num_bins-1]` where each bin
 * covers `65,536` bytes of `query_fasta` so Auto-Fission can split at exact equal-H boundaries. */
uint64_t rc_lastz_count_hits(const RcLastzHitMeter *meter,
                             const char *query_fasta,
                             size_t query_len,
                             int query_step,
                             int with_transition,
                             int mask_lowercase,
                             uint64_t *bin_hits_out,
                             size_t max_bins,
                             size_t *num_bins_out);

/*
 * Zero-disk-file in-memory alignment wrapper over `rabbitlastz` with persistent `/dev/shm`
 * target seed-index reuse (`Target-Pinned`: target index built once, reused across all queries).
 */
int rc_lastz_align_mem(const char *rabbitlastz_bin,
                       const char *shm_cache_dir,
                       const char *target_fasta,
                       size_t target_len,
                       const char *query_fasta,
                       size_t query_len,
                       const char *const *extra_args,
                       int num_extra_args,
                       int threads,
                       char **out_paf_buf,
                       size_t *out_paf_len);

/*
 * v4.3 In-Process Zero-Copy Target-Pinned LastZ Engine + Direct Binary `RcBpafBlock` Output:
 * Builds the CSR + 4-bit t_cls4 + targetRev index directly in process memory from an in-memory
 * FASTA buffer (0 temp files, 0 /dev/shm files, 0 fork/exec), holds it warm in NUMA-local L3
 * across multiple queries/species, and emits binary `RcBpafBlock` records directly without ASCII PAF!
 */
typedef struct RcLastzTargetIndex RcLastzTargetIndex;

RcLastzTargetIndex *rc_lastz_target_index_build(const char *target_fasta,
                                                size_t target_len,
                                                const char *const *extra_args,
                                                int num_extra_args,
                                                int threads);

void rc_lastz_target_index_destroy(RcLastzTargetIndex *idx);

int rc_lastz_align_bpaf(RcLastzTargetIndex *idx,
                        const char *query_fasta,
                        size_t query_len,
                        int threads,
                        RcBpafBlock *out_bpaf);

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_LASTZ_API_H_ */
