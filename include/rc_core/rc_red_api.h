#ifndef RC_CORE_RED_API_H_
#define RC_CORE_RED_API_H_

#include <stddef.h>
#include <stdint.h>
#include "rc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct RcRedOptions {
    int    word_len;      /* -len (0 = auto floor(log4(genomeLength)) clamped to [12, 15]) */
    int    bg_order;      /* -ord (-1 = auto floor(k/2) - 1) */
    int    gaussian_hw;   /* -gau (0 = auto 20 or 40 from GC%) */
    double threshold;     /* -thr (default 2.0) */
    int    min_obs;       /* -min (default 3) */
    int    min_copy;      /* -mincopy (default 0 = disabled; Cactus 94b1d5b6 uses 8) */
    double cap_pct;       /* -cap (0.0 = disabled, e.g. 99.8) */
    int    use_sketch;    /* -sketch (0 or 1) */
    int    threads;       /* OpenMP thread count (0 = auto omp_get_max_threads()) */
} RcRedOptions;

static inline void rc_red_options_init_default(RcRedOptions *opts) {
    opts->word_len    = 0;
    opts->bg_order    = -1;
    opts->gaussian_hw = 0;
    opts->threshold   = 2.0;
    opts->min_obs     = 3;
    opts->min_copy    = 0;
    opts->cap_pct     = 0.0;
    opts->use_sketch  = 0;
    opts->threads     = 0;
}

/*
 * Run deterministic multi-threaded Red repeat detection directly on an in-memory
 * `RcSeqStore`, OR-ing all detected repeat intervals into `store->softmask_1bit`
 * with zero temporary `.fa`, `.msk`, or `.bed` files on disk.
 * Returns 0 on success, non-zero on error.
 */
int rc_red_mask_mem(RcSeqStore *store, const RcRedOptions *opts, uint64_t *newly_masked_bases_out);

/*
 * Build an `RcSeqStore` from one FASTA file in memory via mmap + parallel 2-bit packing.
 * Preserves existing lowercase bases in `softmask_1bit` and N/IUPAC in `ambig_1bit`.
 */
int rc_seqstore_load_fasta(const char *fasta_path, int threads, RcSeqStore *out_store);

/* Write an `RcSeqStore` back to a 50-bp or 60-bp soft-masked FASTA file if needed. */
int rc_seqstore_write_fasta(const RcSeqStore *store, const char *fasta_path, int line_width);

void rc_seqstore_destroy(RcSeqStore *store);

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_RED_API_H_ */
