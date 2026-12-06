#ifndef RC_CORE_PAFFY_API_H_
#define RC_CORE_PAFFY_API_H_

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "rc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct RcPaffyChainParams {
    int64_t max_gap_length;       /* default 1000000 */
    int64_t chain_gap_open;       /* default 5000 */
    int64_t chain_gap_extend;     /* default 1 */
    float   trim_fraction_chain;  /* default 1.0 */

    bool    do_tile;              /* assign tl:i tile levels per query */
    int64_t max_tile_level;       /* 0 = keep all levels, >0 = filter tl <= max_tile_level */

    bool    do_trim_tails;        /* run paffy trim AFTER chain + tile */
    bool    trim_by_identity;     /* default true */
    float   trim_identity_frac;   /* default 0.05 */
    float   trim_end_frac;        /* default 1.0 */

    /* Optional full Cactus chain_tile_trim_filter_one_contig post-stages: */
    bool    cactus_filter_mode;          /* when true, run secondary/primary split + primary rechain + min_chain_score */
    bool    output_secondary_alignments; /* blast["outputSecondaryAlignments"] != 0 */
    int64_t min_primary_chain_score;     /* blast["minPrimaryChainScore"] */

    int     threads;              /* OpenMP threads (0 = auto) */
} RcPaffyChainParams;

static inline void rc_paffy_params_init_default(RcPaffyChainParams *p) {
    p->max_gap_length              = 1000000;
    p->chain_gap_open              = 5000;
    p->chain_gap_extend            = 1;
    p->trim_fraction_chain         = 1.0f;
    p->do_tile                     = true;
    p->max_tile_level              = 0;
    p->do_trim_tails               = false;
    p->trim_by_identity            = true;
    p->trim_identity_frac          = 0.05f;
    p->trim_end_frac               = 1.0f;
    p->cactus_filter_mode          = false;
    p->output_secondary_alignments = true;
    p->min_primary_chain_score     = 0;
    p->threads                     = 0;
}

/*
 * Run parallel deterministic PAF chaining + tiling + tail-trimming (+ optional Cactus
 * primary/secondary rechain & score filtering) completely in memory on an ASCII PAF
 * buffer (`in_paf_buf[0..in_len)`), returning a newly allocated buffer `*out_paf_buf`
 * (`*out_len` bytes, free with `free()`).
 * Byte-for-byte identical to CLI `paffy chain | paffy tile | paffy trim [| filter/rechain]`.
 */
int rc_paffy_pipeline_mem(const char *in_paf_buf,
                          size_t in_len,
                          const RcPaffyChainParams *params,
                          char **out_paf_buf,
                          size_t *out_len);

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_PAFFY_API_H_ */
