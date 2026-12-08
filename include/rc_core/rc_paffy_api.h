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

/*
 * Pre-indexed FASTA sequence dictionary (`header -> uppercase/raw sequence`) that can be
 * cached per target chunk across all queries aligned to that target, eliminating repeated
 * single-threaded `fastaReadToFunction` parsing in `paffy left_align`.
 */
typedef struct RcPaffySeqMap RcPaffySeqMap;

enum {
    RC_PAFFY_NO_ALIGN        = 0,
    RC_PAFFY_LEFT_ALIGN      = 1,
    RC_PAFFY_CANONICAL_ALIGN = 2
};

RcPaffySeqMap *rc_paffy_seqmap_from_mem(const char *fasta_buf, size_t fasta_len);
RcPaffySeqMap *rc_paffy_seqmap_load_fasta(const char *fasta_path);
void           rc_paffy_seqmap_destroy(RcPaffySeqMap *map);

/*
 * Fused parallel in-memory `paffy left_align [--canonical] | paffy dechunk [--query|--target]`.
 * 100% byte-for-byte identical to running CLI `paffy left_align` piped into `paffy dechunk`.
 * When `align_mode == RC_PAFFY_NO_ALIGN`, `target_seqs` and `query_seqs` may be NULL
 * (performing parallel in-memory `paffy dechunk` only).
 */
int rc_paffy_left_align_dechunk_mem(const char *in_paf_buf,
                                    size_t in_len,
                                    const RcPaffySeqMap *target_seqs,
                                    const RcPaffySeqMap *query_seqs,
                                    int align_mode,
                                    bool dechunk_query,
                                    bool dechunk_target,
                                    int threads,
                                    char **out_paf_buf,
                                    size_t *out_len);

/*
 * v4.3 Direct binary `RcBpafBlock` -> parallel `left_align [--canonical]` + `dechunk`.
 * Eliminates ASCII PAF serialization in lastz and `paf_parse`/`cigar_parse` string parsing in paffy,
 * while producing 100% byte-for-byte identical output to `rc_paffy_left_align_dechunk_mem`.
 */
int rc_paffy_left_align_dechunk_bpaf(const RcBpafBlock *in_bpaf,
                                     const RcPaffySeqMap *target_seqs,
                                     const RcPaffySeqMap *query_seqs,
                                     int align_mode,
                                     bool dechunk_query,
                                     bool dechunk_target,
                                     int threads,
                                     char **out_paf_buf,
                                     size_t *out_len);

/*
 * v5 Parallel In-Memory `paffy invert`:
 * 100% byte-for-byte identical to CLI `paffy invert`.
 */
int rc_paffy_invert_mem(const char *in_paf_buf,
                        size_t in_len,
                        int threads,
                        char **out_paf_buf,
                        size_t *out_len);

/*
 * v5 Fused Parallel In-Memory `trimIngroups` (`paffy to_bed --excludeAligned --binary --minSize ... -q ...`
 * + `faffy extract --flank ...`):
 * 100% byte-for-byte identical to CLI `paffy to_bed` piped into `faffy extract`.
 */
int rc_paffy_trim_ingroups_extract_mem(const char *in_paf_buf,
                                       size_t in_len,
                                       const char *query_fasta_path,
                                       int64_t bed_min_size,
                                       int64_t flank,
                                       int threads,
                                       char **out_fasta_buf,
                                       size_t *out_len);

/*
 * v5 Fused Parallel In-Memory `trimOutgroups` (`paffy to_bed --binary --excludeUnaligned --includeInverted`
 * + N x `faffy extract --skipMissing --minSize 1 --flank ...` + `paffy upconvert`):
 * Writes each trimmed outgroup FASTA directly to `trimmed_og_out_paths[0..num_outgroups-1]` and
 * returns the upconverted PAF buffer in `*out_paf_buf` (`*out_len` bytes).
 * 100% byte-for-byte identical to the CLI 3-stage pipeline with zero intermediate PAF/BED files.
 */
int rc_paffy_trim_outgroups_upconvert_mem(const char *in_paf_buf,
                                          size_t in_len,
                                          const char *const *og_fasta_paths,
                                          const char *const *trimmed_og_out_paths,
                                          size_t num_outgroups,
                                          int64_t flank,
                                          int threads,
                                          char **out_paf_buf,
                                          size_t *out_len);

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_PAFFY_API_H_ */
