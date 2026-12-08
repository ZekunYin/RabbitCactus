#ifndef RC_CORE_TYPES_H_
#define RC_CORE_TYPES_H_

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "rc_mem.h"
#include "rc_simd.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Compact 2-bit + ambiguity + softmask sequence store shared across:
 *   librc_red -> librc_lastz -> librc_paffy -> librc_cons -> librc_chal
 *
 * Base encoding in `dna_2bit` (4 bases per byte, LSB-first per 2-bit slot):
 *   A/a = 0, C/c = 1, G/g = 2, T/t = 3 (non-ACGT defaults to 0 with `ambig_1bit` = 1).
 *
 * `softmask_1bit`: 1 bit per base (1 = lowercase / repeat-masked).
 * `ambig_1bit`   : 1 bit per base (1 = 'N' or IUPAC non-ACGT; exact ASCII stored in
 *                  sparse `iupac_exceptions` when non-'N' IUPAC occurs).
 */
typedef struct RcContigMeta {
    uint32_t name_offset;   /* Offset into RcSeqStore::name_arena (null-terminated) */
    uint32_t name_len;
    uint64_t base_offset;   /* Global base offset in RcSeqStore bitarrays */
    uint64_t length;        /* Contig length in bp */
} RcContigMeta;

typedef struct RcIupacException {
    uint64_t global_pos;
    uint8_t  ascii_upper;   /* Uppercase IUPAC symbol other than A/C/G/T/N (e.g. R,Y,S,W,K,M,B,D,H,V) */
} RcIupacException;

typedef struct RcSeqStore {
    uint32_t num_contigs;
    uint64_t total_bases;

    RcContigMeta *contigs;
    char         *name_arena;
    size_t        name_arena_bytes;

    uint8_t      *dna_2bit;       /* (total_bases + 3) / 4 + 64 bytes */
    uint64_t     *softmask_1bit;  /* (total_bases + 63) / 64 + 8 words */
    uint64_t     *ambig_1bit;     /* (total_bases + 63) / 64 + 8 words */

    RcIupacException *iupac_exc;
    size_t            num_iupac_exc;
    size_t            cap_iupac_exc;

    uint8_t           owns_buffers; /* 1 if heap-owned, 0 if mapped in MPI_Win shared memory */
} RcSeqStore;

/*
 * Compact binary PAF representation (`RcBpafBlock`), ~8x smaller than ASCII PAF
 * and zero-parse across lastz -> paffy (dechunk/invert/chain/tile/trim) -> consolidated.
 *
 * CIGAR encoding (`cigar_ops` pool, BAM-compatible 32-bit words):
 *   op = word & 0xF  (0='M', 1='I', 2='D', 7='=', 8='X')
 *   len = word >> 4
 */
typedef enum RcCigarOp {
    RC_CIGAR_M  = 0,
    RC_CIGAR_I  = 1,
    RC_CIGAR_D  = 2,
    RC_CIGAR_EQ = 7,
    RC_CIGAR_X  = 8
} RcCigarOp;

static inline uint32_t rc_pack_cigar(uint32_t len, RcCigarOp op) {
    return (len << 4) | ((uint32_t)op & 0xFu);
}

static inline RcCigarOp rc_cigar_op(uint32_t packed) {
    return (RcCigarOp)(packed & 0xFu);
}

static inline uint32_t rc_cigar_len(uint32_t packed) {
    return packed >> 4;
}

typedef struct RcBpafRecord {
    uint32_t q_contig_id;
    uint32_t q_len;
    uint32_t q_start;
    uint32_t q_end;

    uint32_t t_contig_id;
    uint32_t t_len;
    uint32_t t_start;
    uint32_t t_end;

    int32_t  score;         /* s1:i:<score> */
    uint32_t matches;       /* col 10: residue matches */
    uint32_t block_len;     /* col 11: alignment block length */
    uint8_t  mapq;          /* col 12: mapping quality (default 255) */
    uint8_t  strand;        /* '+' (0) or '-' (1) */
    uint16_t flags;         /* chain/tile state flags */

    int32_t  chain_id;      /* cn:i:<id> (-1 if unset) */
    int32_t  chain_score;   /* cs/tl score if chained */

    uint64_t cigar_offset;  /* Offset into RcBpafBlock::cigar_pool */
    uint32_t cigar_n_ops;   /* Number of 32-bit CIGAR operations */
    uint32_t mismatches;    /* NM:i count when computed */
} RcBpafRecord;

typedef struct RcBpafBlock {
    RcBpafRecord *records;
    size_t        num_records;
    size_t        cap_records;

    uint32_t     *cigar_pool;
    size_t        num_cigar_ops;
    size_t        cap_cigar_ops;

    char         *name_arena;
    size_t        name_bytes;
    size_t        cap_name_bytes;

    uint32_t     *name_offsets;
    size_t        num_names;
    size_t        cap_names;
} RcBpafBlock;

static inline void rc_bpaf_block_init(RcBpafBlock *b) {
    if (b) memset(b, 0, sizeof(*b));
}

static inline void rc_bpaf_block_clear(RcBpafBlock *b) {
    if (!b) return;
    b->num_records   = 0;
    b->num_cigar_ops = 0;
    b->name_bytes    = 0;
    b->num_names     = 0;
}

static inline void rc_bpaf_block_free(RcBpafBlock *b) {
    if (!b) return;
    free(b->records);
    free(b->cigar_pool);
    free(b->name_arena);
    free(b->name_offsets);
    memset(b, 0, sizeof(*b));
}

static inline uint32_t rc_bpaf_intern_name(RcBpafBlock *b, const char *name, size_t len) {
    /* Fast check against most recent 2 names (covers 99.9% of single/pair contig runs in O(1)!) */
    if (b->num_names > 0) {
        uint32_t last_id = (uint32_t)(b->num_names - 1u);
        const char *s = b->name_arena + b->name_offsets[last_id];
        if (strncmp(s, name, len) == 0 && s[len] == '\0') return last_id;
    }
    if (b->num_names > 1) {
        uint32_t prev_id = (uint32_t)(b->num_names - 2u);
        const char *s = b->name_arena + b->name_offsets[prev_id];
        if (strncmp(s, name, len) == 0 && s[len] == '\0') return prev_id;
    }
    if (b->num_names == b->cap_names) {
        size_t ncap = b->cap_names ? (b->cap_names * 2u) : 64u;
        b->name_offsets = (uint32_t *)realloc(b->name_offsets, ncap * sizeof(uint32_t));
        b->cap_names = ncap;
    }
    if (b->name_bytes + len + 1u > b->cap_name_bytes) {
        size_t ncap = b->cap_name_bytes ? (b->cap_name_bytes * 2u) : 4096u;
        while (ncap < b->name_bytes + len + 1u) ncap *= 2u;
        b->name_arena = (char *)realloc(b->name_arena, ncap);
        b->cap_name_bytes = ncap;
    }
    uint32_t id = (uint32_t)b->num_names++;
    b->name_offsets[id] = (uint32_t)b->name_bytes;
    memcpy(b->name_arena + b->name_bytes, name, len);
    b->name_arena[b->name_bytes + len] = '\0';
    b->name_bytes += len + 1u;
    return id;
}

/*
 * Serialized Flower batch packet for stateless OpenMP / MPI distributed BAR + Reference.
 * Guarantees rank-count invariance by embedding each flower's deterministic Name
 * allocation interval `[base_name_id, base_name_id + name_stride)` and position-seeded RNG key.
 */
#define RC_FLOWER_PACKET_MAGIC 0x52434650u /* "RCFP" */

typedef struct RcFlowerTaskHeader {
    uint32_t magic;
    uint32_t num_flowers;
    uint64_t batch_seq_index;
    uint64_t total_payload_bytes;
} RcFlowerTaskHeader;

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_TYPES_H_ */
