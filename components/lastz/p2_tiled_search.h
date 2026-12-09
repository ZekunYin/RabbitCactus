#ifndef P2_TILED_SEARCH_H
#define P2_TILED_SEARCH_H

// ============================================================================
// P2: 2D L2-Tiled Evaluation + Sparse Exact diag_tab Replay (Mode 1A)
// ============================================================================
// P2-b: Single-threaded prototype + L3 shadow-mode verifier (RC_P2_SHADOW=1).
// P2-c: SIMD + multithreaded execution (enabled after P2-b passes 0-diff gate).

typedef struct {
    uint32_t  t_len;
    uint32_t  seed_len;
    uint32_t  step;
    uint32_t  ry_buckets;
    uint32_t  ag_bits;
    uint32_t  ag_mask;
    uint32_t  with_trans;
    uint32_t  t_rel_bits;
    uint32_t  t_tile_bp;
    uint32_t  n_t_tiles;
    uint32_t  n_t_seeds;
    uint32_t *tile_ry_off;   // [n_t_tiles * (ry_buckets + 1)]
    uint32_t *t_pk32;        // [n_t_seeds]: (ag << t_rel_bits) | (pos1 - t_beg - 1u)
} P2TargetTiles;

typedef struct {
    uint32_t key;            // ((pos2 - p2_base) << 4) | trans_rank
    uint32_t pos1;
    uint32_t right_scanned;
    uint8_t  is_cand;
} P2ReplayRec;

typedef struct {
    uint32_t hsp_pos1;
    uint32_t hsp_pos2;
    uint32_t hsp_len;
    score    sim;
    uint64_t ord;
} P2HspRec;

typedef struct {
    P2HspRec *data;
    uint32_t  len;
    uint32_t  cap;
} P2HspVec;

typedef struct {
    P2ReplayRec *data;
    uint32_t     len;
    uint32_t     cap;
} P2ReplayVec;

static inline int p2_shadow_enabled(void) {
#if defined(RC_P2_SHADOW) && RC_P2_SHADOW
    return 1;
#else
    static int checked = 0;
    static int on      = 0;
    if (__builtin_expect(!checked, 0)) {
        const char *e = getenv("RC_P2_SHADOW");
        if (!e) e = getenv("RABBITLASTZ_P2_SHADOW");
        on = (e != NULL && e[0] == '1');
        checked = 1;
    }
    return on;
#endif
}

static inline int p2_mode_enabled(void) {
    static int checked = 0;
    static int on      = 0;
    if (__builtin_expect(!checked, 0)) {
        const char *e = getenv("RC_P2_ENABLE");
        if (!e) e = getenv("RABBITLASTZ_P2_ENABLE");
        on = (e != NULL && e[0] == '1');
        checked = 1;
    }
    return on;
}

static inline uint32_t p2_cfg_t_rel_bits(uint32_t ag_bits) {
    uint32_t max_bits = (ag_bits <= 14u) ? 18u : 17u; // <= 256 Kbp or 128 Kbp so (ag << t_rel_bits) | rel fits in uint32_t
    const char *e = getenv("RC_P2_T_BLOCK");
    if (e && e[0]) {
        long v = atol(e);
        if (v >= 4096L) {
            uint32_t b = 12u;
            while ((1UL << (b + 1u)) <= (unsigned long)v && b < max_bits) b++;
            return b;
        }
    }
    return max_bits;
}

static inline uint32_t p2_cfg_q_super_bp(void) {
    const char *e = getenv("RC_P2_Q_SUPER");
    if (e && e[0]) {
        long v = atol(e);
        if (v >= 4096L && v <= (1L << 24)) {
            uint32_t p = 4096u;
            while ((p << 1) <= (uint32_t)v) p <<= 1;
            return p;
        }
    }
    return 131072u; // 128 Kbp default
}

static inline uint32_t p2_cfg_w_shift(void) {
    const char *e = getenv("RC_P2_W");
    if (e && e[0]) {
        int v = atoi(e);
        if (v == 32)  return 5u;
        if (v == 64)  return 6u;
        if (v == 128) return 7u;
    }
    return 6u; // W = 64 bp default
}

static void p2_free_target_tiles(FastCliEngine *ctx) {
    P2TargetTiles *pt = (P2TargetTiles *)ctx->p2_target;
    if (!pt) return;
    free(pt->tile_ry_off);
    free(pt->t_pk32);
    free(pt);
    ctx->p2_target = NULL;
}

static P2TargetTiles *p2_ensure_target_tiles(FastCliEngine *ctx, const u8 *t_v, uint32_t t_len) {
    P2TargetTiles *pt = (P2TargetTiles *)ctx->p2_target;
    if (pt && pt->t_len == t_len && pt->seed_len == ctx->seed_len &&
        pt->step == ctx->step && pt->ry_buckets == ctx->ry_buckets && pt->ag_bits == ctx->ag_bits) {
        return pt;
    }
    p2_free_target_tiles(ctx);

    if (ctx->ry_bits > 15u || ctx->ag_bits > 15u || t_len < ctx->seed_len) return NULL;
    uint32_t t_rel_bits = p2_cfg_t_rel_bits(ctx->ag_bits);
    uint32_t t_tile_bp  = 1u << t_rel_bits;
    uint32_t n_t_tiles  = (t_len + t_tile_bp - 1u) / t_tile_bp;
    if (n_t_tiles == 0u) return NULL;

    pt = (P2TargetTiles *)calloc(1, sizeof(P2TargetTiles));
    if (!pt) { perror("calloc P2TargetTiles"); exit(1); }
    pt->t_len      = t_len;
    pt->seed_len   = ctx->seed_len;
    pt->step       = ctx->step;
    pt->ry_buckets = ctx->ry_buckets;
    pt->ag_bits    = ctx->ag_bits;
    pt->ag_mask    = (1u << ctx->ag_bits) - 1u;
    pt->with_trans = ctx->with_trans;
    pt->t_rel_bits = t_rel_bits;
    pt->t_tile_bp  = t_tile_bp;
    pt->n_t_tiles  = n_t_tiles;

    uint32_t ry_stride = ctx->ry_buckets + 1u;
    pt->tile_ry_off = (uint32_t *)cli_alloc64((size_t)n_t_tiles * (size_t)ry_stride * sizeof(uint32_t));
    uint32_t max_seeds = (t_len / ctx->step) + n_t_tiles * 4u + 64u;
    pt->t_pk32      = (uint32_t *)cli_alloc64((size_t)max_seeds * sizeof(uint32_t));

    uint64_t *tmp_pack = (uint64_t *)cli_alloc64((size_t)(t_tile_bp + 64u) * sizeof(uint64_t));
    uint32_t *ry_cur   = (uint32_t *)cli_alloc64((size_t)(ctx->ry_buckets + 16u) * sizeof(uint32_t));

    uint32_t global_off = 0u;
    for (uint32_t ti = 0u; ti < n_t_tiles; ti++) {
        uint32_t t_beg = ti << t_rel_bits;
        uint32_t t_end = (t_beg + t_tile_bp < t_len) ? (t_beg + t_tile_bp) : t_len;
        uint32_t pos_sub = t_beg + 1u;
        uint32_t n = cli_extract_seeds_range(ctx, t_v, t_beg, t_end, pos_sub, ctx->step, tmp_pack, ry_cur);

        uint32_t *off_arr = pt->tile_ry_off + (size_t)ti * ry_stride;
        uint32_t sum = global_off;
        for (uint32_t b = 0u; b < ctx->ry_buckets; b++) {
            uint32_t c = ry_cur[b];
            off_arr[b] = sum;
            ry_cur[b]  = sum;
            sum += c;
        }
        off_arr[ctx->ry_buckets] = sum;
        global_off = sum;

        // Scatter in reverse order so each (ti, ry) bucket has strictly descending pos1!
        for (int32_t i = (int32_t)n - 1; i >= 0; i--) {
            uint64_t pk  = tmp_pack[i];
            uint32_t ry  = (uint32_t)((pk >> 15) & 0x7FFFu);
            uint32_t ag  = (uint32_t)(pk & 0x7FFFu);
            uint32_t rel = (uint32_t)(pk >> 30); // pos1 - (t_beg + 1u) in [0, t_tile_bp - 1]
            uint32_t dst = ry_cur[ry]++;
            pt->t_pk32[dst] = (ag << t_rel_bits) | rel;
        }
    }
    pt->n_t_seeds = global_off;

    free(tmp_pack);
    free(ry_cur);
    ctx->p2_target = pt;
    return pt;
}

static inline void p2_hspvec_push(P2HspVec *v, uint64_t ord, uint32_t p1, uint32_t p2, uint32_t len, score sim) {
    if (__builtin_expect(v->len >= v->cap, 0)) {
        uint32_t nc = v->cap ? v->cap * 2u : 256u;
        v->data = (P2HspRec *)realloc(v->data, (size_t)nc * sizeof(P2HspRec));
        if (!v->data) { perror("realloc P2HspVec"); exit(1); }
        v->cap = nc;
    }
    v->data[v->len].ord      = ord;
    v->data[v->len].hsp_pos1 = p1;
    v->data[v->len].hsp_pos2 = p2;
    v->data[v->len].hsp_len  = len;
    v->data[v->len].sim      = sim;
    v->len++;
}

static inline void p2_replayvec_push(P2ReplayVec *v, P2ReplayRec r) {
    if (__builtin_expect(v->len >= v->cap, 0)) {
        uint32_t nc = v->cap ? v->cap * 2u : 4096u;
        v->data = (P2ReplayRec *)realloc(v->data, (size_t)nc * sizeof(P2ReplayRec));
        if (!v->data) { perror("realloc P2ReplayVec"); exit(1); }
        v->cap = nc;
    }
    v->data[v->len++] = r;
}

static int p2_cmp_replay_ord(const void *pa, const void *pb) {
    const P2ReplayRec *a = (const P2ReplayRec *)pa;
    const P2ReplayRec *b = (const P2ReplayRec *)pb;
    uint64_t oa = ((uint64_t)a->key << 32) | (uint64_t)(0xFFFFFFFFu - a->pos1);
    uint64_t ob = ((uint64_t)b->key << 32) | (uint64_t)(0xFFFFFFFFu - b->pos1);
    return (oa < ob) ? -1 : ((oa > ob) ? 1 : 0);
}

static int p2_cmp_hsp_ord(const void *pa, const void *pb) {
    uint64_t a = ((const P2HspRec *)pa)->ord;
    uint64_t b = ((const P2HspRec *)pb)->ord;
    return (a < b) ? -1 : ((a > b) ? 1 : 0);
}

// Grid stores 2 bits per (hDiag, bin) packed 32 bins per uint64_t:
//   bits [0..31]  = seen1 (at least 1 hit in bin)
//   bits [32..63] = seen2 (at least 2 hits in bin)
static inline void p2_grid_mark(uint64_t * restrict grid, uint32_t stride_words, uint32_t hDiag, uint32_t bin) {
    uint32_t w   = bin >> 5;
    uint32_t bit = bin & 31u;
    uint64_t *cell = &grid[(size_t)hDiag * stride_words + w];
    uint64_t m1 = 1ULL << bit;
    uint64_t v  = *cell;
    if (v & m1) *cell = v | (m1 << 32);
    else        *cell = v | m1;
}

static inline int p2_grid_has_neighbor(
    const uint64_t * restrict grid, uint32_t stride_words,
    uint32_t hDiag, uint32_t b, uint32_t n_bins
) {
    const uint64_t *row = &grid[(size_t)hDiag * stride_words];
    uint64_t w0 = row[b >> 5];
    uint32_t bit0 = b & 31u;
    if ((w0 >> (bit0 + 32u)) & 1ULL) return 1; // >= 2 hits in bin b
    if (b > 0u) {
        uint32_t bm1 = b - 1u;
        if ((row[bm1 >> 5] >> (bm1 & 31u)) & 1ULL) return 1;
    }
    if (b + 1u < n_bins) {
        uint32_t bp1 = b + 1u;
        if ((row[bp1 >> 5] >> (bp1 & 31u)) & 1ULL) return 1;
    }
    return 0;
}

static inline int p2_grid_bin_seen1(
    const uint64_t * restrict grid, uint32_t stride_words,
    uint32_t hDiag, uint32_t b
) {
    return (int)((grid[(size_t)hDiag * stride_words + (b >> 5)] >> (b & 31u)) & 1ULL);
}

static inline int p2_grid_bin_seen2(
    const uint64_t * restrict grid, uint32_t stride_words,
    uint32_t hDiag, uint32_t b
) {
    return (int)((grid[(size_t)hDiag * stride_words + (b >> 5)] >> ((b & 31u) + 32u)) & 1ULL);
}

static inline void p2_eval_unclipped_hit_st(
    const FastCliEngine *ctx,
    const u8 *t_v, const u8 *t_cls, uint32_t t_len,
    const u8 *q_v, const u8 *q_cls, uint32_t q_len,
    uint32_t pos1, uint32_t pos2,
    const hitprocinfo *hp,
    uint32_t *out_right_scanned,
    score    *out_right_score,
    int      *out_is_cand
) {
    const score xDrop      = hp->xDrop;
    const score hsp_s      = hp->hspThreshold.s;
    const scorerow *raw_sub = hp->scoring->sub;
    const int32_t diag     = (int32_t)pos1 - (int32_t)pos2;
    const int64_t rlim     = (int64_t)q_len + (int64_t)diag;
    const uint32_t stop_r  = ((int64_t)t_len <= rlim) ? t_len : (uint32_t)rlim;
    const uint32_t max_r   = stop_r - pos1;
    const uint32_t unclip_stop_l = (diag > 0) ? (uint32_t)diag : 0u;
    const uint32_t unclip_max_l  = pos1 - unclip_stop_l;
    const int use_cls      = (t_cls != NULL && q_cls != NULL && ctx->xdrop16_safe);
    const int has_sent     = (ctx->t_has_sent | ctx->q_has_sent);

    score rightScore = 0, rrun = 0;
    uint32_t sc = 0u;
    if (use_cls) {
        const int16_t *msub64 = ctx->msub64;
        while (sc < max_r && rrun >= rightScore - xDrop) {
            int16_t sv16 = msub64[cli_tcls4_scalar(t_cls, pos1 + sc) | q_cls[pos2 + sc]];
            score sv = (has_sent && sv16 > 16384) ? raw_sub[t_v[pos1 + sc]][q_v[pos2 + sc]] : (score)sv16;
            rrun += sv;
            sc++;
            if (rrun > rightScore) rightScore = rrun;
        }
    } else {
        while (sc < max_r && rrun >= rightScore - xDrop) {
            rrun += raw_sub[t_v[pos1 + sc]][q_v[pos2 + sc]];
            sc++;
            if (rrun > rightScore) rightScore = rrun;
        }
    }
    *out_right_scanned = sc;
    *out_right_score   = rightScore;

    score need_left = hsp_s - rightScore;
    if (need_left <= 0) {
        *out_is_cand = 1;
        return;
    }
    if ((int64_t)unclip_max_l * (int64_t)ctx->max_sub < (int64_t)need_left) {
        *out_is_cand = 0;
        return;
    }

    score lrun = 0, lbest = 0;
    if (use_cls) {
        const int16_t *msub64 = ctx->msub64;
        for (uint32_t lsc = 0u; lsc < unclip_max_l && lrun >= lbest - xDrop; lsc++) {
            int16_t sv16 = msub64[cli_tcls4_scalar(t_cls, pos1 - 1u - lsc) | q_cls[pos2 - 1u - lsc]];
            score sv = (has_sent && sv16 > 16384) ? raw_sub[t_v[pos1 - 1u - lsc]][q_v[pos2 - 1u - lsc]] : (score)sv16;
            lrun += sv;
            if (lrun > lbest) {
                lbest = lrun;
                if (lbest >= need_left) {
                    *out_is_cand = 1;
                    return;
                }
            }
        }
    } else {
        for (uint32_t lsc = 0u; lsc < unclip_max_l && lrun >= lbest - xDrop; lsc++) {
            lrun += raw_sub[t_v[pos1 - 1u - lsc]][q_v[pos2 - 1u - lsc]];
            if (lrun > lbest) {
                lbest = lrun;
                if (lbest >= need_left) {
                    *out_is_cand = 1;
                    return;
                }
            }
        }
    }
    *out_is_cand = 0;
}

// Re-probe a query sub-range [r_beg, r_end) (0-based offsets whose pos2 = i + 1) on bucket `target_hDiag`
// in exact canonical order (pos2 asc, trans_rank asc, pos1 desc), advancing `cur_old` up to `pos2_limit`.
static void p2_reprobe_range_for_hdiag(
    const FastCliEngine *ctx,
    const P2TargetTiles *pt,
    const u8 *t_v, const u8 *t_cls, uint32_t t_len,
    const u8 *q_v, const u8 *q_cls, uint32_t q_len,
    const hitprocinfo *hp,
    int self_mode, uint64_t opp_sum, const seqpartition *q_sp,
    uint32_t r_beg, uint32_t r_end, uint32_t pos2_limit, uint32_t target_hDiag,
    uint32_t *io_cur_old
) {
    if (r_beg >= r_end || r_end < ctx->seed_len) return;

    const uint32_t seed_len   = ctx->seed_len;
    const uint32_t ag_bits    = ctx->ag_bits;
    const uint32_t with_trans = ctx->with_trans;
    const uint64_t mask_ry    = ctx->mask_ry;
    const uint64_t mask_ag    = ctx->mask_ag;
    const uint16_t * restrict r2b = ctx->rank_to_ag_bit;
    const s8 *u2b             = upper_nuc_to_bits;

    uint32_t i = (r_beg >= seed_len - 1u) ? (r_beg - (seed_len - 1u)) : 0u;
    uint64_t w = 0;
    uint32_t run = 0;
    for (; i < r_beg && i < r_end; i++) {
        int8_t b = u2b[q_v[i]];
        if (b < 0) { run = 0; w = 0; }
        else       { w = (w << 2) | (uint64_t)(uint8_t)b; run++; }
    }

    uint32_t part_ix = 0u;
    uint32_t cur_old = *io_cur_old;
    const score xDrop = hp->xDrop;
    const scorerow *raw_sub = hp->scoring->sub;
    const int use_cls  = (t_cls != NULL && q_cls != NULL && ctx->xdrop16_safe);
    const int has_sent = (ctx->t_has_sent | ctx->q_has_sent);
    const int has_csr  = (ctx->use_csr && ctx->csr_bm != NULL);

    for (; i < r_end; i++) {
        int8_t b = u2b[q_v[i]];
        if (b < 0) { run = 0; w = 0; continue; }
        w = (w << 2) | (uint64_t)(uint8_t)b;
        if (++run < seed_len) continue;
        uint32_t pos2 = i + 1u;
        if (pos2 >= pos2_limit) break;

        uint32_t ry  = (uint32_t)_pext_u64(w, mask_ry);
        uint32_t qag = (uint32_t)_pext_u64(w, mask_ag);
        uint32_t lim1 = (self_mode != 0) ? cli_self_lim1(pos2, self_mode, opp_sum, seed_len, q_sp, &part_ix) : UINT32_MAX;

        uint32_t n_probes = (with_trans == 1u) ? (1u + ag_bits) : 1u;
        if (has_csr) {
            const uint64_t * restrict bm   = ctx->csr_bm;
            const uint32_t * restrict rnk  = ctx->csr_rank;
            const uint32_t * restrict coff = ctx->csr_off;
            const uint32_t * restrict parr = ctx->pos_arr;
            for (uint32_t pr = 0u; pr < n_probes; pr++) {
                uint32_t key24 = (ry << ag_bits) | ((pr == 0u) ? qag : (qag ^ (uint32_t)r2b[pr - 1u]));
                if (!((bm[key24 >> 6] >> (key24 & 63u)) & 1ULL)) continue;
                uint32_t g = cli_csr_gid(bm, rnk, key24);
                uint32_t tb = coff[g], te = coff[g + 1u];
                if (self_mode != 0) tb = cli_csr_first_lt(parr, tb, te, lim1);
                for (uint32_t x = tb; x < te; x++) {
                    uint32_t pos1 = parr[x];
                    int32_t  diag = (int32_t)pos1 - (int32_t)pos2;
                    uint32_t hd   = ((uint32_t)diag) & CLI_DIAG_HASH_MASK;
                    if (hd != target_hDiag) continue;
                    if (cur_old > pos2 - seed_len) continue;

                    int64_t rlim = (int64_t)q_len + (int64_t)diag;
                    uint32_t stop_r = ((int64_t)t_len <= rlim) ? t_len : (uint32_t)rlim;
                    uint32_t max_r  = stop_r - pos1;
                    score rscore = 0, rrun = 0;
                    uint32_t sc = 0u;
                    if (use_cls) {
                        const int16_t *msub64 = ctx->msub64;
                        while (sc < max_r && rrun >= rscore - xDrop) {
                            int16_t sv16 = msub64[cli_tcls4_scalar(t_cls, pos1 + sc) | q_cls[pos2 + sc]];
                            score sv = (has_sent && sv16 > 16384) ? raw_sub[t_v[pos1 + sc]][q_v[pos2 + sc]] : (score)sv16;
                            rrun += sv;
                            sc++;
                            if (rrun > rscore) rscore = rrun;
                        }
                    } else {
                        while (sc < max_r && rrun >= rscore - xDrop) {
                            rrun += raw_sub[t_v[pos1 + sc]][q_v[pos2 + sc]];
                            sc++;
                            if (rrun > rscore) rscore = rrun;
                        }
                    }
                    uint32_t extent = pos2 + sc;
                    if (extent > cur_old) cur_old = extent;
                }
            }
        } else if (pt != NULL) {
            const uint32_t t_rel_bits = pt->t_rel_bits;
            const uint32_t t_rel_mask = (1u << t_rel_bits) - 1u;
            const uint32_t ry_stride  = pt->ry_buckets + 1u;
            for (uint32_t pr = 0u; pr < n_probes; pr++) {
                uint32_t want_ag = (pr == 0u) ? qag : (qag ^ (uint32_t)r2b[pr - 1u]);
                for (int32_t ti = (int32_t)pt->n_t_tiles - 1; ti >= 0; ti--) {
                    uint32_t t_beg = (uint32_t)ti << t_rel_bits;
                    if (self_mode != 0 && t_beg >= lim1) continue;
                    const uint32_t *t_ry_off = pt->tile_ry_off + (size_t)ti * ry_stride;
                    uint32_t tb = t_ry_off[ry], te = t_ry_off[ry + 1u];
                    for (uint32_t x = tb; x < te; x++) {
                        uint32_t tpk = pt->t_pk32[x];
                        if ((tpk >> t_rel_bits) != want_ag) continue;
                        uint32_t pos1 = t_beg + 1u + (tpk & t_rel_mask);
                        if (self_mode != 0 && pos1 >= lim1) continue;
                        int32_t  diag = (int32_t)pos1 - (int32_t)pos2;
                        uint32_t hd   = ((uint32_t)diag) & CLI_DIAG_HASH_MASK;
                        if (hd != target_hDiag) continue;
                        if (cur_old > pos2 - seed_len) continue;

                        int64_t rlim = (int64_t)q_len + (int64_t)diag;
                        uint32_t stop_r = ((int64_t)t_len <= rlim) ? t_len : (uint32_t)rlim;
                        uint32_t max_r  = stop_r - pos1;
                        score rscore = 0, rrun = 0;
                        uint32_t sc = 0u;
                        while (sc < max_r && rrun >= rscore - xDrop) {
                            rrun += raw_sub[t_v[pos1 + sc]][q_v[pos2 + sc]];
                            sc++;
                            if (rrun > rscore) rscore = rrun;
                        }
                        uint32_t extent = pos2 + sc;
                        if (extent > cur_old) cur_old = extent;
                    }
                }
            }
        }
    }
    *io_cur_old = cur_old;
}

static void p2_search_strand_st(
    FastCliEngine *ctx,
    const u8 *t_v, const u8 *t_cls, uint32_t t_len,
    const u8 *q_v, const u8 *q_cls, uint32_t q_len,
    hitprocinfo *hp,
    int self_mode, uint64_t opp_sum, const seqpartition *q_sp,
    P2HspVec *out_hsps_opt
) {
    if (t_len < ctx->seed_len || q_len < ctx->seed_len) return;
    P2TargetTiles *pt = p2_ensure_target_tiles(ctx, t_v, t_len);
    if (!pt || pt->n_t_seeds == 0u) return;

    cli_reset_diag_hash(ctx);
    const uint32_t ep         = ctx->cur_epoch;
    const uint32_t seed_len   = ctx->seed_len;
    const uint32_t ry_buckets = ctx->ry_buckets;
    const uint32_t ag_bits    = ctx->ag_bits;
    const uint32_t ag_mask    = pt->ag_mask;
    const uint32_t with_trans = ctx->with_trans;
    const uint32_t t_rel_bits = pt->t_rel_bits;
    const uint32_t t_rel_mask = (1u << t_rel_bits) - 1u;
    const uint32_t t_tile_bp  = pt->t_tile_bp;
    const uint32_t n_t_tiles  = pt->n_t_tiles;
    const uint32_t ry_stride  = ry_buckets + 1u;
    const uint32_t q_super_bp = p2_cfg_q_super_bp();
    const uint32_t w_shift    = p2_cfg_w_shift();
    const uint32_t w_size     = 1u << w_shift;
    const uint32_t n_bins_max = (q_super_bp >> w_shift) + 2u;
    const uint32_t grid_words = (n_bins_max + 31u) >> 5;

    uint64_t *grid = (uint64_t *)cli_alloc64((size_t)CLI_DIAG_HASH_SIZE * grid_words * sizeof(uint64_t));
    uint32_t *prev_drop_ub = (uint32_t *)cli_alloc64(CLI_DIAG_HASH_SIZE * sizeof(uint32_t));
    uint32_t *cur_drop_ub  = (uint32_t *)cli_alloc64(CLI_DIAG_HASH_SIZE * sizeof(uint32_t));
    memset(prev_drop_ub, 0, CLI_DIAG_HASH_SIZE * sizeof(uint32_t));

    uint64_t *q_pack   = (uint64_t *)cli_alloc64((size_t)(q_super_bp + 64u) * sizeof(uint64_t));
    uint32_t *q_pk32   = (uint32_t *)cli_alloc64((size_t)(q_super_bp + 64u) * sizeof(uint32_t));
    uint32_t *q_ry_off = (uint32_t *)cli_alloc64((size_t)(ry_buckets + 16u) * sizeof(uint32_t));
    uint32_t *q_ry_cur = (uint32_t *)cli_alloc64((size_t)(ry_buckets + 16u) * sizeof(uint32_t));

    uint32_t *ag_head32 = (uint32_t *)cli_alloc64((size_t)ctx->ag_space * sizeof(uint32_t));
    memset(ag_head32, 0xFF, (size_t)ctx->ag_space * sizeof(uint32_t));
    uint32_t  ag_next_cap = 4096u;
    uint32_t *ag_next32   = (uint32_t *)cli_alloc64((size_t)ag_next_cap * sizeof(uint32_t));

    P2ReplayVec replay_vec = { NULL, 0u, 0u };
    P2HspVec    super_hsps = { NULL, 0u, 0u };

    for (uint32_t qs_beg = seed_len - 1u; qs_beg < q_len; ) {
        uint32_t qs_end  = (qs_beg + q_super_bp < q_len) ? (qs_beg + q_super_bp) : q_len;
        uint32_t p2_base = qs_beg + 1u;
        uint32_t n_bins  = ((qs_end - p2_base) >> w_shift) + 1u;

        uint32_t n_q = cli_extract_seeds_range(ctx, q_v, qs_beg, qs_end, p2_base, 1u, q_pack, q_ry_cur);
        if (n_q == 0u) {
            qs_beg = qs_end;
            continue;
        }
        cli_scatter_pk32(q_pack, n_q, ry_buckets, ag_bits, q_ry_off, q_ry_cur, q_pk32);

        memset(grid,        0, (size_t)CLI_DIAG_HASH_SIZE * grid_words * sizeof(uint64_t));
        memset(cur_drop_ub, 0, CLI_DIAG_HASH_SIZE * sizeof(uint32_t));
        replay_vec.len = 0u;
        super_hsps.len = 0u;

        uint32_t tile_max_lim1 = cli_tile_max_lim1(qs_beg, qs_end, self_mode, opp_sum, seed_len, q_sp);

        // Pass 1a: Lightweight cross-T_block (hDiag, pos2/W) occupancy grid
        for (uint32_t ti = 0u; ti < n_t_tiles; ti++) {
            uint32_t t_beg = ti << t_rel_bits;
            if (self_mode != 0 && t_beg >= tile_max_lim1) break;
            const uint32_t *t_ry_off = pt->tile_ry_off + (size_t)ti * ry_stride;
            uint32_t part_ix = 0u;

            for (uint32_t ry = 0u; ry < ry_buckets; ry++) {
                uint32_t tb = t_ry_off[ry], te = t_ry_off[ry + 1u];
                uint32_t qb = q_ry_off[ry], qe = q_ry_off[ry + 1u];
                if (tb == te || qb == qe) continue;
                uint32_t tn = te - tb;

                if (tn <= 64u) {
                    for (uint32_t qi = qb; qi < qe; qi++) {
                        uint32_t qpk  = q_pk32[qi];
                        uint32_t qag  = qpk & ag_mask;
                        uint32_t rel2 = qpk >> ag_bits;
                        uint32_t pos2 = p2_base + rel2;
                        uint32_t b    = rel2 >> w_shift;
                        uint32_t lim1 = (self_mode != 0) ? cli_self_lim1(pos2, self_mode, opp_sum, seed_len, q_sp, &part_ix) : UINT32_MAX;
                        for (uint32_t x = tb; x < te; x++) {
                            uint32_t tpk  = pt->t_pk32[x];
                            uint32_t tag  = tpk >> t_rel_bits;
                            uint32_t xv   = tag ^ qag;
                            int match = (with_trans == 1u) ? ((xv & (xv - 1u)) == 0u) : (xv == 0u);
                            if (!match) continue;
                            uint32_t pos1 = t_beg + 1u + (tpk & t_rel_mask);
                            if (self_mode != 0 && pos1 >= lim1) continue;
                            uint32_t hd = ((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK;
                            p2_grid_mark(grid, grid_words, hd, b);
                        }
                    }
                } else {
                    if (tn > ag_next_cap) {
                        uint32_t nc = cli_next_pow2(tn);
                        free(ag_next32);
                        ag_next32 = (uint32_t *)cli_alloc64((size_t)nc * sizeof(uint32_t));
                        ag_next_cap = nc;
                    }
                    for (int32_t k = (int32_t)tn - 1; k >= 0; k--) {
                        uint32_t tag = pt->t_pk32[tb + (uint32_t)k] >> t_rel_bits;
                        ag_next32[k] = ag_head32[tag];
                        ag_head32[tag] = (uint32_t)k;
                    }
                    for (uint32_t qi = qb; qi < qe; qi++) {
                        uint32_t qpk  = q_pk32[qi];
                        uint32_t qag  = qpk & ag_mask;
                        uint32_t rel2 = qpk >> ag_bits;
                        uint32_t pos2 = p2_base + rel2;
                        uint32_t b    = rel2 >> w_shift;
                        uint32_t lim1 = (self_mode != 0) ? cli_self_lim1(pos2, self_mode, opp_sum, seed_len, q_sp, &part_ix) : UINT32_MAX;
                        uint32_t n_pr = (with_trans == 1u) ? (1u + ag_bits) : 1u;
                        for (uint32_t pr = 0u; pr < n_pr; pr++) {
                            uint32_t tag = (pr == 0u) ? qag : (qag ^ (uint32_t)ctx->rank_to_ag_bit[pr - 1u]);
                            for (uint32_t idx = ag_head32[tag]; idx != UINT32_MAX; idx = ag_next32[idx]) {
                                uint32_t pos1 = t_beg + 1u + (pt->t_pk32[tb + idx] & t_rel_mask);
                                if (self_mode != 0 && pos1 >= lim1) continue;
                                uint32_t hd = ((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK;
                                p2_grid_mark(grid, grid_words, hd, b);
                            }
                        }
                    }
                    for (uint32_t k = 0u; k < tn; k++) {
                        ag_head32[pt->t_pk32[tb + k] >> t_rel_bits] = UINT32_MAX;
                    }
                }
            }
        }

        // Pass 1b: 2D-tiled evaluation + sparse emission
        for (uint32_t ti = 0u; ti < n_t_tiles; ti++) {
            uint32_t t_beg = ti << t_rel_bits;
            if (self_mode != 0 && t_beg >= tile_max_lim1) break;
            const uint32_t *t_ry_off = pt->tile_ry_off + (size_t)ti * ry_stride;
            uint32_t part_ix = 0u;

            for (uint32_t ry = 0u; ry < ry_buckets; ry++) {
                uint32_t tb = t_ry_off[ry], te = t_ry_off[ry + 1u];
                uint32_t qb = q_ry_off[ry], qe = q_ry_off[ry + 1u];
                if (tb == te || qb == qe) continue;
                uint32_t tn = te - tb;

                if (tn <= 64u) {
                    for (uint32_t qi = qb; qi < qe; qi++) {
                        uint32_t qpk  = q_pk32[qi];
                        uint32_t qag  = qpk & ag_mask;
                        uint32_t rel2 = qpk >> ag_bits;
                        uint32_t pos2 = p2_base + rel2;
                        uint32_t b    = rel2 >> w_shift;
                        uint32_t lim1 = (self_mode != 0) ? cli_self_lim1(pos2, self_mode, opp_sum, seed_len, q_sp, &part_ix) : UINT32_MAX;
                        for (uint32_t x = tb; x < te; x++) {
                            uint32_t tpk  = pt->t_pk32[x];
                            uint32_t tag  = tpk >> t_rel_bits;
                            uint32_t xv   = tag ^ qag;
                            int match = (with_trans == 1u) ? ((xv & (xv - 1u)) == 0u) : (xv == 0u);
                            if (!match) continue;
                            uint32_t pos1 = t_beg + 1u + (tpk & t_rel_mask);
                            if (self_mode != 0 && pos1 >= lim1) continue;
                            uint32_t trk = (with_trans == 1u && xv != 0u) ? (uint32_t)ctx->lz_rank[cli_lzcnt32_safe(xv)] : 0u;

                            uint32_t rscan = 0u;
                            score rscore = 0;
                            int is_cand = 0;
                            p2_eval_unclipped_hit_st(ctx, t_v, t_cls, t_len, q_v, q_cls, q_len,
                                                     pos1, pos2, hp, &rscan, &rscore, &is_cand);

                            uint32_t hd = ((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK;
                            int keep = is_cand ||
                                       (rscan + seed_len > w_size) ||
                                       (b == 0u) || (b + 1u >= n_bins) ||
                                       p2_grid_has_neighbor(grid, grid_words, hd, b, n_bins);

                            if (keep) {
                                P2ReplayRec rec;
                                rec.key           = (rel2 << 4) | trk;
                                rec.pos1          = pos1;
                                rec.right_scanned = rscan;
                                rec.is_cand       = (uint8_t)is_cand;
                                p2_replayvec_push(&replay_vec, rec);
                            } else {
                                if (__builtin_expect(p2_shadow_enabled(), 0)) {
                                    uint32_t s_hp1, s_hp2, s_hln;
                                    score s_sim;
                                    int32_t s_diag = (int32_t)pos1 - (int32_t)pos2;
                                    uint32_t s_sl = (s_diag > 0) ? (uint32_t)s_diag : 0u;
                                    int64_t  s_rl64 = (int64_t)q_len + (int64_t)s_diag;
                                    uint32_t s_sr = ((int64_t)t_len <= s_rl64) ? t_len : (uint32_t)s_rl64;
                                    if (cli_eval_hsp_candidate(t_v, q_v, pos1, pos2, s_diag, s_sl, s_sr,
                                                               hp, &s_hp1, &s_hp2, &s_hln, &s_sim)) {
                                        fprintf(stderr, "[FATAL::P2_L3_SHADOW] Dropped hit reached threshold! pos1=%u pos2=%u sim=%d\n",
                                                pos1, pos2, (int)s_sim);
                                        abort();
                                    }
                                }
                                uint32_t ext = pos2 + rscan;
                                if (ext > cur_drop_ub[hd]) cur_drop_ub[hd] = ext;
                            }
                        }
                    }
                } else {
                    for (int32_t k = (int32_t)tn - 1; k >= 0; k--) {
                        uint32_t tag = pt->t_pk32[tb + (uint32_t)k] >> t_rel_bits;
                        ag_next32[k] = ag_head32[tag];
                        ag_head32[tag] = (uint32_t)k;
                    }
                    for (uint32_t qi = qb; qi < qe; qi++) {
                        uint32_t qpk  = q_pk32[qi];
                        uint32_t qag  = qpk & ag_mask;
                        uint32_t rel2 = qpk >> ag_bits;
                        uint32_t pos2 = p2_base + rel2;
                        uint32_t b    = rel2 >> w_shift;
                        uint32_t lim1 = (self_mode != 0) ? cli_self_lim1(pos2, self_mode, opp_sum, seed_len, q_sp, &part_ix) : UINT32_MAX;
                        uint32_t n_pr = (with_trans == 1u) ? (1u + ag_bits) : 1u;
                        for (uint32_t pr = 0u; pr < n_pr; pr++) {
                            uint32_t tag = (pr == 0u) ? qag : (qag ^ (uint32_t)ctx->rank_to_ag_bit[pr - 1u]);
                            for (uint32_t idx = ag_head32[tag]; idx != UINT32_MAX; idx = ag_next32[idx]) {
                                uint32_t pos1 = t_beg + 1u + (pt->t_pk32[tb + idx] & t_rel_mask);
                                if (self_mode != 0 && pos1 >= lim1) continue;

                                uint32_t rscan = 0u;
                                score rscore = 0;
                                int is_cand = 0;
                                p2_eval_unclipped_hit_st(ctx, t_v, t_cls, t_len, q_v, q_cls, q_len,
                                                         pos1, pos2, hp, &rscan, &rscore, &is_cand);

                                uint32_t hd = ((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK;
                                int keep = is_cand ||
                                           (rscan + seed_len > w_size) ||
                                           (b == 0u) || (b + 1u >= n_bins) ||
                                           p2_grid_has_neighbor(grid, grid_words, hd, b, n_bins);

                                if (keep) {
                                    P2ReplayRec rec;
                                    rec.key           = (rel2 << 4) | pr;
                                    rec.pos1          = pos1;
                                    rec.right_scanned = rscan;
                                    rec.is_cand       = (uint8_t)is_cand;
                                    p2_replayvec_push(&replay_vec, rec);
                                } else {
                                    if (__builtin_expect(p2_shadow_enabled(), 0)) {
                                        uint32_t s_hp1, s_hp2, s_hln;
                                        score s_sim;
                                        int32_t s_diag = (int32_t)pos1 - (int32_t)pos2;
                                        uint32_t s_sl = (s_diag > 0) ? (uint32_t)s_diag : 0u;
                                        int64_t  s_rl64 = (int64_t)q_len + (int64_t)s_diag;
                                        uint32_t s_sr = ((int64_t)t_len <= s_rl64) ? t_len : (uint32_t)s_rl64;
                                        if (cli_eval_hsp_candidate(t_v, q_v, pos1, pos2, s_diag, s_sl, s_sr,
                                                                   hp, &s_hp1, &s_hp2, &s_hln, &s_sim)) {
                                            fprintf(stderr, "[FATAL::P2_L3_SHADOW] Dropped hit reached threshold! pos1=%u pos2=%u sim=%d\n",
                                                    pos1, pos2, (int)s_sim);
                                            abort();
                                        }
                                    }
                                    uint32_t ext = pos2 + rscan;
                                    if (ext > cur_drop_ub[hd]) cur_drop_ub[hd] = ext;
                                }
                            }
                        }
                    }
                    for (uint32_t k = 0u; k < tn; k++) {
                        ag_head32[pt->t_pk32[tb + k] >> t_rel_bits] = UINT32_MAX;
                    }
                }
            }
        }

        // Pass 2: Sort sparse records into exact canonical ord(h) and replay diag_tab
        if (replay_vec.len > 1u) {
            qsort(replay_vec.data, replay_vec.len, sizeof(P2ReplayRec), p2_cmp_replay_ord);
        }

        const score xDrop      = hp->xDrop;
        const scorerow *raw_sub = hp->scoring->sub;
        for (uint32_t r = 0u; r < replay_vec.len; r++) {
            const P2ReplayRec rec = replay_vec.data[r];
            uint32_t pos1 = rec.pos1;
            uint32_t pos2 = p2_base + (rec.key >> 4);
            int32_t  diag = (int32_t)pos1 - (int32_t)pos2;
            uint32_t hd   = ((uint32_t)diag) & CLI_DIAG_HASH_MASK;

            uint64_t entry = ctx->diag_tab[hd];
            uint32_t oldDiagEnd = ((uint32_t)(entry >> 32) == ep) ? (uint32_t)entry : 0u;
            if (oldDiagEnd > pos2 - seed_len) continue;

            uint32_t extent = pos2 + rec.right_scanned;
            uint32_t newDiagEnd = (extent > oldDiagEnd) ? extent : oldDiagEnd;
            ctx->diag_tab[hd] = ((uint64_t)ep << 32) | (uint64_t)newDiagEnd;

            if (!rec.is_cand) continue;

            // Long-range stop_l_pos reconstruction check if unclipped left scan stops after oldDiagEnd
            uint32_t cur_old = oldDiagEnd;
            int64_t  sl64    = (int64_t)cur_old + (int64_t)diag;
            uint32_t stop_l_cur = (sl64 > 0) ? (uint32_t)sl64 : 0u;
            uint32_t unclip_stop_l = (diag > 0) ? (uint32_t)diag : 0u;
            if (stop_l_cur < unclip_stop_l) stop_l_cur = unclip_stop_l;

            uint32_t max_l_cur = pos1 - stop_l_cur;
            score lrun = 0, lbest = 0;
            uint32_t lsc = 0u;
            while (lsc < max_l_cur && lrun >= lbest - xDrop) {
                lrun += raw_sub[t_v[pos1 - 1u - lsc]][q_v[pos2 - 1u - lsc]];
                lsc++;
                if (lrun > lbest) lbest = lrun;
            }
            uint32_t l_reach = pos2 - lsc;
            if (l_reach > cur_old) {
                // 1. Cross-Q_super check against prev_drop_ub[hd]
                if (l_reach <= prev_drop_ub[hd]) {
                    uint32_t r_beg = (l_reach > w_size + 1u) ? (l_reach - w_size - 1u) : (seed_len - 1u);
                    if (r_beg < seed_len - 1u) r_beg = seed_len - 1u;
                    p2_reprobe_range_for_hdiag(ctx, pt, t_v, t_cls, t_len, q_v, q_cls, q_len, hp,
                                               self_mode, opp_sum, q_sp,
                                               r_beg, qs_beg, pos2, hd, &cur_old);
                }
                // 2. Intra-Q_super check for any dropped 1-hit bins in [l_reach - W, pos2 - W]
                uint32_t min_p2 = (l_reach > w_size) ? (l_reach - w_size) : p2_base;
                if (min_p2 < p2_base) min_p2 = p2_base;
                if (pos2 > p2_base + w_size) {
                    uint32_t max_p2 = pos2 - w_size;
                    uint32_t b_lo = (min_p2 - p2_base) >> w_shift;
                    uint32_t b_hi = (max_p2 - p2_base) >> w_shift;
                    if (b_hi >= n_bins) b_hi = n_bins - 1u;
                    for (uint32_t bc = b_lo; bc <= b_hi; bc++) {
                        if (p2_grid_bin_seen1(grid, grid_words, hd, bc) &&
                            !p2_grid_bin_seen2(grid, grid_words, hd, bc)) {
                            uint32_t rb = qs_beg + (bc << w_shift);
                            uint32_t re = rb + w_size;
                            if (re > qs_end) re = qs_end;
                            p2_reprobe_range_for_hdiag(ctx, pt, t_v, t_cls, t_len, q_v, q_cls, q_len, hp,
                                                       self_mode, opp_sum, q_sp,
                                                       rb, re, pos2, hd, &cur_old);
                        }
                    }
                }
                if (cur_old > newDiagEnd) {
                    ctx->diag_tab[hd] = ((uint64_t)ep << 32) | (uint64_t)cur_old;
                }
            }

            int64_t final_sl64 = (int64_t)cur_old + (int64_t)diag;
            uint32_t stop_l_pos = (final_sl64 > 0) ? (uint32_t)final_sl64 : 0u;
            int64_t final_rl64 = (int64_t)q_len + (int64_t)diag;
            uint32_t stop_r_pos = ((int64_t)t_len <= final_rl64) ? t_len : (uint32_t)final_rl64;

            uint32_t hp1, hp2, hln;
            score hsim;
            if (cli_eval_hsp_candidate(t_v, q_v, pos1, pos2, diag, stop_l_pos, stop_r_pos,
                                       hp, &hp1, &hp2, &hln, &hsim)) {
                uint64_t ord = ((uint64_t)rec.key << 32) | (uint64_t)(0xFFFFFFFFu - pos1);
                p2_hspvec_push(&super_hsps, ord, hp1, hp2, hln, hsim);
            }
        }

        // Commit surviving HSPs in strict canonical ord(h) order
        if (super_hsps.len > 1u) {
            qsort(super_hsps.data, super_hsps.len, sizeof(P2HspRec), p2_cmp_hsp_ord);
        }
        if (out_hsps_opt != NULL) {
            for (uint32_t k = 0u; k < super_hsps.len; k++) {
                P2HspRec h = super_hsps.data[k];
                uint64_t glob_ord = ((uint64_t)h.hsp_pos2 << 32) | (uint64_t)k;
                p2_hspvec_push(out_hsps_opt, glob_ord, h.hsp_pos1, h.hsp_pos2, h.hsp_len, h.sim);
            }
        } else if (super_hsps.len > 0u) {
            if (hp->anchors != NULL && *(hp->anchors) != NULL) {
                (*(hp->anchors))->haveScores = true;
            }
            for (uint32_t k = 0u; k < super_hsps.len; k++) {
                P2HspRec h = super_hsps.data[k];
                (*hp->reporter)(hp->reporterInfo, h.hsp_pos1, h.hsp_pos2, h.hsp_len, h.sim);
            }
        }

        for (uint32_t hd = 0u; hd < CLI_DIAG_HASH_SIZE; hd++) {
            if (cur_drop_ub[hd] > prev_drop_ub[hd]) prev_drop_ub[hd] = cur_drop_ub[hd];
        }
        qs_beg = qs_end;
    }

    (void)t_tile_bp;
    free(super_hsps.data);
    free(replay_vec.data);
    free(ag_next32);
    free(ag_head32);
    free(q_ry_cur);
    free(q_ry_off);
    free(q_pk32);
    free(q_pack);
    free(cur_drop_ub);
    free(prev_drop_ub);
    free(grid);
}

// ============================================================================
// L3 Shadow Mode Comparator (v6 Baseline vs P2 2D-Tiled Sparse Replay)
// ============================================================================
typedef struct {
    P2HspVec     *vec;
    hitprocinfo  *inner_hp;
    int           forward_to_inner;
} P2ShadowSink;

static u32 p2_shadow_reporter_cb(void *info, unspos pos1, unspos pos2, unspos len, score sim) {
    P2ShadowSink *s = (P2ShadowSink *)info;
    p2_hspvec_push(s->vec, (uint64_t)s->vec->len, (uint32_t)pos1, (uint32_t)pos2, (uint32_t)len, sim);
    if (s->forward_to_inner && s->inner_hp != NULL && s->inner_hp->reporter != NULL) {
        return (*s->inner_hp->reporter)(s->inner_hp->reporterInfo, pos1, pos2, len, sim);
    }
    return len;
}

static void p2_verify_shadow_hsps(
    const char *label,
    uint32_t t_len, uint32_t q_len, int self_mode,
    const P2HspVec *ref_v6, const P2HspVec *p2_vec
) {
    if (ref_v6->len != p2_vec->len) {
        fprintf(stderr,
                "[FATAL::P2_L3_SHADOW] %s HSP count mismatch: v6=%u vs P2=%u (t_len=%u q_len=%u self_mode=%d)\n",
                label, ref_v6->len, p2_vec->len, t_len, q_len, self_mode);
        uint32_t nmin = (ref_v6->len < p2_vec->len) ? ref_v6->len : p2_vec->len;
        for (uint32_t i = 0u; i < nmin && i < 16u; i++) {
            if (ref_v6->data[i].hsp_pos1 != p2_vec->data[i].hsp_pos1 ||
                ref_v6->data[i].hsp_pos2 != p2_vec->data[i].hsp_pos2 ||
                ref_v6->data[i].hsp_len  != p2_vec->data[i].hsp_len ||
                ref_v6->data[i].sim      != p2_vec->data[i].sim) {
                fprintf(stderr, "  First diff at idx %u: v6=(%u,%u,%u,%d) vs P2=(%u,%u,%u,%d)\n",
                        i,
                        ref_v6->data[i].hsp_pos1, ref_v6->data[i].hsp_pos2, ref_v6->data[i].hsp_len, (int)ref_v6->data[i].sim,
                        p2_vec->data[i].hsp_pos1, p2_vec->data[i].hsp_pos2, p2_vec->data[i].hsp_len, (int)p2_vec->data[i].sim);
                break;
            }
        }
        abort();
    }
    for (uint32_t i = 0u; i < ref_v6->len; i++) {
        const P2HspRec a = ref_v6->data[i];
        const P2HspRec b = p2_vec->data[i];
        if (a.hsp_pos1 != b.hsp_pos1 || a.hsp_pos2 != b.hsp_pos2 ||
            a.hsp_len != b.hsp_len || a.sim != b.sim) {
            fprintf(stderr,
                    "[FATAL::P2_L3_SHADOW] %s HSP diff at idx %u/%u: v6=(%u,%u,%u,%d) vs P2=(%u,%u,%u,%d) (t_len=%u q_len=%u self=%d)\n",
                    label, i, ref_v6->len,
                    a.hsp_pos1, a.hsp_pos2, a.hsp_len, (int)a.sim,
                    b.hsp_pos1, b.hsp_pos2, b.hsp_len, (int)b.sim,
                    t_len, q_len, self_mode);
            abort();
        }
    }
}

#endif // P2_TILED_SEARCH_H
