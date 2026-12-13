#ifndef P2_CUDA_HYBRID_H
#define P2_CUDA_HYBRID_H

#ifdef RC_ENABLE_CUDA

#include "rc_cuda_lastz.h"

_Static_assert(sizeof(P2ReplayRec) == sizeof(RcCudaReplayRec), "P2ReplayRec / RcCudaReplayRec size mismatch");
_Static_assert(__builtin_offsetof(P2ReplayRec, key) == __builtin_offsetof(RcCudaReplayRec, key), "key offset");
_Static_assert(__builtin_offsetof(P2ReplayRec, pos1) == __builtin_offsetof(RcCudaReplayRec, pos1), "pos1 offset");
_Static_assert(__builtin_offsetof(P2ReplayRec, right_scanned) == __builtin_offsetof(RcCudaReplayRec, right_scanned), "rscan offset");
_Static_assert(__builtin_offsetof(P2ReplayRec, is_cand) == __builtin_offsetof(RcCudaReplayRec, is_cand), "is_cand offset");

typedef struct {
    P2ReplayRec     *recs;
    uint32_t         len;
    uint32_t         cap;
    int              owner; /* >=0: GPU slot, -1: CPU team */
    _Atomic int      state; /* 0 = pending, 1 = ready for Pass-2 replay */
} P2HybridStripSlot;

#define P2_HYB_MAX_PARTS 64u

typedef struct {
    /* Persistent CPU co-compute scratch buffers across strips & queries */
    int              alloc_nth;
    uint64_t        *w_qpack   [CLI_MAX_THREADS];
    uint32_t        *w_qpk32   [CLI_MAX_THREADS];
    uint32_t         w_qcap    [CLI_MAX_THREADS];
    uint32_t        *w_ry_off  [CLI_MAX_THREADS];
    uint32_t        *w_ry_cur  [CLI_MAX_THREADS];
    MtHitVec        *w_outbox  [CLI_MAX_THREADS]; /* [P2_HYB_MAX_PARTS] */
    uint64_t        *w_grid    [CLI_MAX_THREADS];
    uint32_t         w_gcap    [CLI_MAX_THREADS];
    uint32_t        *w_max_bin [CLI_MAX_THREADS];
    uint32_t         w_mbcap   [CLI_MAX_THREADS];
    CliPackedHit    *w_tg_hits [CLI_MAX_THREADS];
    uint32_t         w_tg_cap  [CLI_MAX_THREADS];
    P2ReplayVec      w_rep     [CLI_MAX_THREADS];
    P2ReplayRec     *sort_tmp;
    uint32_t         sort_cap;

    /* Persistent Pass-2 replay HSP buffers */
    P2HspVec         rep_hsps  [32];
    P2HspRec        *rep_merge;
    uint32_t         rep_merge_cap;

    int32_t         *raw_sub_flat;
    RcCudaPartitionRec *part_buf;
    uint32_t         part_cap;
} P2HybridPersistent;

static P2HybridPersistent g_p2_hyb = { 0 };

static uint64_t p2_cuda_fnv1a64(const void *data, size_t len, uint64_t seed) {
    const uint8_t *p = (const uint8_t *)data;
    uint64_t h = seed ^ 14695981039346656037ULL;
    for (size_t i = 0; i < len; i++) {
        h ^= (uint64_t)p[i];
        h *= 1099511628211ULL;
    }
    return h;
}

static void p2_cuda_compute_target_keys(
    const FastCliEngine *ctx,
    const u8 *t_v, uint32_t t_len,
    uint64_t *out_lo, uint64_t *out_hi
) {
    uint64_t h1 = (uint64_t)t_len ^ ((uint64_t)ctx->n_t_seeds << 20) ^ ((uint64_t)ctx->csr_groups << 40);
    h1 ^= ((uint64_t)ctx->seed_len << 8) ^ ((uint64_t)ctx->step << 16) ^ ((uint64_t)ctx->with_trans << 24);
    h1 = p2_cuda_fnv1a64(&ctx->mask_ry, sizeof(ctx->mask_ry), h1);
    h1 = p2_cuda_fnv1a64(&ctx->mask_ag, sizeof(ctx->mask_ag), h1);

    /* Sample prefix, middle, suffix of t_v + full msub64 & mcls_q[0] (catches NUL partition upgrades!) */
    size_t smp = (t_len < 4096u) ? (size_t)t_len : 4096u;
    uint64_t h2 = p2_cuda_fnv1a64(t_v, smp, (uint64_t)(uintptr_t)ctx->pos_arr);
    if (t_len > 8192u) {
        h2 = p2_cuda_fnv1a64(t_v + (t_len >> 1), 4096u, h2);
        h2 = p2_cuda_fnv1a64(t_v + t_len - 4096u, 4096u, h2);
    }
    h2 = p2_cuda_fnv1a64(ctx->msub64, sizeof(ctx->msub64), h2);
    h2 ^= ((uint64_t)ctx->mcls_q[0] << 56) | ((uint64_t)(uint32_t)ctx->t_has_sent << 48);

    *out_lo = h1;
    *out_hi = h2;
}

static void p2_hyb_ensure_cpu_scratch(const FastCliEngine *ctx, int n_cpu) {
    if (n_cpu <= 0) return;
    if (!g_p2_hyb.raw_sub_flat) {
        g_p2_hyb.raw_sub_flat = (int32_t *)cli_alloc64(256u * 256u * sizeof(int32_t));
    }
    for (int t = 0; t < n_cpu; t++) {
        if (!g_p2_hyb.w_ry_off[t]) {
            g_p2_hyb.w_ry_off[t] = (uint32_t *)cli_alloc64((ctx->ry_buckets + 16u) * sizeof(uint32_t));
            g_p2_hyb.w_ry_cur[t] = (uint32_t *)cli_alloc64((ctx->ry_buckets + 16u) * sizeof(uint32_t));
        }
        if (!g_p2_hyb.w_outbox[t]) {
            g_p2_hyb.w_outbox[t] = (MtHitVec *)cli_alloc64(P2_HYB_MAX_PARTS * sizeof(MtHitVec));
            memset(g_p2_hyb.w_outbox[t], 0, P2_HYB_MAX_PARTS * sizeof(MtHitVec));
        }
    }
    if (n_cpu > g_p2_hyb.alloc_nth) g_p2_hyb.alloc_nth = n_cpu;
}

static inline uint32_t p2_cuda_cfg_strip_bp(void) {
    static uint32_t cached = 0u;
    if (__builtin_expect(cached == 0u, 0)) {
        uint32_t v = 262144u; /* 256 Kbp default */
        const char *e = getenv("RC_CUDA_STRIP_BP");
        if (e && e[0]) {
            long lv = atol(e);
            if (lv >= 1024L && lv <= 1048576L) {
                uint32_t p = 1024u;
                while ((p << 1) <= (uint32_t)lv) p <<= 1;
                v = p;
            }
        }
        cached = v;
    }
    return cached;
}

static inline uint32_t p2_cuda_cfg_min_qlen(void) {
    static uint32_t cached = 0xFFFFFFFFu;
    if (__builtin_expect(cached == 0xFFFFFFFFu, 0)) {
        uint32_t v = 65536u;
        const char *e = getenv("RC_CUDA_MIN_QLEN");
        if (e && e[0]) {
            long lv = atol(e);
            if (lv >= 1L && lv <= (1L << 28)) v = (uint32_t)lv;
        }
        cached = v;
    }
    return cached;
}

static inline int p2_cuda_cfg_hybrid_cpu(void) {
    static int cached = -2;
    if (__builtin_expect(cached == -2, 0)) {
        const char *e = getenv("RABBITLASTZ_HYBRID_CPU");
        if (!e || !e[0] || e[0] == 'a' || e[0] == 'A') cached = -1; /* auto */
        else if (e[0] == '0') cached = 0;
        else cached = 1;
    }
    return cached;
}

static inline int p2_cuda_cfg_verify_strip(void) {
    static int cached = -1;
    if (__builtin_expect(cached < 0, 0)) {
        const char *e = getenv("RC_CUDA_VERIFY_STRIP");
        cached = (e && e[0] == '1') ? 1 : 0;
    }
    return cached;
}

static inline int p2_cuda_cfg_profile(void) {
    static int cached = -1;
    if (__builtin_expect(cached < 0, 0)) {
        const char *e = getenv("RABBITLASTZ_GPU_PROFILE");
        if (!e) e = getenv("RABBITLASTZ_PROFILE");
        cached = (e && e[0] == '1') ? 1 : 0;
    }
    return cached;
}

typedef struct {
    FastCliEngine       *ctx;
    const u8            *t_v;
    const u8            *t_cls;
    uint32_t             t_len;
    const u8            *q_v;
    const u8            *q_cls;
    uint32_t             q_len;
    hitprocinfo         *hp;
    int                  self_mode;
    uint64_t             opp_sum;
    const seqpartition  *q_sp;
    P2HspVec            *out_hsps_opt;
    uint32_t             ep;

    uint32_t             strip_bp;
    uint32_t             w_shift;
    uint32_t             n_strips;
    uint32_t             tg_shift;
    uint32_t             n_tg;

    int                  use_gpus;
    int                  n_rep_th;
    int                  n_cpu_p1;

    P2HybridStripSlot   *strips;
    _Atomic uint64_t     deq_state      __attribute__((aligned(64))); /* (tail << 32) | head */
    _Atomic uint64_t     gpu_strip_ns   __attribute__((aligned(64)));
    _Atomic uint64_t     cpu_strip_ns   __attribute__((aligned(64)));
    _Atomic uint32_t     gpu_strips_cnt [8];
    _Atomic uint32_t     cpu_strips_cnt;
    _Atomic uint64_t     gpu_raw_hits   [8];
    _Atomic uint64_t     cpu_raw_hits;

    /* CPU co-compute team shared coordination */
    CliSpinBarrier       cpu_bar        __attribute__((aligned(64)));
    _Atomic uint32_t     cpu_next_ry    __attribute__((aligned(64)));
    _Atomic uint32_t     cpu_next_part  __attribute__((aligned(64)));
    int32_t              cur_cpu_strip;

    /* Pass-2 replay team barrier */
    CliSpinBarrier       rep_bar        __attribute__((aligned(64)));
} P2CudaHybridJob;

static void p2_cpu_eval_strip_st_fallback(
    const P2CudaHybridJob *job,
    uint32_t qs_beg, uint32_t qs_end,
    P2ReplayRec **out_recs, uint32_t *out_len, uint32_t *io_cap
) {
    const FastCliEngine *ctx = job->ctx;
    const uint32_t seed_len  = ctx->seed_len;
    const uint32_t ag_bits   = ctx->ag_bits;
    const uint32_t with_trans = ctx->with_trans;
    const uint32_t p2_base   = qs_beg + 1u;
    const uint32_t w_shift   = job->w_shift;
    const uint32_t w_size    = 1u << w_shift;
    const uint32_t n_bins    = ((qs_end - p2_base) >> w_shift) + 1u;
    const uint32_t gwords    = (n_bins + 31u) >> 5;

    uint64_t *grid    = (uint64_t *)calloc((size_t)CLI_DIAG_HASH_SIZE * gwords, sizeof(uint64_t));
    uint32_t *max_bin = (uint32_t *)calloc(CLI_DIAG_HASH_SIZE, sizeof(uint32_t));
    uint64_t *qpack   = (uint64_t *)cli_alloc64((size_t)((qs_end - qs_beg) + 64u) * sizeof(uint64_t));
    uint32_t *ry_cnt  = (uint32_t *)cli_alloc64((size_t)(ctx->ry_buckets + 16u) * sizeof(uint32_t));

    uint32_t n_q = cli_extract_seeds_range(ctx, job->q_v, qs_beg, qs_end, p2_base, 1u, qpack, ry_cnt);
    MtHitVec raw = { NULL, 0u, 0u };

    const uint64_t * restrict bm   = ctx->csr_bm;
    const uint32_t * restrict rnk  = ctx->csr_rank;
    const uint32_t * restrict coff = ctx->csr_off;
    const uint32_t * restrict parr = ctx->pos_arr;
    const uint16_t * restrict r2b  = ctx->rank_to_ag_bit;
    uint32_t part_ix = 0u;

    for (uint32_t qi = 0u; qi < n_q; qi++) {
        uint64_t pk   = qpack[qi];
        uint32_t ry   = (uint32_t)((pk >> 15) & 0x7FFFu);
        uint32_t qag  = (uint32_t)(pk & 0x7FFFu);
        uint32_t rel  = (uint32_t)(pk >> 30);
        uint32_t pos2 = p2_base + rel;
        uint32_t lim1 = (job->self_mode != 0)
                            ? cli_self_lim1(pos2, job->self_mode, job->opp_sum, seed_len, job->q_sp, &part_ix)
                            : UINT32_MAX;
        uint32_t n_pr = (with_trans == 1u) ? (1u + ag_bits) : 1u;
        for (uint32_t pr = 0u; pr < n_pr; pr++) {
            uint32_t k24 = (ry << ag_bits) | ((pr == 0u) ? qag : (qag ^ (uint32_t)r2b[pr - 1u]));
            if (!((bm[k24 >> 6] >> (k24 & 63u)) & 1ULL)) continue;
            uint32_t g  = cli_csr_gid(bm, rnk, k24);
            uint32_t tb = coff[g], te = coff[g + 1u];
            if (job->self_mode != 0) tb = p2_csr_first_lt(parr, tb, te, lim1);
            uint32_t key = (rel << 4) | pr;
            for (uint32_t x = tb; x < te; x++) {
                uint32_t pos1 = parr[x];
                uint32_t hd   = ((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK;
                uint32_t bin  = rel >> w_shift;
                p2_grid_mark(grid, gwords, hd, bin);
                if (bin > max_bin[hd]) max_bin[hd] = bin;
                mt_hitvec_push(&raw, key, pos1);
            }
        }
    }

    P2ReplayVec rep = { *out_recs, 0u, *io_cap };
    for (uint32_t h = 0u; h < raw.len; h++) {
        uint32_t pos1 = raw.data[h].pos1;
        uint32_t key  = raw.data[h].key;
        uint32_t rel  = key >> 4;
        uint32_t pos2 = p2_base + rel;
        uint32_t b    = rel >> w_shift;
        uint32_t hd   = ((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK;
        uint32_t rscan = 0u;
        score rscore_tmp = 0;
        int is_cand = 0;
        p2_eval_unclipped_hit_st(ctx, job->t_v, job->t_cls, job->t_len,
                                 job->q_v, job->q_cls, job->q_len,
                                 pos1, pos2, job->hp, &rscan, &rscore_tmp, &is_cand);
        if (is_cand || (rscan + seed_len > w_size) || (b == 0u) || (b + 1u >= n_bins) ||
            (b == max_bin[hd]) || p2_grid_has_neighbor(grid, gwords, hd, b, n_bins)) {
            P2ReplayRec r;
            memset(&r, 0, sizeof(r));
            r.key           = key;
            r.pos1          = pos1;
            r.right_scanned = rscan;
            r.is_cand       = (uint8_t)is_cand;
            p2_replayvec_push(&rep, r);
        }
    }

    if (rep.len > 1u) {
        P2ReplayRec *tmp = (P2ReplayRec *)cli_alloc64((size_t)rep.len * sizeof(P2ReplayRec));
        uint32_t max_key = ((qs_end - p2_base) << 4) | 15u;
        P2ReplayRec *sorted = p2_sort_replay_ord(rep.data, tmp, rep.len, max_key);
        if (sorted != rep.data) memcpy(rep.data, sorted, (size_t)rep.len * sizeof(P2ReplayRec));
        free(tmp);
    }

    *out_recs = rep.data;
    *out_len  = rep.len;
    *io_cap   = rep.cap;

    free(raw.data);
    free(ry_cnt);
    free(qpack);
    free(max_bin);
    free(grid);
}

static void p2_cpu_team_eval_strip(
    P2CudaHybridJob *job,
    int c_tid,
    int n_cpu,
    uint32_t strip_m
) {
    const FastCliEngine *ctx = job->ctx;
    const uint32_t seed_len   = ctx->seed_len;
    const uint32_t ry_buckets = ctx->ry_buckets;
    const uint32_t ag_bits    = ctx->ag_bits;
    const uint32_t ag_mask    = (1u << ag_bits) - 1u;
    const uint32_t with_trans = ctx->with_trans;
    const uint32_t qs_beg     = (seed_len - 1u) + strip_m * job->strip_bp;
    const uint32_t qs_end     = (qs_beg + job->strip_bp < job->q_len) ? (qs_beg + job->strip_bp) : job->q_len;
    const uint32_t span       = qs_end - qs_beg;
    const uint32_t p2_base    = qs_beg + 1u;
    const uint32_t w_shift    = job->w_shift;
    const uint32_t w_size     = 1u << w_shift;
    const uint32_t n_bins     = ((qs_end - p2_base) >> w_shift) + 1u;
    const uint32_t grid_words = (n_bins + 31u) >> 5;

    uint32_t n_parts = (uint32_t)(n_cpu * 2);
    if (n_parts < 8u) n_parts = 8u;
    if (n_parts > P2_HYB_MAX_PARTS) n_parts = P2_HYB_MAX_PARTS;

    if (c_tid == 0) {
        atomic_store_explicit(&job->cpu_next_ry,   0u, memory_order_relaxed);
        atomic_store_explicit(&job->cpu_next_part, 0u, memory_order_relaxed);
    }

    MtHitVec *my_out = g_p2_hyb.w_outbox[c_tid];
    for (uint32_t p = 0u; p < n_parts; p++) my_out[p].len = 0u;
    g_p2_hyb.w_rep[c_tid].len = 0u;

    /* Step 1: Parallel query seed extraction across n_cpu threads */
    uint32_t c_beg = qs_beg + (uint32_t)(((uint64_t)(uint32_t)c_tid * span) / (uint64_t)(uint32_t)n_cpu);
    uint32_t c_end = qs_beg + (uint32_t)(((uint64_t)(uint32_t)(c_tid + 1) * span) / (uint64_t)(uint32_t)n_cpu);
    if (c_beg < c_end) {
        uint32_t need_q = (c_end - c_beg) + 64u;
        if (need_q > g_p2_hyb.w_qcap[c_tid]) {
            uint32_t nc = g_p2_hyb.w_qcap[c_tid] ? g_p2_hyb.w_qcap[c_tid] * 2u : 16384u;
            while (nc < need_q) nc *= 2u;
            free(g_p2_hyb.w_qpack[c_tid]);
            free(g_p2_hyb.w_qpk32[c_tid]);
            g_p2_hyb.w_qpack[c_tid] = (uint64_t *)cli_alloc64((size_t)nc * sizeof(uint64_t));
            g_p2_hyb.w_qpk32[c_tid] = (uint32_t *)cli_alloc64((size_t)nc * sizeof(uint32_t));
            g_p2_hyb.w_qcap [c_tid] = nc;
        }
        uint32_t n_q = cli_extract_seeds_range(ctx, job->q_v, c_beg, c_end, p2_base, 1u,
                                               g_p2_hyb.w_qpack[c_tid], g_p2_hyb.w_ry_cur[c_tid]);
        if (n_q > 0u) {
            cli_scatter_pk32(g_p2_hyb.w_qpack[c_tid], n_q, ry_buckets, ag_bits,
                             g_p2_hyb.w_ry_off[c_tid], g_p2_hyb.w_ry_cur[c_tid], g_p2_hyb.w_qpk32[c_tid]);
        } else {
            memset(g_p2_hyb.w_ry_off[c_tid], 0, (size_t)(ry_buckets + 1u) * sizeof(uint32_t));
        }
    } else {
        memset(g_p2_hyb.w_ry_off[c_tid], 0, (size_t)(ry_buckets + 1u) * sizeof(uint32_t));
    }

    cli_spin_barrier_wait(&job->cpu_bar);

    /* Step 2: Dynamic 16-RY-bucket CSR seed join */
    const uint64_t * restrict bm   = ctx->csr_bm;
    const uint32_t * restrict rnk  = ctx->csr_rank;
    const uint32_t * restrict coff = ctx->csr_off;
    const uint32_t * restrict parr = ctx->pos_arr;
    const uint16_t * restrict r2b  = ctx->rank_to_ag_bit;
    const uint32_t csr_words       = ctx->csr_words;
    const uint32_t csr_groups      = ctx->csr_groups;
    const int use_flat_ag          = (ag_bits >= 6u && ag_bits <= 12u);
    uint32_t ag_off[4097] __attribute__((aligned(64)));
    uint64_t my_raw_hits           = 0ULL;

    for (;;) {
        uint32_t ry0 = atomic_fetch_add_explicit(&job->cpu_next_ry, 16u, memory_order_relaxed);
        if (ry0 >= ry_buckets) break;
        uint32_t ry1 = (ry0 + 16u < ry_buckets) ? (ry0 + 16u) : ry_buckets;

        for (uint32_t ry = ry0; ry < ry1; ry++) {
            uint32_t ry_sh = ry << ag_bits;
            uint32_t w0    = ry_sh >> 6;
            if (ag_bits >= 6u) {
                uint32_t w1 = (ry + 1u) << (ag_bits - 6u);
                uint32_t g1 = (w1 < csr_words) ? rnk[w1] : csr_groups;
                if (rnk[w0] == g1) continue;
            }
            int any_q = 0;
            for (int c = 0; c < n_cpu; c++) {
                if (g_p2_hyb.w_ry_off[c][ry] != g_p2_hyb.w_ry_off[c][ry + 1u]) { any_q = 1; break; }
            }
            if (!any_q) continue;

            if (use_flat_ag) {
                const uint32_t nw = 1u << (ag_bits - 6u);
                uint32_t g_cur = rnk[w0];
                for (uint32_t w = 0u; w < nw; w++) {
                    uint64_t word = bm[w0 + w];
                    uint32_t * restrict dst = &ag_off[w << 6];
                    if (word == ~0ULL) {
                        memcpy(dst, &coff[g_cur], 64u * sizeof(uint32_t));
                        g_cur += 64u;
                    } else if (word == 0ULL) {
                        uint32_t cur_p = coff[g_cur];
                        for (uint32_t b = 0u; b < 64u; b++) dst[b] = cur_p;
                    } else {
                        for (uint32_t b = 0u; b < 64u; b++) {
                            dst[b] = coff[g_cur];
                            g_cur += (uint32_t)((word >> b) & 1ULL);
                        }
                    }
                }
                ag_off[1u << ag_bits] = coff[g_cur];
            }

            uint32_t part_ix = 0u;
            for (int c = 0; c < n_cpu; c++) {
                uint32_t qb = g_p2_hyb.w_ry_off[c][ry], qe = g_p2_hyb.w_ry_off[c][ry + 1u];
                if (qb == qe) continue;
                const uint32_t * restrict qpk_arr = g_p2_hyb.w_qpk32[c];
                for (uint32_t qi = qb; qi < qe; qi++) {
                    uint32_t qpk   = qpk_arr[qi];
                    uint32_t qag   = qpk & ag_mask;
                    uint32_t rel   = qpk >> ag_bits;
                    uint32_t p2    = p2_base + rel;
                    uint32_t kbase = rel << 4;
                    uint32_t lim1  = (job->self_mode != 0)
                                         ? cli_self_lim1(p2, job->self_mode, job->opp_sum, seed_len, job->q_sp, &part_ix)
                                         : UINT32_MAX;
                    uint32_t n_pr  = (with_trans == 1u) ? (1u + ag_bits) : 1u;
                    for (uint32_t pr = 0u; pr < n_pr; pr++) {
                        uint32_t sl = (pr == 0u) ? qag : (qag ^ (uint32_t)r2b[pr - 1u]);
                        uint32_t tb = 0u, te = 0u;
                        if (use_flat_ag) {
                            tb = ag_off[sl];
                            te = ag_off[sl + 1u];
                        } else {
                            uint32_t k24 = ry_sh | sl;
                            if (!((bm[k24 >> 6] >> (k24 & 63u)) & 1ULL)) continue;
                            uint32_t g = cli_csr_gid(bm, rnk, k24);
                            tb = coff[g];
                            te = coff[g + 1u];
                        }
                        if (job->self_mode != 0 && tb < te) tb = p2_csr_first_lt(parr, tb, te, lim1);
                        if (tb >= te) continue;
                        my_raw_hits += (uint64_t)(te - tb);
                        uint32_t kr = kbase | pr;
                        for (uint32_t x = tb; x < te; x++) {
                            uint32_t p1 = parr[x];
                            uint32_t hd = ((uint32_t)((int32_t)p1 - (int32_t)p2)) & CLI_DIAG_HASH_MASK;
                            uint32_t ow = p2_hd_to_part(hd, n_parts);
                            mt_hitvec_push(&my_out[ow], kr, p1);
                        }
                    }
                }
            }
        }
    }
    if (my_raw_hits > 0ULL) {
        atomic_fetch_add_explicit(&job->cpu_raw_hits, my_raw_hits, memory_order_relaxed);
    }

    cli_spin_barrier_wait(&job->cpu_bar);

    /* Step 3: Dynamic hDiag-partition unclipped AVX-512 evaluation + exact P2 sparse keeping */
    const uint32_t max_hd_cnt = (((8192u + n_parts - 1u) / n_parts) + 1u) << 3;
    const uint32_t need_gw    = max_hd_cnt * grid_words;
    if (need_gw > g_p2_hyb.w_gcap[c_tid]) {
        free(g_p2_hyb.w_grid[c_tid]);
        g_p2_hyb.w_grid[c_tid] = (uint64_t *)cli_alloc64((size_t)need_gw * sizeof(uint64_t));
        g_p2_hyb.w_gcap[c_tid] = need_gw;
    }
    if (max_hd_cnt > g_p2_hyb.w_mbcap[c_tid]) {
        free(g_p2_hyb.w_max_bin[c_tid]);
        g_p2_hyb.w_max_bin[c_tid] = (uint32_t *)cli_alloc64((size_t)max_hd_cnt * sizeof(uint32_t));
        g_p2_hyb.w_mbcap[c_tid]   = max_hd_cnt;
    }
    uint64_t * restrict my_grid    = g_p2_hyb.w_grid[c_tid];
    uint32_t * restrict my_max_bin = g_p2_hyb.w_max_bin[c_tid];
    P2ReplayVec *my_rep            = &g_p2_hyb.w_rep[c_tid];
    const uint32_t grid_shift = ((grid_words & (grid_words - 1u)) == 0u) ? (uint32_t)__builtin_ctz(grid_words) : 0xFFu;
    const int has_sent = (ctx->t_has_sent | ctx->q_has_sent);

#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
    static const int16_t idx_c02_arr[32] __attribute__((aligned(64))) = {
         0, 0, 0, 0, 0, 0, 0, 0,  7, 7, 7, 7, 7, 7, 7, 7,
         0, 0, 0, 0, 0, 0, 0, 0, 23,23,23,23,23,23,23,23};
    static const int16_t idx_c1_arr[32] __attribute__((aligned(64))) = {
         0, 0, 0, 0, 0, 0, 0, 0,  0, 0, 0, 0, 0, 0, 0, 0,
        15,15,15,15,15,15,15,15, 15,15,15,15,15,15,15,15};
    static const int16_t rev32_idx_arr[32] __attribute__((aligned(64))) = {
        31,30,29,28,27,26,25,24, 23,22,21,20,19,18,17,16,
        15,14,13,12,11,10, 9, 8,  7, 6, 5, 4, 3, 2, 1, 0};
    const __m512i v_sub_lo      = _mm512_load_si512((const void *)(ctx->msub64 +  0));
    const __m512i v_sub_hi      = _mm512_load_si512((const void *)(ctx->msub64 + 32));
    const __m512i v_idx_c02     = _mm512_load_si512((const void *)idx_c02_arr);
    const __m512i v_idx_c1      = _mm512_load_si512((const void *)idx_c1_arr);
    const __m512i v_rev32       = _mm512_load_si512((const void *)rev32_idx_arr);
    const __m512i v_nib_0f      = _mm512_set1_epi8(0x0F);
    const __m512i v_nib_38      = _mm512_set1_epi8(0x38);
    const __m512i v_zero        = _mm512_setzero_si512();
    const __m512i v_xdrop16     = _mm512_set1_epi16((int16_t)job->hp->xDrop);
    const __m512i v_neg_xdrop16 = _mm512_set1_epi16((int16_t)(-job->hp->xDrop));
#if defined(__AVX512VNNI__)
    static const int32_t rev16_32_arr[16] __attribute__((aligned(64))) = {
        15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0};
    const __m512i v_rev16_32 = _mm512_load_si512((const void *)rev16_32_arr);
    const __m512i v_sub8     = _mm512_load_si512((const void *)ctx->msub8);
    const __m512i v_neg128   = _mm512_set1_epi8((char)-128);
    const __m512i v_xdrop32  = _mm512_set1_epi32((int32_t)job->hp->xDrop);
    const __m512i v_w1       = _mm512_set1_epi32(0x01000000);
    const __m512i v_w2       = _mm512_set1_epi32(0x01010000);
    const __m512i v_w3       = _mm512_set1_epi32(0x01010100);
    const __m512i v_w4       = _mm512_set1_epi32(0x01010101);
#endif
#endif

    for (;;) {
        uint32_t part_id = atomic_fetch_add_explicit(&job->cpu_next_part, 1u, memory_order_relaxed);
        if (part_id >= n_parts) break;

        uint32_t n_in = 0u;
        for (int c = 0; c < n_cpu; c++) n_in += g_p2_hyb.w_outbox[c][part_id].len;
        if (n_in == 0u) continue;

        uint32_t hd_beg = p2_part_hd_beg(part_id, n_parts);
        uint32_t hd_end = p2_part_hd_beg(part_id + 1u, n_parts);
        uint32_t hd_cnt = hd_end - hd_beg;

        memset(my_grid,    0, (size_t)hd_cnt * grid_words * sizeof(uint64_t));
        memset(my_max_bin, 0, (size_t)hd_cnt * sizeof(uint32_t));

        if (n_in > g_p2_hyb.w_tg_cap[c_tid]) {
            uint32_t nc = g_p2_hyb.w_tg_cap[c_tid] ? g_p2_hyb.w_tg_cap[c_tid] * 2u : 16384u;
            while (nc < n_in) nc *= 2u;
            free(g_p2_hyb.w_tg_hits[c_tid]);
            g_p2_hyb.w_tg_hits[c_tid] = (CliPackedHit *)cli_alloc64((size_t)nc * sizeof(CliPackedHit));
            g_p2_hyb.w_tg_cap [c_tid] = nc;
        }
        CliPackedHit * restrict tg_hits = g_p2_hyb.w_tg_hits[c_tid];

        uint32_t tg_off[65], tg_cur[64];
        const uint32_t n_tg     = job->n_tg;
        const uint32_t tg_shift = job->tg_shift;
        memset(tg_off, 0, (size_t)(n_tg + 1u) * sizeof(uint32_t));

        for (int c = 0; c < n_cpu; c++) {
            const CliPackedHit * restrict src = g_p2_hyb.w_outbox[c][part_id].data;
            const uint32_t cl                 = g_p2_hyb.w_outbox[c][part_id].len;
            for (uint32_t i = 0u; i < cl; i++) {
                uint32_t pos1 = src[i].pos1;
                uint32_t rel2 = src[i].key >> 4;
                uint32_t pos2 = p2_base + rel2;
                uint32_t lhd  = (((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK) - hd_beg;
                uint32_t bin  = rel2 >> w_shift;
                p2_grid_mark_sh(my_grid, grid_shift, grid_words, lhd, bin);
                if (bin > my_max_bin[lhd]) my_max_bin[lhd] = bin;
                tg_off[pos1 >> tg_shift]++;
            }
        }
        uint32_t gsum = 0u;
        for (uint32_t tg = 0u; tg < n_tg; tg++) {
            uint32_t cnt = tg_off[tg];
            tg_off[tg] = gsum;
            tg_cur[tg] = gsum;
            gsum += cnt;
        }
        tg_off[n_tg] = gsum;

        for (int c = 0; c < n_cpu; c++) {
            const CliPackedHit * restrict src = g_p2_hyb.w_outbox[c][part_id].data;
            const uint32_t cl                 = g_p2_hyb.w_outbox[c][part_id].len;
            for (uint32_t i = 0u; i < cl; i++) {
                CliPackedHit h = src[i];
                tg_hits[tg_cur[h.pos1 >> tg_shift]++] = h;
            }
        }

        for (uint32_t i = 0u; i < n_in; i++) {
            if (i + 12u < n_in) {
                _mm_prefetch((const char *)(job->t_cls + (tg_hits[i + 12u].pos1 >> 1)), _MM_HINT_T0);
            }
            uint32_t pos1  = tg_hits[i].pos1;
            uint32_t key   = tg_hits[i].key;
            uint32_t rel2  = key >> 4;
            uint32_t pos2  = p2_base + rel2;
            uint32_t b     = rel2 >> w_shift;
            uint32_t lhd   = (((uint32_t)((int32_t)pos1 - (int32_t)pos2)) & CLI_DIAG_HASH_MASK) - hd_beg;
            uint32_t rscan = 0u;
            int is_cand    = 0;

#if defined(__AVX512BW__) && defined(__AVX512VBMI__)
            p2_eval_unclipped_avx512(
                ctx, job->t_v, job->t_cls, job->t_len, job->q_v, job->q_cls, job->q_len,
                pos1, pos2, job->hp,
                job->hp->xDrop, job->hp->hspThreshold.s, ctx->max_sub,
                ctx->xdrop8_safe, has_sent, ctx->msub64,
                v_sub_lo, v_sub_hi, v_idx_c02, v_idx_c1, v_rev32,
                v_nib_0f, v_nib_38, v_zero, v_xdrop16, v_neg_xdrop16,
#if defined(__AVX512VNNI__)
                v_rev16_32, v_sub8, v_neg128, v_xdrop32, v_w1, v_w2, v_w3, v_w4,
#endif
                &rscan, &is_cand);
#else
            score rscore_tmp = 0;
            p2_eval_unclipped_hit_st(ctx, job->t_v, job->t_cls, job->t_len,
                                     job->q_v, job->q_cls, job->q_len,
                                     pos1, pos2, job->hp, &rscan, &rscore_tmp, &is_cand);
#endif
            if (is_cand || (rscan + seed_len > w_size) || (b == 0u) || (b + 1u >= n_bins) ||
                (b == my_max_bin[lhd]) ||
                p2_grid_has_neighbor_fast(&my_grid[(size_t)lhd * grid_words], b, n_bins)) {
                P2ReplayRec rec;
                memset(&rec, 0, sizeof(rec));
                rec.key           = key;
                rec.pos1          = pos1;
                rec.right_scanned = rscan;
                rec.is_cand       = (uint8_t)is_cand;
                p2_replayvec_push(my_rep, rec);
            }
        }
    }

    cli_spin_barrier_wait(&job->cpu_bar);

    /* Step 4: Merge & canonical sort on c_tid == 0 */
    if (c_tid == 0) {
        uint32_t tot_rep = 0u;
        for (int c = 0; c < n_cpu; c++) tot_rep += g_p2_hyb.w_rep[c].len;

        P2HybridStripSlot *sl = &job->strips[strip_m];
        sl->len   = tot_rep;
        sl->owner = -1;
        if (tot_rep > 0u) {
            sl->cap  = tot_rep;
            sl->recs = (P2ReplayRec *)malloc((size_t)tot_rep * sizeof(P2ReplayRec));
            if (!sl->recs) { perror("malloc CPU strip recs"); exit(1); }
            uint32_t off = 0u;
            for (int c = 0; c < n_cpu; c++) {
                uint32_t wl = g_p2_hyb.w_rep[c].len;
                if (wl > 0u) {
                    memcpy(sl->recs + off, g_p2_hyb.w_rep[c].data, (size_t)wl * sizeof(P2ReplayRec));
                    off += wl;
                }
            }
            if (tot_rep > 1u) {
                if (tot_rep > g_p2_hyb.sort_cap) {
                    uint32_t nc = g_p2_hyb.sort_cap ? g_p2_hyb.sort_cap * 2u : 65536u;
                    while (nc < tot_rep) nc *= 2u;
                    free(g_p2_hyb.sort_tmp);
                    g_p2_hyb.sort_tmp = (P2ReplayRec *)cli_alloc64((size_t)nc * sizeof(P2ReplayRec));
                    g_p2_hyb.sort_cap = nc;
                }
                uint32_t max_key = ((qs_end - p2_base) << 4) | 15u;
                P2ReplayRec *sorted = p2_sort_replay_ord(sl->recs, g_p2_hyb.sort_tmp, tot_rep, max_key);
                if (sorted != sl->recs) {
                    memcpy(sl->recs, sorted, (size_t)tot_rep * sizeof(P2ReplayRec));
                }
            }
        } else {
            sl->recs = NULL;
            sl->cap  = 0u;
        }
        if (__builtin_expect(p2_cuda_cfg_verify_strip(), 0)) {
            P2ReplayRec *ref_recs = NULL;
            uint32_t ref_len = 0u, ref_cap = 0u;
            p2_cpu_eval_strip_st_fallback(job, qs_beg, qs_end, &ref_recs, &ref_len, &ref_cap);
            if (ref_len != sl->len ||
                (ref_len > 0u && memcmp(ref_recs, sl->recs, (size_t)ref_len * sizeof(P2ReplayRec)) != 0)) {
                fprintf(stderr, "[FATAL::RC_CUDA_VERIFY_STRIP] CPU-team strip %u mismatch: cpu_team=%u st=%u\n",
                        strip_m, sl->len, ref_len);
                abort();
            }
            free(ref_recs);
        }
        atomic_fetch_add_explicit(&job->cpu_strips_cnt, 1u, memory_order_relaxed);
        atomic_store_explicit(&sl->state, 1, memory_order_release);
    }

    cli_spin_barrier_wait(&job->cpu_bar);
}

static void p2_replay_strip_shard(
    const P2CudaHybridJob *job,
    uint32_t strip_m,
    int r_tid,
    int n_rep_th,
    P2HspVec *out_hsps
) {
    FastCliEngine *ctx       = job->ctx;
    const P2HybridStripSlot *sl = &job->strips[strip_m];
    const uint32_t n_rec     = sl->len;
    if (n_rec == 0u) return;

    const uint32_t seed_len  = ctx->seed_len;
    const uint32_t qs_beg    = (seed_len - 1u) + strip_m * job->strip_bp;
    const uint32_t p2_base   = qs_beg + 1u;
    const uint32_t w_size    = 1u << job->w_shift;
    const uint32_t ep        = job->ep;
    const score xDrop        = job->hp->xDrop;
    const scorerow *raw_sub  = job->hp->scoring->sub;
    const u8 *t_v            = job->t_v;
    const u8 *t_cls          = job->t_cls;
    const uint32_t t_len     = job->t_len;
    const u8 *q_v            = job->q_v;
    const u8 *q_cls          = job->q_cls;
    const uint32_t q_len     = job->q_len;
    const int use_cls        = (t_cls != NULL && q_cls != NULL && ctx->xdrop16_safe);
    const int has_sent       = (ctx->t_has_sent | ctx->q_has_sent);
    const uint32_t shard_msk = (uint32_t)(n_rep_th - 1);
    const P2ReplayRec *recs  = sl->recs;

    for (uint32_t i = 0u; i < n_rec; i++) {
        const P2ReplayRec rec = recs[i];
        uint32_t pos1 = rec.pos1;
        uint32_t pos2 = p2_base + (rec.key >> 4);
        int32_t  diag = (int32_t)pos1 - (int32_t)pos2;
        uint32_t hd   = ((uint32_t)diag) & CLI_DIAG_HASH_MASK;

        /* Partition by 64-byte cache line (8 x uint64_t) -> ZERO false sharing on ctx->diag_tab! */
        if (((hd >> 3) & shard_msk) != (uint32_t)r_tid) continue;

        uint64_t entry = ctx->diag_tab[hd];
        uint32_t oldDiagEnd = ((uint32_t)(entry >> 32) == ep) ? (uint32_t)entry : 0u;
        if (oldDiagEnd > pos2 - seed_len) continue;

        uint32_t extent = pos2 + rec.right_scanned;
        uint32_t newDiagEnd = (extent > oldDiagEnd) ? extent : oldDiagEnd;
        ctx->diag_tab[hd] = ((uint64_t)ep << 32) | (uint64_t)newDiagEnd;

        if (!rec.is_cand) continue;

        uint32_t cur_old = oldDiagEnd;
        int64_t  sl64    = (int64_t)cur_old + (int64_t)diag;
        uint32_t stop_l_cur    = (sl64 > 0) ? (uint32_t)sl64 : 0u;
        uint32_t unclip_stop_l = (diag > 0) ? (uint32_t)diag : 0u;
        if (stop_l_cur < unclip_stop_l) stop_l_cur = unclip_stop_l;

        uint32_t max_l_cur = pos1 - stop_l_cur;
        score lrun = 0, lbest = 0;
        uint32_t lsc = 0u;
        if (use_cls) {
            const int16_t *msub64 = ctx->msub64;
            while (lsc < max_l_cur && lrun >= lbest - xDrop) {
                int16_t sv16 = msub64[cli_tcls4_scalar(t_cls, pos1 - 1u - lsc) | q_cls[pos2 - 1u - lsc]];
                score sv = (has_sent && sv16 > 16384) ? raw_sub[t_v[pos1 - 1u - lsc]][q_v[pos2 - 1u - lsc]] : (score)sv16;
                lrun += sv;
                lsc++;
                if (lrun > lbest) lbest = lrun;
            }
        } else {
            while (lsc < max_l_cur && lrun >= lbest - xDrop) {
                lrun += raw_sub[t_v[pos1 - 1u - lsc]][q_v[pos2 - 1u - lsc]];
                lsc++;
                if (lrun > lbest) lbest = lrun;
            }
        }

        uint32_t l_reach = pos2 - lsc;
        if (l_reach > cur_old && pos2 > p2_base + w_size) {
            uint32_t r_beg = (l_reach > w_size + 1u) ? (l_reach - w_size - 1u) : qs_beg;
            if (r_beg < qs_beg) r_beg = qs_beg;
            uint32_t r_end = pos2 - 1u;
            if (r_beg < r_end) {
                p2_reprobe_range_for_hdiag(
                    ctx, NULL, t_v, t_cls, t_len, q_v, q_cls, q_len, job->hp,
                    job->self_mode, job->opp_sum, job->q_sp,
                    r_beg, r_end, pos2, hd, &cur_old);
                if (cur_old > newDiagEnd) {
                    ctx->diag_tab[hd] = ((uint64_t)ep << 32) | (uint64_t)cur_old;
                }
            }
        }

        int64_t  final_sl64 = (int64_t)cur_old + (int64_t)diag;
        uint32_t stop_l_pos = (final_sl64 > 0) ? (uint32_t)final_sl64 : 0u;
        int64_t  final_rl64 = (int64_t)q_len + (int64_t)diag;
        uint32_t stop_r_pos = ((int64_t)t_len <= final_rl64) ? t_len : (uint32_t)final_rl64;

        uint32_t hp1, hp2, hln;
        score hsim;
        if (cli_eval_hsp_candidate(t_v, q_v, pos1, pos2, diag, stop_l_pos, stop_r_pos,
                                   job->hp, &hp1, &hp2, &hln, &hsim)) {
            uint64_t ord = ((uint64_t)rec.key << 32) | (uint64_t)(0xFFFFFFFFu - pos1);
            p2_hspvec_push(out_hsps, ord, hp1, hp2, hln, hsim);
        }
    }
}

static void p2_commit_strip_hsps(const P2CudaHybridJob *job, int n_rep_th) {
    uint32_t tot_hsps = 0u;
    for (int r = 0; r < n_rep_th; r++) tot_hsps += g_p2_hyb.rep_hsps[r].len;
    if (tot_hsps == 0u) return;

    if (tot_hsps > g_p2_hyb.rep_merge_cap) {
        uint32_t nc = g_p2_hyb.rep_merge_cap ? g_p2_hyb.rep_merge_cap * 2u : 1024u;
        while (nc < tot_hsps) nc *= 2u;
        g_p2_hyb.rep_merge = (P2HspRec *)realloc(g_p2_hyb.rep_merge, (size_t)nc * sizeof(P2HspRec));
        if (!g_p2_hyb.rep_merge) { perror("realloc rep_merge"); exit(1); }
        g_p2_hyb.rep_merge_cap = nc;
    }
    uint32_t off = 0u;
    for (int r = 0; r < n_rep_th; r++) {
        uint32_t wl = g_p2_hyb.rep_hsps[r].len;
        if (wl > 0u) {
            memcpy(g_p2_hyb.rep_merge + off, g_p2_hyb.rep_hsps[r].data, (size_t)wl * sizeof(P2HspRec));
            off += wl;
        }
    }
    if (tot_hsps > 1u) {
        p2_sort_hsp_ord(g_p2_hyb.rep_merge, tot_hsps);
    }
    if (job->out_hsps_opt != NULL) {
        for (uint32_t k = 0u; k < tot_hsps; k++) {
            P2HspRec h = g_p2_hyb.rep_merge[k];
            uint64_t glob_ord = ((uint64_t)h.hsp_pos2 << 32) | (uint64_t)k;
            p2_hspvec_push(job->out_hsps_opt, glob_ord, h.hsp_pos1, h.hsp_pos2, h.hsp_len, h.sim);
        }
    } else {
        hitprocinfo *hp = job->hp;
        if (hp->anchors != NULL && *(hp->anchors) != NULL) {
            (*(hp->anchors))->haveScores = true;
        }
        for (uint32_t k = 0u; k < tot_hsps; k++) {
            P2HspRec h = g_p2_hyb.rep_merge[k];
            (*hp->reporter)(hp->reporterInfo, h.hsp_pos1, h.hsp_pos2, h.hsp_len, h.sim);
        }
    }
}

static void p2_cuda_hybrid_worker(int tid, int nth, void *varg) {
    (void)nth;
    P2CudaHybridJob *job     = (P2CudaHybridJob *)varg;
    const uint32_t seed_len  = job->ctx->seed_len;
    const uint32_t n_strips  = job->n_strips;
    const int use_gpus       = job->use_gpus;
    const int n_rep_th       = job->n_rep_th;
    const int n_cpu_p1       = job->n_cpu_p1;
    const int verify_strip   = p2_cuda_cfg_verify_strip();

    /* Role A: GPU Driver Threads (tid = 0 .. use_gpus - 1) — pop strips from HEAD (0, 1, 2, ...)
     * so Pass-2 Replay (Role B) streams forward immediately with ZERO head-of-line blocking! */
    if (tid < use_gpus) {
        const int gpu_slot = tid;
        for (;;) {
            uint32_t m = UINT32_MAX;
            uint64_t cur = atomic_load_explicit(&job->deq_state, memory_order_relaxed);
            for (;;) {
                uint32_t h = (uint32_t)cur;
                uint32_t t = (uint32_t)(cur >> 32);
                if (h >= t) {
                    m = UINT32_MAX;
                    break;
                }
                uint64_t nxt = ((uint64_t)t << 32) | (uint64_t)(h + 1u);
                if (atomic_compare_exchange_weak_explicit(
                        &job->deq_state, &cur, nxt,
                        memory_order_relaxed, memory_order_relaxed)) {
                    m = h;
                    break;
                }
            }
            if (m >= n_strips) break;

            uint32_t qs_beg = (seed_len - 1u) + m * job->strip_bp;
            uint32_t qs_end = (qs_beg + job->strip_bp < job->q_len) ? (qs_beg + job->strip_bp) : job->q_len;
            P2HybridStripSlot *sl = &job->strips[m];

            double t0 = cli_now_sec();
            uint64_t raw_hits = 0ULL;
            int rc = rc_cuda_eval_strip(
                gpu_slot, qs_beg, qs_end, job->w_shift,
                (RcCudaReplayRec **)&sl->recs, &sl->len, &sl->cap, &raw_hits);
            double dt_ns = (cli_now_sec() - t0) * 1e9;
            if (dt_ns >= 1000.0) {
                atomic_store_explicit(&job->gpu_strip_ns, (uint64_t)dt_ns, memory_order_relaxed);
            }

            if (__builtin_expect(rc != 0, 0)) {
                /* Graceful bit-exact CPU fallback so Pass-2 replay never stalls */
                p2_cpu_eval_strip_st_fallback(job, qs_beg, qs_end, &sl->recs, &sl->len, &sl->cap);
                sl->owner = -1;
            } else {
                if (__builtin_expect(verify_strip, 0)) {
                    P2ReplayRec *ref_recs = NULL;
                    uint32_t ref_len = 0u, ref_cap = 0u;
                    p2_cpu_eval_strip_st_fallback(job, qs_beg, qs_end, &ref_recs, &ref_len, &ref_cap);
                    if (ref_len != sl->len ||
                        (ref_len > 0u && memcmp(ref_recs, sl->recs, (size_t)ref_len * sizeof(P2ReplayRec)) != 0)) {
                        fprintf(stderr, "[FATAL::RC_CUDA_VERIFY_STRIP] Strip %u mismatch: gpu_len=%u cpu_len=%u\n",
                                m, sl->len, ref_len);
                        abort();
                    }
                    free(ref_recs);
                }
                sl->owner = gpu_slot;
                atomic_fetch_add_explicit(&job->gpu_strips_cnt[gpu_slot], 1u, memory_order_relaxed);
                atomic_fetch_add_explicit(&job->gpu_raw_hits[gpu_slot], raw_hits, memory_order_relaxed);
            }
            atomic_store_explicit(&sl->state, 1, memory_order_release);
        }
        return;
    }

    /* Role B: Concurrent Pipelined Pass-2 Replay Team (tid = use_gpus .. use_gpus + n_rep_th - 1) */
    if (tid < use_gpus + n_rep_th) {
        const int r_tid = tid - use_gpus;
        for (uint32_t m = 0u; m < n_strips; m++) {
            while (atomic_load_explicit(&job->strips[m].state, memory_order_acquire) == 0) {
#if defined(__x86_64__) || defined(__i386__)
                _mm_pause();
#endif
            }
            g_p2_hyb.rep_hsps[r_tid].len = 0u;
            p2_replay_strip_shard(job, m, r_tid, n_rep_th, &g_p2_hyb.rep_hsps[r_tid]);

            cli_spin_barrier_wait(&job->rep_bar);
            if (r_tid == 0) {
                p2_commit_strip_hsps(job, n_rep_th);
                free(job->strips[m].recs);
                job->strips[m].recs = NULL;
                job->strips[m].cap  = 0u;
            }
            cli_spin_barrier_wait(&job->rep_bar);
        }
        return;
    }

    /* Role C: Collaborative CPU AVX-512 Pass-1 Co-Compute Team — steal strips from TAIL (N-1, N-2, ...)
     * so CPU co-compute never blocks sequential Pass-2 Replay at the front and stops with adaptive headroom! */
    if (tid < use_gpus + n_rep_th + n_cpu_p1) {
        const int c_tid = tid - (use_gpus + n_rep_th);
        for (;;) {
            if (c_tid == 0) {
                uint64_t g_ns = atomic_load_explicit(&job->gpu_strip_ns, memory_order_relaxed);
                uint64_t c_ns = atomic_load_explicit(&job->cpu_strip_ns, memory_order_relaxed);
                uint32_t init_mult = (job->strip_bp <= 16384u) ? 2u : 12u;
                uint32_t headroom  = init_mult * (uint32_t)use_gpus;
                if (g_ns > 0ULL && c_ns > 0ULL) {
                    uint64_t ratio = (c_ns + g_ns - 1ULL) / g_ns;
                    if (ratio > 128ULL) ratio = 128ULL;
                    headroom = (uint32_t)((ratio + 1ULL) * (uint64_t)use_gpus);
                }
                int32_t claimed = -1;
                uint64_t cur = atomic_load_explicit(&job->deq_state, memory_order_relaxed);
                for (;;) {
                    uint32_t h = (uint32_t)cur;
                    uint32_t t = (uint32_t)(cur >> 32);
                    if (t <= h || (t - h) <= headroom) {
                        claimed = -1;
                        break;
                    }
                    uint64_t nxt = ((uint64_t)(t - 1u) << 32) | (uint64_t)h;
                    if (atomic_compare_exchange_weak_explicit(
                            &job->deq_state, &cur, nxt,
                            memory_order_relaxed, memory_order_relaxed)) {
                        claimed = (int32_t)(t - 1u);
                        break;
                    }
                }
                job->cur_cpu_strip = claimed;
            }
            cli_spin_barrier_wait(&job->cpu_bar);
            int32_t m = job->cur_cpu_strip;
            if (m < 0) break;

            double t0 = (c_tid == 0) ? cli_now_sec() : 0.0;
            p2_cpu_team_eval_strip(job, c_tid, n_cpu_p1, (uint32_t)m);
            if (c_tid == 0) {
                double dt_ns = (cli_now_sec() - t0) * 1e9;
                if (dt_ns >= 1000.0) {
                    atomic_store_explicit(&job->cpu_strip_ns, (uint64_t)dt_ns, memory_order_relaxed);
                }
            }
        }
    }
}

/* Returns 1 if handled by CUDA + CPU hybrid engine, 0 to fall back to CPU engine */
static int p2_try_cuda_hybrid_search(
    FastCliEngine *ctx,
    const u8 *t_v, const u8 *t_cls, uint32_t t_len,
    const u8 *q_v, const u8 *q_cls, uint32_t q_len,
    hitprocinfo *hp,
    int nth,
    int self_mode, uint64_t opp_sum, const seqpartition *q_sp,
    P2HspVec *out_hsps_opt
) {
    if (!ctx->use_csr || !ctx->csr_bm || !t_cls || !q_cls || !ctx->xdrop16_safe) return 0;
    if (t_len < ctx->seed_len || q_len < ctx->seed_len) return 0;
    uint32_t span_tot = q_len - (ctx->seed_len - 1u);
    if (span_tot < p2_cuda_cfg_min_qlen()) return 0;

    int avail_gpus = rc_cuda_get_num_gpus();
    if (avail_gpus <= 0) return 0;

    const double t_hyb0   = p2_cuda_cfg_profile() ? cli_now_sec() : 0.0;
    const int has_sent    = (ctx->t_has_sent | ctx->q_has_sent);
    if (has_sent) {
        if (!g_p2_hyb.raw_sub_flat) {
            g_p2_hyb.raw_sub_flat = (int32_t *)cli_alloc64(256u * 256u * sizeof(int32_t));
        }
        const scorerow *sub = hp->scoring->sub;
        for (uint32_t a = 0u; a < 256u; a++) {
            for (uint32_t b = 0u; b < 256u; b++) {
                g_p2_hyb.raw_sub_flat[(a << 8) | b] = (int32_t)sub[a][b];
            }
        }
    }

    uint64_t tk_lo = 0ULL, tk_hi = 0ULL;
    p2_cuda_compute_target_keys(ctx, t_v, t_len, &tk_lo, &tk_hi);

    RcCudaTargetDesc td;
    memset(&td, 0, sizeof(td));
    td.t_v            = t_v;
    td.t_cls          = t_cls;
    td.t_len          = t_len;
    td.n_t_seeds      = ctx->n_t_seeds;
    td.csr_words      = ctx->csr_words;
    td.csr_groups     = ctx->csr_groups;
    td.csr_bm         = ctx->csr_bm;
    td.csr_rank       = ctx->csr_rank;
    td.csr_off        = ctx->csr_off;
    td.pos_arr        = ctx->pos_arr;
    td.seed_len       = ctx->seed_len;
    td.ry_bits        = ctx->ry_bits;
    td.ag_bits        = ctx->ag_bits;
    td.with_trans     = ctx->with_trans;
    td.mask_ry        = ctx->mask_ry;
    td.mask_ag        = ctx->mask_ag;
    td.rank_to_ag_bit = ctx->rank_to_ag_bit;
    td.u2b_128        = ctx->u2b_128;
    td.msub64         = ctx->msub64;
    td.raw_sub_flat   = has_sent ? g_p2_hyb.raw_sub_flat : NULL;
    td.t_has_sent     = ctx->t_has_sent;
    td.max_sub        = ctx->max_sub;
    td.target_key_lo  = tk_lo;
    td.target_key_hi  = tk_hi;

    if (rc_cuda_sync_target(&td) != 0) return 0;

    uint32_t n_q_parts = 0u;
    if (self_mode == 3 && q_sp != NULL && q_sp->p != NULL && q_sp->len > 0u) {
        n_q_parts = (uint32_t)q_sp->len;
        if (n_q_parts > g_p2_hyb.part_cap) {
            free(g_p2_hyb.part_buf);
            g_p2_hyb.part_buf = (RcCudaPartitionRec *)cli_alloc64((size_t)n_q_parts * sizeof(RcCudaPartitionRec));
            g_p2_hyb.part_cap = n_q_parts;
        }
        for (uint32_t k = 0u; k < n_q_parts; k++) {
            g_p2_hyb.part_buf[k].sep_before = (uint32_t)q_sp->p[k].sepBefore;
            g_p2_hyb.part_buf[k].sep_after  = (uint32_t)q_sp->p[k].sepAfter;
        }
    }

    RcCudaQueryDesc qd;
    memset(&qd, 0, sizeof(qd));
    qd.q_v          = q_v;
    qd.q_cls        = q_cls;
    qd.q_len        = q_len;
    qd.q_has_sent   = has_sent;
    qd.xDrop        = (int32_t)hp->xDrop;
    qd.hsp_thresh   = (int32_t)hp->hspThreshold.s;
    qd.self_mode    = self_mode;
    qd.opp_sum      = opp_sum;
    qd.q_parts      = (self_mode == 3) ? g_p2_hyb.part_buf : NULL;
    qd.n_q_parts    = n_q_parts;
    qd.raw_sub_flat = has_sent ? g_p2_hyb.raw_sub_flat : NULL;

    if (rc_cuda_prepare_query(&qd) != 0) return 0;

    const uint32_t strip_bp = p2_cuda_cfg_strip_bp();
    const uint32_t w_shift  = p2_cfg_w_shift();
    const uint32_t n_strips = (span_tot + strip_bp - 1u) / strip_bp;
    if (n_strips == 0u) return 1;

    cli_reset_diag_hash(ctx);

    /* Single-thread (-t 1) mode: drive GPU 0 and replay sequentially on caller thread */
    if (nth <= 1) {
        P2HybridStripSlot one_slot;
        memset(&one_slot, 0, sizeof(one_slot));
        P2CudaHybridJob job;
        memset(&job, 0, sizeof(job));
        job.ctx          = ctx;
        job.t_v          = t_v;
        job.t_cls        = t_cls;
        job.t_len        = t_len;
        job.q_v          = q_v;
        job.q_cls        = q_cls;
        job.q_len        = q_len;
        job.hp           = hp;
        job.self_mode    = self_mode;
        job.opp_sum      = opp_sum;
        job.q_sp         = q_sp;
        job.out_hsps_opt = out_hsps_opt;
        job.ep           = ctx->cur_epoch;
        job.strip_bp     = strip_bp;
        job.w_shift      = w_shift;
        job.n_strips     = 1u;
        job.strips       = &one_slot;

        for (uint32_t m = 0u; m < n_strips; m++) {
            uint32_t qs_beg = (ctx->seed_len - 1u) + m * strip_bp;
            uint32_t qs_end = (qs_beg + strip_bp < q_len) ? (qs_beg + strip_bp) : q_len;
            uint64_t raw_h  = 0ULL;
            if (rc_cuda_eval_strip(0, qs_beg, qs_end, w_shift,
                                   (RcCudaReplayRec **)&one_slot.recs,
                                   &one_slot.len, &one_slot.cap, &raw_h) != 0) {
                p2_cpu_eval_strip_st_fallback(&job, qs_beg, qs_end,
                                              &one_slot.recs, &one_slot.len, &one_slot.cap);
            }
            if (p2_cuda_cfg_verify_strip()) {
                P2ReplayRec *ref_recs = NULL;
                uint32_t ref_len = 0u, ref_cap = 0u;
                p2_cpu_eval_strip_st_fallback(&job, qs_beg, qs_end, &ref_recs, &ref_len, &ref_cap);
                if (ref_len != one_slot.len ||
                    (ref_len > 0u && memcmp(ref_recs, one_slot.recs, (size_t)ref_len * sizeof(P2ReplayRec)) != 0)) {
                    fprintf(stderr, "[FATAL::RC_CUDA_VERIFY_STRIP] ST strip %u mismatch: gpu=%u cpu=%u\n",
                            m, one_slot.len, ref_len);
                    abort();
                }
                free(ref_recs);
            }
            /* Temporarily adjust job.strips pointer so strip_m indexing uses one_slot */
            g_p2_hyb.rep_hsps[0].len = 0u;
            job.strips = (&one_slot) - m;
            p2_replay_strip_shard(&job, m, 0, 1, &g_p2_hyb.rep_hsps[0]);
            p2_commit_strip_hsps(&job, 1);
        }
        free(one_slot.recs);
        return 1;
    }

    /* Multi-thread collaborative GPU + CPU execution */
    if (nth > CLI_MAX_THREADS) nth = CLI_MAX_THREADS;
    int use_gpus = avail_gpus;
    if (use_gpus > (int)n_strips) use_gpus = (int)n_strips;
    if (use_gpus > nth - 1)       use_gpus = nth - 1;
    if (use_gpus < 1)             use_gpus = 1;

    int rem_th = nth - use_gpus;
    uint32_t min_co_strips = (strip_bp <= 16384u) ? (uint32_t)(use_gpus * 4) : (uint32_t)(use_gpus * 16);
    int cfg_hyb = p2_cuda_cfg_hybrid_cpu();
    /* Auto (-1): enable Pass-1 CPU tail-stealing when spare threads exist beyond 32-thread Pass-2 Replay
     * (e.g. 72T Socket-0 or 144T Dual-Socket); Explicit (1): enable whenever rem_th >= 8 */
    int want_cpu_co = ((cfg_hyb > 0 && rem_th >= 8) || (cfg_hyb < 0 && rem_th >= 44)) &&
                      (n_strips >= min_co_strips);
    int n_rep_th = 1;
    int n_cpu_p1 = 0;

    if (want_cpu_co) {
        int rep_target = (rem_th >= 44) ? 32 : ((rem_th >= 24) ? 16 : 4);
        while ((n_rep_th << 1) <= rep_target && (n_rep_th << 1) <= 32) n_rep_th <<= 1;
        n_cpu_p1 = rem_th - n_rep_th;
        if (n_cpu_p1 < 4) {
            n_cpu_p1 = 0;
            while ((n_rep_th << 1) <= rem_th && (n_rep_th << 1) <= 32) n_rep_th <<= 1;
        }
    } else {
        while ((n_rep_th << 1) <= rem_th && (n_rep_th << 1) <= 32) n_rep_th <<= 1;
        n_cpu_p1 = 0;
    }

    p2_hyb_ensure_cpu_scratch(ctx, n_cpu_p1);

    uint32_t tg_shift = 19u;
    while (tg_shift < 30u && (t_len >> tg_shift) >= 64u) tg_shift++;
    uint32_t n_tg = ((t_len - 1u) >> tg_shift) + 1u;
    if (n_tg > 64u) {
        tg_shift = 31u;
        n_tg = 1u;
    }

    P2HybridStripSlot *strips = (P2HybridStripSlot *)calloc(n_strips, sizeof(P2HybridStripSlot));
    if (!strips) { perror("calloc P2HybridStripSlot"); exit(1); }

    P2CudaHybridJob job;
    memset(&job, 0, sizeof(job));
    job.ctx          = ctx;
    job.t_v          = t_v;
    job.t_cls        = t_cls;
    job.t_len        = t_len;
    job.q_v          = q_v;
    job.q_cls        = q_cls;
    job.q_len        = q_len;
    job.hp           = hp;
    job.self_mode    = self_mode;
    job.opp_sum      = opp_sum;
    job.q_sp         = q_sp;
    job.out_hsps_opt = out_hsps_opt;
    job.ep           = ctx->cur_epoch;
    job.strip_bp     = strip_bp;
    job.w_shift      = w_shift;
    job.n_strips     = n_strips;
    job.tg_shift     = tg_shift;
    job.n_tg         = n_tg;
    job.use_gpus     = use_gpus;
    job.n_rep_th     = n_rep_th;
    job.n_cpu_p1     = n_cpu_p1;
    job.strips        = strips;
    job.cur_cpu_strip = -1;
    atomic_init(&job.deq_state, ((uint64_t)n_strips << 32) | 0ULL);

    cli_spin_barrier_init(&job.rep_bar, (uint32_t)n_rep_th);
    if (n_cpu_p1 > 0) {
        cli_spin_barrier_init(&job.cpu_bar, (uint32_t)n_cpu_p1);
    }

    const int active_workers = use_gpus + n_rep_th + n_cpu_p1;
    cli_pool_parallel_run(p2_cuda_hybrid_worker, &job, active_workers);

    if (p2_cuda_cfg_profile()) {
        double dt = cli_now_sec() - t_hyb0;
        uint32_t gs0 = atomic_load_explicit(&job.gpu_strips_cnt[0], memory_order_relaxed);
        uint32_t gs1 = atomic_load_explicit(&job.gpu_strips_cnt[1], memory_order_relaxed);
        uint32_t cs  = atomic_load_explicit(&job.cpu_strips_cnt,    memory_order_relaxed);
        uint64_t gh0 = atomic_load_explicit(&job.gpu_raw_hits[0],   memory_order_relaxed);
        uint64_t gh1 = atomic_load_explicit(&job.gpu_raw_hits[1],   memory_order_relaxed);
        uint64_t ch  = atomic_load_explicit(&job.cpu_raw_hits,      memory_order_relaxed);
        fprintf(stderr,
                "[M::rc_cuda_hybrid] q_len=%u strips=%u(gpu0=%u,gpu1=%u,cpu=%u) "
                "hits=%llu(gpu0=%llu,gpu1=%llu,cpu=%llu) roles=(gpus=%d,rep=%d,cpu_p1=%d) wall=%.3fs\n",
                q_len, n_strips, gs0, gs1, cs,
                (unsigned long long)(gh0 + gh1 + ch),
                (unsigned long long)gh0, (unsigned long long)gh1, (unsigned long long)ch,
                use_gpus, n_rep_th, n_cpu_p1, dt);
    }

    free(strips);
    return 1;
}

#endif /* RC_ENABLE_CUDA */
#endif /* P2_CUDA_HYBRID_H */
