#define _GNU_SOURCE
#include "../../../include/rc_core/rc_lastz_api.h"

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

static uint32_t xorshift32(uint32_t *s) {
    uint32_t x = *s;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *s = x;
    return x;
}

static char comp_base(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        case 'a': return 't';
        case 'c': return 'g';
        case 'g': return 'c';
        case 't': return 'a';
        default: return c;
    }
}

static void build_test_fastas(char **out_tfa, size_t *out_tlen, char **out_qfa, size_t *out_qlen) {
    static const char bases[4] = {'A', 'C', 'G', 'T'};
    uint32_t rng = 0x13572468u;
    const size_t t_bp = 180000u;
    const size_t q1_bp = 90000u;
    const size_t q2_bp = 4000u;

    char *t = (char *)malloc(t_bp + 64u);
    char *q1 = (char *)malloc(q1_bp + 64u);
    char *q2 = (char *)malloc(q2_bp + 64u);
    assert(t && q1 && q2);

    for (size_t i = 0; i < t_bp; i++) t[i] = bases[xorshift32(&rng) & 3u];
    for (size_t i = 0; i < q1_bp; i++) q1[i] = bases[xorshift32(&rng) & 3u];
    for (size_t i = 0; i < q2_bp; i++) q2[i] = bases[xorshift32(&rng) & 3u];

    /* Plant homologous blocks across tile boundaries + 65536 collision + revcomp + softmasking */
    for (size_t i = 0; i < 1200u; i++) {
        char c = t[16000u + i];
        q1[16000u + i] = ((i % 29u) == 0u) ? bases[((uint32_t)c + 1u) & 3u] : c;
        /* 65536-periodic copy sharing hDiag across T_blocks */
        t[16000u + 65536u + i] = c;
    }
    for (size_t i = 0; i < 800u; i++) {
        char c = t[130800u + i];
        q1[70000u + 799u - i] = comp_base(c);
    }
    /* Lowercase softmasked island inside alignment */
    for (size_t i = 200u; i < 240u; i++) {
        t[16000u + i] = (char)(t[16000u + i] - 'A' + 'a');
    }
    /* Short batch query homologous block */
    for (size_t i = 0; i < 900u; i++) {
        q2[500u + i] = t[80000u + i];
    }

    size_t tcap = t_bp + 128u;
    char *tfa = (char *)malloc(tcap);
    int tn = snprintf(tfa, tcap, ">chrT\n");
    memcpy(tfa + tn, t, t_bp);
    tfa[tn + t_bp] = '\n';
    tfa[tn + t_bp + 1] = '\0';
    *out_tfa = tfa;
    *out_tlen = (size_t)tn + t_bp + 1u;

    size_t qcap = q1_bp + q2_bp + 256u;
    char *qfa = (char *)malloc(qcap);
    int qn1 = snprintf(qfa, qcap, ">q_long\n");
    memcpy(qfa + qn1, q1, q1_bp);
    size_t off = (size_t)qn1 + q1_bp;
    int qn2 = snprintf(qfa + off, qcap - off, "\n>q_short\n");
    off += (size_t)qn2;
    memcpy(qfa + off, q2, q2_bp);
    off += q2_bp;
    qfa[off++] = '\n';
    qfa[off] = '\0';
    *out_qfa = qfa;
    *out_qlen = off;

    free(t);
    free(q1);
    free(q2);
}

static uint64_t hash_bpaf_block(const RcBpafBlock *b) {
    uint64_t h = 14695981039346656037ULL;
    const uint64_t fnv_p = 1099511628211ULL;
    h = (h ^ (uint64_t)b->num_records) * fnv_p;
    h = (h ^ (uint64_t)b->num_cigar_ops) * fnv_p;
    h = (h ^ (uint64_t)b->num_names) * fnv_p;
    for (size_t i = 0; i < b->num_records; i++) {
        const RcBpafRecord *r = &b->records[i];
        uint64_t fields[10] = {
            r->q_contig_id, r->q_len, r->q_start, r->q_end,
            r->t_contig_id, r->t_len, r->t_start, r->t_end,
            ((uint64_t)(uint32_t)r->score << 32) | r->matches,
            ((uint64_t)r->block_len << 32) | ((uint64_t)r->strand << 16) | r->cigar_n_ops
        };
        for (int k = 0; k < 10; k++) {
            h = (h ^ fields[k]) * fnv_p;
        }
        const char *qn = b->name_arena + b->name_offsets[r->q_contig_id];
        const char *tn = b->name_arena + b->name_offsets[r->t_contig_id];
        for (const char *p = qn; *p; p++) h = (h ^ (uint8_t)*p) * fnv_p;
        for (const char *p = tn; *p; p++) h = (h ^ (uint8_t)*p) * fnv_p;
        for (uint32_t c = 0; c < r->cigar_n_ops; c++) {
            h = (h ^ (uint64_t)b->cigar_pool[r->cigar_offset + c]) * fnv_p;
        }
    }
    return h;
}

typedef struct {
    uint64_t hash;
    size_t   num_records;
    size_t   num_cigar_ops;
} LibRunSummary;

static LibRunSummary run_in_child(
    const char *tfa, size_t tlen, const char *qfa, size_t qlen,
    int threads, int use_priv_arena,
    const char *env_k1, const char *env_v1,
    const char *env_k2, const char *env_v2
) {
    int pfd[2];
    assert(pipe(pfd) == 0);
    pid_t pid = fork();
    assert(pid >= 0);
    if (pid == 0) {
        close(pfd[0]);
        unsetenv("RC_P2_SHADOW");
        unsetenv("RC_P2_ENABLE");
        unsetenv("RC_LASTZ_FORCE_STOCK_REF");
        if (env_k1) setenv(env_k1, env_v1, 1);
        if (env_k2) setenv(env_k2, env_v2, 1);

        void *arena = NULL;
        const size_t arena_cap = 16ULL << 20;
        if (use_priv_arena) {
            arena = mmap(NULL, arena_cap, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            assert(arena != MAP_FAILED);
            rc_lastz_bind_private_thp_arena(arena, arena_cap);
        }

        const char *extra_args[] = {"--step=1", "--notransition"};
        RcLastzTargetIndex *idx = rc_lastz_target_index_build(tfa, tlen, extra_args, 2, threads);
        assert(idx != NULL);

        RcBpafBlock blk;
        rc_bpaf_block_init(&blk);
        int rc = rc_lastz_align_bpaf(idx, qfa, qlen, threads, &blk);
        assert(rc == 0);

        LibRunSummary s;
        s.hash          = hash_bpaf_block(&blk);
        s.num_records   = blk.num_records;
        s.num_cigar_ops = blk.num_cigar_ops;

        rc_bpaf_block_free(&blk);
        rc_lastz_target_index_destroy(idx);
        if (arena) {
            rc_lastz_bind_private_thp_arena(NULL, 0);
            munmap(arena, arena_cap);
        }

        ssize_t nw = write(pfd[1], &s, sizeof(s));
        assert(nw == (ssize_t)sizeof(s));
        close(pfd[1]);
        _exit(0);
    }

    close(pfd[1]);
    LibRunSummary s = {0, 0, 0};
    ssize_t nr = read(pfd[0], &s, sizeof(s));
    close(pfd[0]);
    int st = 0;
    assert(waitpid(pid, &st, 0) == pid);
    assert(WIFEXITED(st) && WEXITSTATUS(st) == 0);
    assert(nr == (ssize_t)sizeof(s));
    return s;
}

int main(void) {
    char *tfa = NULL, *qfa = NULL;
    size_t tlen = 0, qlen = 0;
    build_test_fastas(&tfa, &tlen, &qfa, &qlen);

    LibRunSummary ref_stock = run_in_child(tfa, tlen, qfa, qlen, 1, 0, "RC_LASTZ_FORCE_STOCK_REF", "1", NULL, NULL);
    assert(ref_stock.num_records >= 3);

    LibRunSummary v6_mt = run_in_child(tfa, tlen, qfa, qlen, 4, 0, "RC_P2_ENABLE", "0", NULL, NULL);
    LibRunSummary p2_st = run_in_child(tfa, tlen, qfa, qlen, 1, 0, "RC_P2_ENABLE", "1", "RC_P2_T_BLOCK", "16384");
    LibRunSummary p2_mt = run_in_child(tfa, tlen, qfa, qlen, 4, 0, "RC_P2_ENABLE", "1", "RC_P2_T_BLOCK", "16384");
    LibRunSummary p2_mt_priv = run_in_child(tfa, tlen, qfa, qlen, 4, 1, "RC_P2_ENABLE", "1", "RC_P2_T_BLOCK", "16384");
    LibRunSummary p2_sh = run_in_child(tfa, tlen, qfa, qlen, 4, 0, "RC_P2_SHADOW", "1", "RC_P2_T_BLOCK", "16384");

    assert(v6_mt.hash == ref_stock.hash && v6_mt.num_records == ref_stock.num_records);
    assert(p2_st.hash == ref_stock.hash && p2_st.num_records == ref_stock.num_records);
    assert(p2_mt.hash == ref_stock.hash && p2_mt.num_records == ref_stock.num_records);
    assert(p2_mt_priv.hash == ref_stock.hash && p2_mt_priv.num_records == ref_stock.num_records);
    assert(p2_sh.hash == ref_stock.hash && p2_sh.num_records == ref_stock.num_records);

    printf("ALL LIBRC_LASTZ P2 INPROC TESTS PASSED (records=%zu, cigar_ops=%zu, hash=%016llx)\n",
           ref_stock.num_records, ref_stock.num_cigar_ops, (unsigned long long)ref_stock.hash);

    free(tfa);
    free(qfa);
    return 0;
}
