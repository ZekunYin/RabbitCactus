#define _GNU_SOURCE
#include "../../include/rc_core/rc_lastz_api.h"

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <spawn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

extern char **environ;

/*
 * Cactus standard 12-of-19 spaced seed pattern: "1110100110010101111"
 * Positions (0 = oldest/leftmost in 19-mer, 18 = newest/rightmost):
 *   active indices: 0, 1, 2, 4, 7, 8, 11, 13, 15, 16, 17, 18  (12 positions -> 24 bits = 16,777,216 keys)
 * Packed as: high 12 bits = R/Y (purine {A=0,G=2}->0, pyrimidine {C=1,T=3}->1),
 *            low  12 bits = A/G vs C/T within R/Y (bit1 ^ 0: A/C->0, G/T->1)
 * So a 1-transition flip corresponds to flipping ANY 1 bit in the low 12 bits!
 */
#define SEED19_LEN 19u
#define TABLE24_SIZE (1u << 24)

static const uint8_t kSeed19Pos[12] = {0, 1, 2, 4, 7, 8, 11, 13, 15, 16, 17, 18};

struct RcLastzHitMeter {
    uint32_t *occ; /* 16,777,216 entries (64 MiB, 2MB hugepage aligned) */
};

static inline int encode_base_ry_ag(unsigned char c, int mask_lowercase, uint32_t *ry_bit, uint32_t *ag_bit) {
    if (mask_lowercase && c >= 'a' && c <= 'z') return -1;
    switch (c) {
        case 'A': case 'a': *ry_bit = 0u; *ag_bit = 0u; return 0;
        case 'G': case 'g': *ry_bit = 0u; *ag_bit = 1u; return 0;
        case 'C': case 'c': *ry_bit = 1u; *ag_bit = 0u; return 0;
        case 'T': case 't': *ry_bit = 1u; *ag_bit = 1u; return 0;
        default: return -1;
    }
}

static inline uint32_t extract_12of19_key(uint32_t ry_win19, uint32_t ag_win19) {
    uint32_t ry12 = 0, ag12 = 0;
    for (int i = 0; i < 12; ++i) {
        uint32_t shift = 18u - kSeed19Pos[i];
        ry12 = (ry12 << 1) | ((ry_win19 >> shift) & 1u);
        ag12 = (ag12 << 1) | ((ag_win19 >> shift) & 1u);
    }
    return (ry12 << 12) | ag12;
}

/* Reverse-complement of a 19-mer window: revcomp flips R<->Y (ry ^ 1), preserves purine/pyr sub-bit?
 * Wait: A(0,0)<->T(1,1), G(0,1)<->C(1,0): BOTH ry_bit AND ag_bit flip (`^ 1`), and base order reverses! */
static inline uint32_t extract_12of19_rc_key(uint32_t ry_win19, uint32_t ag_win19) {
    uint32_t ry12 = 0, ag12 = 0;
    for (int i = 0; i < 12; ++i) {
        /* Position kSeed19Pos[i] from 5' end of RC corresponds to 18 - kSeed19Pos[i] from 5' of fwd,
         * which is at bit shift `kSeed19Pos[i]` from LSB of win19! */
        uint32_t shift = kSeed19Pos[i];
        ry12 = (ry12 << 1) | (((ry_win19 >> shift) ^ 1u) & 1u);
        ag12 = (ag12 << 1) | (((ag_win19 >> shift) ^ 1u) & 1u);
    }
    return (ry12 << 12) | ag12;
}

RcLastzHitMeter *rc_lastz_meter_create_from_fasta(const char *target_fasta,
                                                  size_t target_len,
                                                  int step,
                                                  int mask_lowercase,
                                                  int threads) {
    (void)threads;
    if (!target_fasta) return NULL;
    if (step <= 0) step = 1;

    RcLastzHitMeter *m = (RcLastzHitMeter *)calloc(1, sizeof(RcLastzHitMeter));
    if (!m) return NULL;
    m->occ = (uint32_t *)rc_aligned_calloc(TABLE24_SIZE, sizeof(uint32_t), RC_MEM_HBM_HOT);
    if (!m->occ) {
        free(m);
        return NULL;
    }

    const char *p   = target_fasta;
    const char *end = target_fasta + target_len;
    uint32_t ry_w = 0, ag_w = 0, run = 0, contig_pos = 0;

    while (p < end) {
        if (*p == '>') {
            const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
            p = nl ? (nl + 1) : end;
            ry_w = ag_w = run = contig_pos = 0;
            continue;
        }
        unsigned char ch = (unsigned char)*p++;
        if (ch == '\n' || ch == '\r' || ch == ' ' || ch == '\t') continue;
        ++contig_pos;
        uint32_t rb = 0, ab = 0;
        if (encode_base_ry_ag(ch, mask_lowercase, &rb, &ab) != 0) {
            run = 0;
            ry_w = ag_w = 0;
            continue;
        }
        ry_w = ((ry_w << 1) | rb) & 0x7FFFFu;
        ag_w = ((ag_w << 1) | ab) & 0x7FFFFu;
        if (++run >= SEED19_LEN && ((contig_pos - SEED19_LEN) % (uint32_t)step) == 0u) {
            uint32_t key = extract_12of19_key(ry_w, ag_w);
            m->occ[key]++;
        }
    }
    return m;
}

void rc_lastz_meter_destroy(RcLastzHitMeter *meter) {
    if (!meter) return;
    rc_aligned_free(meter->occ);
    free(meter);
}

uint64_t rc_lastz_count_hits(const RcLastzHitMeter *meter,
                             const char *query_fasta,
                             size_t query_len,
                             int query_step,
                             int with_transition,
                             int mask_lowercase,
                             uint64_t *bin_hits_out,
                             size_t max_bins,
                             size_t *num_bins_out) {
    if (!meter || !meter->occ || !query_fasta) return 0;
    if (query_step <= 0) query_step = 1;

    const size_t n_bins = (query_len + 65535u) >> 16;
    if (num_bins_out) *num_bins_out = (n_bins < max_bins) ? n_bins : max_bins;
    if (bin_hits_out && max_bins > 0) {
        memset(bin_hits_out, 0, ((n_bins < max_bins) ? n_bins : max_bins) * sizeof(uint64_t));
    }

    const uint32_t *occ = meter->occ;
    const char *p   = query_fasta;
    const char *end = query_fasta + query_len;
    uint32_t ry_w = 0, ag_w = 0, run = 0, q_pos = 0;
    uint64_t total_hits = 0;

    while (p < end) {
        if (*p == '>') {
            const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
            p = nl ? (nl + 1) : end;
            ry_w = ag_w = run = q_pos = 0;
            continue;
        }
        const size_t byte_off = (size_t)(p - query_fasta);
        unsigned char ch = (unsigned char)*p++;
        if (ch == '\n' || ch == '\r' || ch == ' ' || ch == '\t') continue;
        ++q_pos;
        uint32_t rb = 0, ab = 0;
        if (encode_base_ry_ag(ch, mask_lowercase, &rb, &ab) != 0) {
            run = 0;
            ry_w = ag_w = 0;
            continue;
        }
        ry_w = ((ry_w << 1) | rb) & 0x7FFFFu;
        ag_w = ((ag_w << 1) | ab) & 0x7FFFFu;
        if (++run >= SEED19_LEN && ((q_pos - SEED19_LEN) % (uint32_t)query_step) == 0u) {
            const uint32_t kf = extract_12of19_key(ry_w, ag_w);
            const uint32_t kr = extract_12of19_rc_key(ry_w, ag_w);
            uint64_t h = (uint64_t)occ[kf] + (uint64_t)occ[kr];
            if (with_transition) {
                for (uint32_t b = 0; b < 12u; ++b) {
                    const uint32_t bit = 1u << b;
                    h += (uint64_t)occ[kf ^ bit] + (uint64_t)occ[kr ^ bit];
                }
            }
            total_hits += h;
            if (bin_hits_out) {
                size_t bi = byte_off >> 16;
                if (bi < max_bins) bin_hits_out[bi] += h;
            }
        }
    }
    return total_hits;
}

static int write_shm_temp_fasta(const char *shm_base, const char *tag, const char *buf, size_t len, char *out_path, size_t path_cap) {
    static unsigned long counter = 0;
    unsigned long id = __atomic_fetch_add(&counter, 1UL, __ATOMIC_RELAXED);
    snprintf(out_path, path_cap, "%s/.rc_lz_%s_%d_%lu.fa", shm_base, tag, (int)getpid(), id);
    int fd = open(out_path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    if (fd < 0) return -1;
    size_t done = 0;
    while (done < len) {
        ssize_t w = write(fd, buf + done, len - done);
        if (w < 0) {
            if (errno == EINTR) continue;
            close(fd);
            unlink(out_path);
            return -1;
        }
        done += (size_t)w;
    }
    close(fd);
    return 0;
}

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
                       size_t *out_paf_len) {
    if (!rabbitlastz_bin || !target_fasta || !query_fasta || !out_paf_buf || !out_paf_len) {
        return -1;
    }
    *out_paf_buf = NULL;
    *out_paf_len = 0;

    const char *shm_dir = (shm_cache_dir && shm_cache_dir[0]) ? shm_cache_dir : "/dev/shm";
    (void)mkdir(shm_dir, 0700);

    char t_path[512], q_path[512];
    if (write_shm_temp_fasta(shm_dir, "tgt", target_fasta, target_len, t_path, sizeof(t_path)) != 0) {
        return -2;
    }
    if (write_shm_temp_fasta(shm_dir, "qry", query_fasta, query_len, q_path, sizeof(q_path)) != 0) {
        unlink(t_path);
        return -2;
    }

    char t_spec[560], q_spec[560], th_arg[32], shm_env[560];
    snprintf(t_spec, sizeof(t_spec), "%s[multiple][nameparse=darkspace]", t_path);
    snprintf(q_spec, sizeof(q_spec), "%s[nameparse=darkspace]", q_path);
    snprintf(th_arg, sizeof(th_arg), "--threads=%d", threads > 0 ? threads : 1);
    snprintf(shm_env, sizeof(shm_env), "RABBITLASTZ_SHM_DIR=%s", shm_dir);

    /* Build thread-safe child envp with RABBITLASTZ_SHM_DIR overridden */
    int n_env = 0;
    if (environ) {
        while (environ[n_env]) ++n_env;
    }
    char **child_env = (char **)calloc((size_t)(n_env + 2), sizeof(char *));
    int ec = 0;
    for (int i = 0; i < n_env; ++i) {
        if (strncmp(environ[i], "RABBITLASTZ_SHM_DIR=", 20) != 0) {
            child_env[ec++] = environ[i];
        }
    }
    child_env[ec++] = shm_env;
    child_env[ec]   = NULL;

    const int max_argv = num_extra_args + 8;
    char **argv = (char **)calloc((size_t)max_argv, sizeof(char *));
    int ac = 0;
    argv[ac++] = (char *)rabbitlastz_bin;
    argv[ac++] = t_spec;
    argv[ac++] = q_spec;
    argv[ac++] = th_arg;
    for (int i = 0; i < num_extra_args; ++i) {
        argv[ac++] = (char *)extra_args[i];
    }
    argv[ac] = NULL;

    int pipefd[2];
    if (pipe2(pipefd, O_CLOEXEC) != 0) {
        free(child_env);
        free(argv);
        unlink(t_path);
        unlink(q_path);
        return -3;
    }

    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    posix_spawn_file_actions_addclose(&actions, pipefd[0]);
    posix_spawn_file_actions_adddup2(&actions, pipefd[1], STDOUT_FILENO);
    posix_spawn_file_actions_addclose(&actions, pipefd[1]);

    pid_t pid = -1;
    int sp_rc = posix_spawn(&pid, rabbitlastz_bin, &actions, NULL, argv, child_env);
    posix_spawn_file_actions_destroy(&actions);
    close(pipefd[1]);
    free(child_env);
    free(argv);

    if (sp_rc != 0) {
        close(pipefd[0]);
        unlink(t_path);
        unlink(q_path);
        return -4;
    }

    size_t cap = 65536, len = 0;
    char *buf = (char *)malloc(cap);
    for (;;) {
        if (len + 16384 > cap) {
            cap *= 2;
            char *nb = (char *)realloc(buf, cap);
            if (!nb) {
                free(buf);
                close(pipefd[0]);
                waitpid(pid, NULL, 0);
                unlink(t_path);
                unlink(q_path);
                return -5;
            }
            buf = nb;
        }
        ssize_t n = read(pipefd[0], buf + len, cap - len - 1);
        if (n < 0) {
            if (errno == EINTR) continue;
            break;
        }
        if (n == 0) break;
        len += (size_t)n;
    }
    close(pipefd[0]);

    int status = 0;
    waitpid(pid, &status, 0);
    unlink(t_path);
    unlink(q_path);

    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        free(buf);
        return -6;
    }

    buf[len] = '\0';
    *out_paf_buf = buf;
    *out_paf_len = len;
    return 0;
}

extern void *lz_inproc_target_build(const char *target_fasta,
                                    size_t target_len,
                                    const char *const *extra_args,
                                    int num_extra_args,
                                    int threads);
extern int   lz_inproc_align_bpaf(void *handle,
                                  const char *query_fasta,
                                  size_t query_len,
                                  int threads,
                                  RcBpafBlock *out_bpaf);
extern void  lz_inproc_target_destroy(void *handle);
extern void  fast_lastz_cli_bind_ext_shm(void *arena_ptr, size_t arena_cap, int mode);
extern void  fast_lastz_cli_bind_priv_thp(void *arena_ptr, size_t arena_cap);
extern void  fast_lastz_cli_set_pool_affinity(const int *cpus, int num_cpus);
extern void  fast_lastz_cli_set_workers_per_socket(int n);
#ifdef RC_ENABLE_CUDA
#include "rc_cuda_lastz.h"
#endif

struct RcLastzTargetIndex {
    void *impl;
};

void rc_lastz_bind_shared_target_arena(void *arena_ptr, size_t arena_cap, int mode) {
    fast_lastz_cli_bind_ext_shm(arena_ptr, arena_cap, mode);
}

void rc_lastz_bind_private_thp_arena(void *arena_ptr, size_t arena_cap) {
    fast_lastz_cli_bind_priv_thp(arena_ptr, arena_cap);
}

void rc_lastz_set_pool_affinity(const int *cpus, int num_cpus) {
    fast_lastz_cli_set_pool_affinity(cpus, num_cpus);
}

void rc_lastz_set_workers_per_socket(int n) {
    fast_lastz_cli_set_workers_per_socket(n);
}

void rc_lastz_set_gpu_mask(uint32_t mask) {
#ifdef RC_ENABLE_CUDA
    rc_cuda_set_device_mask(mask);
#else
    (void)mask;
#endif
}

void rc_lastz_bind_numa_companion(int numa_node, int sub_idx, int subs_per_node, int total_sockets) {
#ifdef RC_ENABLE_CUDA
    rc_cuda_bind_numa_companion(numa_node, sub_idx, subs_per_node, total_sockets);
#else
    (void)numa_node;
    (void)sub_idx;
    (void)subs_per_node;
    (void)total_sockets;
#endif
}

RcLastzTargetIndex *rc_lastz_target_index_build(const char *target_fasta,
                                                size_t target_len,
                                                const char *const *extra_args,
                                                int num_extra_args,
                                                int threads) {
    if (!target_fasta) return NULL;
    void *impl = lz_inproc_target_build(target_fasta, target_len, extra_args, num_extra_args, threads);
    if (!impl) return NULL;
    RcLastzTargetIndex *idx = (RcLastzTargetIndex *)calloc(1, sizeof(RcLastzTargetIndex));
    if (!idx) {
        lz_inproc_target_destroy(impl);
        return NULL;
    }
    idx->impl = impl;
    return idx;
}

void rc_lastz_target_index_destroy(RcLastzTargetIndex *idx) {
    if (!idx) return;
    if (idx->impl) lz_inproc_target_destroy(idx->impl);
    free(idx);
}

int rc_lastz_align_bpaf(RcLastzTargetIndex *target_idx,
                        const char *query_fasta,
                        size_t query_len,
                        int threads,
                        RcBpafBlock *out_bpaf) {
    if (!target_idx || !target_idx->impl || !out_bpaf) return -1;
    return lz_inproc_align_bpaf(target_idx->impl, query_fasta, query_len, threads, out_bpaf);
}
