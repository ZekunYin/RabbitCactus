#define _GNU_SOURCE
#include <errno.h>
#include <sched.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

typedef struct {
    int32_t granted_threads;
    int32_t num_cpus;
    int32_t cpus[256];
    int32_t post_threads;
    int32_t post_num_cpus;
    int32_t post_cpus[256];
    int32_t bar_team_size; /* P0 Just-In-Time Dist-BAR team size (<= 1: local BAR, >= 2: Dist-BAR) */
} RcConsBarGrant;

typedef struct {
    uint32_t seq;
    int32_t  caf_threads;
    int32_t  caf_num_cpus;
    int32_t  caf_cpus[256];
    int32_t  post_threads;
    int32_t  post_num_cpus;
    int32_t  post_cpus[256];
} RcConsLiveLease;

static const RcConsLiveLease *g_live_lease = NULL;
static int g_live_lease_init = 0;
static int32_t g_last_applied_threads = -1;
static int32_t g_last_applied_ncpus = -1;

static int32_t g_post_bar_threads = 0;
static int32_t g_post_bar_num_cpus = 0;
static int32_t g_post_bar_cpus[256];
static int32_t g_granted_bar_team_size = 1;

int rc_cons_granted_bar_team_size(void) {
    return (int)g_granted_bar_team_size;
}

static void rc_apply_threads_and_affinity(int32_t threads, int32_t num_cpus, const int32_t *cpus) {
    if (threads <= 0) return;
#if defined(_OPENMP)
    omp_set_num_threads((int)threads);
#endif
#if defined(__linux__)
    if (num_cpus > 0 && cpus != NULL) {
        cpu_set_t cs;
        CPU_ZERO(&cs);
        int lim = num_cpus < 256 ? (int)num_cpus : 256;
        for (int i = 0; i < lim; i++) {
            int c = cpus[i];
            if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
        }
        (void)sched_setaffinity(0, sizeof(cs), &cs);
#if defined(_OPENMP)
        #pragma omp parallel num_threads(threads)
        {
            (void)sched_setaffinity(0, sizeof(cs), &cs);
        }
#endif
    }
#else
    (void)num_cpus;
    (void)cpus;
#endif
    g_last_applied_threads = threads;
    g_last_applied_ncpus   = num_cpus;
}

static void rc_init_lease_mmap_once(void) {
    if (g_live_lease_init) return;
    g_live_lease_init = 1;
    const char *lfd_str = getenv("RC_CONS_LEASE_FD");
    if (!lfd_str || !lfd_str[0]) return;
    int lfd = atoi(lfd_str);
    if (lfd < 0) return;
    void *p = mmap(NULL, 4096, PROT_READ, MAP_SHARED, lfd, 0);
    close(lfd);
    if (p != MAP_FAILED) {
        g_live_lease = (const RcConsLiveLease *)p;
    }
}

static int rc_read_live_lease(RcConsLiveLease *out) {
    rc_init_lease_mmap_once();
    if (g_live_lease == NULL) return -1;
    for (int tries = 0; tries < 64; tries++) {
        uint32_t s1 = __atomic_load_n(&g_live_lease->seq, __ATOMIC_ACQUIRE);
        if (s1 & 1u) continue;
        memcpy(out, g_live_lease, sizeof(*out));
        uint32_t s2 = __atomic_load_n(&g_live_lease->seq, __ATOMIC_ACQUIRE);
        if (s1 == s2) return 0;
    }
    return -1;
}

void rc_cons_refresh_caf_lease(void) {
    RcConsLiveLease snap;
    if (rc_read_live_lease(&snap) != 0) return;
    if (snap.caf_threads > 0 &&
        (snap.caf_threads > g_last_applied_threads || snap.caf_num_cpus != g_last_applied_ncpus)) {
        rc_apply_threads_and_affinity(snap.caf_threads, snap.caf_num_cpus, snap.caf_cpus);
    }
}

static int rc_read_exact(int fd, void *dst, size_t len) {
    uint8_t *p = (uint8_t *)dst;
    size_t rem = len;
    while (rem > 0) {
        ssize_t r = read(fd, p, rem);
        if (r < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (r == 0) return -1;
        p   += r;
        rem -= (size_t)r;
    }
    return 0;
}

static int rc_write_exact(int fd, const void *src, size_t len) {
    const uint8_t *p = (const uint8_t *)src;
    size_t rem = len;
    while (rem > 0) {
        ssize_t w = write(fd, p, rem);
        if (w < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        p   += w;
        rem -= (size_t)w;
    }
    return 0;
}

void rc_cons_elastic_bar_handshake(void) {
    const char *nfd_str = getenv("RC_CONS_BAR_NOTIFY_FD");
    const char *afd_str = getenv("RC_CONS_BAR_ACK_FD");
    if (!nfd_str || !nfd_str[0] || !afd_str || !afd_str[0]) return;

    int nfd = atoi(nfd_str);
    int afd = atoi(afd_str);
    if (nfd < 0 || afd < 0) return;

    uint8_t tag = (uint8_t)'B';
    int wrc = rc_write_exact(nfd, &tag, 1);
    close(nfd);
    if (wrc != 0) {
        close(afd);
        return;
    }

    RcConsBarGrant grant;
    memset(&grant, 0, sizeof(grant));
    int rrc = rc_read_exact(afd, &grant, sizeof(grant));
    close(afd);
    if (rrc != 0 || grant.granted_threads <= 0) return;

    rc_apply_threads_and_affinity(grant.granted_threads, grant.num_cpus, grant.cpus);
    g_granted_bar_team_size = (grant.bar_team_size >= 2) ? grant.bar_team_size : 1;
    g_post_bar_threads = grant.post_threads;
    g_post_bar_num_cpus = grant.post_num_cpus;
    if (grant.post_num_cpus > 0) {
        int lim = grant.post_num_cpus < 256 ? (int)grant.post_num_cpus : 256;
        memcpy(g_post_bar_cpus, grant.post_cpus, (size_t)lim * sizeof(int32_t));
    }
}

void rc_cons_restore_post_bar_affinity(void) {
    RcConsLiveLease snap;
    if (rc_read_live_lease(&snap) == 0 && snap.post_threads > 0) {
        if (snap.post_threads != g_last_applied_threads || snap.post_num_cpus != g_last_applied_ncpus) {
            rc_apply_threads_and_affinity(snap.post_threads, snap.post_num_cpus, snap.post_cpus);
        }
        return;
    }
    if (g_post_bar_threads > 0 &&
        (g_post_bar_threads != g_last_applied_threads || g_post_bar_num_cpus != g_last_applied_ncpus)) {
        rc_apply_threads_and_affinity(g_post_bar_threads, g_post_bar_num_cpus, g_post_bar_cpus);
    }
}
