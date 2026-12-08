#define _GNU_SOURCE
#include <errno.h>
#include <sched.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

typedef struct {
    int32_t granted_threads;
    int32_t num_cpus;
    int32_t cpus[256];
} RcConsBarGrant;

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

#if defined(_OPENMP)
    omp_set_num_threads((int)grant.granted_threads);
#endif

#if defined(__linux__)
    if (grant.num_cpus > 0) {
        cpu_set_t cs;
        CPU_ZERO(&cs);
        int lim = grant.num_cpus < 256 ? (int)grant.num_cpus : 256;
        for (int i = 0; i < lim; i++) {
            int c = grant.cpus[i];
            if (c >= 0 && c < CPU_SETSIZE) CPU_SET(c, &cs);
        }
        (void)sched_setaffinity(0, sizeof(cs), &cs);
#if defined(_OPENMP)
        #pragma omp parallel num_threads(grant.granted_threads)
        {
            (void)sched_setaffinity(0, sizeof(cs), &cs);
        }
#endif
    }
#endif
}
