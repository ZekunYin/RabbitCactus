#ifndef RC_CORE_MEM_H_
#define RC_CORE_MEM_H_

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(__linux__)
  #include <sys/mman.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Memory tier placement hints:
 *   - RC_MEM_DDR_DEFAULT : Standard 64B-aligned heap memory
 *   - RC_MEM_HBM_HOT     : Latency/bandwidth-critical random-access tables
 *                          (Transparent HugePages on x86; 64GB HBM on LineShine LX2)
 *   - RC_MEM_NODE_SHARED : Intra-node read-only shared segment (mmap / MPI_Win)
 */
typedef enum RcMemTier {
    RC_MEM_DDR_DEFAULT = 0,
    RC_MEM_HBM_HOT     = 1,
    RC_MEM_NODE_SHARED = 2
} RcMemTier;

static inline void *rc_aligned_alloc(size_t size, RcMemTier tier) {
    const size_t align = (tier == RC_MEM_HBM_HOT && size >= (2u << 20)) ? (2u << 20) : 64u;
    const size_t padded = ((size == 0 ? 64u : size) + align - 1u) & ~(align - 1u);
    void *ptr = NULL;
    if (posix_memalign(&ptr, align, padded) != 0 || !ptr) {
        return NULL;
    }
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (tier == RC_MEM_HBM_HOT && padded >= (2u << 20)) {
        (void)madvise(ptr, padded, MADV_HUGEPAGE);
    }
#endif
    return ptr;
}

static inline void *rc_aligned_calloc(size_t count, size_t elem_size, RcMemTier tier) {
    if (elem_size != 0 && count > SIZE_MAX / elem_size) {
        return NULL;
    }
    const size_t total = count * elem_size;
    void *ptr = rc_aligned_alloc(total, tier);
    if (ptr && total > 0) {
        memset(ptr, 0, total);
    }
    return ptr;
}

static inline void rc_aligned_free(void *ptr) {
    free(ptr);
}

#ifdef __cplusplus
}
#endif

#endif /* RC_CORE_MEM_H_ */
