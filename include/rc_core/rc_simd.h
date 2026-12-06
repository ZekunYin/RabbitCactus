#ifndef RC_CORE_SIMD_H_
#define RC_CORE_SIMD_H_

#include <stdint.h>
#include <stddef.h>

/*
 * Unified cross-ISA SIMD feature detection and intrinsics header for RabbitCactus.
 * Supports:
 *   - x86_64 AVX-512F / AVX-512BW / AVX-512VNNI (Xeon Scalable / Zen 4+)
 *   - x86_64 AVX2 + BMI2 + POPCNT
 *   - ARM64 NEON / ARMv9 SVE2 (reserved for Step 5 LineShine LingKun LX2 port)
 *   - Portable C/C++ scalar fallback
 */

#if defined(__x86_64__) || defined(_M_X64)
  #define RC_ARCH_X86_64 1
  #include <immintrin.h>
  #if defined(__AVX512F__) && defined(__AVX512BW__)
    #define RC_HAS_AVX512 1
  #else
    #define RC_HAS_AVX512 0
  #endif
  #if defined(__AVX2__)
    #define RC_HAS_AVX2 1
  #else
    #define RC_HAS_AVX2 0
  #endif
  #define RC_HAS_NEON 0
  #define RC_HAS_SVE2 0
#elif defined(__aarch64__) || defined(_M_ARM64)
  #define RC_ARCH_ARM64 1
  #define RC_HAS_AVX512 0
  #define RC_HAS_AVX2 0
  #include <arm_neon.h>
  #define RC_HAS_NEON 1
  #if defined(__ARM_FEATURE_SVE2)
    #include <arm_sve.h>
    #define RC_HAS_SVE2 1
  #else
    #define RC_HAS_SVE2 0
  #endif
#else
  #define RC_HAS_AVX512 0
  #define RC_HAS_AVX2 0
  #define RC_HAS_NEON 0
  #define RC_HAS_SVE2 0
#endif

#define RC_CACHELINE_BYTES 64
#define RC_SIMD_ALIGN_BYTES 64
#define RC_SENTINEL_PAD_BYTES 64

#if defined(__GNUC__) || defined(__clang__)
  #define RC_INLINE static inline __attribute__((always_inline))
  #define RC_PREFETCH_R(addr) __builtin_prefetch((addr), 0, 3)
  #define RC_PREFETCH_W(addr) __builtin_prefetch((addr), 1, 3)
  #define RC_LIKELY(x)   __builtin_expect(!!(x), 1)
  #define RC_UNLIKELY(x) __builtin_expect(!!(x), 0)
#else
  #define RC_INLINE static inline
  #define RC_PREFETCH_R(addr) ((void)(addr))
  #define RC_PREFETCH_W(addr) ((void)(addr))
  #define RC_LIKELY(x)   (x)
  #define RC_UNLIKELY(x) (x)
#endif

RC_INLINE uint32_t rc_popcount64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return (uint32_t)__builtin_popcountll(x);
#else
    uint32_t c = 0;
    while (x) { x &= (x - 1); ++c; }
    return c;
#endif
}

RC_INLINE uint32_t rc_ctz64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return x ? (uint32_t)__builtin_ctzll(x) : 64u;
#else
    uint32_t c = 0;
    if (!x) return 64u;
    while ((x & 1ull) == 0) { x >>= 1; ++c; }
    return c;
#endif
}

/*
 * Fast vectorized lowercase/uppercase ASCII DNA scanning helpers.
 * Returns bitmask of lowercase ASCII bytes ('a'..'z') in a 32-byte block.
 */
RC_INLINE uint32_t rc_ascii32_lowercase_mask(const char *p) {
#if RC_HAS_AVX2
    const __m256i v = _mm256_loadu_si256((const __m256i *)p);
    const __m256i sub = _mm256_sub_epi8(v, _mm256_set1_epi8('a' - 128));
    const __m256i cmp = _mm256_cmpgt_epi8(_mm256_set1_epi8(-128 + 26), sub);
    return (uint32_t)_mm256_movemask_epi8(cmp);
#else
    uint32_t m = 0;
    for (uint32_t i = 0; i < 32; ++i) {
        unsigned char c = (unsigned char)p[i];
        if (c >= 'a' && c <= 'z') m |= (1u << i);
    }
    return m;
#endif
}

#endif /* RC_CORE_SIMD_H_ */
