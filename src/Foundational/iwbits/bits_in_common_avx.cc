#include <cstdint>
#include <cstddef>

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

namespace iwbits {

// ------------------------------------------------------------
// Thanks ChatGPT

#if defined(__x86_64__) || defined(__i386__)

// Compiled unconditionally regardless of -march - the target attribute lets
// gcc/clang emit AVX-512 VPOPCNTDQ instructions for just this function, with
// no build-wide -mavx512* flags required. Guarded by a runtime CPU check in
// BitsInCommonAvx below, so this is never called on hardware that lacks it.
__attribute__((target("avx512f,avx512vpopcntdq")))
static uint64_t
intersection_popcount_avx512(const uint64_t* a,
                             const uint64_t* b,
                             std::size_t n_words) {
    std::size_t i = 0;
    __m512i vtotal = _mm512_setzero_si512();

    for (; i + 8 <= n_words; i += 8) {
        __m512i va = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(a + i));
        __m512i vb = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(b + i));
        __m512i vand = _mm512_and_si512(va, vb);
        vtotal = _mm512_add_epi64(vtotal, _mm512_popcnt_epi64(vand));
    }
    uint64_t total = _mm512_reduce_add_epi64(vtotal);

    // Tail
    for (; i < n_words; ++i) {
        total += __builtin_popcountll(a[i] & b[i]);
    }

    return total;
}

#endif  // x86

// Portable scalar fallback - no -mpopcnt or other -march flags required,
// so this always compiles regardless of target CPU.
static uint64_t
IntersectionPopcount(const uint64_t* a, const uint64_t* b, std::size_t nwords) {
  uint64_t rc = 0;

  for (std::size_t i = 0; i < nwords; ++i) {
    rc += __builtin_popcountll(a[i] & b[i]);
  }

  return rc;
}

uint64_t
BitsInCommonAvx(const uint64_t* a, const uint64_t* b, std::size_t nwords) {
#if defined(__x86_64__) || defined(__i386__)
  static const bool have_avx512_vpopcntdq = __builtin_cpu_supports("avx512vpopcntdq");
  if (have_avx512_vpopcntdq && nwords >= 8) {
    return intersection_popcount_avx512(a, b, nwords);
  }
#endif

  return IntersectionPopcount(a, b, nwords);
}

}  // namespace iwbits
