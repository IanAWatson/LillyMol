#ifndef FOUNDATIONAL_IWBITS_BITS_IN_COMMON_AVX_H_
#define FOUNDATIONAL_IWBITS_BITS_IN_COMMON_AVX_H_

#include <cstddef>
#include <cstdint>

namespace iwbits {

// Popcount(a[i] & b[i]) summed over nwords 64 bit words.
// Dispatches to AVX-512 VPOPCNTDQ at runtime when the host CPU supports it,
// otherwise falls back to a scalar loop. No -mavx512* compile flags are
// required anywhere in the build - the AVX-512 path is compiled with a
// per-function target attribute.
uint64_t BitsInCommonAvx(const uint64_t* a, const uint64_t* b, std::size_t nwords);

}  // namespace iwbits

#endif  // FOUNDATIONAL_IWBITS_BITS_IN_COMMON_AVX_H_
