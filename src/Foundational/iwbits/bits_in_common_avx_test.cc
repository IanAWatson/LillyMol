#include <cstdint>
#include <nmmintrin.h>
#include <random>
#include <vector>

#include "gtest/gtest.h"

#include "bits_in_common_avx.h"

namespace {

uint64_t
Scalar(const uint64_t* a, const uint64_t* b, int nwords) {
  uint64_t total = 0;
  for (int i = 0; i < nwords; ++i) {
    total += _mm_popcnt_u64(a[i] & b[i]);
  }
  return total;
}

TEST(BitsInCommonAvx, MatchesScalarAcrossWidths) {
  std::default_random_engine rng(42);
  std::uniform_int_distribution<uint64_t> dist;

  for (int nwords : {0, 1, 3, 4, 7, 8, 9, 15, 16, 31, 32, 33, 63, 64, 65}) {
    std::vector<uint64_t> a(nwords), b(nwords);
    for (int i = 0; i < nwords; ++i) {
      a[i] = dist(rng);
      b[i] = dist(rng);
    }

    const uint64_t expected = Scalar(a.data(), b.data(), nwords);
    const uint64_t got = iwbits::BitsInCommonAvx(a.data(), b.data(), nwords);
    EXPECT_EQ(got, expected) << "nwords = " << nwords;
  }
}

}  // namespace
