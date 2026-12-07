// Compares three BitsInCommon implementations at fingerprint-realistic
// widths:
//   Scalar   - one word at a time, POPCOUNT(a[i] & b[i]).
//   Unrolled - 4-way unrolled, same shape as GFP_Standard::popcount_2fp
//              in Utilities/GFP_Tools/gfp_standard.cc.
//   Avx512   - iwbits::BitsInCommonAvx, VPOPCNTDQ with a single reduction
//              at the end of the loop (not per 8-word chunk).
//
// Args are word counts: 3 (192 bit MK/MK2 fingerprint content), 4 (256 bit
// MK/MK2 storage), 32 (2048 bit IW fingerprint).
#include <cstdint>
#include <random>
#include <vector>

#include <benchmark/benchmark.h>

#include "bits_in_common_avx.h"
#include "popcount.h"

namespace {

uint64_t
Scalar(const uint64_t* a, const uint64_t* b, int nwords) {
  uint64_t total = 0;
  for (int i = 0; i < nwords; ++i) {
    total += POPCOUNT(a[i] & b[i]);
  }
  return total;
}

uint64_t
Unrolled(const uint64_t* a, const uint64_t* b, int nwords) {
  uint64_t total = 0;
  int i = 0;
  for (; i + 4 <= nwords; i += 4) {
    total += POPCOUNT(a[i] & b[i]) + POPCOUNT(a[i + 1] & b[i + 1]) +
             POPCOUNT(a[i + 2] & b[i + 2]) + POPCOUNT(a[i + 3] & b[i + 3]);
  }
  for (; i < nwords; ++i) {
    total += POPCOUNT(a[i] & b[i]);
  }
  return total;
}

std::vector<uint64_t>
RandomWords(int nwords, std::default_random_engine& rng) {
  std::uniform_int_distribution<uint64_t> dist;
  std::vector<uint64_t> v(nwords);
  for (uint64_t& w : v) {
    w = dist(rng);
  }
  return v;
}

void
BM_Scalar(benchmark::State& state) {
  const int nwords = state.range(0);
  std::default_random_engine rng;
  const std::vector<uint64_t> a = RandomWords(nwords, rng);
  const std::vector<uint64_t> b = RandomWords(nwords, rng);

  uint64_t total = 0;
  for (auto _ : state) {
    total += Scalar(a.data(), b.data(), nwords);
  }
  if (total == 0) {
    exit(1);
  }
}

void
BM_Unrolled(benchmark::State& state) {
  const int nwords = state.range(0);
  std::default_random_engine rng;
  const std::vector<uint64_t> a = RandomWords(nwords, rng);
  const std::vector<uint64_t> b = RandomWords(nwords, rng);

  uint64_t total = 0;
  for (auto _ : state) {
    total += Unrolled(a.data(), b.data(), nwords);
  }
  if (total == 0) {
    exit(1);
  }
}

void
BM_Avx512(benchmark::State& state) {
  const int nwords = state.range(0);
  std::default_random_engine rng;
  const std::vector<uint64_t> a = RandomWords(nwords, rng);
  const std::vector<uint64_t> b = RandomWords(nwords, rng);

  uint64_t total = 0;
  for (auto _ : state) {
    total += iwbits::BitsInCommonAvx(a.data(), b.data(), nwords);
  }
  if (total == 0) {
    exit(1);
  }
}

BENCHMARK(BM_Scalar)->Arg(3)->Arg(4)->Arg(32);
BENCHMARK(BM_Unrolled)->Arg(3)->Arg(4)->Arg(32);
BENCHMARK(BM_Avx512)->Arg(3)->Arg(4)->Arg(32);

}  // namespace

BENCHMARK_MAIN();
