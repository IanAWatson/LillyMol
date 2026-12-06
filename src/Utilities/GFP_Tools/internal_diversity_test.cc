#include "internal_diversity.h"

#include <atomic>
#include <limits>

#include "gtest/gtest.h"

namespace internal_diversity {
namespace {

TEST(DiversitySampling, QueryBoundsUseQueryCountAndCoverAllEdges) {
  const QueryBounds bounds = QueryUncertainty(100, 1, 1001, .95, 1);
  EXPECT_NEAR(bounds._mean, std::sqrt(std::log(160.0) / 200), 1e-14);
  EXPECT_NEAR(bounds._cdf, std::sqrt(std::log(160160.0) / 200), 1e-14);
  const QueryBounds capped = QueryUncertainty(100, 1, 1001, .95, .25);
  EXPECT_DOUBLE_EQ(capped._mean, .25 * bounds._mean);
  EXPECT_DOUBLE_EQ(capped._cdf, bounds._cdf);
  EXPECT_GT(QueryUncertainty(100, 2, 1001, .95, 1)._mean, bounds._mean);
  EXPECT_LT(QueryUncertainty(1000, 1, 1001, .95, 1)._cdf, bounds._cdf);
}

TEST(InternalDiversity, ExactVisitsEveryUnorderedPairOnce) {
  for (uint32_t n : {2, 3, 7, 31}) {
    for (int threads : {1, 2, 4, 8}) {
      std::vector<std::atomic<int>> seen(n * n);
      for (auto& count : seen) {
        count = 0;
      }
      Options options;
      options._threads = threads;
      options._bins = 10;
      Result result = Compute(n, options, [&seen, n](uint32_t i, uint32_t j) {
        ++seen[i * n + j];
        return static_cast<double>(j - i) / n;
      });
      EXPECT_EQ(result._stop, Stop::kExact);
      EXPECT_EQ(result._stats._distances.n(), PairCount(n));
      for (uint32_t i = 0; i < n; ++i) {
        for (uint32_t j = 0; j < n; ++j) {
          EXPECT_EQ(seen[i * n + j], i < j ? 1 : 0);
        }
      }
      EXPECT_NEAR(result._stats._distances.average(),
                  static_cast<double>(n + 1) / (3 * n), 1.0e-14);
      EXPECT_DOUBLE_EQ(result._mean_error, 0);
      EXPECT_DOUBLE_EQ(result._cdf_error, 0);
    }
  }
}

TEST(InternalDiversity, CappingAndHistogramEdges) {
  Options options;
  options._cap = 0.5;
  options._bins = 2;
  Result result = Compute(4, options, [](uint32_t i, uint32_t j) {
    constexpr double distances[] = {0, .25, .5, .75, 1, .25};
    return distances[RowStart(4, i) + j - i - 1];
  });
  EXPECT_EQ(result._stats._histogram, (std::vector<uint64_t>{3, 3}));
  EXPECT_EQ(result._stats._capped, 2u);
  EXPECT_DOUBLE_EQ(result._stats._distances.average(), 1.0 / 3.0);
}

TEST(InternalDiversity, SamplesNeverIncludeSelfAndStopAtExactBudget) {
  for (int threads : {1, 4}) {
    Options options;
    options._exact_limit = 0;
    options._minimum = 101;
    options._maximum = 236;
    options._batch = 60;
    options._tolerance = 1.0e-12;
    options._threads = threads;
    std::atomic<int> self = 0;
    Result result = Compute(3, options, [&self](uint32_t i, uint32_t j) {
      self += (i == j);
      return 0.0;
    });
    EXPECT_EQ(self, 0);
    EXPECT_EQ(result._stop, Stop::kMaximum);
    EXPECT_EQ(result._stats._distances.n(), 236u);
    EXPECT_EQ(result._checks, 4u);
    // Zero observed variance does not imply certainty about the population.
    EXPECT_GT(result._mean_error, 0);
  }
}

TEST(InternalDiversity, DistinctStoppingCriteria) {
  Options options;
  options._exact_limit = 0;
  options._tolerance = .005;
  Result mean = Compute(100, options, [](uint32_t, uint32_t) { return .3; });
  EXPECT_EQ(mean._stop, Stop::kConverged);
  EXPECT_EQ(mean._stats._distances.n(), options._minimum);
  EXPECT_NEAR(mean._mean_error, 7 * std::log(320.0) / (3 * 9999), 1.0e-14);
  EXPECT_NEAR(mean._cdf_error, std::sqrt(std::log(160.0) / 20000), 1.0e-14);
  EXPECT_GT(mean._cdf_error, options._tolerance);
  options._criterion = Criterion::kDistribution;
  Result distribution = Compute(100, options, [](uint32_t, uint32_t) { return .3; });
  EXPECT_EQ(distribution._stop, Stop::kConverged);
  EXPECT_GT(distribution._stats._distances.n(), options._minimum);
  EXPECT_LE(distribution._cdf_error, options._tolerance);
}

TEST(InternalDiversity, FixedTeamAndSeedAreReproducible) {
  Options options;
  options._exact_limit = 0;
  options._threads = 4;
  options._bins = 20;
  options._maximum = options._minimum;
  options._tolerance = 1.0e-12;
  auto distance = [](uint32_t i, uint32_t j) {
    return std::abs(int(i) - int(j)) / 100.0;
  };
  Result a = Compute(100, options, distance);
  Result b = Compute(100, options, distance);
  EXPECT_EQ(a._stats._histogram, b._stats._histogram);
  EXPECT_DOUBLE_EQ(a._stats._distances.average(), b._stats._distances.average());
  EXPECT_DOUBLE_EQ(a._mean_error, b._mean_error);
}

TEST(InternalDiversity, SamplingAgreesWithKnownPopulationAcrossSeeds) {
  Options options;
  options._exact_limit = 0;
  options._maximum = options._minimum;
  options._bins = 10;
  options._tolerance = 1.0e-12;
  for (int seed = 0; seed < 30; ++seed) {
    options._seed = seed;
    Result result = Compute(100, options, [](uint32_t i, uint32_t j) {
      return std::abs(int(i) - int(j)) / 100.0;
    });
    EXPECT_NEAR(result._stats._distances.average(), 101.0 / 300, result._mean_error);
    uint64_t cumulative = 0;
    for (int bin = 0; bin < 10; ++bin) {
      cumulative += result._stats._histogram[bin];
      uint64_t exact = 0;
      for (int delta = 1; delta <= std::min(99, (bin + 1) * 10); ++delta) {
        exact += 100 - delta;
      }
      EXPECT_NEAR(cumulative / 10000.0, exact / 4950.0, result._cdf_error);
    }
  }
}

TEST(InternalDiversity, RejectsInvalidDistancesAndOptions) {
  Options options;
  options._threads = 4;
  for (double invalid : {-0.1, 1.1, std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::quiet_NaN()}) {
    EXPECT_EQ(
        Compute(3, options, [invalid](uint32_t, uint32_t) { return invalid; })._stop,
        Stop::kInvalid);
  }
  options._minimum = 1;
  EXPECT_EQ(Compute(3, options, [](uint32_t, uint32_t) { return .5; })._stop,
            Stop::kInvalid);
}

TEST(InternalDiversity, TriangleArithmeticForLargeCollections) {
  const uint32_t n = std::numeric_limits<uint32_t>::max();
  uint32_t i, j;
  PairAt(n, PairCount(n) - 1, i, j);
  EXPECT_EQ(i, n - 2);
  EXPECT_EQ(j, n - 1);
}

}  // namespace
}  // namespace internal_diversity
