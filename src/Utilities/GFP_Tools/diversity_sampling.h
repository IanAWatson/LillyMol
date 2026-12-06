#ifndef UTILITIES_GFP_TOOLS_DIVERSITY_SAMPLING_H_
#define UTILITIES_GFP_TOOLS_DIVERSITY_SAMPLING_H_

#include <cmath>
#include <cstdint>
#include <random>

namespace internal_diversity {

inline uint64_t
StreamSeed(uint64_t seed, uint64_t stream) {
  // SplitMix64 separates adjacent stream seeds. Streams may be workers or query
  // positions.
  uint64_t x = seed + 0x9e3779b97f4a7c15ULL * (uint64_t{1} + stream);
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

inline uint64_t
Uniform(std::mt19937_64& rng, uint64_t bound) {
  // Explicit rejection sampling avoids implementation-dependent distributions
  // and modulo bias. The very occasional rejected draw is harmless.
  const uint64_t threshold = -bound % bound;
  uint64_t value;
  do {
    value = rng();
  } while (value < threshold);
  return value % bound;
}

// alpha/[k(k+1)] sums to alpha over all checks, permitting optional stopping.
inline double
LogCheckFailureProbability(double confidence, uint64_t check) {
  const double k = check;
  return std::log1p(-confidence) - std::log(k) - std::log(k + 1);
}

struct QueryBounds {
  double _mean;
  double _cdf;
};

// Each query contributes a bounded mean and a CDF value at each fixed bin edge.
// Share the check's budget between the mean and simultaneous CDF-edge bounds.
// The sample size is the query count, NOT the number of pairwise comparisons.
inline QueryBounds
QueryUncertainty(uint64_t queries, uint64_t check, int edges, double confidence,
                 double cap) {
  const double log_alpha = LogCheckFailureProbability(confidence, check);
  const double mean = std::sqrt((std::log(4.0) - log_alpha) / (2.0 * queries));
  const double cdf = std::sqrt((std::log(4.0 * edges) - log_alpha) / (2.0 * queries));
  return {cap * std::fmin(1.0, mean), std::fmin(1.0, cdf)};
}

}  // namespace internal_diversity
#endif  // UTILITIES_GFP_TOOLS_DIVERSITY_SAMPLING_H_
