#ifndef UTILITIES_GFP_TOOLS_INTERNAL_DIVERSITY_H_
#define UTILITIES_GFP_TOOLS_INTERNAL_DIVERSITY_H_

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

#include "Foundational/accumulator/accumulator.h"

namespace internal_diversity {

enum class Criterion { kMean, kDistribution };
enum class Stop { kExact, kConverged, kMaximum, kInvalid };

struct Options {
  Criterion _criterion = Criterion::kMean;
  uint64_t _minimum = 10000;
  uint64_t _maximum = 1000000;
  uint64_t _batch = 10000;
  uint64_t _exact_limit = 1000000;
  uint64_t _seed = 5489;
  int _threads = 1;
  int _bins = 0;
  double _cap = 1.0;
  double _tolerance = 0.001;
  double _confidence = 0.95;

  bool
  Valid() const {
    return _minimum >= 2 && _maximum >= _minimum && _batch > 0 && _threads > 0 &&
           _bins >= 0 && std::isfinite(_cap) && _cap > 0 && _cap <= 1 &&
           std::isfinite(_tolerance) && _tolerance > 0 && std::isfinite(_confidence) &&
           _confidence > 0 && _confidence < 1;
  }
};

struct Statistics {
  Accumulator<double> _distances;
  uint64_t _capped = 0;
  std::vector<uint64_t> _histogram;
  bool _invalid = false;

  void
  Reset(int bins) {
    _distances.reset();
    _capped = 0;
    _invalid = false;
    _histogram.assign(bins, 0);
  }

  bool
  Add(double distance, double cap) {
    if (!(distance >= 0 && distance <= 1)) [[unlikely]] {
      _invalid = true;
      return false;
    }
    if (distance > cap) {
      ++_capped;
      distance = cap;
    }
    _distances.extra(distance);
    if (!_histogram.empty()) {
      // Bins end at their upper edge: [0,w], (w,2w], ..., (T-w,T].
      int bin = static_cast<int>(std::ceil(distance / cap * _histogram.size())) - 1;
      bin = std::clamp(bin, 0, static_cast<int>(_histogram.size()) - 1);
      ++_histogram[bin];
    }
    return true;
  }

  void
  Merge(const Statistics& rhs) {
    _distances.extra(rhs._distances);
    _capped += rhs._capped;
    _invalid = _invalid || rhs._invalid;
    for (size_t i = 0; i < _histogram.size(); ++i) {
      _histogram[i] += rhs._histogram[i];
    }
  }
};

struct Result {
  Statistics _stats;
  Stop _stop = Stop::kInvalid;
  double _mean_error = 0;
  double _cdf_error = 0;
  uint64_t _checks = 0;
  int _threads = 0;
};

inline uint64_t
PairCount(uint32_t n) {
  return uint64_t{n} * (n - 1) / 2;
}

inline uint64_t
RowStart(uint32_t n, uint32_t row) {
  return uint64_t{row} * (2 * uint64_t{n} - row - 1) / 2;
}

// Find the first pair in a contiguous slice of the upper triangle. Subsequent
// pairs need only increment column/row indices, not invert the triangle again.
inline void
PairAt(uint32_t n, uint64_t index, uint32_t& row, uint32_t& column) {
  uint32_t low = 0;
  uint32_t high = n - 1;
  while (low + 1 < high) {
    const uint32_t mid = low + (high - low) / 2;
    if (RowStart(n, mid) <= index) {
      low = mid;
    } else {
      high = mid;
    }
  }
  row = low;
  column = row + 1 + (index - RowStart(n, row));
}

inline uint64_t
WorkerSeed(uint64_t seed, int worker) {
  // SplitMix64 separates adjacent worker seeds. Each worker owns its engine.
  uint64_t x = seed + 0x9e3779b97f4a7c15ULL * (uint64_t{1} + worker);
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

inline void
Uncertainty(const Options& options, Result& result) {
  ++result._checks;
  const double n = result._stats._distances.n();
  const double k = result._checks;
  // Spend alpha/[k(k+1)] at check k (the sum over all k is alpha).
  // Split that budget between mean and CDF. Thus both bounds remain valid
  // jointly at every scheduled check, including the data-dependent stop.
  const double log_alpha =
      std::log1p(-options._confidence) - std::log(k) - std::log(k + 1);
  const double mean_log = std::log(8.0) - log_alpha;
  const double variance = std::max(0.0, result._stats._distances.variance());
  // Two-sided empirical Bernstein (Maurer/Pontil, Theorem 4), scaled to [0,T].
  result._mean_error =
      std::min(options._cap, std::sqrt(2 * variance * mean_log / n) +
                                 7 * options._cap * mean_log / (3 * (n - 1)));
  // Dvoretzky-Kiefer-Wolfowitz/Massart: a uniform CDF error, not a per-bin error.
  result._cdf_error = std::min(1.0, std::sqrt((std::log(4.0) - log_alpha) / (2 * n)));
}

// Distance must be a thread-safe, symmetric callable returning a value in
// [0,1]. Inputs must already be initialised. No input is modified here.
template <typename Distance>
Result
Compute(uint32_t n, const Options& options, Distance distance) {
  Result result;
  if (n < 2 || !options.Valid()) {
    return result;
  }
  const uint64_t pairs = PairCount(n);
  const bool exact = pairs <= options._exact_limit && pairs <= options._maximum;

  struct alignas(64) Worker {
    Statistics _stats;
    std::mt19937_64 _rng;
  };

  std::vector<Worker> workers(options._threads);
  result._stats.Reset(options._bins);
  uint64_t requested = exact ? pairs : options._minimum;
  bool done = false;

  // Keep the team alive between batches. Only the single region touches the
  // cumulative result; barriers publish the next batch and stopping decision.
#pragma omp parallel num_threads(options._threads) \
    shared(result, requested, done, workers)
  {
    const int tid = omp_get_thread_num();
    const int team = omp_get_num_threads();
    Worker& worker = workers[tid];
    worker._rng.seed(WorkerSeed(options._seed, tid));
#pragma omp single
    result._threads = team;
    while (true) {
      worker._stats.Reset(options._bins);
      const uint64_t base = requested / team;
      const uint64_t extra = requested % team;
      const uint64_t count = base + (static_cast<uint64_t>(tid) < extra);
      if (exact && count > 0) {
        const uint64_t begin = tid * base + std::min<uint64_t>(tid, extra);
        uint32_t i, j;
        PairAt(n, begin, i, j);
        for (uint64_t p = 0; p < count; ++p) {
          if (!worker._stats.Add(distance(i, j), options._cap)) {
            break;
          }
          if (++j == n) {
            j = ++i + 1;
          }
        }
      } else if (!exact) {
        for (uint64_t p = 0; p < count; ++p) {
          const uint32_t i = Uniform(worker._rng, n);
          uint32_t j = Uniform(worker._rng, n - 1);
          if (j >= i) {
            ++j;
          }
          if (!worker._stats.Add(distance(i, j), options._cap)) {
            break;
          }
        }
      }
#pragma omp barrier
#pragma omp single
      {
        for (int t = 0; t < team; ++t) {
          result._stats.Merge(workers[t]._stats);
        }
        if (result._stats._invalid) {
          result._stop = Stop::kInvalid;
          done = true;
        } else if (exact) {
          result._stop = Stop::kExact;
          done = true;
        } else {
          Uncertainty(options, result);
          const double error = options._criterion == Criterion::kMean ? result._mean_error
                                                                      : result._cdf_error;
          if (error <= options._tolerance) {
            result._stop = Stop::kConverged;
            done = true;
          } else if (result._stats._distances.n() == options._maximum) {
            result._stop = Stop::kMaximum;
            done = true;
          } else {
            requested =
                std::min(options._batch, options._maximum - result._stats._distances.n());
          }
        }
      }
      if (done) {
        break;
      }
    }
  }
  return result;
}

}  // namespace internal_diversity
#endif  // UTILITIES_GFP_TOOLS_INTERNAL_DIVERSITY_H_
