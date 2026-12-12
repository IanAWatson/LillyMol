// Compare the active C++ implementation against the archived C translation.
// See docs/Molecule_Lib/u3b.md for manual build commands.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

#include "Molecule_Lib/u3b.h"
extern "C" int u3b_original(const double*, const double*, const double*, const long*,
                            const long*, double*, double*, double*, long*);

struct Case {
  std::vector<double> w, x, y;
};

int
main(int argc, char** argv) {
  const int iterations = argc > 1 ? std::atoi(argv[1]) : 500000;
  if (iterations <= 0) {
    return 1;
  }
  std::mt19937 gen(23769);
  std::uniform_real_distribution<double> d(-10, 10), ww(.01, 3);
  int differences = 0;
  double max_difference = 0;
  double sink = 0;
  for (long n : {4L, 30L, 70L}) {
    std::vector<Case> cases(128);
    for (auto& c : cases) {
      c.w.resize(n);
      c.x.resize(3 * n);
      c.y.resize(3 * n);
      for (long i = 0; i < n; ++i) {
        c.w[i] = ww(gen);
        for (int j = 0; j < 3; ++j) {
          c.x[3 * i + j] = d(gen);
          c.y[3 * i + j] = d(gen);
        }
      }
    }
    for (long mode : {0L, 1L}) {
      for (auto& c : cases) {
        double r1, r2, u1[9], u2[9], t1[3], t2[3];
        long e1, e2;
        u3b_original(c.w.data(), c.x.data(), c.y.data(), &n, &mode, &r1, u1, t1, &e1);
        u3b_(c.w.data(), c.x.data(), c.y.data(), &n, &mode, &r2, u2, t2, &e2);
        if (r1 != r2 || e1 != e2) {
          ++differences;
        }
        max_difference = std::max(max_difference, std::abs(r1 - r2));
        for (int i = 0; i < 9; ++i) {
          if (u1[i] != u2[i]) {
            ++differences;
          }
        }
        for (int i = 0; i < 3; ++i) {
          if (t1[i] != t2[i]) {
            ++differences;
          }
        }
      }
      std::array<double, 2> best = {1e9, 1e9};
      for (int trial = 0; trial < 5; ++trial) {
        for (int k = 0; k < 2; ++k) {
          auto fn = k ? u3b_ : u3b_original;
          auto start = std::chrono::steady_clock::now();
          double sum = 0;
          for (int i = 0; i < iterations; ++i) {
            auto& c = cases[i % cases.size()];
            double r, u[9], t[3];
            long status;
            fn(c.w.data(), c.x.data(), c.y.data(), &n, &mode, &r, u, t, &status);
            sum += r;
          }
          sink = sum;
          double elapsed =
              std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                  .count();
          best[k] = std::min(best[k], elapsed);
        }
      }
      std::cout << "n=" << n << " mode=" << mode << " original=" << best[0]
                << " native=" << best[1] << " ratio=" << best[1] / best[0] << '\n';
    }
  }
  std::cout << "different_values=" << differences
            << " max_residual_difference=" << max_difference << " checksum=" << sink
            << '\n';
  return differences != 0;
}
