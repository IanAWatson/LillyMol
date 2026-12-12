#include "Molecule_Lib/u3b.h"

#include <array>
#include <cmath>
#include <future>
#include <limits>
#include <vector>

#include "gtest/gtest.h"

namespace {

// Asymmetric, nonplanar coordinates give a unique fit.
constexpr std::array<double, 12> kCoordinates = {0, 0, 0, 2, 0, 0, 0, 3, 0, 0, 0, 4};

bool
CheckAlignment(double offset, long int mode) {
  const long int n = 4;
  const double weights[] = {1, 2, 3, 4};
  std::array<double, 12> target;
  for (int i = 0; i < n; ++i) {
    // Rotate 90 degrees about z, then translate.
    target[3 * i] = -kCoordinates[3 * i + 1] + offset;
    target[3 * i + 1] = kCoordinates[3 * i] + 2;
    target[3 * i + 2] = kCoordinates[3 * i + 2] - 3;
  }
  double residual;
  double rotation[9];
  double translation[3];
  long int status;
  u3b_(weights, kCoordinates.data(), target.data(), &n, &mode, &residual, rotation,
       translation, &status);
  if (status != 0 || !std::isfinite(residual) || std::abs(residual) > 1e-9) {
    return false;
  }
  if (mode == 0) {
    return true;
  }
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < 3; ++j) {
      double transformed = translation[j];
      for (int k = 0; k < 3; ++k) {
        transformed += rotation[j + 3 * k] * kCoordinates[3 * i + k];
      }
      if (!std::isfinite(transformed) ||
          std::abs(transformed - target[3 * i + j]) > 1e-9) {
        return false;
      }
    }
  }
  return true;
}

TEST(U3b, RotationAndTranslation) {
  EXPECT_TRUE(CheckAlignment(5, 1));
}

TEST(U3b, ResidualOnly) {
  EXPECT_TRUE(CheckAlignment(5, 0));
}

TEST(U3b, ConcurrentIndependentFits) {
  std::vector<std::future<bool>> fits;
  for (int worker = 0; worker < 8; ++worker) {
    fits.push_back(std::async(std::launch::async, [worker]() {
      for (int i = 0; i < 500; ++i) {
        if (!CheckAlignment(worker + i * 0.01, i % 2)) {
          return false;
        }
      }
      return true;
    }));
  }
  for (auto& fit : fits) {
    EXPECT_TRUE(fit.get());
  }
}

TEST(U3b, DegenerateAndInvalidInputs) {
  const long int n = 2;
  const long int mode = 1;
  const double coordinates[] = {0, 0, 0, 1, 0, 0};
  double weights[] = {1, 1};
  double residual;
  double rotation[9];
  double translation[3];
  long int status;
  u3b_(weights, coordinates, coordinates, &n, &mode, &residual, rotation, translation,
       &status);
  EXPECT_EQ(status, -1);
  EXPECT_NEAR(residual, 0, 1e-12);

  weights[0] = -1;
  u3b_(weights, coordinates, coordinates, &n, &mode, &residual, rotation, translation,
       &status);
  EXPECT_EQ(status, -2);

  weights[0] = weights[1] = 0;
  u3b_(weights, coordinates, coordinates, &n, &mode, &residual, rotation, translation,
       &status);
  EXPECT_EQ(status, -2);
}

}  // namespace

namespace {
// Check the residual against the returned transform, including weighted and
// reflected data, rather than assuming the optimum can always be zero.
void
CheckTransform(const std::vector<double>& x, const std::vector<double>& y,
               const std::vector<double>& weights, long expected_status) {
  const long n = weights.size();
  const long mode = 1;
  double residual, rotation[9], translation[3];
  long status;
  u3b_(weights.data(), x.data(), y.data(), &n, &mode, &residual, rotation, translation,
       &status);
  ASSERT_EQ(status, expected_status);
  double measured = 0;
  for (long i = 0; i < n; ++i) {
    for (int j = 0; j < 3; ++j) {
      double delta = translation[j] - y[3 * i + j];
      for (int k = 0; k < 3; ++k) {
        delta += rotation[j + 3 * k] * x[3 * i + k];
      }
      measured += weights[i] * delta * delta;
    }
  }
  EXPECT_NEAR(residual, measured, 1e-9);
  const double determinant =
      rotation[0] * (rotation[4] * rotation[8] - rotation[7] * rotation[5]) -
      rotation[3] * (rotation[1] * rotation[8] - rotation[7] * rotation[2]) +
      rotation[6] * (rotation[1] * rotation[5] - rotation[4] * rotation[2]);
  EXPECT_NEAR(determinant, 1.0, 1e-12);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      double dot = 0;
      for (int k = 0; k < 3; ++k) {
        dot += rotation[k + 3 * i] * rotation[k + 3 * j];
      }
      EXPECT_NEAR(dot, i == j ? 1.0 : 0.0, 1e-12);
    }
  }
}

TEST(U3b, ReflectionRequiresProperRotation) {
  const std::vector<double> x(kCoordinates.begin(), kCoordinates.end());
  auto y = x;
  for (size_t i = 0; i < y.size(); i += 3) {
    y[i] = -y[i];
  }
  CheckTransform(x, y, {1, 2, 3, 4}, 0);
}

TEST(U3b, PlanarCollinearAndSinglePoint) {
  CheckTransform({0, 0, 0, 2, 0, 0, 0, 3, 0}, {4, 2, 1, 4, 4, 1, 1, 2, 1}, {1, 1, 1}, 0);
  CheckTransform({0, 0, 0, 1, 0, 0, 2, 0, 0}, {1, 2, 3, 1, 3, 3, 1, 4, 3}, {1, 2, 3}, -1);
  CheckTransform({1, 2, 3}, {4, 6, 8}, {2}, -1);
  CheckTransform({1, 2, 3, 1, 2, 3}, {4, 6, 8, 4, 6, 8}, {2, 1}, -1);
}

TEST(U3b, ZeroWeightPairsHaveNoInfluence) {
  const std::vector<double> x(kCoordinates.begin(), kCoordinates.end());
  auto y = x;
  y[9] += 100;
  CheckTransform(x, y, {1, 1, 1, 0}, 0);
}

TEST(U3b, RejectNonFiniteInputsAndOverflow) {
  const long n = 4, mode = 1;
  const double bad_values[] = {
      std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
      -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::max()};
  for (double bad : bad_values) {
    for (int field = 0; field < 3; ++field) {
      auto x = kCoordinates, y = kCoordinates;
      std::array<double, 4> w{1, 2, 3, 4};
      if (field == 0) {
        w[2] = bad;
      } else if (field == 1) {
        x[6] = bad;
      } else {
        y[6] = bad;
      }
      double residual, rotation[9], translation[3];
      long status;
      u3b_(w.data(), x.data(), y.data(), &n, &mode, &residual, rotation, translation,
           &status);
      EXPECT_EQ(status, -2) << field << ' ' << bad;
    }
  }
  // Even zero-weight non-finite coordinates must not yield a successful fit.
  auto x = kCoordinates;
  x[0] = std::numeric_limits<double>::quiet_NaN();
  const double weights[] = {0, 1, 1, 1};
  double residual, rotation[9], translation[3];
  long status;
  u3b_(weights, x.data(), kCoordinates.data(), &n, &mode, &residual, rotation,
       translation, &status);
  EXPECT_EQ(status, -2);
}

TEST(U3b, EmptyAndNullInput) {
  const long mode = 1;
  for (long n : {0L, -1L}) {
    double residual, rotation[9], translation[3];
    long status;
    const double weights[] = {1};
    u3b_(weights, kCoordinates.data(), kCoordinates.data(), &n, &mode, &residual,
         rotation, translation, &status);
    EXPECT_EQ(status, -2);
  }
  const long n = 4;
  double residual, rotation[9], translation[3];
  long status;
  u3b_(nullptr, kCoordinates.data(), kCoordinates.data(), &n, &mode, &residual, rotation,
       translation, &status);
  EXPECT_EQ(status, -2);
}
}  // namespace
