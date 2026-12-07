#include "Molecule_Lib/u3b.h"

#include <array>
#include <cmath>
#include <future>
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
