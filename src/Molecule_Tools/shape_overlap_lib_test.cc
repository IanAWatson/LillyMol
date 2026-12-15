// Tests for shape_overlap_lib.

#include <algorithm>
#include <cmath>
#include <vector>

#include "gtest/gtest.h"

#include "Molecule_Tools/shape_overlap_lib.h"

namespace {

using shape_overlap::Score;
using shape_overlap::ScoredAtom;

TEST(ShapeOverlap, IdenticalPointSetsScoreHighestAtZeroOffset) {
  const std::vector<ScoredAtom> a = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.5f, 0.0f, 0.0f, 1.0f, 0},
      {0.0f, 1.5f, 0.0f, 1.0f, 0},
  };

  const double score_identical = Score(a, a, /*restrict_by_type=*/false);

  // Translate every atom in `a` by a fixed offset and confirm the overlap
  // score with the untranslated set drops - the highest score should be at
  // zero relative offset, not some other displacement.
  for (float offset : {0.5f, 1.0f, 2.0f, 5.0f}) {
    std::vector<ScoredAtom> shifted = a;
    for (ScoredAtom& atom : shifted) {
      atom.x += offset;
    }
    const double score_shifted = Score(a, shifted, /*restrict_by_type=*/false);
    EXPECT_LT(score_shifted, score_identical)
        << "offset " << offset << " should score lower than zero offset";
  }
}

TEST(ShapeOverlap, SinglePairMatchesClosedFormGaussian) {
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, 0}};
  const std::vector<ScoredAtom> b = {{1.0f, 0.0f, 0.0f, 1.0f, 0}};

  const float alpha = shape_overlap::kDefaultAlpha;
  const double expected = std::exp(-alpha * 1.0);  // distance^2 = 1.0

  // The implementation computes the distance-squared term in float, so a
  // double-precision tolerance is too tight here - 1e-6 comfortably covers
  // float32 rounding without masking a real logic error.
  EXPECT_NEAR(Score(a, b, /*restrict_by_type=*/false, alpha), expected, 1e-6);
}

TEST(ShapeOverlap, WeightsAreMultiplicative) {
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 2.0f, 0}};
  const std::vector<ScoredAtom> b = {{0.0f, 0.0f, 0.0f, 3.0f, 0}};

  // Zero distance -> exp(0) = 1, so the score is exactly w_i * w_j.
  EXPECT_NEAR(Score(a, b, /*restrict_by_type=*/false), 6.0, 1e-9);
}

TEST(ShapeOverlap, RestrictByTypeSkipsMismatchedPairsEntirely) {
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, /*atom_type=*/1}};
  const std::vector<ScoredAtom> b = {{0.0f, 0.0f, 0.0f, 1.0f, /*atom_type=*/2}};

  EXPECT_NEAR(Score(a, b, /*restrict_by_type=*/true), 0.0, 1e-9);
  // Same coordinates, same type - this pair should now contribute.
  EXPECT_NEAR(Score(a, a, /*restrict_by_type=*/true), 1.0, 1e-9);
}

TEST(ShapeOverlap, EmptySetsScoreZero) {
  const std::vector<ScoredAtom> empty;
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, 0}};

  EXPECT_NEAR(Score(empty, a, /*restrict_by_type=*/false), 0.0, 1e-9);
  EXPECT_NEAR(Score(empty, empty, /*restrict_by_type=*/false), 0.0, 1e-9);
}

using shape_overlap::ScoreSortedByX;

TEST(ScoreSortedByX, HugeCutoffMatchesPlainScore) {
  // a and b sorted by x, cutoff much larger than any pairwise |dx| here -
  // every pair is still in-window, so the result must be bit-for-bit (well,
  // to float-rounding) the same as the unwindowed Score().
  const std::vector<ScoredAtom> a = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.3f, 0.6f, 0.2f, 1.0f, 0},
      {2.1f, -0.4f, 0.9f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> b = {
      {0.2f, 0.1f, -0.1f, 1.0f, 0},
      {1.1f, -0.3f, 0.5f, 1.0f, 0},
      {2.4f, 0.2f, -0.6f, 1.0f, 0},
  };

  const double plain = Score(a, b, /*restrict_by_type=*/false);
  const double windowed =
      ScoreSortedByX(a, b, /*restrict_by_type=*/false, shape_overlap::kDefaultAlpha,
                     /*max_dx=*/1000.0f);

  EXPECT_NEAR(plain, windowed, 1e-9);
}

TEST(ScoreSortedByX, TightCutoffDropsOnlyNegligiblePairs) {
  // Two atoms separated along x by far more than the cutoff should
  // contribute ~nothing to Score() in the first place, so excluding that
  // pair via a tight max_dx should barely move the total relative to the
  // unwindowed answer.
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, 0}};
  const std::vector<ScoredAtom> b = {
      {0.1f, 0.0f, 0.0f, 1.0f, 0},   // close: must stay in every window.
      {50.0f, 0.0f, 0.0f, 1.0f, 0},  // far: negligible contribution anyway.
  };

  const double plain = Score(a, b, /*restrict_by_type=*/false);
  const double windowed =
      ScoreSortedByX(a, b, /*restrict_by_type=*/false, shape_overlap::kDefaultAlpha,
                     /*max_dx=*/shape_overlap::kDefaultMaxDx);

  EXPECT_NEAR(plain, windowed, 1e-9);
}

TEST(ScoreSortedByX, OutOfWindowPairIsActuallyExcluded) {
  // Construct a case where the far pair's contribution is NOT negligible
  // (weight cranked way up), to directly confirm the windowed sum really
  // does omit it rather than coincidentally matching because it rounds to
  // zero anyway.
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, 0}};
  const std::vector<ScoredAtom> b = {{100.0f, 0.0f, 0.0f, 1.0e6f, 0}};

  const double windowed =
      ScoreSortedByX(a, b, /*restrict_by_type=*/false, shape_overlap::kDefaultAlpha,
                     /*max_dx=*/1.0f);

  EXPECT_NEAR(windowed, 0.0, 1e-12);
}

TEST(ScoreSortedByX, RestrictByTypeStillAppliesWithinWindow) {
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, /*atom_type=*/1}};
  const std::vector<ScoredAtom> b = {{0.1f, 0.0f, 0.0f, 1.0f, /*atom_type=*/2}};

  EXPECT_NEAR(ScoreSortedByX(a, b, /*restrict_by_type=*/true), 0.0, 1e-9);
}

TEST(ScoreSortedByX, EmptySetsScoreZero) {
  const std::vector<ScoredAtom> empty;
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, 0}};

  EXPECT_NEAR(ScoreSortedByX(empty, a, /*restrict_by_type=*/false), 0.0, 1e-9);
  EXPECT_NEAR(ScoreSortedByX(empty, empty, /*restrict_by_type=*/false), 0.0, 1e-9);
}

using shape_overlap::BestRotationScore;
using shape_overlap::RotateAboutX;

TEST(RotateAboutX, OriginAndXAxisAreFixedPoints) {
  // An atom at the origin, and an atom on the X axis, must be unmoved by
  // any rotation about X - this is the whole point of the shared anchor
  // (origin + X-axis atom fixed, only the rest of the molecule swings).
  const std::vector<ScoredAtom> atoms = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
  };

  for (float theta : {0.1f, 1.0f, 3.0f, 6.0f}) {
    const std::vector<ScoredAtom> rotated = RotateAboutX(atoms, theta);
    EXPECT_NEAR(rotated[0].x, 0.0f, 1e-6);
    EXPECT_NEAR(rotated[0].y, 0.0f, 1e-6);
    EXPECT_NEAR(rotated[0].z, 0.0f, 1e-6);
    EXPECT_NEAR(rotated[1].x, 1.469f, 1e-6);
    EXPECT_NEAR(rotated[1].y, 0.0f, 1e-6);
    EXPECT_NEAR(rotated[1].z, 0.0f, 1e-6);
  }
}

TEST(RotateAboutX, PreservesDistanceFromAxis) {
  const std::vector<ScoredAtom> atoms = {{2.0f, 3.0f, 4.0f, 1.0f, 0}};
  const float dist_from_axis_before =
      std::sqrt(atoms[0].y * atoms[0].y + atoms[0].z * atoms[0].z);

  const std::vector<ScoredAtom> rotated = RotateAboutX(atoms, 1.234f);
  const float dist_from_axis_after =
      std::sqrt(rotated[0].y * rotated[0].y + rotated[0].z * rotated[0].z);

  EXPECT_NEAR(dist_from_axis_before, dist_from_axis_after, 1e-5);
  EXPECT_NEAR(rotated[0].x, atoms[0].x, 1e-6);  // x never changes.
}

TEST(RotateAboutX, FullTurnIsIdentity) {
  constexpr float kTwoPi = 6.28318530717958647692f;
  const std::vector<ScoredAtom> atoms = {{1.0f, 2.0f, 3.0f, 1.0f, 0}};

  const std::vector<ScoredAtom> rotated = RotateAboutX(atoms, kTwoPi);
  EXPECT_NEAR(rotated[0].x, atoms[0].x, 1e-5);
  EXPECT_NEAR(rotated[0].y, atoms[0].y, 1e-5);
  EXPECT_NEAR(rotated[0].z, atoms[0].z, 1e-5);
}

TEST(BestRotationScore, FindsKnownRelativeAngle) {
  // `fixed` has one off-axis atom at y=1.5. `to_rotate` has one off-axis
  // atom that, before any search rotation, sits 90 degrees away (at
  // z=1.5). The search should discover that rotating `to_rotate` back by
  // -90 degrees (i.e. finding theta near +90 degrees, since RotateAboutX's
  // sign convention takes y toward z as theta increases) aligns the two
  // off-axis atoms and gives the maximum possible score.
  const std::vector<ScoredAtom> fixed = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.0f, 1.5f, 0.0f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> to_rotate = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.0f, 0.0f, 1.5f, 1.0f, 0},
  };

  const shape_overlap::RotationSearchResult result =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false);

  // The best achievable score is exactly Score(fixed, fixed) - a perfect
  // alignment of to_rotate onto fixed's geometry.
  const double best_possible = shape_overlap::Score(fixed, fixed, false);
  EXPECT_NEAR(result.score, best_possible, 1e-3);
}

TEST(BestRotationScore, NeverWorseThanNoRotation) {
  const std::vector<ScoredAtom> fixed = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.3f, 0.2f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> to_rotate = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, -0.1f, 0.4f, 1.0f, 0},
  };

  const double score_no_rotation =
      shape_overlap::Score(fixed, to_rotate, /*restrict_by_type=*/false);
  const shape_overlap::RotationSearchResult result =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false);

  EXPECT_GE(result.score, score_no_rotation);
}

TEST(BestRotationScore, DefaultAxisToleranceMatchesExhaustiveNoSplit) {
  // With the default (tight) axis tolerance, splitting to_rotate into
  // near-axis/off-axis atoms should not change the result at all relative
  // to a search that never splits anything - the anchor atoms (at the
  // origin and on the X axis) are the only ones within the default
  // tolerance, and they are genuinely fixed points of RotateAboutX, so
  // this is an exactness check, not an approximation check.
  const std::vector<ScoredAtom> fixed = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.3f, 1.1f, -0.4f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> to_rotate = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.0f, -0.6f, 0.8f, 1.0f, 0},
  };

  // axis_tolerance = 0 disables the split entirely (no atom's radius^2 can
  // be <= 0 unless it is exactly on the axis to float precision) - use
  // this as the "no split at all" reference.
  const shape_overlap::RotationSearchResult with_default =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false);
  const shape_overlap::RotationSearchResult with_no_tolerance = BestRotationScore(
      fixed, to_rotate, /*restrict_by_type=*/false, shape_overlap::kDefaultAlpha, 36,
      10, /*axis_tolerance=*/0.0f);

  EXPECT_NEAR(with_default.score, with_no_tolerance.score, 1e-4);
}

TEST(BestRotationScore, WideningAxisToleranceStillFindsReasonableScore) {
  // An atom genuinely close to (but not exactly on) the axis, pulled out
  // by a widened tolerance, should still give a score close to the exact
  // answer - not exact (this is the documented approximation case), but
  // not wildly wrong either.
  const std::vector<ScoredAtom> fixed = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.3f, 1.1f, -0.4f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> to_rotate = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.05f, 0.0f, 1.0f, 0},  // close to, but not exactly on, the axis.
      {2.0f, -0.6f, 0.8f, 1.0f, 0},
  };

  const shape_overlap::RotationSearchResult exact =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false,
                        shape_overlap::kDefaultAlpha, 36, 10, /*axis_tolerance=*/0.0f);
  const shape_overlap::RotationSearchResult approx =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false,
                        shape_overlap::kDefaultAlpha, 36, 10, /*axis_tolerance=*/0.1f);

  // Should be close (the whole point of a small tolerance), but this is
  // deliberately not an exact-match assertion - that would defeat the
  // purpose of documenting this as an approximation.
  EXPECT_NEAR(exact.score, approx.score, 0.05);
}

TEST(BestRotationScore, HugeMaxDxMatchesExhaustiveNoWindow) {
  // A huge max_dx disables the x-sorted windowing entirely (every pair is
  // always in-window), so this should reproduce the same result as the
  // default - this molecule's x-extent is small, so the default max_dx
  // already does not window anything away here either, giving a sanity
  // check that sorting by x and windowing at all did not change the
  // answer versus the pre-existing unsorted/unwindowed code path.
  const std::vector<ScoredAtom> fixed = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.3f, 1.1f, -0.4f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> to_rotate = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.0f, -0.6f, 0.8f, 1.0f, 0},
  };

  const shape_overlap::RotationSearchResult with_default =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false);
  const shape_overlap::RotationSearchResult with_huge_max_dx = BestRotationScore(
      fixed, to_rotate, /*restrict_by_type=*/false, shape_overlap::kDefaultAlpha, 36,
      10, shape_overlap::kDefaultAxisTolerance, /*max_dx=*/1000.0f);

  EXPECT_NEAR(with_default.score, with_huge_max_dx.score, 1e-4);
}

TEST(BestRotationScore, TightMaxDxExcludesFarAtomWithoutChangingAnswerMuch) {
  // `fixed` and `to_rotate` each have one off-axis atom far enough away in
  // x from everything in the other set that a tight max_dx should exclude
  // every pair involving it, while barely moving the total score (its true
  // contribution was already negligible at that x-separation).
  const std::vector<ScoredAtom> fixed = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.0f, 1.0f, 0.0f, 1.0f, 0},
      {50.0f, 2.0f, 0.0f, 1.0f, 0},  // far outlier along x.
  };
  const std::vector<ScoredAtom> to_rotate = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.1f, 0.0f, 1.0f, 1.0f, 0},
  };

  const shape_overlap::RotationSearchResult exact = BestRotationScore(
      fixed, to_rotate, /*restrict_by_type=*/false, shape_overlap::kDefaultAlpha, 36,
      10, shape_overlap::kDefaultAxisTolerance, /*max_dx=*/1000.0f);
  const shape_overlap::RotationSearchResult windowed =
      BestRotationScore(fixed, to_rotate, /*restrict_by_type=*/false);

  EXPECT_NEAR(exact.score, windowed.score, 1e-4);
}

using shape_overlap::UpperBoundRotationScore;

// Random-ish but fixed point sets, reused across the bound tests below so
// each test's intent (never below true score, no false negatives) stands
// on its own without needing a random-number generator in the test.
std::vector<ScoredAtom>
SampleMolecule(float x_offset) {
  return {
      {x_offset + 0.0f, 0.0f, 0.0f, 1.0f, 0},
      {x_offset + 1.3f, 0.6f, 0.2f, 1.0f, 0},
      {x_offset + 2.1f, -0.4f, 0.9f, 1.0f, 0},
      {x_offset + 1.0f, 0.1f, -0.7f, 1.0f, 0},
  };
}

TEST(UpperBoundRotationScore, NeverBelowTrueBestRotationScore) {
  const std::vector<ScoredAtom> a = SampleMolecule(0.0f);
  const std::vector<ScoredAtom> b = SampleMolecule(0.4f);

  const double bound = UpperBoundRotationScore(a, b, /*restrict_by_type=*/false);
  const double true_best =
      BestRotationScore(a, b, /*restrict_by_type=*/false).score;

  EXPECT_GE(bound, true_best);
}

TEST(UpperBoundRotationScore, NeverBelowTrueBestRotationScoreDifferentShapes) {
  // A second, differently-shaped pair, so the "never below" property isn't
  // just verified on one coincidentally-favourable geometry.
  const std::vector<ScoredAtom> a = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {3.0f, 2.5f, 0.0f, 1.0f, 0},
      {4.5f, 0.0f, 2.5f, 1.0f, 0},
  };
  const std::vector<ScoredAtom> b = {
      {0.0f, 0.0f, 0.0f, 1.0f, 0},
      {1.469f, 0.0f, 0.0f, 1.0f, 0},
      {2.8f, 1.1f, -0.9f, 1.0f, 0},
  };

  const double bound = UpperBoundRotationScore(a, b, /*restrict_by_type=*/false);
  const double true_best =
      BestRotationScore(a, b, /*restrict_by_type=*/false).score;

  EXPECT_GE(bound, true_best);
}

TEST(UpperBoundRotationScore, EqualsScoreWhenBothSetsAreOnTheAxis) {
  // With every atom's y=z=0, radial distance is 0 for everyone, so the
  // bound's (dx, dr) distance collapses to the ordinary 3D distance - the
  // bound and the unrotated score should agree exactly in this case, and
  // rotation can't change anything either (nothing to rotate away from
  // the axis).
  const std::vector<ScoredAtom> a = {{0.0f, 0.0f, 0.0f, 1.0f, 0},
                                     {1.469f, 0.0f, 0.0f, 1.0f, 0}};
  const std::vector<ScoredAtom> b = {{0.0f, 0.0f, 0.0f, 1.0f, 0},
                                     {1.2f, 0.0f, 0.0f, 1.0f, 0}};

  const double bound = UpperBoundRotationScore(a, b, /*restrict_by_type=*/false);
  const double plain_score = shape_overlap::Score(a, b, /*restrict_by_type=*/false);

  EXPECT_NEAR(bound, plain_score, 1e-6);
}

using shape_overlap::TypeTanimoto;

TEST(TypeTanimoto, IdenticalSetsScoreOne) {
  const std::vector<uint32_t> a = {1, 3, 5};
  EXPECT_NEAR(TypeTanimoto(a, a), 1.0, 1e-9);
}

TEST(TypeTanimoto, DisjointSetsScoreZero) {
  const std::vector<uint32_t> a = {1, 2, 3};
  const std::vector<uint32_t> b = {4, 5, 6};
  EXPECT_NEAR(TypeTanimoto(a, b), 0.0, 1e-9);
}

TEST(TypeTanimoto, PartialOverlapMatchesHandComputedValue) {
  const std::vector<uint32_t> a = {1, 2, 3, 4};
  const std::vector<uint32_t> b = {3, 4, 5, 6};
  // intersection {3,4} size 2, union {1,2,3,4,5,6} size 6 -> 2/6.
  EXPECT_NEAR(TypeTanimoto(a, b), 2.0 / 6.0, 1e-9);
}

TEST(TypeTanimoto, EmptySetsScoreZeroNotNan) {
  const std::vector<uint32_t> empty;
  EXPECT_NEAR(TypeTanimoto(empty, empty), 0.0, 1e-9);
  const std::vector<uint32_t> a = {1, 2};
  EXPECT_NEAR(TypeTanimoto(empty, a), 0.0, 1e-9);
}

using shape_overlap::ElectrostaticSimilarity;

// Atoms must be sorted by x for ElectrostaticSimilarity (same contract as
// ScoreSortedByX) - a small helper so every test below doesn't repeat it.
std::vector<ScoredAtom>
SortedByX(std::vector<ScoredAtom> atoms) {
  std::sort(atoms.begin(), atoms.end(),
            [](const ScoredAtom& p, const ScoredAtom& q) { return p.x < q.x; });
  return atoms;
}

TEST(ElectrostaticSimilarity, IdenticalChargeDistributionScoresOne) {
  const std::vector<ScoredAtom> a = SortedByX({
      {0.0f, 0.0f, 0.0f, 0.3f, 0},
      {1.4f, 0.0f, 0.0f, -0.3f, 0},
      {2.0f, 1.0f, 0.0f, 0.1f, 0},
  });

  EXPECT_NEAR(ElectrostaticSimilarity(a, a), 1.0, 1e-6);
}

TEST(ElectrostaticSimilarity, FlippingEveryChargeSignScoresMinusOne) {
  const std::vector<ScoredAtom> a = SortedByX({
      {0.0f, 0.0f, 0.0f, 0.3f, 0},
      {1.4f, 0.0f, 0.0f, -0.3f, 0},
      {2.0f, 1.0f, 0.0f, 0.1f, 0},
  });
  std::vector<ScoredAtom> b = a;
  for (ScoredAtom& atom : b) {
    atom.weight = -atom.weight;
  }

  // Same positions, every charge negated - Score(a, b) is then exactly
  // -Score(a, a), so the ratio is exactly -1.
  EXPECT_NEAR(ElectrostaticSimilarity(a, b), -1.0, 1e-6);
}

TEST(ElectrostaticSimilarity, UncorrelatedFarApartSetsScoreNearZero) {
  // Two charge sets placed far enough apart (relative to the electrostatic
  // decay length scale) that their cross term is negligible, so the ratio
  // should be close to zero - not exactly zero, since Score(a,b) is never
  // exactly 0 for a Gaussian kernel at finite separation, but small.
  const std::vector<ScoredAtom> a = SortedByX({
      {0.0f, 0.0f, 0.0f, 0.3f, 0},
      {1.4f, 0.0f, 0.0f, -0.3f, 0},
  });
  const std::vector<ScoredAtom> b = SortedByX({
      {50.0f, 0.0f, 0.0f, 0.2f, 0},
      {51.4f, 0.0f, 0.0f, -0.2f, 0},
  });

  EXPECT_NEAR(ElectrostaticSimilarity(a, b), 0.0, 1e-3);
}

TEST(ElectrostaticSimilarity, StaysWithinUnitRangeOnRealisticGeometry) {
  // A geometry wide enough that electrostatic windowing (max_dx) actually
  // trims some pairs, to confirm the defensive clamp keeps the result in
  // [-1, 1] even though windowing alone does not give the exact Cauchy-
  // Schwarz guarantee the unwindowed formula has (see this function's doc
  // comment in shape_overlap_lib.h).
  const std::vector<ScoredAtom> a = SortedByX({
      {0.0f, 0.0f, 0.0f, 0.4f, 0},
      {1.5f, 0.3f, 0.0f, -0.2f, 0},
      {3.0f, -0.2f, 0.4f, 0.1f, 0},
      {8.0f, 0.1f, -0.3f, -0.3f, 0},
  });
  const std::vector<ScoredAtom> b = SortedByX({
      {0.1f, 0.0f, 0.1f, 0.35f, 0},
      {1.6f, 0.2f, 0.0f, -0.25f, 0},
      {3.2f, -0.1f, 0.3f, 0.05f, 0},
      {7.8f, 0.0f, -0.2f, -0.15f, 0},
  });

  const double sim = ElectrostaticSimilarity(a, b);
  EXPECT_GE(sim, -1.0);
  EXPECT_LE(sim, 1.0);
}

TEST(ElectrostaticSimilarity, EmptyOrNeutralSetScoresZeroNotNan) {
  const std::vector<ScoredAtom> empty;
  const std::vector<ScoredAtom> neutral = SortedByX({
      {0.0f, 0.0f, 0.0f, 0.0f, 0},
      {1.4f, 0.0f, 0.0f, 0.0f, 0},
  });
  const std::vector<ScoredAtom> charged = SortedByX({
      {0.0f, 0.0f, 0.0f, 0.3f, 0},
      {1.4f, 0.0f, 0.0f, -0.3f, 0},
  });

  EXPECT_NEAR(ElectrostaticSimilarity(empty, empty), 0.0, 1e-9);
  EXPECT_NEAR(ElectrostaticSimilarity(neutral, charged), 0.0, 1e-9);
}

}  // namespace
