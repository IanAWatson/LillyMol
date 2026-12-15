#include "Molecule_Tools/shape_overlap_lib.h"

#include <algorithm>
#include <cmath>

namespace shape_overlap {

namespace {

// One pairwise Gaussian term, factored out since Score() and
// ScoreSortedByX() both need exactly this computation.
inline double
PairScore(const ScoredAtom& ai, const ScoredAtom& bj, float alpha) {
  const float dx = ai.x - bj.x;
  const float dy = ai.y - bj.y;
  const float dz = ai.z - bj.z;
  const float d2 = dx * dx + dy * dy + dz * dz;
  return static_cast<double>(ai.weight) * static_cast<double>(bj.weight) *
         std::exp(-alpha * d2);
}

}  // namespace

double
Score(const std::vector<ScoredAtom>& a, const std::vector<ScoredAtom>& b,
      bool restrict_by_type, float alpha) {
  double result = 0.0;

  for (const ScoredAtom& ai : a) {
    for (const ScoredAtom& bj : b) {
      if (restrict_by_type && ai.atom_type != bj.atom_type) {
        continue;
      }

      result += PairScore(ai, bj, alpha);
    }
  }

  return result;
}

double
ScoreSortedByX(const std::vector<ScoredAtom>& a, const std::vector<ScoredAtom>& b,
               bool restrict_by_type, float alpha, float max_dx) {
  double result = 0.0;

  // For each atom in `a` (ascending x), the set of `b` atoms within max_dx
  // of it (also ascending x) is a contiguous window that only ever slides
  // forward as we advance through `a` - both `lo`/`hi` are monotonically
  // non-decreasing, so the whole pass across `b` for every `a` is O(|a| +
  // |b|) total, not O(|a| * |b|).
  size_t lo = 0;
  size_t hi = 0;
  for (const ScoredAtom& ai : a) {
    while (lo < b.size() && b[lo].x < ai.x - max_dx) {
      ++lo;
    }
    if (hi < lo) {
      hi = lo;
    }
    while (hi < b.size() && b[hi].x <= ai.x + max_dx) {
      ++hi;
    }

    for (size_t j = lo; j < hi; ++j) {
      const ScoredAtom& bj = b[j];
      if (restrict_by_type && ai.atom_type != bj.atom_type) {
        continue;
      }
      result += PairScore(ai, bj, alpha);
    }
  }

  return result;
}

std::vector<ScoredAtom>
RotateAboutX(const std::vector<ScoredAtom>& atoms, float theta_radians) {
  const float cos_t = std::cos(theta_radians);
  const float sin_t = std::sin(theta_radians);

  std::vector<ScoredAtom> result(atoms);
  for (ScoredAtom& atom : result) {
    const float y = atom.y;
    const float z = atom.z;
    atom.y = y * cos_t - z * sin_t;
    atom.z = y * sin_t + z * cos_t;
  }

  return result;
}

RotationSearchResult
BestRotationScore(const std::vector<ScoredAtom>& fixed,
                  const std::vector<ScoredAtom>& to_rotate, bool restrict_by_type,
                  float alpha, int n_coarse, int n_refine, float axis_tolerance,
                  float max_dx) {
  constexpr float kTwoPi = 6.28318530717958647692f;

  // Split to_rotate into atoms close enough to the X axis that rotation
  // leaves them (for practical purposes) unmoved, and everything else.
  // RotateAboutX is the identity at (x, 0, 0) for every angle, so the
  // near-axis atoms' contribution against `fixed` is the same at every
  // trial angle - computed once here, outside the search loop, rather
  // than being recomputed (uselessly, when axis_tolerance is tight) or
  // approximately-recomputed (when axis_tolerance is deliberately widened)
  // ~(n_coarse + n_refine) times.
  const float tolerance2 = axis_tolerance * axis_tolerance;
  std::vector<ScoredAtom> near_axis;
  std::vector<ScoredAtom> off_axis;
  near_axis.reserve(to_rotate.size());
  off_axis.reserve(to_rotate.size());
  for (const ScoredAtom& atom : to_rotate) {
    if (atom.y * atom.y + atom.z * atom.z <= tolerance2) {
      near_axis.push_back(atom);
    } else {
      off_axis.push_back(atom);
    }
  }

  // Sort `fixed` (a copy - the caller's vector is never reordered) and
  // `off_axis` by x once, up front. RotateAboutX only ever changes y/z, so
  // off_axis's sort-by-x order is unaffected by rotation and stays valid
  // for every trial angle below - sorting once here, rather than inside
  // the loop or inside ScoreSortedByX, is what makes the windowing a cost
  // saving rather than just a cost shuffle.
  std::vector<ScoredAtom> fixed_sorted(fixed);
  std::sort(fixed_sorted.begin(), fixed_sorted.end(),
            [](const ScoredAtom& p, const ScoredAtom& q) { return p.x < q.x; });
  std::sort(off_axis.begin(), off_axis.end(),
            [](const ScoredAtom& p, const ScoredAtom& q) { return p.x < q.x; });

  // near_axis is small (only atoms within axis_tolerance of the axis - at
  // the default tolerance, just the anchor atoms) and is not itself
  // sorted by x, so it uses plain Score() rather than ScoreSortedByX(),
  // which requires sorted inputs - windowing would save essentially
  // nothing on a handful of atoms anyway.
  const double near_axis_score = Score(fixed_sorted, near_axis, restrict_by_type, alpha);

  RotationSearchResult best;
  best.theta_radians = 0.0f;
  best.score =
      near_axis_score + ScoreSortedByX(fixed_sorted, off_axis, restrict_by_type, alpha, max_dx);

  const float coarse_step = kTwoPi / static_cast<float>(n_coarse);
  for (int i = 1; i < n_coarse; ++i) {
    const float theta = coarse_step * static_cast<float>(i);
    const std::vector<ScoredAtom> rotated = RotateAboutX(off_axis, theta);
    const double score =
        near_axis_score + ScoreSortedByX(fixed_sorted, rotated, restrict_by_type, alpha, max_dx);
    if (score > best.score) {
      best.score = score;
      best.theta_radians = theta;
    }
  }

  if (n_refine <= 0) {
    return best;
  }

  // Refine within one coarse step's width, centred on the best coarse
  // angle found above.
  const float refine_start = best.theta_radians - coarse_step / 2.0f;
  const float refine_step = coarse_step / static_cast<float>(n_refine);
  for (int i = 0; i <= n_refine; ++i) {
    const float theta = refine_start + refine_step * static_cast<float>(i);
    const std::vector<ScoredAtom> rotated = RotateAboutX(off_axis, theta);
    const double score =
        near_axis_score + ScoreSortedByX(fixed_sorted, rotated, restrict_by_type, alpha, max_dx);
    if (score > best.score) {
      best.score = score;
      best.theta_radians = theta;
    }
  }

  return best;
}

double
UpperBoundRotationScore(const std::vector<ScoredAtom>& a, const std::vector<ScoredAtom>& b,
                        bool restrict_by_type, float alpha) {
  std::vector<float> radius_b(b.size());
  for (size_t j = 0; j < b.size(); ++j) {
    radius_b[j] = std::sqrt(b[j].y * b[j].y + b[j].z * b[j].z);
  }

  double result = 0.0;

  for (const ScoredAtom& ai : a) {
    const float ri = std::sqrt(ai.y * ai.y + ai.z * ai.z);
    for (size_t j = 0; j < b.size(); ++j) {
      const ScoredAtom& bj = b[j];
      if (restrict_by_type && ai.atom_type != bj.atom_type) {
        continue;
      }

      const float dx = ai.x - bj.x;
      const float dr = ri - radius_b[j];
      const float d2 = dx * dx + dr * dr;

      result += static_cast<double>(ai.weight) * static_cast<double>(bj.weight) *
                std::exp(-alpha * d2);
    }
  }

  return result;
}

double
TypeTanimoto(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
  size_t i = 0, j = 0, n_shared = 0;
  while (i < a.size() && j < b.size()) {
    if (a[i] == b[j]) {
      ++n_shared;
      ++i;
      ++j;
    } else if (a[i] < b[j]) {
      ++i;
    } else {
      ++j;
    }
  }

  const size_t n_union = a.size() + b.size() - n_shared;
  if (n_union == 0) {
    return 0.0;
  }
  return static_cast<double>(n_shared) / static_cast<double>(n_union);
}

double
ElectrostaticSimilarity(const std::vector<ScoredAtom>& a, const std::vector<ScoredAtom>& b,
                        float alpha, float max_dx) {
  const double score_ab = ScoreSortedByX(a, b, /*restrict_by_type=*/false, alpha, max_dx);
  const double score_aa = ScoreSortedByX(a, a, /*restrict_by_type=*/false, alpha, max_dx);
  const double score_bb = ScoreSortedByX(b, b, /*restrict_by_type=*/false, alpha, max_dx);

  if (score_aa <= 0.0 || score_bb <= 0.0) {
    return 0.0;
  }

  const double sim = score_ab / std::sqrt(score_aa * score_bb);
  // Windowing (see this function's doc comment) does not give the exact
  // Cauchy-Schwarz guarantee the unwindowed formula has - clamp defensively
  // rather than returning a value fractionally outside [-1, 1].
  if (sim > 1.0) {
    return 1.0;
  }
  if (sim < -1.0) {
    return -1.0;
  }
  return sim;
}

}  // namespace shape_overlap
