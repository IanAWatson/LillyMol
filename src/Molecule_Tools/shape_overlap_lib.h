// Pairwise atom-atom Gaussian overlap scoring.
//
// Computes a ROCS-style similarity approximation between two sets of
// already-positioned atoms (coordinates assumed to be in a common,
// previously-aligned frame - this does not do any alignment itself). Scoring
// is a plain pairwise sum of Gaussian overlaps:
//
//   score(A, B) = sum_i sum_j w_i * w_j * exp(-alpha * |r_i - r_j|^2)
//
// summed over every atom i in A, atom j in B, optionally restricted to
// pairs where type(i) == type(j). This is the standard simplification used
// by most non-OpenEye reimplementations of shape similarity - it overcounts
// regions where 3+ atoms overlap simultaneously (the true union volume is
// not the sum of pairwise overlaps), but that effect is small for sparse
// heavy-atom molecules, and the formula is cheap, simple, and easy to
// restrict by atom type.
//
// The same formula, unchanged, also serves as an ELECTROSTATIC overlap
// score when `weight` is populated with each atom's signed partial charge
// instead of a steric proxy - see ElectrostaticSimilarity below. Nothing
// about Score()/ScoreSortedByX()/BestRotationScore() is shape-specific:
// `weight` has always been a free per-atom float, and exp(-alpha*d^2) is a
// valid kernel regardless of what the weights mean physically.
#ifndef MOLECULE_TOOLS_SHAPE_OVERLAP_LIB_H_
#define MOLECULE_TOOLS_SHAPE_OVERLAP_LIB_H_

#include <cstdint>
#include <vector>

namespace shape_overlap {

// One atom's contribution to the overlap sum: a 3D position, a per-atom
// weight (w_i above - e.g. 1.0 for an unweighted sum, or some atomic-volume
// proxy), and an atom type (used only if `restrict_by_type` is set in
// Score() below; 0 is a fine default when atom typing is not being used).
struct ScoredAtom {
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;
  float weight = 1.0f;
  uint32_t atom_type = 0;
};

// Gaussian decay constant (`alpha` above). Larger values make the overlap
// term fall off more sharply with distance - 2.0 is OpenEye ROCS's
// published default (chosen so a single atom's self-overlap, |r_i-r_j|=0,
// integrates to approximately that atom's own volume under the Gaussian
// volume model) and is a reasonable starting default here too, though
// nothing in this implementation depends on that specific value.
inline constexpr float kDefaultAlpha = 2.0f;

// Sum of pairwise Gaussian overlaps between every atom in `a` and every
// atom in `b`, per the formula above. If `restrict_by_type` is true, only
// atom pairs with equal `atom_type` contribute - every other pair is
// skipped entirely (not scored as zero overlap, simply never evaluated).
double Score(const std::vector<ScoredAtom>& a, const std::vector<ScoredAtom>& b,
             bool restrict_by_type, float alpha = kDefaultAlpha);

// Rotates every atom in `atoms` about the X axis by `theta_radians` (x
// unchanged; y' = y*cos(theta) - z*sin(theta), z' = y*sin(theta) +
// z*cos(theta)) and returns the rotated copy. Used when an anchor frame
// only fixes 2 points (e.g. a primary amine: N at the origin, its one
// carbon substituent along +X) and one rotational degree of freedom about
// that shared axis remains undetermined - unlike a 3-point anchor (e.g. a
// carboxylic acid), where the frame is already fully determined and no
// rotation search is needed at all.
std::vector<ScoredAtom> RotateAboutX(const std::vector<ScoredAtom>& atoms,
                                     float theta_radians);

// Default maximum |x_i - x_j| (same units as atom coordinates) beyond which
// ScoreSortedByX() below skips a pair without evaluating it - also the
// default for BestRotationScore's `max_dx` parameter. Rotation about the X
// axis never changes any atom's x coordinate (see RotateAboutX above), so
// for ANY trial angle the true 3D distance between two atoms is always at
// least |x_i - x_j| (it is one leg of the full 3D distance; rotation can at
// best bring y/z into perfect alignment, never reduce the x contribution).
// Once |x_i - x_j| alone is large enough that exp(-alpha * (x_i-x_j)^2) is
// already negligible, no rotation can ever make that pair's contribution
// non-negligible either, so the pair is safe to skip outright. This default
// corresponds to exp(-alpha * max_dx^2) ~= 1e-6 at the default alpha (2.0) -
// the two are coupled, so widen `max_dx` if alpha is lowered materially (a
// smaller alpha decays more slowly with distance) and vice versa. Verified
// numerically on real aligned reagent data: at this default, a real aligned
// amine dataset kept well under half of all naively-enumerated atom pairs
// (a genuine, large reduction - unlike the near-axis tolerance idea above,
// see BestRotationScore's doc comment) while changing scores by a
// relative amount far below what matters for a similarity measure that is
// already a pairwise-Gaussian-sum approximation to begin with.
inline constexpr float kDefaultMaxDx = 2.6f;

// Like Score(), but `a` and `b` must already be sorted in ascending x
// order (sorting is the caller's responsibility, not done here, so that a
// caller comparing the same atoms against many rotations/partners - e.g.
// BestRotationScore trying ~46 trial angles of the same underlying atom set
// - can sort once and reuse that order rather than re-sorting on every
// call). Any pair with |a_i.x - b_j.x| > max_dx is skipped without being
// evaluated at all - not scored as zero, simply never visited - since such
// a pair's true contribution is already negligible regardless of y/z (see
// kDefaultMaxDx's reasoning above). This replaces plain Score()'s
// unconditional O(|a|*|b|) pair enumeration with O(|a|+|b|) work to locate
// each atom's in-range window via two monotonically-advancing pointers
// (valid because both inputs are sorted and max_dx is constant), plus
// scoring work only for the pairs that window actually contains.
//
// A very large `max_dx` (larger than any plausible x-extent) recovers
// Score()'s exact result - this function is a windowed, otherwise
// identical, re-expression of Score(), not an independent approximation.
double ScoreSortedByX(const std::vector<ScoredAtom>& a, const std::vector<ScoredAtom>& b,
                      bool restrict_by_type, float alpha = kDefaultAlpha,
                      float max_dx = kDefaultMaxDx);

struct RotationSearchResult {
  double score = 0.0;
  float theta_radians = 0.0f;
};

// Default tolerance (distance from the X axis, in the same length units as
// atom coordinates) for the near-axis speedup in BestRotationScore: an
// atom of `to_rotate` within this distance of the axis is treated as a
// fixed point of the rotation (see BestRotationScore's doc comment for
// why) rather than being re-rotated and re-scored at every trial angle.
// The default is tight enough to be, in practice, an exact optimization
// rather than an approximation - it only captures atoms that coincide with
// the anchor atoms themselves (exactly on the axis by construction of the
// alignment), not genuinely off-axis atoms that merely happen to be close.
// Molecular shape similarity is already an approximate notion (see Score's
// own pairwise-Gaussian-sum approximation), so a caller is free to widen
// this via BestRotationScore's `axis_tolerance` parameter to trade a small,
// bounded scoring error for a bigger speedup on molecules with more
// near-axis atoms - there is no requirement to stay at the exact default.
inline constexpr float kDefaultAxisTolerance = 1e-4f;

// Best Score() between `fixed` and `to_rotate`, searching over rotation of
// `to_rotate` about the X axis (via RotateAboutX). `fixed` is never
// rotated - only the relative angle between the two atom sets matters, so
// rotating one side is sufficient to search the full relative-angle space.
//
// Search is coarse-then-refine, not a single fine-grained scan, since this
// runs once per conformer pair and conformer pairs multiply quickly across
// a reagent-pair comparison: `n_coarse` steps spanning the full circle,
// then `n_refine` further steps spanning one coarse step's width, centred
// on the best coarse angle.
//
// Atoms of `to_rotate` within `axis_tolerance` of the X axis are split out
// and scored against `fixed` exactly once, outside the per-angle search
// loop, rather than being re-rotated and re-scored at every trial angle -
// RotateAboutX leaves a point at (x, 0, 0) completely unmoved for any
// angle, so this changes nothing when `axis_tolerance` is small enough
// that the atoms it captures are, for practical purposes, exactly on the
// axis (verified: an atom with radius r from the axis has a maximum
// possible rotational displacement of 2r, so its contribution to the
// total can vary by roughly that much - keep `axis_tolerance` small
// relative to the Gaussian decay length scale, 1/sqrt(alpha), for this to
// stay a good approximation). This does not change the number of
// Score()-equivalent evaluations (`fixed` is still scored against the
// off-axis subset at every angle) but each of those evaluations is
// cheaper when there are fewer off-axis atoms to rotate and score.
//
// LESSON LEARNED (keep this in mind before tuning axis_tolerance up from
// the default expecting a real speedup): real, already-aligned reagents
// do not have a gradual population of atoms near the axis. The anchor
// atoms sit exactly on it (radius ~0), and the next atom out is a real
// bonded substituent at a normal bond length (~1.4-1.5 Angstrom) - there
// is a hard gap in between with essentially no atoms in it (confirmed by
// inspecting the radius histogram of a real aligned reagent set: ~1000
// atoms at r~0.0, ~1000 atoms at r~1.4, single digits everywhere in
// between). Practical consequence: raising axis_tolerance anywhere below
// that gap (e.g. up to ~1.3) buys nothing beyond what the tight default
// already captures (still just the 2 anchor atoms), and raising it past
// the gap starts pulling in real, chemically meaningful substituent
// atoms, trading a large approximation error for only a small speedup
// (measured on a 200-reagent amine set: axis_tolerance=1.5 gave ~9%
// faster but shifted scores by a mean of ~0.74 and a max of ~6.5, on
// scores typically in the 3-50 range - not a good trade). This parameter
// is correct and exact at its default, and is exposed for cases where a
// dataset's geometry might differ, but do not expect it to be a useful
// lever for speed on typical reagent-anchored data - look at pruning
// whole pairs/conformer-pairs before real scoring instead (heavy atom
// count, ring count, the rotation upper bound, atom-type Tanimoto - see
// reagent_shape_similarity.cc's -F options), which is where the large,
// real wins actually are.
//
// `max_dx` (see kDefaultMaxDx above) enables the same x-sorted windowing as
// ScoreSortedByX() for every Score() call this search makes - including
// every trial angle, not just the unrotated case. That is sound, not just
// convenient: RotateAboutX never changes any atom's x coordinate, so
// `to_rotate`'s sort-by-x order (and therefore every atom's in-range
// window against `fixed`) is identical before rotation, after rotation by
// any theta, and after every other theta too - rotation only ever moves an
// atom's y/z. So `off_axis` is sorted by x exactly once here, up front,
// and that one ordering is reused at every trial angle, rather than
// resorting ~(n_coarse + n_refine) times for no reason. Pass a `max_dx`
// larger than any plausible x-extent to disable this windowing and recover
// the exact unwindowed search (same caveat as ScoreSortedByX).
RotationSearchResult BestRotationScore(const std::vector<ScoredAtom>& fixed,
                                       const std::vector<ScoredAtom>& to_rotate,
                                       bool restrict_by_type,
                                       float alpha = kDefaultAlpha,
                                       int n_coarse = 36, int n_refine = 10,
                                       float axis_tolerance = kDefaultAxisTolerance,
                                       float max_dx = kDefaultMaxDx);

// A cheap, rigorous UPPER BOUND on BestRotationScore(a, b, ...) - never
// smaller than the true best-rotation score, for any input, so it is safe
// to skip the expensive search whenever this bound already falls below a
// "not worth checking" threshold: no rotation could have scored higher
// than what was already ruled out.
//
// Derivation: rotation about the shared X axis changes each atom's y/z
// only by rotating them together (same radius from the axis, different
// angle around it); x is always unchanged. Replacing each atom's (y, z)
// with (r, 0), where r = sqrt(y^2 + z^2) is its distance from the X axis,
// and scoring those projected points directly (no rotation at all) gives
// exactly the overlap two atoms would have if their angular positions
// around the axis were perfectly aligned - which is the best any rotation
// could ever achieve for that pair. Summing over all pairs therefore
// upper-bounds the true best-rotation total (verified numerically against
// an exhaustive rotation scan on random point sets before relying on it
// here). This costs exactly one ordinary Score() call - no search, no
// rotation - about 1/(n_coarse+n_refine) the cost of BestRotationScore.
double UpperBoundRotationScore(const std::vector<ScoredAtom>& a,
                               const std::vector<ScoredAtom>& b,
                               bool restrict_by_type, float alpha = kDefaultAlpha);

// Tanimoto similarity (|A intersect B| / |A union B|) between two sets of
// atom types, e.g. the distinct types present anywhere in two reagents -
// NOT a per-atom-pair quantity, so this does not bound Score()/
// BestRotationScore() in general: a low type-overlap reagent pair could
// still, in principle, score well through whichever types they DO share.
// The one exception is an exactly-empty intersection (return value 0.0):
// with restrict_by_type set, Score()/BestRotationScore() can only ever be
// exactly 0 in that case, since no atom pair could ever match type - that
// special case is rigorous and worth checking unconditionally; a Tanimoto
// threshold above 0 is a heuristic pre-filter, not a bound.
//
// `a` and `b` must already be sorted and de-duplicated.
double TypeTanimoto(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b);

// Gaussian decay constant for ELECTROSTATIC similarity (see
// ElectrostaticSimilarity below) - the `alpha` of Score()'s formula, but
// with its own, much smaller, default than kDefaultAlpha. Electrostatic
// (Coulomb-like) interaction between two partial charges falls off far
// more slowly with distance than steric/shape overlap does, so reusing
// kDefaultAlpha here would make the Gaussian decay essentially irrelevant
// at any chemically meaningful separation; a smaller alpha keeps the
// Gaussian's effective range - where exp(-alpha*d^2) is still non-
// negligible - out to several Angstrom rather than just one bond length.
// Not derived from first principles (a true 1/d Coulomb term has no
// Gaussian decay at all) - this is a deliberately soft, ROCS-style
// pragmatic choice (same spirit as shape's own alpha=2.0 default), meant
// to be re-tuned against real data before being trusted at scale, same as
// kDefaultAlpha/kDefaultMaxDx were.
inline constexpr float kDefaultElectrostaticAlpha = 0.3f;

// Default max_dx (see kDefaultMaxDx's reasoning) for electrostatic
// scoring - wider than kDefaultMaxDx to match the wider effective range of
// kDefaultElectrostaticAlpha; the two are coupled in exactly the same way
// kDefaultAlpha and kDefaultMaxDx are, just at electrostatic's own, larger
// length scale. Verified numerically on real aligned amine data at
// alpha=kDefaultElectrostaticAlpha: this default's mean pairwise
// similarity across an all-pairs sample matched the fully unwindowed
// (max_dx effectively infinite) result to 6 decimal places, while
// kDefaultMaxDx (shape's narrower default, 2.6) was measurably too tight
// here - about 1.6% relative error versus the unwindowed answer -
// confirming electrostatics genuinely needs its own, wider cutoff rather
// than reusing shape's.
inline constexpr float kDefaultElectrostaticMaxDx = 6.0f;

// Carbo/Hodgkin-style normalized electrostatic similarity between two
// atom sets whose `weight` fields hold signed partial charges (e.g.
// Gasteiger charges) rather than a steric proxy:
//
//   sim(A, B) = Score(A, B) / sqrt(Score(A, A) * Score(B, B))
//
// Unlike shape's Tanimoto-style normalization (appropriate because every
// term in a steric overlap sum is non-negative), charge products w_i*w_j
// can be negative, so the result is intended to range over [-1, +1]: +1
// means identical charge distributions, -1 means exactly anti-correlated
// (e.g. every charge flipped in sign at the same positions), 0 means
// uncorrelated.
//
// For the exact, UNWINDOWED formula (every atom pair summed, as plain
// Score() would do), that range is mathematically guaranteed, not just an
// empirical convention: exp(-alpha*d^2) is a positive-semi-definite
// (Gaussian/RBF) kernel, so Score(A, B) with weight = charge is literally
// an inner product <u_A, u_B> in that kernel's induced feature space -
// which makes Score(A, A) >= 0 always (it's ||u_A||^2) and the Cauchy-
// Schwarz inequality |Score(A, B)| <= sqrt(Score(A,A) * Score(B,B)) exact.
//
// This implementation uses ScoreSortedByX internally (same windowing as
// everywhere else in this library, with its own max_dx default - see
// kDefaultElectrostaticMaxDx), which is where that guarantee gets a little
// less clean: windowing zeroes out the Gram matrix outside an x-distance
// band, and a 0/1 band mask is not itself guaranteed positive-semi-
// definite, so the Hadamard product with it is not either - in principle,
// for atom sets whose x-extent is comparable to or larger than max_dx, the
// windowed ratio could fall fractionally outside [-1, 1] rather than
// landing exactly inside it, unlike the unwindowed formula's hard
// guarantee. In practice this is the same small, already-validated
// approximation ScoreSortedByX makes everywhere else (see kDefaultMaxDx's
// comment) - defensively clamped to [-1, 1] below so the returned value
// always stays in the range callers reasonably expect, rather than
// asserting a guarantee that windowing alone cannot strictly uphold.
// Passing a max_dx larger than any plausible x-extent recovers the exact,
// provably-bounded unwindowed case.
//
// Returns 0.0 if either Score(A, A) or Score(B, B) is exactly 0 (e.g. an
// empty or entirely-neutral atom set) - nothing meaningful to normalize by
// in that case.
//
// `a` and `b` must already be sorted by x (same contract as
// ScoreSortedByX).
double ElectrostaticSimilarity(const std::vector<ScoredAtom>& a,
                               const std::vector<ScoredAtom>& b,
                               float alpha = kDefaultElectrostaticAlpha,
                               float max_dx = kDefaultElectrostaticMaxDx);

}  // namespace shape_overlap

#endif  // MOLECULE_TOOLS_SHAPE_OVERLAP_LIB_H_
