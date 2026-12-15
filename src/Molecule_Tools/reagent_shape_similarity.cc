// Pairwise 3D shape-overlap similarity between already-aligned reagents.
//
// Reads molecules whose 3D coordinates have already been placed into a
// common anchor frame (e.g. via align_molecule, matching a reactive group
// so a common atom sits at the origin and a common bond direction lies
// along a fixed axis - see docs/ or the reagent-similarity plan for the
// carboxylic acid case this was built for). This tool does NOT do any
// alignment itself - it assumes that has already happened, and simply
// scores every pair of input molecules via shape_overlap::Score (plain
// pairwise atom-atom Gaussian overlap sum, see Molecule_Tools/shape_overlap_lib.h).
//
// Each input record is normally its own "reagent" (no conformer ensembles
// assumed) - output is one nnbr::NearNeighbours record per input molecule,
// listing its overlap score against every other input molecule (or, with
// -M, only the top-scoring ones - see below), i.e. a full all-pairs
// comparison by default. This follows the same proto and text-printing
// convention already used by Utilities/General/grid_overlap.cc for a
// different, unrelated 3D-overlap tool.
//
// If -n is given, consecutive input records sharing the same name are
// instead treated as conformers of one reagent (at most -n of them kept,
// assumed sorted best-first e.g. by energy; extras are dropped with a
// warning) - conformers are assumed to appear consecutively in the input,
// nothing more elaborate is attempted. A reagent pair's score is then the
// best (maximum) score over every (conformer of A, conformer of B)
// combination, per the "best conformer pair" convention - see the
// reagent-similarity plan.
//
// -n controls how many conformers are read per reagent (an input-side
// filter). It does NOT limit how many neighbours end up in the output -
// that is controlled separately by -M, the max number of top-scoring
// neighbours kept per reagent in the written results (output-side filter).
// The two are independent and can be used together or separately.
//
// In both modes, output record names are guarded against accidental
// duplication (e.g. conformer-generation output whose names were never
// altered from the original reagent name): any name occurring more than
// once among the output records gets ".0", ".1", ... appended to every
// occurrence, with one warning to stderr per name that needed this.

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

#include "google/protobuf/text_format.h"

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/iwmisc/misc.h"
#include "Foundational/iwstring/iwstring.h"

#include "Molecule_Lib/atom_typing.h"
#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/standardise.h"

#include "Molecule_Tools/shape_overlap_lib.h"

#ifdef BUILD_BAZEL
#include "Utilities/GFP_Tools/nearneighbours.pb.h"
#else
#include "nearneighbours.pb.h"
#endif

namespace reagent_shape_similarity {

using std::cerr;

void
Usage(int rc) {
// clang-format off
#if defined(GIT_HASH) && defined(TODAY)
  cerr << __FILE__ << " compiled " << TODAY << " git hash " << GIT_HASH << '\n';
#else
  cerr << __FILE__ << " compiled " << __DATE__ << " " << __TIME__ << '\n';
#endif
  cerr << R"(Pairwise 3D shape-overlap similarity between already-aligned reagents.
Input molecules must already share a common 3D anchor frame (e.g. produced
by align_molecule against a reactive-group query) - this tool does no
alignment of its own, only scoring.
 -P <atype>     atom typing specification used to restrict overlap to
                same-type atom pairs (default: no restriction, score every
                heavy-atom pair regardless of type).
 -a <alpha>     Gaussian decay constant (default: 2.0, OpenEye ROCS's
                published default).
 -H             include explicit hydrogen atoms in the overlap sum
                (default: heavy atoms only).
 -n <n>         treat consecutive same-named input records as up to <n>
                conformers of one reagent (input-side filter: extras
                dropped, with a warning, assuming conformers are sorted
                best-first e.g. by energy); a reagent pair's score is the
                best score over all conformer-pair combinations. Default:
                every input record is its own reagent (no conformer
                grouping).
 -M <n>         keep only the <n> top-scoring neighbours per reagent in the
                output (output-side filter, independent of -n). Default:
                write every pairwise score (full all-pairs output).
 -r             the input anchor only fixes 2 points (e.g. a primary amine:
                N at the origin, its one carbon substituent along +X), so
                one rotational degree of freedom about the shared X axis
                remains undetermined - search over that rotation for the
                best-scoring relative angle for every conformer pair,
                instead of scoring the already-aligned coordinates as-is.
                Do not use this for anchors that already fix 3 points (e.g.
                a carboxylic acid's hydroxyl-O/carbonyl-C/carbonyl-O) -
                there is no free rotation left to search in that case.
 -F <n>         skip pairs whose heavy atom counts differ by more than <n>
                (cheap heuristic pre-filter, not a rigorous bound - default:
                no heavy-atom-count filtering).
 -F ring=<n>    skip pairs whose ring counts differ by more than <n>
                (same heuristic category as the heavy atom count filter).
 -F arom=<n>    skip pairs whose aromatic ring counts differ by more than
                <n>.
 -F bound=<x>   skip the expensive -r rotation search whenever a cheap,
                RIGOROUS upper bound on the best achievable rotated score
                already falls below <x> - no rotation could have scored
                higher, so the real search is never skipped incorrectly.
                Has no effect without -r (there is no search to skip
                otherwise). Default: no bound filtering (always run the
                real search).
 -F tanimoto=<x> only meaningful together with -P: skip pairs whose sets of
                distinct atom types have a Tanimoto similarity below <x>
                (heuristic, not a rigorous bound, except for the one case
                of zero overlap - see below). Default: no type-Tanimoto
                filtering.
 -F axis=<r>    only meaningful together with -r: atoms within <r> of the
                shared X axis are excluded from the per-angle rotation
                search (rotation leaves a point exactly on the axis
                unmoved, so this is exact at the default - see -a note
                below - and an increasingly loose approximation as <r>
                grows). Speeds up the rotation search without changing the
                number of trial angles. Default: the tight built-in
                tolerance (effectively exact: only the anchor atoms
                themselves qualify, not genuinely off-axis atoms that
                happen to be nearby).
                LESSON LEARNED: do not expect raising <r> to actually
                speed anything up on typical reagent data - real aligned
                reagents have a hard gap between "on axis" (the anchor
                atoms) and "a real bond length away" (the first real
                substituent, ~1.4-1.5 Angstrom out), with essentially no
                atoms in between. Raising <r> below that gap buys nothing
                beyond the default; raising it past the gap starts
                discarding real chemistry for only a small speed gain
                (measured: ~9% faster but score shifts of up to several
                units on a 200-reagent set). See shape_overlap_lib.h's
                BestRotationScore doc comment for the measured numbers.
                The other -F options (heavy atom count, bound, tanimoto)
                are where the real speed wins are, since they skip whole
                pairs rather than individual atoms within a pair.
 -F maxdx=<x>   skip individual ATOM PAIRS (not whole reagent pairs - see
                the other -F options for that) separated by more than <x>
                along the shared X axis, in every Score()/BestRotationScore
                call. Sound because rotation about X never changes any
                atom's x coordinate, so the true 3D distance between two
                atoms is always at least their |dx| - once that alone makes
                the Gaussian term negligible, no rotation could ever bring
                that pair back into relevance. UNLIKE -F axis= above, this
                IS a real speed lever on typical reagent data: real
                molecules have substantial X-extent relative to the default
                cutoff, so this windowing measurably cuts the number of
                atom pairs actually evaluated (see shape_overlap_lib.h's
                kDefaultMaxDx comment for measured numbers), with
                negligible effect on the resulting score. On by default
                (via the library default) rather than requiring -F to
                enable - use this option only to override the default
                cutoff, e.g. widen it if -a lowers alpha materially (a
                smaller alpha decays more slowly with distance, so the
                default cutoff would start discarding non-negligible
                pairs).
 -C <method>    also compute an ELECTROSTATIC similarity (Carbo/Hodgkin-
                style, range [-1, +1]: +1 identical charge distributions,
                -1 exactly anti-correlated, 0 uncorrelated - see
                shape_overlap::ElectrostaticSimilarity) using per-atom
                partial charges from <method>, written to the file given
                by -2 (required together with -C) as a second, complete
                nnbr::NearNeighbours file - same reagent names, same
                neighbour set and order per reagent as the -S shape-score
                file, but each neighbour's dist is the charge similarity
                instead. Kept as a separate file/separate NearNeighbours
                records, not a second field on the same Nbr, so every
                existing consumer of this proto (several other tools
                already read nnbr::Nbr/NearNeighbours) keeps working
                unchanged against either file on its own.
                Does NOT affect which neighbours are kept or their ranking
                - shape score (from -S) remains the sole ranking criterion;
                -2's values are reported for that SAME winning conformer
                pair (and, with -r, at the SAME rotation angle that
                maximized the shape score - not independently re-optimized
                for charge, so the two files describe one coherent
                relative pose per pair, not two unrelated ones).
                <method> is one of (case-insensitive):
                  gasteiger          - corrected historical LillyMol/SYBYL
                                       parameters.
                  gasteiger_rdkit    - RDKit-style hybridization parameters.
                  huckel
                  gasteiger_huckel
                  abraham
                Default: electrostatic similarity is not computed (-C not
                given). An unrecognised <method> is a fatal argument error.
                NOTE: the -F pre-filters above (heavy atom count, ring
                count, aromatic ring count, atom-type Tanimoto/empty-
                intersection) apply at the whole-reagent-pair level, before
                any per-conformer scoring - a pair skipped by one of those
                never gets EITHER a shape score or a charge similarity
                computed, even though none of those filters are actually
                about charge (type-based filters in particular have no
                rigorous bearing on charge similarity, unlike their
                relationship to -P's restrict_by_type shape scoring).
                NOTE: if partial charge calculation fails for a reagent
                (e.g. it contains an element the charge model does not
                support, such as boron) that reagent is dropped entirely -
                excluded from the output altogether, not just from charge
                similarity - with one warning to stderr. This avoids one
                unsupported molecule aborting an otherwise-large batch, and
                avoids a reagent with a shape score but no charge score
                against every other reagent.
 -X             strip explicit hydrogen atoms from every input molecule
                right after reading (Molecule::remove_explicit_hydrogens),
                before any other processing. Scoring already excludes
                explicit H by default (see -H), so this does not change
                results in the usual case - it only removes the wasted
                per-atom cost (atom typing, ring/aromaticity computation,
                memory) of carrying H atoms that were never going to be
                scored anyway. Combine with -H to also exclude H from
                scoring AND strip them from the molecule (the two are
                independent: -H controls what Score() sees, -X controls
                what the Molecule itself holds).
 -S <fname>     write results to <fname> as nnbr::NearNeighbours textproto,
                one record per reagent listing its score against every
                other reagent.
 -2 <fname>     write electrostatic similarity (shape_overlap::
                ElectrostaticSimilarity) to <fname>, same format and same
                reagent/neighbour structure as -S. Required if -C is
                given; rejected as a usage error if given without -C
                (there would be nothing to write).
 -v             verbose output.
)";
// clang-format on

  ::exit(rc);
}

// Parses a -C <method> argument into a lillymol::PartialChargeMethod,
// matching case-insensitively against the names documented in Usage()
// above. Returns false (leaving `method` unchanged) for anything that
// does not match one of them - callers should treat that as a fatal
// argument error, not silently fall back to a default, since an unknown
// method name is far more likely to be a typo than a deliberate choice.
bool
ParsePartialChargeMethod(const const_IWSubstring& s, lillymol::PartialChargeMethod& method) {
  if (s.matches_ignore_case("gasteiger")) {
    method = lillymol::PartialChargeMethod::kGasteiger;
  } else if (s.matches_ignore_case("gasteiger_rdkit")) {
    method = lillymol::PartialChargeMethod::kGasteigerRdkit;
  } else if (s.matches_ignore_case("huckel")) {
    method = lillymol::PartialChargeMethod::kHuckel;
  } else if (s.matches_ignore_case("gasteiger_huckel")) {
    method = lillymol::PartialChargeMethod::kGasteigerHuckel;
  } else if (s.matches_ignore_case("abraham")) {
    method = lillymol::PartialChargeMethod::kAbraham;
  } else {
    return false;
  }
  return true;
}

class Options {
  private:
    int _verbose = 0;

    Atom_Typing_Specification _atom_typing;
    bool _restrict_by_type = false;

    float _alpha = shape_overlap::kDefaultAlpha;

    bool _include_hydrogens = false;

    // 0 means "no conformer grouping" (-n not given) - every input record
    // is its own reagent. A positive value is the max conformers kept per
    // reagent when -n <n> is given.
    uint32_t _max_conformers = 0;

    // 0 means "write every neighbour" (-M not given). A positive value is
    // the max top-scoring neighbours kept per reagent in the output when
    // -M <n> is given - independent of _max_conformers.
    uint32_t _max_neighbours_output = 0;

    // Set by -r: the anchor only fixes 2 points, so a rotation search
    // about the shared X axis is needed for every conformer-pair score
    // (see shape_overlap::BestRotationScore). Default false: the anchor is
    // assumed to already fully determine the pose (e.g. a 3-point
    // carboxylic acid anchor), so conformer pairs are scored directly with
    // no search.
    bool _search_rotation = false;

    // 0 means "no heavy-atom-count filtering" - a positive value is the
    // max allowed |heavy atom count difference| before a pair is skipped
    // without being scored at all. Heuristic, not a rigorous bound: two
    // molecules can differ substantially in size yet still overlap well in
    // a local region, so this is a tunable, generous cutoff, not something
    // provably safe the way the cylindrical rotation bound below is.
    uint32_t _max_atom_count_diff = 0;

    // Same heuristic category as _max_atom_count_diff, for ring count and
    // aromatic ring count respectively. 0 means "no filtering" for each.
    uint32_t _max_ring_count_diff = 0;
    uint32_t _max_aromatic_ring_count_diff = 0;

    // If set (-F bound=<x>), skip the real BestRotationScore search
    // whenever shape_overlap::UpperBoundRotationScore already falls below
    // this threshold - a RIGOROUS filter (unlike the three heuristics
    // above): no rotation could ever have scored higher, so this never
    // discards a pair that the real search would have kept. Has no effect
    // unless -r is also given (there is no search to skip otherwise).
    // Negative means "no bound filtering" (the default).
    double _rotation_bound_threshold = -1.0;

    // If set (-F tanimoto=<x>), skip pairs whose sets of distinct atom
    // types (only meaningful together with -P) have a Tanimoto similarity
    // below <x>. Heuristic in general - a low type-set overlap does not
    // strictly rule out a good score, since type sets are aggregated over
    // the whole reagent, not pairwise-position-specific - EXCEPT for the
    // specific case of a completely empty intersection (zero shared
    // types), which is handled separately as a RIGOROUS, always-on check
    // in PairScore regardless of this threshold, since restrict_by_type
    // scoring can only ever produce 0 when no atom pair can match type.
    // Negative means "no heuristic Tanimoto filtering" (the default) - the
    // rigorous empty-intersection check still applies whenever -P is active.
    double _type_tanimoto_threshold = -1.0;

    // -F axis=<r>: passed through as BestRotationScore's axis_tolerance
    // parameter. Only meaningful together with -r. Negative means "use
    // shape_overlap::kDefaultAxisTolerance" (the library's own tight,
    // effectively-exact default) - this member only overrides that when
    // the user explicitly asks for a wider (approximate) tolerance.
    float _axis_tolerance = -1.0f;

    // -F maxdx=<x>: passed through as Score()/BestRotationScore's max_dx
    // parameter - atom pairs separated along X by more than this are
    // skipped without being scored, since rotation about X never reduces
    // |dx| (see shape_overlap::kDefaultMaxDx). Unlike axis_tolerance, this
    // one IS a real speed lever on typical reagent data (see the LESSON
    // LEARNED note on -F axis= below for the contrast) - it is on by
    // default (via the library default) rather than requiring -F to opt
    // in. Negative means "use shape_overlap::kDefaultMaxDx".
    float _max_dx = -1.0f;

    // Set by -X: strip explicit hydrogens from every input molecule right
    // after reading, before any other per-molecule processing (atom
    // typing, ring/aromaticity counts, scoring). Independent of
    // _include_hydrogens, which controls whether BuildScoredAtoms includes
    // H atoms in the overlap sum - -X changes what the Molecule itself
    // holds, not just what Score() sees.
    bool _strip_explicit_hydrogens = false;

    // Set by -C <method>: also compute shape_overlap::ElectrostaticSimilarity
    // for every scored pair, using per-atom partial charges from this
    // method. _compute_charge_similarity is the on/off switch (false means
    // -C was never given, and _charge_method is simply unused);
    // _charge_method only matters when that is true.
    bool _compute_charge_similarity = false;
    lillymol::PartialChargeMethod _charge_method = lillymol::PartialChargeMethod::kGasteiger;

    // Counts of how many pairs each filter stage skipped, reported with
    // -v - lets you see the real-world hit rate of each stage rather than
    // just trusting it's doing something.
    mutable uint64_t _skipped_by_atom_count = 0;
    mutable uint64_t _skipped_by_ring_count = 0;
    mutable uint64_t _skipped_by_aromatic_ring_count = 0;
    mutable uint64_t _skipped_by_rotation_bound = 0;
    mutable uint64_t _skipped_by_type_tanimoto = 0;
    mutable uint64_t _skipped_by_empty_type_intersection = 0;
    mutable uint64_t _pairs_scored = 0;

  public:
    int Initialise(Command_Line& cl);

    int verbose() const {
      return _verbose;
    }

    bool restrict_by_type() const {
      return _restrict_by_type;
    }

    float alpha() const {
      return _alpha;
    }

    bool include_hydrogens() const {
      return _include_hydrogens;
    }

    uint32_t max_conformers() const {
      return _max_conformers;
    }

    uint32_t max_neighbours_output() const {
      return _max_neighbours_output;
    }

    bool search_rotation() const {
      return _search_rotation;
    }

    uint32_t max_atom_count_diff() const {
      return _max_atom_count_diff;
    }

    uint32_t max_ring_count_diff() const {
      return _max_ring_count_diff;
    }

    uint32_t max_aromatic_ring_count_diff() const {
      return _max_aromatic_ring_count_diff;
    }

    double rotation_bound_threshold() const {
      return _rotation_bound_threshold;
    }

    double type_tanimoto_threshold() const {
      return _type_tanimoto_threshold;
    }

    float axis_tolerance() const {
      return _axis_tolerance >= 0.0f ? _axis_tolerance : shape_overlap::kDefaultAxisTolerance;
    }

    float max_dx() const {
      return _max_dx >= 0.0f ? _max_dx : shape_overlap::kDefaultMaxDx;
    }

    bool strip_explicit_hydrogens() const {
      return _strip_explicit_hydrogens;
    }

    bool compute_charge_similarity() const {
      return _compute_charge_similarity;
    }

    lillymol::PartialChargeMethod charge_method() const {
      return _charge_method;
    }

    void RecordSkippedByAtomCount() const {
      ++_skipped_by_atom_count;
    }
    void RecordSkippedByRingCount() const {
      ++_skipped_by_ring_count;
    }
    void RecordSkippedByAromaticRingCount() const {
      ++_skipped_by_aromatic_ring_count;
    }
    void RecordSkippedByRotationBound() const {
      ++_skipped_by_rotation_bound;
    }
    void RecordSkippedByTypeTanimoto() const {
      ++_skipped_by_type_tanimoto;
    }
    void RecordSkippedByEmptyTypeIntersection() const {
      ++_skipped_by_empty_type_intersection;
    }
    void RecordPairScored() const {
      ++_pairs_scored;
    }

    void ReportFilterStatistics(std::ostream& output) const;

    // Fills `atype` (one entry per atom in `m`) if atom typing is active;
    // otherwise `atype` is left untouched - returns false only on an actual
    // assignment failure, never because typing is simply not requested.
    bool AssignAtomTypesIfNeeded(Molecule& m, std::vector<uint32_t>& atype) const;
};

int
Options::Initialise(Command_Line& cl) {
  _verbose = cl.option_count('v');

  if (cl.option_present('P')) {
    const IWString p = cl.string_value('P');
    if (!_atom_typing.build(p)) {
      cerr << "Options::Initialise:cannot process atom typing '" << p << "'\n";
      return 0;
    }
    _restrict_by_type = true;
    if (_verbose) {
      cerr << "Overlap restricted to same-type atom pairs, typing '" << p << "'\n";
    }
  }

  if (cl.option_present('a')) {
    if (!cl.value('a', _alpha) || _alpha <= 0.0f) {
      cerr << "Options::Initialise:invalid Gaussian decay constant (-a)\n";
      return 0;
    }
    if (_verbose) {
      cerr << "Gaussian decay constant " << _alpha << '\n';
    }
  }

  if (cl.option_present('H')) {
    _include_hydrogens = true;
    if (_verbose) {
      cerr << "Explicit hydrogens included in overlap sum\n";
    }
  }

  if (cl.option_present('n')) {
    if (!cl.value('n', _max_conformers) || _max_conformers == 0) {
      cerr << "Options::Initialise:invalid max conformers per reagent (-n)\n";
      return 0;
    }
    if (_verbose) {
      cerr << "Consecutive same-named records grouped into reagents, up to "
           << _max_conformers << " conformers kept per reagent\n";
    }
  }

  if (cl.option_present('M')) {
    if (!cl.value('M', _max_neighbours_output) || _max_neighbours_output == 0) {
      cerr << "Options::Initialise:invalid max neighbours in output (-M)\n";
      return 0;
    }
    if (_verbose) {
      cerr << "Keeping only the top " << _max_neighbours_output
           << " neighbours per reagent in the output\n";
    }
  }

  if (cl.option_present('r')) {
    _search_rotation = true;
    if (_verbose) {
      cerr << "Searching rotation about the shared X axis for every conformer pair\n";
    }
  }

  if (cl.option_present('F')) {
    const_IWSubstring f;
    for (int i = 0; cl.value('F', f, i); ++i) {
      if (f.starts_with("ring=")) {
        f.remove_leading_chars(5);
        if (!f.numeric_value(_max_ring_count_diff)) {
          cerr << "Options::Initialise:invalid ring count filter '" << f << "'\n";
          return 0;
        }
        if (_verbose) {
          cerr << "Skipping pairs whose ring counts differ by more than "
               << _max_ring_count_diff << '\n';
        }
      } else if (f.starts_with("arom=")) {
        f.remove_leading_chars(5);
        if (!f.numeric_value(_max_aromatic_ring_count_diff)) {
          cerr << "Options::Initialise:invalid aromatic ring count filter '" << f
               << "'\n";
          return 0;
        }
        if (_verbose) {
          cerr << "Skipping pairs whose aromatic ring counts differ by more than "
               << _max_aromatic_ring_count_diff << '\n';
        }
      } else if (f.starts_with("bound=")) {
        f.remove_leading_chars(6);
        if (!f.numeric_value(_rotation_bound_threshold)) {
          cerr << "Options::Initialise:invalid rotation bound filter '" << f << "'\n";
          return 0;
        }
        if (_verbose) {
          cerr << "Skipping the rotation search whenever its upper bound is below "
               << _rotation_bound_threshold << '\n';
        }
      } else if (f.starts_with("tanimoto=")) {
        f.remove_leading_chars(9);
        if (!f.numeric_value(_type_tanimoto_threshold) ||
            _type_tanimoto_threshold < 0.0 || _type_tanimoto_threshold > 1.0) {
          cerr << "Options::Initialise:invalid atom-type Tanimoto filter '" << f
               << "'\n";
          return 0;
        }
        if (_verbose) {
          cerr << "Skipping pairs whose atom-type Tanimoto is below "
               << _type_tanimoto_threshold << '\n';
        }
      } else if (f.starts_with("axis=")) {
        f.remove_leading_chars(5);
        if (!f.numeric_value(_axis_tolerance) || _axis_tolerance < 0.0f) {
          cerr << "Options::Initialise:invalid axis tolerance filter '" << f << "'\n";
          return 0;
        }
        if (_verbose) {
          cerr << "Atoms within " << _axis_tolerance
               << " of the shared X axis excluded from the rotation search\n";
        }
      } else if (f.starts_with("maxdx=")) {
        f.remove_leading_chars(6);
        if (!f.numeric_value(_max_dx) || _max_dx < 0.0f) {
          cerr << "Options::Initialise:invalid max_dx filter '" << f << "'\n";
          return 0;
        }
        if (_verbose) {
          cerr << "Atom pairs separated by more than " << _max_dx
               << " along X are skipped without being scored\n";
        }
      } else if (!f.numeric_value(_max_atom_count_diff)) {
        cerr << "Options::Initialise:invalid heavy atom count filter '" << f << "'\n";
        return 0;
      } else if (_verbose) {
        cerr << "Skipping pairs whose heavy atom counts differ by more than "
             << _max_atom_count_diff << '\n';
      }
    }
  }

  if (cl.option_present('X')) {
    _strip_explicit_hydrogens = true;
    if (_verbose) {
      cerr << "Stripping explicit hydrogen atoms from every input molecule\n";
    }
  }

  if (cl.option_present('C')) {
    const IWString c = cl.string_value('C');
    if (!ParsePartialChargeMethod(c, _charge_method)) {
      cerr << "Options::Initialise:unrecognised partial charge method '" << c << "'\n";
      return 0;
    }
    _compute_charge_similarity = true;
    if (_verbose) {
      cerr << "Also computing electrostatic similarity using "
           << lillymol::PartialChargeMethodName(_charge_method) << " partial charges\n";
    }
  }

  return 1;
}

void
Options::ReportFilterStatistics(std::ostream& output) const {
  output << "Pre-filter results: " << _skipped_by_atom_count
         << " pairs skipped by heavy atom count, " << _skipped_by_ring_count
         << " by ring count, " << _skipped_by_aromatic_ring_count
         << " by aromatic ring count, " << _skipped_by_empty_type_intersection
         << " by empty atom-type intersection, " << _skipped_by_type_tanimoto
         << " by atom-type Tanimoto, " << _skipped_by_rotation_bound
         << " by the rotation upper bound, " << _pairs_scored
         << " pairs actually scored\n";
}

bool
Options::AssignAtomTypesIfNeeded(Molecule& m, std::vector<uint32_t>& atype) const {
  if (!_restrict_by_type) {
    return true;
  }

  atype.resize(m.natoms());
  // assign_atom_types is non-const because the pharmacophore type can carry
  // queries, hence the const_cast - matches the pattern used elsewhere in
  // this codebase (e.g. Molecule_Tools/atomic_distance_fingerprint.cc).
  return const_cast<Atom_Typing_Specification&>(_atom_typing)
      .assign_atom_types(m, atype.data()) != 0;
}

// Converts `m` into the ScoredAtom list the overlap scorer consumes,
// skipping explicit hydrogens unless `options.include_hydrogens()`. If
// `charge_result` is non-null (only when options.compute_charge_similarity()
// is set), it is filled in parallel with one ScoredAtom per atom also kept
// in `result` - same position, but `weight` holds that atom's partial
// charge (from options.charge_method()) instead of the constant 1.0 shape
// uses, for shape_overlap::ElectrostaticSimilarity to consume later. Built
// in the same atom loop as `result`, from the same molecule and the same
// H-skipping decision, so the two stay index-aligned by construction
// rather than relying on a second pass agreeing with the first.
//
// Returns false only for a genuinely fatal failure (atom typing). A
// charge-calculation failure (e.g. an element the partial-charge model
// does not support, such as boron - seen on real data) is NOT fatal: this
// still returns true, `result` is still filled in as normal, but
// `*charge_ok` (only touched when `charge_result` is non-null) is set to
// false and `charge_result` is left empty, so the caller can drop just
// this one reagent from charge-similarity consideration rather than
// aborting the whole run over one unsupported molecule.
bool
BuildScoredAtoms(Molecule& m, const Options& options,
                 std::vector<shape_overlap::ScoredAtom>& result,
                 std::vector<shape_overlap::ScoredAtom>* charge_result = nullptr,
                 bool* charge_ok = nullptr) {
  std::vector<uint32_t> atype;
  if (!options.AssignAtomTypesIfNeeded(m, atype)) {
    cerr << "BuildScoredAtoms:cannot assign atom types for '" << m.name() << "'\n";
    return false;
  }

  std::unique_ptr<charge_t[]> charges;
  if (charge_result != nullptr) {
    charges = m.PartialCharges(options.charge_method());
    if (!charges) {
      cerr << "BuildScoredAtoms:warning: cannot compute partial charges for '"
           << m.name() << "' - excluding it from charge-similarity comparisons\n";
      charge_result->clear();
      if (charge_ok != nullptr) {
        *charge_ok = false;
      }
      charge_result = nullptr;  // fall through, build `result` as normal.
    } else {
      charge_result->clear();
      charge_result->reserve(m.natoms());
    }
  }

  const int matoms = m.natoms();
  result.clear();
  result.reserve(matoms);

  for (int i = 0; i < matoms; ++i) {
    if (!options.include_hydrogens() && m.atomic_number(i) == 1) {
      continue;
    }

    shape_overlap::ScoredAtom atom;
    atom.x = m.x(i);
    atom.y = m.y(i);
    atom.z = m.z(i);
    atom.weight = 1.0f;
    if (options.restrict_by_type()) {
      atom.atom_type = atype[i];
    }
    result.push_back(atom);

    if (charge_result != nullptr) {
      shape_overlap::ScoredAtom charge_atom = atom;
      charge_atom.weight = charges[i];
      charge_result->push_back(charge_atom);
    }
  }

  // Sort by x once here, at construction time, rather than inside
  // PairScore - every reagent's conformer is compared against many other
  // reagents, so sorting once per conformer (not once per PAIR) is what
  // makes shape_overlap::ScoreSortedByX's windowing (see PairScore below)
  // a real saving rather than just moving the cost around. Rotation about
  // the shared X axis (BestRotationScore, used when -r is given) never
  // changes x, so this order stays valid for the rotation search too -
  // BestRotationScore does its own x-sort internally regardless, so a
  // pre-sorted input only makes that internal sort cheaper, never wrong.
  std::sort(result.begin(), result.end(),
            [](const shape_overlap::ScoredAtom& p, const shape_overlap::ScoredAtom& q) {
              return p.x < q.x;
            });
  if (charge_result != nullptr) {
    // Same reasoning as above - ElectrostaticSimilarity requires its
    // inputs pre-sorted by x, and x does not depend on which weight
    // (shape proxy vs charge) a ScoredAtom happens to carry.
    std::sort(charge_result->begin(), charge_result->end(),
              [](const shape_overlap::ScoredAtom& p, const shape_overlap::ScoredAtom& q) {
                return p.x < q.x;
              });
  }

  return true;
}

// One reagent, possibly backed by several conformers (-n mode) - each
// conformer's atoms are scored independently, and PairScore below takes the
// best over all conformer-pair combinations when comparing two reagents.
//
// heavy_atom_count/ring_count/aromatic_ring_count are molecule-level
// properties, not conformer-dependent (changing 3D coordinates does not
// change connectivity) - computed once from the reagent's first conformer
// source molecule, used only by the cheap pre-filters in PairScore.
//
// distinct_types is the sorted, de-duplicated set of atom_type values
// appearing anywhere in the reagent's conformers (only populated when atom
// typing is active) - used by the atom-type Tanimoto/empty-intersection
// pre-filter. Conformers of one reagent share the same connectivity, so
// this set does not vary across them; built once from the first conformer.
//
// charge_conformers parallels `conformers` index-for-index (only populated
// when options.compute_charge_similarity() is set, i.e. -C was given):
// charge_conformers[k][i] is the same atom as conformers[k][i] (same x/y/z,
// same sort-by-x order), but with `weight` holding that atom's partial
// charge instead of shape's constant 1.0 - see BuildScoredAtoms.
struct Reagent {
  IWString name;
  std::vector<std::vector<shape_overlap::ScoredAtom>> conformers;
  std::vector<std::vector<shape_overlap::ScoredAtom>> charge_conformers;
  int heavy_atom_count = 0;
  int ring_count = 0;
  int aromatic_ring_count = 0;
  std::vector<uint32_t> distinct_types;
};

// Appends ".0", ".1", ... to every record in `names` that shares a name
// with another record, so every entry becomes unique. `names` is modified
// in place. One warning per originally-duplicated name is written to
// stderr - not one per occurrence, to avoid spamming when a name repeats
// many times.
void
DisambiguateDuplicateNames(std::vector<IWString>& names) {
  std::unordered_map<std::string, uint32_t> occurrence_count;
  for (const IWString& name : names) {
    ++occurrence_count[name.AsString()];
  }

  std::unordered_map<std::string, uint32_t> next_suffix;
  std::unordered_map<std::string, bool> warned;
  for (IWString& name : names) {
    const std::string key = name.AsString();
    if (occurrence_count[key] <= 1) {
      continue;
    }

    if (!warned[key]) {
      cerr << "DisambiguateDuplicateNames:warning: name '" << name
           << "' occurs " << occurrence_count[key]
           << " times, appending .N suffixes to disambiguate\n";
      warned[key] = true;
    }

    const uint32_t suffix = next_suffix[key]++;
    name << '.' << suffix;
  }
}

// Groups `molecules` into reagents. With no conformer grouping
// (max_conformers == 0), every molecule is its own single-conformer
// reagent. Otherwise, consecutive molecules sharing a name are grouped into
// one reagent, keeping at most `max_conformers` of them (extras dropped,
// with a warning).
//
// If -C is active and partial-charge calculation fails for ANY conformer
// of a reagent (e.g. an element the charge model does not support, such
// as boron - seen on real data), that whole reagent is dropped entirely -
// excluded from every pairwise comparison, not just from charge
// similarity - with one warning to stderr per dropped reagent. This keeps
// one unsupported molecule in a large batch from aborting the entire run,
// and avoids the awkward alternative of a reagent that has a shape score
// against every other reagent but no charge similarity against any of
// them.
bool
BuildReagents(const resizable_array_p<Molecule>& molecules, const Options& options,
             std::vector<Reagent>& reagents) {
  const int n = molecules.number_elements();
  const uint32_t max_conformers = options.max_conformers();
  const bool compute_charge_similarity = options.compute_charge_similarity();

  int i = 0;
  while (i < n) {
    Reagent reagent;
    reagent.name = molecules[i]->name();

    int run_end = i + 1;
    if (max_conformers > 0) {
      while (run_end < n && molecules[run_end]->name() == reagent.name) {
        ++run_end;
      }
    }
    const int run_length = run_end - i;

    const int n_to_keep =
        (max_conformers > 0 && static_cast<uint32_t>(run_length) > max_conformers)
            ? static_cast<int>(max_conformers)
            : run_length;
    if (n_to_keep < run_length && options.verbose()) {
      cerr << "BuildReagents:reagent '" << reagent.name << "' has " << run_length
           << " conformers, keeping only " << n_to_keep << '\n';
    }

    reagent.conformers.resize(n_to_keep);
    if (compute_charge_similarity) {
      reagent.charge_conformers.resize(n_to_keep);
    }
    bool charge_ok = true;
    for (int k = 0; k < n_to_keep; ++k) {
      bool this_charge_ok = true;
      if (!BuildScoredAtoms(*molecules[i + k], options, reagent.conformers[k],
                            compute_charge_similarity ? &reagent.charge_conformers[k]
                                                        : nullptr,
                            compute_charge_similarity ? &this_charge_ok : nullptr)) {
        return false;
      }
      if (!this_charge_ok) {
        charge_ok = false;
      }
    }

    if (compute_charge_similarity && !charge_ok) {
      cerr << "BuildReagents:warning: excluding reagent '" << reagent.name
           << "' entirely - partial charge calculation failed for at least one "
              "conformer\n";
      i = run_end;
      continue;
    }

    Molecule& first = *molecules[i];
    first.compute_aromaticity_if_needed();
    reagent.heavy_atom_count = first.natoms() - first.natoms(1);
    reagent.ring_count = first.nrings();
    reagent.aromatic_ring_count = first.aromatic_ring_count();

    if (options.restrict_by_type() && !reagent.conformers.empty()) {
      for (const shape_overlap::ScoredAtom& atom : reagent.conformers[0]) {
        reagent.distinct_types.push_back(atom.atom_type);
      }
      std::sort(reagent.distinct_types.begin(), reagent.distinct_types.end());
      reagent.distinct_types.erase(
          std::unique(reagent.distinct_types.begin(), reagent.distinct_types.end()),
          reagent.distinct_types.end());
    }

    reagents.push_back(std::move(reagent));
    i = run_end;
  }

  return true;
}

// Best (maximum) overlap score over every (conformer of `a`, conformer of
// `b`) combination - the "best conformer pair" similarity convention. If
// `options.search_rotation()` is set, each conformer pair is additionally
// searched over rotation about the shared X axis (see
// shape_overlap::BestRotationScore) before taking its score, since a
// 2-point anchor leaves one rotational degree of freedom undetermined;
// otherwise each conformer pair is scored directly on its already-aligned
// coordinates, with no search.
//
// Before any real scoring, applies a staged filter chain, cheapest first:
//   1. Heavy atom count / ring count / aromatic ring count differences
//      (reagent-level, heuristic - not provably safe, but near-zero cost
//      and chemically defensible: a pair whose sizes or ring systems
//      differ wildly has little chance of a high shape overlap).
//   2. (only if -P) atom-type set overlap: if the two reagents' distinct
//      atom-type sets have NO shared type at all, restrict_by_type scoring
//      can only ever produce exactly 0 (every pair gated out) - this case
//      is RIGOROUS and always checked when -P is active, no threshold
//      needed. A softer, heuristic Tanimoto-similarity threshold (-F
//      tanimoto=<x>) can additionally skip pairs with low-but-nonzero type
//      overlap; that one is NOT provably safe, since type sets are
//      aggregated over the whole reagent rather than being pairwise-
//      position-specific.
//   3. (only if -r) shape_overlap::UpperBoundRotationScore, a RIGOROUS
//      upper bound on what the real rotation search could ever find for a
//      given conformer pair - computed at the cost of one ordinary
//      Score() call (~1/46th of the real search's default cost). A pair
//      whose bound already falls below -F bound=<x> cannot possibly beat
//      <x> however the real search was run, so skipping it never discards
//      a result the real search would have kept.
// Filter-stage hit counts are accumulated in `options` (see
// Options::ReportFilterStatistics) for -v reporting.
//
// If `options.compute_charge_similarity()` is set, `charge_similarity_out`
// (when non-null) receives shape_overlap::ElectrostaticSimilarity for the
// SAME winning (conformer of a, conformer of b) pair and, with -r, the
// SAME winning rotation angle that produced the returned shape score -
// not an independently re-optimized charge alignment (see -C's usage text
// for why: one coherent pose, two measures of it). Left untouched (still
// whatever the caller initialized it to) if no conformer pair was scored
// at all (e.g. every pair filtered out earlier, or a's/b's conformers are
// both empty) - callers should only trust it when the return value
// reflects a pair that was actually scored.
double
PairScore(const Reagent& a, const Reagent& b, const Options& options,
         double* charge_similarity_out = nullptr) {
  if (options.max_atom_count_diff() > 0 &&
      static_cast<uint32_t>(std::abs(a.heavy_atom_count - b.heavy_atom_count)) >
          options.max_atom_count_diff()) {
    options.RecordSkippedByAtomCount();
    return 0.0;
  }
  if (options.max_ring_count_diff() > 0 &&
      static_cast<uint32_t>(std::abs(a.ring_count - b.ring_count)) >
          options.max_ring_count_diff()) {
    options.RecordSkippedByRingCount();
    return 0.0;
  }
  if (options.max_aromatic_ring_count_diff() > 0 &&
      static_cast<uint32_t>(std::abs(a.aromatic_ring_count - b.aromatic_ring_count)) >
          options.max_aromatic_ring_count_diff()) {
    options.RecordSkippedByAromaticRingCount();
    return 0.0;
  }
  if (options.restrict_by_type()) {
    const double tanimoto =
        shape_overlap::TypeTanimoto(a.distinct_types, b.distinct_types);
    if (tanimoto == 0.0) {
      // Rigorous: with restrict_by_type on and no shared atom type at all,
      // every atom pair is gated out, so Score()/BestRotationScore() can
      // only ever return exactly 0 - the real computation would have
      // agreed with this exactly, not approximately.
      options.RecordSkippedByEmptyTypeIntersection();
      return 0.0;
    }
    if (options.type_tanimoto_threshold() >= 0.0 &&
        tanimoto < options.type_tanimoto_threshold()) {
      options.RecordSkippedByTypeTanimoto();
      return 0.0;
    }
  }

  double best = 0.0;
  bool any = false;
  int best_ia = -1;
  int best_ib = -1;
  float best_theta = 0.0f;
  for (size_t ia = 0; ia < a.conformers.size(); ++ia) {
    const auto& ca = a.conformers[ia];
    for (size_t ib = 0; ib < b.conformers.size(); ++ib) {
      const auto& cb = b.conformers[ib];
      double score;
      float theta = 0.0f;
      if (options.search_rotation()) {
        if (options.rotation_bound_threshold() >= 0.0) {
          const double bound = shape_overlap::UpperBoundRotationScore(
              ca, cb, options.restrict_by_type(), options.alpha());
          if (bound < options.rotation_bound_threshold()) {
            options.RecordSkippedByRotationBound();
            continue;
          }
        }
        const shape_overlap::RotationSearchResult result =
            shape_overlap::BestRotationScore(ca, cb, options.restrict_by_type(),
                                              options.alpha(), /*n_coarse=*/36,
                                              /*n_refine=*/10, options.axis_tolerance(),
                                              options.max_dx());
        score = result.score;
        theta = result.theta_radians;
      } else {
        // ca/cb are already sorted by x (see BuildScoredAtoms) - no
        // rotation search here, so that sort order is simply reused
        // as-is, at no extra cost, to get ScoreSortedByX's windowing.
        score = shape_overlap::ScoreSortedByX(ca, cb, options.restrict_by_type(),
                                               options.alpha(), options.max_dx());
      }
      options.RecordPairScored();
      if (!any || score > best) {
        best = score;
        any = true;
        best_ia = static_cast<int>(ia);
        best_ib = static_cast<int>(ib);
        best_theta = theta;
      }
    }
  }

  if (any && options.compute_charge_similarity() && charge_similarity_out != nullptr) {
    const auto& charge_a = a.charge_conformers[best_ia];
    const auto& charge_b = b.charge_conformers[best_ib];
    if (options.search_rotation() && best_theta != 0.0f) {
      // Rotate b's charge atoms by the SAME angle that won for shape, so
      // charge similarity describes that one winning relative pose rather
      // than the unrotated starting orientation. RotateAboutX's rotated
      // copy is not sorted by x (rotation only moves y/z, so x - and
      // therefore sort order - is actually unchanged here, but re-sort
      // anyway rather than relying on that implementation detail of
      // RotateAboutX/ElectrostaticSimilarity's contract).
      std::vector<shape_overlap::ScoredAtom> rotated_charge_b =
          shape_overlap::RotateAboutX(charge_b, best_theta);
      std::sort(rotated_charge_b.begin(), rotated_charge_b.end(),
               [](const shape_overlap::ScoredAtom& p, const shape_overlap::ScoredAtom& q) {
                 return p.x < q.x;
               });
      *charge_similarity_out = shape_overlap::ElectrostaticSimilarity(charge_a, rotated_charge_b);
    } else {
      *charge_similarity_out = shape_overlap::ElectrostaticSimilarity(charge_a, charge_b);
    }
  }

  return best;
}

int
ReagentShapeSimilarity(int argc, char** argv) {
  Command_Line cl(argc, argv, "vP:a:Hn:M:rF:XC:S:2:i:E:A:");

  if (cl.unrecognised_options_encountered()) {
    cerr << "Unrecognised options encountered\n";
    Usage(1);
  }

  const int verbose = cl.option_count('v');

  if (!process_standard_aromaticity_options(cl, verbose)) {
    Usage(5);
  }
  if (!process_elements(cl, verbose, 'E')) {
    cerr << "Cannot process elements\n";
    Usage(1);
  }

  Options options;
  if (!options.Initialise(cl)) {
    cerr << "Cannot initialise options\n";
    return 1;
  }

  if (!cl.option_present('S')) {
    cerr << "Must specify output file name via the -S option\n";
    Usage(1);
  }

  if (options.compute_charge_similarity() && !cl.option_present('2')) {
    cerr << "Must specify electrostatic-similarity output file via the -2 "
            "option when -C is given\n";
    Usage(1);
  }
  if (!options.compute_charge_similarity() && cl.option_present('2')) {
    cerr << "-2 only makes sense together with -C\n";
    Usage(1);
  }

  if (cl.empty()) {
    cerr << "Insufficient arguments\n";
    Usage(1);
  }
  if (cl.number_elements() > 1) {
    cerr << "Only a single input file is supported\n";
    Usage(1);
  }

  FileType input_type = FILE_TYPE_INVALID;
  if (cl.option_present('i')) {
    if (!process_input_type(cl, input_type)) {
      cerr << "Cannot determine input type\n";
      Usage(1);
    }
  } else if (!all_files_recognised_by_suffix(cl)) {
    return 1;
  }

  const char* fname = cl[0];
  if (input_type == FILE_TYPE_INVALID) {
    input_type = discern_file_type_from_name(fname);
  }

  data_source_and_type<Molecule> input(input_type, fname);
  if (!input.good()) {
    cerr << "ReagentShapeSimilarity:cannot open '" << fname << "'\n";
    return 1;
  }

  resizable_array_p<Molecule> molecules;
  Molecule* m;
  while (nullptr != (m = input.next_molecule())) {
    if (options.strip_explicit_hydrogens()) {
      m->remove_explicit_hydrogens();
    }
    molecules.add(m);
  }

  const int n_molecules = molecules.number_elements();
  if (verbose) {
    cerr << "Read " << n_molecules << " molecules from '" << fname << "'\n";
  }
  if (n_molecules == 0) {
    cerr << "No molecules read from '" << fname << "'\n";
    return 1;
  }

  std::vector<Reagent> reagents;
  if (!BuildReagents(molecules, options, reagents)) {
    return 1;
  }

  std::vector<IWString> names;
  names.reserve(reagents.size());
  for (const Reagent& reagent : reagents) {
    names.push_back(reagent.name);
  }
  DisambiguateDuplicateNames(names);
  for (size_t i = 0; i < reagents.size(); ++i) {
    reagents[i].name = names[i];
  }

  const int n = static_cast<int>(reagents.size());
  if (verbose) {
    cerr << "Grouped into " << n << " reagents\n";
  }

  IWString_and_File_Descriptor output;
  IWString sname = cl.string_value('S');
  if (!output.open(sname.null_terminated_chars())) {
    cerr << "ReagentShapeSimilarity:cannot open '" << sname << "'\n";
    return 1;
  }

  const bool compute_charge_similarity = options.compute_charge_similarity();
  IWString_and_File_Descriptor charge_output;
  IWString charge_sname;
  if (compute_charge_similarity) {
    charge_sname = cl.string_value('2');
    if (!charge_output.open(charge_sname.null_terminated_chars())) {
      cerr << "ReagentShapeSimilarity:cannot open '" << charge_sname << "'\n";
      return 1;
    }
  }

  google::protobuf::TextFormat::Printer printer;
  printer.SetSingleLineMode(true);

  const uint32_t max_neighbours_output = options.max_neighbours_output();

  // (shape score, charge similarity - only meaningful if
  // compute_charge_similarity, left at 0.0 and simply not written
  // otherwise, neighbour index).
  struct ScoredNeighbour {
    double score;
    double charge_similarity;
    int index;
  };

  for (int i = 0; i < n; ++i) {
    std::vector<ScoredNeighbour> scores;
    scores.reserve(n - 1);
    for (int j = 0; j < n; ++j) {
      if (j == i) {
        continue;
      }
      double charge_similarity = 0.0;
      const double score = PairScore(reagents[i], reagents[j], options,
                                     compute_charge_similarity ? &charge_similarity
                                                                : nullptr);
      scores.push_back({score, charge_similarity, j});
    }

    if (max_neighbours_output > 0 &&
        scores.size() > static_cast<size_t>(max_neighbours_output)) {
      std::partial_sort(scores.begin(), scores.begin() + max_neighbours_output,
                        scores.end(),
                        [](const ScoredNeighbour& lhs, const ScoredNeighbour& rhs) {
                          return lhs.score > rhs.score;
                        });
      scores.resize(max_neighbours_output);
    } else {
      std::sort(scores.begin(), scores.end(),
               [](const ScoredNeighbour& lhs, const ScoredNeighbour& rhs) {
                 return lhs.score > rhs.score;
               });
    }

    // Shape-score file (-S): same as before this change, one `Nbr` per
    // neighbour, dist = shape score, ranked by shape score.
    nnbr::NearNeighbours proto;
    proto.set_name(reagents[i].name.data(), reagents[i].name.length());
    for (const ScoredNeighbour& neighbour : scores) {
      nnbr::Nbr* nbr = proto.add_nbr();
      nbr->set_id(reagents[neighbour.index].name.data(),
                  reagents[neighbour.index].name.length());
      nbr->set_dist(static_cast<float>(neighbour.score));
    }
    std::string buffer;
    if (!printer.PrintToString(proto, &buffer)) {
      cerr << "ReagentShapeSimilarity:cannot write proto for '" << reagents[i].name
           << "'\n";
      return 1;
    }
    output << buffer;
    output << '\n';
    output.write_if_buffer_holds_more_than(4096);

    // Charge-similarity file (-2), when requested: a SEPARATE, complete
    // nnbr::NearNeighbours record, same name and same neighbour set/order
    // as the shape-score record above (the ranking/ordering decision was
    // already made by shape score only, never re-sorted by charge), but
    // dist here is the charge similarity for that same winning pose.
    if (compute_charge_similarity) {
      nnbr::NearNeighbours charge_proto;
      charge_proto.set_name(reagents[i].name.data(), reagents[i].name.length());
      for (const ScoredNeighbour& neighbour : scores) {
        nnbr::Nbr* nbr = charge_proto.add_nbr();
        nbr->set_id(reagents[neighbour.index].name.data(),
                    reagents[neighbour.index].name.length());
        nbr->set_dist(static_cast<float>(neighbour.charge_similarity));
      }
      std::string charge_buffer;
      if (!printer.PrintToString(charge_proto, &charge_buffer)) {
        cerr << "ReagentShapeSimilarity:cannot write charge proto for '"
             << reagents[i].name << "'\n";
        return 1;
      }
      charge_output << charge_buffer;
      charge_output << '\n';
      charge_output.write_if_buffer_holds_more_than(4096);
    }
  }


  output.close();
  if (compute_charge_similarity) {
    charge_output.close();
  }

  if (verbose) {
    const int neighbours_per_reagent =
        max_neighbours_output > 0
            ? std::min(static_cast<int>(max_neighbours_output), n - 1)
            : n - 1;
    cerr << "Wrote " << n << " x " << neighbours_per_reagent
         << " pairwise scores to '" << sname << "'\n";
    if (compute_charge_similarity) {
      cerr << "Wrote " << n << " x " << neighbours_per_reagent
           << " electrostatic similarities to '" << charge_sname << "'\n";
    }
    options.ReportFilterStatistics(cerr);
  }

  return 0;
}

}  // namespace reagent_shape_similarity

int
main(int argc, char** argv) {
  return reagent_shape_similarity::ReagentShapeSimilarity(argc, argv);
}
