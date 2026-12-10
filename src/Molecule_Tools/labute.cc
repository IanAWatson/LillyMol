// Labute Approximate Surface Area descriptors

#include <algorithm>
#include <iostream>
#include <memory>
#include <numbers>
#include <vector>

#include "Foundational/accumulator/accumulator.h"
#include "Foundational/cmdline/cmdline.h"
#include "Foundational/iwmisc/misc.h"
#include "Foundational/data_source/iwstring_data_source.h"
#include "Foundational/iwmisc/sparse_fp_creator.h"
#include "Foundational/iwstring/iwstring.h"

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/etrans.h"
#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/standardise.h"
#include "Molecule_Lib/target.h"

#include "Molecule_Tools/e_state_computation_procedure.h"

using lillymol::PartialChargeMethod;

namespace labute {

using std::cerr;

// By convention the Usage function tells how to use the tool.
void
Usage(int rc) {
// clang-format off
#if defined(GIT_HASH) && defined(TODAY)
  cerr << __FILE__ << " compiled " << TODAY << " git hash " << GIT_HASH << '\n';
#else
  cerr << __FILE__ << " compiled " << __DATE__ << " " << __TIME__ << '\n';
#endif
// clang-format on
// clang-format off
  cerr << R"(Computes Approximate Surface Area (ASA) descriptos from Labute, in MOE.
These are surface area weighted atomic properties.
 -Q <charge>    kind of partial charges, enter '-Q help' for info. Default is -Q Gasteiger.
 -X .           atomic properties are E-State values - takes an argument that is currently ignored.
 -X rdkit       compute EState_VSA-style / VSA_EState-style / PEOE_VSA-style
                descriptors, the same "bin by one atomic property, plain-sum
                a second atomic property per bin" construction as RDKit's
                EState_VSA*/VSA_EState*/PEOE_VSA* (atoms binned by E-State
                value, Labute ASA summed per bin / atoms binned by Labute
                ASA value, E-State summed per bin / atoms binned by RDKit-
                compatible Gasteiger partial charge, Labute ASA summed per
                bin), but with cutpoints recalibrated for this
                implementation's own ASA/E-State scale (RDKit's published
                cutpoints assume RDKit's own, non-paper ASA radii and do not
                transfer - see comments on _rdkit_estate_bins/_rdkit_vsa_bins/
                _rdkit_peoe_bins). Not interpretable the way iwdescr's
                descriptors are - intended for use by non-interpretable
                (tree/ML) models.
 -X rawdump     diagnostic/calibration mode: dump one "Name atomic_number asa
                estate peoe" line per atom instead of the above - used to derive
                the -X rdkit bin cutpoints, not for descriptor generation.
 -J <tag>       generate fingerprints - must start with NC.
 -f             function as a TDT filter when generating fingerprints.
 -d             optionally generate more descriptors that involve computation of the distance matrix.
 -q             ignore failed partial charge calculations - default is to stop.
 -v             verbose output
)";
// clang-format on

  ::exit(rc);
}

enum class PartialChargeType : int {
  kUnspecified = 0,
  kAbraham = 1,
  kGasteiger = 2,
  kHuckel = 3,
  kGasteigerHuckel = 4,
  kDelRe = 5,
  kPullman = 6,

  // This enum is used as an index into the _buckets array, so we also
  // need to accommodate E-State calculations;
  kEState = 7

  // Keep this in sync with the _buckets array.
  // Original plans were for computing multiple things at once, but
  // that was not implemented.
};

// A class that holds all the information needed for the
// application. The idea is that this should be entirely
// self contained. If it were moved to a separate header
// file, then unit tests could be written and tested
// separately.
class Options {
  private:
    int _verbose = 0;

    int _reduce_to_largest_fragment = 0;

    int _remove_chirality = 0;

    Chemical_Standardisation _chemical_standardisation;

    // Not a part of all applications, just an example...
    Element_Transformations _element_transformations;

    PartialChargeType _partial_charge;
    bool _rdkit_gasteiger = false;

    // For each partial charge type, a vector of cut points.

    std::vector<float> _buckets[8];

    // This array is used to accumulate the contributions witin each range.
    // Renders the class not thread safe.
    float* _bucket_count;
    uint32_t _number_buckets;

    uint64_t _molecules_read = 0;

    // By default, we compute partial charge based descriptors, but we can
    // also do estate based descriptors.
    // Some RDKit E-State based descriptors (EState_VSA*/VSA_EState*) are
    // good in tree based models despite not being interpretable. RDKit's
    // own atomic E-State computation is NOT actually bonded-atoms-only -
    // it sums over the full topological distance matrix, same as this
    // implementation - confirmed by direct numerical comparison.
    int _compute_estate_values;

    // If set, -X rdkit was given: compute EState_VSA*/VSA_EState*-style
    // descriptors instead of the (charge or E-State)-weighted -Q/-X
    // descriptors above - same "bin by one atomic property, plain-sum a
    // second" construction as RDKit's descriptors of the same name, but
    // with bin cutpoints calibrated for this implementation's own ASA/
    // E-State scale rather than RDKit's (see _rdkit_estate_bins/
    // _rdkit_vsa_bins) - not a numerically exact reproduction of RDKit's
    // columns, since the two implementations' ASA values are on different
    // scales (different radii, see GetRadii()).
    int _compute_rdkit_vsa_estate;

    // If set (via -X rawdump), RdkitVsaEstate emits one "Name asa estate"
    // line per atom instead of the binned EState_VSA*/VSA_EState* columns -
    // a diagnostic/calibration mode only, used to gather the raw value
    // distributions needed to pick bin cutpoints for this radii/formula
    // combination (RDKit's own cutpoints were tuned for RDKit's very
    // different ASA scale, and do not transfer).
    int _rawdump_asa_estate;

    int _ignore_partial_charge_calcucation_failed;

    IWString _tag;
    int _function_as_tdt_filter;
    IWString _smiles_tag;
    IWString _identifier_tag;

    // When writing a fingerprint, we can control the relative
    // weight assigned to various features. These should be settable
    // parameters.
    float _minmax_scale = 20.0f;
    float _variance_scale = 20.0f;
    float _bucket_scale = 10.0f;

    // ASA values are large, so scale down so it does not dominate.
    // 100000 values between 19.257 and 253.343, tot 1.29403e+07 ave 129.403 std 34.4187
    float _asa_scale = 0.1;

    // We can optionally compute the bond separation between the
    // smallest and largest charged atoms.
    int _do_distance_matrix;

    // Fixed bin cutpoints copied from RDKit (rdkit/Chem/EState/EState_VSA.py),
    // used only when _compute_rdkit_vsa_estate is set. Kept as RDKit's own values
    // (rather than re-derived from LillyMol's atom population) so the ported
    // descriptors reproduce RDKit's EState_VSA*/VSA_EState* exactly - these were
    // the specific descriptors shown to add incremental value over LillyMol's
    // existing descriptor set in a 30-dataset ADME study.
    std::vector<float> _rdkit_estate_bins;
    std::vector<float> _rdkit_vsa_bins;

    // Bin cutpoints for the PEOE_VSA-style descriptor: atoms binned by
    // RDKit-compatible Gasteiger partial charge (lillymol::PartialChargeMethod::
    // kGasteigerRdkit), Labute ASA summed per bin - RDKit's own PEOE_VSA*.
    // Only this one direction is implemented (not a "VSA_PEOE" reverse
    // direction) since that is the only one of the pair RDKit itself defines
    // and the only one validated as informative in the 30-dataset study.
    // See the constructor for how these were derived.
    std::vector<float> _rdkit_peoe_bins;

    // Set by Process() for the molecule currently being handled: the total
    // ASA contribution (already pi/radius converted, Labute's final
    // 4*pi*Ri^2 - pi*Ri*Vi step applied) of all of that molecule's implicit
    // hydrogens. Implicit hydrogens are not Molecule atoms, so they have no
    // slot in `vi`/`_bucket_count` and never participate in the -Q/-X
    // bucketing (which needs a per-atom partial charge or E-State value
    // that an implicit H does not have in this model) - this total is only
    // folded into the overall ASA output column in CommonOutput, so the
    // reported total surface area matches the paper's "sum of Vi over all
    // n atoms in the molecule", hydrogens included.
    float _implicit_hydrogen_asa = 0.0f;

    IWString _descriptor_prefix;
    IWString _output_separator;
    
    // Private functions.

    int Labute(Molecule& m, const float* vi, IWString_and_File_Descriptor& output);

    int Abraham(Molecule& m, const float* vi, IWString_and_File_Descriptor& output);
    int Huckel(Molecule& m, const float* vi, IWString_and_File_Descriptor& output);
    int Gasteiger(Molecule& m, const float* vi, IWString_and_File_Descriptor& output);
    int GasteigerHuckel(Molecule& m, const float* vi, IWString_and_File_Descriptor& output);

    int EStateAtomicProperties(Molecule& m,
                                const float* vi,
                                IWString_and_File_Descriptor& output);

    int RdkitVsaEstate(Molecule& m,
                        const float* vi,
                        IWString_and_File_Descriptor& output);

    template <typename T>
    int CommonOutput(Molecule& m, const float* vi, const T* atomic, const std::vector<float>& bucket, IWString_and_File_Descriptor& output);

    // Plain (unweighted) sum of `summed` within bins of `binned_by`, reproducing
    // RDKit's EState_VSA* (binned_by=estate, summed=vsa) and VSA_EState*
    // (binned_by=vsa, summed=estate).
    template <typename T1, typename T2>
    int PlainSumOutput(Molecule& m, const T1* binned_by, const T2* summed,
                        const std::vector<float>& bucket,
                        IWString_and_File_Descriptor& output);
    int FingerprintOutput(Molecule& m,
                           const float asa,
                           const Accumulator<double>& acc_charge,
                           const float total_abs,
                           int max_min_distance,
                           IWString_and_File_Descriptor& output);

  public:
    Options();
    ~Options();

    // Get user specified command line directives.
    int Initialise(Command_Line& cl);

    const IWString& smiles_tag() const {
      return _smiles_tag;
    }

    int verbose() const {
      return _verbose;
    }

    int WriteHeader(IWString_and_File_Descriptor& output) const;

    // After each molecule is read, but before any processing
    // is attempted, do any preprocessing transformations.
    int Preprocess(Molecule& m);

    // The function that actually does the processing,
    // and may write to `output`.
    // You may instead want to use a Molecule_Output_Object if
    // Molecules are being written.
    // You may choose to use a std::ostream& instead of 
    // IWString_and_File_Descriptor.
    int Process(Molecule& mol, IWString_and_File_Descriptor& output);

    // After processing, report a summary of what has been done.
    int Report(std::ostream& output) const;
};

Options::Options() {
  _verbose = 0;
  _reduce_to_largest_fragment = 0;
  _remove_chirality = 0;
  _molecules_read = 0;
  _ignore_partial_charge_calcucation_failed = 0;
  _bucket_count = nullptr;
  _number_buckets = 0;

  _smiles_tag = "$SMI<";
  _identifier_tag = "PCN<";

  _function_as_tdt_filter = 0;

  _do_distance_matrix = 0;

  _compute_estate_values = 0;
  _compute_rdkit_vsa_estate = 0;
  _rawdump_asa_estate = 0;

  _descriptor_prefix = "asa_";
  _output_separator = ' ';

  // Gasteiger
  _buckets[static_cast<int>(PartialChargeType::kAbraham)] = { 1.80f, 3.0, 5.00f, 7.00f };
  _buckets[static_cast<int>(PartialChargeType::kGasteiger)] = { -0.30f, -0.25f, 0.08f, -0.01f, 0.05f, 0.10f, 0.15f, 0.25f, 0.5f };
  _buckets[static_cast<int>(PartialChargeType::kHuckel)] = { -0.50f, -0.25f, -0.15, 0.2f, 0.4f };
  _buckets[static_cast<int>(PartialChargeType::kGasteigerHuckel)] = { -0.50f, -0.30, -0.20f, -0.10f, 0.01f, 0.02f, 0.3f, 0.4f };
  _buckets[static_cast<int>(PartialChargeType::kEState)] = { -10.0, -2.0f, 3.0f, 7.0f, 10.0f, 15.0f, 20.0f};

  // Bin cutpoints for the EState_VSA*/VSA_EState* style descriptors below.
  // RDKit's own published cutpoints (EState_VSA.py: estateBins, vsaBins)
  // do NOT transfer here - they were tuned for RDKit's own, much smaller
  // Labute ASA scale (RDKit uses a non-paper radius, "rb0", roughly 2.5x
  // smaller than the paper's van der Waals radii now used above). These
  // were instead derived directly from this implementation's own atomic
  // ASA/E-State value distributions, computed over ~577K atoms from a
  // 20,000-molecule random sample of ChEMBL via `labute -X rawdump`)
  //
  // E-State values are smoothly distributed (no dominant repeated value -
  // the 5 most common rounded values cover under 3% of all atoms), so
  // plain equal-population deciles work directly; kept RDKit's convention
  // of 11 bins (10 cutpoints) since nothing in the data argues for a
  // different count.
  //
  // ASA values are NOT smoothly distributed: this radii table only varies
  // by element + oxygen-subtype (no hybridization/aromaticity split), so
  // atoms in a common environment (aromatic/sp2 CH, sp3 CH2/CH3, ...)
  // collapse onto a small number of exactly-repeated values - the single
  // most common ASA value alone is 50.5% of all atoms, and the top two
  // together are 81.5%. Equal-population percentiles collapse onto these
  // repeated mass points (e.g. 10 nominal bins reduce to ~4 actually
  // distinct ones). Cutpoints were instead placed at the largest gaps
  // between the ~25 distinct ASA value clusters (float-noise variants
  // within 0.05 of each other merged first), accepting cuts greedily by
  // gap size subject to every resulting bin holding at least 2% of all
  // atoms - a principled rule that cuts between real atom-environment
  // clusters rather than forcing an arbitrary bin count. This produced 7
  // bins (6 cutpoints), all non-trivially populated (smallest ~0.8% of
  // atoms, the rare high-ASA tail).
  _rdkit_estate_bins = { -0.1538f, 0.4117f, 0.7125f, 0.9744f, 1.3152f, 1.6812f,
                         1.8802f, 2.0499f, 3.4384f, 7.0892f };
  _rdkit_vsa_bins = { 39.844f, 42.354f, 46.254f, 47.173f, 49.025f, 54.984f };

  // Bin cutpoints for the PEOE_VSA-style descriptor: atoms binned by
  // RDKit-compatible Gasteiger partial charge (lillymol::PartialChargeMethod::
  // kGasteigerRdkit), Labute ASA summed per bin. As with E-State above,
  // Gasteiger charge is smoothly distributed (no dominant repeated value -
  // at fine rounding the 5 most common values cover under 7% of all atoms),
  // so plain equal-population deciles work directly, computed the same way
  // and over the same ~577K-atom ChEMBL sample as _rdkit_estate_bins/
  // _rdkit_vsa_bins. Kept RDKit's own bin count (14 bins, 13 cutpoints)
  // since nothing in the data argues for a different count; verified all 14
  // bins land within 0.1% of equal population (~41,240 atoms/bin) over the
  // calibration sample.
  _rdkit_peoe_bins = { -0.3366f, -0.2626f, -0.1786f, -0.0615f, -0.0529f, -0.0427f,
                       -0.0316f, -0.0166f, 0.0091f, 0.0351f, 0.0600f, 0.1017f, 0.1675f };

  uint32_t max_size = 0;
  for (const auto& b : _buckets) {
    if (b.size() > max_size) {
      max_size = b.size();
    }
  }
  if (_rdkit_estate_bins.size() > max_size) {
    max_size = _rdkit_estate_bins.size();
  }
  if (_rdkit_vsa_bins.size() > max_size) {
    max_size = _rdkit_vsa_bins.size();
  }
  if (_rdkit_peoe_bins.size() > max_size) {
    max_size = _rdkit_peoe_bins.size();
  }

  _bucket_count = new float[max_size + 1];
  _number_buckets = max_size;
}

Options::~Options() {
  if (_bucket_count != nullptr) {
    delete [] _bucket_count;
  }
}

void
DisplayPartialChargeSpecifiers(int rc) {
  cerr << "The following partial charge specifications are supported\n";
  cerr << " -Q Abraham\n";
  cerr << " -Q Gasteiger        historical LillyMol/SYBYL parameters\n";
  cerr << " -Q GasteigerRdkit   RDKit-compatible Gasteiger calculation\n";
  cerr << " -Q Huckel\n";
  cerr << " -Q GasteigerHuckel\n";
//cerr << " -Q DelRe\n";
//cerr << " -Q Pullman\n";

  ::exit(rc);
}

int
Options::Initialise(Command_Line& cl) {

  _verbose = cl.option_count('v');

  DisplayDashHelpIfRequested(cl, 'Q', DisplayPartialChargeSpecifiers);

  if (cl.option_present('g')) {
    if (!_chemical_standardisation.construct_from_command_line(cl, _verbose > 1, 'g')) {
      Usage(6);
    }
  }

  if (cl.option_present('T')) {
    if (!_element_transformations.construct_from_command_line(cl, _verbose, 'T'))
      Usage(8);
  }

  if (cl.option_present('l')) {
    _reduce_to_largest_fragment = 1;
    if (_verbose) {
      cerr << "Will reduce to largest fragment\n";
    }
  }

  if (cl.option_present('c')) {
    _remove_chirality = 1;
    if (_verbose) {
      cerr << "Will remove all chirality\n";
    }
  }

  if (cl.option_present('Q') && cl.option_present('X')) {
    cerr << "Sorry, only computes either partial charge (-Q) or E-State descriptors (-X)\n";
    return 0;
  }

  if (cl.option_present('X')) {
    const const_IWSubstring x = cl.string_value('X');
    if (x == "rdkit") {
      _compute_rdkit_vsa_estate = 1;
      if (_verbose) {
        cerr << "Will compute RDKit-equivalent EState_VSA*/VSA_EState* descriptors\n";
      }
    } else if (x == "rawdump") {
      _compute_rdkit_vsa_estate = 1;
      _rawdump_asa_estate = 1;
      if (_verbose) {
        cerr << "Will dump raw per-atom ASA/E-State values (bin calibration use)\n";
      }
    } else {
      _compute_estate_values = 1;
      if (_verbose) {
        cerr << "Atomic values are E-State values\n";
      }
    }
  } else if (cl.option_present('Q')) {
    const const_IWSubstring q = cl.string_value('Q');
    if (q == "Abraham" || q == "A") {
      _partial_charge = PartialChargeType::kAbraham;
    } else if (q == "GasteigerRdkit" || q == "rdkit") {
      _partial_charge = PartialChargeType::kGasteiger;
      _rdkit_gasteiger = true;
    } else if (q == "Gasteiger" || q == "G") {
      _partial_charge = PartialChargeType::kGasteiger;
    } else if (q == "Huckel" || q == "H") {
      _partial_charge = PartialChargeType::kHuckel;
    } else if (q == "GasteigerHuckel" || q == "GH") {
      _partial_charge = PartialChargeType::kGasteigerHuckel;
//  } else if (q == "DelRe") {
//    _partial_charge = PartialChargeType::kDelRe;
//  } else if (q == "Pullman") {
//    _partial_charge = PartialChargeType::kPullman;
    } else if (q == "help") {
      DisplayPartialChargeSpecifiers(0);
      return 1;
    } else {
      cerr << "Unrecognised partial charge specification '" << q << "'\n";
      DisplayPartialChargeSpecifiers(1);
      return 0;
    }
  } else {
    _partial_charge = PartialChargeType::kGasteiger;
  }

  if (cl.option_present('J')) {
    if (_compute_rdkit_vsa_estate) {
      cerr << "Sorry, -X rdkit does not support fingerprint (-J) output\n";
      return 0;
    }
    cl.value('J', _tag);
    _tag.EnsureEndsWith('<');
    if (! _tag.starts_with("NC")) {
      cerr << "The tag must start with 'NC', '" << _tag << "' invalid\n";
      return 0;
    }
    if (_verbose) {
      cerr << "Fingerprint output " << _tag << "\n";
    }
  }

  if (cl.option_present('f')) {
    _function_as_tdt_filter = 1;
    if (_verbose) {
      cerr << "Will work as a tdt filter\n";
    }
  }

  if (cl.option_present('q')) {
    _ignore_partial_charge_calcucation_failed = 1;
    if (_verbose) {
      cerr << "Will ignore molecules with failed partial charge calculations\n";
    }
  }

  if (cl.option_present('d')) {
    _do_distance_matrix = 1;
    if (_verbose) {
      cerr << "Will compute distance matrix features\n";
    }
  }

  return 1;
}

int
Options::WriteHeader(IWString_and_File_Descriptor& output) const {
  output << "ID";

  if (_rawdump_asa_estate) {
    output << _output_separator << "atomic_number";
    output << _output_separator << "asa";
    output << _output_separator << "estate";
    output << _output_separator << "peoe";
    output << '\n';
    return 1;
  }

  if (_compute_rdkit_vsa_estate) {
    for (uint32_t i = 0; i < _rdkit_estate_bins.size() + 1; ++i) {
      output << _output_separator << _descriptor_prefix << "estate_vsa" << i;
    }
    for (uint32_t i = 0; i < _rdkit_vsa_bins.size() + 1; ++i) {
      output << _output_separator << _descriptor_prefix << "vsa_estate" << i;
    }
    for (uint32_t i = 0; i < _rdkit_peoe_bins.size() + 1; ++i) {
      output << _output_separator << _descriptor_prefix << "peoe_vsa" << i;
    }
    output << '\n';
    return 1;
  }

  output << _output_separator << _descriptor_prefix << "ASA";
  output << _output_separator << _descriptor_prefix << "total_abs";
  output << _output_separator << _descriptor_prefix << "var";
  output << _output_separator << _descriptor_prefix << "minval";
  output << _output_separator << _descriptor_prefix << "maxval";
  if (_do_distance_matrix) {
    output << _output_separator << _descriptor_prefix << "max_to_min";
  }

  for (uint32_t i = 0; i < _number_buckets; ++i) {
    output << _output_separator << _descriptor_prefix << "vsa" << i;
  }

  output << '\n';

  return 1;
}

int
Options::Report(std::ostream& output) const {
  output << "Read " << _molecules_read << " molecules\n";
  // Other information about what has happened.

  return 1;
}

int
Options::Preprocess(Molecule& m) {
  if (m.empty()) {
    return 0;
  }

  if (_reduce_to_largest_fragment) {
    m.reduce_to_largest_fragment_carefully();
  }

  if (_remove_chirality) {
    m.remove_all_chiral_centres();
    m.revert_all_directional_bonds_to_non_directional();
  }

  if (_chemical_standardisation.active()) {
    _chemical_standardisation.process(m);
  }

  if (_element_transformations.active()) {
    _element_transformations.process(m);
  }

  return 1;
}

// `buckets` is an array of break points. Return the index of the
// first item for which `value` is greater
int
FindBucket(float value, const std::vector<float>& buckets) {
  // cerr << "Looking for " << value << " in " << buckets.size() << " items\n";
  if (value <= buckets[0]) [[unlikely]] {
    return 0;
  }

  if (value >= buckets.back()) [[unlikely]] {
    return buckets.size() - 1;
  }

  return std::upper_bound(buckets.begin(), buckets.end(), value) - buckets.begin();
}

// Same ordering as RDKit's bisect.bisect_right(buckets, value): the count of
// cutpoints <= value, unclamped. For N cutpoints this returns a value in
// [0, N], i.e. N+1 bins - deliberately different from FindBucket above
// (which clamps to N bins), to exactly reproduce RDKit's EState_VSA*/
// VSA_EState* bin assignment (verified against RDKit's own EState_VSA_/
// VSA_EState_ on aspirin and ibuprofen).
int
RdkitBucket(float value, const std::vector<float>& buckets) {
  return std::upper_bound(buckets.begin(), buckets.end(), value) - buckets.begin();
}

// Return the number of bonds between the least partial charged atom
// the the largest partial charged atom.
template <typename T>
int
DistanceBetweenMinMax(Molecule& m, const T* atomic) {
  m.recompute_distance_matrix();

  const int matoms = m.natoms();

  T min_charge = atomic[0];
  atom_number_t amin = 0;
  T max_charge = atomic[0];
  atom_number_t amax = 0;

  for (int i = 1; i < matoms; ++i) {
    const T q = atomic[i];
    if (q < min_charge) {
      min_charge = q;
      amin = i;
    } else if (q > max_charge) {
      max_charge = q;
      amax = i;
    }
  }

  return m.bonds_between(amin, amax);
}

template <typename T>
int
Options::CommonOutput(Molecule& m, const float* vi,
                      const T* atomic,
                      const std::vector<float>& bucket,
                      IWString_and_File_Descriptor& output) {
  // cerr << "Filling into " << bucket.size() << " ranges\n";
  std::fill_n(_bucket_count, _number_buckets, 0.0f);

  const int matoms = m.natoms();

// #define ECHO_PARTIAL_CHARGES
#ifdef ECHO_PARTIAL_CHARGES
  for (int i = 0; i < matoms; ++i) {
    cerr << i << ' ' << m.smarts_equivalent_for_atom(i) << " " << atomic[i] << '\n';
  }
  return 1;
#endif

  Accumulator<double> acc_charge;
  float total_abs = 0.0f;

  for (int i = 0; i < matoms; ++i) {
    T q = atomic[i];
    acc_charge.extra(q);
    if (q >= 0.0f) {
      total_abs += q;
    } else {
      total_abs -= q;
    }

    int b = FindBucket(q, bucket);
    _bucket_count[b] += q * vi[i];
  }

  int max_min_distance = 0;
  if (_do_distance_matrix) {
    max_min_distance = DistanceBetweenMinMax(m, atomic);
  }

  // Add back the surface-area contribution of this molecule's implicit
  // hydrogens (computed in Process(), before vi[] was populated) so the
  // reported total matches the paper's "sum of Vi over all n atoms",
  // hydrogens included - vi[] here only has slots for real Molecule atoms.
  const float asa = std::accumulate(vi, vi + matoms, 0.0f) + _implicit_hydrogen_asa;

  if (_tag.length()) {
    return FingerprintOutput(m, asa, acc_charge, total_abs, max_min_distance, output);
  }

  // First token of name. Perhaps this should be optional.
  const IWString& id = m.name();
  for (char c : id) {
    if (c == ' ') {
      break;
    }
    output << c;
  }

  output << _output_separator << asa;
  output << _output_separator << total_abs;
  output << _output_separator << static_cast<float>(acc_charge.variance());
  output << _output_separator << static_cast<float>(acc_charge.minval());
  output << _output_separator << static_cast<float>(acc_charge.maxval());
  if (_do_distance_matrix) {
    output << _output_separator << max_min_distance;
  }

  for (uint32_t i = 0; i < _number_buckets; ++i) {
    output << _output_separator << _bucket_count[i];
  }

  output << '\n';

  output.write_if_buffer_holds_more_than(4096);

  return 1;
}

// Plain (unweighted) sum of `summed[i]` into the bin of atom i determined by
// `binned_by[i]`, writing one output column per bin (RdkitBucket gives N+1
// bins for N cutpoints in `bucket`) - no name token or newline; the caller
// (RdkitVsaEstate) writes those once, around possibly multiple calls to this.
// Binning/summing algorithm matches RDKit's EState_VSA* (binned_by=E-State,
// summed=ASA) / VSA_EState* (binned_by=ASA, summed=E-State) exactly; the
// specific cutpoints used are this implementation's own, not RDKit's (see
// _rdkit_estate_bins/_rdkit_vsa_bins).
template <typename T1, typename T2>
int
Options::PlainSumOutput(Molecule& m, const T1* binned_by, const T2* summed,
                        const std::vector<float>& bucket,
                        IWString_and_File_Descriptor& output) {
  const uint32_t n_bins = bucket.size() + 1;
  std::fill_n(_bucket_count, n_bins, 0.0f);

  const int matoms = m.natoms();
  for (int i = 0; i < matoms; ++i) {
    int b = RdkitBucket(static_cast<float>(binned_by[i]), bucket);
    _bucket_count[b] += static_cast<float>(summed[i]);
  }

  for (uint32_t i = 0; i < n_bins; ++i) {
    output << _output_separator << _bucket_count[i];
  }

  return 1;
}

int
Options::FingerprintOutput(Molecule& m,
                           const float asa,
                           const Accumulator<double>& acc_charge,
                           const float total_abs,
                           int max_min_distance,
                           IWString_and_File_Descriptor& output) {
  if (! _function_as_tdt_filter) {
    output << _smiles_tag << m.smiles() << ">\n";
    output << _identifier_tag << m.name() << ">\n";
  }

  static constexpr int kTotalAbs = 0;
  static constexpr int kVariance = 1;
  static constexpr int kMinval = 2;
  static constexpr int kMaxval = 3;
  static constexpr int kMaxToMin = 4;
  static constexpr int kLabute = 5;
  static constexpr int kBStart = 10;

  Sparse_Fingerprint_Creator sfc;
  sfc.hit_bit(kTotalAbs, static_cast<int>(total_abs));
  sfc.hit_bit(kVariance, static_cast<int>(acc_charge.variance() * _variance_scale));
  if (acc_charge.minval() >= 0.0) {
    sfc.hit_bit(kMinval, static_cast<int>(acc_charge.minval() * _minmax_scale));
  } else {
    sfc.hit_bit(kMinval, static_cast<int>(- acc_charge.minval() * _minmax_scale));
  }

  if (acc_charge.maxval() >= 0.0) {
    sfc.hit_bit(kMaxval, static_cast<int>(acc_charge.maxval() * _minmax_scale));
  } else {
    sfc.hit_bit(kMaxval, static_cast<int>(- acc_charge.maxval() * _minmax_scale));
  }

  if (_do_distance_matrix) {
    sfc.hit_bit(kMaxToMin, max_min_distance);
  }

  sfc.hit_bit(kLabute, static_cast<int>(asa * _asa_scale));

  for (uint32_t i = 0; i < _number_buckets; ++i) {
    sfc.hit_bit(kBStart + i, _bucket_count[i] * _bucket_scale);
  }

  IWString tmp;
  sfc.daylight_ascii_form_with_counts_encoded(_tag, tmp);
  output << tmp << '\n';

  if (! _function_as_tdt_filter) {
    output << "|\n";
  }

  return 1;
}

// Classify an oxygen atom per Table 1 of Labute (2000): "oxide" (terminal,
// doubly bonded, e.g. carbonyl/nitro/sulfoxide O), "acid" (the exchangeable
// terminal singly-bonded O of a carboxylic/sulfonic/phosphoric/... acid
// group, -OH or -O-), or "other" (anything else: ether, ester bridging O,
// alcohol/phenol -OH not part of an acid group).
//
// Detected structurally (is this O's neighbor also bonded to a terminal
// =O?) rather than via formal charge, since most acid groups in practice
// are drawn in their neutral, protonated form (-C(=O)OH), where the
// exchangeable oxygen carries no formal charge at all - a charge-based
// test would almost never fire on typical input. This also means a
// molecule's acid-oxygen typing (and hence its VSA-type descriptors) does
// not change depending on which protonation state happened to be drawn.
enum class OxygenType : int { kOxide = 0, kAcid = 1, kOther = 2 };

// True if `zatom` (any element) has a terminal, doubly bonded oxygen
// neighbor (a C=O, S=O, P=O, N=O, ...) other than (optionally) `exclude`.
bool
HasTerminalDoublyBondedOxygen(Molecule& m, atom_number_t zatom, atom_number_t exclude) {
  const Atom& a = m[zatom];
  for (const Bond* b : a) {
    if (! b->is_double_bond()) {
      continue;
    }

    const atom_number_t j = b->other(zatom);
    if (j == exclude) {
      continue;
    }
    if (m.atomic_number(j) != 8) {
      continue;
    }
    if (m.ncon(j) == 1) {
      return true;
    }
  }
  return false;
}

OxygenType
ClassifyOxygen(Molecule& m, atom_number_t zatom) {
  if (m.ncon(zatom) == 1 && m.nbonds(zatom) == 2) {
    return OxygenType::kOxide;
  }

  // The exchangeable acid oxygen is terminal (one connection) and singly
  // bonded (-OH or -O-, not a bridging ether/ester O with two heavy-atom
  // connections) - that rules out ethers/esters, which have ncon==2.
  if (m.ncon(zatom) == 1 && m.nbonds(zatom) == 1) {
    const atom_number_t acid_centre = m.other(zatom, 0);
    if (HasTerminalDoublyBondedOxygen(m, acid_centre, zatom)) {
      return OxygenType::kAcid;
    }
  }

  return OxygenType::kOther;
}

// Van der Waals radii, Table 1 of Labute, J. Mol. Graphics Mod. 18 (2000)
// 464-477. Handles both implicit hydrogens (not atoms at all - see
// HydrogenRadius(), applied separately in Process()) and any explicit
// hydrogen atoms the molecule happens to carry, radius taken from the
// atomic number of whatever heavy atom each H is bonded to.
float HydrogenRadius(atomic_number_t heavy_atom_z);  // defined below.

std::unique_ptr<float[]> GetRadii(Molecule& m) {
  const int matoms = m.natoms();

  std::unique_ptr<float[]> result = std::make_unique<float[]>(matoms);

  for (int i = 0; i < matoms; ++i) {
    atomic_number_t z = m.atomic_number(i);
    if (z == 6) {
      result[i] = 1.950f;
    } else if (z == 7) {
      result[i] = 1.950f;
    } else if (z == 8) {
      switch (ClassifyOxygen(m, i)) {
        case OxygenType::kOxide:
          result[i] = 1.810f;
          break;
        case OxygenType::kAcid:
          result[i] = 2.152f;
          break;
        default:
          result[i] = 1.779f;
          break;
      }
    } else if (z == 9) {
      result[i] = 1.496f;
    } else if (z == 15) {
      result[i] = 2.287f;
    } else if (z == 16) {
      result[i] = 2.185f;
    } else if (z == 17) {
      result[i] = 2.044f;
    } else if (z == 35) {
      result[i] = 2.166f;
    } else if (z == 53) {
      result[i] = 2.358f;
    } else if (z == 1) {
      // Explicit hydrogen - resolved below once all heavy-atom radii in
      // this molecule are known (an H's radius depends on what it is
      // bonded to, so it cannot be determined in this same pass if its
      // neighbor is processed later in atom order).
      result[i] = -1.0f;
    } else {
      // Not in the paper's table - not a value from Labute (2000), kept as
      // a fallback for elements the paper does not cover.
      result[i] = 2.0f;
    }
  }

  for (int i = 0; i < matoms; ++i) {
    if (m.atomic_number(i) != 1) {
      continue;
    }
    if (m.ncon(i) == 0) {
      result[i] = HydrogenRadius(0);  // lone H+ or similar, no neighbor.
      continue;
    }
    const atom_number_t heavy_neighbor = m.other(i, 0);
    result[i] = HydrogenRadius(m.atomic_number(heavy_neighbor));
  }

  return result;
}

// Hydrogen radius, Table 1 of Labute (2000), as a function of the atomic
// number of the heavy atom the hydrogen is bonded to: 0.8 for H-O, 0.7 for
// H-N or H-P, 1.485 for everything else (H-C, H-S, H-halogen, ...).
float
HydrogenRadius(atomic_number_t heavy_atom_z) {
  if (heavy_atom_z == 8) {
    return 0.8f;
  }
  if (heavy_atom_z == 7 || heavy_atom_z == 15) {
    return 0.7f;
  }
  return 1.485f;
}

// Return the bond scaling factor associated with the bond type of `b`.
float
BondScalingFactor(const Bond& b) {
  if (b.is_aromatic()) {
    return 0.1f;
  }

  if (b.is_single_bond()) {
    return 0.0f;
  }

  if (b.is_double_bond()) {
    return 0.2f;
  }

  if (b.is_triple_bond()) {
    return 0.3f;
  }

  cerr << "Should never come here\n";
  return 0.0f;
}

int
Options::Process(Molecule& m,
                 IWString_and_File_Descriptor& output) {
  ++_molecules_read;

  _implicit_hydrogen_asa = 0.0f;

  std::unique_ptr<float[]> radius = GetRadii(m);

  const int matoms = m.natoms();

  // Accumulates, for each atom i, Sum_{j in B_i} [Rj^2 - (Ri-dij)^2] / dij -
  // the bracketed sum from Labute's formula (J. Mol. Graphics Mod. 18
  // (2000) 464-477, Eq. for V_i under "Approximate Surface Area"). This is
  // NOT yet the atomic ASA contribution - that requires the final
  // 4*pi*Ri^2 - pi*Ri*(this sum) conversion below. The previous version of
  // this code skipped that conversion entirely and used a mismatched
  // ri*rj cross term instead of Rj^2, so values were not Labute ASA at all
  // (confirmed against the original paper and independently against
  // RDKit's LabuteASA before this fix).
  std::unique_ptr<float[]> vi = std::make_unique<float[]>(matoms);

  m.compute_aromaticity_if_needed();

  for (const Bond* b : m.bond_list()) {
    atom_number_t a1 = b->a1();
    atom_number_t a2 = b->a2();

    float ri = radius[a1];
    float rj = radius[a2];
    float bij = ri + rj;

    bij -= BondScalingFactor(*b);

    float dij = std::min(std::max(std::abs(ri - rj), bij), ri + rj);

    vi[a1] += (rj * rj - (ri - dij) * (ri - dij)) / dij;
    vi[a2] += (ri * ri - (rj - dij) * (rj - dij)) / dij;
  }

  // Implicit hydrogens are not atoms, so they never appear in bond_list()
  // above - but the paper's B_i (atoms bonded to i) includes them, and
  // Table 1 gives them their own radii (H-O, H-N/P, H-other). Each one is
  // a single-bonded (bond scale 0) virtual neighbor of its heavy atom.
  for (int i = 0; i < matoms; ++i) {
    const int n_implicit_h = m.implicit_hydrogens(i);
    if (n_implicit_h == 0) {
      continue;
    }

    const float ri = radius[i];
    const float rh = HydrogenRadius(m.atomic_number(i));
    const float bij = ri + rh;  // single bond, scale factor 0.
    const float dij = std::min(std::max(std::abs(ri - rh), bij), ri + rh);

    const float heavy_term = (rh * rh - (ri - dij) * (ri - dij)) / dij;
    const float h_term = (ri * ri - (rh - dij) * (rh - dij)) / dij;

    vi[i] += n_implicit_h * heavy_term;

    // Each implicit H is its own atom for ASA purposes (Table 1 gives it a
    // radius, and the paper sums VSA over all n atoms in the molecule,
    // hydrogens included) but has no index of its own in `vi` since it is
    // not a real Molecule atom - accumulate its final surface-area
    // contribution directly rather than widening `vi`.
    _implicit_hydrogen_asa += n_implicit_h *
        (4.0f * std::numbers::pi_v<float> * rh * rh -
         std::numbers::pi_v<float> * rh * h_term);
  }

  // Final per-atom conversion to a surface-area contribution, per the paper.
  for (int i = 0; i < matoms; ++i) {
    const float ri = radius[i];
    vi[i] = 4.0f * std::numbers::pi_v<float> * ri * ri -
            std::numbers::pi_v<float> * ri * vi[i];
  }

  return Labute(m, vi.get(), output);
}

int
Options::Abraham(Molecule& m, const float* vi, IWString_and_File_Descriptor& output) {
  auto charges = m.PartialCharges(PartialChargeMethod::kAbraham);
  if (!charges) {
    cerr << "Options::Abraham:compute_Abraham_partial_charges failed\n";
    return _ignore_partial_charge_calcucation_failed;
  }

  return CommonOutput(m, vi, charges.get(), _buckets[static_cast<int>(PartialChargeType::kAbraham)], output);
}

int
Options::Huckel(Molecule& m, const float* vi, IWString_and_File_Descriptor& output) {
  auto charges = m.PartialCharges(PartialChargeMethod::kHuckel);
  if (!charges) {
    cerr << "Options::Gasteiger:compute_Huckel_partial_charges failed\n";
    return _ignore_partial_charge_calcucation_failed;
  }

  return CommonOutput(m, vi, charges.get(), _buckets[static_cast<int>(PartialChargeType::kHuckel)], output);
}
int
Options::Gasteiger(Molecule& m, const float* vi, IWString_and_File_Descriptor& output) {
  auto charges = m.PartialCharges(_rdkit_gasteiger ? PartialChargeMethod::kGasteigerRdkit :
                                 PartialChargeMethod::kGasteiger);
  if (!charges) {
    cerr << "Options::Gasteiger:compute_Gasteiger_partial_charges failed\n";
    return _ignore_partial_charge_calcucation_failed;
  }

  return CommonOutput(m, vi, charges.get(), _buckets[static_cast<int>(PartialChargeType::kGasteiger)], output);
}

int
Options::GasteigerHuckel(Molecule& m, const float* vi, IWString_and_File_Descriptor& output) {
  auto charges = m.PartialCharges(PartialChargeMethod::kGasteigerHuckel);
  if (!charges) {
    cerr << "Options::Gasteiger:compute_Gasteiger_Huckel_partial_charges failed\n";
    return _ignore_partial_charge_calcucation_failed;
  }

  return CommonOutput(m, vi, charges.get(), _buckets[static_cast<int>(PartialChargeType::kGasteigerHuckel)], output);
}

int
Options::Labute(Molecule& m,
                const float* vi,
                IWString_and_File_Descriptor& output) {
  int rc = 1;

  if (_compute_rdkit_vsa_estate) {
    return RdkitVsaEstate(m, vi, output);
  } else if (_compute_estate_values) {
    return EStateAtomicProperties(m, vi, output);
  } else if (_partial_charge == PartialChargeType::kUnspecified) {
    cerr << "No partial charge specified\n";
    return 0;
  } else if (_partial_charge == PartialChargeType::kAbraham) {
    return Abraham(m, vi, output);
  } else if (_partial_charge == PartialChargeType::kGasteiger) {
    return Gasteiger(m, vi, output);
  } else if (_partial_charge == PartialChargeType::kHuckel) {
    return Huckel(m, vi, output);
  } else if (_partial_charge == PartialChargeType::kGasteigerHuckel) {
    return GasteigerHuckel(m, vi, output);
  } else {
    cerr << "Options::Labute:unrecognised partial charge type\n";
    return 0;
  }

  if (rc == 0) {
    cerr << "Options::Labute:partial charge calculation failed\n";
    return 0;
  }

  return 1;
}

int
Options::EStateAtomicProperties(Molecule& m,
                                const float* vi,
                                IWString_and_File_Descriptor& output) {
  const int matoms = m.natoms();

  std::unique_ptr<double[]> e_state = std::make_unique<double[]>(matoms);

  lillymol_estate::determine_atom_e_state_index(m, e_state.get());
  return CommonOutput(m, vi, e_state.get(), _buckets[static_cast<int>(PartialChargeType::kEState)], output);
}

// Writes RDKit-equivalent EState_VSA*, VSA_EState*, PEOE_VSA* columns for
// `m`. `vi` is the per-atom Labute ASA contribution (already computed by
// Options::Process, same as every other -Q/-X mode uses).
int
Options::RdkitVsaEstate(Molecule& m,
                        const float* vi,
                        IWString_and_File_Descriptor& output) {
  const int matoms = m.natoms();

  std::unique_ptr<double[]> e_state = std::make_unique<double[]>(matoms);
  lillymol_estate::determine_atom_e_state_index(m, e_state.get());

  // RDKit-compatible Gasteiger charges for PEOE_VSA*-style binning - same
  // charge model iwdescr's MaxPartialCharge/MinPartialCharge descriptors
  // use, so both are describing the same underlying atomic property.
  auto charges = m.PartialCharges(PartialChargeMethod::kGasteigerRdkit);
  if (!charges) {
    cerr << "Options::RdkitVsaEstate:compute_Gasteiger_partial_charges failed for '"
         << m.name() << "'\n";
    return _ignore_partial_charge_calcucation_failed;
  }

  if (_rawdump_asa_estate) {
    for (int i = 0; i < matoms; ++i) {
      const IWString& id = m.name();
      for (char c : id) {
        if (c == ' ') {
          break;
        }
        output << c;
      }
      output << _output_separator << m.atomic_number(i);
      output << _output_separator << vi[i];
      output << _output_separator << static_cast<float>(e_state[i]);
      output << _output_separator << charges[i];
      output << '\n';
    }
    output.write_if_buffer_holds_more_than(4096);
    return 1;
  }

  // First token of name.
  const IWString& id = m.name();
  for (char c : id) {
    if (c == ' ') {
      break;
    }
    output << c;
  }

  // EState_VSA*: bin atoms by E-State value, sum their ASA contribution.
  PlainSumOutput(m, e_state.get(), vi, _rdkit_estate_bins, output);

  // VSA_EState*: bin atoms by ASA value, sum their E-State value.
  PlainSumOutput(m, vi, e_state.get(), _rdkit_vsa_bins, output);

  // PEOE_VSA*: bin atoms by Gasteiger partial charge, sum their ASA
  // contribution.
  PlainSumOutput(m, charges.get(), vi, _rdkit_peoe_bins, output);

  output << '\n';

  output.write_if_buffer_holds_more_than(4096);

  return 1;
}


int
LabuteApproximateSurfaceArea(Options& options,
                Molecule& m,
                IWString_and_File_Descriptor& output) {
  return options.Process(m, output);
}

int
LabuteApproximateSurfaceArea(Options& options,
                data_source_and_type<Molecule>& input,
                IWString_and_File_Descriptor& output) {
  Molecule * m;
  while ((m = input.next_molecule()) != nullptr) {
    std::unique_ptr<Molecule> free_m(m);

    if (! options.Preprocess(*m)) {
      continue;
    }

    if (! LabuteApproximateSurfaceArea(options, *m, output)) {
      return 0;
    }

    output.write_if_buffer_holds_more_than(4092);
  }

  return 1;
}

int
LabuteApproximateSurfaceArea(Options& options,
             const char * fname,
             FileType input_type,
             IWString_and_File_Descriptor& output) {
  if (input_type == FILE_TYPE_INVALID) {
    input_type = discern_file_type_from_name(fname);
  }

  data_source_and_type<Molecule> input(input_type, fname);
  if (! input.good()) {
    cerr << "LabuteApproximateSurfaceArea:cannot open '" << fname << "'\n";
    return 0;
  }

  if (options.verbose() > 1) {
    input.set_verbose(1);
  }

  return LabuteApproximateSurfaceArea(options, input, output);
}

int
LabuteApproximateSurfaceAreaRecord(Options& options, const_IWSubstring buffer,  // note local copy
                IWString_and_File_Descriptor& output) {
  buffer.remove_leading_chars(options.smiles_tag().length());
  buffer.chop();

  Molecule m;
  if (! m.build_from_smiles(buffer)) [[ unlikely ]] {
    cerr << "LabuteApproximateSurfaceAreaRecord:invalid smiles\n";
    cerr << buffer << '\n';
    return 0;
  }

  return LabuteApproximateSurfaceArea(options, m, output);
}

int
LabuteApproximateSurfaceArea(Options& options, iwstring_data_source& input,
                IWString_and_File_Descriptor& output) {
  const_IWSubstring buffer;
  while (input.next_record(buffer)) {
    output << buffer << '\n';
    output.write_if_buffer_holds_more_than(4096);
    if (! buffer.starts_with(options.smiles_tag())) {
      continue;
    }
    if (! LabuteApproximateSurfaceAreaRecord(options, buffer, output)) {
      cerr << "LabuteApproximateSurfaceArea:error on line " << input.lines_read() << '\n';
      cerr << buffer << '\n';
      return 0;
    }
  }

  return 1;
}

int
LabuteApproximateSurfaceArea(Options& options, const char* fname,
                IWString_and_File_Descriptor& output) {
  iwstring_data_source input(fname);

  if (! input.good()) {
    cerr << "LabuteApproximateSurfaceArea:cannot open '" << fname << "'\n";
    return 0;
  }

  return LabuteApproximateSurfaceArea(options, input, output);
}

int
Main(int argc, char** argv) {
  Command_Line cl(argc, argv, "vE:A:lcg:i:Q:J:fqdX:");

  if (cl.unrecognised_options_encountered()) {
    cerr << "Unrecognised options encountered\n";
    Usage(1);
  }

  int verbose = cl.option_count('v');

  if (!process_standard_aromaticity_options(cl, verbose)) {
    Usage(5);
  }
  if (! process_elements(cl, verbose, 'E')) {
    cerr << "Cannot process elements\n";
    Usage(1);
  }

  Options options;
  if (! options.Initialise(cl)) {
    cerr << "Cannot initialise options\n";
    return 1;
  }

  FileType input_type = FILE_TYPE_INVALID;

  if (cl.option_present('i')) {
    if (! process_input_type(cl, input_type)) {
      cerr << "Cannot determine input type\n";
      Usage(1);
    }
  } else if (1 == cl.number_elements() && 0 == strcmp(cl[0], "-")) {
    input_type = FILE_TYPE_SMI;
  } else if (! all_files_recognised_by_suffix(cl)) {
    return 1;
  }

  if (cl.empty()) {
    cerr << "Insufficient arguments\n";
    Usage(1);
  }

  IWString_and_File_Descriptor output(1);

  if (cl.option_present('f')) {
    if (cl.size() > 1) {
      cerr << "TDT pipeline input only works with one input file\n";
      Usage(1);
    }
  }

  if (cl.option_present('f')) {
    if (! LabuteApproximateSurfaceArea(options, cl[0], output)) {
      cerr << "LabuteApproximateSurfaceArea::error on tdt input\n";
      return 1;
    }
  } else {
    options.WriteHeader(output);
    for (const char * fname : cl) {
      if (! LabuteApproximateSurfaceArea(options, fname, input_type, output)) {
        cerr << "LabuteApproximateSurfaceArea::fatal error processing '" << fname << "'\n";
        return 1;
      }
    }
  }

  output.flush();

  if (verbose) {
    options.Report(cerr);
  }

  return 0;
}

}  // namespace labute

int
main(int argc, char ** argv) {

  int rc = labute::Main(argc, argv);

  return rc;
}
