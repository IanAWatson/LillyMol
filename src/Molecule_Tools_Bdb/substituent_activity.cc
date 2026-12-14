// Observed activity changes for substitutions generated in a fixed local context.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "google/protobuf/text_format.h"

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/data_source/iwstring_data_source.h"
#include "Foundational/iwmisc/misc.h"

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/standardise.h"

#include "Molecule_Tools_Bdb/substituent_activity.pb.h"
#include "Molecule_Tools_Bdb/substituent_identification_lib.h"
#include "fmt/format.h"

namespace substituent_activity {
using std::cerr;

void
Usage(int rc) {
  cerr << R"(Collect measured activity changes for local-context substituent replacements.
 -d <db>       fragment database built by substituent_identification (repeatable)
 -Y bit2smt=<db> donor context SMARTS database, required
 -R <n>        one exact context radius, required; no fallback to smaller radii
 -X <file>     activities: identifier and numeric value, optional header
 -S <file>     optional tab-separated transformation/context summary ('-' for stdout)
 -O <file>     optional tab-separated individual observations
 -B <file>     optional binary Analysis protobuf, full precision ('-' for stdout)
 -T <file>     optional Analysis textproto, full precision ('-' for stdout)
 -e <name>     endpoint name (default activity header, if present)
 -Y units=<text> endpoint units/scale description; no conversion is performed
 -c            remove chirality; use the same policy as the database builder
 -g ...        chemical standardisation; must match database construction
 -l            largest fragment (always enabled, as in the database builder)
 -P <type>     atom typing, must match database (default UST:AFUY)
 -M <n>        maximum atoms in added fragments (default 4)
 -u <n>        minimum donor examples (default 1)
 -Y maxgen=<n> generation cap per molecule (default 10000); cap hits are reported
 -i <type>     input molecule format
 -A ...        aromaticity options
 -v            verbose statistics
Specify at least one of -S, -O, -B or -T; at most one may use stdout.
Uses full product structure identity to find measured partners, not donor activities.
Delta = activity(to) - activity(from), after ordering fragment names consistently.
Existing isotope labels are unsupported: isotopes are reserved for attachment points.
Directional bond stereo is discarded, as in the database builder. Tetrahedral stereo
is retained unless -c is given. No scaling or interpretation of activity is applied.
)";
  std::exit(rc);
}

struct MeasuredMolecule {
  std::unique_ptr<Molecule> molecule;
  std::string id;
  double activity;
};

struct Observation {
  size_t from;
  size_t to;
  double delta;
};

struct Group {
  std::string context;
  std::vector<Observation> observations;
  std::set<std::pair<size_t, size_t>> pairs;
};

// Fragment strings retain isotope 1 at the attachment atom. All cuts are single
// bonds in this first implementation; multiple-bond additions are excluded.
using GroupKey = std::tuple<std::string, std::string, uint32_t>;

class Options {
 private:
  int _verbose = 0;
  int _radius = -1;
  bool _remove_chirality = false;
  bool _failed = false;
  Chemical_Standardisation _standardisation;
  SubstituentIdentificationLookup _lookup;
  std::vector<MeasuredMolecule> _molecules;
  std::unordered_map<std::string, double> _activities;
  std::unordered_map<std::string, size_t> _structure_index;
  std::unordered_set<std::string> _ids;
  std::unordered_map<std::string, std::string> _fragment_cache;
  std::map<GroupKey, Group> _groups;
  uint64_t _generated = 0;
  uint64_t _duplicates = 0;
  uint64_t _observations = 0;
  uint64_t _capped = 0;
  substituent_activity_proto::Configuration _configuration;
  substituent_activity_proto::Provenance _provenance;

  bool ReadActivities(const char* fname);
  bool ReadMolecules(const char* fname, FileType input_type);
  bool AddMolecule(std::unique_ptr<Molecule> m);
  bool FragmentKey(const std::string& fragment, std::string& key);
  void Observe(size_t source, const SubstituentReplacementEvent& event);
  bool Analyse();
  substituent_activity_proto::Analysis BuildProto() const;
  bool WriteProto(const Command_Line& cl) const;
  bool Write(IWString_and_File_Descriptor* summary,
             IWString_and_File_Descriptor* observations);

 public:
  int Run(int argc, char** argv);
};

bool
Options::ReadActivities(const char* fname) {
  iwstring_data_source input(fname);
  if (!input.good()) {
    cerr << "Cannot open activities '" << fname << "'\n";
    return false;
  }
  input.set_dos(1);
  const_IWSubstring line;
  bool first = true;
  while (input.next_record(line)) {
    if (line.empty() || line.starts_with('#')) {
      continue;
    }
    const_IWSubstring id, token;
    int i = 0;
    if (!line.nextword(id, i) || !line.nextword(token, i)) {
      cerr << "Expected identifier and activity at line " << input.lines_read() << '\n';
      return false;
    }
    double activity;
    if (!token.numeric_value(activity)) {
      if (first && (id == "Id" || id == "ID" || id == "Name")) {
        if (!_configuration.has_endpoint()) {
          _configuration.set_endpoint(token.AsString());
        }
        first = false;
        continue;
      }
      cerr << "Invalid activity at line " << input.lines_read() << ": " << line << '\n';
      return false;
    }
    first = false;
    if (!_activities.emplace(id.AsString(), activity).second) {
      cerr << "Duplicate activity identifier '" << id << "'\n";
      return false;
    }
  }
  return !_activities.empty();
}

bool
Options::AddMolecule(std::unique_ptr<Molecule> m) {
  if (m->empty()) {
    cerr << "Empty molecule '" << m->name() << "'\n";
    return false;
  }
  m->reduce_to_largest_fragment();
  m->revert_all_directional_bonds_to_non_directional();
  if (_remove_chirality) {
    m->remove_all_chiral_centres();
  }
  if (_standardisation.active()) {
    _standardisation.process(*m);
  }
  if (m->number_isotopic_atoms()) {
    cerr << "Input isotopes conflict with attachment labels: '" << m->name() << "'\n";
    return false;
  }
  const_IWSubstring name(m->name());
  const std::string id = name.word(0).AsString();
  if (id.empty() || !_ids.insert(id).second) {
    cerr << "Empty or duplicate molecule identifier '" << id << "'\n";
    return false;
  }
  auto activity = _activities.find(id);
  if (activity == _activities.end()) {
    cerr << "No activity for '" << id << "'\n";
    return false;
  }
  const std::string key = m->unique_smiles().AsString();
  auto existing = _structure_index.find(key);
  if (existing != _structure_index.end()) {
    const auto& previous = _molecules[existing->second];
    if (previous.activity != activity->second) {
      cerr << "Conflicting activities for identical structures: " << previous.id
           << " and " << id << '\n';
      return false;
    }
    ++_duplicates;
    return true;
  }
  _structure_index.emplace(key, _molecules.size());
  _molecules.push_back({std::move(m), id, activity->second});
  return true;
}

bool
Options::ReadMolecules(const char* fname, FileType input_type) {
  if (input_type == FILE_TYPE_INVALID) {
    input_type = discern_file_type_from_name(fname);
  }
  if (input_type == FILE_TYPE_INVALID) {
    cerr << "Cannot determine input type for '" << fname << "'\n";
    return false;
  }
  data_source_and_type<Molecule> input(input_type, fname);
  if (!input.good()) {
    cerr << "Cannot open molecules '" << fname << "'\n";
    return false;
  }
  while (Molecule* m = input.next_molecule()) {
    if (!AddMolecule(std::unique_ptr<Molecule>(m))) {
      return false;
    }
  }
  return !input.connection_table_errors_encountered();
}

bool
Options::FragmentKey(const std::string& fragment, std::string& key) {
  if (fragment.empty() || fragment == "H") {
    key = "H";
    return true;
  }
  auto found = _fragment_cache.find(fragment);
  if (found != _fragment_cache.end()) {
    key = found->second;
    return true;
  }
  Molecule m;
  if (!m.build_from_smiles(fragment)) {
    cerr << "Invalid replacement fragment '" << fragment << "'\n";
    return false;
  }
  if (_remove_chirality) {
    m.remove_all_chiral_centres();
  }
  key = m.unique_smiles().AsString();
  _fragment_cache.emplace(fragment, key);
  return true;
}

void
Options::Observe(size_t source, const SubstituentReplacementEvent& event) {
  if (_failed) {
    return;
  }
  std::string product_key;
  if (_remove_chirality && event.molecule.chiral_centres()) {
    Molecule copy(event.molecule);
    copy.remove_all_chiral_centres();
    product_key = copy.unique_smiles().AsString();
  } else {
    product_key = event.molecule.unique_smiles().AsString();
  }
  auto target = _structure_index.find(product_key);
  if (target == _structure_index.end() || target->second == source) {
    return;
  }
  if (event.context_smarts.empty()) {
    cerr << "Missing context SMARTS for bit " << event.bit << " at radius "
         << event.radius << '\n';
    _failed = true;
    return;
  }
  std::string lost, added;
  if (!FragmentKey(event.fragment_lost, lost) ||
      !FragmentKey(event.fragment_added, added)) {
    _failed = true;
    return;
  }
  if (lost == added) {
    return;
  }
  size_t from = source, to = target->second;
  if (lost > added) {
    std::swap(lost, added);
    std::swap(from, to);
  }
  const double delta = _molecules[to].activity - _molecules[from].activity;
  if (!std::isfinite(delta)) [[unlikely]] {
    cerr << "Activity difference overflow: " << _molecules[from].id << " and "
         << _molecules[to].id << '\n';
    _failed = true;
    return;
  }
  Group& group = _groups[{lost, added, event.bit}];
  const auto pair = std::minmax(from, to);
  if (!group.pairs.emplace(pair.first, pair.second).second) {
    return;
  }
  if (group.context.empty()) {
    group.context = event.context_smarts;
  }
  group.observations.push_back({from, to, delta});
  ++_observations;
}

bool
Options::Analyse() {
  for (size_t i = 0; i < _molecules.size(); ++i) {
    // Generation temporarily changes atom and bond data; preserve measured inputs.
    Molecule m(*_molecules[i].molecule);
    SubstituentAnalysisGeneration statistics;
    if (!_lookup.AnalyseReplacements(
            m, [this, i](const auto& event) { Observe(i, event); }, statistics) ||
        _failed) {
      return false;
    }
    _generated += statistics.generated;
    if (statistics.limit_reached) {
      ++_capped;
      _provenance.add_capped_molecule(i);
      cerr << "Generation cap reached for '" << _molecules[i].id
           << "'; observations may be incomplete\n";
    }
  }
  return true;
}

// Linear interpolation between adjacent order statistics.
double
Quantile(const std::vector<double>& values, double fraction) {
  const double position = fraction * (values.size() - 1);
  const size_t lower = static_cast<size_t>(position);
  const size_t upper = std::min(lower + 1, values.size() - 1);
  return (1.0 - (position - lower)) * values[lower] + (position - lower) * values[upper];
}

// Keep calculations at full precision. Format only at the output boundary,
// without narrowing to float or relying on platform-specific iostream rounding.
std::string
FormatNumber(double value) {
  std::string result = fmt::format("{:.3f}", value);
  const size_t decimal = result.find('.');
  if (decimal != std::string::npos) {
    while (result.back() == '0') {
      result.pop_back();
    }
    if (result.back() == '.') {
      result.pop_back();
    }
  }
  if (result == "-0") {
    return "0";
  }
  return result;
}

// Both export formats use the same statistics. No rounded table values enter
// the protobuf, and single-pair SD remains absent rather than being set to zero.
substituent_activity_proto::Statistics
Summarise(const Group& group) {
  substituent_activity_proto::Statistics result;
  std::vector<double> deltas;
  deltas.reserve(group.observations.size());
  std::set<size_t> molecules;
  long double sum = 0;
  uint64_t positive = 0, negative = 0, zero = 0;
  for (const Observation& obs : group.observations) {
    deltas.push_back(obs.delta);
    sum += obs.delta;
    positive += obs.delta > 0;
    negative += obs.delta < 0;
    zero += obs.delta == 0;
    molecules.insert(obs.from);
    molecules.insert(obs.to);
  }
  std::sort(deltas.begin(), deltas.end());
  const long double mean = sum / deltas.size();
  long double variance = 0;
  for (double d : deltas) {
    variance += (d - mean) * (d - mean);
  }
  result.set_npairs(deltas.size());
  result.set_nmolecules(molecules.size());
  result.set_mean(mean);
  result.set_median(Quantile(deltas, 0.5));
  if (deltas.size() > 1) {
    result.set_sd(std::sqrt(variance / (deltas.size() - 1)));
  }
  result.set_q25(Quantile(deltas, 0.25));
  result.set_q75(Quantile(deltas, 0.75));
  result.set_min(deltas.front());
  result.set_max(deltas.back());
  result.set_fraction_positive(static_cast<double>(positive) / deltas.size());
  result.set_positive(positive);
  result.set_negative(negative);
  result.set_zero(zero);
  return result;
}

substituent_activity_proto::Analysis
Options::BuildProto() const {
  substituent_activity_proto::Analysis result;
  result.set_format_version(1);
  *result.mutable_configuration() = _configuration;
  *result.mutable_provenance() = _provenance;
  auto& provenance = *result.mutable_provenance();
  provenance.set_generated_candidates(_generated);
  provenance.set_observations(_observations);
  provenance.set_duplicate_measurements_collapsed(_duplicates);
  for (const MeasuredMolecule& measured : _molecules) {
    auto* m = result.add_molecule();
    m->set_id(measured.id);
    m->set_smiles(measured.molecule->unique_smiles().AsString());
    m->set_activity(measured.activity);
  }
  for (const auto& [key, group] : _groups) {
    const auto& [lost, added, bit] = key;
    auto* transformation = result.add_transformation();
    transformation->set_from_fragment(lost);
    transformation->set_to_fragment(added);
    transformation->set_context_bit(bit);
    transformation->set_context_smarts(group.context);
    *transformation->mutable_statistics() = Summarise(group);
    for (const Observation& observation : group.observations) {
      auto* obs = transformation->add_observation();
      obs->set_from_molecule(observation.from);
      obs->set_to_molecule(observation.to);
      obs->set_delta(observation.delta);
    }
  }
  return result;
}

bool
Options::WriteProto(const Command_Line& cl) const {
  if (!cl.option_present('B') && !cl.option_present('T')) {
    return true;
  }
  const auto proto = BuildProto();
  for (char flag : {'B', 'T'}) {
    if (!cl.option_present(flag)) {
      continue;
    }
    std::string serialized;
    if (flag == 'B' ? !proto.SerializeToString(&serialized)
                    : !google::protobuf::TextFormat::PrintToString(proto, &serialized)) {
      cerr << "Cannot serialize analysis protobuf\n";
      return false;
    }
    IWString_and_File_Descriptor output;
    if (!output.open(cl.option_value(flag))) {
      cerr << "Cannot open analysis protobuf '" << cl.string_value(flag) << "'\n";
      return false;
    }
    // Length-aware chunks preserve embedded NUL bytes and use the buffered
    // stream's normal flushing path, including gzip when requested.
    constexpr size_t kBlockSize = 32768;
    for (size_t offset = 0; offset < serialized.size(); offset += kBlockSize) {
      const size_t n = std::min(kBlockSize, serialized.size() - offset);
      output.strncat(serialized.data() + offset, static_cast<int>(n));
      if (!output.flush()) {
        cerr << "Cannot write analysis protobuf to '" << cl.string_value(flag) << "'\n";
        return false;
      }
    }
    if (!output.close()) {
      cerr << "Cannot close analysis protobuf '" << cl.string_value(flag) << "'\n";
      return false;
    }
  }
  return true;
}

bool
Options::Write(IWString_and_File_Descriptor* summary,
               IWString_and_File_Descriptor* observations) {
  if (!summary && !observations) {
    return true;
  }
  if (summary) {
    *summary
        << "radius\tbit\tfrom_fragment\tto_fragment\tnpairs\tnmolecules\tmean\tmedian"
           "\tsd\tq25\tq75\tmin\tmax\tfraction_positive\tcontext_smarts\n";
  }
  if (observations) {
    *observations << "radius\tbit\tfrom_fragment\tto_fragment\tfrom_id\tto_id"
                     "\tfrom_activity\tto_activity\tdelta\tcontext_smarts\n";
  }
  // Ordered map traversal makes output deterministic and keeps explanations together.
  for (const auto& [key, group] : _groups) {
    const auto& [lost, added, bit] = key;
    if (observations) {
      for (const Observation& obs : group.observations) {
        std::ostringstream row;
        row << _radius << '\t' << bit << '\t' << lost << '\t' << added << '\t'
            << _molecules[obs.from].id << '\t' << _molecules[obs.to].id << '\t'
            << FormatNumber(_molecules[obs.from].activity) << '\t'
            << FormatNumber(_molecules[obs.to].activity) << '\t'
            << FormatNumber(obs.delta) << '\t' << group.context << '\n';
        *observations << row.str();
        observations->write_if_buffer_holds_more_than(32768);
      }
    }
    if (!summary) {
      continue;
    }
    const auto stats = Summarise(group);
    std::ostringstream row;
    row << _radius << '\t' << bit << '\t' << lost << '\t' << added << '\t'
        << stats.npairs() << '\t' << stats.nmolecules() << '\t'
        << FormatNumber(stats.mean()) << '\t' << FormatNumber(stats.median()) << '\t';
    if (stats.has_sd()) {
      row << FormatNumber(stats.sd());
    } else {
      row << "NA";
    }
    row << '\t' << FormatNumber(stats.q25()) << '\t' << FormatNumber(stats.q75()) << '\t'
        << FormatNumber(stats.min()) << '\t' << FormatNumber(stats.max()) << '\t'
        << FormatNumber(stats.fraction_positive()) << '\t' << group.context << '\n';
    *summary << row.str();
    summary->write_if_buffer_holds_more_than(32768);
  }
  return (!summary || summary->flush()) && (!observations || observations->flush());
}

int
Options::Run(int argc, char** argv) {
  Command_Line cl(argc, argv, "vd:Y:R:X:S:O:B:T:e:cg:lM:u:i:A:P:");
  DisplayDashHelpIfRequested(cl, 'Y', Usage);
  if (cl.unrecognised_options_encountered() || cl.empty() || !cl.option_present('d') ||
      !cl.option_present('R') || !cl.option_present('X') ||
      !(cl.option_present('S') || cl.option_present('O') || cl.option_present('B') ||
        cl.option_present('T'))) {
    Usage(1);
  }
  int stdout_outputs = 0;
  for (char flag : {'S', 'O', 'B', 'T'}) {
    if (cl.option_count(flag) > 1) {
      cerr << "Specify at most one -" << flag << " output\n";
      return 1;
    }
    stdout_outputs += cl.option_present(flag) && cl.string_value(flag) == "-";
  }
  if (stdout_outputs > 1) {
    cerr << "Only one output can use stdout\n";
    return 1;
  }
  if (cl.option_count('R') != 1) {
    cerr << "Specify exactly one -R radius\n";
    return 1;
  }
  _verbose = cl.option_count('v');
  _remove_chirality = cl.option_present('c');
  _configuration.set_remove_chirality(_remove_chirality);
  _configuration.set_largest_fragment(true);
  _configuration.set_discard_directional_bonds(true);
  _configuration.set_single_bond_substitutions_only(true);
  _configuration.set_attachment_isotope(1);
  _configuration.set_fingerprint_algorithm("substituent_identification.ec.v1");
  _configuration.set_atom_typing(cl.option_present('P') ? cl.std_string_value('P')
                                                        : "UST:AFUY");
  if (cl.option_present('e')) {
    _configuration.set_endpoint(cl.std_string_value('e'));
  }
  for (int i = 0; i < cl.option_count('g'); ++i) {
    _configuration.add_standardisation(cl.std_string_value('g', i));
  }
  for (int i = 0; i < cl.option_count('A'); ++i) {
    _configuration.add_aromaticity(cl.std_string_value('A', i));
  }
  if (!process_standard_aromaticity_options(cl, _verbose)) {
    return 1;
  }
  if (cl.option_present('g') &&
      !_standardisation.construct_from_command_line(cl, _verbose, 'g')) {
    return 1;
  }
  if (!cl.value('R', _radius) || _radius < 0) {
    cerr << "Invalid exact radius\n";
    return 1;
  }
  int max_atoms = 4;
  uint32_t min_examples = 1;
  uint32_t maxgen = 10000;
  if ((cl.option_present('M') && (!cl.value('M', max_atoms) || max_atoms < 1)) ||
      (cl.option_present('u') && (!cl.value('u', min_examples) || min_examples < 1))) {
    cerr << "Invalid fragment size or support\n";
    return 1;
  }
  std::string context;
  for (int i = 0; i < cl.option_count('Y'); ++i) {
    const_IWSubstring option = cl.string_value('Y', i);
    if (option.starts_with("bit2smt=")) {
      option.remove_leading_chars(8);
      context = option.AsString();
    } else if (option.starts_with("maxgen=")) {
      option.remove_leading_chars(7);
      if (!option.numeric_value(maxgen) || maxgen == 0) {
        cerr << "Invalid generation cap\n";
        return 1;
      }
    } else if (option.starts_with("units=")) {
      option.remove_leading_chars(6);
      _configuration.set_units(option.AsString());
    } else {
      cerr << "Unknown -Y qualifier '" << option << "'\n";
      return 1;
    }
  }
  _configuration.set_radius(_radius);
  _configuration.set_max_added_fragment_atoms(max_atoms);
  _configuration.set_min_donor_examples(min_examples);
  _configuration.set_max_generated_per_molecule(maxgen);
  _provenance.set_activity_file(cl.std_string_value('X'));
  _provenance.set_context_database(context);
  for (const char* fname : cl) {
    _provenance.add_molecule_file(fname);
  }
  for (int i = 0; i < cl.option_count('d'); ++i) {
    _provenance.add_fragment_database(cl.std_string_value('d', i));
  }
  if (context.empty()) {
    cerr << "Must specify -Y bit2smt=<context database>\n";
    return 1;
  }
  for (int i = 0; i < cl.option_count('d'); ++i) {
    if (!_lookup.AddDatabase(cl.std_string_value('d', i))) {
      return 1;
    }
  }
  if (!_lookup.SetExactRadius(_radius)) {
    cerr << "Requested radius is not available in the fragment database\n";
    return 1;
  }
  if (!_lookup.OpenContextSmartsDatabase(context)) {
    return 1;
  }
  if (cl.option_present('P') && !_lookup.SetAtomTyping(cl.std_string_value('P'))) {
    cerr << "Invalid atom typing specification\n";
    return 1;
  }
  _lookup.set_default_new_molecule_starting_points(1);
  _lookup.set_write_fragments_added(1);
  _lookup.set_remove_isotopes_from_product(1);
  _lookup.set_max_substituent_size(max_atoms);
  _lookup.set_min_examples_needed_for_addition(min_examples);
  _lookup.set_max_molecules_per_input_molecule(maxgen);
  if (!ReadActivities(cl.option_value('X'))) {
    return 1;
  }
  FileType input_type = FILE_TYPE_INVALID;
  if (cl.option_present('i') && !process_input_type(cl, input_type)) {
    return 1;
  }
  for (const char* fname : cl) {
    if (!ReadMolecules(fname, input_type)) {
      return 1;
    }
  }
  if (_molecules.size() > std::numeric_limits<uint32_t>::max()) {
    cerr << "Too many measured molecules for protobuf indices\n";
    return 1;
  }
  if (_molecules.size() < 2) {
    cerr << "Need at least two distinct measured structures\n";
    return 1;
  }
  // Open outputs only after all input is ingested and analysis succeeds. Also
  // refuse aliases of inputs/databases, which must survive this operation.
  if (!Analyse()) {
    return 1;
  }
  std::vector<IWString> protected_files;
  for (const char* fname : cl) {
    protected_files.emplace_back(fname);
  }
  protected_files.emplace_back(cl.string_value('X'));
  protected_files.emplace_back(context);
  for (int i = 0; i < cl.option_count('d'); ++i) {
    protected_files.emplace_back(cl.string_value('d', i));
  }
  for (char flag : {'S', 'O', 'B', 'T'}) {
    if (!cl.option_present(flag)) {
      continue;
    }
    IWString fname = cl.string_value(flag);
    for (const IWString& input : protected_files) {
      if (fname == "-") {
        continue;
      }
      const auto same = iwmisc::SameFile(fname, input);
      if (!same || *same) {
        cerr << "Output aliases an input or cannot be checked: '" << fname << "'\n";
        return 1;
      }
    }
    protected_files.push_back(fname);
  }
  IWString_and_File_Descriptor summary, observations;
  if ((cl.option_present('S') && !summary.open(cl.option_value('S'))) ||
      (cl.option_present('O') && !observations.open(cl.option_value('O')))) {
    cerr << "Cannot open output\n";
    return 1;
  }
  if (!Write(cl.option_present('S') ? &summary : nullptr,
             cl.option_present('O') ? &observations : nullptr) ||
      !WriteProto(cl)) {
    cerr << "Cannot write output\n";
    return 1;
  }
  cerr << "Read " << _molecules.size() << " distinct structures; " << _duplicates
       << " identical duplicate measurements collapsed\nGenerated " << _generated
       << " candidates, retained " << _observations << " observations in "
       << _groups.size() << " transformation/context groups; " << _capped
       << " cap hits\n";
  return 0;
}
}  // namespace substituent_activity

int
main(int argc, char** argv) {
  substituent_activity::Options options;
  return options.Run(argc, argv);
}
