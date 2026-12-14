// Suggest single substitutions supported by a saved local activity analysis.
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "google/protobuf/text_format.h"

#include "Foundational/cmdline/cmdline.h"
#include "Foundational/iwmisc/misc.h"

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/istream_and_type.h"
#include "Molecule_Lib/standardise.h"

#include "zlib.h"

#include "Molecule_Tools_Bdb/substituent_activity.pb.h"
#include "Molecule_Tools_Bdb/substituent_identification_lib.h"
#include "fmt/format.h"

namespace substituent_activity_generate {
using std::cerr;

void
Usage(int rc) {
  cerr << R"(Generate one-change products using measured local-context activity effects.
 -B <file>     binary Analysis protobuf from substituent_activity (required, or -T)
 -T <file>     Analysis textproto instead of binary; .gz inputs supported
 -D <dir>      increase or decrease the numeric endpoint (required)
 -u <n>        minimum distinct measured pairs (default 3)
 -m <delta>    minimum mean effect magnitude in the requested direction (default 0)
 -f <fraction> minimum fraction of deltas in the requested direction (default 0.5)
 -n <n>        maximum unique products per parent (default 100)
 -S <file>     product SMILES (default stdout, '-' also means stdout)
 -O <file>     optional TSV containing every product's transformation explanations
 -i <type>     input molecule type; stdin defaults to SMILES
 -v            report configuration and generation statistics
Preprocessing, chirality, atom typing and radius come from the saved analysis.
Both directions of each transformation are considered. Every product has exactly
one change. Products are deduplicated per parent, retaining their explanations.
The product limit controls output: all sites are still examined to collect the
explanations of retained products. Observed deltas are evidence, not predictions.
)";
  std::exit(rc);
}

// A compiled library rule refers back to a record and its direction here.
struct SelectedRule {
  int record;
  bool reverse;
  double mean;
  double fraction;
};

struct Product {
  std::string smiles;
  std::set<uint32_t> explanations;
};

class Options {
 private:
  int _verbose = 0;
  int _direction = 0;
  uint64_t _min_pairs = 3;
  double _min_effect = 0;
  double _min_fraction = 0.5;
  uint32_t _max_products = 100;
  substituent_activity_proto::Analysis _analysis;
  Chemical_Standardisation _standardisation;
  SubstituentIdentificationLookup _generator;
  std::vector<SelectedRule> _selected;
  IWString_and_File_Descriptor _output;
  IWString_and_File_Descriptor _explanations;
  uint64_t _read = 0;
  uint64_t _written = 0;
  uint64_t _parents_limited = 0;

  bool ReadAnalysis(const char* fname, bool text);
  bool ConfigurePreprocessing();
  bool ValidateEvidence() const;
  bool SelectRules();
  bool OpenOutputs(const Command_Line& cl);
  bool Process(Molecule& m);
  bool ProcessFile(const char* fname, FileType type);
  bool WriteProducts(const std::string& parent, const std::vector<Product>& products);

 public:
  int Run(int argc, char** argv);
};

bool
Options::ReadAnalysis(const char* fname, bool text) {
  // zlib transparently accepts uncompressed data as well as gzip. Duplicate
  // stdin's descriptor so closing the decoder does not close the caller's stdin.
  gzFile input =
      std::string(fname) == "-" ? gzdopen(dup(STDIN_FILENO), "rb") : gzopen(fname, "rb");
  if (!input) {
    cerr << "Cannot open analysis '" << fname << "'\n";
    return false;
  }
  std::string bytes;
  char buffer[32768];
  int n;
  while ((n = gzread(input, buffer, sizeof(buffer))) > 0) {
    bytes.append(buffer, n);
  }
  const bool read_ok = n == 0;
  const int closed = gzclose(input);
  if (!read_ok || closed != Z_OK ||
      (text ? !google::protobuf::TextFormat::ParseFromString(bytes, &_analysis)
            : !_analysis.ParseFromString(bytes))) {
    cerr << "Cannot read analysis protobuf '" << fname << "'\n";
    return false;
  }
  if (!_analysis.has_format_version() || _analysis.format_version() != 1 ||
      !_analysis.has_configuration()) {
    cerr << "Unsupported or missing analysis format version/configuration\n";
    return false;
  }
  return true;
}

bool
Options::ConfigurePreprocessing() {
  const auto& config = _analysis.configuration();
  if (!config.has_radius() || config.radius() >= std::numeric_limits<int>::max() ||
      !config.has_remove_chirality() || !config.largest_fragment() ||
      !config.discard_directional_bonds() || !config.single_bond_substitutions_only() ||
      config.attachment_isotope() != 1 || config.atom_typing().empty() ||
      config.fingerprint_algorithm() != "substituent_identification.ec.v1") {
    cerr << "Unsupported or incomplete analysis chemistry/fingerprint configuration\n";
    return false;
  }
  std::vector<std::string> args{"substituent_activity_generate"};
  for (const std::string& directive : config.aromaticity()) {
    if (directive.empty() || directive == "help") {
      cerr << "Invalid saved aromaticity directive\n";
      return false;
    }
    args.push_back("-A");
    args.push_back(directive);
  }
  for (const std::string& directive : config.standardisation()) {
    if (directive.empty() || directive == "help") {
      cerr << "Invalid saved standardisation directive\n";
      return false;
    }
    args.push_back("-g");
    args.push_back(directive);
  }
  std::vector<char*> argv;
  for (std::string& arg : args) {
    argv.push_back(arg.data());
  }
  Command_Line chemistry(argv.size(), argv.data(), "A:g:");
  if (!process_standard_aromaticity_options(chemistry, _verbose) ||
      (chemistry.option_present('g') &&
       !_standardisation.construct_from_command_line(chemistry, _verbose, 'g')) ||
      !_generator.SetAtomTyping(config.atom_typing())) {
    cerr << "Cannot reproduce analysis preprocessing/atom typing\n";
    return false;
  }
  if (_verbose) {
    cerr << "Endpoint '" << config.endpoint() << "' units '" << config.units()
         << "', radius " << config.radius() << ", atom typing " << config.atom_typing()
         << ", remove chirality " << config.remove_chirality() << '\n';
  }
  if (_analysis.provenance().capped_molecule_size()) {
    cerr << "Evidence contains " << _analysis.provenance().capped_molecule_size()
         << " generation-cap hits; observations may be incomplete\n";
  }
  return true;
}

bool
Options::ValidateEvidence() const {
  for (const auto& molecule : _analysis.molecule()) {
    if (molecule.id().empty() || molecule.smiles().empty() || !molecule.has_activity() ||
        !std::isfinite(molecule.activity())) {
      cerr << "Invalid measured molecule in analysis\n";
      return false;
    }
  }
  std::set<std::tuple<uint32_t, std::string, std::string>> seen;
  for (const auto& record : _analysis.transformation()) {
    const auto& stats = record.statistics();
    if (!record.has_context_bit() || record.from_fragment().empty() ||
        record.to_fragment().empty() || record.from_fragment() == record.to_fragment() ||
        !record.has_statistics() || stats.npairs() == 0 ||
        stats.npairs() != static_cast<uint64_t>(record.observation_size()) ||
        !stats.has_mean() || !std::isfinite(stats.mean()) || !stats.has_median() ||
        !std::isfinite(stats.median()) || !stats.has_fraction_positive() ||
        !std::isfinite(stats.fraction_positive()) ||
        (stats.npairs() > 1 &&
         (!stats.has_sd() || !std::isfinite(stats.sd()) || stats.sd() < 0)) ||
        !seen.emplace(record.context_bit(), record.from_fragment(), record.to_fragment())
             .second) {
      cerr << "Invalid or duplicate transformation evidence\n";
      return false;
    }
    uint64_t positive = 0, negative = 0, zero = 0;
    long double sum = 0;
    std::set<uint32_t> molecules;
    std::set<std::pair<uint32_t, uint32_t>> pairs;
    for (const auto& obs : record.observation()) {
      if (!obs.has_from_molecule() || !obs.has_to_molecule() || !obs.has_delta() ||
          obs.from_molecule() >= static_cast<uint32_t>(_analysis.molecule_size()) ||
          obs.to_molecule() >= static_cast<uint32_t>(_analysis.molecule_size()) ||
          obs.from_molecule() == obs.to_molecule() || !std::isfinite(obs.delta())) {
        cerr << "Invalid observation endpoints/delta\n";
        return false;
      }
      const std::pair<uint32_t, uint32_t> pair{
          std::min(obs.from_molecule(), obs.to_molecule()),
          std::max(obs.from_molecule(), obs.to_molecule())};
      if (!pairs.emplace(pair.first, pair.second).second) {
        cerr << "Repeated measured pair within one transformation/context\n";
        return false;
      }
      const double expected = _analysis.molecule(obs.to_molecule()).activity() -
                              _analysis.molecule(obs.from_molecule()).activity();
      if (!std::isfinite(expected) || std::abs(expected - obs.delta()) >
                                          1.0e-12 * std::max(1.0, std::abs(expected))) {
        cerr << "Observation delta disagrees with measured activities\n";
        return false;
      }
      positive += obs.delta() > 0;
      negative += obs.delta() < 0;
      zero += obs.delta() == 0;
      sum += obs.delta();
      molecules.insert(obs.from_molecule());
      molecules.insert(obs.to_molecule());
    }
    const double mean = sum / stats.npairs();
    if (positive != stats.positive() || negative != stats.negative() ||
        zero != stats.zero() || stats.nmolecules() != molecules.size() ||
        std::abs(mean - stats.mean()) > 1.0e-12 * std::max(1.0, std::abs(mean)) ||
        std::abs(stats.fraction_positive() -
                 static_cast<double>(positive) / stats.npairs()) > 1.0e-12) {
      cerr << "Summary statistics disagree with observations\n";
      return false;
    }
  }
  return true;
}

bool
Options::SelectRules() {
  std::vector<ContextualTransformation> rules;
  for (int i = 0; i < _analysis.transformation_size(); ++i) {
    const auto& record = _analysis.transformation(i);
    const auto& stats = record.statistics();
    if (stats.npairs() < _min_pairs) {
      continue;
    }
    for (bool reverse : {false, true}) {
      const double mean = reverse ? -stats.mean() : stats.mean();
      if (_direction * mean <= 0 || _direction * mean < _min_effect) {
        continue;
      }
      const bool positive = _direction * (reverse ? -1 : 1) > 0;
      const double fraction =
          static_cast<double>(positive ? stats.positive() : stats.negative()) /
          stats.npairs();
      if (fraction < _min_fraction) {
        continue;
      }
      const uint32_t id = _selected.size();
      _selected.push_back({i, reverse, mean, fraction});
      rules.push_back({id, record.context_bit(),
                       reverse ? record.to_fragment() : record.from_fragment(),
                       reverse ? record.from_fragment() : record.to_fragment()});
    }
  }
  if (_verbose || rules.empty()) {
    cerr << "Selected " << rules.size() << " directed transformations from "
         << _analysis.transformation_size() << " context records\n";
  }
  return _generator.SetContextualTransformations(_analysis.configuration().radius(),
                                                 rules);
}

bool
Options::OpenOutputs(const Command_Line& cl) {
  IWString smiles =
      cl.option_present('S') ? cl.string_value('S') : const_IWSubstring("-");
  IWString details =
      cl.option_present('O') ? cl.string_value('O') : const_IWSubstring("");
  if (cl.option_present('O') && smiles == "-" && details == "-") {
    cerr << "Product SMILES and explanations cannot both use stdout\n";
    return false;
  }
  std::vector<IWString> protected_files;
  protected_files.emplace_back(cl.option_present('B') ? cl.string_value('B')
                                                      : cl.string_value('T'));
  for (const char* fname : cl) {
    protected_files.emplace_back(fname);
  }
  for (const IWString& fname : {smiles, details}) {
    if (fname.empty()) {
      continue;
    }
    if (fname != "-") {
      for (const IWString& input : protected_files) {
        const auto same = iwmisc::SameFile(fname, input);
        if (!same || *same) {
          cerr << "Output aliases an input or cannot be checked: '" << fname << "'\n";
          return false;
        }
      }
    }
    protected_files.push_back(fname);
  }
  if (!_output.open(smiles.null_terminated_chars()) ||
      (cl.option_present('O') && !_explanations.open(details.null_terminated_chars()))) {
    cerr << "Cannot open output\n";
    return false;
  }
  if (_explanations.is_open()) {
    _explanations
        << "product_id\tparent_id\ttransformation\treverse\tradius\tbit"
           "\tfrom_fragment\tto_fragment\tnpairs\tnmolecules\tobserved_mean_delta"
           "\tobserved_median_delta\tsd\tfraction_requested_direction"
           "\tevidence_capped_sources\tcontext_smarts\n";
  }
  return true;
}

bool
Options::WriteProducts(const std::string& parent, const std::vector<Product>& products) {
  for (size_t i = 0; i < products.size(); ++i) {
    const Product& product = products[i];
    const std::string id =
        parent + ".act" + std::to_string(_read) + "." + std::to_string(i + 1);
    const SelectedRule& first = _selected[*product.explanations.begin()];
    const auto& first_stats = _analysis.transformation(first.record).statistics();
    _output << product.smiles << ' ' << id << " parent=" << parent
            << " observed_mean_delta=" << fmt::format("{:.3f}", first.mean)
            << " npairs=" << first_stats.npairs()
            << " fraction_direction=" << fmt::format("{:.3f}", first.fraction)
            << " explanations=" << product.explanations.size() << '\n';
    _output.write_if_buffer_holds_more_than(32768);
    if (!_explanations.is_open()) {
      continue;
    }
    for (uint32_t rule_id : product.explanations) {
      const SelectedRule& rule = _selected[rule_id];
      const auto& record = _analysis.transformation(rule.record);
      const auto& stats = record.statistics();
      const std::string sd = stats.has_sd() ? fmt::format("{:.3f}", stats.sd()) : "NA";
      _explanations << fmt::format(
          "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3f}\t{:.3f}\t{}\t{:.3f}\t{}\t{}\n",
          id, parent, rule.record, rule.reverse ? 1 : 0,
          _analysis.configuration().radius(), record.context_bit(),
          rule.reverse ? record.to_fragment() : record.from_fragment(),
          rule.reverse ? record.from_fragment() : record.to_fragment(), stats.npairs(),
          stats.nmolecules(), rule.mean, rule.reverse ? -stats.median() : stats.median(),
          sd, rule.fraction, _analysis.provenance().capped_molecule_size(),
          record.context_smarts());
      _explanations.write_if_buffer_holds_more_than(32768);
    }
  }
  _written += products.size();
  return true;
}

bool
Options::Process(Molecule& m) {
  ++_read;
  m.reduce_to_largest_fragment();
  m.revert_all_directional_bonds_to_non_directional();
  if (_analysis.configuration().remove_chirality()) {
    m.remove_all_chiral_centres();
  }
  if (_standardisation.active()) {
    _standardisation.process(m);
  }
  if (m.empty() || m.number_isotopic_atoms()) {
    cerr << "Empty molecule or unsupported isotope labels: '" << m.name() << "'\n";
    return false;
  }
  std::string parent = const_IWSubstring(m.name()).word(0).AsString();
  if (parent.empty()) {
    parent = "molecule";
  }
  const std::string parent_smiles = m.unique_smiles().AsString();
  std::unordered_map<std::string, size_t> index;
  std::vector<Product> products;
  uint64_t omitted_candidates = 0;
  const int rc =
      _generator.GenerateContextualProducts(m, [&](const ContextualProduct& generated) {
        Molecule& product = generated.molecule;
        if (_analysis.configuration().remove_chirality()) {
          product.remove_all_chiral_centres();
        }
        const std::string key = product.unique_smiles().AsString();
        if (key == parent_smiles) {
          return;
        }
        auto found = index.find(key);
        if (found != index.end()) {
          products[found->second].explanations.insert(generated.transformation_id);
        } else if (products.size() < _max_products) {
          index.emplace(key, products.size());
          products.push_back({key, {generated.transformation_id}});
        } else {
          ++omitted_candidates;
        }
      });
  if (!rc) {
    cerr << "Cannot generate products for '" << m.name() << "'\n";
    return false;
  }
  if (omitted_candidates) {
    ++_parents_limited;
    cerr << "Product limit for '" << parent << "': " << omitted_candidates
         << " additional candidate events omitted; all retained-product explanations "
            "collected\n";
  }
  return WriteProducts(parent, products);
}

bool
Options::ProcessFile(const char* fname, FileType type) {
  if (type == FILE_TYPE_INVALID) {
    type = std::string(fname) == "-" ? FILE_TYPE_SMI : discern_file_type_from_name(fname);
  }
  if (type == FILE_TYPE_INVALID) {
    cerr << "Cannot determine molecule type for '" << fname << "'\n";
    return false;
  }
  data_source_and_type<Molecule> input(type, fname);
  if (!input.good()) {
    cerr << "Cannot open molecules '" << fname << "'\n";
    return false;
  }
  while (Molecule* m = input.next_molecule()) {
    std::unique_ptr<Molecule> owned(m);
    if (!Process(*m)) {
      return false;
    }
  }
  return !input.connection_table_errors_encountered();
}

int
Options::Run(int argc, char** argv) {
  Command_Line cl(argc, argv, "vB:T:D:u:m:f:n:S:O:i:");
  if (cl.unrecognised_options_encountered() || cl.empty() ||
      cl.option_present('B') == cl.option_present('T') || !cl.option_present('D')) {
    Usage(1);
  }
  _verbose = cl.option_count('v');
  for (char flag : {'B', 'T', 'S', 'O', 'D'}) {
    if (cl.option_count(flag) > 1) {
      cerr << "Specify at most one -" << flag << "\n";
      return 1;
    }
  }
  const_IWSubstring direction = cl.string_value('D');
  if (direction == "increase") {
    _direction = 1;
  } else if (direction == "decrease") {
    _direction = -1;
  } else {
    cerr << "-D must be increase or decrease\n";
    return 1;
  }
  if ((cl.option_present('u') && (!cl.value('u', _min_pairs) || _min_pairs == 0)) ||
      (cl.option_present('m') && (!cl.value('m', _min_effect) || _min_effect < 0)) ||
      (cl.option_present('f') &&
       (!cl.value('f', _min_fraction) || _min_fraction < 0 || _min_fraction > 1)) ||
      (cl.option_present('n') && (!cl.value('n', _max_products) || _max_products == 0))) {
    cerr << "Invalid support, effect, fraction or product limit\n";
    return 1;
  }
  const char* analysis_file =
      cl.option_present('B') ? cl.option_value('B') : cl.option_value('T');
  if (std::string(analysis_file) == "-") {
    for (const char* fname : cl) {
      if (std::string(fname) == "-") {
        cerr << "Analysis and molecule input cannot both use stdin\n";
        return 1;
      }
    }
  }
  if (!ReadAnalysis(analysis_file, cl.option_present('T')) || !ConfigurePreprocessing() ||
      !ValidateEvidence() || !SelectRules() || !OpenOutputs(cl)) {
    return 1;
  }
  FileType type = FILE_TYPE_INVALID;
  if (cl.option_present('i') && !process_input_type(cl, type)) {
    return 1;
  }
  for (const char* fname : cl) {
    if (!ProcessFile(fname, type)) {
      return 1;
    }
  }
  if (!_output.flush() || (_explanations.is_open() && !_explanations.flush())) {
    cerr << "Cannot flush product output\n";
    return 1;
  }
  if (_verbose) {
    cerr << "Read " << _read << " molecules, wrote " << _written << " unique products; "
         << _parents_limited << " parents reached the product limit\n";
  }
  return 0;
}
}  // namespace substituent_activity_generate

int
main(int argc, char** argv) {
  substituent_activity_generate::Options options;
  return options.Run(argc, argv);
}
