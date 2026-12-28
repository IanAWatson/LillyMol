#include "julia/standardise.h"

#include <memory>
#include <string>
#include <vector>

#include "jlcxx/array.hpp"
#include "Foundational/cmdline/cmdline.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/standardise.h"

namespace {
class Standardisation {
 private:
  std::unique_ptr<Chemical_Standardisation> _standardisation =
      std::make_unique<Chemical_Standardisation>();

  std::vector<std::string> _directives;

  bool ConfigureRules(const std::vector<std::string>& directives) {
    auto candidate = std::make_unique<Chemical_Standardisation>();
    if (directives.size() > 0) {
      // Use the CLI parser, preserving directive order and whitespace in paths.
      std::vector<std::string> arguments = {"julia_standardise"};
      for (const std::string& directive : directives) {
        // The CLI handles help by calling exit; never allow that from a binding.
        if (directive == "help" || directive.empty()) return false;
        arguments.emplace_back("-g");
        arguments.emplace_back(directive);
      }
      std::vector<char*> argv;
      argv.reserve(arguments.size());
      for (std::string& argument : arguments) argv.push_back(argument.data());
      argv.push_back(nullptr);
      Command_Line cl(arguments.size(), argv.data(), "g:");
      if (cl.unrecognised_options_encountered() ||
          !candidate->construct_from_command_line(cl, 0, 'g') || !candidate->ok()) {
        return false;
      }
    }
    _standardisation.swap(candidate);
    _directives = directives;
    return true;
  }

 public:
  bool Configure(jlcxx::ArrayRef<const char*> directives) {
    std::vector<std::string> rules;
    rules.reserve(directives.size());
    for (const char* directive : directives) rules.emplace_back(directive);
    return ConfigureRules(rules);
  }

  bool ActivateAll() {
    auto rules = _directives;
    rules.emplace_back("all");
    return ConfigureRules(rules);
  }
  bool Active() const { return _standardisation->active() != 0; }
  int Process(Molecule& molecule) {
    return molecule.natoms() == 0 ? 0 : _standardisation->process(molecule);
  }
};
}  // namespace

void BindJuliaStandardise(jlcxx::Module& mod) {
  mod.add_type<Standardisation>("_NativeStandardisation").constructor<>();
  mod.method("_standardise_configure", [](Standardisation& s, jlcxx::ArrayRef<const char*> rules) {
    return s.Configure(rules);
  });
  mod.method("_standardise_activate_all", [](Standardisation& s) { return s.ActivateAll(); });
  mod.method("_standardise_active", [](const Standardisation& s) { return s.Active(); });
  mod.method("_standardise_process", [](Standardisation& s, Molecule& m) { return s.Process(m); });
  mod.method("_reduce_largest_carefully", [](Molecule& m) {
    if (m.natoms() > 0) m.reduce_to_largest_fragment_carefully();
  });
  mod.method("_remove_chiral_centres", [](Molecule& m) { m.remove_all_chiral_centres(); });
  mod.method("_remove_isotopes", [](Molecule& m, bool unset_h) { m.unset_isotopes(unset_h); });
  mod.method("_remove_directional_bonds", [](Molecule& m) {
    m.revert_all_directional_bonds_to_non_directional();
  });
}
