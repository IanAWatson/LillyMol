// Python interface to the existing minor_changes generator.
#include <fstream>
#include <limits>

#include "Foundational/iwmisc/proto_support.h"

#include "Molecule_Tools/minor_changes.h"
#include "nanobind/lillymol_nb_internal.h"

namespace lillymol_nb {
namespace {

minor_changes_data::MinorChangesData
DefaultMinorChangesConfig() {
  minor_changes_data::MinorChangesData config;
  config.set_change_carbon_to_nitrogen(true);
  config.set_change_carbon_to_oxygen(true);
  config.set_insert_ch2(true);
  config.set_remove_ch2(true);
  config.set_max_variants(1000);
  return config;
}

// Reject a supplied configuration that would silently enable the broad C++
// defaults, or enable only fragment operations with no supplied fragments.
// Eligibility within the actual input molecule is assessed by the generator.
bool
HasEnabledTransformations(const minor_changes_data::MinorChangesData& config) {
  return config.single_to_double_bond() || config.double_to_single_bond() ||
         config.unspiro() || config.make_three_membered_rings() ||
         config.change_carbon_to_nitrogen() || config.change_carbon_to_oxygen() ||
         config.change_nitrogen_to_carbon() || config.insert_ch2() ||
         config.remove_ch2() || config.destroy_aromatic_rings() ||
         config.destroy_aromatic_ring_systems() || config.swap_adjacent_atoms() ||
         config.remove_fragment_size() > 0 || config.remove_fused_aromatics() ||
         config.reaction_size() > 0 || config.file_of_reactions_size() > 0 ||
         ((config.add_fragments() || config.replace_terminal_fragments()) &&
          config.fragment_size() > 0) ||
         ((config.insert_fragments() || config.replace_inner_fragments()) &&
          config.bivalent_fragment_size() > 0);
}

void
CheckQuerySettings(const minor_changes_data::MinorChangesData& config) {
  // The command-line query dispatcher treats "help" as a request to exit.
  // It must be a configuration error when invoked from Python.
  for (const auto* queries :
       {&config.only_process_query(), &config.do_not_process_query()}) {
    for (const std::string& query : *queries) {
      if (query == "help") {
        throw nb::value_error(
            "'help' is not a query specification in a MinorChanges configuration");
      }
    }
  }
}

class MinorChanges {
 private:
  minor_changes::Options _generator;

 public:
  MinorChanges(const std::optional<std::string>& config_file,
               std::optional<int64_t> max_variants, bool remember_products)
      : _generator(remember_products) {
    if (max_variants && (*max_variants < 0 || static_cast<uint64_t>(*max_variants) >
                                                  std::numeric_limits<uint32_t>::max())) {
      throw nb::value_error(
          "max_variants must be between 0 and 4294967295 (0 is unlimited)");
    }
    if (config_file && config_file->empty()) {
      throw nb::value_error(
          "config_file cannot be empty; omit it to use the Python defaults");
    }
    minor_changes_data::MinorChangesData config;
    IWString filename;
    if (config_file) {
      filename = *config_file;
      if (auto expanded = filename.ExpandEnvironmentVariables(); expanded) {
        filename = *expanded;
      }
      const std::string path(filename.data(), filename.length());
      {
        std::ifstream probe(path);
        if (!probe) {
          PyErr_SetFromErrnoWithFilename(PyExc_OSError, path.c_str());
          throw nb::python_error();
        }
      }
      auto proto =
          iwmisc::ReadTextProtoCommentsOK<minor_changes_data::MinorChangesData>(filename);
      if (!proto) {
        throw nb::value_error("Cannot parse MinorChanges configuration");
      }
      config = std::move(*proto);
      if (!HasEnabledTransformations(config)) {
        throw nb::value_error(
            "MinorChanges configuration must enable at least one supported "
            "transformation, with fragments supplied when needed");
      }
    } else {
      config = DefaultMinorChangesConfig();
    }
    CheckQuerySettings(config);
    if (max_variants) {
      config.set_max_variants(*max_variants);
    }
    if (!_generator.SetConfig(config, filename)) {
      throw nb::value_error("Cannot initialise MinorChanges from the configuration");
    }
  }

  std::vector<std::unique_ptr<Molecule>>
  Generate(Molecule& mol) {
    if (mol.empty()) {
      throw nb::value_error("MinorChanges.generate requires a nonempty molecule");
    }
    resizable_array_p<Molecule> products;
    if (_generator.Process(mol, products) < 0) {
      throw std::runtime_error("MinorChanges product generation failed");
    }
    // Transfer pointers in reverse extraction order, preserving product order.
    // pop() relinquishes ownership without shifting the remaining pointers.
    std::vector<std::unique_ptr<Molecule>> result(products.size());
    for (size_t i = result.size(); i > 0; --i) {
      result[i - 1].reset(products.pop());
      if (result[i - 1]->name() != mol.name()) {
        result[i - 1]->set_name(mol.name());
      }
    }
    return result;
  }

  bool
  remember_products() const {
    return _generator.remember_products();
  }

  size_t
  MoleculeCacheSize() const {
    return _generator.MoleculeCacheSize();
  }

  void
  ClearMoleculeCache() {
    _generator.ClearMoleculeCache();
  }
};

}  // namespace

void
BindMinorChanges(nb::module_& m) {
  nb::class_<MinorChanges>(m, "MinorChanges")
      .def(nb::init<const std::optional<std::string>&, std::optional<int64_t>, bool>(),
           nb::kw_only(), nb::arg("config_file") = nb::none(),
           nb::arg("max_variants") = nb::none(), nb::arg("remember_products") = false,
           "Prepare a fixed configuration and cache mode; no input preprocessing")
      .def("generate", &MinorChanges::Generate, nb::arg("molecule"),
           "Return independently owned products without changing the input structure")
      .def_prop_ro("remember_products", &MinorChanges::remember_products,
                   "Whether structural identities are retained across calls")
      .def("molecule_cache_size", &MinorChanges::MoleculeCacheSize,
           "Number of cached structural identities, including parents")
      .def("clear_molecule_cache", &MinorChanges::ClearMoleculeCache,
           "Forget cached identities, retaining configuration, libraries and statistics");
}

}  // namespace lillymol_nb
