// Named-reagent product assembly using the CLI's shared generator.
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "Molecule_Lib/standardise.h"

#include "Molecule_Tools/make_these_molecules_lib.h"
#include "nanobind/lillymol_nb_internal.h"
#include <nanobind/nanobind.h>

namespace lillymol_nb {
namespace {

// Accept a path or iterable of paths, including pathlib.Path. Keep filesystem
// conversion here, rather than teaching the chemistry library about Python.
IWString
PathString(nb::handle value) {
  nb::object path = nb::steal<nb::object>(PyOS_FSPath(value.ptr()));
  if (!path.is_valid()) {
    throw nb::python_error();
  }
  if (!nb::isinstance<nb::str>(path)) {
    throw nb::type_error("Filenames must be str or path-like objects returning str");
  }
  const std::string text = nb::cast<std::string>(path);
  if (text.empty() || text.find('\0') != std::string::npos) {
    throw nb::value_error("Filenames must be nonempty and contain no null characters");
  }
  return IWString(text);
}

std::vector<IWString>
Paths(nb::handle value) {
  if (nb::isinstance<nb::str>(value) ||
      PyObject_HasAttrString(value.ptr(), "__fspath__")) {
    return {PathString(value)};
  }
  nb::object iterator = nb::steal<nb::object>(PyObject_GetIter(value.ptr()));
  if (!iterator.is_valid()) {
    throw nb::python_error();
  }
  std::vector<IWString> result;
  while (PyObject* next = PyIter_Next(iterator.ptr())) {
    nb::object item = nb::steal<nb::object>(next);
    result.push_back(PathString(item));
  }
  if (PyErr_Occurred()) {
    throw nb::python_error();
  }
  if (result.empty()) {
    throw nb::value_error("At least one input filename is required");
  }
  return result;
}

void
CheckReadable(const std::vector<IWString>& paths) {
  for (const IWString& path : paths) {
    const std::string filename = path.AsString();
    if (filename == "-") {  // The molecule reader supports stdin.
      continue;
    }
    std::ifstream probe(filename);
    if (!probe) {
      PyErr_SetFromErrnoWithFilename(PyExc_OSError, filename.c_str());
      throw nb::python_error();
    }
  }
}

std::vector<IWString>
ReagentIds(nb::handle value) {
  if (nb::isinstance<nb::str>(value) || PyBytes_Check(value.ptr())) {
    throw nb::type_error(
        "reagent_ids must be an iterable of strings, not a single string");
  }
  nb::object iterator = nb::steal<nb::object>(PyObject_GetIter(value.ptr()));
  if (!iterator.is_valid()) {
    throw nb::python_error();
  }
  std::vector<IWString> result;
  while (PyObject* next = PyIter_Next(iterator.ptr())) {
    nb::object item = nb::steal<nb::object>(next);
    if (!nb::isinstance<nb::str>(item)) {
      throw nb::type_error("Each reagent identifier must be a string");
    }
    result.emplace_back(nb::cast<std::string>(item));
  }
  if (PyErr_Occurred()) {
    throw nb::python_error();
  }
  return result;
}

make_these_molecules::Options
MakeOptions(bool largest_fragment, bool largest_product_fragment,
            bool remove_product_isotopes, bool take_first_match,
            bool allow_nonmatching_reagents, const std::string& separator) {
  make_these_molecules::Options options;
  options.set_reduce_reagents_to_largest_fragment(largest_fragment);
  options.set_reduce_products_to_largest_fragment(largest_product_fragment);
  options.set_remove_product_isotopes(remove_product_isotopes);
  options.set_take_first_match(take_first_match);
  options.set_allow_nonmatching_reagents(allow_nonmatching_reagents);
  options.set_component_separator(IWString(separator));
  return options;
}

class MakeTheseMolecules {
 private:
  make_these_molecules::Generator _generator;

 public:
  MakeTheseMolecules(nb::object reactions, bool standardize, bool largest_fragment,
                     bool largest_product_fragment, bool remove_product_isotopes,
                     bool take_first_match, bool allow_nonmatching_reagents,
                     const std::string& separator, bool legacy)
      : _generator(MakeOptions(largest_fragment, largest_product_fragment,
                               remove_product_isotopes, take_first_match,
                               allow_nonmatching_reagents, separator)) {
    if (standardize) {
      auto standardisation = std::make_unique<Chemical_Standardisation>();
      standardisation->activate_all();
      if (!_generator.SetStandardisation(std::move(standardisation))) {
        throw std::runtime_error(_generator.last_error().AsString());
      }
    }
    const auto paths = Paths(reactions);
    CheckReadable(paths);
    const auto format = legacy ? make_these_molecules::ReactionFormat::kLegacy
                               : make_these_molecules::ReactionFormat::kTextProto;
    if (!_generator.ReadReactions(paths, format)) {
      throw nb::value_error(_generator.last_error().AsString().c_str());
    }
  }

  std::vector<int>
  ReadReagents(nb::object filenames, std::optional<FileType> file_type) {
    if (_generator.ready()) {
      throw nb::value_error("Reagent sets have already been loaded");
    }
    const auto paths = Paths(filenames);
    if (paths.size() != static_cast<size_t>(_generator.number_reagent_sets())) {
      throw nb::value_error(("Expected " +
                             std::to_string(_generator.number_reagent_sets()) +
                             " reagent files, including the scaffold")
                                .c_str());
    }
    CheckReadable(paths);
    if (!_generator.ReadReagents(paths, file_type.value_or(FILE_TYPE_INVALID))) {
      throw nb::value_error(_generator.last_error().AsString().c_str());
    }
    std::vector<int> counts;
    counts.reserve(paths.size());
    for (int i = 0; i < _generator.number_reagent_sets(); ++i) {
      counts.push_back(_generator.number_reagents(i));
    }
    return counts;
  }

  std::unique_ptr<Molecule>
  Make(nb::object reagent_ids, const std::string& name_stem) {
    auto result = _generator.Make(ReagentIds(reagent_ids), IWString(name_stem));
    using make_these_molecules::Status;
    switch (result._status) {
      case Status::kSuccess:
        return std::move(result._product);
      case Status::kReagentDoesNotMatch:
      case Status::kReactionFailed:
        return nullptr;
      case Status::kUnknownReagent:
        PyErr_SetString(PyExc_KeyError, result._message.AsString().c_str());
        throw nb::python_error();
      case Status::kIncorrectReagentCount:
        throw nb::value_error(result._message.AsString().c_str());
      case Status::kNotReady:
        throw std::runtime_error(result._message.AsString());
    }
    throw std::runtime_error("Unexpected product generation status");
  }

  bool
  ready() const {
    return _generator.ready();
  }

  int
  number_reactions() const {
    return _generator.number_reactions();
  }

  int
  number_reagent_sets() const {
    return _generator.number_reagent_sets();
  }

  int
  NumberReagents(int reagent_set) const {
    if (!_generator.ready()) {
      throw std::runtime_error("Load reagent files before requesting reagent counts");
    }
    const int count = _generator.number_reagents(reagent_set);
    if (count < 0) {
      throw std::out_of_range("Reagent set index out of range");
    }
    return count;
  }

  std::string
  Repr() const {
    return "MakeTheseMolecules(reactions=" + std::to_string(number_reactions()) +
           ", reagent_sets=" + std::to_string(number_reagent_sets()) +
           ", ready=" + (ready() ? "True)" : "False)");
  }
};

}  // namespace

void
BindMakeTheseMolecules(nb::module_& m) {
  nb::class_<MakeTheseMolecules>(m, "MakeTheseMolecules")
      .def(nb::init<nb::object, bool, bool, bool, bool, bool, bool, const std::string&,
                    bool>(),
           nb::arg("reactions"), nb::kw_only(), nb::arg("standardize") = false,
           nb::arg("largest_fragment") = false,
           nb::arg("largest_product_fragment") = false,
           nb::arg("remove_product_isotopes") = false,
           nb::arg("take_first_match") = false,
           nb::arg("allow_nonmatching_reagents") = false, nb::arg("separator") = " + ",
           nb::arg("legacy") = false,
           "Load reactions once; matching and preprocessing options are fixed")
      .def("read_reagents", &MakeTheseMolecules::ReadReagents, nb::arg("filenames"),
           nb::kw_only(), nb::arg("file_type") = nb::none(),
           "Load and match external reagent files; return counts per set, scaffold first")
      .def("make", &MakeTheseMolecules::Make, nb::arg("reagent_ids"), nb::kw_only(),
           nb::arg("name_stem") = "",
           "Return an owned product or None for a chemical failure; invalid IDs raise")
      .def_prop_ro("ready", &MakeTheseMolecules::ready)
      .def_prop_ro("number_reactions", &MakeTheseMolecules::number_reactions)
      .def_prop_ro("number_reagent_sets", &MakeTheseMolecules::number_reagent_sets)
      .def("number_reagents", &MakeTheseMolecules::NumberReagents, nb::arg("reagent_set"),
           "Reagent count in external set i; scaffold is set 0")
      .def("__repr__", &MakeTheseMolecules::Repr);
}

}  // namespace lillymol_nb
