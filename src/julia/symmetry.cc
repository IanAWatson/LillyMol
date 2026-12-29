#include "julia/symmetry.h"

#include <cstdint>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

namespace {
jl_value_t* AtomLabels(Molecule& m, bool ranks) {
  jlcxx::Array<intptr_t> result(m.natoms());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  // Native raw-pointer accessors return nullptr for empty molecules.
  if (!m.empty()) {
    const int* labels = ranks ? m.canonical_ranks() : m.symmetry_classes();
    for (int i = 0; i < m.natoms(); ++i) data[i] = labels[i];
  }
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

jl_value_t* Equivalents(Molecule& m, int atom) {
  Set_of_Atoms equivalents;
  m.symmetry_equivalents(atom, equivalents);
  jlcxx::Array<intptr_t> result(equivalents.size());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  for (int i = 0; i < equivalents.number_elements(); ++i) data[i] = equivalents[i];
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}
}  // namespace

void BindJuliaSymmetry(jlcxx::Module& mod) {
  mod.method("_symmetry_classes", [](Molecule& m) { return AtomLabels(m, false); });
  mod.method("_canonical_ranks", [](Molecule& m) { return AtomLabels(m, true); });
  mod.method("_symmetry_class", [](Molecule& m, int atom) { return m.symmetry_class(atom); });
  mod.method("_canonical_rank", [](Molecule& m, int atom) { return m.canonical_rank(atom); });
  mod.method("_number_symmetry_classes", [](Molecule& m) { return m.number_symmetry_classes(); });
  mod.method("_symmetry_equivalents", &Equivalents);
}
