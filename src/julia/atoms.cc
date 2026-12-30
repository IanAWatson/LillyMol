#include "julia/atoms.h"

#include <cstdint>
#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

namespace {
int BondType(const Bond& bond) {
  if (bond.is_aromatic()) return 4;
  if (bond.is_single_bond()) return 1;
  if (bond.is_double_bond()) return 2;
  if (bond.is_triple_bond()) return 3;
  return 0;
}

jl_value_t* Connections(const Molecule& molecule, int atom) {
  jlcxx::Array<intptr_t> result(molecule.ncon(atom));
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  const Atom& a = *molecule.atomi(atom);
  for (int i = 0; i < a.ncon(); ++i) {
    data[i] = a.other(atom, i);
  }
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

jl_value_t* Bonds(Molecule& molecule) {
  molecule.compute_aromaticity_if_needed();
  jl_value_t* array_type = nullptr;
  jl_value_t* output = nullptr;
  JL_GC_PUSH2(&array_type, &output);
  array_type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 2);
  auto* array = jl_alloc_array_2d(array_type, 3, molecule.nedges());
  output = reinterpret_cast<jl_value_t*>(array);
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(array);
  for (const Bond* bond : molecule.bond_list()) {
    *data++ = bond->a1();
    *data++ = bond->a2();
    *data++ = BondType(*bond);
  }
  JL_GC_POP();
  return output;
}
}  // namespace

void BindJuliaAtoms(jlcxx::Module& mod) {
  mod.method("_formal_charge", [](const Molecule& m, int atom) { return m.formal_charge(atom); });
  mod.method("_isotope", [](const Molecule& m, int atom) { return m.isotope(atom); });
  mod.method("_is_aromatic", [](Molecule& m, int atom) { return m.is_aromatic(atom) != 0; });
  mod.method("_implicit_hydrogens", [](Molecule& m, int atom) { return m.implicit_hydrogens(atom); });
  mod.method("_explicit_hydrogens", [](Molecule& m, int atom) { return m.explicit_hydrogens(atom); });
  mod.method("_hcount", [](Molecule& m, int atom) { return m.hcount(atom); });
  mod.method("_ncon", [](const Molecule& m, int atom) { return m.ncon(atom); });
  mod.method("_nedges", [](const Molecule& m) { return m.nedges(); });
  mod.method("_set_isotope", [](Molecule& m, int atom, uint32_t label) { m.set_isotope(atom, label); });
  mod.method("_set_isotopes", [](Molecule& m, jlcxx::ArrayRef<int32_t> atoms, uint32_t label) {
    for (int32_t atom : atoms) m.set_isotope(atom, label);
  });
  mod.method("_set_isotope_array", [](Molecule& m, jlcxx::ArrayRef<uint32_t> values) {
    for (int i = 0; i < m.natoms(); ++i) m.set_isotope(i, values[i]);
  });
  mod.method("_set_formal_charge", [](Molecule& m, int atom, int charge) { m.set_formal_charge(atom, charge); });
  mod.method("_connections", &Connections);
  mod.method("_bonds", &Bonds);
  mod.method("_bond_type", [](Molecule& m, int a1, int a2) {
    m.compute_aromaticity_if_needed();
    const Bond* bond = m.bond_between_atoms_if_present(a1, a2);
    return bond == nullptr ? -1 : BondType(*bond);
  });
}
