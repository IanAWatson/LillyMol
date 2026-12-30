#include "julia/bonds.h"

#include <cstdint>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

namespace {
constexpr int kBondFields = 7;

int KekuleType(const Bond& bond) {
  if (bond.is_single_bond()) return 1;
  if (bond.is_double_bond()) return 2;
  if (bond.is_triple_bond()) return 3;
  return 0;
}

void Prepare(Molecule& m) {
  m.compute_aromaticity_if_needed();
  // Complete native ring perception before reading cached bond memberships.
  // Counts may include non-SSSR rings; do not reconstruct from the exported SSSR.
  m.sssr_rings();
}

void Encode(const Bond& bond, intptr_t* output) {
  output[0] = bond.a1();
  output[1] = bond.a2();
  output[2] = JuliaBondType(bond);
  output[3] = KekuleType(bond);
  output[4] = bond.is_aromatic() != 0;
  output[5] = bond.nrings();
  output[6] = bond.is_directional() != 0;
}

jl_value_t* Snapshot(const Bond* bond) {
  jlcxx::Array<intptr_t> result(bond == nullptr ? 0 : kBondFields);
  if (bond != nullptr) {
    Encode(*bond, jlcxx::jlcxx_array_data<intptr_t>(result.wrapped()));
  }
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

jl_value_t* AllBonds(Molecule& m) {
  Prepare(m);
  jl_value_t* type = nullptr;
  jl_value_t* output = nullptr;
  JL_GC_PUSH2(&type, &output);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 2);
  auto* array = jl_alloc_array_2d(type, kBondFields, m.nedges());
  output = reinterpret_cast<jl_value_t*>(array);
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(array);
  for (const Bond* bond : m.bond_list()) {
    Encode(*bond, data);
    data += kBondFields;
  }
  JL_GC_POP();
  return output;
}
}  // namespace

int JuliaBondType(const Bond& bond) {
  return bond.is_aromatic() ? 4 : KekuleType(bond);
}

void BindJuliaBonds(jlcxx::Module& mod) {
  mod.method("_bonds", &AllBonds);
  mod.method("_bond_snapshot", [](Molecule& m, int position) {
    Prepare(m);
    return Snapshot(m.bondi(position));
  });
  mod.method("_bond_between_atoms", [](Molecule& m, int a1, int a2) {
    if (a1 == a2) return Snapshot(nullptr);
    Prepare(m);
    return Snapshot(m.bond_between_atoms_if_present(a1, a2));
  });
  mod.method("_other_atom", [](const Molecule& m, int atom, int connection) {
    return m.other(atom, connection);
  });
}
