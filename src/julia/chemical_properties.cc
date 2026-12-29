#include "julia/chemical_properties.h"

#include <algorithm>
#include <cstdint>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/bond_conjugation.h"
#include "Molecule_Lib/hybridization.h"
#include "Molecule_Lib/molecule.h"

namespace {
template <typename T, typename F>
jl_value_t* AtomValues(Molecule& m, F getter) {
  jlcxx::Array<T> result(m.natoms());
  auto* data = jlcxx::jlcxx_array_data<T>(result.wrapped());
  for (int i = 0; i < m.natoms(); ++i) data[i] = getter(m, i);
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

// jlcxx::Array<bool> produces CxxBool elements, not Julia Bool elements.
// Allocate a native Julia Bool vector so the public API has no bridge types.
template <typename F>
jl_value_t* Booleans(size_t count, F getter) {
  jl_value_t* type = nullptr;
  jl_value_t* output = nullptr;
  JL_GC_PUSH2(&type, &output);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_bool_type), 1);
  auto* array = jl_alloc_array_1d(type, count);
  output = reinterpret_cast<jl_value_t*>(array);
  auto* data = jlcxx::jlcxx_array_data<uint8_t>(array);
  for (size_t i = 0; i < count; ++i) data[i] = getter(i) ? 1 : 0;
  JL_GC_POP();
  return output;
}

jl_value_t* Conjugation(Molecule& m) {
  const auto values = BondConjugation(m);
  return Booleans(values.size(), [&](size_t i) { return values[i] != 0; });
}

jl_value_t* Charges(Molecule& m, int method) {
  using lillymol::PartialChargeMethod;
  // Codes are private to the binding, not exposed native enum ordinals.
  PartialChargeMethod selected;
  switch (method) {
    case 0: selected = PartialChargeMethod::kAbraham; break;
    case 1: selected = PartialChargeMethod::kGasteiger; break;
    case 2: selected = PartialChargeMethod::kGasteigerRdkit; break;
    case 3: selected = PartialChargeMethod::kHuckel; break;
    case 4: selected = PartialChargeMethod::kGasteigerHuckel; break;
    default: return jl_nothing;
  }
  const auto charges = m.PartialCharges(selected);
  if (!charges) return jl_nothing;
  jlcxx::Array<float> result(m.natoms());
  auto* data = jlcxx::jlcxx_array_data<float>(result.wrapped());
  std::copy_n(charges.get(), m.natoms(), data);
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}
}  // namespace

void BindJuliaChemicalProperties(jlcxx::Module& mod) {
  mod.method("_atomic_symbol", [](const Molecule& m, int atom) {
    return m.atomic_symbol(atom).AsString();
  });
  mod.method("_atomic_numbers", [](Molecule& m) {
    return AtomValues<intptr_t>(m, [](Molecule& mol, int a) { return mol.atomic_number(a); });
  });
  mod.method("_isotopes", [](Molecule& m) {
    return AtomValues<uint32_t>(m, [](Molecule& mol, int a) { return mol.isotope(a); });
  });
  mod.method("_nbonds", [](const Molecule& m, int atom) { return m.nbonds(atom); });
  mod.method("_bond_order_sums", [](Molecule& m) {
    return AtomValues<intptr_t>(m, [](Molecule& mol, int a) { return mol.nbonds(a); });
  });
  mod.method("_saturated", [](const Molecule& m, int atom) { return m.saturated(atom) != 0; });
  mod.method("_saturated_atoms", [](Molecule& m) {
    return Booleans(m.natoms(), [&](size_t a) { return m.saturated(a) != 0; });
  });
  mod.method("_unsaturation", [](const Molecule& m, int atom) { return m.unsaturation(atom); });
  mod.method("_unsaturation_values", [](Molecule& m) {
    return AtomValues<intptr_t>(m, [](Molecule& mol, int a) { return mol.unsaturation(a); });
  });
  mod.method("_has_formal_charges", [](const Molecule& m) { return m.has_formal_charges() != 0; });
  mod.method("_net_formal_charge", [](const Molecule& m) { return m.net_formal_charge(); });
  mod.method("_number_formal_charges", [](const Molecule& m) { return m.number_formally_charged_atoms(); });
  mod.method("_number_isotopic_atoms", [](const Molecule& m) { return m.number_isotopic_atoms(); });
  mod.method("_hybridization", [](Molecule& m, int atom) {
    return static_cast<int>(HybridizationState(m, atom));
  });
  mod.method("_hybridizations", [](Molecule& m) {
    return AtomValues<intptr_t>(m, [](Molecule& mol, int a) {
      return static_cast<int>(HybridizationState(mol, a));
    });
  });
  mod.method("_bond_conjugation", &Conjugation);
  mod.method("_partial_charges", &Charges);
}
