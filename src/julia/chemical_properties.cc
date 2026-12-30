#include "julia/chemical_properties.h"

#include <algorithm>
#include <cstdint>
#include <string>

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

double AtomicExactMass(const Molecule& m, int atom) {
  exact_mass_t mass = 0;
  return m.atomi(atom)->exact_mass(mass) ? static_cast<double>(mass) : 0.0;
}

int ElectronCount(Molecule& m, int atom, bool pi) {
  int value = 0;
  const int ok = pi ? m.pi_electrons(atom, value) : m.lone_pair_count(atom, value);
  return ok ? value : -1;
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
  mod.method("_atomic_weight", [](const Molecule& m, int atom) {
    return static_cast<double>(m.atomi(atom)->atomic_weight());
  });
  mod.method("_atomic_weights", [](Molecule& m) {
    return AtomValues<double>(m, [](Molecule& mol, int atom) {
      return static_cast<double>(mol.atomi(atom)->atomic_weight());
    });
  });
  mod.method("_atomic_exact_mass", &AtomicExactMass);
  mod.method("_atomic_exact_masses", [](Molecule& m) {
    return AtomValues<double>(m, AtomicExactMass);
  });
  mod.method("_molecular_weight_ignore_isotopes", [](const Molecule& m) {
    return static_cast<double>(m.molecular_weight_ignore_isotopes());
  });
  mod.method("_electron_count", &ElectronCount);
  mod.method("_electron_counts", [](Molecule& m, bool pi) {
    return AtomValues<intptr_t>(m, [pi](Molecule& mol, int atom) {
      return ElectronCount(mol, atom, pi);
    });
  });
  mod.method("_first_atom_with_isotope", [](const Molecule& m, uint32_t isotope) {
    return m.atom_with_isotope(isotope);
  });
  mod.method("_label_atoms_by_atom_number", [](Molecule& m) {
    for (int i = 0; i < m.natoms(); ++i) m.set_isotope(i, i);
  });
  mod.method("_compute_aromaticity_if_needed", [](Molecule& m) {
    if (!m.empty()) m.compute_aromaticity_if_needed();
  });
  mod.method("_find_kekule_form", [](Molecule& m, jlcxx::ArrayRef<int32_t> atoms,
                                     jlcxx::ArrayRef<int32_t> bonds, bool use_bonds) {
    if (m.empty()) return true;
    const int ok = m.find_kekule_form(atoms.data(), use_bonds ? bonds.data() : nullptr);
    // Early native failure can leave aromatic flags/SMILES stale even when no
    // bond edits occurred. Drop derived caches on both success and failure.
    m.invalidate_from_possibly_invalid_state();
    return ok != 0;
  });
  mod.method("_attached_heteroatom_count", [](const Molecule& m, int atom) {
    return m.attached_heteroatom_count(atom);
  });
  mod.method("_attached_heteroatom_counts", [](Molecule& m) {
    return AtomValues<intptr_t>(m, [](Molecule& mol, int atom) {
      return mol.attached_heteroatom_count(atom);
    });
  });
  mod.method("_natoms_atomic_number", [](const Molecule& m, int z) { return m.natoms(z); });
  mod.method("_natoms_symbol", [](const Molecule& m, const std::string& symbol) {
    const_IWSubstring token(symbol);
    const Element* element = get_element_from_symbol_no_case_conversion(token);
    return element == nullptr ? -1 : m.natoms(element);
  });
  mod.method("_exact_mass", [](const Molecule& m) { return static_cast<double>(m.exact_mass()); });
  mod.method("_organic_only", [](const Molecule& m) { return m.organic_only() != 0; });
  mod.method("_non_organic_atom_count", [](const Molecule& m) { return m.non_organic_atom_count(); });
  mod.method("_is_organic", [](const Molecule& m, int atom) { return m.is_organic(atom) != 0; });
  mod.method("_is_halogen", [](const Molecule& m, int atom) { return m.is_halogen(atom) != 0; });
  mod.method("_lipinski_num_h_donors", [](Molecule& m) { return m.LipinskiNumHDonors(); });
  mod.method("_lipinski_num_h_acceptors", [](const Molecule& m) { return m.LipinskiNumHAcceptors(); });
  mod.method("_rdkit_num_h_donors", [](Molecule& m) { return m.RDKitNumHDonors(); });
  mod.method("_rdkit_num_h_acceptors", [](Molecule& m) { return m.RDKitNumHAcceptors(); });
  mod.method("_implicit_hydrogens_known", [](const Molecule& m, int atom) {
    return m.implicit_hydrogens_known(atom) != 0;
  });
  mod.method("_implicit_hydrogens_known_values", [](Molecule& m) {
    return Booleans(m.natoms(), [&](size_t a) { return m.implicit_hydrogens_known(a) != 0; });
  });
  mod.method("_unset_implicit_hydrogen_information", [](Molecule& m, int atom) {
    if (atom >= 0) m.unset_all_implicit_hydrogen_information(atom);
    else {
      for (int i = 0; i < m.natoms(); ++i) m.unset_all_implicit_hydrogen_information(i);
    }
    // The native flag-clearing helper operates on Atom and does not invalidate
    // Molecule caches. Clearing a sticky H count can change the chemical graph.
    if (!m.empty()) m.invalidate_from_possibly_invalid_state();
  });
  mod.method("_repair_implicit_hydrogen_flags", [](Molecule& m) {
    const int changed = m.remove_hydrogens_known_flag_to_fix_valence_errors();
    if (changed) m.invalidate_from_possibly_invalid_state();
    return changed;
  });
  mod.method("_make_implicit_hydrogens_explicit", [](Molecule& m, int atom) {
    // Whole-molecule expansion returns the number added, so zero is also the
    // successful no-op result. Distinguish that before interpreting failure.
    const int hydrogens = atom < 0 ? m.implicit_hydrogens() : m.implicit_hydrogens(atom);
    if (hydrogens == 0) return 1;
    return atom < 0 ? m.make_implicit_hydrogens_explicit() : m.make_implicit_hydrogens_explicit(atom);
  });
  mod.method("_remove_explicit_hydrogens", [](Molecule& m) { return m.remove_explicit_hydrogens(); });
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
