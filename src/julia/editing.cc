#include "julia/editing.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/mol2graph.h"

namespace {
jl_value_t* FromSmiles(const std::string& text) {
  auto molecule = std::make_unique<Molecule>();
  if (!molecule->build_from_smiles(text)) return jl_nothing;
  return jlcxx::julia_owned(molecule.release()).value;
}

void FromSmilesBulk(jl_value_t* texts, jl_value_t* output) {
  auto* input = reinterpret_cast<jl_array_t*>(texts);
  auto* result = reinterpret_cast<jl_array_t*>(output);
  jl_value_t* boxed = nullptr;
  JL_GC_PUSH1(&boxed);
  for (size_t i = 0; i < jl_array_len(input); ++i) {
    // Julia supplies a Vector{String} and an equally sized, pointer-backed
    // Vector{Union{Nothing,Molecule}}. Both are rooted for the whole native call.
    jl_value_t* text = jl_array_ptr_ref(input, i);
    boxed = FromSmiles(std::string(jl_string_ptr(text), jl_string_len(text)));
    jl_array_ptr_set(result, i, boxed);
  }
  JL_GC_POP();
}

bond_type_t NativeBondType(int code) {
  switch (code) {
    case 1: return SINGLE_BOND;
    case 2: return DOUBLE_BOND;
    case 3: return TRIPLE_BOND;
    default: return INVALID_BOND_TYPE;
  }
}

jl_value_t* ExtractSubset(const Molecule& m, jlcxx::ArrayRef<int32_t> indices) {
  auto subset = std::make_unique<Molecule>();
  if (indices.size() > 0) {
    std::vector<int> mask(m.natoms(), 0);
    for (int atom : indices) mask[atom] = 1;
    if (!m.create_subset(*subset, mask.data())) return jl_nothing;
  }
  return jlcxx::julia_owned(subset.release()).value;
}

jl_value_t* SplitComponents(Molecule& m) {
  if (m.number_fragments() < 2) return jl_nothing;
  resizable_array_p<Molecule> components;
  if (!m.create_components(components)) return jl_nothing;
  jl_value_t* type = nullptr;
  jl_value_t* result = nullptr;
  jl_value_t* boxed = nullptr;
  JL_GC_PUSH3(&type, &result, &boxed);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jlcxx::julia_type<Molecule>()), 1);
  result = reinterpret_cast<jl_value_t*>(jl_alloc_array_1d(type, components.size()));
  auto* array = reinterpret_cast<jl_array_t*>(result);
  // Transfer from the end in constant time, preserving discovery order in Julia.
  // No intermediate vector<Molecule> or copies of component molecules.
  for (int i = components.number_elements() - 1; i >= 0; --i) {
    boxed = jlcxx::julia_owned(components.remove_no_delete(i)).value;
    jl_array_ptr_set(array, i, boxed);
  }
  JL_GC_POP();
  return result;
}
}  // namespace

void BindJuliaEditing(jlcxx::Module& mod) {
  mod.method("_mol_from_smiles", &FromSmiles);
  mod.method("_mols_from_smiles", &FromSmilesBulk);
  mod.method("_same_molecule", [](const Molecule& a, const Molecule& b) { return &a == &b; });
  mod.method("_remove_bond_by_index", [](Molecule& m, int index) { return m.remove_bond(index); });
  mod.method("_remove_last_atoms", [](Molecule& m, int count) { return m.chop(count); });
  mod.method("_remove_atoms_mask", [](Molecule& m, jlcxx::ArrayRef<int32_t> mask) {
    return m.remove_atoms(mask.data(), 1);
  });
  mod.method("_copy_molecule", [](const Molecule& m) {
    return jlcxx::julia_owned(new Molecule(m)).value;
  });
  mod.method("_set_name", [](Molecule& m, const std::string& name) { m.set_name(name); });
  mod.method("_valid_atomic_number", [](int z) { return get_element_from_atomic_number(z) != nullptr; });
  mod.method("_add_atom", [](Molecule& m, int z) { return m.add(get_element_from_atomic_number(z)); });
  mod.method("_set_atomic_number", [](Molecule& m, int atom, int z) { return m.set_atomic_number(atom, z); });
  mod.method("_add_bond", [](Molecule& m, int a1, int a2, int code) {
    if (a1 == a2 || m.bond_between_atoms_if_present(a1, a2) != nullptr) return 0;
    const bond_type_t type = NativeBondType(code);
    return type == INVALID_BOND_TYPE ? 0 : m.add_bond(a1, a2, type);
  });
  mod.method("_set_bond_type", [](Molecule& m, int a1, int a2, int code) {
    if (a1 == a2 || m.bond_between_atoms_if_present(a1, a2) == nullptr) return 0;
    const bond_type_t type = NativeBondType(code);
    return type == INVALID_BOND_TYPE ? 0 : m.set_bond_type_between_atoms(a1, a2, type);
  });
  mod.method("_remove_bond", [](Molecule& m, int a1, int a2) {
    if (a1 == a2 || m.bond_between_atoms_if_present(a1, a2) == nullptr) return 0;
    return m.remove_bond_between_atoms(a1, a2);
  });
  mod.method("_remove_bonds_to_atom", [](Molecule& m, int atom) {
    return m.remove_bonds_to_atom(atom, 0);
  });
  mod.method("_remove_atoms_by_element", [](Molecule& m, int element) {
    return m.remove_all(element);
  });
  mod.method("_remove_non_periodic_table_elements", [](Molecule& m) {
    return m.remove_all_non_natural_elements();
  });
  mod.method("_remove_selected_isotopes", [](Molecule& m,
                  jlcxx::ArrayRef<int32_t> atoms, bool unset_h) {
    for (int atom : atoms) {
      if (m.isotope(atom) == 0) continue;
      m.set_isotope(atom, 0);
      if (unset_h) m.unset_all_implicit_hydrogen_information(atom);
    }
  });
  mod.method("_remove_all_bonds", [](Molecule& m) { return m.remove_all_bonds(); });
  mod.method("_remove_atom", [](Molecule& m, int atom) { return m.remove_atom(atom); });
  mod.method("_remove_atoms", [](Molecule& m, jlcxx::ArrayRef<int32_t> indices) {
    Set_of_Atoms atoms;
    for (int atom : indices) atoms.add(atom);
    return m.remove_atoms(atoms);
  });
  mod.method("_add_molecule", [](Molecule& m, const Molecule& other) {
    // Self-addition can otherwise iterate over growing native text-info arrays.
    if (&m == &other) {
      const Molecule snapshot(other);
      return m.add_molecule(&snapshot);
    }
    return m.add_molecule(&other);
  });
  mod.method("_delete_fragment", [](Molecule& m, int fragment) { return m.delete_fragment(fragment); });
  mod.method("_keep_fragment", [](Molecule& m, int fragment) {
    if (m.number_fragments() <= 1) return 0;
    return m.delete_all_fragments_except(fragment);
  });
  mod.method("_remove_fragment_containing_atom", [](Molecule& m, int atom) {
    // Native behaviour deliberately retains a sole fragment, without diagnostics.
    if (m.number_fragments() <= 1) return 0;
    return m.remove_fragment_containing_atom(atom);
  });
  mod.method("_reduce_to_largest_fragment", [](Molecule& m) { m.reduce_to_largest_fragment(); });
  mod.method("_renumber_atoms", [](Molecule& m, jlcxx::ArrayRef<int32_t> values) {
    return m.empty() ? 1 : m.renumber_atoms(values.data());
  });
  mod.method("_sort_atoms", [](Molecule& m, jlcxx::ArrayRef<int32_t> values) {
    // Native negative direction means ascending, with original order for ties.
    return m.empty() ? 1 : m.sort(values.data(), -1);
  });
  mod.method("_move_to_end", [](Molecule& m, int element) { m.MoveToEndOfConnectionTable(element); });
  mod.method("_to_scaffold", [](Molecule& m) { m.ToScaffold(true); });
  mod.method("_scaffold", [](const Molecule& m) {
    auto result = std::make_unique<Molecule>(m);
    result->ToScaffold(true);
    return jlcxx::julia_owned(result.release()).value;
  });
  mod.method("_change_to_graph_form", [](Molecule& m) { m.change_to_graph_form(); });
  mod.method("_to_graph", [](Molecule& m, bool triples, bool carbon, bool chiral, bool directional,
                             bool saturated, bool no_heteroatoms) {
    Mol2Graph options;
    options.set_exclude_triple_bonds_from_graph_reduction(triples);
    options.set_all_atoms_carbon(carbon);
    options.set_remove_chiral_centres(chiral);
    options.set_revert_all_directional_bonds_to_non_directional(directional);
    options.set_preserve_cc_double_bonds_saturated(saturated);
    options.set_preserve_cc_double_bonds_no_heteroatoms(no_heteroatoms);
    m.change_to_graph_form(options);
  });
  mod.method("_create_subset", &ExtractSubset);
  mod.method("_create_components", &SplitComponents);
}
