#include "julia/representations.h"

#include <cstdint>
#include <string>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

void BindJuliaRepresentations(jlcxx::Module& mod) {
  mod.method("_aromatic_smiles", [](Molecule& m) { return m.aromatic_smiles().AsString(); });
  mod.method("_random_smiles", [](Molecule& m) {
    m.number_fragments();
    return m.random_smiles().AsString();
  });
  mod.method("_smiles_starting_with_atom", [](Molecule& m, int atom) {
    return m.smiles_starting_with_atom(atom).AsString();
  });
  mod.method("_unique_kekule_smiles", [](const Molecule& m) {
    // Native canonical Kekule output rebuilds its receiver from canonical SMILES.
    // A string getter must not renumber the original molecule or invalidate views.
    Molecule working(m);
    return working.UniqueKekuleSmiles().AsString();
  });
  mod.method("_isotopically_labelled_smiles", [](const Molecule& m) {
    // The native helper temporarily changes labels, restoring via signed ints.
    // Keep original UInt32 labels and native caches completely untouched.
    Molecule working(m);
    return working.isotopically_labelled_smiles().AsString();
  });
  mod.method("_smarts", [](Molecule& m) {
    if (m.empty()) return std::string();
    // Separate output state also avoids retaining SMARTS embedding arrays across
    // structural edits; their native storage is allocated for the current size.
    Smiles_Information output;
    return m.smarts(output, nullptr).AsString();
  });
  mod.method("_smarts_equivalent_for_atom", [](Molecule& m, int atom) {
    return m.smarts_equivalent_for_atom(atom).AsString();
  });
  mod.method("_smiles_atom_order", [](Molecule& m) {
    std::vector<int> order(m.natoms());
    if (!m.empty()) m.smiles_atom_order(order.data());
    jlcxx::Array<intptr_t> result(order.size());
    auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
    for (int i = 0; i < m.natoms(); ++i) data[i] = order[i];
    return reinterpret_cast<jl_value_t*>(result.wrapped());
  });
  mod.method("_atom_order_in_smiles", [](Molecule& m) {
    m.smiles();
    const auto& order = m.atom_order_in_smiles();
    // Empty native output may retain an old appearance-order cache after edits.
    const int count = m.empty() ? 0 : order.size();
    jlcxx::Array<intptr_t> result(count);
    auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
    for (int i = 0; i < count; ++i) data[i] = order[i];
    return reinterpret_cast<jl_value_t*>(result.wrapped());
  });
  mod.method("_atom_map_number", [](const Molecule& m, int atom) {
    return m.atom_map_number(atom);
  });
  mod.method("_atom_map_numbers", [](const Molecule& m) {
    jlcxx::Array<intptr_t> result(m.natoms());
    auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
    for (int i = 0; i < m.natoms(); ++i) data[i] = m.atom_map_number(i);
    return reinterpret_cast<jl_value_t*>(result.wrapped());
  });
  mod.method("_set_atom_map_number", [](Molecule& m, int atom, int value) {
    m.set_atom_map_number(atom, value);
  });
  mod.method("_reset_atom_map_numbers", [](Molecule& m) { m.reset_all_atom_map_numbers(); });
  mod.method("_atom_with_atom_map_number", [](const Molecule& m, int value) {
    return m.atom_with_atom_map_number(value);
  });
}
