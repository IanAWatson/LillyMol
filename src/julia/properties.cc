#include "julia/properties.h"

#include <string>
#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

void BindJuliaProperties(jlcxx::Module& mod) {
  mod.method("_unique_smiles", [](Molecule& m) {
    const IWString& text = m.unique_smiles();
    std::string result(text.rawchars(), text.length());
    // Canonical SMILES ignores atom maps and shares the ordinary SMILES cache.
    // Leave ordinary output free to regenerate its map-bearing representation.
    m.invalidate_smiles();
    return result;
  });
  mod.method("_molecular_formula", [](Molecule& m) {
    return m.molecular_formula().AsString();
  });
  mod.method("_molecular_weight", [](const Molecule& m) {
    return static_cast<double>(lillymol::MolecularWeightIsotopesAsLabels(m));
  });
  mod.method("_valence_ok", [](Molecule& m) { return m.valence_ok() != 0; });
  mod.method("_atom_valence_ok", [](Molecule& m, int atom) {
    return m.valence_ok(atom) != 0;
  });
  mod.method("_heavy_atom_count", [](const Molecule& m) { return m.natoms() - m.natoms(1); });
  mod.method("_atoms_in_fragment", [](Molecule& m, int fragment) {
    return m.atoms_in_fragment(fragment);
  });
  mod.method("_atoms_in_largest_fragment", [](Molecule& m) {
    return m.atoms_in_largest_fragment();
  });
  mod.method("_fragment_sizes", [](Molecule& m) {
    const int count = m.number_fragments();
    jlcxx::Array<intptr_t> result(count);
    auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
    for (int i = 0; i < count; ++i) data[i] = m.atoms_in_fragment(i);
    return reinterpret_cast<jl_value_t*>(result.wrapped());
  });
  mod.method("_number_fragments", [](Molecule& m) { return m.number_fragments(); });
  mod.method("_fragment_membership", [](Molecule& m) {
    jlcxx::Array<intptr_t> result(m.natoms());
    auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
    // Ensure native membership is populated once before accessing each entry.
    m.number_fragments();
    for (int i = 0; i < m.natoms(); ++i) {
      data[i] = m.fragment_membership(i);
    }
    return reinterpret_cast<jl_value_t*>(result.wrapped());
  });
  mod.method("_atom_fragment_membership", [](Molecule& m, int atom) {
    return m.fragment_membership(atom);
  });
}
