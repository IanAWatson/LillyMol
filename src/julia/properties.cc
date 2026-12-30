#include "julia/properties.h"

#include <string>
#include <cstdint>
#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

void BindJuliaProperties(jlcxx::Module& mod) {
  mod.method("_user_data_key", [](const Molecule& m) {
    return reinterpret_cast<std::uintptr_t>(m.user_specified_void_ptr());
  });
  mod.method("_set_user_data_key", [](Molecule& m, std::uintptr_t value) {
    m.set_user_specified_void_ptr(reinterpret_cast<void*>(value));
  });
  mod.method("_atom_user_data_key", [](const Molecule& m, int atom) {
    return reinterpret_cast<std::uintptr_t>(m.user_specified_atom_void_ptr(atom));
  });
  mod.method("_set_atom_user_data_key", [](Molecule& m, int atom, std::uintptr_t value) {
    m.set_user_specified_atom_void_ptr(atom, reinterpret_cast<void*>(value));
  });
  mod.method("_clear_atom_user_data_keys", [](Molecule& m) { m.clear_all_user_specified_atom_pointers(); });
  mod.method("_number_records_text_info", [](const Molecule& m) { return m.number_records_text_info(); });
  mod.method("_text_info", [](const Molecule& m) -> jl_value_t* {
    jl_value_t* result = nullptr;
    jl_value_t* line = nullptr;
    jl_value_t* type = nullptr;
    JL_GC_PUSH3(&result, &line, &type);
    type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_string_type), 1);
    result = reinterpret_cast<jl_value_t*>(jl_alloc_array_1d(type, m.number_records_text_info()));
    for (int i = 0; i < m.number_records_text_info(); ++i) {
      const IWString& text = m.text_info(i);
      line = jl_pchar_to_string(text.rawchars(), text.length());
      jl_array_ptr_set(reinterpret_cast<jl_array_t*>(result), i, line);
    }
    JL_GC_POP();
    return result;
  });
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
