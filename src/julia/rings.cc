#include "julia/rings.h"

#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/path.h"

namespace {
jl_value_t* Integers(const std::vector<int>& values) {
  jlcxx::Array<intptr_t> result(values.size());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  std::copy(values.begin(), values.end(), data);
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

jl_value_t* NewVectors(size_t size) {
  jl_value_t* type = nullptr;
  jl_value_t* result = nullptr;
  JL_GC_PUSH2(&type, &result);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 1);
  type = jl_apply_array_type(type, 1);
  result = reinterpret_cast<jl_value_t*>(jl_alloc_array_1d(type, size));
  JL_GC_POP();
  return result;
}

jl_value_t* Vectors(const std::vector<std::vector<int>>& values) {
  jl_value_t* result = nullptr;
  jl_value_t* row = nullptr;
  JL_GC_PUSH2(&result, &row);
  result = NewVectors(values.size());
  auto* array = reinterpret_cast<jl_array_t*>(result);
  for (size_t i = 0; i < values.size(); ++i) {
    row = Integers(values[i]);
    jl_array_ptr_set(array, i, row);
  }
  JL_GC_POP();
  return result;
}

std::vector<int> Membership(Molecule& molecule, bool bonds) {
  std::vector<int> result(molecule.natoms());
  if (molecule.empty()) return result;
  if (!bonds) {
    // The raw-pointer overload may legitimately return null for an acyclic
    // molecule whose ring cache was never allocated. This overload fills zeros.
    molecule.ring_membership(result.data());
  } else {
    const int* data = molecule.ring_bond_count();
    std::copy_n(data, result.size(), result.begin());
  }
  return result;
}

std::vector<int> Labels(Molecule& molecule, bool include_spiro) {
  std::vector<int> labels(molecule.natoms());
  if (molecule.empty()) return labels;
  if (include_spiro) molecule.label_atoms_by_ring_system_including_spiro_fused(labels.data());
  else molecule.label_atoms_by_ring_system(labels.data());
  return labels;
}

std::vector<std::vector<int>> Systems(Molecule& molecule, bool include_spiro) {
  std::vector<std::vector<int>> result;
  if (molecule.empty()) return result;
  if (include_spiro) {
    const auto labels = Labels(molecule, true);
    for (int label : labels) {
      if (label > static_cast<int>(result.size())) result.resize(label);
    }
    for (int atom = 0; atom < molecule.natoms(); ++atom) {
      if (labels[atom] > 0) result[labels[atom] - 1].push_back(atom);
    }
    return result;
  }
  // Group the native rings rather than grouping scalar atom labels: at a spiro
  // centre a single atom belongs to both otherwise separate fused systems.
  std::unordered_map<int, size_t> fused_groups;
  for (const Ring* ring : molecule.sssr_rings()) {
    size_t group;
    if (!ring->is_fused()) {
      group = result.size();
      result.emplace_back();
    } else {
      const auto [iter, inserted] = fused_groups.emplace(ring->fused_system_identifier(), result.size());
      group = iter->second;
      if (inserted) result.emplace_back();
    }
    for (int atom : *ring) result[group].push_back(atom);
  }
  for (auto& atoms : result) {
    std::sort(atoms.begin(), atoms.end());
    atoms.erase(std::unique(atoms.begin(), atoms.end()), atoms.end());
  }
  return result;
}

jl_value_t* Snapshots(Molecule& molecule, int selected = -1) {
  // Aromaticity must be determined before inspecting the Ring's aromatic flag.
  molecule.compute_aromaticity_if_needed();
  const auto& rings = molecule.sssr_rings();
  const int count = selected < 0 ? rings.size() : 1;
  std::unordered_map<const Ring*, int> positions;
  for (int i = 0; i < rings.number_elements(); ++i) positions.emplace(rings[i], i + 1);
  std::vector<std::vector<int>> atoms(count), neighbours(count);
  std::vector<int> aromatic(count), strong(count), shared(count);
  for (int i = 0; i < count; ++i) {
    const Ring& ring = *rings[selected < 0 ? i : selected];
    for (int atom : ring) atoms[i].push_back(atom);
    aromatic[i] = ring.is_aromatic();
    strong[i] = ring.strongly_fused_ring_neighbours();
    shared[i] = ring.largest_number_of_bonds_shared_with_another_ring();
    for (int j = 0; j < ring.fused_ring_neighbours(); ++j) {
      const auto position = positions.find(ring.fused_neighbour(j));
      if (position == positions.end()) return jl_nothing;
      neighbours[i].push_back(position->second);
    }
  }
  // Private payload only: the public Julia wrapper constructs named records.
  // Every nested vector is independently owned, with no borrowed Ring pointer.
  jl_value_t* output = nullptr;
  jl_value_t* field = nullptr;
  JL_GC_PUSH2(&output, &field);
  auto* array = jl_alloc_array_1d(jl_array_any_type, 5);
  output = reinterpret_cast<jl_value_t*>(array);
  field = Vectors(atoms); jl_array_ptr_set(array, 0, field);
  field = Integers(aromatic); jl_array_ptr_set(array, 1, field);
  field = Vectors(neighbours); jl_array_ptr_set(array, 2, field);
  field = Integers(strong); jl_array_ptr_set(array, 3, field);
  field = Integers(shared); jl_array_ptr_set(array, 4, field);
  JL_GC_POP();
  return output;
}

// Callers assign native bond-list numbers once before visiting any rings.
// Each lookup then scans only an atom's short connection list.
std::vector<int> RingBonds(const Molecule& m, const Ring& ring) {
  std::vector<int> result;
  const int size = ring.number_elements();
  result.reserve(size);
  for (int i = 0; i < size; ++i) {
    const Bond* bond = m[ring[i]].bond_to_atom(ring[(i + 1) % size]);
    if (bond != nullptr) result.push_back(bond->bond_number());
  }
  return result;
}

jl_value_t* NonSssrSnapshots(Molecule& m, int selected) {
  m.compute_aromaticity_if_needed();
  const int count = selected < 0 ? m.non_sssr_rings() : 1;
  if (count > 0) m.assign_bond_numbers_to_bonds();
  std::vector<std::vector<int>> atoms(count), bonds(count);
  std::vector<int> aromatic(count), known(count);
  for (int i = 0; i < count; ++i) {
    const Ring& ring = *m.non_sssr_ring(selected < 0 ? i : selected);
    atoms[i].assign(ring.begin(), ring.end());
    bonds[i] = RingBonds(m, ring);
    aromatic[i] = ring.is_aromatic();
    known[i] = !ring.undetermined_aromaticity();
  }
  jl_value_t* output = nullptr;
  jl_value_t* field = nullptr;
  JL_GC_PUSH2(&output, &field);
  auto* array = jl_alloc_array_1d(jl_array_any_type, 4);
  output = reinterpret_cast<jl_value_t*>(array);
  field = Vectors(atoms); jl_array_ptr_set(array, 0, field);
  field = Vectors(bonds); jl_array_ptr_set(array, 1, field);
  field = Integers(aromatic); jl_array_ptr_set(array, 2, field);
  field = Integers(known); jl_array_ptr_set(array, 3, field);
  JL_GC_POP();
  return output;
}

jl_value_t* RingInfo(Molecule& m) {
  m.compute_aromaticity_if_needed();
  const auto& rings = m.sssr_rings();
  if (!rings.empty()) m.assign_bond_numbers_to_bonds();
  std::vector<std::vector<int>> bonds;
  std::vector<int> atom_membership(m.natoms(), 0), bond_membership(m.nedges(), 0);
  for (const Ring* ring : rings) {
    for (int atom : *ring) ++atom_membership[atom];
    bonds.push_back(RingBonds(m, *ring));
    for (int bond : bonds.back()) ++bond_membership[bond];
  }
  jl_value_t* output = nullptr;
  jl_value_t* field = nullptr;
  JL_GC_PUSH2(&output, &field);
  auto* array = jl_alloc_array_1d(jl_array_any_type, 4);
  output = reinterpret_cast<jl_value_t*>(array);
  field = Snapshots(m); jl_array_ptr_set(array, 0, field);
  field = Vectors(bonds); jl_array_ptr_set(array, 1, field);
  field = Integers(atom_membership); jl_array_ptr_set(array, 2, field);
  field = Integers(bond_membership); jl_array_ptr_set(array, 3, field);
  JL_GC_POP();
  return output;
}

jl_value_t* Many(jl_value_t* molecules, int kind, bool spiro) {
  auto* input = reinterpret_cast<jl_array_t*>(molecules);
  jl_value_t* output = nullptr;
  jl_value_t* row = nullptr;
  JL_GC_PUSH2(&output, &row);
  output = kind == 0 ? reinterpret_cast<jl_value_t*>(jl_alloc_array_1d(jl_array_any_type, jl_array_len(input))) :
                      NewVectors(jl_array_len(input));
  auto* array = reinterpret_cast<jl_array_t*>(output);
  for (size_t i = 0; i < jl_array_len(input); ++i) {
    Molecule& molecule = jlcxx::unbox<Molecule&>(jl_array_ptr_ref(input, i));
    if (kind == 0) row = Snapshots(molecule);
    else if (kind == 1) row = Integers(Membership(molecule, false));
    else row = Integers(Labels(molecule, spiro));
    if (row == jl_nothing) {
      output = jl_nothing;
      break;
    }
    jl_array_ptr_set(array, i, row);
  }
  JL_GC_POP();
  return output;
}
}  // namespace

void BindJuliaRings(jlcxx::Module& mod) {
  mod.method("_aromatic_atom_count", [](Molecule& m) { return m.aromatic_atom_count(); });
  mod.method("_aromatic_ring_count", [](Molecule& m) { return m.aromatic_ring_count(); });
  mod.method("_largest_ring_size", [](Molecule& m) { return m.LargestRingSize(); });
  mod.method("_in_same_ring", [](Molecule& m, int a1, int a2) {
    return m.in_same_ring(a1, a2) != 0;
  });
  mod.method("_in_same_ring_system", [](Molecule& m, int a1, int a2) {
    return m.in_same_ring_system(a1, a2) != 0;
  });
  mod.method("_nrings", [](Molecule& m) { return m.nrings(); });
  mod.method("_atom_nrings", [](Molecule& m, int a) { return m.nrings(a); });
  mod.method("_ring_snapshots", [](Molecule& m) { return Snapshots(m); });
  mod.method("_ring_snapshot", [](Molecule& m, int ring) { return Snapshots(m, ring); });
  mod.method("_number_non_sssr_rings", [](Molecule& m) { return m.non_sssr_rings(); });
  mod.method("_non_sssr_snapshots", &NonSssrSnapshots);
  mod.method("_ring_info", &RingInfo);
  mod.method("_fused_system_identifier", [](Molecule& m, int atom) { return m.fused_system_identifier(atom); });
  mod.method("_fused_system_size", [](Molecule& m, int atom) { return m.fused_system_size(atom); });
  mod.method("_fused_system_values", [](Molecule& m, bool sizes) {
    std::vector<int> values(m.natoms());
    for (int i = 0; i < m.natoms(); ++i) {
      values[i] = sizes ? m.fused_system_size(i) : m.fused_system_identifier(i);
    }
    return Integers(values);
  });
  mod.method("_ring_membership", [](Molecule& m) { return Integers(Membership(m, false)); });
  mod.method("_ring_bond_counts", [](Molecule& m) { return Integers(Membership(m, true)); });
  mod.method("_ring_bond_count", [](Molecule& m, int a) { return m.ring_bond_count(a); });
  mod.method("_is_ring_atom", [](Molecule& m, int a) { return m.is_ring_atom(a) != 0; });
  mod.method("_in_ring_size", [](Molecule& m, int a, int size) { return m.in_ring_of_given_size(a, size) != 0; });
  mod.method("_is_spiro_fused", [](Molecule& m, int a) { return m.is_spiro_fused(a) != 0; });
  mod.method("_spiro_atoms", [](Molecule& m) {
    std::vector<int> atoms;
    for (int i = 0; i < m.natoms(); ++i) if (m.is_spiro_fused(i)) atoms.push_back(i);
    return Integers(atoms);
  });
  mod.method("_ring_systems", [](Molecule& m, bool spiro) { return Vectors(Systems(m, spiro)); });
  mod.method("_ring_labels", [](Molecule& m, bool spiro) { return Integers(Labels(m, spiro)); });
  mod.method("_ring_system_count", [](Molecule& m, bool spiro) { return Systems(m, spiro).size(); });
  mod.method("_rings_many", &Many);
}
