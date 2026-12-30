#include "julia/graph.h"

#include <algorithm>
#include <tuple>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Lib/graph_regions.h"

namespace {
jl_value_t* Integers(const std::vector<int>& values) {
  jlcxx::Array<intptr_t> result(values.size());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  std::copy(values.begin(), values.end(), data);
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

// Only representation conversion lives here; traversal is shared with Python.
jl_value_t* AtomShellDistances(const Molecule& m, jlcxx::ArrayRef<int32_t> seeds,
                              int max_radius) {
  Set_of_Atoms starting_atoms;
  for (int atom : seeds) starting_atoms.add(atom);
  std::vector<std::vector<int>> shells;
  if (!lillymol::AtomsByRadius(m, starting_atoms, max_radius, shells)) {
    return jl_nothing;  // Public Julia wrapper validates these arguments.
  }
  std::vector<int> distance(m.natoms(), -1);
  for (size_t radius = 0; radius < shells.size(); ++radius) {
    for (int atom : shells[radius]) distance[atom] = radius;
  }
  return Integers(distance);
}

jl_value_t* BondSideAtomIds(const Molecule& m, int from, int to, bool include_endpoint) {
  std::vector<int> selected(m.natoms(), 0);
  const auto count = m.DownTheBond(from, to, selected.data());
  if (!count) return jl_nothing;
  std::vector<int> atoms;
  atoms.reserve(*count);
  for (int i = 0; i < m.natoms(); ++i) {
    if (selected[i] && (include_endpoint || i != to)) atoms.push_back(i);
  }
  return Integers(atoms);
}

int Distance(Molecule& m, int a1, int a2) {
  // Native lazy distance lookup assumes connected endpoints once its matrix
  // exists. Check fragments on every public entry, regardless of cache state.
  if (a1 == a2) return 0;
  if (m.fragment_membership(a1) != m.fragment_membership(a2)) return -1;
  return m.bonds_between(a1, a2);
}

jl_value_t* PathAtoms(Molecule& m, int a1, int a2, bool all) {
  Set_of_Atoms atoms;
  // atoms_between also assumes a distance > 1 before allocating its output.
  if (Distance(m, a1, a2) > 1) {
    if (all) m.AllAtomsBetween(a1, a2, atoms);
    else m.atoms_between(a1, a2, atoms);
  }
  std::vector<int> result(atoms.begin(), atoms.end());
  return Integers(result);
}

std::tuple<int, int, int> Diameter(Molecule& m) {
  int maximum = 0, first = -1, second = -1;
  if (m.natoms() < 2) return {maximum, first, second};
  const auto membership = m.fragment_membership();
  for (int i = 0; i < m.natoms(); ++i) {
    for (int j = i + 1; j < m.natoms(); ++j) {
      if (membership[i] != membership[j]) continue;
      const int distance = m.bonds_between(i, j);
      if (distance > maximum) {
        maximum = distance;
        first = i;
        second = j;
      }
    }
  }
  return {maximum, first, second};
}

jl_value_t* DistanceMatrix(Molecule& m) {
  jl_value_t* type = nullptr;
  jl_value_t* output = nullptr;
  JL_GC_PUSH2(&type, &output);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 2);
  auto* array = jl_alloc_array_2d(type, m.natoms(), m.natoms());
  output = reinterpret_cast<jl_value_t*>(array);
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(array);
  if (m.natoms() > 0) {
    const auto membership = m.fragment_membership();
    for (int j = 0; j < m.natoms(); ++j) {
      data[j * m.natoms() + j] = 0;
      for (int i = 0; i < j; ++i) {
        const int distance = membership[i] == membership[j] ? m.bonds_between(i, j) : -1;
        data[j * m.natoms() + i] = distance;
        data[i * m.natoms() + j] = distance;
      }
    }
  }
  JL_GC_POP();
  return output;
}
}  // namespace

void BindJuliaGraph(jlcxx::Module& mod) {
  mod.method("_are_bonded", [](const Molecule& m, int a1, int a2) {
    return a1 != a2 && m.are_bonded(a1, a2) != 0;
  });
  mod.method("_atoms_by_radius", &AtomShellDistances);
  mod.method("_down_the_bond", &BondSideAtomIds);
  mod.method("_bonds_between", &Distance);
  mod.method("_path_atoms", &PathAtoms);
  mod.method("_graph_diameter", &Diameter);
  mod.method("_topological_distance_matrix", &DistanceMatrix);
}
