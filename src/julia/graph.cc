#include "julia/graph.h"

#include <algorithm>
#include <tuple>
#include <vector>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

namespace {
jl_value_t* Integers(const std::vector<int>& values) {
  jlcxx::Array<intptr_t> result(values.size());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  std::copy(values.begin(), values.end(), data);
  return reinterpret_cast<jl_value_t*>(result.wrapped());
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
  mod.method("_bond_between_atoms", [](Molecule& m, int a1, int a2) {
    if (a1 == a2) return Integers({});
    m.compute_aromaticity_if_needed();
    const Bond* bond = m.bond_between_atoms_if_present(a1, a2);
    if (bond == nullptr) return Integers({});
    const int type = bond->is_aromatic() ? 4 : bond->is_single_bond() ? 1 :
                     bond->is_double_bond() ? 2 : bond->is_triple_bond() ? 3 : 0;
    return Integers({bond->a1(), bond->a2(), type});
  });
  mod.method("_bonds_between", &Distance);
  mod.method("_path_atoms", &PathAtoms);
  mod.method("_graph_diameter", &Diameter);
  mod.method("_topological_distance_matrix", &DistanceMatrix);
}
