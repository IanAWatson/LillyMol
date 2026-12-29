#include "julia/geometry.h"

#include <stdexcept>
#include <string>
#include <tuple>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/molecule.h"

namespace {
jl_value_t* CoordinatesMatrix(const Molecule& m) {
  jl_value_t* type = nullptr;
  jl_value_t* result = nullptr;
  JL_GC_PUSH2(&type, &result);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_float32_type), 2);
  auto* array = jl_alloc_array_2d(type, 3, m.natoms());
  result = reinterpret_cast<jl_value_t*>(array);
  auto* data = jlcxx::jlcxx_array_data<float>(array);
  for (int i = 0; i < m.natoms(); ++i) {
    *data++ = m.x(i);
    *data++ = m.y(i);
    *data++ = m.z(i);
  }
  JL_GC_POP();
  return result;
}

jl_value_t* Centroid(const Molecule& m) {
  if (m.empty()) return jl_nothing;
  // The native centroid(Coordinates&, frag) is fragment-specific and uses float
  // accumulation. Match Python's all-atom semantics, accumulating in double,
  // but retain double precision in the returned ordinary Julia vector.
  double x = 0.0, y = 0.0, z = 0.0;
  for (const Atom* atom : m) {
    x += atom->x();
    y += atom->y();
    z += atom->z();
  }
  jlcxx::Array<double> result(3);
  auto* data = jlcxx::jlcxx_array_data<double>(result.wrapped());
  data[0] = x / m.natoms();
  data[1] = y / m.natoms();
  data[2] = z / m.natoms();
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

std::tuple<std::string, double, int, int> ShortestNonbonded(const Molecule& m) {
  // This pre-existing native API throws for invalid coordinates. Translate its
  // expected validation errors into a status; Julia raises ArgumentError.
  try {
    const auto result = m.shortest_nonbonded_distance();
    if (!result) return {"", 0.0, -1, -1};
    return {"", result->_distance, result->_atom1, result->_atom2};
  } catch (const std::invalid_argument& error) {
    return {error.what(), 0.0, -1, -1};
  }
}
}  // namespace

void BindJuliaGeometry(jlcxx::Module& mod) {
  mod.method("_get_coordinates", &CoordinatesMatrix);
  mod.method("_set_coordinates", [](Molecule& m, jlcxx::ArrayRef<float, 2> coords) {
    m.SetCoordinates(coords.data());
  });
  mod.method("_x", [](const Molecule& m, int atom) { return m.x(atom); });
  mod.method("_y", [](const Molecule& m, int atom) { return m.y(atom); });
  mod.method("_z", [](const Molecule& m, int atom) { return m.z(atom); });
  mod.method("_setx", [](Molecule& m, int atom, float value) { m.setx(atom, value); });
  mod.method("_sety", [](Molecule& m, int atom, float value) { m.sety(atom, value); });
  mod.method("_setz", [](Molecule& m, int atom, float value) { m.setz(atom, value); });
  mod.method("_setxyz", [](Molecule& m, int atom, float x, float y, float z) { m.setxyz(atom, x, y, z); });
  mod.method("_centroid", &Centroid);
  mod.method("_translate_coordinates", [](Molecule& m, float x, float y, float z) {
    m.translate_atoms(x, y, z);
  });
  mod.method("_distance_between_atoms", [](const Molecule& m, int a1, int a2) {
    return static_cast<double>(m.distance_between_atoms(a1, a2));
  });
  mod.method("_bond_length", [](const Molecule& m, int a1, int a2) {
    if (a1 == a2 || !m.are_bonded(a1, a2)) return -1.0;
    return static_cast<double>(m.bond_length(a1, a2));
  });
  mod.method("_bond_angle", [](const Molecule& m, int a1, int a2, int a3) {
    return static_cast<double>(m.bond_angle(a1, a2, a3, BondedStatus::kOkNotBonded));
  });
  mod.method("_dihedral_angle", [](const Molecule& m, int a1, int a2, int a3, int a4) {
    return static_cast<double>(m.dihedral_angle(a1, a2, a3, a4, BondedStatus::kOkNotBonded));
  });
  mod.method("_signed_dihedral_angle", [](const Molecule& m, int a1, int a2, int a3, int a4) {
    return static_cast<double>(m.signed_dihedral_angle(a1, a2, a3, a4));
  });
  mod.method("_shortest_nonbonded_distance", &ShortestNonbonded);
  mod.method("_longest_intra_molecular_distance", [](const Molecule& m) {
    return static_cast<double>(m.longest_intra_molecular_distance());
  });
  mod.method("_highest_coordinate_dimensionality", [](const Molecule& m) {
    return m.highest_coordinate_dimensionality();
  });
  mod.method("_bump_check", [](const Molecule& m, float distance) { return m.bump_check(distance); });
}
