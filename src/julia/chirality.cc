#include "julia/chirality.h"

#include <algorithm>
#include <cstdint>

#include "jlcxx/array.hpp"
#include "Molecule_Lib/atom_chiral_tags.h"
#include "Molecule_Lib/molecule.h"

namespace {
void CentreValues(const Chiral_Centre& centre, intptr_t* data) {
  data[0] = centre.a();
  data[1] = centre.top_front();
  data[2] = centre.top_back();
  data[3] = centre.left_down();
  data[4] = centre.right_down();
  data[5] = centre.chirality_known() != 0;
  data[6] = centre.complete() != 0;
}

jl_value_t* Centres(const Molecule& m) {
  jl_value_t* type = nullptr;
  jl_value_t* result = nullptr;
  JL_GC_PUSH2(&type, &result);
  type = jl_apply_array_type(reinterpret_cast<jl_value_t*>(jl_long_type), 2);
  auto* array = jl_alloc_array_2d(type, 7, m.chiral_centres());
  result = reinterpret_cast<jl_value_t*>(array);
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(array);
  for (const Chiral_Centre* centre : m.ChiralCentres()) {
    CentreValues(*centre, data);
    data += 7;
  }
  JL_GC_POP();
  return result;
}

jl_value_t* CentreAtAtom(const Molecule& m, int atom) {
  const Chiral_Centre* centre = m.chiral_centre_at_atom(atom);
  if (centre == nullptr) return jl_nothing;
  jlcxx::Array<intptr_t> result(7);
  CentreValues(*centre, jlcxx::jlcxx_array_data<intptr_t>(result.wrapped()));
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}

jl_value_t* Tags(const Molecule& m) {
  const auto tags = AtomChiralTags(m);
  jlcxx::Array<intptr_t> result(tags.size());
  auto* data = jlcxx::jlcxx_array_data<intptr_t>(result.wrapped());
  std::copy(tags.begin(), tags.end(), data);
  return reinterpret_cast<jl_value_t*>(result.wrapped());
}
}  // namespace

void BindJuliaChirality(jlcxx::Module& mod) {
  mod.set_const("_chiral_implicit_hydrogen", kChiralConnectionIsImplicitHydrogen);
  mod.set_const("_chiral_lone_pair", kChiralConnectionIsLonePair);
  mod.set_const("_chiral_unspecified", kInvalidAtomNumber);
  mod.method("_number_chiral_centres", [](const Molecule& m) { return m.chiral_centres(); });
  mod.method("_chiral_centres", &Centres);
  mod.method("_chiral_centre_at_atom", &CentreAtAtom);
  mod.method("_atom_chiral_tags", &Tags);
  mod.method("_invert_chirality_on_atom", [](Molecule& m, int atom) {
    const Chiral_Centre* centre = m.chiral_centre_at_atom(atom);
    if (centre == nullptr || !centre->complete()) return 0;
    return m.invert_chirality_on_atom(atom);
  });
  mod.method("_remove_chiral_centre_at_atom", [](Molecule& m, int atom) {
    if (m.chiral_centre_at_atom(atom) == nullptr) return 0;
    return m.remove_chiral_centre_at_atom(atom);
  });
}
