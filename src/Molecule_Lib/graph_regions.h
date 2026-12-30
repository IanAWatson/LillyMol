#ifndef MOLECULE_LIB_GRAPH_REGIONS_H_
#define MOLECULE_LIB_GRAPH_REGIONS_H_

#include <vector>

#include "Molecule_Lib/molecule.h"

namespace lillymol {

// Multi-source minimum-distance shells, including the unique seeds at radius 0.
// Shells follow breadth-first discovery order. Always produces max_radius+1
// shells, retaining trailing empties; unseeded components are excluded.
// Returns false for negative radius or invalid seeds and clears `shells`.
// Does not modify the molecule or populate its all-pairs distance cache.
bool AtomsByRadius(const Molecule& mol, const Set_of_Atoms& starting_atoms,
                   int max_radius, std::vector<std::vector<int>>& shells);

}  // namespace lillymol
#endif  // MOLECULE_LIB_GRAPH_REGIONS_H_
