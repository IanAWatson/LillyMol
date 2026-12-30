#include "Molecule_Lib/graph_regions.h"

#include <cstddef>
#include <vector>

namespace lillymol {

bool
AtomsByRadius(const Molecule& mol, const Set_of_Atoms& starting_atoms,
              int max_radius, std::vector<std::vector<int>>& shells) {
  shells.clear();
  if (max_radius < 0) [[unlikely]] {
    return false;
  }
  for (int atom : starting_atoms) {
    if (atom < 0 || atom >= mol.natoms()) [[unlikely]] {
      return false;
    }
  }
  shells.resize(static_cast<size_t>(max_radius) + 1);
  std::vector<int> distance(mol.natoms(), -1);
  std::vector<int> queue;
  queue.reserve(mol.natoms());
  for (int atom : starting_atoms) {
    if (distance[atom] >= 0) continue;
    distance[atom] = 0;
    shells[0].push_back(atom);
    queue.push_back(atom);
  }
  for (size_t next = 0; next < queue.size(); ++next) {
    const int atom = queue[next];
    if (distance[atom] == max_radius) continue;
    const int next_radius = distance[atom] + 1;
    for (const Bond* bond : mol[atom]) {
      const int other = bond->other(atom);
      if (distance[other] >= 0) continue;
      distance[other] = next_radius;
      shells[next_radius].push_back(other);
      queue.push_back(other);
    }
  }
  return true;
}

}  // namespace lillymol
