#include "Molecule_Lib/atom_chiral_tags.h"

#include <array>

#include "Molecule_Lib/chiral_centre.h"
#include "Molecule_Lib/molecule.h"

std::vector<int>
AtomChiralTags(const Molecule& mol) {
  std::vector<int> result(mol.natoms(), 0);
  for (const Chiral_Centre* centre : mol.ChiralCentres()) {
    if (!centre->chirality_known() || !centre->complete()) {
      continue;
    }
    const Atom& atom = mol.atom(centre->a());
    if (atom.ncon() != 3 && atom.ncon() != 4) {
      continue;
    }
    const std::array<int, 4> positions = {centre->top_front(), centre->top_back(),
                                        centre->left_down(), centre->right_down()};
    std::array<int, 4> order;
    bool valid = true;
    int virtual_connections = 0;
    for (int i = 0; i < 4; ++i) {
      const int connection = positions[i];
      if (connection == kChiralConnectionIsImplicitHydrogen ||
          connection == kChiralConnectionIsLonePair) {
        order[i] = 3;
        ++virtual_connections;
        continue;
      }
      order[i] = -1;
      for (int j = 0; j < atom.ncon(); ++j) {
        if (atom[j]->other(centre->a()) == connection) {
          order[i] = j;
          break;
        }
      }
      if (order[i] < 0) {
        valid = false;
      }
    }
    if (!valid || virtual_connections != 4 - atom.ncon()) {
      continue;
    }
    int inversions = 0;
    for (int i = 0; i < 4; ++i) {
      for (int j = i + 1; j < 4; ++j) {
        if (order[i] == order[j]) {
          valid = false;
        }
        inversions += order[i] > order[j];
      }
    }
    if (valid) {
      result[centre->a()] = inversions % 2 ? 1 : 2;
    }
  }
  return result;
}
