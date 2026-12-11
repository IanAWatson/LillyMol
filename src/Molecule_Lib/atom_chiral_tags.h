#ifndef MOLECULE_LIB_ATOM_CHIRAL_TAGS_H_
#define MOLECULE_LIB_ATOM_CHIRAL_TAGS_H_
#include <vector>
class Molecule;
// Stored tetrahedral chirality relative to Atom adjacency order, with implicit
// H/lone pair last: 0 unspecified, 1 clockwise, 2 counterclockwise. Not CIP.
// Recompute after edits; does not assess whether centres are stereogenic.
std::vector<int> AtomChiralTags(const Molecule& mol);
#endif
