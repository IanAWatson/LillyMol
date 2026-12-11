#ifndef MOLECULE_LIB_BOND_CONJUGATION_H_
#define MOLECULE_LIB_BOND_CONJUGATION_H_

#include <vector>

class Molecule;

// Compute graph-based conjugation flags (0 or 1), one per bond in bond_list()
// order. Does not assign bond numbers or store additional state on Molecule or
// Bond. Recompute after topology/bond-order changes. Aromaticity is perceived
// on demand. This is not a geometry-dependent assessment of orbital overlap.
std::vector<int> BondConjugation(Molecule& mol);

#endif  // MOLECULE_LIB_BOND_CONJUGATION_H_
