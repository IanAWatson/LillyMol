#include "Molecule_Lib/bond_conjugation.h"

#include <algorithm>
#include <vector>

#include "Molecule_Lib/atom.h"
#include "Molecule_Lib/bond.h"
#include "Molecule_Lib/element.h"
#include "Molecule_Lib/molecule.h"

namespace {

struct AtomConjugation {
  int _coordination = 0;
  int _eligible_neighbours = 0;
  int _pi_neighbours = 0;
  bool _eligible = false;
};

// LillyMol uses neutral pentavalent N=O for nitro and N-oxides. Allow
// eligibility equivalent to N+/O- without modifying the input representation.
bool
NeutralNitrogenOxide(const Atom& atom, Molecule& mol, atom_number_t nitrogen) {
  if (atom.atomic_number() != 7 || atom.formal_charge() != 0 ||
      atom.ncon() != 3 || atom.nbonds() != 5) {
    return false;
  }
  for (const Bond* bond : atom) {
    const atom_number_t other = bond->other(nitrogen);
    if (bond->is_double_bond() && mol.atomic_number(other) == 8 && mol.ncon(other) == 1) {
      return true;
    }
  }
  return false;
}

bool
Eligible(Molecule& mol, atom_number_t i, int coordination, int hydrogens) {
  if (coordination > 3) {
    return false;
  }
  const Atom& atom = mol.atom(i);
  const Element* element = atom.element();
  const int normal_valence = element->normal_valence();
  int outer_electrons;
  if (normal_valence <= 1 || element->is_metal() ||
      !element->outer_shell_electrons(outer_electrons)) {
    return false;
  }

  int charge = atom.formal_charge();
  if (charge == 0 && atom.nbonds() + hydrogens > normal_valence) {
    if (!NeutralNitrogenOxide(atom, mol, i)) {
      return false;
    }
    charge = 1;  // Eligibility equivalent to charge-separated nitrogen oxide.
  }

  // Do not extend aromatic conjugation through ordinary P/S lone pairs.
  // Terminal sulfur (a thione or thiolate) is still eligible. Aromatic bonds
  // themselves are marked independently of this exocyclic eligibility rule.
  if (atom.atomic_number() > 10 &&
      (outer_electrons == 5 || (outer_electrons == 6 && coordination >= 2))) {
    return false;
  }

  // Unsaturation plus available nonbonding electrons gives a candidate donor.
  // An isolated multiple bond is not sufficient: the bond passes below also
  // require a second eligible neighbour at one endpoint.
  const int nonbonding = std::max(outer_electrons - normal_valence - charge, 0);
  return normal_valence - coordination + nonbonding > 0;
}

bool
CanExtend(const AtomConjugation& info, bool multiple) {
  if (!info._eligible || info._coordination < 2) {
    return false;
  }
  return multiple ? info._eligible_neighbours > 1 : info._pi_neighbours > 0;
}

}  // namespace

std::vector<int>
BondConjugation(Molecule& mol) {
  const int nbonds = mol.nedges();
  std::vector<int> result(nbonds, 0);
  if (nbonds == 0) {
    return result;
  }
  mol.compute_aromaticity_if_needed();

  std::vector<AtomConjugation> atoms(mol.natoms());
  for (int i = 0; i < mol.natoms(); ++i) {
    const int hydrogens = mol.implicit_hydrogens(i);
    atoms[i]._coordination = mol.ncon(i) + hydrogens;
    atoms[i]._eligible = Eligible(mol, i, atoms[i]._coordination, hydrogens);
  }

  // Count eligible neighbours and multiple/aromatic connections once. The
  // subsequent per-bond decision uses these counts without which_bond(),
  // assigning bond numbers, or repeatedly searching atom adjacency lists.
  for (const Bond* bond : mol.bond_list()) {
    const int a = bond->a1();
    const int b = bond->a2();
    if (!atoms[a]._eligible || !atoms[b]._eligible) {
      continue;
    }
    ++atoms[a]._eligible_neighbours;
    ++atoms[b]._eligible_neighbours;
    if (bond->is_aromatic() || bond->is_double_bond() || bond->is_triple_bond()) {
      ++atoms[a]._pi_neighbours;
      ++atoms[b]._pi_neighbours;
    }
  }

  int index = 0;
  for (const Bond* bond : mol.bond_list()) {
    if (bond->is_aromatic()) {
      result[index++] = 1;
      continue;
    }
    const AtomConjugation& a = atoms[bond->a1()];
    const AtomConjugation& b = atoms[bond->a2()];
    if (a._eligible && b._eligible) {
      const bool multiple = bond->is_double_bond() || bond->is_triple_bond();
      result[index] = CanExtend(a, multiple) || CanExtend(b, multiple);
    }
    ++index;
  }
  return result;
}
