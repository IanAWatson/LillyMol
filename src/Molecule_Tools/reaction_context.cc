#include "Molecule_Tools/reaction_context.h"

#include "Molecule_Lib/molecule.h"

namespace reaction_context {

int
CompleteMultipleBonds(Molecule& m, int* included) {
  m.compute_aromaticity_if_needed();
  Set_of_Atoms additions;
  for (int i = 0; i < m.natoms(); ++i) {
    if (included[i]) {
      continue;
    }
    const Atom* atom = m.atomi(i);
    for (const Bond* bond : *atom) {
      if (!included[bond->other(i)]) {
        continue;
      }
      if (bond->is_aromatic() || !(bond->is_double_bond() || bond->is_triple_bond())) {
        continue;
      }
      additions.add(i);
      break;  // Each excluded atom is added at most once.
    }
  }
  // Delay updates until the scan is complete: added atoms must not expand the
  // context again, and atom order must not influence selection.
  additions.set_vector(included, 1);
  return additions.number_elements();
}

namespace {

bool
HasIncludedTerminalDoubleBond(Molecule& m, atom_number_t centre, const int* included) {
  for (const Bond* bond : *m.atomi(centre)) {
    if (bond->is_aromatic() || !bond->is_double_bond()) {
      continue;
    }
    const atom_number_t other = bond->other(centre);
    if (!included[other]) {
      continue;
    }
    const Atom* atom = m.atomi(other);
    if (atom->ncon() != 1) {
      continue;
    }
    const atomic_number_t z = atom->atomic_number();
    if (z == 7 || z == 8 || z == 16) {
      return true;
    }
  }
  return false;
}

int
CompleteFunctionalGroups(Molecule& m, int* included) {
  Set_of_Atoms additions;
  for (int i = 0; i < m.natoms(); ++i) {
    if (included[i]) {
      continue;
    }
    const Atom* atom = m.atomi(i);
    if (atom->atomic_number() != 7 && atom->atomic_number() != 8) {
      continue;
    }
    for (const Bond* bond : *atom) {
      const atom_number_t centre = bond->other(i);
      if (!included[centre]) {
        continue;
      }
      if (bond->is_aromatic() || !bond->is_single_bond()) {
        continue;
      }
      if (HasIncludedTerminalDoubleBond(m, centre, included)) {
        additions.add(i);
        break;
      }
    }
  }
  additions.set_vector(included, 1);
  return additions.number_elements();
}

}  // namespace

int
CompleteContext(Molecule& m, int* included, bool complete_functional_groups) {
  int added = CompleteMultipleBonds(m, included);
  if (complete_functional_groups) {
    added += CompleteFunctionalGroups(m, included);
  }
  return added;
}

}  // namespace reaction_context
