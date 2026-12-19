#include "Molecule_Tools/retrosynthesis_noop.h"

#include <vector>

#include "Molecule_Lib/smiles.h"

Noop_Match
IsNoopDecomposition(const Molecule& parent, const Molecule& result) {
  Molecule target(parent);
  target.reset_all_atom_map_numbers();

  Molecule whole(result);
  whole.reset_all_atom_map_numbers();

  resizable_array_p<Molecule> frags;
  whole.create_components(frags);

  std::vector<Molecule*> candidates;
  candidates.push_back(&whole);
  for (int i = 0; i < frags.number_elements(); ++i) {
    candidates.push_back(frags[i]);
  }

  const IWString target_smi = target.unique_smiles();
  for (Molecule* c : candidates) {
    if (c->unique_smiles() == target_smi) {
      return Noop_Match::kExact;
    }
  }

  // whole holds every chiral centre of every fragment, so this is the full test.
  if (target.chiral_centres() == 0 && whole.chiral_centres() == 0) {
    return Noop_Match::kNone;
  }

  // Compare again with chirality excluded. The guard restores the global setting
  // when it goes out of scope. invalidate_smiles() forces regeneration.
  Temporarily_Set_Include_Chiral_Info_in_Smiles no_chirality(0);
  target.invalidate_smiles();
  const IWString target_smi_nc = target.unique_smiles();
  for (Molecule* c : candidates) {
    c->invalidate_smiles();
    if (c->unique_smiles() == target_smi_nc) {
      return Noop_Match::kChiralityOnly;
    }
  }

  return Noop_Match::kNone;
}
