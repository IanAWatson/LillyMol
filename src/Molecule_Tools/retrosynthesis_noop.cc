#include "Molecule_Tools/retrosynthesis_noop.h"

#include "Molecule_Lib/smiles.h"

Noop_Target::Noop_Target(const Molecule& target)
    : _natoms(target.natoms()), _chiral(target.chiral_centres() > 0) {
  // unique_smiles() is not const, and the copy is needed for the chirality-free form.
  Molecule copy(target);
  _usmi = copy.unique_smiles();

  if (!_chiral) {
    _usmi_no_chirality = _usmi;
    return;
  }

  // The guard restores the global setting when it goes out of scope.
  Temporarily_Set_Include_Chiral_Info_in_Smiles no_chirality(0);
  copy.invalidate_smiles();
  _usmi_no_chirality = copy.unique_smiles();
}

Noop_Match
IsNoopDecomposition(const Noop_Target& target, Molecule& result,
                    const IWString& result_usmi) {
  if (result_usmi == target.usmi()) {
    return Noop_Match::kExact;
  }

  // A fragment can only be the target if the result has more than one fragment,
  // and at least as many atoms as the target. Otherwise the whole result is the
  // only candidate, and it has already been compared.
  resizable_array_p<Molecule> frags;
  if (result.number_fragments() > 1 && target.natoms() <= result.natoms()) {
    result.create_components(frags);
  }

  for (int i = 0; i < frags.number_elements(); ++i) {
    if (frags[i]->unique_smiles() == target.usmi()) {
      return Noop_Match::kExact;
    }
  }

  // result holds every chiral centre of every fragment, so this is the full test.
  if (!target.chiral() && result.chiral_centres() == 0) {
    return Noop_Match::kNone;
  }

  // Compare again with chirality excluded. The guard restores the global setting
  // when it goes out of scope. The cached smiles of result and its fragments were
  // made with chirality excluded, so they are discarded before the next use.
  Noop_Match answer = Noop_Match::kNone;
  {
    Temporarily_Set_Include_Chiral_Info_in_Smiles no_chirality(0);
    result.invalidate_smiles();
    if (result.unique_smiles() == target.usmi_no_chirality()) {
      answer = Noop_Match::kChiralityOnly;
    }
    for (int i = 0; answer == Noop_Match::kNone && i < frags.number_elements(); ++i) {
      frags[i]->invalidate_smiles();
      if (frags[i]->unique_smiles() == target.usmi_no_chirality()) {
        answer = Noop_Match::kChiralityOnly;
      }
    }
  }
  result.invalidate_smiles();

  return answer;
}

Noop_Match
IsNoopDecomposition(const Molecule& parent, const Molecule& result) {
  const Noop_Target target(parent);
  Molecule copy(result);
  const IWString result_usmi(copy.unique_smiles());
  return IsNoopDecomposition(target, copy, result_usmi);
}
