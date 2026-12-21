#ifndef MOLECULE_TOOLS_RETROSYNTHESIS_NOOP_H_
#define MOLECULE_TOOLS_RETROSYNTHESIS_NOOP_H_

#include "Molecule_Lib/molecule.h"

// Result of checking whether a decomposition reproduces its own target.
enum class Noop_Match { kNone, kExact, kChiralityOnly };

// The unique smiles of a target, with and without chirality. Unique smiles
// ignore atom map numbers. Compute once per target, not once per decomposition.
class Noop_Target {
 public:
  // Copies target once, as the chirality-free smiles need the copy to be modified.
  explicit Noop_Target(const Molecule& target);

  const IWString& usmi() const { return _usmi; }
  const IWString& usmi_no_chirality() const { return _usmi_no_chirality; }
  int natoms() const { return _natoms; }
  bool chiral() const { return _chiral; }

 private:
  int _natoms;
  bool _chiral;
  IWString _usmi;
  IWString _usmi_no_chirality;
};

// Is the target one of the precursors? The whole precursor set and each of its
// fragments are compared with the target's unique smiles. result_usmi must be
// the unique smiles of result, and result is modified only in its smiles cache.
// The chirality-free comparison is only tried when the target or the precursors
// have chiral centres. The global include-chirality setting is restored on return.
Noop_Match IsNoopDecomposition(const Noop_Target& target, Molecule& result,
                               const IWString& result_usmi);

// Convenience form that computes the smiles itself. The inputs are not modified.
Noop_Match IsNoopDecomposition(const Molecule& parent, const Molecule& result);

#endif  // MOLECULE_TOOLS_RETROSYNTHESIS_NOOP_H_
