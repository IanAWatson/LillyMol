#ifndef MOLECULE_TOOLS_RETROSYNTHESIS_NOOP_H_
#define MOLECULE_TOOLS_RETROSYNTHESIS_NOOP_H_

#include "Molecule_Lib/molecule.h"

// Result of checking whether a decomposition reproduces its own target.
enum class Noop_Match { kNone, kExact, kChiralityOnly };

// Is the target one of the precursors? The whole precursor set and each of its
// fragments are compared with the target's unique smiles. Atom maps are removed
// from copies, so the caller's molecules are unchanged. The chirality-free
// comparison is only tried when the target or a precursor has chiral centres. The
// global include-chirality setting is restored on return.
Noop_Match IsNoopDecomposition(const Molecule& parent, const Molecule& result);

#endif  // MOLECULE_TOOLS_RETROSYNTHESIS_NOOP_H_
