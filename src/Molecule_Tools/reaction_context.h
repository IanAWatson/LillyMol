#ifndef MOLECULE_TOOLS_REACTION_CONTEXT_H_
#define MOLECULE_TOOLS_REACTION_CONTEXT_H_

class Molecule;

namespace reaction_context {

// Complete a core/radius context with atoms attached to included atoms
// by nonaromatic double or triple bonds. Input is assumed standardised (including
// neutral nitro groups). Nonzero entries in `included` are preserved; additions
// receive 1. Returns the number added. These context atoms are not new origins
// for the radius calculation. Completion is a single step from the input set;
// newly added atoms do not trigger further additions.
int CompleteMultipleBonds(Molecule& m, int* included);

// Complete multiple bonds, then optionally add N/O atoms singly bonded to an
// included centre with an included terminal =O, =N or =S. Ring bonds qualify.
// Each step uses a fixed input set; additions never recursively propagate.
// Returns the total number of atoms added. The optional step defaults off.
int CompleteContext(Molecule& m, int* included, bool complete_functional_groups = false);

}  // namespace reaction_context

#endif  // MOLECULE_TOOLS_REACTION_CONTEXT_H_
