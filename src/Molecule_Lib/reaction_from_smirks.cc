#include <stdlib.h>

#include <iostream>
#include <memory>
#include <unordered_map>
#include <vector>

#include "Foundational/iwmisc/misc.h"

// #define TESTING_STUFF
#ifdef TESTING_STUFF
#include "Foundational/cmdline/cmdline.h"

#include "Molecule_Lib/aromatic.h"
#endif

#include "iwreaction.h"
#include "molecule_to_query.h"
#include "rxn_file.h"

using std::cerr;

static int smirks_lost_atom_means_remove_fragment = 1;

void
set_smirks_lost_atom_means_remove_fragment(int s) {
  smirks_lost_atom_means_remove_fragment = s;
}

// Deal with smirks like [U]-[c:1]>>[*:1]
static int remove_elements_in_lhs_but_missing_in_rhs = 0;

void
set_smirks_remove_elements_in_lhs_but_missing_in_rhs(int s) {
  remove_elements_in_lhs_but_missing_in_rhs = s;
}

// This can also deal with [U]-[C:1]>>[*:1] - an unmapped atom on the LHS
// whose element does not appear anywhere in the product is a leaving-group/
// connector atom and is removed. On by default: this is the correct,
// expected handling of the common "anonymous dummy-atom connector" SMIRKS
// idiom (e.g. [U]-[*:1].[U]-[*:2]>>[*:1]-[*:2]), not an optional behaviour.
// Retained for anyone who needs to disable it.
static int remove_unmapped_atoms_in_lhs = 1;
void
set_smirks_remove_unmapped_atoms_in_lhs(int s) {
  remove_unmapped_atoms_in_lhs = s;
}

// Before refusing an ambiguous unmapped-on-both-sides SMIRKS (see the check
// in construct_from_smirks below), try LillyMol's existing, admittedly
// rudimentary, RXN_File heuristic atom mapper (the same machinery used
// today for .rxn files and reaction-smiles) to see if it can uniquely
// resolve some of the currently-unmapped atom correspondences. On by
// default; this is a best-effort pre-pass, not a robust/complete atom
// mapper - it cannot make things worse than today's refusal (an atom it
// can't resolve is simply left unmapped, falling through to the refusal
// check unchanged), but it is a heuristic, so disable it here if strictly
// conservative behaviour is required.
static int resolve_unmapped_atoms_via_heuristic_mapper = 1;
void
set_smirks_resolve_unmapped_atoms_via_heuristic_mapper(int s) {
  resolve_unmapped_atoms_via_heuristic_mapper = s;
}

// Forward declarations - defined later in this file, alongside
// IdentifyElementsInQuery/IdentifyMissingElements/SetRemoveAtomicNumberInner,
// which they are closely related to; used earlier, from
// IWReaction::construct_from_smirks.
static void IdentifyElementsInQuery(const Substructure_Atom& qry,
                                    resizable_array<atomic_number_t>& result);
static void IdentifyAllElementsInQuery(const Substructure_Atom& qry,
                                        resizable_array<atomic_number_t>& result);
static void IdentifyUnmappedLeavingAtoms(const Substructure_Atom& qry,
                                         const resizable_array<atomic_number_t>& product_elements,
                                         Reaction_Site& srs);
static void ResolveUnmappedAtomsViaHeuristicMapper(IWReaction& rxn,
                                                    Substructure_Query& product_molecule);

int
IWReaction::construct_from_smirks(const const_IWSubstring& smirks) {
  if (!smirks.starts_with("F:")) {
    return _construct_from_smirks(smirks);
  }

  IWString fname(smirks);
  fname.remove_leading_chars(2);

  iwstring_data_source input(fname.null_terminated_chars());
  if (!input.good()) {
    cerr << "IWReaction::construct_from_smirks:cannot open '" << fname << "'\n";
    return 0;
  }

  const_IWSubstring buffer;

  if (!input.next_record(buffer)) {
    cerr << "IWReaction::const_IWSubstring:cannot read smirks from '" << fname << "'\n";
    return 0;
  }

  return _construct_from_smirks(buffer);
}

int
IWReaction::_construct_from_smirks(const const_IWSubstring& smirks) {
  int square_bracket_level = 0;
  const int n = smirks.length();

  int first_open_angle = -1;
  int second_open_angle = -1;

  for (int i = 0; i < n; ++i) {
    const char c = smirks[i];
    if (']' == c) {
      square_bracket_level--;
    } else if ('[' == c) {
      square_bracket_level++;
    } else if (0 == square_bracket_level && '>' == c) {
      if (first_open_angle < 0) {
        first_open_angle = i;
      } else {
        second_open_angle = i;
        break;
      }
    }
  }

  if (second_open_angle < 0) {
    cerr << "IWReaction::build_from_smirks:yipes, did not find >> construct '" << smirks
         << "'\n";
    return 0;
  }

  const_IWSubstring reagents, products;

  smirks.from_to(0, first_open_angle - 1, reagents);

  // cerr << "Reagents " << reagents << '\n';

  smirks.from_to(second_open_angle + 1, smirks.length() - 1, products);

  // cerr << "products " << products << '\n';

  return construct_from_smirks(reagents, products);
}

void
fetch_closing_paren(const_IWSubstring& buffer, IWString& token) {
  int paren_level = 1;
  for (auto i = 1; i < buffer.length(); ++i) {
    const auto c = buffer[i];
    if ('(' == c) {
      paren_level++;
    } else if (')' == c) {
      paren_level--;

      if (0 == paren_level) {
        buffer.from_to(1, i - 1, token);
        buffer += i;
        return;
      }
    }
  }

  cerr << "fetch_closing_paren:did not find closing paren '" << buffer
       << "'\n";  // should not happen

  return;
}

/*
  We try to match the Daylight component level grouping
  thing, WITH THE EXCEPTION OF THE ZERO LEVEL CONCEPT

  So, (smarts1.smarts2).smarts3

  means smarts1 and smarts2 must be in the scaffold, and smarts3 is
  in the sidechain.
*/

#ifdef OLD_VERSION_DOES_NOT_WORK
static int
tokenise_smarts_into_components(const_IWSubstring smarts,  // pass by value
                                resizable_array_p<IWString>& components) {
  // cerr << "Smarts '" << smarts << "'\n";

  while (smarts.length() > 0) {
    //  cerr << "  smarts '" << smarts << "'\n";

    if (smarts.starts_with('(')) {
      IWString* c = new IWString;
      fetch_closing_paren(smarts, *c);
      components.add(c);
      smarts++;
      if (smarts.starts_with('.')) {
        smarts++;
      }
    } else {
      IWString* s = new IWString;

      //    cerr << "Check " << smarts.length() << " characters\n";
      for (int i = 0; i < smarts.length(); ++i) {
        const char c = smarts[i];

        if ('.' != c) {
          s->add(c);
          continue;
        }

        if (smarts.matches_at_position(i, "...", 3)) {
          *s << "...";
          i += 2;
          continue;
        }

        //      cerr << "Found '" << *s << "'\n";
        components.add(s);

        smarts += (i + 1);
        //      cerr << "Smarts updated to " << smarts << '\n';
        s = nullptr;
        break;
      }

      if (s != nullptr && s->length() > 0) {
        //      cerr << "At end of loop '" << *s << "'\n";
        components.add(s);
        //      cerr << "Smarts now " << smarts << " s '" << *s << "' s->length() " <<
        //      s->length() << '\n';
        smarts += s->length();
      }
    }
  }

  return components.number_elements();
}
#endif

// This badly needs unit tests.
static int
tokenise_smarts_into_components(const_IWSubstring smarts,  // pass by value
                                resizable_array_p<IWString>& components) {
#ifdef debug_TOKENISE_SMARTS_INTO_COMPONENTS
  cerr << "Smarts '" << smarts << "'\n";
#endif

  while (smarts.length() > 0) {
#ifdef debug_TOKENISE_SMARTS_INTO_COMPONENTS
    cerr << "  smarts '" << smarts << "' length " << smarts.length() << '\n';
#endif

    if (smarts.starts_with('(')) {
      IWString* c = new IWString;
      fetch_closing_paren(smarts, *c);
      components.add(c);
      smarts++;
      if (smarts.starts_with('.')) {
        smarts++;
      }
    } else {
      IWString* s = new IWString;

      while (smarts.length() > 0) {
        const char c = smarts[0];

        if ('.' != c) {
          s->add(c);
          smarts++;
          if (smarts.empty()) {
            components.add(s);
            break;
          }
          continue;
        }

        if (smarts.starts_with("...")) {
          *s << "...";
          smarts += 3;
          continue;
        }

        // We are left with the case of smarts[0] == '.'
        components.add(s);
        smarts++;
        break;
      }
    }
  }

  return components.number_elements();
}

#ifdef NO_LONGER_USED_JJJJJ
static void
file_scope_identify_atom_map_numbers(const Substructure_Query& q,
                                     extending_resizable_array<int>& numbers_in_use) {
  for (int i = 0; i < q.number_elements(); ++i) {
    q[i]->identify_atom_map_numbers(numbers_in_use);
  }

  return;
}

static void
file_scope_identify_atom_map_numbers(const Molecule& m,
                                     extending_resizable_array<int>& numbers_in_use) {
  const int matoms = m.natoms();

  for (int i = 0; i < matoms; ++i) {
    const auto a = m.atom_map_number(i);

    if (0 == a) {
      continue;
    }

    numbers_in_use[a]++;
  }

  return;
}
#endif

int
IWReaction::construct_from_smirks(const const_IWSubstring& reagents,
                                  const const_IWSubstring& products) {
  if (0 != reagents.balance('(', ')')) {
    cerr << "IWReaction::construct_from_smirks:unbalanced parentheses in reagent "
            "specification '"
         << reagents << "'\n";
    return 0;
  }

  resizable_array_p<IWString> smarts;

  if (!tokenise_smarts_into_components(reagents, smarts)) {
    cerr << "IWReaction::construct_from_smirks:cannot separate reagent smarts\n";
    return 0;
  }

//#define DEBUG_SMIRKS_TOKENISING
#ifdef DEBUG_SMIRKS_TOKENISING
  cerr << "From '" << reagents << "' generate\n";
  for (auto i = 0; i < smarts.number_elements(); ++i) {
    const IWString& s = *(smarts[i]);

    cerr << ' ' << s << '\n';
  }
#endif

  const IWString& s = *(smarts[0]);
  if (!this->create_from_smarts(s)) {
    cerr << "IWReaction::construct_from_smirks:cannot interpret scaffold smarts '" << s
         << "'\n";
    return 0;
  }
  // Retain the scaffold's own smarts text so BuildProto (and therefore
  // to_textproto in the Python bindings) can faithfully round-trip a
  // SMIRKS-constructed reaction, not just a proto-constructed one.
  this->retain_smarts(s);

  for (auto i = 1; i < smarts.number_elements(); ++i) {
    std::unique_ptr<Sidechain_Reaction_Site>r = std::make_unique<Sidechain_Reaction_Site>();

    // cerr << "Building sidechain from " << *smarts[i] << '\n';
    if (!r->create_from_smarts(*smarts[i])) {
      cerr << "IWReaction::construct_from_smirks:invalid sidechain smarts '"
           << (*smarts[i]) << "'\n";
      return 0;
    }
    r->retain_smarts(*smarts[i]);

    _sidechains << r.release();
  }

  Substructure_Query product_molecule;

  if (!product_molecule.create_from_smarts(products)) {
    cerr << "IWReaction::construct_from_smirks:invalid product " << products << '\n';
    return 0;
  }

  // the RHS cannot contain ambiguous elements

  if (product_molecule.any_query_atom([](const Substructure_Atom* q) {
        if (q->element().number_elements() > 1) {
          return 1;
        } else {
          return 0;
        }
      })) {
    cerr << "IWReaction::construct_from_smirks:RHS has multiple elements, "
            "impossible\n";
    return 0;
  }

  // An unmapped reactant atom whose element never appears anywhere in the
  // product is a leaving-group/connector atom (e.g. [U] in
  // [U]-[*:1].[U]-[*:2]>>[*:1]-[*:2]) and should be removed. This must run
  // before atom map numbers are gathered below, and is independent of that
  // bookkeeping - removal here is driven directly by each reactant's own
  // Reaction_Site, the same mechanism construct_from_proto uses.
  if (remove_unmapped_atoms_in_lhs) {
    resizable_array<atomic_number_t> product_elements;
    // A scaffold/sidechain/product component can have more than one root
    // atom - a dot-disconnected group inside one component's SMARTS, e.g.
    // the "([U]-[*:1].[Np]-[*:2])" half of a two-connector-pair scaffold.
    // Every such root must be walked, not just root_atom(0) (confirmed a
    // real bug: ignoring the other root(s) here previously produced a
    // malformed product - leftover connector atom, broken aromaticity -
    // on exactly this shape of SMIRKS).
    for (int i = 0; i < product_molecule.item(0)->root_atoms(); ++i) {
      IdentifyAllElementsInQuery(*(product_molecule.item(0)->root_atom(i)), product_elements);
    }

    Reaction_Site& me = *this;
    for (int i = 0; i < this->item(0)->root_atoms(); ++i) {
      IdentifyUnmappedLeavingAtoms(*(this->item(0)->root_atom(i)), product_elements, me);
    }
    for (Sidechain_Reaction_Site* srs : _sidechains) {
      for (int i = 0; i < srs->item(0)->root_atoms(); ++i) {
        IdentifyUnmappedLeavingAtoms(*(srs->item(0)->root_atom(i)), product_elements, *srs);
      }
    }
  }

  // Before the ambiguity-refusal check below gives up on an unmapped atom,
  // try LillyMol's existing (admittedly rudimentary) RXN_File heuristic
  // atom mapper to see if it can uniquely resolve some of these unmapped
  // correspondences on its own - e.g. a single halogen on each side with
  // otherwise unique connectivity. This is a best-effort heuristic: it can
  // safely fail to resolve an atom (falls through to the refusal check
  // below unchanged), but in principle could assign a confidently-wrong
  // mapping via its two known soft spots - the synthetic placeholder
  // element it invents for a query atom with no concrete element
  // (collisions there are safe, just reduce how much it can resolve, never
  // wrong), and defaulting an ambiguous SMARTS bond (e.g. "-,=") to a
  // single bond for hashing purposes, which could rarely produce a
  // wrong-but-unique connectivity hash match elsewhere in the molecule.
  // Must run after the leaving-atom-removal block above so a dummy/
  // connector atom (e.g. [U]) is not mistakenly paired with some unrelated
  // same-placeholder-element atom before it is recognized as a leaving
  // atom; note add_atom_to_be_removed only queues atom numbers for later
  // removal, it does not prune the query tree itself, so the adapter below
  // independently skips atoms already queued for removal.
  if (resolve_unmapped_atoms_via_heuristic_mapper) {
    ResolveUnmappedAtomsViaHeuristicMapper(*this, product_molecule);
  }

  // GAther up all the atom map numbers that are in use on both sides

  extending_resizable_array<int> ramn;  // reagent atom map numbers
  this->identify_atom_map_numbers(ramn);

  const auto ns = _sidechains.number_elements();

  for (int i = 0; i < ns; ++i) {
    _sidechains[i]->identify_atom_map_numbers(ramn);
  }

//#define DEBUG_CONSTRUCT_FROM_SMIRKS
#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
  cerr << "Reagent atom numbers";
  for (int i = 0; i < ramn.number_elements(); ++i) {
    if (ramn[i] > 0) {
      cerr << ' ' << i;
    }
  }
  cerr << '\n';
#endif

  // On the LHS, each atom map number must be used once

  int h = 0;  // highest atom man number in use

  for (int i = 1; i < ramn.number_elements(); ++i) {
    if (0 == ramn[i]) {
      continue;
    }

    h = i;

    if (1 == ramn[i]) {
      continue;
    }

    cerr << "IWReaction::construct_from_smirks:atom map number " << i << " found "
         << ramn[i] << " occurrences\n";
    return 0;
  }

  const int h2 = product_molecule.highest_atom_map_number();
  if (h2 > h) {
    h = h2;
  }

#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
  cerr << "Highest atom map number in use " << h << '\n';
#endif

  // Detect the ambiguous case BEFORE assigning synthetic map numbers below:
  // an atom left unmapped in a reactant query and an atom left unmapped in
  // the product query, of the same element, cannot be distinguished as
  // "the same unchanged atom, just not bothered to map" vs "the LHS atom
  // disappears and an unrelated new RHS atom of the same element appears".
  // The code below (assign_atom_map_numbers on the product, followed by
  // the orphan-atom loop) silently assumes the latter for every such atom,
  // which is correct when a genuinely new atom is being introduced, but
  // SILENTLY DUPLICATES an unmapped substituent/ring that was meant to be
  // carried through unchanged (confirmed directly: an entire unmapped
  // benzyl group present unchanged on both sides of a smirks was fully
  // duplicated in the product, not merely one atom). Rather than guess,
  // fail the construction so the ambiguity is visible and the caller can
  // add an explicit atom map number to disambiguate.
  {
    resizable_array<atomic_number_t> unmapped_reactant_elements;
    for (int i = 0; i < this->item(0)->root_atoms(); ++i) {
      IdentifyElementsInQuery(*(this->item(0)->root_atom(i)), unmapped_reactant_elements);
    }
    for (const Sidechain_Reaction_Site* srs : _sidechains) {
      for (int i = 0; i < srs->item(0)->root_atoms(); ++i) {
        IdentifyElementsInQuery(*(srs->item(0)->root_atom(i)), unmapped_reactant_elements);
      }
    }
    resizable_array<atomic_number_t> unmapped_product_elements;
    for (int i = 0; i < product_molecule.item(0)->root_atoms(); ++i) {
      IdentifyElementsInQuery(*(product_molecule.item(0)->root_atom(i)), unmapped_product_elements);
    }

    for (atomic_number_t z : unmapped_product_elements) {
      if (unmapped_reactant_elements.contains(z)) {
        cerr << "IWReaction::construct_from_smirks:ambiguous smirks - atomic number "
             << z << " is unmapped on both the reactant and product sides. "
             << "Add an explicit atom map number to disambiguate whether this is "
             << "the same atom carried through unchanged, or a leaving atom plus "
             << "an unrelated new atom; otherwise it would be silently duplicated.\n";
        return 0;
      }
    }
  }

  // We need to assign atom map numbers to unmapped atoms in the product. These are, by
  // definition orphan atoms.

  product_molecule.assign_atom_map_numbers(h);

#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
  cerr << "After assigning atom map number to product atoms, h = " << h << '\n';
#endif

  // Ensure that all atom numbers are present. Identify any orphans - atoms in the
  // products that do not have a corresponding atom in the reagents

  extending_resizable_array<int> pamn(0);
  product_molecule.identify_atom_map_numbers(pamn);

  if (pamn.empty()) {
    cerr << "IWReaction::construct_from_smirks:No mapped atoms on RHS, cannot continue\n";
    return 0;
  }

  int istop = h + 1;

  resizable_array<int> orphan_atoms;

  for (int i = 1; i < istop; i++) {
#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
    cerr << "i = " << i << " ran " << ramn[i] << " pan " << pamn[i] << '\n';
#endif

    if (1 == ramn[i] && 1 == pamn[i]) {  // one occurrence on LHS and RHS
      continue;
    }

    if (0 == ramn[i] && 0 == pamn[i]) {  // atom map number not used either side, OK
      continue;
    }

    if (ramn[i] == pamn[i]) {  // equal, but not 1, bad
      cerr << "IWReaction::construct_from_smirks:atom map " << i << " used " << ramn[i]
           << " in reagents and " << pamn[i] << " in products\n";
      return 0;
    }

    if (1 == ramn[i] && 0 == pamn[i]) {  // atom disappears, this is OK
      continue;
    }

    if (0 == ramn[i] && 1 == pamn[i]) {
      orphan_atoms.add(i);
      continue;
    }

    cerr << "IWReaction::construct_from_smirks:atom number mismatch, atom " << i
         << " in reagents " << ramn[i] << " in products " << pamn[i] << '\n';
    return 0;
  }

  Molecule orphan_molecule;

  // Record which reactant query atoms carry a map number that is used in the product.
  // Used when reachable product semantics are in effect, see
  // IWReaction::_perform_reaction.
  // Indexed by initial atom number, which is the embedding position of a query atom.
  auto kept_query_atoms = [&pamn](Single_Substructure_Query* q) {
    const int n = q->highest_initial_atom_number() + 1;
    std::vector<char> kept(n > 0 ? n : 0, 0);
    for (int i = 0; i < n; ++i) {
      const Substructure_Atom* a = q->query_atom_with_initial_atom_number(i);
      if (a == nullptr) {
        continue;
      }
      const int m = a->atom_map_number();
      if (m > 0 && m < pamn.number_elements() && pamn[m] > 0) {
        kept[i] = 1;
      }
    }
    return kept;
  };
  this->set_query_atoms_kept_in_product(kept_query_atoms(this->item(0)));
  for (Sidechain_Reaction_Site* srs : _sidechains) {
    srs->set_query_atoms_kept_in_product(kept_query_atoms(srs->item(0)));
  }

  if (orphan_atoms.number_elements()) {
    std::unique_ptr<Sidechain_Reaction_Site> x = std::make_unique<Sidechain_Reaction_Site>();

    if (!_create_orphan_molecule(orphan_atoms, orphan_molecule, product_molecule, *x)) {
      cerr << "IWReaction::_identify_changes_from_smirks:cannot construct orphan "
              "molecule, has "
           << orphan_atoms.number_elements() << " orphan atoms\n";
      return 0;
    }

    _sidechains << x.release();
  }

  for (int i = 0; i < _sidechains.number_elements(); ++i) {
    _sidechains[i]->set_sidechain_number(i);
  }

  // IWString foo ("RHS.qry");
  // product_molecule.write_msi(foo);

  return _identify_changes_from_smirks(ramn, h + 1, orphan_molecule, product_molecule);
}

static int
add_bond_to_orphan(Molecule& orphan_molecule, const atom_number_t a1,
                   const atom_number_t a2, const Substructure_Bond* b) {
  if (orphan_molecule.are_bonded(a1, a2)) {  // this process will find most bonds twice
    return 0;
  }

  const bond_type_t bt = b->types_matched();
  if (IS_SINGLE_BOND(bt)) {
    orphan_molecule.add_bond(a1, a2, SINGLE_BOND);
  } else if (IS_DOUBLE_BOND(bt)) {
    orphan_molecule.add_bond(a1, a2, DOUBLE_BOND);
  } else if (IS_TRIPLE_BOND(bt)) {
    orphan_molecule.add_bond(a1, a2, TRIPLE_BOND);
  } else {
    cerr << "IWReaction::_create_orphan_molecule:bond type not unitary form " << bt
         << ", assuming single bond!!\n";
    orphan_molecule.add_bond(a1, a2, SINGLE_BOND);
  }

  return 1;
}

int
IWReaction::_create_orphan_molecule(
    const resizable_array<int>& orphan_atoms,  // atom map numbers
    Molecule& orphan_molecule, const Substructure_Query& product_molecule,
    Sidechain_Reaction_Site& sc) {
  const int n = orphan_atoms.number_elements();
  const int mx = orphan_atoms.max_val();

  // convenient to have two cross reference arrays

  int* mol2qry = new int[n];
  std::unique_ptr<int[]> free_mol2qry(mol2qry);
  int* amap2mol = new_int(mx + 1, -1);
  std::unique_ptr<int[]> free_amap2mol(amap2mol);

  const Substructure_Atom** query_atoms = new const Substructure_Atom*[n];
  std::unique_ptr<const Substructure_Atom*[]> free_query_atoms(query_atoms);
  // resizable_array<const Substructure_Atom *> query_atoms;

  for (int i = 0; i < orphan_atoms.number_elements(); ++i) {
    const int oi = orphan_atoms[i];

    const Substructure_Atom* qi = product_molecule.query_atom_with_atom_map_number(oi);

    const Substructure_Atom_Specifier* si;
    if (qi->ncomponents() > 0) {  // was complex smarts
      si = qi->component(0);
    } else {  // was simple
      si = qi;
    }

    assert(nullptr != qi);

    const auto& e = si->element();
    if (e.empty()) {
      cerr << "IWReaction::_create_orphan_molecule:RHS orphan atom has no element "
              "specified, impossible. Atom map "
           << oi << '\n';
      return 0;
    }

    const int x = orphan_molecule.natoms();

    query_atoms[x] = qi;  // the X'th query atom

    amap2mol[oi] = x;  // atom map OI is atom X in molecule

    orphan_molecule.add(e[0]);
    orphan_molecule.set_atom_map_number(x, oi);

    const auto& iso = si->isotope();
    if (iso.number_elements() > 0) {
      orphan_molecule.set_isotope(x, iso[0]);
    }
    const auto& fc = si->formal_charge();
    if (fc.number_elements() > 0) {
      orphan_molecule.set_formal_charge(x, fc[0]);
    }
  }

  // Now the atoms have been added do the bonds. We need to handle both bonds within the
  // orphan atoms, and bonds to other parts of the products

  for (int i = 0; i < orphan_atoms.number_elements(); ++i) {
    const Substructure_Atom* qi = query_atoms[i];

    const int nc = qi->number_children();

    for (int j = 0; j < nc;
         ++j)  // scan all atoms attached to the corresponding query atom
    {
      const Substructure_Atom* c = qi->child(j);
      const Substructure_Bond* b = c->bond_to_parent();

      const int atom_number_in_orphan = amap2mol[c->atom_map_number()];

      if (atom_number_in_orphan >= 0) {
        add_bond_to_orphan(orphan_molecule, i, atom_number_in_orphan, b);
      }
    }

    const auto& bonds = qi->bonds();

    for (int j = 0; j < bonds.number_elements(); ++j) {
      const Substructure_Bond* b = bonds[j];
      const Substructure_Atom* a = b->a();
      const int atom_number_in_orphan = amap2mol[a->atom_map_number()];
      if (atom_number_in_orphan >= 0) {
        add_bond_to_orphan(orphan_molecule, i, atom_number_in_orphan, b);
      }
    }
  }

  sc.set_single_reagent(orphan_molecule);

#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
  cerr << "Build orphan molecule " << orphan_molecule.smiles() << '\n';
#endif

  return 1;
}

/*
  There appear to be two fundamentally different type of products.

  if all product atoms are mapped to a query atom on the LHS, this reaction can be used
  for enumerations of numerous reagents.

  If there are orphan atoms on the RHS, not present on the LHS, then we must assume this
  is a fixed reagent sidechain.

  As we look at the molecules on the RHS, there will be two kinds of atoms.
  Those with a corresponding atom number on the reagent side.
    For those we just set the element, charge and isotope.
  Those which do not appear on the reagent side.
    for these, we must figure out how they are attached to those that appear on the LHS
*/

int
IWReaction::_identify_changes_from_smirks(
    const extending_resizable_array<int>& atom_map_numbers_in_reagents, const int istop,
    const Molecule& orphan_molecule, const Substructure_Query& product_molecule) {
#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
  cerr << "IWReaction::_identify_changes_from_smirks:must examine " << istop
       << " mapped atoms\n";

  product_molecule.print_connectivity_graph(cerr);
#endif

  resizable_array<int> atoms_lost;  // an array of atom map numbers.

  for (int i = 0; i < istop; i++) {
    //  cerr << "Atom map i " << i << " mapped in reagents " <<
    //  atom_map_numbers_in_reagents[i] << '\n';

    // atom map number not present on LHS, orphan
    if (atom_map_numbers_in_reagents[i] <= 0) {
      continue;
    }

    Reaction_Site* r1 = _reaction_site_with_atom_map_number(i);
    assert(nullptr != r1);

    const Substructure_Atom* q1 = r1->query_atom_with_atom_map_number(i);
    assert(nullptr != q1);

    const Substructure_Atom* q2 = product_molecule.query_atom_with_atom_map_number(i);

    if (nullptr == q2) {  // atom eliminated in products
      atoms_lost.add(i);
    } else {
      _discern_atomic_changes(*r1, *q1, *q2);
    }
  }

  if (atoms_lost.number_elements()) {
    for (int i = 0; i < atoms_lost.number_elements(); ++i) {
      const int j = atoms_lost[i];

      Reaction_Site* r = _reaction_site_with_atom_map_number(j);
      assert(nullptr != r);

      const Substructure_Atom* s = r->query_atom_with_atom_map_number(j);
      assert(nullptr != s);

      const int x = s->initial_atom_number();

      if (smirks_lost_atom_means_remove_fragment) {
        r->add_fragment_to_be_removed(x);
      } else {
        r->add_atom_to_be_removed(x);
      }
    }
  }

  resizable_array<atomic_number_t> atomic_numbers_lost;

  if (remove_elements_in_lhs_but_missing_in_rhs) {
    IdentifyMissingElements(product_molecule, atomic_numbers_lost);
  }

  if (atomic_numbers_lost.size() > 0) {
    for (int z : atomic_numbers_lost) {
      SetRemoveAtomicNumber(z);
    }
  }

#ifdef DEBUG_CONSTRUCT_FROM_SMIRKS
  for (int i = 1; i < istop; ++i) {
    cerr << i << " atom_map_numbers_in_reagents " << atom_map_numbers_in_reagents[i]
         << '\n';
  }
#endif

  // Any bond changes. this must be done on a per sidechain basis because there may be
  // bonding changes that occur just within a given sidechain e.g.
  // ([CH3:1].[NH2D1:2]).[OH:3]-[C:4]=[O:5]>>[CH2:1]-[NH:2]-[C:4]=[O:5]

  for (int i = 0; i < istop; i++) {
    //  cerr << i << " atom_map_numbers_in_reagents " << atom_map_numbers_in_reagents[i]
    //  << '\n';

    Reaction_Site* i_site = _reaction_site_with_atom_map_number(i);  // may be NULL

    for (int j = i + 1; j < istop; j++) {
      //    cerr << i << ',' << j << " atom_map_numbers_in_reagents " <<
      //    atom_map_numbers_in_reagents[i] << " j " << ' ' <<
      //    atom_map_numbers_in_reagents[j] << '\n';
      if (atom_map_numbers_in_reagents[i] <= 0 &&
          atom_map_numbers_in_reagents[j] <= 0) {  // numbers not used
        continue;
      }

      Reaction_Site* j_site = _reaction_site_with_atom_map_number(j);  // may be NULL

      if (nullptr == i_site && nullptr == j_site) {  // should not happen
        continue;
      }

      const Substructure_Bond* bonded_in_product =
          product_molecule.bond_between_atom_map_numbers(i, j);
      //    cerr << "Between mapped atoms " << i << " and " << j << " bnd " <<
      //    bonded_in_product << " Product\n";

      const Substructure_Bond* bonded_in_reagent;
      if (i_site == j_site) {  // two mapped atoms in same reagent
        bonded_in_reagent = i_site->bond_between_atom_map_numbers(i, j);
      } else {  // not in same reagent, therefore not bonded
        bonded_in_reagent = nullptr;
      }

      //    cerr << "bonded? " << bonded_in_reagent << ' ' << bonded_in_product << '\n';

      if (nullptr == bonded_in_reagent &&
          nullptr == bonded_in_product) {  // no bond btw I and J either side
        continue;
      }

      bond_type_t btr = nullptr == bonded_in_reagent
                            ? INVALID_BOND_TYPE
                            : BOND_TYPE_ONLY(bonded_in_reagent->types_matched());
      bond_type_t btp = nullptr == bonded_in_product
                            ? INVALID_BOND_TYPE
                            : BOND_TYPE_ONLY(bonded_in_product->types_matched());

      if (btr == btp) {  // same bond type, no need to change anything
        continue;
      }

      // A SMARTS aromaticity/ring predicate is not a concrete Kekule bond
      // order. BOND_TYPE_ONLY strips its flags, possibly leaving zero.
      // Unchanged aromatic bonds are handled above; never emit a zero-order
      // bond for an actual addition/change in the product.
      if (btp == UNKNOWN_BOND_TYPE) {
        cerr << "IWReaction::construct_from_smirks:product bond between atom maps "
             << i << " and " << j << " has no concrete single/double/triple order. "
             << "Specify a Kekule product structure for aromatic bond changes\n";
        return 0;
      }

      //    the bonding changes. Is it a removal, an addition or a change? What components
      //    are involved?

      //    cerr << "Between atoms " << i << " and " << j << " reagent? " <<
      //    bonded_in_reagent << " (" << btr << ") products " << bonded_in_product << " ("
      //    << btp << ")\n"; cerr << "Sites " << i_site << " and " << j_site << '\n';

      if (i_site == j_site)  // new/changed or removed bond in the same component
      {
        const Substructure_Atom* ai = i_site->query_atom_with_atom_map_number(i);
        const Substructure_Atom* aj = j_site->query_atom_with_atom_map_number(j);
        //      cerr << "Atom numbers " << ai->initial_atom_number() << " and " <<
        //      aj->initial_atom_number() << " xBTP " << btp << '\n';
        if (INVALID_BOND_TYPE == btp) {  // bond is removed
          i_site->add_bond_to_be_broken(ai->initial_atom_number(),
                                        aj->initial_atom_number());
        } else {  // new or changed
          i_site->add_bond_to_be_made(ai->initial_atom_number(),
                                      aj->initial_atom_number(), btp);
        }

        continue;
      }

      if (nullptr != i_site &&
          nullptr != j_site)  // new inter partile bond btw existing reagents
      {
        //      cerr << "Adding inter particle bond btw " << i << " and " << j << '\n';
        if (!_from_smirks_add_inter_particle_bond(i, i_site, j, j_site, btp)) {
          return 0;
        }
        continue;
      }

      //    One of these atom map numbers is not present on the LHS

      //    cerr << "Bond involves different sites. I " << i_site << " J " << j_site << "
      //    type " << btp << '\n';
      assert(INVALID_BOND_TYPE != btp);

      if (nullptr == i_site) {
        const Substructure_Atom* q2 = j_site->query_atom_with_atom_map_number(j);
        const atom_number_t x2 = q2->initial_atom_number();

        const atom_number_t x1 = orphan_molecule.atom_with_atom_map_number(i);
        const int r = _sidechain_with_mapped_atom(j);

        _sidechains.last_item()->add_inter_particle_bond(r, x2, x1, btp);
      } else if (nullptr == j_site) {
        const Substructure_Atom* q1 = i_site->query_atom_with_atom_map_number(i);
        const atom_number_t x1 = q1->initial_atom_number();

        const atom_number_t x2 = orphan_molecule.atom_with_atom_map_number(j);
        const int r = _sidechain_with_mapped_atom(i);
        _sidechains.last_item()->add_inter_particle_bond(r, x1, x2, btp);
      } else {  // HUH!
        return 0;
      }
    }
  }

  // deal with chirality sometime - hard...

  return 1;
}

// Traverse a query structure, and for every unmapped atom, identify the first 
// elemental specification and add the atomic number to `result`.
// This function is used for both the LHS and RHS of the smirks.
// That leaves open the possibility for error. We might have multiple elements
// on the LHS, but only one on the RHS  [U,Np]-[C:1]>>[Np]-[*:1].
// The LHS would not see U as the element and we would conclude that the
// atom was being removed. Wrong. Address this by using an atom map
// number    [U,Np:2]-[C:1]>>[Np:2]-[*:1]
static void
IdentifyElementsInQuery(const Substructure_Atom& qry, resizable_array<atomic_number_t>& result) {
  if (qry.atom_map_number() > 0) {
  } else if (const Element*e = qry.first_specified_element()) {
    result.add_if_not_already_present(e->atomic_number());
  }

  for (int i = 0; i < qry.number_children(); ++i) {
    IdentifyElementsInQuery(*qry.child(i), result);
  }
}

// Gather every element specified ANYWHERE in `qry` - mapped or unmapped.
// Used to ask "does this element appear at all in the product", which is a
// different, looser question than IdentifyElementsInQuery's "what element
// does this UNMAPPED atom have" - we need to know about mapped RHS atoms
// too, since an unmapped LHS atom might have the same element as a mapped,
// retained RHS atom even though it is not itself the counterpart of that
// atom (e.g. [U]-[CH3:1]>>[*:1] with a second, genuinely unmapped carbon
// substituent elsewhere in the same reactant - that carbon's element, C,
// must not be reported as "missing from the product" just because this
// particular carbon atom has no direct product counterpart).
static void
IdentifyAllElementsInQuery(const Substructure_Atom& qry,
                            resizable_array<atomic_number_t>& result) {
  if (const Element* e = qry.first_specified_element()) {
    result.add_if_not_already_present(e->atomic_number());
  }

  for (int i = 0; i < qry.number_children(); ++i) {
    IdentifyAllElementsInQuery(*qry.child(i), result);
  }
}

// Walk one reactant's query tree. For every UNMAPPED atom whose element is
// not present anywhere in `product_elements`, mark it for removal in `srs`
// - this is the fix for the "[U]-[*:1].[U]-[*:2]>>[*:1]-[*:2]" dummy-atom-
// connector idiom: each [U] is unmapped and its element (92) does not
// appear anywhere in the product, so it is correctly identified as a
// leaving-group atom and removed, while an ordinary unmapped RETAINED atom
// (e.g. a methyl substituent next to a reacting centre) has an element
// (carbon) that DOES appear elsewhere in the product (via other mapped
// carbon atoms), so it is correctly left alone - confirmed against both
// cases directly before writing this.
//
// Deliberately scoped to one reactant at a time (not a single whole-
// reaction LHS/RHS element comparison, which is what the older, cruder
// remove_elements_in_lhs_but_missing_in_rhs flag does): this avoids that
// flag's documented failure mode (IdentifyElementsInQuery's own comment,
// above) where an atom's fate depends on elements present in a SEPARATE
// reactant's query, and does not require crawling cross-reactant map-number
// bookkeeping to get a correct per-atom answer.
static void
IdentifyUnmappedLeavingAtoms(const Substructure_Atom& qry,
                             const resizable_array<atomic_number_t>& product_elements,
                             Reaction_Site& srs) {
  if (qry.atom_map_number() <= 0) {
    const Element* e = qry.first_specified_element();
    if (e != nullptr && !product_elements.contains(e->atomic_number())) {
      // Deliberately always single-atom removal here, never fragment
      // removal (ignoring smirks_lost_atom_means_remove_fragment, which only
      // applies to the EXPLICITLY MAPPED leaving-atom case below, where a
      // whole leaving-group fragment may genuinely be intended). An
      // unmapped connector atom is, by construction, about to be replaced
      // by an inter-particle bond to a different reactant's fragment -
      // Reaction_Site::add_fragment_to_be_removed resolves against the
      // fully-ASSEMBLED PRODUCT molecule (confirmed directly:
      // IWReaction::_do_directed_atom_removals calls
      // result.remove_fragment_containing_atom() on `result`, the product,
      // not on the original separate reagent molecules), so by the time
      // fragment removal runs the join bond has already merged this atom's
      // original fragment with whatever it was joined to - "remove the
      // fragment containing this atom" would then delete the entire
      // product. Confirmed by direct reproduction: with
      // smirks_lost_atom_means_remove_fragment left at its default (1),
      // '[U]-[*:1].[U]-[*:2]>>[*:1]-[*:2]' on '[U]CCN' + '[U]c1ccccc1'
      // produced an empty molecule, logging "fragment ... being deleted
      // multiple times"; switching to plain atom removal for this specific
      // code path (while leaving the flag, and the mapped-atom-loss
      // behaviour above, untouched) produces the correct
      // 'C(CN)C1=CC=CC=C1'.
      srs.add_atom_to_be_removed(qry.initial_atom_number());
    }
  }

  for (int i = 0; i < qry.number_children(); ++i) {
    IdentifyUnmappedLeavingAtoms(*qry.child(i), product_elements, srs);
  }
}

// Build a short, deterministic placeholder Element symbol for a query atom
// that has no first_specified_element() (e.g. plain [R], [*], [A]). This is
// a hashing label ONLY, for feeding the RXN_File heuristic atom mapper
// below - never written to any real molecule/output. Two atoms with
// identical specifier state collide to the same synthetic element, which is
// always safe: it can only make the mapper's hash buckets less unique (so
// it resolves fewer atoms), never cause two genuinely different atoms to be
// treated as a wrong-but-unique match from this cause. Uses the few
// "representative value" accessors Substructure_Atom already exposes for
// exactly this kind of query-walking purpose (aromaticity(),
// first_specified_formal_charge(), first_specified_isotope()) rather than
// adding new accessors for every specifier field just for this heuristic.
static const Element*
SyntheticElementForUnspecifiedAtom(const Substructure_Atom& qry) {
  IWString symbol;
  symbol << "Zq" << qry.aromaticity() << '_' << qry.first_specified_formal_charge()
         << '_' << qry.first_specified_isotope();

  // The synthetic symbol is longer than the 2-character limit normal
  // elements have, so arbitrary-length symbols must be enabled too -
  // auto_create_new_elements() alone is not sufficient (confirmed directly:
  // without this, create_element_with_symbol silently returns nullptr for
  // any symbol over 2 characters, which previously crashed downstream when
  // passed straight into ISIS_RXN_FILE_Molecule::add()).
  set_auto_create_new_elements(1);
  set_atomic_symbols_can_have_arbitrary_length(1);
  const Element* e = create_element_with_symbol(symbol);
  if (e != nullptr) {
    return e;
  }

  // Should not happen given the above, but never hand a null Element* to a
  // caller that is about to dereference it - fall back to a fixed, always-
  // creatable 2-character placeholder symbol instead. Look it up first in
  // case an earlier call already created it (create_element_with_symbol
  // would otherwise report "already present" and return nullptr again).
  isotope_t unused_isotope;
  e = get_element_from_symbol("Zq", unused_isotope);
  if (e != nullptr) {
    return e;
  }
  return create_element_with_symbol("Zq");
}

// Resolve the concrete bond type to use for `b` in a synthetic molecule
// built for the heuristic atom mapper below. If exactly one bond type is
// specified, use it; if the SMARTS bond is ambiguous (e.g. "-,="), default
// to a single bond - a deliberate, deterministic choice. This can rarely
// cause the mapper's bond-order-sensitive hash tiers to produce a
// wrong-but-unique match (accepted, documented risk), but never behaves
// worse than the mapper simply failing to resolve the atom, which is always
// safe.
static bond_type_t
ResolveSyntheticBondType(const Substructure_Bond& b) {
  switch (b.types_matched()) {
    case SINGLE_BOND:
      return SINGLE_BOND;
    case DOUBLE_BOND:
      return DOUBLE_BOND;
    case TRIPLE_BOND:
      return TRIPLE_BOND;
    case AROMATIC_BOND:
      // These are synthetic molecules for hashing, not Kekule structures.
      // Adding bonds and allocating MDL data invalidate perceived aromaticity.
      // A bare AROMATIC_BOND would then become zero. Give it a concrete
      // single-bond order and retain the query's aromaticity permanently.
      return SINGLE_BOND | PERMANENT_AROMATIC_BOND;
    default:
      return SINGLE_BOND;
  }
}

// Pre-order traversal of one query tree, appending atoms to `synthetic`
// (an ISIS_RXN_FILE_Molecule being built for the heuristic atom mapper),
// recording each original Substructure_Atom* and its synthetic atom index.
// Atoms already queued for removal in `removed` (Reaction_Site's
// add_atom_to_be_removed list - which only queues a number, it does not
// prune the query tree) are skipped entirely: they are leaving/connector
// atoms and must not be offered to the mapper as something it could pair
// with an unrelated atom.
static void
AddAtomsPreOrder(const Substructure_Atom& qry, const resizable_array<int>& removed,
                 ISIS_RXN_FILE_Molecule& synthetic,
                 std::vector<Substructure_Atom*>& atoms_in_order,
                 std::unordered_map<const Substructure_Atom*, int>& index) {
  if (!removed.contains(qry.initial_atom_number())) {
    const Element* e = qry.first_specified_element();
    if (e == nullptr) {
      e = SyntheticElementForUnspecifiedAtom(qry);
    }

    const int ndx = synthetic.natoms();
    synthetic.add(e);
    if (qry.atom_map_number() > 0) {
      synthetic.set_atom_map(ndx, qry.atom_map_number());
    }

    atoms_in_order.push_back(const_cast<Substructure_Atom*>(&qry));
    index[&qry] = ndx;
  }

  for (int i = 0; i < qry.number_children(); ++i) {
    AddAtomsPreOrder(*qry.child(i), removed, synthetic, atoms_in_order, index);
  }
}

// Second pass: add bonds. Every Substructure_Bond lives in exactly one
// atom's own bonds() array (a parent bond is owned by the child, a ring-
// closure bond by the closing atom only - substructure.h's own comment on
// _bonds confirms "only the second atom knows about a ring closure"), so
// one pass over every atom's own bonds() visits each edge exactly once.
static void
AddBonds(const std::vector<Substructure_Atom*>& atoms_in_order,
         const std::unordered_map<const Substructure_Atom*, int>& index,
         ISIS_RXN_FILE_Molecule& synthetic) {
  for (const Substructure_Atom* a : atoms_in_order) {
    const auto a_it = index.find(a);
    if (a_it == index.end()) {
      continue;
    }
    const int a_ndx = a_it->second;

    for (int i = 0; i < a->bonds().number_elements(); ++i) {
      const Substructure_Bond* b = a->bonds()[i];
      const Substructure_Atom* other = b->a();

      const auto o_it = index.find(other);
      if (o_it == index.end()) {
        continue;  // other endpoint removed (leaving atom) or not yet seen
      }
      const int o_ndx = o_it->second;

      if (synthetic.are_bonded(a_ndx, o_ndx)) {
        continue;
      }

      const bond_type_t bt = ResolveSyntheticBondType(*b);
      synthetic.add_bond(a_ndx, o_ndx, bt, bt, 0);
    }
  }
}

// Before the ambiguity-refusal check in construct_from_smirks gives up on
// an unmapped atom, try LillyMol's existing RXN_File heuristic atom mapper
// (today used for .rxn files and reaction-smiles) to see if it can
// uniquely resolve some of these currently-unmapped atoms on its own. Any
// atom successfully resolved here is given a real atom map number via
// Substructure_Atom::set_atom_map_number, so it is no longer "unmapped" by
// the time the refusal check runs.
static void
ResolveUnmappedAtomsViaHeuristicMapper(IWReaction& rxn, Substructure_Query& product_molecule) {
  std::vector<Substructure_Atom*> reactant_atoms_in_order;
  std::unordered_map<const Substructure_Atom*, int> reactant_index;
  ISIS_RXN_FILE_Molecule synthetic_reactant;

  Reaction_Site& me = rxn;
  // A scaffold/sidechain/product component can have more than one root
  // atom (a dot-disconnected group within one component's SMARTS) - every
  // root must be walked, not just root_atom(0).
  for (int i = 0; i < rxn.item(0)->root_atoms(); ++i) {
    AddAtomsPreOrder(*(rxn.item(0)->root_atom(i)), me.atoms_to_be_removed(),
                     synthetic_reactant, reactant_atoms_in_order, reactant_index);
  }
  for (const Sidechain_Reaction_Site* srs : rxn.sidechains()) {
    if (srs->empty()) {
      continue;  // orphan sidechain, no query tree - see IdentifyMissingElements above
    }
    for (int i = 0; i < srs->item(0)->root_atoms(); ++i) {
      AddAtomsPreOrder(*(srs->item(0)->root_atom(i)), srs->atoms_to_be_removed(),
                       synthetic_reactant, reactant_atoms_in_order, reactant_index);
    }
  }
  AddBonds(reactant_atoms_in_order, reactant_index, synthetic_reactant);

  std::vector<Substructure_Atom*> product_atoms_in_order;
  std::unordered_map<const Substructure_Atom*, int> product_index;
  ISIS_RXN_FILE_Molecule synthetic_product;

  const resizable_array<int> no_removals;  // products are never marked for removal
  for (int i = 0; i < product_molecule.item(0)->root_atoms(); ++i) {
    AddAtomsPreOrder(*(product_molecule.item(0)->root_atom(i)), no_removals,
                     synthetic_product, product_atoms_in_order, product_index);
  }
  AddBonds(product_atoms_in_order, product_index, synthetic_product);

  RXN_File rxn_file;
  if (!rxn_file.AdoptReagentAndProduct(std::move(synthetic_reactant),
                                       std::move(synthetic_product))) {
    return;
  }

  // The mapper's hash tiers are purely local (element, then
  // element+aromaticity, then connections+bonds, then expanding
  // neighbour-shells) and accept any hash bucket that happens to contain
  // exactly one unmapped atom on each side - there is no check anywhere
  // that the overall number of unmapped atoms of a given element is even
  // the same on both sides. When it is NOT (e.g.
  // "CC[Br:1]>>C[Cl:1]" - two unmapped carbons in the reactant, one in the
  // product), a hash tier can still report a confident, unique-looking
  // match that is chemically the WRONG atom (confirmed directly: this
  // exact smirks previously produced a bogus 3-membered ring "Cl1CC1"
  // instead of ethyl chloride). This is a materially different, worse
  // failure mode than "fails to resolve" - it is a silent wrong answer
  // with no error - so the mapper's results are only trusted, per element,
  // when the pre-call unmapped-atom count for that element is equal on
  // both the reactant and product side. Computed here, before
  // prepare_for_reaction_construction mutates anything, from each atom's
  // ORIGINAL (pre-call) Substructure_Atom::atom_map_number() and the
  // element actually given to its synthetic counterpart.
  //
  // This guard is necessarily PARTIAL, not a general fix - see the longer
  // discussion above RXN_File::_establish_atom_mapping in rxnfile.cc for
  // why a rearrangement with EQUAL per-element unmapped counts on both
  // sides can still be mismapped, and why we are not attempting to close
  // that gap further.
  std::unordered_map<atomic_number_t, int> reactant_unmapped_count;
  for (size_t i = 0; i < reactant_atoms_in_order.size(); ++i) {
    if (reactant_atoms_in_order[i]->atom_map_number() > 0) {
      continue;
    }
    const atomic_number_t z = rxn_file.reagent(0).atomi(static_cast<int>(i))->atomic_number();
    ++reactant_unmapped_count[z];
  }
  std::unordered_map<atomic_number_t, int> product_unmapped_count;
  for (size_t i = 0; i < product_atoms_in_order.size(); ++i) {
    if (product_atoms_in_order[i]->atom_map_number() > 0) {
      continue;
    }
    const atomic_number_t z = rxn_file.product(0).atomi(static_cast<int>(i))->atomic_number();
    ++product_unmapped_count[z];
  }

  resizable_array<atomic_number_t> untrusted_elements;
  for (const auto& [z, count] : reactant_unmapped_count) {
    const auto it = product_unmapped_count.find(z);
    const int product_count = (it == product_unmapped_count.end()) ? 0 : it->second;
    if (count != product_count) {
      untrusted_elements.add_if_not_already_present(z);
    }
  }
  for (const auto& [z, count] : product_unmapped_count) {
    const auto it = reactant_unmapped_count.find(z);
    const int reactant_count = (it == reactant_unmapped_count.end()) ? 0 : it->second;
    if (count != reactant_count) {
      untrusted_elements.add_if_not_already_present(z);
    }
  }

  if (!rxn_file.prepare_for_reaction_construction()) {
    return;
  }

  for (size_t i = 0; i < reactant_atoms_in_order.size(); ++i) {
    Substructure_Atom* qa = reactant_atoms_in_order[i];
    if (qa->atom_map_number() > 0) {
      continue;  // already mapped before this call, not newly resolved
    }
    const atomic_number_t z = rxn_file.reagent(0).atomi(static_cast<int>(i))->atomic_number();
    if (untrusted_elements.contains(z)) {
      continue;
    }
    const int m = rxn_file.reagent(0).atom_map(static_cast<int>(i));
    if (m > 0) {
      qa->set_atom_map_number(m);
    }
  }
  for (size_t i = 0; i < product_atoms_in_order.size(); ++i) {
    Substructure_Atom* qa = product_atoms_in_order[i];
    if (qa->atom_map_number() > 0) {
      continue;
    }
    const atomic_number_t z = rxn_file.product(0).atomi(static_cast<int>(i))->atomic_number();
    if (untrusted_elements.contains(z)) {
      continue;
    }
    const int m = rxn_file.product(0).atom_map(static_cast<int>(i));
    if (m > 0) {
      qa->set_atom_map_number(m);
    }
  }
}

// We have atomic numbers in the LHS that are not in the RHS. Add them to `atoms_lost`.
void
IWReaction::IdentifyMissingElements(const Substructure_Query& product_molecule,
                resizable_array<atomic_number_t>& atomic_numbers_lost) {
  resizable_array<atomic_number_t> lhs;
  // A scaffold/sidechain can have more than one root atom (a dot-
  // disconnected group within one component's SMARTS) - every root must be
  // walked, not just root_atom(0).
  for (int i = 0; i < this->item(0)->root_atoms(); ++i) {
    IdentifyElementsInQuery(*(this->item(0)->root_atom(i)), lhs);
  }
  for (const Sidechain_Reaction_Site* srs : _sidechains) {
    // The orphan sidechain built in _identify_changes_from_smirks for RHS-only
    // atoms (see construct_from_smirks, orphan_atoms handling) is populated via
    // set_single_reagent() on an already-built Molecule, not create_from_smarts(),
    // so it has no Substructure_Query content at all - item(0) would dereference
    // a null query. Such a sidechain contributes nothing to "elements on the LHS".
    if (srs->empty()) {
      continue;
    }
    for (int i = 0; i < srs->item(0)->root_atoms(); ++i) {
      IdentifyElementsInQuery(*(srs->item(0)->root_atom(i)), lhs);
    }
  }
  resizable_array<atomic_number_t> rhs;
  for (int i = 0; i < product_molecule.item(0)->root_atoms(); ++i) {
    IdentifyElementsInQuery(*(product_molecule.item(0)->root_atom(i)), rhs);
  }

  cerr << "LHS elements";
  for (atomic_number_t z : lhs) {
    cerr << ' ' << z;
  }
  cerr << '\n';

  cerr << "RHS elements";
  for (atomic_number_t z : rhs) {
    cerr << ' ' << z;
  }
  cerr << '\n';

  for (atomic_number_t z : lhs) {
    if (rhs.contains(z)) {
      continue;
    }
    atomic_numbers_lost << z;
  }
}

// If the query specifies atomic number `z`, add a matched atom remove
// directive to `srs`.
// THe logic here should mirror what was used in identifying the atomic numbers.
void
SetRemoveAtomicNumberInner(Reaction_Site& srs,
                      const Substructure_Atom& a,
                      atomic_number_t z) {
  if (a.atom_map_number() > 0) {
  } else {
    const Element* e = a.first_specified_element();
    if (e != nullptr && e->atomic_number() == z) {
      srs.add_atom_to_be_removed(a.initial_atom_number());
    }
  }

  for (int i = 0; i < a.number_children(); ++i) {
    SetRemoveAtomicNumberInner(srs, *a.child(i), z);
  }
}

// For every query atom that specifies atomic number `z` mark that
// atom as being removed.
int
IWReaction::SetRemoveAtomicNumber(atomic_number_t z) {
  Reaction_Site& me = *this;
  for (int i = 0; i < this->item(0)->root_atoms(); ++i) {
    SetRemoveAtomicNumberInner(me, *(this->item(0)->root_atom(i)), z);
  }
  for (Sidechain_Reaction_Site* srs : _sidechains) {
    // Same orphan-sidechain case as IdentifyMissingElements above: it has no
    // Substructure_Query content, so there is nothing to mark for removal.
    if (srs->empty()) {
      continue;
    }
    for (int i = 0; i < srs->item(0)->root_atoms(); ++i) {
      SetRemoveAtomicNumberInner(*srs, *(srs->item(0)->root_atom(i)), z);
    }
  }

  return 1;
}

/*
  This is complicated, because we do not know which reaction component
  contains the two atoms.
  It might be from the scaffold to one of the sidechains, or it might
  involve two sidechains
*/

int
IWReaction::_from_smirks_add_inter_particle_bond(int amap1, Reaction_Site* a1site,
                                                 int amap2, Reaction_Site* a2site,
                                                 bond_type_t bt) {
  assert(nullptr != a1site);
  assert(nullptr != a2site);

  const Substructure_Atom* a1 = a1site->query_atom_with_atom_map_number(amap1);
  const Substructure_Atom* a2 = a2site->query_atom_with_atom_map_number(amap2);
  assert(nullptr != a1);
  assert(nullptr != a2);

  // If either one of the sites is the scaffold, handle specially

  if (a1site == this) {
    const int r2 = _sidechain_with_mapped_atom(amap2);
    _sidechains[r2]->add_inter_particle_bond(-1, a1->initial_atom_number(),
                                             a2->initial_atom_number(), bt);
  } else if (a2site == this) {
    const int r1 = _sidechain_with_mapped_atom(amap1);
    _sidechains[r1]->add_inter_particle_bond(-1, a2->initial_atom_number(),
                                             a1->initial_atom_number(), bt);
  } else  // different sidechains
  {
    const int r1 = _sidechain_with_mapped_atom(amap1);
    const int r2 = _sidechain_with_mapped_atom(amap2);
    _sidechains[r1]->add_inter_particle_bond(r2, a2->initial_atom_number(),
                                             a1->initial_atom_number(), bt);
  }

  return 1;
}

/*
  Atom A1 is in the scaffold. We need to find which sidechain has a2
*/

int
IWReaction::_from_smirks_add_inter_particle_bond_involves_scaffold(int a1, int a2,
                                                                   bond_type_t bt) {
  int r2 = -1;

  for (auto i = 0; i < _sidechains.number_elements(); ++i) {
    Substructure_Atom* x = _sidechains[i]->query_atom_with_atom_map_number(a2);
    if (nullptr == x) {
      continue;
    }

    r2 = i;
    break;
  }

  cerr << "Atom " << a1 << " in scaffold, atom " << a2 << " in sidechain " << r2 << '\n';

  if (r2 < 0) {
    cerr << "IWReaction::_from_smirks_add_inter_particle_bond_involves_scaffold:no "
            "sidechain for "
         << a2 << '\n';
    return 0;
  }

  _sidechains[r2]->add_inter_particle_bond(0, a1, a2, bt);

  return 1;
}

/*
  Due to how the Substructure_Atom object is built, the attributes will be in the
  first Substructure_Atom_Specifier component. Fetch that if it is present
*/

int
IWReaction::_discern_atomic_changes(Reaction_Site& r, const Substructure_Atom& q1,
                                    const Substructure_Atom& q2) {
  const int nc1 = q1.ncomponents();
  const int nc2 = q2.ncomponents();

  const auto a = q1.initial_atom_number();

  if (nc1 > 0 && nc2 > 0) {
    return _discern_atomic_changes_specifier(r, a, *q1.component(0), *q2.component(0));
  }
  if (nc1 > 0) {
    return _discern_atomic_changes_specifier(r, a, *q1.component(0), q2);
  }
  if (nc2 > 0) {
    return _discern_atomic_changes_specifier(r, a, q1, *q2.component(0));
  }

  return _discern_atomic_changes_specifier(r, a, q1, q2);
}

int
IWReaction::_discern_atomic_changes_specifier(Reaction_Site& r, const atom_number_t a,
                                              const Substructure_Atom_Specifier& q1,
                                              const Substructure_Atom_Specifier& q2) {
  const auto& e2 = q2.element();
  if (e2.number_elements() > 1) {
    cerr << "IWReaction::_discern_atomic_changes:RHS has multiple elements\n";
    for (int i = 0; i < e2.number_elements(); ++i) {
      cerr << ' ' << e2[i];
    }
    cerr << '\n';
    return 0;
  }

  if (e2.number_elements() > 0) {
    Reaction_Change_Element* rce = new Reaction_Change_Element;
    rce->set_atom(a);
    rce->set_element(e2[0]);
    r.add_element_to_be_changed(rce);
  }

  const auto& fc1 = q1.Substructure_Atom_Specifier::formal_charge();
  const auto& fc2 = q2.Substructure_Atom_Specifier::formal_charge();

  int need_to_set_formal_charge = 99;

  if (fc1.empty() && fc2.empty()) {  // not specified either side
    ;
  } else if (fc1.number_elements() > 0 && fc2.empty()) {  // set on LHS, but not on right
    need_to_set_formal_charge = 0;
  } else if (fc2.number_elements() > 0) {  // set on RHS, must set
    need_to_set_formal_charge = fc2[0];
  }

  if (99 != need_to_set_formal_charge) {
    r.add_formal_charge_to_assign(a, need_to_set_formal_charge);
  }

  const auto& iso1 = q1.isotope();
  const auto& iso2 = q2.isotope();

  if (iso2.number_elements() > 1) {
    cerr << "IWReaction::_discern_atomic_changes:RHS has multiple isotopes\n";
    return 0;
  }

  int need_to_set_isotope = 2776704;

  if (iso1.empty() && iso2.empty()) {
    ;
  } else if (iso1.number_elements() > 0 && iso2.empty()) {
    need_to_set_isotope = 0;
  } else if (iso2.number_elements()) {
    need_to_set_isotope = iso2[0];
  }

  if (2776704 != need_to_set_isotope) {
    r.add_isotope_to_be_placed(a, need_to_set_isotope);
  }

  // cerr << "need_to_set_isotope " << need_to_set_isotope << '\n';

  const aromaticity_type_t arom1 = q1.Substructure_Atom_Specifier::aromaticity();
  const aromaticity_type_t arom2 = q2.Substructure_Atom_Specifier::aromaticity();

  if (arom1 != arom2)  // finish this sometime...
  {
  }

  return 1;
}

const Element*
Substructure_Atom::first_specified_element() const {
  if (_element.number_elements()) {
    return _element[0];
  }

  for (int i = 0; i < _components.number_elements(); i++) {
    const Substructure_Atom_Specifier* c = _components[i];

    if (c->element().number_elements()) {
      return c->element()[0];
    }
  }

  return nullptr;
}

int
Substructure_Atom::first_specified_formal_charge() const {
  if (_formal_charge.number_elements()) {
    return _formal_charge[0];
  }

  for (int i = 0; i < _components.number_elements(); i++) {
    const Substructure_Atom_Specifier* c = _components[i];

    const Min_Max_Specifier<int>& fc = c->formal_charge();

    if (fc.number_elements()) {
      return fc[0];
    }
  }

  return 0;
}

int
Substructure_Atom::first_specified_isotope() const {
  if (_isotope.number_elements()) {
    return _isotope[0];
  }

  for (int i = 0; i < _components.number_elements(); i++) {
    const Substructure_Atom_Specifier* c = _components[i];

    const iwmatcher::Matcher<uint32_t>& iso = c->isotope();

    if (iso.number_elements()) {
      return iso[0];
    }
  }

  return 0;
}

#ifdef TESTING_STUFF

static int verbose = 0;

static void
usage(int rc) {
  exit(rc);
}

template <typename T>
int
test_reaction_from_smirks_record(const const_IWSubstring& buffer, T& output) {
  IWReaction rxn;

  if (!rxn.construct_from_smirks(buffer)) {
    cerr << "Invalid smirks\n";
    return 0;
  }

  return 1;
}

template <typename T>
int
test_reaction_from_smirks(iwstring_data_source& input, T& output) {
  const_IWSubstring buffer;

  while (input.next_record(buffer)) {
    if (!test_reaction_from_smirks_record(buffer, output)) {
      cerr << "Fatal error processing '" << buffer << "'\n";
      return 0;
    }
  }

  return 1;
}

template <typename T>
int
test_reaction_from_smirks(const char* fname, T& output) {
  iwstring_data_source input(fname);

  if (!input.good()) {
    cerr << "Cannot open '" << fname << "'\n";
    return 0;
  }

  return test_reaction_from_smirks(input, output);
}

static int
test_reaction_from_smirks(const int argc, char** argv) {
  Command_Line cl(argc, argv, "vA:E:i:g:l");

  if (cl.unrecognised_options_encountered()) {
    cerr << "Unrecognised options encountered\n";
    usage(1);
  }

  verbose = cl.option_count('v');

  if (cl.option_present('A')) {
    if (!process_standard_aromaticity_options(cl, verbose, 'A')) {
      cerr << "Cannot initialise aromaticity specifications\n";
      usage(5);
    }
  } else {
    set_global_aromaticity_type(Daylight);
  }

  if (cl.option_present('E')) {
    if (!process_elements(cl, verbose, 'E')) {
      cerr << "Cannot initialise elements\n";
      return 6;
    }
  }

  if (cl.empty()) {
    cerr << "Insufficient arguments\n";
    usage(1);
  }

  return 0;
}

int
main(int argc, char** argv) {
  int rc = test_reaction_from_smirks(argc, argv);

  return rc;
}
#endif
