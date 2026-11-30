#include <cmath>
#include <iostream>
#include <optional>

#include "molecule.h"

namespace {

bool
ValidAttachment(const Molecule& m, atom_number_t centre, int attachment) {
  return attachment == kChiralConnectionIsImplicitHydrogen ||
         attachment == kChiralConnectionIsLonePair ||
         (m.ok_atom_number(attachment) && attachment != centre &&
          m.are_bonded(centre, attachment));
}

void
SetAttachment(int atom, lillymol_storage::ChiralAttachment& proto) {
  if (atom == kChiralConnectionIsImplicitHydrogen) {
    proto.set_special(lillymol_storage::ChiralAttachment::IMPLICIT_HYDROGEN);
  } else if (atom == kChiralConnectionIsLonePair) {
    proto.set_special(lillymol_storage::ChiralAttachment::LONE_PAIR);
  } else {
    proto.set_atom(atom);
  }
}

}  // namespace

bool
Molecule::ToProto(lillymol_storage::Molecule& proto, bool include_coordinates) {
  // Validate before clearing output so an unsupported molecule cannot leave a
  // plausible-looking partial record. Unknown H counts need not be computed.
  for (int i = 0; i < natoms(); ++i) {
    const Atom& a = *_things[i];
    if (!a.element()->is_in_periodic_table() || a.atomic_number() == 0 ||
        a.is_radical() || a.permanent_aromatic() || a.atom_map() != 0) {
      std::cerr << "Molecule::ToProto: unsupported state at atom " << i << '\n';
      return false;
    }
  }
  if (include_coordinates) {
    for (int i = 0; i < natoms(); ++i) {
      const Atom& a = *_things[i];
      if (!std::isfinite(a.x()) || !std::isfinite(a.y()) || !std::isfinite(a.z())) {
        std::cerr << "Molecule::ToProto: non-finite coordinates at atom " << i << '\n';
        return false;
      }
    }
  }
  for (const Bond* b : bond_list()) {
    if (b->is_directional() || b->part_of_cis_trans_grouping() || b->is_wedge_any() ||
        b->is_cis_trans_either_double_bond() || b->is_permanent_aromatic() ||
        (BOND_TYPE_ONLY(b->btype()) != SINGLE_BOND &&
         BOND_TYPE_ONLY(b->btype()) != DOUBLE_BOND &&
         BOND_TYPE_ONLY(b->btype()) != TRIPLE_BOND)) {
      std::cerr << "Molecule::ToProto: unsupported bond state\n";
      return false;
    }
  }
  for (const Chiral_Centre* c : ChiralCentres()) {
    if (!ok_atom_number(c->a()) || !c->ok() || !c->complete() ||
        !ValidAttachment(*this, c->a(), c->top_front()) ||
        !ValidAttachment(*this, c->a(), c->top_back()) ||
        !ValidAttachment(*this, c->a(), c->left_down()) ||
        !ValidAttachment(*this, c->a(), c->right_down())) {
      std::cerr << "Molecule::ToProto: invalid chiral centre\n";
      return false;
    }
  }

  proto.Clear();
  proto.set_version(1);
  proto.set_name(name().rawchars(), name().length());
  proto.mutable_atom()->Reserve(natoms());
  for (int i = 0; i < natoms(); ++i) {
    Atom& a = *_things[i];
    auto* dest = proto.add_atom();
    dest->set_atomic_number(a.atomic_number());
    dest->set_formal_charge(a.formal_charge());
    dest->set_isotope(a.isotope());
    dest->set_implicit_hydrogens_known(a.implicit_hydrogens_known());
    if (a.implicit_hydrogens_known()) {
      dest->set_implicit_hydrogens(a.implicit_hydrogens());
    }
  }
  proto.mutable_bond()->Reserve(bond_list().size());
  for (const Bond* b : bond_list()) {
    auto* dest = proto.add_bond();
    dest->set_atom1(b->a1());
    dest->set_atom2(b->a2());
    dest->set_type(b->is_single_bond()   ? lillymol_storage::Bond::SINGLE
                   : b->is_double_bond() ? lillymol_storage::Bond::DOUBLE
                                         : lillymol_storage::Bond::TRIPLE);
  }
  for (const Chiral_Centre* c : ChiralCentres()) {
    auto* dest = proto.add_chiral_centre();
    dest->set_centre(c->a());
    dest->set_chirality_known(c->chirality_known());
    SetAttachment(c->top_front(), *dest->mutable_top_front());
    SetAttachment(c->top_back(), *dest->mutable_top_back());
    SetAttachment(c->left_down(), *dest->mutable_left_down());
    SetAttachment(c->right_down(), *dest->mutable_right_down());
  }
  if (include_coordinates) {
    auto* xyz = proto.mutable_geometry()->mutable_xyz();
    xyz->Reserve(3 * natoms());
    for (int i = 0; i < natoms(); ++i) {
      const Atom& a = *_things[i];
      xyz->Add(a.x());
      xyz->Add(a.y());
      xyz->Add(a.z());
    }
  }
  return true;
}

std::optional<lillymol_storage::Molecule>
Molecule::ToProto(bool include_coordinates) {
  std::optional<lillymol_storage::Molecule> result(std::in_place);
  if (!ToProto(*result, include_coordinates)) {
    return std::nullopt;
  }
  return result;
}
