#include "molecule_storage.h"

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>

namespace lillymol_binary_storage {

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
ToProto(Molecule& mol, lillymol_storage::Molecule& proto, bool include_coordinates,
        bool include_fragment_membership) {
  // Validate before clearing output so an unsupported molecule cannot leave a
  // plausible-looking partial record. Unknown H counts need not be computed.
  for (int i = 0; i < mol.natoms(); ++i) {
    const Atom& a = mol[i];
    if (!a.element()->is_in_periodic_table() || a.atomic_number() == 0 ||
        a.is_radical() || a.permanent_aromatic() || a.atom_map() != 0) [[unlikely]] {
      std::cerr << "binary_storage::ToProto: unsupported state at atom " << i << '\n';
      return false;
    }
  }
  if (include_coordinates) {
    for (int i = 0; i < mol.natoms(); ++i) {
      const Atom& a = mol[i];
      if (!std::isfinite(a.x()) || !std::isfinite(a.y()) || !std::isfinite(a.z()))
          [[unlikely]] {
        std::cerr << "binary_storage::ToProto: non-finite coordinates at atom " << i
                  << '\n';
        return false;
      }
    }
  }
  for (const Bond* b : mol.bond_list()) {
    if (b->is_directional() || b->part_of_cis_trans_grouping() || b->is_wedge_any() ||
        b->is_cis_trans_either_double_bond() || b->is_permanent_aromatic() ||
        (BOND_TYPE_ONLY(b->btype()) != SINGLE_BOND &&
         BOND_TYPE_ONLY(b->btype()) != DOUBLE_BOND &&
         BOND_TYPE_ONLY(b->btype()) != TRIPLE_BOND)) [[unlikely]] {
      std::cerr << "binary_storage::ToProto: unsupported bond state\n";
      return false;
    }
  }
  for (const Chiral_Centre* c : mol.ChiralCentres()) {
    if (!mol.ok_atom_number(c->a()) || !c->ok() || !c->complete() ||
        !ValidAttachment(mol, c->a(), c->top_front()) ||
        !ValidAttachment(mol, c->a(), c->top_back()) ||
        !ValidAttachment(mol, c->a(), c->left_down()) ||
        !ValidAttachment(mol, c->a(), c->right_down())) [[unlikely]] {
      std::cerr << "binary_storage::ToProto: invalid chiral centre\n";
      return false;
    }
  }

  if (include_fragment_membership && mol.natoms() > 0) {
    (void)mol.number_fragments();
  }

  proto.Clear();
  proto.set_version(1);
  proto.set_name(mol.name().rawchars(), mol.name().length());
  proto.mutable_atom()->Reserve(mol.natoms());
  for (int i = 0; i < mol.natoms(); ++i) {
    const Atom& a = mol[i];
    auto* dest = proto.add_atom();
    dest->set_atomic_number(a.atomic_number());
    dest->set_formal_charge(a.formal_charge());
    dest->set_isotope(a.isotope());
    dest->set_implicit_hydrogens_known(a.implicit_hydrogens_known());
    if (a.implicit_hydrogens_known()) {
      dest->set_implicit_hydrogens(mol.implicit_hydrogens(i));
    }
  }
  proto.mutable_bond()->Reserve(mol.bond_list().size());
  for (const Bond* b : mol.bond_list()) {
    auto* dest = proto.add_bond();
    dest->set_atom1(b->a1());
    dest->set_atom2(b->a2());
    dest->set_type(b->is_single_bond()   ? lillymol_storage::Bond::SINGLE
                   : b->is_double_bond() ? lillymol_storage::Bond::DOUBLE
                                         : lillymol_storage::Bond::TRIPLE);
  }
  for (const Chiral_Centre* c : mol.ChiralCentres()) {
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
    xyz->Reserve(3 * mol.natoms());
    for (int i = 0; i < mol.natoms(); ++i) {
      const Atom& a = mol[i];
      xyz->Add(a.x());
      xyz->Add(a.y());
      xyz->Add(a.z());
    }
  }
  if (include_fragment_membership) {
    auto* membership = proto.mutable_fragments()->mutable_membership();
    membership->Reserve(mol.natoms());
    auto cached = mol.fragment_membership();
    for (int i = 0; i < mol.natoms(); ++i) {
      membership->Add(cached[i]);
    }
  }
  return true;
}

std::optional<lillymol_storage::Molecule>
ToProto(Molecule& mol, bool include_coordinates, bool include_fragment_membership) {
  std::optional<lillymol_storage::Molecule> result(std::in_place);
  if (!ToProto(mol, *result, include_coordinates, include_fragment_membership))
      [[unlikely]] {
    return std::nullopt;
  }
  return result;
}

namespace {

std::optional<int>
ReadAttachment(const lillymol_storage::ChiralAttachment& attachment, int natoms) {
  if (attachment.has_atom()) {
    if (attachment.atom() >= static_cast<unsigned int>(natoms)) [[unlikely]] {
      return std::nullopt;
    }
    return attachment.atom();
  }
  if (attachment.has_special()) {
    switch (attachment.special()) {
      case lillymol_storage::ChiralAttachment::IMPLICIT_HYDROGEN:
        return kChiralConnectionIsImplicitHydrogen;
      case lillymol_storage::ChiralAttachment::LONE_PAIR:
        return kChiralConnectionIsLonePair;
      default:
        break;
    }
  }
  return std::nullopt;
}

bool
ReadChiralCentre(const lillymol_storage::ChiralCentre& proto, Molecule& m) {
  auto tf = ReadAttachment(proto.top_front(), m.natoms());
  auto tb = ReadAttachment(proto.top_back(), m.natoms());
  auto ld = ReadAttachment(proto.left_down(), m.natoms());
  auto rd = ReadAttachment(proto.right_down(), m.natoms());
  if (!tf || !tb || !ld || !rd) [[unlikely]] {
    return false;
  }
  const std::array<int, 4> attachments = {*tf, *tb, *ld, *rd};
  for (int i = 0; i < 4; ++i) {
    if (!ValidAttachment(m, proto.centre(), attachments[i])) [[unlikely]] {
      return false;
    }
    for (int j = 0; j < i; ++j) {
      if (attachments[i] == attachments[j]) [[unlikely]] {
        return false;
      }
    }
  }
  auto c = std::make_unique<Chiral_Centre>(proto.centre());
  c->set_top_front(*tf);
  c->set_top_back(*tb);
  c->set_left_down(*ld);
  c->set_right_down(*rd);
  c->set_chirality_known(proto.chirality_known());
  // This verifies graph degree and special-attachment counts, without asking
  // whether substituents are chemically distinguishable (is_actually_chiral).
  if (!m.valid_chiral_centre(c.get())) [[unlikely]] {
    return false;
  }
  return m.add_chiral_centre(c.release());
}

}  // namespace

bool
BuildFromProto(Molecule& mol, const lillymol_storage::Molecule& proto,
               bool validate_fragment_membership) {
  if (mol.natoms() != 0) [[unlikely]] {
    std::cerr << "binary_storage::BuildFromProto: destination must have no atoms\n";
    return false;
  }
  if (proto.version() != 1) [[unlikely]] {
    std::cerr << "binary_storage::BuildFromProto: unsupported version " << proto.version()
              << '\n';
    return false;
  }
  // Populate directly. Failure can leave a partially reconstructed molecule.
  // Empty destinations can still have cached properties from earlier queries.
  mol.invalidate_from_possibly_invalid_state();
  mol.resize(proto.atom_size());
  for (const auto& atom : proto.atom()) {
    if (atom.atomic_number() == 0 || atom.atomic_number() > HIGHEST_ATOMIC_NUMBER ||
        atom.formal_charge() < std::numeric_limits<short>::min() ||
        atom.formal_charge() > std::numeric_limits<short>::max() ||
        (atom.implicit_hydrogens_known() &&
         atom.implicit_hydrogens() > std::numeric_limits<short>::max())) [[unlikely]] {
      std::cerr << "binary_storage::BuildFromProto: invalid atom " << mol.natoms()
                << '\n';
      return false;
    }
    auto a = std::make_unique<Atom>(atom.atomic_number());
    a->set_formal_charge(atom.formal_charge());
    a->set_isotope(atom.isotope());
    // Set known H counts after graph construction, since bond addition can
    // invalidate hydrogen information.
    mol.add(a.release(), 1);
  }
  for (const auto& bond : proto.bond()) {
    if (bond.atom1() >= static_cast<unsigned int>(mol.natoms()) ||
        bond.atom2() >= static_cast<unsigned int>(mol.natoms()) ||
        bond.atom1() == bond.atom2()) [[unlikely]] {
      std::cerr << "binary_storage::BuildFromProto: invalid bond endpoints\n";
      return false;
    }
    bond_type_t type;
    switch (bond.type()) {
      case lillymol_storage::Bond::SINGLE:
        type = SINGLE_BOND;
        break;
      case lillymol_storage::Bond::DOUBLE:
        type = DOUBLE_BOND;
        break;
      case lillymol_storage::Bond::TRIPLE:
        type = TRIPLE_BOND;
        break;
      default:
        std::cerr << "binary_storage::BuildFromProto: unsupported bond type\n";
        return false;
    }
    if (!mol.add_bond(bond.atom1(), bond.atom2(), type, 1)) [[unlikely]] {
      std::cerr << "binary_storage::BuildFromProto: duplicate bond\n";
      return false;
    }
  }
  for (int i = 0; i < mol.natoms(); ++i) {
    const auto& atom = proto.atom(i);
    if (atom.implicit_hydrogens_known()) {
      // The public Molecule setter computes a previous H count and restricts
      // it to chemical valences; restore the stored Atom state directly here.
      Atom* target = const_cast<Atom*>(mol.atomi(i));
      target->set_implicit_hydrogens(atom.implicit_hydrogens());
      target->set_implicit_hydrogens_known(1);
    }
  }
  for (const auto& centre : proto.chiral_centre()) {
    if (centre.centre() >= static_cast<unsigned int>(mol.natoms()) ||
        !ReadChiralCentre(centre, mol)) [[unlikely]] {
      std::cerr << "binary_storage::BuildFromProto: invalid chiral centre\n";
      return false;
    }
  }
  if (proto.has_geometry()) {
    const auto& xyz = proto.geometry().xyz();
    if (static_cast<int64_t>(xyz.size()) != 3 * static_cast<int64_t>(mol.natoms()))
        [[unlikely]] {
      std::cerr
          << "binary_storage::BuildFromProto: coordinate count must be 3 * natoms\n";
      return false;
    }
    for (float value : xyz) {
      if (!std::isfinite(value)) [[unlikely]] {
        std::cerr << "binary_storage::BuildFromProto: non-finite coordinate\n";
        return false;
      }
    }
    for (int i = 0; i < mol.natoms(); ++i) {
      mol.setxyz(i, xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]);
    }
  }
  if (proto.has_fragments()) {
    const auto& membership = proto.fragments().membership();
    if (membership.size() != mol.natoms()) [[unlikely]] {
      std::cerr << "binary_storage::BuildFromProto: fragment membership count must equal "
                   "natoms\n";
      return false;
    }
    if (!mol.SetFragmentMembership(membership.data(), validate_fragment_membership))
        [[unlikely]] {
      return false;
    }
  }
  mol.set_name(proto.name());
  return true;
}

}  // namespace lillymol_binary_storage
