#include "Molecule_Lib/experimental/binary_storage/molecule_storage.h"

#include <array>
#include <limits>
#include <string>

#include "gtest/gtest.h"

using lillymol_binary_storage::BuildFromProto;
using lillymol_binary_storage::ToProto;

namespace {

TEST(MoleculeStorage, AtomStateAndBinarySerialization) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("[13CH3][NH3+]"));
  m.set_name("labelled salt");
  auto proto = ToProto(m);
  ASSERT_TRUE(proto);
  EXPECT_EQ(proto->version(), 1u);
  EXPECT_EQ(proto->name(), "labelled salt");
  ASSERT_EQ(proto->atom_size(), 2);
  EXPECT_EQ(proto->atom(0).isotope(), 13u);
  EXPECT_EQ(proto->atom(1).formal_charge(), 1);
  EXPECT_TRUE(proto->atom(1).implicit_hydrogens_known());
  EXPECT_EQ(proto->atom(1).implicit_hydrogens(), 3u);
  EXPECT_FALSE(proto->has_geometry());
  lillymol_storage::Molecule decoded;
  ASSERT_TRUE(decoded.ParseFromString(proto->SerializeAsString()));
  EXPECT_EQ(decoded.SerializeAsString(), proto->SerializeAsString());
}

TEST(MoleculeStorage, KnownZeroVersusUnknownHydrogens) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CC"));
  m.set_implicit_hydrogens(0, 0, 1);
  m.set_implicit_hydrogens_known(0, 1);
  auto proto = ToProto(m);
  ASSERT_TRUE(proto);
  EXPECT_TRUE(proto->atom(0).implicit_hydrogens_known());
  EXPECT_EQ(proto->atom(0).implicit_hydrogens(), 0u);
  EXPECT_FALSE(proto->atom(1).implicit_hydrogens_known());
}

TEST(MoleculeStorage, KekuleBondsAfterAromaticityPerception) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("c1ccccc1.C#N"));
  m.compute_aromaticity_if_needed();
  auto proto = ToProto(m);
  ASSERT_TRUE(proto);
  int singles = 0, doubles = 0, triples = 0;
  for (const auto& b : proto->bond()) {
    singles += b.type() == lillymol_storage::Bond::SINGLE;
    doubles += b.type() == lillymol_storage::Bond::DOUBLE;
    triples += b.type() == lillymol_storage::Bond::TRIPLE;
  }
  EXPECT_EQ(singles, 3);
  EXPECT_EQ(doubles, 3);
  EXPECT_EQ(triples, 1);
}

TEST(MoleculeStorage, ChiralOrderAndImplicitHydrogen) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("N[C@@H](C)O"));
  auto proto = ToProto(m);
  ASSERT_TRUE(proto);
  ASSERT_EQ(proto->chiral_centre_size(), 1);
  const auto& dest = proto->chiral_centre(0);
  const Chiral_Centre& source = *m.ChiralCentres()[0];
  EXPECT_EQ(dest.centre(), static_cast<unsigned int>(source.a()));
  const int attachments[] = {source.top_front(), source.top_back(), source.left_down(),
                             source.right_down()};
  const lillymol_storage::ChiralAttachment* saved[] = {
      &dest.top_front(), &dest.top_back(), &dest.left_down(), &dest.right_down()};
  for (int i = 0; i < 4; ++i) {
    if (attachments[i] == kChiralConnectionIsImplicitHydrogen) {
      EXPECT_EQ(saved[i]->special(),
                lillymol_storage::ChiralAttachment::IMPLICIT_HYDROGEN);
    } else {
      ASSERT_TRUE(saved[i]->has_atom());
      EXPECT_EQ(saved[i]->atom(), static_cast<unsigned int>(attachments[i]));
    }
  }
}

TEST(MoleculeStorage, GeometryOptInAndOutputReuse) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CO"));
  m.setxyz(0, 1.25f, 2.5f, -3.0f);
  m.setxyz(1, 4.0f, 5.0f, 6.0f);
  lillymol_storage::Molecule proto;
  ASSERT_TRUE(ToProto(m, proto, true));
  ASSERT_EQ(proto.geometry().xyz_size(), 6);
  EXPECT_FLOAT_EQ(proto.geometry().xyz(0), 1.25f);
  EXPECT_FLOAT_EQ(proto.geometry().xyz(5), 6.0f);
  ASSERT_TRUE(ToProto(m, proto));
  EXPECT_FALSE(proto.has_geometry());
  EXPECT_EQ(proto.atom_size(), 2);
}

TEST(MoleculeStorage, UnsupportedStateLeavesOutputUnchanged) {
  lillymol_storage::Molecule proto;
  proto.set_name("unchanged");
  for (const char* smi : {"F/C=C/F", "[CH3:1]", "*"}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smi));
    EXPECT_FALSE(ToProto(m, proto));
    EXPECT_FALSE(ToProto(m));
    EXPECT_EQ(proto.name(), "unchanged");
  }
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C"));
  const_cast<Atom*>(m.atomi(0))->set_radical(1);
  EXPECT_FALSE(ToProto(m));
  const_cast<Atom*>(m.atomi(0))->set_radical(0);
  const_cast<Atom*>(m.atomi(0))->set_permanent_aromatic(1);
  EXPECT_FALSE(ToProto(m));
}

TEST(MoleculeStorage, EmptyMoleculeAndNonFiniteGeometry) {
  Molecule m;
  auto empty = ToProto(m, true);
  ASSERT_TRUE(empty);
  EXPECT_TRUE(empty->has_geometry());
  EXPECT_EQ(empty->atom_size(), 0);
  ASSERT_TRUE(m.build_from_smiles("C"));
  m.setxyz(0, std::numeric_limits<float>::infinity(), 0, 0);
  EXPECT_TRUE(ToProto(m));
  EXPECT_FALSE(ToProto(m, true));
}

TEST(MoleculeStorage, LonePairAndUnknownChirality) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("N(F)(Cl)Br"));
  auto* c = new Chiral_Centre(0);
  ASSERT_TRUE(c->set_top_front(1));
  ASSERT_TRUE(c->set_top_back(2));
  ASSERT_TRUE(c->set_left_down(3));
  ASSERT_TRUE(c->set_right_down(kChiralConnectionIsLonePair));
  c->set_chirality_known(0);
  ASSERT_TRUE(m.add_chiral_centre(c));
  auto proto = ToProto(m);
  ASSERT_TRUE(proto);
  ASSERT_EQ(proto->chiral_centre_size(), 1);
  EXPECT_FALSE(proto->chiral_centre(0).chirality_known());
  EXPECT_EQ(proto->chiral_centre(0).right_down().special(),
            lillymol_storage::ChiralAttachment::LONE_PAIR);
}

TEST(MoleculeStorage, CustomElementsRejected) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C"));
  const Element* custom = create_element_with_symbol("Xx");
  ASSERT_NE(custom, nullptr);
  m.set_element(0, custom);
  EXPECT_FALSE(ToProto(m));
}

TEST(MoleculeStorageReader, RoundTripsThroughBinary) {
  for (const char* smiles : {"", "CC", "[13CH3][NH3+].[Cl-]", "c1ccccc1.C#N",
                             "N[C@@H](C)O", "F[C@](Cl)(Br)I", "[H]O[H]"}) {
    Molecule source;
    if (*smiles) {
      ASSERT_TRUE(source.build_from_smiles(smiles));
    }
    source.set_name("round trip");
    auto proto = ToProto(source);
    ASSERT_TRUE(proto) << smiles;
    lillymol_storage::Molecule parsed;
    ASSERT_TRUE(parsed.ParseFromString(proto->SerializeAsString()));
    Molecule restored;
    (void)restored.unique_smiles();  // An empty destination may have caches.
    ASSERT_TRUE(BuildFromProto(restored, parsed)) << smiles;
    EXPECT_EQ(restored.unique_smiles(), source.unique_smiles()) << smiles;
    EXPECT_EQ(restored.name(), source.name());
    auto again = ToProto(restored);
    ASSERT_TRUE(again);
    EXPECT_EQ(again->SerializeAsString(), proto->SerializeAsString()) << smiles;
  }
}

TEST(MoleculeStorageReader, PreservesKnownZeroAndMaximumIsotope) {
  Molecule source;
  ASSERT_TRUE(source.build_from_smiles("CC"));
  source.set_implicit_hydrogens(0, 0, 1);
  source.set_implicit_hydrogens_known(0, 1);
  source.set_isotope(1, std::numeric_limits<isotope_t>::max());
  auto proto = ToProto(source);
  ASSERT_TRUE(proto);
  Molecule restored;
  ASSERT_TRUE(BuildFromProto(restored, *proto));
  EXPECT_TRUE(restored.atomi(0)->implicit_hydrogens_known());
  EXPECT_EQ(restored.implicit_hydrogens(0), 0);
  EXPECT_FALSE(restored.atomi(1)->implicit_hydrogens_known());
  EXPECT_EQ(restored.isotope(1), std::numeric_limits<isotope_t>::max());
}

TEST(MoleculeStorageReader, GeometryAndEmptyMolecule) {
  Molecule source;
  ASSERT_TRUE(source.build_from_smiles("CO"));
  source.setxyz(0, 1, 2, 3);
  source.setxyz(1, -4, 5, 6);
  auto proto = ToProto(source, true);
  ASSERT_TRUE(proto);
  Molecule restored;
  ASSERT_TRUE(BuildFromProto(restored, *proto));
  EXPECT_FLOAT_EQ(restored.atomi(0)->z(), 3);
  EXPECT_FLOAT_EQ(restored.atomi(1)->x(), -4);
  auto no_geometry = ToProto(source);
  ASSERT_TRUE(no_geometry);
  restored.delete_all_atoms_and_bonds();
  ASSERT_TRUE(BuildFromProto(restored, *no_geometry));
  EXPECT_FLOAT_EQ(restored.atomi(1)->x(), 0);
  Molecule empty;
  auto empty_proto = ToProto(empty, true);
  ASSERT_TRUE(empty_proto);
  restored.delete_all_atoms_and_bonds();
  ASSERT_TRUE(BuildFromProto(restored, *empty_proto));
  EXPECT_EQ(restored.natoms(), 0);
}

TEST(MoleculeStorageReader, LonePairAndUnknownChirality) {
  Molecule source;
  ASSERT_TRUE(source.build_from_smiles("N(F)(Cl)Br"));
  auto c = new Chiral_Centre(0);
  c->set_top_front(1);
  c->set_top_back(2);
  c->set_left_down(3);
  c->set_right_down(kChiralConnectionIsLonePair);
  c->set_chirality_known(0);
  ASSERT_TRUE(source.add_chiral_centre(c));
  auto proto = ToProto(source);
  ASSERT_TRUE(proto);
  Molecule restored;
  ASSERT_TRUE(BuildFromProto(restored, *proto));
  ASSERT_EQ(restored.ChiralCentres().size(), 1u);
  EXPECT_EQ(restored.ChiralCentres()[0]->right_down(), kChiralConnectionIsLonePair);
  EXPECT_EQ(restored.ChiralCentres()[0]->chirality_known(), 0);
}

TEST(MoleculeStorageReader, MalformedInputIsRejected) {
  Molecule source;
  ASSERT_TRUE(source.build_from_smiles("N[C@@H](C)O"));
  auto valid = ToProto(source);
  ASSERT_TRUE(valid);
  auto check = [&](const lillymol_storage::Molecule& bad) {
    Molecule target;
    EXPECT_FALSE(BuildFromProto(target, bad));
  };
  auto bad = *valid;
  bad.set_version(2);
  check(bad);
  bad = *valid;
  bad.set_version(0);
  check(bad);
  bad = *valid;
  bad.mutable_atom(0)->set_atomic_number(0);
  check(bad);
  bad = *valid;
  bad.mutable_atom(0)->set_atomic_number(119);
  check(bad);
  bad = *valid;
  bad.mutable_atom(0)->set_formal_charge(100000);
  check(bad);
  bad = *valid;
  bad.mutable_atom(0)->set_implicit_hydrogens_known(true);
  bad.mutable_atom(0)->set_implicit_hydrogens(100000);
  check(bad);
  bad = *valid;
  bad.mutable_bond(0)->set_atom2(99);
  check(bad);
  bad = *valid;
  bad.mutable_bond(0)->set_atom2(bad.bond(0).atom1());
  check(bad);
  bad = *valid;
  bad.mutable_bond(0)->set_type(lillymol_storage::Bond::UNSPECIFIED);
  check(bad);
  bad = *valid;
  *bad.add_bond() = valid->bond(0);
  check(bad);
  bad = *valid;
  bad.mutable_geometry()->add_xyz(0);
  check(bad);
  bad = *valid;
  for (int i = 0; i < 12; ++i) {
    bad.mutable_geometry()->add_xyz(0);
  }
  bad.mutable_geometry()->set_xyz(0, std::numeric_limits<float>::quiet_NaN());
  check(bad);
  bad = *valid;
  bad.mutable_chiral_centre(0)->set_centre(99);
  check(bad);
  bad = *valid;
  bad.mutable_chiral_centre(0)->clear_top_front();
  check(bad);
  bad = *valid;
  bad.mutable_chiral_centre(0)->mutable_top_front()->set_atom(99);
  check(bad);
  bad = *valid;
  *bad.mutable_chiral_centre(0)->mutable_top_front() = bad.chiral_centre(0).top_back();
  check(bad);
  bad = *valid;
  bad.mutable_chiral_centre(0)->mutable_top_front()->set_special(
      lillymol_storage::ChiralAttachment::UNSPECIFIED);
  check(bad);
}

TEST(MoleculeStorageReader, NonemptyDestinationIsRejectedWithoutChanges) {
  Molecule source;
  ASSERT_TRUE(source.build_from_smiles("CC"));
  auto proto = ToProto(source);
  ASSERT_TRUE(proto);
  Molecule target;
  ASSERT_TRUE(target.build_from_smiles("c1ccccc1"));
  target.set_name("unchanged");
  const IWString original = target.unique_smiles();
  EXPECT_FALSE(BuildFromProto(target, *proto));
  EXPECT_EQ(target.unique_smiles(), original);
  EXPECT_EQ(target.name(), "unchanged");
  target.delete_all_atoms_and_bonds();
  ASSERT_TRUE(BuildFromProto(target, *proto));
  EXPECT_EQ(target.unique_smiles(), source.unique_smiles());
}

TEST(FragmentMembershipStorage, DenseLabelsAndOptionalConnectivity) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CC"));
  const uint32_t together[] = {0, 0};
  Fragment_Information one;
  ASSERT_TRUE(one.BuildFromMembership(m, together));
  EXPECT_EQ(one.number_fragments(), 1);
  EXPECT_EQ(one.atoms_in_fragment(0), 2);
  EXPECT_EQ(one.bonds_in_fragment(0), 1);
  for (const auto& labels :
       {std::array<uint32_t, 2>{0, 1}, std::array<uint32_t, 2>{1, 0}}) {
    Fragment_Information split;
    ASSERT_TRUE(split.BuildFromMembership(m, labels.data()));
    EXPECT_EQ(split.number_fragments(), 2);
    EXPECT_EQ(static_cast<uint32_t>(split.fragment_membership(0)), labels[0]);
    EXPECT_EQ(split.atoms_in_fragment(0), 1);
    Fragment_Information checked;
    EXPECT_FALSE(checked.BuildFromMembership(m, labels.data(), true));
  }
  const uint32_t missing_zero[] = {1, 1};
  Fragment_Information invalid;
  EXPECT_FALSE(invalid.BuildFromMembership(m, missing_zero));
  Molecule disconnected;
  ASSERT_TRUE(disconnected.build_from_smiles("C.C"));
  const uint32_t reverse[] = {1, 0};
  Fragment_Information reordered;
  ASSERT_TRUE(reordered.BuildFromMembership(disconnected, reverse, true));
  EXPECT_EQ(reordered.fragment_membership(0), 1);
  EXPECT_EQ(reordered.bonds_in_fragment(1), 0);
  Molecule four_atoms;
  ASSERT_TRUE(four_atoms.build_from_smiles("CC.CC"));
  const uint32_t gap[] = {0, 0, 2, 2};
  Fragment_Information skipped_label;
  EXPECT_FALSE(skipped_label.BuildFromMembership(four_atoms, gap));
  Fragment_Information merged;
  ASSERT_TRUE(merged.BuildFromMembership(disconnected, together));
  Fragment_Information checked;
  EXPECT_FALSE(checked.BuildFromMembership(disconnected, together, true));
}

TEST(FragmentMembershipStorage, RoundTripCountsAndOptionalCache) {
  for (const char* smiles : {"", "CC", "C.C", "c1ccccc1.CC"}) {
    Molecule source;
    if (*smiles) {
      ASSERT_TRUE(source.build_from_smiles(smiles));
    }
    auto proto = ToProto(source, false, true);
    ASSERT_TRUE(proto);
    ASSERT_TRUE(proto->has_fragments());
    EXPECT_EQ(proto->fragments().membership_size(), source.natoms());
    Molecule restored;
    ASSERT_TRUE(BuildFromProto(restored, *proto, true));
    EXPECT_EQ(restored.number_fragments(), source.number_fragments());
    for (int f = 0; f < source.number_fragments(); ++f) {
      EXPECT_EQ(restored.atoms_in_fragment(f), source.atoms_in_fragment(f));
      EXPECT_EQ(restored.rings_in_fragment(f), source.rings_in_fragment(f));
    }
    auto plain = ToProto(source);
    ASSERT_TRUE(plain);
    EXPECT_FALSE(plain->has_fragments());
  }
}

TEST(FragmentMembershipStorage, ReaderChecksLabelsAndTrustsConnectivityByDefault) {
  Molecule source;
  ASSERT_TRUE(source.build_from_smiles("CC"));
  auto proto = ToProto(source, false, true);
  ASSERT_TRUE(proto);
  proto->mutable_fragments()->set_membership(1, 1);
  Molecule trusted;
  ASSERT_TRUE(BuildFromProto(trusted, *proto));
  EXPECT_EQ(trusted.number_fragments(), 2);
  Molecule checked;
  EXPECT_FALSE(BuildFromProto(checked, *proto, true));
  for (const auto& labels :
       {std::array<uint32_t, 2>{1, 1}, std::array<uint32_t, 2>{0, 2}}) {
    auto bad = *proto;
    bad.mutable_fragments()->set_membership(0, labels[0]);
    bad.mutable_fragments()->set_membership(1, labels[1]);
    Molecule restored;
    EXPECT_FALSE(BuildFromProto(restored, bad));
  }
  proto->mutable_fragments()->mutable_membership()->RemoveLast();
  Molecule truncated;
  EXPECT_FALSE(BuildFromProto(truncated, *proto));
}

}  // namespace
