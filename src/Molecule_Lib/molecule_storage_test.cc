#include <limits>
#include <string>

#include "molecule.h"

#include "gtest/gtest.h"

namespace {

TEST(MoleculeStorage, AtomStateAndBinarySerialization) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("[13CH3][NH3+]"));
  m.set_name("labelled salt");
  auto proto = m.ToProto();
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
  auto proto = m.ToProto();
  ASSERT_TRUE(proto);
  EXPECT_TRUE(proto->atom(0).implicit_hydrogens_known());
  EXPECT_EQ(proto->atom(0).implicit_hydrogens(), 0u);
  EXPECT_FALSE(proto->atom(1).implicit_hydrogens_known());
}

TEST(MoleculeStorage, KekuleBondsAfterAromaticityPerception) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("c1ccccc1.C#N"));
  m.compute_aromaticity_if_needed();
  auto proto = m.ToProto();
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
  auto proto = m.ToProto();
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
  ASSERT_TRUE(m.ToProto(proto, true));
  ASSERT_EQ(proto.geometry().xyz_size(), 6);
  EXPECT_FLOAT_EQ(proto.geometry().xyz(0), 1.25f);
  EXPECT_FLOAT_EQ(proto.geometry().xyz(5), 6.0f);
  ASSERT_TRUE(m.ToProto(proto));
  EXPECT_FALSE(proto.has_geometry());
  EXPECT_EQ(proto.atom_size(), 2);
}

TEST(MoleculeStorage, UnsupportedStateLeavesOutputUnchanged) {
  lillymol_storage::Molecule proto;
  proto.set_name("unchanged");
  for (const char* smi : {"F/C=C/F", "[CH3:1]", "*"}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smi));
    EXPECT_FALSE(m.ToProto(proto));
    EXPECT_FALSE(m.ToProto());
    EXPECT_EQ(proto.name(), "unchanged");
  }
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C"));
  const_cast<Atom*>(m.atomi(0))->set_radical(1);
  EXPECT_FALSE(m.ToProto());
  const_cast<Atom*>(m.atomi(0))->set_radical(0);
  const_cast<Atom*>(m.atomi(0))->set_permanent_aromatic(1);
  EXPECT_FALSE(m.ToProto());
}

TEST(MoleculeStorage, EmptyMoleculeAndNonFiniteGeometry) {
  Molecule m;
  auto empty = m.ToProto(true);
  ASSERT_TRUE(empty);
  EXPECT_TRUE(empty->has_geometry());
  EXPECT_EQ(empty->atom_size(), 0);
  ASSERT_TRUE(m.build_from_smiles("C"));
  m.setxyz(0, std::numeric_limits<float>::infinity(), 0, 0);
  EXPECT_TRUE(m.ToProto());
  EXPECT_FALSE(m.ToProto(true));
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
  auto proto = m.ToProto();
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
  EXPECT_FALSE(m.ToProto());
}

}  // namespace
