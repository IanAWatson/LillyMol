#include "Molecule_Lib/atom_chiral_tags.h"

#include "gtest/gtest.h"
#include "Molecule_Lib/chiral_centre.h"
#include "Molecule_Lib/molecule.h"

TEST(AtomChiralTags, UnknownAndRemovedCentres) {
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("N[C@H](C)O"));
  EXPECT_EQ(AtomChiralTags(mol), (std::vector<int>{0, 2, 0, 0}));
  Chiral_Centre* centre = mol.chiral_centre_at_atom(1);
  ASSERT_NE(centre, nullptr);
  centre->set_chirality_known(0);
  EXPECT_EQ(AtomChiralTags(mol), (std::vector<int>{0, 0, 0, 0}));
  centre->set_chirality_known(1);
  centre->invert();
  EXPECT_EQ(AtomChiralTags(mol), (std::vector<int>{0, 1, 0, 0}));
}

TEST(AtomChiralTags, LonePairAndImplicitHydrogenUseSamePosition) {
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("N[C@H](C)O"));
  Chiral_Centre* centre = mol.chiral_centre_at_atom(1);
  ASSERT_NE(centre, nullptr);
  const auto before = AtomChiralTags(mol);
  ASSERT_EQ(centre->top_back(), kChiralConnectionIsImplicitHydrogen);
  centre->set_top_back(kChiralConnectionIsLonePair);
  EXPECT_EQ(AtomChiralTags(mol), before);
}
