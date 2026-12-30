// Tester for the atom class

//#include "googlemock/include/gmock/gmock.h"
#include <limits>
#include <tuple>

#include "gtest/gtest.h"
#include "google/protobuf/text_format.h"

#include "molecule.h"

namespace {

TEST(TestAtomElectronCounts, FailureStatusAndOutput) {
  // Atom stores charge as short; test representable invalid charges directly,
  // without Molecule's reasonable-charge assertion in its public setter.
  Atom carbon(6);
  for (int charge : {9, static_cast<int>(std::numeric_limits<short>::max())}) {
    carbon.set_formal_charge(charge);
    int count = 123;
    EXPECT_EQ(carbon.lone_pair_count(count), 0);
    EXPECT_EQ(count, 0);
    count = 123;
    EXPECT_EQ(carbon.pi_electrons(count), 0);
    EXPECT_EQ(count, 0);
  }
  Atom dummy(0);
  int count = 123;
  EXPECT_EQ(dummy.lone_pair_count(count), 0);
  EXPECT_EQ(count, 0);
  count = 123;
  EXPECT_EQ(dummy.pi_electrons(count), 0);
  EXPECT_EQ(count, 0);
}

TEST(TestAtomElectronCounts, NormalCountsAndInvalidValence) {
  Molecule m;
  for (const auto& [smiles, pairs, pi] : {
       std::tuple<const char*, int, int>{"C", 0, 0}, {"N", 1, 2}, {"O", 2, 2},
       {"[NH4+]", 0, 0}, {"[Cl-]", 4, 6}, {"[CH3+]", 0, 0}, {"[CH3-]", 1, 2}}) {
    ASSERT_TRUE(m.build_from_smiles(smiles));
    int count = -1;
    EXPECT_EQ(m.lone_pair_count(0, count), 1);
    EXPECT_EQ(count, pairs);
    EXPECT_EQ(m.pi_electrons(0, count), 1);
    EXPECT_EQ(count, pi);
  }
  ASSERT_TRUE(m.build_from_smiles("FC(F)(F)(F)F"));
  int count = 123;
  EXPECT_EQ(m.lone_pair_count(1, count), 0);
  EXPECT_EQ(count, 0);
}


// Used with EXPECT_NEAR comparisons.
constexpr float kAbsTol = 0.0001f;

TEST(TestAtom, TestDihedralZero) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCCC"));
  m.setxyz(0, -0.5, 1.0, 0.0);
  m.setxyz(1, 0.0, 0.0, 0.0);
  m.setxyz(2, 1.0, 0.0, 0.0);
  m.setxyz(3, 1.5, 1.0, 0.0);
  EXPECT_FLOAT_EQ(m.dihedral_angle(0, 1, 2, 3), 0.0f);
}

TEST(TestAtom, TestDihedralSmallPositive) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCCC"));
  m.setxyz(0, -0.5, 1.0, 0.0);
  m.setxyz(1, 0.0, 0.0, 0.0);
  m.setxyz(2, 1.0, 0.0, 0.0);
  m.setxyz(3, 1.5, 1.0, 0.1);
  EXPECT_NEAR(m.dihedral_angle(0, 1, 2, 3), 0.09966857f, kAbsTol);
}

TEST(TestAtom, TestDihedralSmallNegative) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCCC"));
  m.setxyz(0, -0.5, 1.0, 0.0);
  m.setxyz(1, 0.0, 0.0, 0.0);
  m.setxyz(2, 1.0, 0.0, 0.0);
  m.setxyz(3, 1.5, 1.0, -0.1);
  EXPECT_NEAR(m.dihedral_angle(0, 1, 2, 3), 0.09966857f, kAbsTol);
}

TEST(TestAtom, TestDihedral90) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCCC"));
  m.setxyz(0, -0.5, 1.0, 0.0);
  m.setxyz(1, 0.0, 0.0, 0.0);
  m.setxyz(2, 1.0, 0.0, 0.0);
  m.setxyz(3, 1.5, 0.0, 1.0);
  EXPECT_NEAR(m.dihedral_angle(0, 1, 2, 3), 0.5 * M_PI, kAbsTol);
}

TEST(TestAtom, TestDihedralneg90) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCCC"));
  m.setxyz(0, -0.5, 1.0, 0.0);
  m.setxyz(1, 0.0, 0.0, 0.0);
  m.setxyz(2, 1.0, 0.0, 0.0);
  m.setxyz(3, 1.5, 0.0, -1.0);
  EXPECT_NEAR(m.dihedral_angle(0, 1, 2, 3), 0.5 * M_PI, kAbsTol);
}

TEST(TestAtom, TestDihedralneg180) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCCC"));
  m.setxyz(0, -0.5, 1.0, 0.0);
  m.setxyz(1, 0.0, 0.0, 0.0);
  m.setxyz(2, 1.0, 0.0, 0.0);
  m.setxyz(3, 1.5, -1.0, 0.0);
  EXPECT_NEAR(m.dihedral_angle(0, 1, 2, 3), M_PI, kAbsTol);
}

TEST(TestAtom, TestBondsAndAtoms) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C(F)(N)(O)C"));
  const Atom& a = m.atom(0);
  int atoms_found = 0;
  for (const auto [bond, atom] : a.BondsAndConnections(0)) {
    EXPECT_NE(atom, 0);
    ++atoms_found;
  }
  EXPECT_EQ(atoms_found, m.ncon(0));
}

}  //  namespace
