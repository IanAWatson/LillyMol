#include "Molecule_Tools/retrosynthesis_noop.h"

#include "Molecule_Lib/smiles.h"

#include "gtest/gtest.h"

namespace {

// Builds a molecule from smiles, failing the test if it cannot be parsed.
Molecule
MakeMolecule(const char* smi) {
  Molecule m;
  EXPECT_TRUE(m.build_from_smiles(smi)) << smi;
  return m;
}

// Chirality is included in unique smiles for these tests, whatever the default.
class RetrosynthesisNoopTest : public testing::Test {
 protected:
  void SetUp() override {
    initial_ = include_chiral_info_in_smiles();
    set_include_chiral_info_in_smiles(1);
  }
  void TearDown() override { set_include_chiral_info_in_smiles(initial_); }

 private:
  int initial_ = 1;
};

TEST_F(RetrosynthesisNoopTest, IdenticalPrecursorIsExact) {
  Molecule target = MakeMolecule("CC(N)C(=O)O");
  Molecule result = MakeMolecule("CC(N)C(=O)O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kExact);
}

TEST_F(RetrosynthesisNoopTest, DifferentPrecursorIsNone) {
  Molecule target = MakeMolecule("CC(N)C(=O)O");
  Molecule result = MakeMolecule("CC(N)C(=O)OC");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kNone);
}

TEST_F(RetrosynthesisNoopTest, TargetAsFragmentIsExact) {
  Molecule target = MakeMolecule("CC(N)C(=O)O");
  Molecule result = MakeMolecule("CC(N)C(=O)O.O.Cl");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kExact);
}

TEST_F(RetrosynthesisNoopTest, AtomMapsAreIgnored) {
  Molecule target = MakeMolecule("[CH3:1][CH:2]([NH2:3])[C:4](=O)[OH:5]");
  Molecule result = MakeMolecule("[CH3:7][CH:8]([NH2:9])[C:10](=O)[OH:11].[OH2:12]");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kExact);
}

TEST_F(RetrosynthesisNoopTest, ChiralTargetAgainstSameChiralPrecursorIsExact) {
  Molecule target = MakeMolecule("C[C@H](N)C(=O)O");
  Molecule result = MakeMolecule("C[C@H](N)C(=O)O.O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kExact);
}

// The precursor is the target with its stereocentre removed. Only a match with
// chirality excluded finds it.
TEST_F(RetrosynthesisNoopTest, PrecursorWithoutStereoIsChiralityOnly) {
  Molecule target = MakeMolecule("C[C@H](N)C(=O)O");
  Molecule result = MakeMolecule("CC(N)C(=O)O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kChiralityOnly);
}

TEST_F(RetrosynthesisNoopTest, FragmentWithoutStereoIsChiralityOnly) {
  Molecule target = MakeMolecule("C[C@H](N)C(=O)O");
  Molecule result = MakeMolecule("CC(N)C(=O)O.O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kChiralityOnly);
}

// The opposite enantiomer is a different molecule with stereo, but the same
// molecule without it, so it is only a chirality-only match.
TEST_F(RetrosynthesisNoopTest, OppositeEnantiomerIsChiralityOnly) {
  Molecule target = MakeMolecule("C[C@H](N)C(=O)O");
  Molecule result = MakeMolecule("C[C@@H](N)C(=O)O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kChiralityOnly);
}

// The precursor is the achiral target with a stereocentre added. Removing that
// stereo gives the target, so it is a chirality-only match, as for the reverse.
TEST_F(RetrosynthesisNoopTest, AchiralTargetWithStereoPrecursorIsChiralityOnly) {
  Molecule target = MakeMolecule("CC(N)C(=O)O");
  Molecule result = MakeMolecule("C[C@H](N)C(=O)O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kChiralityOnly);
}

// Different constitution is never a match, whatever the stereo.
TEST_F(RetrosynthesisNoopTest, DifferentConstitutionWithStereoIsNone) {
  Molecule target = MakeMolecule("C[C@H](N)C(=O)O");
  Molecule result = MakeMolecule("C[C@H](N)C(=O)OC");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kNone);
}

// The global setting must be restored after a chirality-free comparison.
TEST_F(RetrosynthesisNoopTest, GlobalChiralitySettingIsRestored) {
  Molecule target = MakeMolecule("C[C@H](N)C(=O)O");
  Molecule result = MakeMolecule("CC(N)C(=O)O");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kChiralityOnly);
  EXPECT_EQ(include_chiral_info_in_smiles(), 1);
}

// The caller's molecules keep their atom maps and stereo.
TEST_F(RetrosynthesisNoopTest, CallerMoleculesAreUnchanged) {
  Molecule target = MakeMolecule("[CH3:1][C@H:2]([NH2:3])[C:4](=O)[OH:5]");
  Molecule result = MakeMolecule("[CH3:1][CH:2]([NH2:3])[C:4](=O)[OH:5]");
  EXPECT_EQ(IsNoopDecomposition(target, result), Noop_Match::kChiralityOnly);
  EXPECT_EQ(target.atom_map_number(1), 2);
  EXPECT_EQ(target.chiral_centres(), 1);
  EXPECT_EQ(result.chiral_centres(), 0);
}

}  // namespace
