// Tests for safe_generate_library

#include <memory>
#include <vector>

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include "Molecule_Tools/safe_generate_lib.h"

namespace {

using safe_generate::BondsOk;
using safe_generate::SafeFragment;

TEST(TestBondsOk, Test1) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("N#[1C][1CH]1[1CH]([1NH][1CH3])[1CH]([1S][1CH2][1CH]2NC3C(N2)CCCC3)[1CH]([1CH]2CCCCC2)C=C1"));
  EXPECT_TRUE(BondsOk(m));
}

struct SmilesResult {
  IWString smiles;
  int result;
};

class TestBondsOk: public testing::TestWithParam<SmilesResult> {
  protected:
    Molecule _m;
};
TEST_P(TestBondsOk, Tests) {
  auto params = GetParam();
  ASSERT_TRUE(_m.build_from_smiles(params.smiles));
  EXPECT_EQ(BondsOk(_m), params.result) << params.smiles;
}
INSTANTIATE_TEST_SUITE_P(TestBondsOk, TestBondsOk, testing::Values(
  SmilesResult{"[1Cl]-[1CH3]", 0},
  SmilesResult{"[1Br]-[1CH3]", 0},
  SmilesResult{"[1I]-[1CH3]", 0},
  SmilesResult{"[1F]-[1CH3]", 1},
  SmilesResult{"[1F]-[1c]1ccccc1", 1},
  SmilesResult{"[1Cl]-[1c]1ccccc1", 1},
  SmilesResult{"[1Br]-[1c]1ccccc1", 1},
  SmilesResult{"[1I]-[1c]1ccccc1", 1},
  SmilesResult{"C[1NH][1F]", 0},
  SmilesResult{"C[1NH][1Cl]", 0},
  SmilesResult{"C[1NH][1Br]", 0},
  SmilesResult{"C[1NH][1I]", 0},
  SmilesResult{"C[1O][1F]", 0},
  SmilesResult{"C[1O][1Cl]", 0},
  SmilesResult{"C[1O][1Br]", 0},
  SmilesResult{"C[1O][1I]", 0},
  SmilesResult{"C[1O]-[1O]C", 0},
  SmilesResult{"C[1NH]-[1NH]C", 0},
  SmilesResult{"C[1S]-[1S]C", 0},
  SmilesResult{"C[1S]-[1CH2]C", 1},
  SmilesResult{"C[1S](=O)-[1NH]C", 1},
  SmilesResult{"C[1S][1NH]C", 0},
  SmilesResult{"C[1S]-[1P](=O)OC", 0},
  SmilesResult{"C[1O][1O]C", 0},
  // In a ring is not checked
  SmilesResult{"C1[1O][1O]C1", 1},
  SmilesResult{"C[1NH][1NH]C", 0},
  SmilesResult{"C1[1NH][1NH]C1", 1},
  SmilesResult{"N#[1C][1P]1(=O)O[1P](=O)([1OH])OC[1CH]([1OH])[1CH]([1CH2][1OH])O1", 1},
  SmilesResult{"[1Cl][1CH]1[1N]([1C]2=NO[1C]([1CH]3NCCCC3)([1CH3])O2)CCC1", 0}
));



TEST(TestBondsOk, Test2) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("N#CC1C(NC)C(SCC2NC3C(N2)CCCC3)C(C2CCCCC2)C=C1"));
  EXPECT_TRUE(BondsOk(m));
}

TEST(TestSameRingOpenings, Test1) {
  SafeFragment f1, f2;
  ASSERT_TRUE(f1.Build("CC[1N]%12CCC[1C]%13O"));
  EXPECT_EQ(f1.natoms(), 8);
  EXPECT_EQ(f1.nrings(), 0);
  ASSERT_TRUE(f2.Build("[1O]%17C[1N]%18O"));
  EXPECT_EQ(f2.natoms(), 4);
  IWString new_smiles;
  EXPECT_TRUE(f1.SameNumbers(f2, new_smiles));
  EXPECT_EQ(new_smiles, "[1O]%12C[1N]%13O");
}



TEST(TestAttachmentIsotope, SafeInputIgnoresOtherLabels) {
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build("[13CH3][7CH2]%10CC[7CH2]%11[15NH2]", 7));
  EXPECT_EQ(fragment.ncon(), 2);
  EXPECT_EQ(fragment.distance(), 3);
  EXPECT_EQ(fragment.mol().isotope(0), 13u);
  EXPECT_EQ(fragment.mol().isotope(5), 15u);

  SafeFragment legacy;
  ASSERT_TRUE(legacy.Build("[13CH3][7CH2]%10CC[7CH2]%11[15NH2]"));
  // SAFE labels identify the endpoints, even in legacy all-isotope mode.
  EXPECT_EQ(legacy.distance(), 3);
}

TEST(TestAttachmentIsotope, LibraryOnlyAddsConnectionsAtSelectedIsotope) {
  dicer_data::DicerFragment proto;
  proto.set_smi("[13CH3][7CH2]CC[7CH2][15NH2]");
  proto.set_par("labelled fragment");
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build(proto, 7));
  EXPECT_EQ(fragment.ncon(), 2);
  EXPECT_EQ(fragment.distance(), 3);
  EXPECT_EQ(fragment.smiles(), "[13CH3][7CH2]%11CC[7CH2]%12[15NH2]");

  SafeFragment legacy;
  ASSERT_TRUE(legacy.Build(proto));
  EXPECT_EQ(legacy.ncon(), 4);
  EXPECT_EQ(legacy.distance(), 1);
}

TEST(TestAttachmentIsotope, MatchWholeNumber) {
  dicer_data::DicerFragment proto;
  proto.set_smi("[13CH3][1CH2][15NH2]");
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build(proto, 1));
  EXPECT_EQ(fragment.ncon(), 1);
  EXPECT_EQ(fragment.distance(), 0);
  EXPECT_EQ(fragment.smiles(), "[13CH3][1CH2]%11[15NH2]");
}

TEST(TestAttachmentIsotope, RejectMissingMarker) {
  SafeFragment safe;
  EXPECT_FALSE(safe.Build("[13CH3][1CH2]%10C", 7));
  dicer_data::DicerFragment proto;
  proto.set_smi("[13CH3][1CH2]C");
  SafeFragment library;
  EXPECT_FALSE(library.Build(proto, 7));
}

TEST(TestAttachmentIsotope, BondChecksOnlySelectedLabels) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("[13NH2][15NH2]"));
  EXPECT_FALSE(BondsOk(m));
  EXPECT_TRUE(BondsOk(m, 7));
  ASSERT_TRUE(m.build_from_smiles("[7NH2][15NH2]"));
  EXPECT_TRUE(BondsOk(m, 7));
  ASSERT_TRUE(m.build_from_smiles("[7NH2][7NH2]"));
  EXPECT_FALSE(BondsOk(m, 7));
}

TEST(TestAttachmentIsotope, RemoveOnlyAttachmentLabels) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("[13CH3][7CH2][2CH2][15NH2]"));
  safe_generate::RemoveAttachmentIsotopes(m, 7);
  EXPECT_EQ(m.isotope(0), 13u);
  EXPECT_EQ(m.isotope(1), 0u);
  EXPECT_EQ(m.isotope(2), 2u);
  EXPECT_EQ(m.isotope(3), 15u);
  safe_generate::RemoveAttachmentIsotopes(m, 0);
  EXPECT_EQ(m.number_isotopic_atoms(), 0);
}

TEST(TestFragmentMetadata, LibraryRingCountAndSize) {
  dicer_data::DicerFragment proto;
  proto.set_smi("[7CH]1CC1");
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build(proto, 7));
  EXPECT_EQ(fragment.nrings(), 1);
  EXPECT_EQ(fragment.largest_ring_size(), 3);
}

TEST(TestSafeRingNumbers, RejectsInternalTwoDigitRings) {
  SafeFragment source;
  EXPECT_FALSE(source.Build("[7CH]%10%12CCCCC%10", 7));
  dicer_data::DicerFragment proto;
  proto.set_smi("[7CH]%11CCCCC%11");
  SafeFragment replacement;
  EXPECT_FALSE(replacement.Build(proto, 7));
}

TEST(TestSafeRingNumbers, RejectsMalformedLabels) {
  for (const char* smiles : {"[1C]%", "[1C]%1", "[1C]%1x"}) {
    SafeFragment fragment;
    EXPECT_FALSE(fragment.Build(smiles, 1)) << smiles;
  }
}

TEST(TestSafeRingNumbers, RejectsConnectionCountMismatch) {
  SafeFragment source, replacement;
  ASSERT_TRUE(source.Build("[7CH2]%10C[7CH2]%12", 7));
  ASSERT_TRUE(replacement.Build("[7CH2]%11C", 7));
  IWString smiles;
  EXPECT_FALSE(source.SameNumbers(replacement, smiles));
}

TEST(TestSafeHydrogens, OutputRepresentsValidatedMolecule) {
  // Library fragments may be hydrogen-saturated before their SAFE bonds form.
  // Also cover missing H counts, aromatic NH, explicit hydrogen atoms, charged
  // atoms, atom maps, halogens, tetrahedral chirality and internal ring labels.
  for (const char* input : {
      "[1CH3]%10.[1NH2]%10CC",
      "[1CH4]%10.[1CH2]%10CC",
      "[1C]%10.[1C]%10CC",
      "[1CH3]%10.[1N]%10(C)C",
      "[1CH3]%10.[1CH3]%11.[1OH2]%10%11",
      "[1CH3]%10.[1CH2]%10c1cc[nH]c1",
      "[2H][1CH3]%10.[1NH2]%10CC",
      "[1CH3]%10.[1NH3+:17]%10CC",
      "[1CH3]%10.[1N+:17]%10(C)(C)C",
      "[1CH3]%10.[1CH2]%10C(Cl)Br",
      "[1CH3]%10.[1C@H]%10(F)Cl",
      "[1CH3]%10.[1CH]%101CC1"}) {
    SCOPED_TRACE(input);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(input));
    for (int i = 0; i < m.natoms(); ++i) {
      m.unset_all_implicit_hydrogen_information(i);
      m.set_implicit_hydrogens_known(i, 0);
    }
    ASSERT_TRUE(m.valence_ok());
    IWString repaired;
    ASSERT_TRUE(safe_generate::UpdateSafeSmilesHydrogens(m, IWString(input), repaired));
    Molecule roundtrip;
    ASSERT_TRUE(roundtrip.build_from_smiles(repaired));
    EXPECT_TRUE(roundtrip.valence_ok()) << repaired;
    EXPECT_EQ(roundtrip.unique_smiles(), m.unique_smiles()) << repaired;
    EXPECT_TRUE(repaired.contains("%10"));
    EXPECT_TRUE(repaired.contains('.'));
  }
}

TEST(TestSafeHydrogens, PreservesIsotopesFromSafeText) {
  const IWString smiles("[13CH3]%10.[7NH2]%10CC");
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles(smiles));
  for (int i = 0; i < m.natoms(); ++i) {
    m.unset_all_implicit_hydrogen_information(i);
    m.set_implicit_hydrogens_known(i, 0);
  }
  safe_generate::RemoveAttachmentIsotopes(m, 7);
  IWString repaired;
  ASSERT_TRUE(safe_generate::UpdateSafeSmilesHydrogens(m, smiles, repaired));
  EXPECT_EQ(repaired, "[13CH3]%10.[7NH]%10CC");
}

TEST(TestFragmentMetadata, RebuildSafeFragmentReplacesMetadata) {
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build("[7CH]%101CC[7CH]%12CC1", 7));
  EXPECT_EQ(fragment.ncon(), 2);
  EXPECT_EQ(fragment.distance(), 3);
  EXPECT_EQ(fragment.largest_ring_size(), 6);
  fragment.set_name("old name");
  fragment.set_ok_to_select(0);

  ASSERT_TRUE(fragment.Build("[1NH2]%13", 1));
  EXPECT_EQ(fragment.natoms(), 1);
  EXPECT_EQ(fragment.ncon(), 1);
  EXPECT_EQ(fragment.distance(), 0);
  EXPECT_EQ(fragment.nrings(), 0);
  EXPECT_EQ(fragment.largest_ring_size(), 0);
  EXPECT_TRUE(fragment.ok_to_select());
  EXPECT_TRUE(fragment.name().empty());
  SafeFragment replacement;
  ASSERT_TRUE(replacement.Build("[1OH]%14", 1));
  IWString smiles;
  ASSERT_TRUE(fragment.SameNumbers(replacement, smiles));
  EXPECT_EQ(smiles, "[1OH]%13");
}

TEST(TestFragmentMetadata, RebuildLibraryFragmentReplacesMetadata) {
  dicer_data::DicerFragment proto;
  proto.set_smi("[7CH]1CC[7CH]CC1");
  proto.set_par("ring");
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build(proto, 7));
  EXPECT_EQ(fragment.ncon(), 2);
  EXPECT_EQ(fragment.distance(), 3);
  EXPECT_EQ(fragment.largest_ring_size(), 6);
  fragment.set_ok_to_select(0);

  proto.set_smi("[1NH2]");
  proto.set_par("amine");
  ASSERT_TRUE(fragment.Build(proto, 1));
  EXPECT_EQ(fragment.ncon(), 1);
  EXPECT_EQ(fragment.natoms(), 1);
  EXPECT_EQ(fragment.nrings(), 0);
  EXPECT_EQ(fragment.largest_ring_size(), 0);
  EXPECT_EQ(fragment.distance(), 0);
  EXPECT_TRUE(fragment.ok_to_select());
  EXPECT_EQ(fragment.name(), "amine");
  EXPECT_EQ(fragment.smiles(), "[1NH2]%11");

  SafeFragment fresh;
  ASSERT_TRUE(fresh.Build(proto, 1));
  EXPECT_EQ(fragment.FormulaDifference(fresh), 0u);
  IWString smiles;
  ASSERT_TRUE(fragment.SameNumbers(fresh, smiles));
  EXPECT_EQ(smiles, fresh.smiles());
}

TEST(TestFragmentMetadata, RebuildAfterFailedBuildAndBetweenFormats) {
  SafeFragment fragment;
  EXPECT_FALSE(fragment.Build("[1C]%15%1", 1));
  dicer_data::DicerFragment proto;
  proto.set_smi("[1OH]");
  ASSERT_TRUE(fragment.Build(proto, 1));
  EXPECT_EQ(fragment.ncon(), 1);
  ASSERT_TRUE(fragment.Build("[1NH2]%19", 1));
  SafeFragment replacement;
  ASSERT_TRUE(replacement.Build(proto, 1));
  IWString smiles;
  ASSERT_TRUE(fragment.SameNumbers(replacement, smiles));
  EXPECT_EQ(smiles, "[1OH]%19");
}

TEST(TestFragmentMetadata, RejectsDisconnectedFragments) {
  SafeFragment fragment;
  EXPECT_FALSE(fragment.Build("[1NH2]%10.CC", 1));
  dicer_data::DicerFragment proto;
  proto.set_smi("[1NH2].CC");
  EXPECT_FALSE(fragment.Build(proto, 1));
  // A failed build does not prevent a subsequent successful rebuild.
  proto.set_smi("[1NH]CC");
  ASSERT_TRUE(fragment.Build(proto, 1));
  EXPECT_EQ(fragment.ncon(), 1);
}

TEST(TestAttachmentCounts, MultipleConnectionsAtOneAtom) {
  SafeFragment source;
  ASSERT_TRUE(source.Build("[7O]%10%12", 7));
  EXPECT_EQ(source.ncon(), 2);
  EXPECT_EQ(source.distance(), 0);

  dicer_data::DicerFragment proto;
  proto.set_smi("[7NH3]");
  auto* ac = proto.add_ac();
  ac->set_atom(0);
  ac->set_count(2);
  SafeFragment replacement;
  ASSERT_TRUE(replacement.Build(proto, 7));
  EXPECT_EQ(replacement.ncon(), 2);
  EXPECT_EQ(replacement.distance(), 0);
  EXPECT_EQ(replacement.smiles(), "[7NH3]%11%12");
  IWString smiles;
  ASSERT_TRUE(source.SameNumbers(replacement, smiles));
  EXPECT_EQ(smiles, "[7NH3]%10%12");

  // Old libraries retain their one-connection-per-labelled-atom meaning.
  proto.clear_ac();
  ASSERT_TRUE(replacement.Build(proto, 7));
  EXPECT_EQ(replacement.ncon(), 1);
  EXPECT_EQ(replacement.smiles(), "[7NH3]%11");
}

TEST(TestAttachmentCounts, CountsUseSmilesOrderNotRecordOrder) {
  dicer_data::DicerFragment proto;
  proto.set_smi("Cl[7CH2]CC[7CH2][13CH3]");
  auto* ac = proto.add_ac();
  ac->set_atom(4);
  ac->set_count(1);
  ac = proto.add_ac();
  ac->set_atom(1);
  ac->set_count(1);
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build(proto, 7));
  EXPECT_EQ(fragment.ncon(), 2);
  EXPECT_EQ(fragment.distance(), 3);
  EXPECT_EQ(fragment.smiles(), "Cl[7CH2]%11CC[7CH2]%12[13CH3]");
  proto.mutable_ac(1)->set_count(2);
  ASSERT_TRUE(fragment.Build(proto, 7));
  EXPECT_EQ(fragment.ncon(), 3);
  EXPECT_EQ(fragment.distance(), 0);
  EXPECT_EQ(fragment.smiles(), "Cl[7CH2]%11%12CC[7CH2]%13[13CH3]");
}

TEST(TestAttachmentCounts, RejectInvalidMetadata) {
  for (const auto& [atom, count] : {std::pair<uint32_t, uint32_t>{0, 0},
                                  {2, 1}, {1, 1}, {0, 90}, {0, 4294967295u}}) {
    dicer_data::DicerFragment proto;
    proto.set_smi("[7NH2][13CH3]");
    auto* ac = proto.add_ac();
    ac->set_atom(atom);
    ac->set_count(count);
    SafeFragment fragment;
    EXPECT_FALSE(fragment.Build(proto, 7)) << atom << ' ' << count;
  }
  dicer_data::DicerFragment proto;
  proto.set_smi("[7CH3][7CH3]");
  auto* ac = proto.add_ac();
  ac->set_count(1);
  ac = proto.add_ac();
  ac->set_count(1);
  SafeFragment fragment;
  EXPECT_FALSE(fragment.Build(proto, 7));  // Duplicate atom.
  proto.mutable_ac(0)->set_count(89);
  proto.mutable_ac(1)->set_atom(1);
  EXPECT_FALSE(fragment.Build(proto, 7));  // Total exceeds available labels.
}

TEST(TestNewBonds, OnlyTheReplacementBoundaryIsChecked) {
  struct Case {
    const char* smiles;
    int first;
    int natoms;
    bool expected;
  };
  for (const Case& c : std::vector<Case>{
      {"[7NH2][7NH][7CH2][7CH3]", 3, 1, true}, // Unchanged labelled N-N.
      {"CNOC", 3, 1, true},                    // Unchanged N-O.
      {"CNNC", 1, 2, true},                    // Internal library N-N.
      {"CNNC", 0, 2, false},                   // Newly formed N-N.
      {"CNOC", 0, 2, false},                   // Newly formed N-O.
      {"COOC", 0, 2, false},                   // Newly formed O-O.
      {"CS(=O)(=O)NC", 4, 2, true},            // New sulfonamide S-N.
      {"CSNC", 2, 2, false},                   // New S-N without S=O.
      {"COP(=O)(O)O", 0, 2, true},             // New phosphate O-P.
      {"FCCN", 3, 1, true},                    // Unchanged alkyl fluoride.
      {"CF", 1, 1, true},                      // New C-F is allowed.
      {"CCl", 1, 1, false},                    // New alkyl chloride.
      {"Clc1ccccc1", 0, 1, true}}) {           // New aryl chloride.
    SCOPED_TRACE(c.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(c.smiles));
    EXPECT_EQ(safe_generate::NewBondsOk(m, c.first, c.natoms), c.expected);
  }
}

TEST(TestAttachmentCounts, LabelsAfterBranchesReferToTheBranchAnchor) {
  SafeFragment fragment;
  ASSERT_TRUE(fragment.Build("C[7S](=O)(=O)%10", 7));
  EXPECT_EQ(fragment.ncon(), 1);
  ASSERT_TRUE(fragment.Build("C[7C](O)([7CH2]%11)%10", 7));
  EXPECT_EQ(fragment.ncon(), 2);
  EXPECT_EQ(fragment.distance(), 1);
}

TEST(TestFragmentIndex, InclusiveRangesPreserveEveryEligibleEntry) {
  std::vector<std::unique_ptr<SafeFragment>> owners;
  for (const char* smiles : {"[7NH2]", "[7OH]", "[7NH]CC", "[7CH2]CC",
                             "[7CH2]CCCC", "[7CH2]C[7CH2]"}) {
    dicer_data::DicerFragment proto;
    proto.set_smi(smiles);
    auto fragment = std::make_unique<SafeFragment>();
    ASSERT_TRUE(fragment->Build(proto, 7));
    owners.push_back(std::move(fragment));
  }
  safe_generate::FragmentIndex index;
  // Deliberately interleave connection counts and atom-count buckets.
  index.Build({owners[4].get(), owners[1].get(), owners[5].get(), owners[2].get(),
               owners[0].get(), owners[3].get()});
  const auto all = index.Candidates(1, 1, 5);
  EXPECT_THAT(all, testing::UnorderedElementsAre(owners[0].get(), owners[1].get(),
              owners[2].get(), owners[3].get(), owners[4].get()));
  EXPECT_THAT(index.Candidates(1, 3, 3),
              testing::UnorderedElementsAre(owners[2].get(), owners[3].get()));
  EXPECT_THAT(index.Candidates(1, 2, 4),
              testing::UnorderedElementsAre(owners[2].get(), owners[3].get()));
  EXPECT_EQ(index.Candidates(1, 1, 3).size(), 4u);
  EXPECT_THAT(index.Candidates(2, 1, 5), testing::ElementsAre(owners[5].get()));
  EXPECT_TRUE(index.Candidates(1, 2, 2).empty());
  EXPECT_TRUE(index.Candidates(1, 6, 100).empty());
  EXPECT_TRUE(index.Candidates(1, 0, 0).empty());
  EXPECT_TRUE(index.Candidates(1, 5, 1).empty());
  EXPECT_TRUE(index.Candidates(0, 1, 5).empty());
  EXPECT_TRUE(index.Candidates(-1, 1, 5).empty());
  EXPECT_TRUE(index.Candidates(100, 1, 5).empty());

  index.Build({});
  EXPECT_TRUE(index.Candidates(1, 1, 5).empty());
  index.Build({owners[5].get()});
  EXPECT_TRUE(index.Candidates(1, 1, 5).empty());
  EXPECT_THAT(index.Candidates(2, 3, 3), testing::ElementsAre(owners[5].get()));
}

}  // namespace
