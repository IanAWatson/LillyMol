// Tester for minor_changes

#include <limits>
#include <string>
#include <vector>

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "google/protobuf/text_format.h"

#include "Molecule_Tools/minor_changes.h"

namespace {

using namespace google::protobuf;
using testing::UnorderedElementsAreArray;

class TestMinorChanges : public testing::Test {
  protected:
    minor_changes::Options _options;

    std::string _string_proto;

    Molecule _m;

    minor_changes_data::MinorChangesData _proto;

    resizable_array_p<Molecule> _results;
};

TEST_F(TestMinorChanges, TestNotActivated) {
  ASSERT_TRUE(_m.build_from_smiles("CCC"));

  EXPECT_GT(_options.Process(_m, _results), 0);
}

TEST_F(TestMinorChanges, TestSingleToDouble_1) {
  ASSERT_TRUE(_m.build_from_smiles("CCC"));

  _string_proto = R"pb(
    single_to_double_bond: true
)pb";

  ASSERT_TRUE(TextFormat::ParseFromString(_string_proto, &_proto));

  _options.SetConfig(_proto);

  EXPECT_EQ(_options.Process(_m, _results), 1);

  EXPECT_EQ(_results.size(), 1u);

  EXPECT_EQ(_results[0]->smiles(), "C=CC");
}

TEST_F(TestMinorChanges, TestDoubleTosingle_1) {
  ASSERT_TRUE(_m.build_from_smiles("CC=C"));

  _string_proto = R"pb(
    double_to_single_bond: true
)pb";

  ASSERT_TRUE(TextFormat::ParseFromString(_string_proto, &_proto));

  _options.SetConfig(_proto);

  EXPECT_EQ(_options.Process(_m, _results), 1);

  ASSERT_EQ(_results.size(), 1u);

  EXPECT_EQ(_results[0]->smiles(), "CCC");
}

TEST_F(TestMinorChanges, TestNoProcessAmide) {
  ASSERT_TRUE(_m.build_from_smiles("CC(=O)N"));

  _string_proto = R"pb(
    double_to_single_bond: true
)pb";

  ASSERT_TRUE(TextFormat::ParseFromString(_string_proto, &_proto));

  _options.SetConfig(_proto);

  EXPECT_EQ(_options.Process(_m, _results), 0);

  ASSERT_EQ(_results.size(), 0u);
}

TEST_F(TestMinorChanges, RemoveRequestedTwoAtomFragment) {
  ASSERT_TRUE(_m.build_from_smiles("CCCCCCCC"));
  _proto.add_remove_fragment(2);
  ASSERT_TRUE(_options.SetConfig(_proto));
  ASSERT_EQ(_options.Process(_m, _results), 1);
  ASSERT_EQ(_results.size(), 1u);
  EXPECT_EQ(_results[0]->natoms(), 6);
}

TEST_F(TestMinorChanges, MixedRemovalSizesAreAllConsidered) {
  ASSERT_TRUE(_m.build_from_smiles("CCCCCCCC"));
  _proto.add_remove_fragment(1);
  _proto.add_remove_fragment(2);
  ASSERT_TRUE(_options.SetConfig(_proto));
  ASSERT_EQ(_options.Process(_m, _results), 2);
  EXPECT_THAT(std::vector<int>({_results[0]->natoms(), _results[1]->natoms()}),
              UnorderedElementsAreArray(std::vector<int>({6, 7})));
}

TEST_F(TestMinorChanges, BothEndsOfTwoAtomMoleculeCanBeRemoved) {
  ASSERT_TRUE(_m.build_from_smiles("CO"));
  _proto.add_remove_fragment(1);
  ASSERT_TRUE(_options.SetConfig(_proto));
  ASSERT_EQ(_options.Process(_m, _results), 2);
  std::vector<IWString> smiles;
  for (Molecule* product : _results) {
    smiles.push_back(product->unique_smiles());
  }
  EXPECT_THAT(smiles, UnorderedElementsAreArray(std::vector<IWString>({"C", "O"})));
}

TEST_F(TestMinorChanges, CarbonToNitrogenIsIndependentOfAtomOrder) {
  _proto.set_change_carbon_to_nitrogen(true);
  std::vector<IWString> expected;
  for (const char* smi : {"C1CC1CCCC", "CCCCC1CC1"}) {
    minor_changes::Options generator;
    ASSERT_TRUE(generator.SetConfig(_proto));
    Molecule mol;
    ASSERT_TRUE(mol.build_from_smiles(smi));
    resizable_array_p<Molecule> results;
    ASSERT_EQ(generator.Process(mol, results), 4);
    std::vector<IWString> smiles;
    for (Molecule* product : results) {
      smiles.push_back(product->unique_smiles());
    }
    if (expected.empty()) {
      expected = smiles;
    } else {
      EXPECT_THAT(smiles, UnorderedElementsAreArray(expected));
    }
  }
}

TEST_F(TestMinorChanges, ConfigPositiveQueriesRestrictAtoms) {
  ASSERT_TRUE(_m.build_from_smiles("CCCCCCCC"));
  _proto.set_single_to_double_bond(true);
  _proto.add_only_process_query("SMARTS:[N]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 0);
  EXPECT_TRUE(_results.empty());
}

TEST_F(TestMinorChanges, ExclusionOnlyDoesNotDisableUnmatchedAtoms) {
  ASSERT_TRUE(_m.build_from_smiles("CCCCCCCC"));
  _proto.set_single_to_double_bond(true);
  _proto.add_do_not_process_query("SMARTS:[N]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 4);
}

TEST_F(TestMinorChanges, NegativeQueriesOverridePositiveQueries) {
  ASSERT_TRUE(_m.build_from_smiles("[1CH3]CC"));
  _proto.set_change_carbon_to_oxygen(true);
  _proto.add_only_process_query("SMARTS:[1]");
  _proto.add_do_not_process_query("SMARTS:[1]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 0);
  EXPECT_TRUE(_results.empty());
}

TEST_F(TestMinorChanges, InvalidConfigurationRemainsAnError) {
  ASSERT_TRUE(_m.build_from_smiles("CCCC"));
  _proto.add_only_process_query("SMARTS:[");
  EXPECT_FALSE(_options.SetConfig(_proto));
  EXPECT_LT(_options.Process(_m, _results), 0);
  EXPECT_LT(_options.Process(_m, _results), 0);
  EXPECT_TRUE(_results.empty());
}

TEST_F(TestMinorChanges, ProductLimitIsIntentionallySoft) {
  ASSERT_TRUE(_m.build_from_smiles("CCCCCCCC"));
  _proto.set_single_to_double_bond(true);
  _proto.set_max_variants(1);
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 4);
}

TEST_F(TestMinorChanges, BivalentInsertionAllowsCarbonNitrogenJoins) {
  ASSERT_TRUE(_m.build_from_smiles("CC"));
  _proto.set_insert_fragments(true);
  _proto.add_bivalent_fragment("[1NH2]C[1CH3]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_GT(_options.Process(_m, _results), 0);
  for (Molecule* product : _results) {
    EXPECT_EQ(product->natoms(), 5);
    EXPECT_TRUE(product->valence_ok());
  }
}

TEST_F(TestMinorChanges, BivalentInsertionStillRejectsNitrogenNitrogenJoins) {
  ASSERT_TRUE(_m.build_from_smiles("NN"));
  _proto.set_insert_fragments(true);
  _proto.add_bivalent_fragment("[1NH2]C[1CH3]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 0);
}

TEST_F(TestMinorChanges, InnerReplacementPreservesProtectedPathAtoms) {
  ASSERT_TRUE(_m.build_from_smiles("C[5CH2]CCCC"));
  _proto.set_replace_inner_fragments(true);
  _proto.add_bivalent_fragment("[1NH3]");
  _proto.add_do_not_process_query("SMARTS:[5]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  ASSERT_GT(_options.Process(_m, _results), 0);
  for (Molecule* product : _results) {
    int labelled_atoms = 0;
    for (int i = 0; i < product->natoms(); ++i) {
      labelled_atoms += product->isotope(i) == 5;
    }
    EXPECT_EQ(labelled_atoms, 1);
  }
}

TEST_F(TestMinorChanges, FusedRingRemovalRespectsAtomRestrictions) {
  ASSERT_TRUE(_m.build_from_smiles("Cc1ccc2ccccc2c1"));
  _proto.set_remove_fused_aromatics(true);
  _proto.add_only_process_query("SMARTS:[CR0]");
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 0);
}

TEST_F(TestMinorChanges, CanRemoveUnsubstitutedPartnerOfHeavilySubstitutedRing) {
  ASSERT_TRUE(_m.build_from_smiles("c1(C)c(C)c(C)c2ccccc2c1"));
  _proto.set_remove_fused_aromatics(true);
  ASSERT_TRUE(_options.SetConfig(_proto));
  ASSERT_EQ(_options.Process(_m, _results), 1);
  EXPECT_EQ(_results[0]->natoms(), 9);
  EXPECT_EQ(_results[0]->nrings(), 1);
}

TEST_F(TestMinorChanges, LargeUnsignedRemovalSizeCannotIndexBeforeArray) {
  ASSERT_TRUE(_m.build_from_smiles("CCCC"));
  _proto.add_remove_fragment(std::numeric_limits<uint32_t>::max());
  ASSERT_TRUE(_options.SetConfig(_proto));
  EXPECT_EQ(_options.Process(_m, _results), 0);
  EXPECT_TRUE(_results.empty());
}

TEST_F(TestMinorChanges, NonpersistentCacheClearsForEachParent) {
  minor_changes::Options generator(false);
  _proto.set_single_to_double_bond(true);
  ASSERT_TRUE(generator.SetConfig(_proto));
  ASSERT_TRUE(_m.build_from_smiles("CCC"));
  for (int i = 0; i < 2; ++i) {
    resizable_array_p<Molecule> products;
    EXPECT_EQ(generator.Process(_m, products), 1);
    EXPECT_EQ(generator.MoleculeCacheSize(), 2u);
  }
  generator.ClearMoleculeCache();
  EXPECT_EQ(generator.MoleculeCacheSize(), 0u);
}

TEST_F(TestMinorChanges, PersistentCacheIsTheCppDefault) {
  _proto.set_single_to_double_bond(true);
  ASSERT_TRUE(_options.SetConfig(_proto));
  ASSERT_TRUE(_m.build_from_smiles("CCC"));
  EXPECT_TRUE(_options.remember_products());
  EXPECT_EQ(_options.Process(_m, _results), 1);
  resizable_array_p<Molecule> second;
  EXPECT_EQ(_options.Process(_m, second), 0);
  EXPECT_TRUE(second.empty());
  _options.ClearMoleculeCache();
  EXPECT_EQ(_options.Process(_m, second), 1);
}

struct InputData {
  IWString smiles;
  std::string proto;
  std::vector<IWString> expected;
};

class TestMinorChangesP: public testing::TestWithParam<InputData> {
  protected:
    minor_changes::Options _options;

    std::string _string_proto;

    Molecule _mol;

    minor_changes_data::MinorChangesData _proto;

    resizable_array_p<Molecule> _results;
};
TEST_P(TestMinorChangesP, Tests) {
  const auto params = GetParam();
  ASSERT_TRUE(_mol.build_from_smiles(params.smiles));
  ASSERT_TRUE(TextFormat::ParseFromString(params.proto, &_proto));
  // std::cerr << "Starting with " << params.smiles << '\n';
  _options.SetConfig(_proto);
  EXPECT_EQ(_options.Process(_mol, _results), static_cast<int>(params.expected.size())) << params.smiles 
        << " proto " << params.proto;
  if (params.expected.empty()) {
    return;
  }

  std::vector<IWString> smiles;
  for (Molecule* m : _results) {
    smiles.push_back(m->unique_smiles());
    // std::cerr << "Added " << m->unique_smiles() << '\n';
  }

  EXPECT_EQ(smiles.size(), params.expected.size());

  EXPECT_THAT(smiles, UnorderedElementsAreArray(params.expected));
}
INSTANTIATE_TEST_SUITE_P(TestMinorChangesP, TestMinorChangesP, testing::Values(
  // Do not lower a double bond in an amide. #0
  InputData{"CC(=O)N", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // Do not lower a double bond in a sulfonamide. #1
  InputData{"CS(=O)(=O)N", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // Do not lower a double bond in a nitro. #2
  InputData{"CN(=O)(=O)C", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // Do not lower a double bond in a sulphone. #3
  InputData{"CS(=O)(=O)C", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // Something with no double bonds should be unchanged. #4
  InputData{"CCC", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // Triple bonds always get lowered. #5
  InputData{"CC#C", R"pb(
    double_to_single_bond: true
)pb",
    {"C=CC"}},

  // Triple bonds always get lowered. #6
  InputData{"CC#N", R"pb(
    double_to_single_bond: true
)pb",
    {"N=CC"}},

  // Do not lower an amidine. #7
  InputData{"CC(=N)N", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // unspiro. #8
  InputData{"C1CC12CC2", R"pb(
    unspiro: true
)pb",
    {"C1CC1C1CC1"}},

  // make three ring OK. #9
  InputData{"CCCC", R"pb(
    make_three_membered_rings: true
)pb",
    {"CC1CC1"}},

  // No three membered rings with heteroatoms. #10
  InputData{"COCC", R"pb(
    make_three_membered_rings: true
)pb",
    {}},

  // Change carbon to Nitrogen, heteratom prevents. #11
  InputData{"COCC", R"pb(
    change_carbon_to_nitrogen: true
)pb",
    {}},

  // Change carbon to Nitrogen. #12
  InputData{"CCCC", R"pb(
    change_carbon_to_nitrogen: true
)pb",
    {"NCCC", "CCNC"}},

  // Change carbon to Nitrogen, not in a ring. #13
  InputData{"C1CC1", R"pb(
    change_carbon_to_nitrogen: true
)pb",
    {}},

  // Change carbon to Nitrogen, aromatic ring. #14
  InputData{"C1=CC=CC=C1", R"pb(
    change_carbon_to_nitrogen: true
)pb",
    {"[n]1ccccc1"}},

  // Change carbon to Nitrogen, aromatic ring, but not 3 connected. #15
  InputData{"C1=CC=CC=C1C", R"pb(
    change_carbon_to_nitrogen: true
)pb",
    {"Cc1[n]cccc1", "Cc1ccc[n]c1", "Cc1cc[n]cc1", "Nc1ccccc1"}},

  // Change carbon to Oxygen. #16
  InputData{"CC", R"pb(
    change_carbon_to_oxygen: true
)pb",
    {"OC"}},

  // Change carbon to Oxygen, heteroatom inhibits. #17
  InputData{"CNC", R"pb(
    change_carbon_to_oxygen: true
)pb",
    {}},

  // Change carbon to Oxygen, beta heteroatom inhibits. #18
  InputData{"CCN", R"pb(
    change_carbon_to_oxygen: true
)pb",
    {}},

  // Change carbon to Oxygen, two connected only. #19
  InputData{"CC(C)C", R"pb(
    change_carbon_to_oxygen: true
)pb",
    {"OC(C)C"}},

  // Change Nitrogen to Carbon. #20
  InputData{"NC", R"pb(
    change_nitrogen_to_carbon: true
)pb",
    {"CC"}},

  // Change Nitrogen to Carbon. Quats neutralised #21
  InputData{"C[N+](C)(C)C", R"pb(
    change_nitrogen_to_carbon: true
)pb",
    {"CC(C)(C)C"}},

  // Change Nitrogen to Carbon. Avoid exocyclic to arom #22
  InputData{"N=C1NC=CC=C1", R"pb(
    change_nitrogen_to_carbon: true
)pb",
    {}},

  // Insert CH2. #23
  InputData{"CC", R"pb(
    insert_ch2: true
)pb",
    {"CCC"}},

  // Remove CH2. #24
  InputData{"CCC", R"pb(
    remove_ch2: true
)pb",
    {"CC"}},

  // Remove CH2. Heteratoms inhibit. #25
  InputData{"NCN", R"pb(
    remove_ch2: true
)pb",
    {}},

  // Remove CH2. Ring membership inhibits. #26
  InputData{"C1CCC1", R"pb(
    remove_ch2: true
)pb",
    {}},

  // Destroy aromatic rings. not aromatic #27
  InputData{"C1CCC1", R"pb(
    destroy_aromatic_rings: true
)pb",
    {}},

  // Destroy aromatic rings. works #28
  InputData{"c1ncccc1", R"pb(
    destroy_aromatic_rings: true
)pb",
    {"N1CCCCC1"}},

  // Destroy aromatic rings. each ring separately #29
  InputData{"c1cccc2ncnc12", R"pb(
    destroy_aromatic_rings: true
)pb",
    {"C1Nc2ccccc2N1", "N1=CNC2C1CCCC2"}},

  // Destroy aromatic ring systems. isolated ring #30
  InputData{"c1ncccc1", R"pb(
    destroy_aromatic_ring_systems: true
)pb",
    {"N1CCCCC1"}},

  // Destroy aromatic ring systems. benzimidazole #31
  InputData{"c1cccc2ncnc12", R"pb(
    destroy_aromatic_ring_systems: true
)pb",
    {"C1NC2CCCCC2N1"}},

  // Swap adjacent atoms. parent not regenerated #32
  InputData{"CC", R"pb(
    swap_adjacent_atoms: true
)pb",
    {}},

  // Swap adjacent atoms. same not regenerated #33
  InputData{"CCC", R"pb(
    swap_adjacent_atoms: true
)pb",
    {}},

  // Swap adjacent atoms. works terminal atom #34
  InputData{"COC", R"pb(
    swap_adjacent_atoms: true
)pb",
    {"OCC"}},

  // Swap adjacent atoms. works internal atom, no adj heteroatoms #35
  InputData{"COCN", R"pb(
    swap_adjacent_atoms: true
)pb",
    {"OCCN"}},

  // single_to_double_bond. do not change 5 valent N #36
  InputData{"N1(=C(C)CCC1(C)C)=O CHEMBL325242", R"pb(
    double_to_single_bond: true
)pb",
    {}},

  // destroy_aromatic_ring. neutralize charges #37
  InputData{"[N+]1(=C(C=C(SC)SC)C=CC=C1C)C", R"pb(
    destroy_aromatic_rings: true
)pb",
    {"CC1N(C)C(C=C(SC)SC)CCC1"}},

  // destroy_aromatic_ring_systems. neutralize charges #38
  InputData{"[N+]1(=C(C=C(SC)SC)C=CC=C1C)C", R"pb(
    destroy_aromatic_ring_systems: true
)pb",
    {"CC1N(C)C(C=C(SC)SC)CCC1"}},

  // destroy_aromatic_ring_systems. no process n=O groups #39
  InputData{"C1=CC2=N(=O)N=C(N(=C2C=C1)=O)NCC CHEMBL214041", R"pb(
    destroy_aromatic_rings: true
)pb",
    {"CCNc1[n][n](=O)c2c([n]1=O)CCCC2"}},

  // destroy_aromatic_ring_systems. keep charge in unchanged ring #40
  InputData{"C1=C[N+]2=C(N=C1)N(CCCC)[C@](O)(C1=CC=CC=C1)C2 CHEMBL1851918", R"pb(
    destroy_aromatic_rings: true
)pb",
    {"CCCCN1C2=[N+](CCCN2)C[C@@]1(O)c1ccccc1", "CCCCN1c2[n]ccc[n+]2C[C@@]1(O)C1CCCCC1"}},

  // destroy_aromatic_ring_systems. no change five valent N #41
  InputData{"N1=C(C2=CC=CC=C2)N=C2C(=N(=O)C3=C(N2C(C)C)C=CC=C3)C1=O", R"pb(
    destroy_aromatic_rings: true
)pb",
    {"O=c1[n]c([n]c2[n](C(C)C)c3c([n](=O)c12)cccc3)C1CCCCC1", "O=c1[n]c([n]c2[n](C(C)C)c3c([n](=O)c12)CCCC3)c1ccccc1", "O=C1NC(NC2N(C(C)C)c3c(N(=O)=C12)cccc3)c1ccccc1"}},

  // make_three_membered_rings. complex existing 3 membered ring #42
  InputData{"C12C3C(CC(C1)CC3)CCC2", R"pb(
    make_three_membered_rings: true
)pb",
    {"C1CC23C4CCC(C2)CC34C1", "C1CC2CC34CCC2C3(C1)C4", "C1CC2C3C4CC(CC34C1)C2",
     "C1C2CC34CC3CC1C4CC2", "C1CC2C3C4CCC23C(C4)C1", "C1CC2C34CC3C(C2)CC4C1",
     "C1C2CC3C4(C1)C(CC3)C4C2", "C1CC2C3CCC4C2C4C3C1", "C1CC2CC3C4C3CC2C4C1",
     "C1C2C3C4C(CC2)C4C1CC3", "C1CC2C3C4CC4(C2)CC3C1", "C1C2C3C4CCC(C3)CC4C12"}},

  // add_fragments. simple case #43
  InputData{"CC", R"pb(
    add_fragments: true
    fragment: "S"
)pb",
    {"SCC"}},

  // add_fragments. with atom typing matches #44
  InputData{"CC", R"pb(
    add_fragments: true
    fragment: "[3001SH2]"
    atype: "UST:AY"
)pb",
    {"[3001SH]CC"}},

  // insert_fragments. fails because not enough H on S #44
  InputData{"CC", R"pb(
    insert_fragments: true
    bivalent_fragment: "[3001SH2]C"
    atype: "UST:AY"
)pb",
    {}},

  // insert_fragments. works #45
  InputData{"CC", R"pb(
    insert_fragments: true
    bivalent_fragment: "[3001CH3]S"
    atype: "UST:AY"
)pb",
    {"S[3001CH](C)C"}},

  // insert_fragments. works 1 atom inserted #46
  InputData{"CCC", R"pb(
    replace_inner_fragments: true
    bivalent_fragment: "[3001CH3]S"
    atype: "UST:AY"
)pb",
    {"S[3001CH](C)C"}},

  // insert_fragments. works 2 atoms inserted #47
  InputData{"CCCCO", R"pb(
    replace_inner_fragments: true
    bivalent_fragment: "[3001CH3](S)[3001CH3]N"
    atype: "UST:AY"
)pb",
    {"S[3001CH](C)[3001CH](N)CO", "S[3001CH](CO)[3001CH](N)C"}},

  // replace_terminal_fragments. #48
  InputData{"CCCCO", R"pb(
    replace_terminal_fragments: true
    fragment: "CCN"
    atype: "UST:AY"
)pb",
    {"OCCCCCN", "OCCCCN", "NCCCCC", "NCCCCCC"}},

  // remove_fragment. #49
  InputData{"CCCCO", R"pb(
    remove_fragment: [1, 2]
)pb",
    {"OCCC", "CCCC", "OCC", "CCC"}},

  // remove_fused_aromatics 1. #50
  InputData{"C1=CC=C2C(=C1C(N)=O)N=C(N2)C(C)(C)NC CHEMBL481081", R"pb(
    remove_fused_aromatics: true
)pb",
    {"O=C(N)c1cc(C(NC)(C)C)ccc1",
     "O=C(N)c1c(C(NC)(C)C)cccc1",
     "O=C(N)c1[nH]c([n]c1)C(NC)(C)C",
     "O=C(N)c1[n]c([nH]c1)C(NC)(C)C"}},

  // remove_fused_aromatics 2. #51
  InputData{"N1=CC=C(N=C1N)N1C(=NC2=C1C=C(Cl)C=C2)C CHEMBL2334592", R"pb(
    remove_fused_aromatics: true
)pb",
    {"Clc1cc(C)c(c2[n]c(N)[n]cc2)cc1",
     "Clc1cc(c(C)cc1)c1[n]c(N)[n]cc1",
     "Clc1[n]c(C)[n](c1)c1cc[n]c(N)[n]1",
     "Clc1c[n]c(C)[n]1c1cc[n]c(N)[n]1"}},

  // remove_fused_aromatics 2. #52
  InputData{"O=C1C2=CC=CN=C2C2=NC=CC=C12 CHEMBL1449639", R"pb(
    remove_fused_aromatics: true
)pb",
    {}},

  // remove_fused_aromatics 2. #52
  InputData{"C1=CC(=C2C(=C1C)C=CC=N2)S CHEMBL4084782", R"pb(
    remove_fused_aromatics: true
)pb",
    {"Sc1ccc[n]c1C",
     "Sc1[n]cccc1C",
     "Sc1ccc(C)cc1"}}
));

}  // namespace
