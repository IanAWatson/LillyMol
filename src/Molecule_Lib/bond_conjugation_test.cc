#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/bond.h"
#include "Molecule_Lib/bond_conjugation.h"
#include "Molecule_Lib/molecule.h"

namespace {

struct Example {
  const char* _smiles;
  std::vector<int> _expected;
};

class ConjugationExamples : public testing::TestWithParam<Example> {
 protected:
  void SetUp() override {
    set_global_aromaticity_type(Daylight);
  }
};

TEST_P(ConjugationExamples, BondListOrder) {
  const Example& example = GetParam();
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles(example._smiles));
  Molecule copy(mol);
  const IWString before = copy.unique_smiles();
  EXPECT_EQ(BondConjugation(mol), example._expected);
  EXPECT_EQ(BondConjugation(mol), example._expected);
  EXPECT_EQ(mol.unique_smiles(), before);
}

INSTANTIATE_TEST_SUITE_P(CommonChemistry, ConjugationExamples, testing::Values(
    Example{"CC", {0}},
    Example{"C=C", {0}},
    Example{"C#N", {0}},
    Example{"CC=O", {0, 0}},
    Example{"CC(=O)N", {0, 1, 1}},
    Example{"CC(=O)O", {0, 1, 1}},
    Example{"CC(=O)[O-]", {0, 1, 1}},
    Example{"C=CC=C", {1, 1, 1}},
    Example{"C=CCC=C", {0, 0, 0, 0}},
    Example{"C=CC#N", {1, 1, 1}},
    Example{"C=C=C", {1, 1}},
    Example{"C=C=O", {1, 1}},
    Example{"O=C=O", {1, 1}},
    Example{"CNN", {0, 0}},
    Example{"CNN=C(C)C", {0, 1, 1, 0, 0}},
    Example{"C[NH2+]N=C(C)C", {0, 0, 0, 0, 0}},
    Example{"CN(C)N=O", {0, 0, 1, 1}},
    Example{"NC#N", {1, 1}},
    Example{"CS(=O)(=O)N", {0, 0, 0, 0}},
    Example{"CS(=O)(=O)NC=O", {0, 0, 0, 0, 1, 1}},
    Example{"OP(=O)(O)O", {0, 0, 0, 0}},
    Example{"NC=S", {1, 1}},
    Example{"CN(=O)=O", {0, 1, 1}},
    Example{"C[N+](=O)[O-]", {0, 1, 1}},
    Example{"N[N+](=O)[O-]", {1, 1, 1}},
    Example{"NN(=O)=O", {1, 1, 1}},
    Example{"C=N(=O)C", {1, 1, 0}},
    Example{"C=[N+]([O-])C", {1, 1, 0}},
    Example{"O=N1=CC=CC=C1", {1, 1, 1, 1, 1, 1, 1}},
    Example{"[O-][n+]1ccccc1", {1, 1, 1, 1, 1, 1, 1}},
    Example{"CN(C)(C)=O", {0, 0, 0, 0}},
    Example{"C[N+](C)(C)[O-]", {0, 0, 0, 0}},
    Example{"C=CB(O)O", {0, 0, 0, 0}},
    Example{"C=CC.C=C", {0, 0, 0}},
    Example{"[H]NC=O", {0, 1, 1}},
    Example{"*C=C", {0, 0}}
));

TEST(BondConjugation, EmptyAndSingleAtom) {
  Molecule mol;
  EXPECT_TRUE(BondConjugation(mol).empty());
  ASSERT_TRUE(mol.build_from_smiles("C"));
  EXPECT_TRUE(BondConjugation(mol).empty());
}

TEST(BondConjugation, AromaticBondsAndAttachments) {
  const std::pair<const char*, bool> examples[] = {
      {"Nc1ccccc1", true}, {"Oc1ccccc1", true},
      {"[NH3+]c1ccccc1", false}, {"Cc1ccccc1", false},
      {"Sc1ccccc1", false}, {"[S-]c1ccccc1", true},
      {"Pc1ccccc1", false},
  };
  for (const auto& [smiles, attached] : examples) {
    SCOPED_TRACE(smiles);
    Molecule mol;
    ASSERT_TRUE(mol.build_from_smiles(smiles));
    const auto flags = BondConjugation(mol);
    ASSERT_EQ(flags.size(), static_cast<size_t>(mol.nedges()));
    for (int i = 0; i < mol.nedges(); ++i) {
      const Bond* bond = mol.bondi(i);
      EXPECT_EQ(flags[i], bond->is_aromatic() || attached);
    }
  }
}

TEST(BondConjugation, BiphenylLinker) {
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("c1ccccc1-c1ccccc1"));
  const auto flags = BondConjugation(mol);
  ASSERT_EQ(flags.size(), 13u);
  for (int flag : flags) {
    EXPECT_EQ(flag, 1);
  }
}

TEST(BondConjugation, DoesNotAssignOrChangeBondNumbers) {
  for (const char* smiles : {"C=CC=C", "c1ccccc1"}) {
    SCOPED_TRACE(smiles);
    Molecule mol;
    ASSERT_TRUE(mol.build_from_smiles(smiles));
    std::vector<bool> assigned;
    for (const Bond* bond : mol.bond_list()) {
      assigned.push_back(bond->bond_number_assigned());
    }
    BondConjugation(mol);
    for (int i = 0; i < mol.nedges(); ++i) {
      EXPECT_EQ(mol.bondi(i)->bond_number_assigned(), assigned[i]);
    }
    mol.assign_bond_numbers_to_bonds();
    std::vector<int> numbers;
    for (const Bond* bond : mol.bond_list()) {
      numbers.push_back(bond->bond_number());
    }
    BondConjugation(mol);
    for (int i = 0; i < mol.nedges(); ++i) {
      EXPECT_EQ(mol.bondi(i)->bond_number(), numbers[i]);
    }
  }
}

TEST(BondConjugation, FreshSnapshotAfterBondEdit) {
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("C=CC=C"));
  const auto before = BondConjugation(mol);
  ASSERT_EQ(before, (std::vector<int>{1, 1, 1}));
  ASSERT_TRUE(mol.set_bond_type_between_atoms(0, 1, SINGLE_BOND));
  EXPECT_EQ(BondConjugation(mol), (std::vector<int>{0, 0, 0}));
  EXPECT_EQ(before, (std::vector<int>{1, 1, 1}));
}

}  // namespace
