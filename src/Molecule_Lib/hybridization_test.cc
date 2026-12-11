#include "gtest/gtest.h"

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/bond.h"
#include "Molecule_Lib/hybridization.h"
#include "Molecule_Lib/molecule.h"

namespace {

struct Example {
  const char* _smiles;
  atom_number_t _atom;
  Hybridization _expected;
};

class HybridizationExamples : public testing::TestWithParam<Example> {
 protected:
  void SetUp() override {
    set_global_aromaticity_type(Daylight);
  }
};

TEST_P(HybridizationExamples, Assignment) {
  const Example& example = GetParam();
  SCOPED_TRACE(example._smiles);
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles(example._smiles));
  // Canonicalise a copy so the molecule under test starts with lazy perception.
  Molecule copy(mol);
  const IWString before = copy.unique_smiles();
  EXPECT_EQ(HybridizationState(mol, example._atom), example._expected);
  EXPECT_EQ(HybridizationState(mol, example._atom), example._expected);
  EXPECT_EQ(mol.unique_smiles(), before);
}

INSTANTIATE_TEST_SUITE_P(CommonChemistry, HybridizationExamples, testing::Values(
    Example{"C=C=C", 1, Hybridization::kSp},
    Example{"C=C=O", 1, Hybridization::kSp},
    Example{"O=C=O", 1, Hybridization::kSp},
    Example{"CN=C=O", 2, Hybridization::kSp},
    Example{"CN=C=S", 2, Hybridization::kSp},
    Example{"CN=C=NC", 2, Hybridization::kSp},
    Example{"CN=[N+]=[N-]", 2, Hybridization::kSp},
    Example{"C#N", 0, Hybridization::kSp},
    Example{"C#N", 1, Hybridization::kSp},
    Example{"C", 0, Hybridization::kSp3},
    Example{"N", 0, Hybridization::kSp3},
    Example{"O", 0, Hybridization::kSp3},
    Example{"[NH4+]", 0, Hybridization::kSp3},
    Example{"[OH-]", 0, Hybridization::kSp3},
    Example{"[NH3+]c1ccccc1", 0, Hybridization::kSp3},
    Example{"C=C[NH2+]C", 2, Hybridization::kSp3},
    Example{"C[NH+](C)c1ccccc1", 1, Hybridization::kSp3},
    Example{"C[N+](C)(C)c1ccccc1", 1, Hybridization::kSp3},
    Example{"C=[NH2+]", 1, Hybridization::kSp2},
    Example{"B", 0, Hybridization::kSp2},
    Example{"CB(C)C", 1, Hybridization::kSp2},
    Example{"B(O)(O)O", 0, Hybridization::kSp2},
    Example{"[BH4-]", 0, Hybridization::kSp3},
    Example{"[B-](F)(F)(F)F", 0, Hybridization::kSp3},
    Example{"CS(=O)(=O)N=C(C)C", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)N", 4, Hybridization::kSp3},
    Example{"CS(=O)(=O)Nc1ccccc1", 4, Hybridization::kSp2},
    // A sulfonyl substituent does not suppress conjugation through another bond.
    Example{"CS(=O)(=O)N(C)C(=O)C", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)NC(=O)C", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)N(C)c1ccccc1", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)NN=C(C)C", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)NC=C", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)N1CCC=C1", 4, Hybridization::kSp2},
    Example{"CS(=O)(=O)N(C)C", 4, Hybridization::kSp3},
    Example{"CS(=O)(=O)N1CCCC1", 4, Hybridization::kSp3},
    Example{"CS(=O)(=O)N1CC=CC1", 4, Hybridization::kSp3},
    Example{"CNN=C(C)C", 1, Hybridization::kSp2},
    Example{"CN(C)N=C(C)C", 1, Hybridization::kSp2},
    Example{"NN=C=O", 0, Hybridization::kSp2},
    Example{"CN(C)N=O", 1, Hybridization::kSp2},
    Example{"N[N+](=O)[O-]", 0, Hybridization::kSp2},
    Example{"NN(=O)=O", 0, Hybridization::kSp2},
    Example{"CNN", 1, Hybridization::kSp3},
    Example{"CN[NH3+]", 1, Hybridization::kSp3},
    Example{"CN[NH3+]", 2, Hybridization::kSp3},
    Example{"C[NH2+]N=C(C)C", 1, Hybridization::kSp3},
    Example{"[NH3+]N=C(C)C", 0, Hybridization::kSp3},
    Example{"CS(=O)(=O)C", 1, Hybridization::kSp3},
    Example{"OP(=O)(O)O", 1, Hybridization::kSp3},
    Example{"CN(=O)=O", 1, Hybridization::kSp2},
    Example{"O=S=O", 1, Hybridization::kSp2},
    Example{"CC(=O)N(C)C", 3, Hybridization::kSp2},
    Example{"CN(C)C", 1, Hybridization::kSp3},
    Example{"Oc1ccccc1", 0, Hybridization::kSp2},
    Example{"COC", 1, Hybridization::kSp3},
    Example{"c1ccccc1", 0, Hybridization::kSp2},
    Example{"c1cc[nH+]cc1", 3, Hybridization::kSp2},
    Example{"[H]", 0, Hybridization::kS},
    Example{"*", 0, Hybridization::kUnspecified},
    Example{"[Na+]", 0, Hybridization::kUnspecified}
));

struct HydrogenPair {
  const char* _implicit;
  atom_number_t _implicit_atom;
  const char* _explicit;
  atom_number_t _explicit_atom;
};

TEST(Hybridization, ExplicitAndImplicitHydrogensAgree) {
  const HydrogenPair examples[] = {
      {"C", 0, "[H]C([H])([H])[H]", 1},
      {"N", 0, "[H]N([H])[H]", 1},
      {"O", 0, "[H]O[H]", 1},
      {"[NH4+]", 0, "[H][N+]([H])([H])[H]", 1},
      {"[NH3+]c1ccccc1", 0, "[H][N+]([H])([H])c1ccccc1", 1},
      {"B", 0, "[H]B([H])[H]", 1},
      {"[BH4-]", 0, "[H][B-]([H])([H])[H]", 1},
      {"CS(=O)(=O)Nc1ccccc1", 4, "CS(=O)(=O)N([H])c1ccccc1", 4},
      {"CS(=O)(=O)N", 4, "CS(=O)(=O)N([H])[H]", 4},
      {"CNN=C(C)C", 1, "CN([H])N=C(C)C", 1},
  };
  for (const HydrogenPair& example : examples) {
    SCOPED_TRACE(example._implicit);
    Molecule implicit, explicit_h;
    ASSERT_TRUE(implicit.build_from_smiles(example._implicit));
    ASSERT_TRUE(explicit_h.build_from_smiles(example._explicit));
    EXPECT_EQ(HybridizationState(implicit, example._implicit_atom),
              HybridizationState(explicit_h, example._explicit_atom));
  }
}

TEST(Hybridization, InvalidAtomNumbers) {
  Molecule mol;
  EXPECT_EQ(HybridizationState(mol, 0), Hybridization::kUnspecified);
  ASSERT_TRUE(mol.build_from_smiles("CC"));
  EXPECT_EQ(HybridizationState(mol, -1), Hybridization::kUnspecified);
  EXPECT_EQ(HybridizationState(mol, mol.natoms()), Hybridization::kUnspecified);
}

TEST(Hybridization, RecomputesAfterBondOrderChange) {
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("C=C"));
  EXPECT_EQ(HybridizationState(mol, 0), Hybridization::kSp2);
  ASSERT_TRUE(mol.set_bond_type_between_atoms(0, 1, SINGLE_BOND));
  EXPECT_EQ(HybridizationState(mol, 0), Hybridization::kSp3);
  ASSERT_TRUE(mol.set_bond_type_between_atoms(0, 1, TRIPLE_BOND));
  EXPECT_EQ(HybridizationState(mol, 0), Hybridization::kSp);
}

}  // namespace
