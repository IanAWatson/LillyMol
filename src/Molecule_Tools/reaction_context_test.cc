#include "Molecule_Tools/reaction_context.h"

#include <vector>

#include "gtest/gtest.h"
#include "Molecule_Lib/molecule.h"

namespace reaction_context {
namespace {

TEST(ReactionContext, MultipleBondCompletion) {
  struct Case {
    const char* smiles;
    int seed;
    std::vector<int> expected;
  };
  for (const Case& test : {
           Case{"CC=O", 1, {0, 2, 1}},
           Case{"CC#N", 1, {0, 2, 1}},
           Case{"CN(=O)=O", 1, {0, 2, 1, 1}},
           Case{"CC=C", 1, {0, 2, 1}},
           Case{"CC=NCC", 1, {0, 2, 1, 0, 0}},
           Case{"CC=CC", 1, {0, 2, 1, 0}},
           Case{"CC#CC", 1, {0, 2, 1, 0}},
           Case{"CN=NC", 1, {0, 2, 1, 0}},
           Case{"CC(=O)N", 1, {0, 2, 1, 0}},
           Case{"CC(=O)OC", 1, {0, 2, 1, 0, 0}},
           Case{"c1ccccc1", 0, {2, 0, 0, 0, 0, 0}},
       }) {
    SCOPED_TRACE(test.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(test.smiles));
    std::vector<int> included(m.natoms(), 0);
    included[test.seed] = 2;  // Preserve existing nonbinary markings.
    int expected_added = 0;
    for (int value : test.expected) {
      expected_added += value == 1;
    }
    EXPECT_EQ(CompleteMultipleBonds(m, included.data()), expected_added);
    EXPECT_EQ(included, test.expected);
    EXPECT_EQ(CompleteMultipleBonds(m, included.data()), 0);
  }
}

TEST(ReactionContext, DoesNotPropagateThroughCumulenes) {
  // Delayed additions must give the same selection in either atom order.
  IWString expected;
  for (const char* smiles : {"[1CH2]=C=CO", "OC=C=[1CH2]"}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smiles));
    std::vector<int> included(m.natoms(), 0);
    for (int i = 0; i < m.natoms(); ++i) {
      included[i] = m.isotope(i) != 0;
    }
    ASSERT_EQ(CompleteMultipleBonds(m, included.data()), 1);
    for (int i = 0; i < m.natoms(); ++i) {
      m.set_isotope(i, included[i]);
    }
    if (expected.empty()) {
      expected = m.unique_smiles();
    } else {
      EXPECT_EQ(m.unique_smiles(), expected);
    }
  }
}

TEST(ReactionContext, SharedOutsideAtomIsCountedOnce) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C=C=C"));
  std::vector<int> included = {2, 0, 2};
  EXPECT_EQ(CompleteMultipleBonds(m, included.data()), 1);
  EXPECT_EQ(included, (std::vector<int>{2, 1, 2}));
}

TEST(ReactionContext, OptionalFunctionalGroupCompletion) {
  struct Case {
    const char* smiles;
    int seed;
    std::vector<int> expected;
  };
  for (const Case& test : {
           Case{"CC(=O)NC", 1, {0, 2, 1, 1, 0}},
           Case{"CC(=O)OC", 1, {0, 2, 1, 1, 0}},
           Case{"CC(=O)O", 1, {0, 2, 1, 1}},
           Case{"N=C(N)N", 1, {1, 2, 1, 1}},
           Case{"CC(=N)OC", 1, {0, 2, 1, 1, 0}},
           Case{"CC(=S)N", 1, {0, 2, 1, 1}},
           Case{"O=C1CCCN1", 1, {1, 2, 0, 0, 0, 1}},
           Case{"O=C1CCCO1", 1, {1, 2, 0, 0, 0, 1}},
           Case{"CC(O)N", 1, {0, 2, 0, 0}},
           Case{"CC(=O)S", 1, {0, 2, 1, 0}},
           Case{"CC(=NCC)O", 1, {0, 2, 1, 0, 0, 0}},
           Case{"CC#N", 1, {0, 2, 1}},
           Case{"CC(=O)N=O", 1, {0, 2, 1, 1, 0}},
       }) {
    SCOPED_TRACE(test.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(test.smiles));
    std::vector<int> initial(m.natoms(), 0);
    initial[test.seed] = 2;
    auto default_context = initial;
    auto multiple_bonds = initial;
    EXPECT_EQ(CompleteContext(m, default_context.data()),
              CompleteMultipleBonds(m, multiple_bonds.data()));
    EXPECT_EQ(default_context, multiple_bonds);
    int expected_added = 0;
    for (int value : test.expected) {
      expected_added += value == 1;
    }
    EXPECT_EQ(CompleteContext(m, initial.data(), true), expected_added);
    EXPECT_EQ(initial, test.expected);
  }
}

TEST(ReactionContext, FunctionalCompletionIsBoundedAndOrderIndependent) {
  IWString expected;
  for (const char* smiles : {"C[1C](=O)N=O", "O=N[1C](=O)C"}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smiles));
    std::vector<int> included(m.natoms(), 0);
    for (int i = 0; i < m.natoms(); ++i) {
      included[i] = m.isotope(i) != 0;
    }
    ASSERT_EQ(CompleteContext(m, included.data(), true), 2);
    for (int i = 0; i < m.natoms(); ++i) {
      m.set_isotope(i, included[i]);
    }
    if (expected.empty()) {
      expected = m.unique_smiles();
    } else {
      EXPECT_EQ(m.unique_smiles(), expected);
    }
  }
}

TEST(ReactionContext, EmptyContextAddsNothing) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CC(=O)N"));
  std::vector<int> included(m.natoms(), 0);
  EXPECT_EQ(CompleteMultipleBonds(m, included.data()), 0);
  EXPECT_EQ(included, std::vector<int>(m.natoms(), 0));
}

TEST(ReactionContext, AtomOrderDoesNotChangeSelection) {
  // The isotope designates the same seed in different atom orders. It is not
  // used by the completion rule itself.
  IWString expected;
  for (const char* smiles : {"C[1N](=O)=O", "O=[1N](C)=O", "O=[1N](=O)C"}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smiles));
    std::vector<int> included(m.natoms(), 0);
    for (int i = 0; i < m.natoms(); ++i) {
      included[i] = m.isotope(i) != 0;
    }
    ASSERT_EQ(CompleteMultipleBonds(m, included.data()), 2);
    for (int i = 0; i < m.natoms(); ++i) {
      m.set_isotope(i, included[i]);
    }
    if (expected.empty()) {
      expected = m.unique_smiles();
    } else {
      EXPECT_EQ(m.unique_smiles(), expected);
    }
  }
}

}  // namespace
}  // namespace reaction_context
