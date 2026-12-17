#include "Molecule_Tools_Bdb/substituent_identification_lib.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gtest/gtest.h"
#include "Molecule_Lib/substructure.h"
#include "Molecule_Lib/target.h"


namespace {

std::string MakeTempDir() {
  std::string dirname = "/tmp/substituent_identification_lib_test.XXXXXX";
  char* tmpdir = mkdtemp(dirname.data());
  if (tmpdir == nullptr) {
    return "";
  }

  return dirname;
}

void WriteTextFile(const std::string& fname, const std::string& contents) {
  std::ofstream output(fname);
  output << contents;
}

}  // namespace

TEST(SubstituentIdentificationLookup, QuerySetupAndEmptyLookup) {
  SubstituentIdentificationLookup lookup;

  EXPECT_TRUE(lookup.AddQueryFromSmarts("[CD4]"));
  EXPECT_FALSE(lookup.AddQueryFromSmarts("["));

  lookup.set_min_shell_radius(0);
  lookup.set_break_molecule_at_first_two_matched_atoms(0);
  lookup.set_matched_atoms_to_process(1);
  lookup.set_min_substituent_size(1);
  lookup.set_max_substituent_size(4);
  lookup.set_max_atoms_in_product(20);
  lookup.set_min_examples_needed_for_addition(1);
  lookup.set_max_molecules_per_input_molecule(10);
  lookup.set_remove_isotopes_from_product(1);
  lookup.set_write_fragments_added(1);

  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("C methane"));

  std::vector<SubstituentReplacement> replacements;
  EXPECT_TRUE(lookup.GenerateReplacements(mol, replacements));
  EXPECT_TRUE(replacements.empty());
  EXPECT_TRUE(lookup.GenerateReplacements(mol).empty());
}

TEST(SubstituentIdentificationLookup, DefaultStartingPointsWithoutDatabase) {
  SubstituentIdentificationLookup lookup;
  lookup.set_default_new_molecule_starting_points(1);

  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("CC ethane"));

  std::vector<SubstituentReplacement> replacements;
  EXPECT_TRUE(lookup.GenerateReplacements(mol, replacements));
  EXPECT_TRUE(replacements.empty());
}

TEST(SubstituentIdentificationLookup, ReadsCliBuiltDatabase) {
  const std::string tmpdir = MakeTempDir();
  ASSERT_FALSE(tmpdir.empty());

  const std::string build_fname = tmpdir + "/build.smi";
  const std::string dbname = tmpdir + "/subs.bdb";
  WriteTextFile(build_fname, "CC ethane\nCO methanol\nCN methylamine\n");

  std::vector<std::string> args = {
      "substituent_identification", "-d", dbname, "-B", "-R", "2", "-w", "1",
      "-M", "2", build_fname};
  std::vector<char*> argv;
  argv.reserve(args.size());
  for (std::string& arg : args) {
    argv.push_back(arg.data());
  }

  ASSERT_EQ(SubstituentIdentificationMain(static_cast<int>(argv.size()), argv.data()), 0);

  SubstituentIdentificationLookup lookup;
  ASSERT_TRUE(lookup.AddDatabase(dbname));
  lookup.set_default_new_molecule_starting_points(1);
  lookup.set_max_substituent_size(2);

  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("C methane"));

  std::vector<SubstituentReplacement> replacements = lookup.GenerateReplacements(mol);
  EXPECT_EQ(replacements.size(), 3u);

  std::vector<std::string> donors;
  for (const SubstituentReplacement& replacement : replacements) {
    donors.push_back(replacement.donor);
    EXPECT_EQ(replacement.name, "methane");
    EXPECT_EQ(replacement.radius, 1u);
    EXPECT_GE(replacement.examples, 1u);
    EXPECT_FALSE(replacement.smiles.empty());
    EXPECT_EQ(replacement.molecule.name(), "methane");
  }
  std::sort(donors.begin(), donors.end());
  EXPECT_EQ(donors, (std::vector<std::string>{"ethane", "methanol", "methylamine"}));
}

TEST(SubstituentIdentificationLookup, DonorContextSmartsMatchesProducts) {
  const std::string tmpdir = MakeTempDir();
  ASSERT_FALSE(tmpdir.empty());
  const std::string input = tmpdir + "/build.smi";
  const std::string dbname = tmpdir + "/subs.bdb";
  const std::string context = tmpdir + "/context.bdb";
  WriteTextFile(input, "CCC propane\nCCO ethanol\nCCN ethylamine\n");
  std::vector<std::string> args = {"substituent_identification", "-d", dbname,
      "-B", "-R", "2", "-w", "1", "-M", "2", "-Y", "bit2smt=" + context, input};
  std::vector<char*> argv;
  for (std::string& arg : args) {
    argv.push_back(arg.data());
  }
  ASSERT_EQ(SubstituentIdentificationMain(argv.size(), argv.data()), 0);
  SubstituentIdentificationLookup lookup;
  ASSERT_TRUE(lookup.AddDatabase(dbname));
  lookup.set_default_new_molecule_starting_points(1);
  lookup.set_max_substituent_size(2);
  lookup.set_min_shell_radius(1);
  ASSERT_FALSE(lookup.OpenContextSmartsDatabase(tmpdir + "/missing.bdb"));
  ASSERT_TRUE(lookup.OpenContextSmartsDatabase(context));
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("CC ethane"));
  auto replacements = lookup.GenerateReplacements(mol);
  ASSERT_GE(replacements.size(), 3u);
  for (SubstituentReplacement& replacement : replacements) {
    ASSERT_FALSE(replacement.context_smarts.empty());
    Substructure_Query query;
    ASSERT_TRUE(query.create_from_smarts(replacement.context_smarts.c_str()));
    EXPECT_GE(std::count(replacement.context_smarts.begin(), replacement.context_smarts.end(), '['), 2);
    Molecule_to_Match target(&replacement.molecule);
    Substructure_Results matches;
    EXPECT_GT(query.substructure_search(target, matches), 0u)
        << replacement.context_smarts << " in " << replacement.smiles;
  }
  // Failed replacement opens preserve the original read-only handle.
  ASSERT_FALSE(lookup.OpenContextSmartsDatabase(tmpdir + "/missing.bdb"));
  ASSERT_TRUE(mol.build_from_smiles("CC ethane"));
  replacements = lookup.GenerateReplacements(mol);
  ASSERT_GE(replacements.size(), 3u);
  EXPECT_FALSE(replacements.front().context_smarts.empty());
  lookup.close();
  lookup.close();
}

TEST(SubstituentIdentificationLookup, AnalysisStreamsExplanationsAtOneRadius) {
  const std::string tmpdir = MakeTempDir();
  ASSERT_FALSE(tmpdir.empty());
  WriteTextFile(tmpdir + "/input.smi", "CCC propane\nCCO ethanol\nCCN ethylamine\n");
  std::vector<std::string> args = {"substituent_identification", "-B", "-d",
      tmpdir + "/subs.bdb", "-R", "2", "-w", "1", "-M", "2", "-Y", "dbproto",
      "-Y", "bit2smt=" + tmpdir + "/context.bdb", tmpdir + "/input.smi"};
  std::vector<char*> argv;
  for (std::string& arg : args) {
    argv.push_back(arg.data());
  }
  ASSERT_EQ(SubstituentIdentificationMain(argv.size(), argv.data()), 0);
  SubstituentIdentificationLookup lookup;
  ASSERT_FALSE(lookup.SetExactRadius(1));
  ASSERT_TRUE(lookup.AddDatabase(tmpdir + "/subs.bdb"));
  ASSERT_FALSE(lookup.SetExactRadius(3));
  ASSERT_TRUE(lookup.SetExactRadius(1));
  ASSERT_TRUE(lookup.OpenContextSmartsDatabase(tmpdir + "/context.bdb"));
  lookup.set_default_new_molecule_starting_points(1);
  lookup.set_write_fragments_added(1);
  lookup.set_remove_isotopes_from_product(1);
  lookup.set_max_substituent_size(2);
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CC ethanol"));
  uint32_t count = 0;
  uint32_t context_bit = 0;
  bool saw_same_named_donor_product = false;
  Molecule expected;
  ASSERT_TRUE(expected.build_from_smiles("CCO"));
  const IWString expected_smiles = expected.unique_smiles();
  SubstituentAnalysisGeneration statistics;
  ASSERT_TRUE(lookup.AnalyseReplacements(m, [&](const SubstituentReplacementEvent& event) {
    ++count;
    context_bit = event.bit;
    EXPECT_EQ(event.radius, 1u);
    EXPECT_FALSE(event.context_smarts.empty());
    EXPECT_FALSE(event.fragment_lost.empty());
    EXPECT_FALSE(event.fragment_added.empty());
    EXPECT_EQ(event.molecule.number_isotopic_atoms(), 0);
    saw_same_named_donor_product |= event.molecule.unique_smiles() == expected_smiles;
  }, statistics));
  EXPECT_GT(count, 0u);
  EXPECT_EQ(statistics.generated, count);
  EXPECT_FALSE(statistics.limit_reached);
  // The donor name equals the input name, but these are different structures.
  // Donor-name filtering must not suppress this measured-pair candidate.
  EXPECT_TRUE(saw_same_named_donor_product);
  // The consumer can apply compiled rules with no donor/context databases.
  SubstituentIdentificationLookup direct;
  ASSERT_TRUE(direct.SetContextualTransformations(1, {{71, context_bit, "[1NH3]", "H"}}));
  Molecule parent;
  ASSERT_TRUE(parent.build_from_smiles("CCN"));
  Molecule ethane;
  ASSERT_TRUE(ethane.build_from_smiles("CC"));
  const IWString parent_smiles = parent.unique_smiles();
  uint32_t products = 0;
  ASSERT_TRUE(direct.GenerateContextualProducts(parent, [&](const ContextualProduct& product) {
    ++products;
    EXPECT_EQ(product.transformation_id, 71u);
    EXPECT_EQ(product.molecule.unique_smiles(), ethane.unique_smiles());
    EXPECT_EQ(product.molecule.number_isotopic_atoms(), 0);
  }));
  EXPECT_EQ(products, 1u);
  EXPECT_EQ(parent.unique_smiles(), parent_smiles);
  direct.set_max_formula_difference(0);
  products = 0;
  ASSERT_TRUE(direct.GenerateContextualProducts(parent, [&](const auto&) { ++products; }));
  EXPECT_EQ(products, 0u);
  direct.set_max_formula_difference(2);
  ASSERT_TRUE(direct.GenerateContextualProducts(parent, [&](const auto&) { ++products; }));
  EXPECT_EQ(products, 1u);
  // Invalid compilation leaves the existing rule set usable.
  EXPECT_FALSE(direct.SetContextualTransformations(1, {{72, context_bit, "H", "O"}}));
  EXPECT_FALSE(direct.SetContextualTransformations(1, {{72, context_bit, "H", "H"}}));
  EXPECT_TRUE(direct.GenerateContextualProducts(parent, [](const auto&) {}));
  lookup.set_max_molecules_per_input_molecule(1);
  ASSERT_TRUE(m.build_from_smiles("CC ethanol"));
  ASSERT_TRUE(lookup.AnalyseReplacements(m, [](const auto&) {}, statistics));
  EXPECT_EQ(statistics.generated, 1u);
  EXPECT_TRUE(statistics.limit_reached);
}

namespace {

class FormulaLimitTest : public testing::Test {
 protected:
  std::string dirname;
  std::string database;

  void SetUp() override {
    dirname = MakeTempDir();
    ASSERT_FALSE(dirname.empty());
    database = dirname + "/formula.bdb";
    WriteTextFile(dirname + "/build.smi",
                  "CC ethane\nCO methanol\nCN methylamine\nCCC propane\n"
                  "CCCC butane\nCC(C)C isobutane\nCCO ethanol\nCCN ethylamine\n");
    std::vector<std::string> args = {"substituent_identification", "-B", "-d",
        database, "-R", "2", "-w", "1", "-M", "3", dirname + "/build.smi"};
    std::vector<char*> argv;
    for (std::string& arg : args) {
      argv.push_back(arg.data());
    }
    ASSERT_EQ(SubstituentIdentificationMain(argv.size(), argv.data()), 0);
  }

  void Configure(SubstituentIdentificationLookup& lookup) {
    ASSERT_TRUE(lookup.AddDatabase(database));
    lookup.set_default_new_molecule_starting_points(1);
    lookup.set_max_substituent_size(3);
    lookup.set_remove_isotopes_from_product(1);
  }

  bool Contains(const std::vector<SubstituentReplacement>& results, const char* smiles) {
    Molecule expected;
    EXPECT_TRUE(expected.build_from_smiles(smiles));
    for (const auto& result : results) {
      Molecule actual;
      EXPECT_TRUE(actual.build_from_smiles(result.smiles));
      if (actual.unique_smiles() == expected.unique_smiles()) {
        return true;
      }
    }
    return false;
  }
};

TEST_F(FormulaLimitTest, GrowthLimitAndRejectedCandidatesDoNotConsumeLimit) {
  Molecule parent;
  ASSERT_TRUE(parent.build_from_smiles("C query"));
  SubstituentIdentificationLookup unlimited;
  Configure(unlimited);
  EXPECT_TRUE(Contains(unlimited.GenerateReplacements(parent), "CCC"));

  SubstituentIdentificationLookup zero;
  Configure(zero);
  zero.set_max_formula_difference(0);
  EXPECT_TRUE(zero.GenerateReplacements(parent).empty());

  SubstituentIdentificationLookup restricted;
  Configure(restricted);
  restricted.set_max_formula_difference(2);
  auto results = restricted.GenerateReplacements(parent);
  EXPECT_TRUE(Contains(results, "CC"));
  EXPECT_TRUE(Contains(results, "CO"));
  EXPECT_TRUE(Contains(results, "CN"));
  EXPECT_FALSE(Contains(results, "CCC"));

  SubstituentIdentificationLookup capped;
  Configure(capped);
  capped.set_max_formula_difference(1);
  capped.set_max_molecules_per_input_molecule(1);
  EXPECT_TRUE(capped.GenerateReplacements(parent).empty());
  capped.set_max_formula_difference(2);
  EXPECT_EQ(capped.GenerateReplacements(parent).size(), 1u);
}

TEST_F(FormulaLimitTest, ReplacementUsesIntactParentAndAllowsSameFormulaIsomers) {
  SubstituentIdentificationLookup lookup;
  Configure(lookup);
  lookup.set_max_formula_difference(0);
  Molecule parent;
  ASSERT_TRUE(parent.build_from_smiles("CCCCCC query"));
  auto results = lookup.GenerateReplacements(parent);
  EXPECT_TRUE(Contains(results, "CCCC(C)C"));
  for (const auto& result : results) {
    EXPECT_EQ(result.molecule.natoms(), 6);
  }

  // Rebuild the reference for each input, rather than retaining hexane's formula.
  ASSERT_TRUE(parent.build_from_smiles("CCO next"));
  EXPECT_TRUE(lookup.GenerateReplacements(parent).empty());
}

TEST_F(FormulaLimitTest, SameAtomCountElementReplacementNeedsFormulaAllowance) {
  Molecule parent;
  ASSERT_TRUE(parent.build_from_smiles("CCO query"));
  SubstituentIdentificationLookup restricted;
  Configure(restricted);
  restricted.set_max_formula_difference(2);
  auto results = restricted.GenerateReplacements(parent);
  EXPECT_TRUE(Contains(results, "CCN"));
  EXPECT_FALSE(Contains(results, "CCC"));
}

}  // namespace
