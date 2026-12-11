#include "Molecule_Tools/make_these_molecules_lib.h"

#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <memory>
#include <string>

#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/standardise.h"

#include "gtest/gtest.h"

namespace make_these_molecules {
namespace {

class GeneratorTest : public testing::Test {
 protected:
  std::filesystem::path _directory;
  IWString _reaction;
  IWString _amines;
  IWString _acids;

  void
  SetUp() override {
    set_global_aromaticity_type(Daylight);
    _directory = std::filesystem::path(testing::TempDir()) /
                 ("make_these_molecules_" + std::to_string(getpid()) + "_" +
                  testing::UnitTest::GetInstance()->current_test_info()->name());
    std::error_code error;
    std::filesystem::create_directories(_directory, error);
    ASSERT_FALSE(error) << error.message();
    _reaction = Write("amide.textproto", R"pb(
      name: "amide"
      scaffold { smarts: "[NH2+0]-C" }
      sidechain {
        id: 1
        smarts: "[CX3](=O)[OH]"
        remove_atom: 2
        join { a1: 0 a2: 0 btype: SS_SINGLE_BOND }
      }
    )pb");
    _amines = Write("amines.smi", "CCN amine\n");
    _acids = Write("acids.smi", "CC(=O)O acid\n");
  }

  void
  TearDown() override {
    std::error_code error;
    std::filesystem::remove_all(_directory, error);
    EXPECT_FALSE(error) << error.message();
  }

  IWString
  Write(const char* filename, const std::string& contents) {
    const auto path = _directory / filename;
    std::ofstream output(path);
    output << contents;
    EXPECT_TRUE(output.good());
    return IWString(path.string());
  }

  bool
  Load(Generator& generator) {
    return generator.ReadReactions({_reaction}, ReactionFormat::kTextProto) &&
           generator.ReadReagents({_amines, _acids});
  }

  void
  CheckAmide(const GenerationResult& result) {
    ASSERT_EQ(result._status, Status::kSuccess) << result._message;
    ASSERT_NE(result._product, nullptr);
    Molecule expected;
    ASSERT_TRUE(expected.build_from_smiles("CCNC(=O)C"));
    EXPECT_EQ(result._product->unique_smiles(), expected.unique_smiles());
    EXPECT_EQ(result._product->name(), "amine + acid");
  }
};

TEST_F(GeneratorTest, UnconfiguredGeneratorRejectsUse) {
  Generator generator;
  EXPECT_FALSE(generator.ready());
  EXPECT_EQ(generator.number_reactions(), 0);
  EXPECT_EQ(generator.number_reagent_sets(), 0);
  EXPECT_EQ(generator.number_sidechains(0), -1);
  EXPECT_EQ(generator.number_reagents(0), -1);
  auto result = generator.Make({"amine", "acid"});
  EXPECT_EQ(result._status, Status::kNotReady);
  EXPECT_EQ(result._product, nullptr);
  EXPECT_FALSE(result._message.empty());
  EXPECT_FALSE(generator.ReadReagents({_amines, _acids}));
  EXPECT_FALSE(generator.last_error().empty());
  EXPECT_FALSE(generator.ReadReactions({}, ReactionFormat::kTextProto));
  EXPECT_FALSE(generator.SetStandardisation(nullptr));
}

TEST_F(GeneratorTest, RepeatedRequestsProduceIndependentOwnedProducts) {
  std::unique_ptr<Molecule> retained;
  {
    Generator generator;
    ASSERT_TRUE(Load(generator)) << generator.last_error();
    EXPECT_TRUE(generator.ready());
    EXPECT_EQ(generator.number_reactions(), 1);
    EXPECT_EQ(generator.number_sidechains(0), 1);
    EXPECT_EQ(generator.number_reagent_sets(), 2);
    EXPECT_EQ(generator.number_reagents(0), 1);
    EXPECT_EQ(generator.number_reagents(1), 1);
    EXPECT_EQ(generator.number_reagents(2), -1);
    auto first = generator.Make({"amine", "acid"});
    CheckAmide(first);
    auto second = generator.Make({"amine", "acid"});
    CheckAmide(second);
    EXPECT_NE(first._product.get(), second._product.get());
    first._product->set_name("changed");
    EXPECT_EQ(second._product->name(), "amine + acid");
    retained = std::move(second._product);
  }
  ASSERT_NE(retained, nullptr);
  EXPECT_EQ(retained->natoms(), 6);
  EXPECT_TRUE(retained->valence_ok());
  EXPECT_EQ(retained->name(), "amine + acid");
}

TEST_F(GeneratorTest, BadRequestsDoNotChangeCachedReagents) {
  Generator generator;
  ASSERT_TRUE(Load(generator)) << generator.last_error();
  for (const std::vector<IWString>& ids :
       {std::vector<IWString>{"missing", "acid"}, {"amine", "missing"}}) {
    auto result = generator.Make(ids);
    EXPECT_EQ(result._status, Status::kUnknownReagent);
    EXPECT_EQ(result._product, nullptr);
    EXPECT_TRUE(result._message.contains("missing"));
  }
  auto result = generator.Make({"amine"});
  EXPECT_EQ(result._status, Status::kIncorrectReagentCount);
  EXPECT_EQ(result._product, nullptr);
  CheckAmide(generator.Make({"amine", "acid"}));
}

TEST_F(GeneratorTest, FailedSetupCanBeRetriedAndSuccessfulSetupIsFixed) {
  Generator generator;
  EXPECT_FALSE(
      generator.ReadReactions({"/no/such/reaction"}, ReactionFormat::kTextProto));
  EXPECT_EQ(generator.number_reactions(), 0);
  ASSERT_TRUE(generator.ReadReactions({_reaction}, ReactionFormat::kTextProto));
  EXPECT_FALSE(generator.ReadReagents({_amines}));
  _acids = Write("acids.smi", "CC(=O)O same first\nCCC(=O)O same second\n");
  EXPECT_FALSE(generator.ReadReagents({_amines, _acids}));
  EXPECT_TRUE(generator.last_error().contains("duplicate identifier"));
  EXPECT_FALSE(generator.ready());
  EXPECT_EQ(generator.number_reagents(0), -1);
  _acids = Write("acids.smi", "CC(=O)O acid\n");
  ASSERT_TRUE(generator.ReadReagents({_amines, _acids})) << generator.last_error();
  EXPECT_TRUE(generator.last_error().empty());
  EXPECT_FALSE(generator.ReadReactions({_reaction}, ReactionFormat::kTextProto));
  EXPECT_FALSE(generator.ReadReagents({_amines, _acids}));
  EXPECT_FALSE(
      generator.SetStandardisation(std::make_unique<Chemical_Standardisation>()));
  CheckAmide(generator.Make({"amine", "acid"}));
}

TEST_F(GeneratorTest, NonmatchingReagentHasDistinctStatusAndDoesNotPoisonNextRequest) {
  Options options;
  options.set_allow_nonmatching_reagents(true);
  Generator generator(options);
  _acids = Write("acids.smi", "CC(=O)O acid\nCC invalid\n");
  ASSERT_TRUE(Load(generator)) << generator.last_error();
  auto result = generator.Make({"amine", "invalid"});
  EXPECT_EQ(result._status, Status::kReagentDoesNotMatch);
  EXPECT_EQ(result._product, nullptr);
  CheckAmide(generator.Make({"amine", "acid"}));
}

TEST_F(GeneratorTest, LaterReactionFailureDoesNotPoisonNextRequest) {
  const auto sulfur = Write("sulfur.textproto", R"pb(
    name: "sulfur"
    scaffold {
      smarts: "S"
      isotope { atom: 0 isotope: 8 }
    }
  )pb");
  _amines = Write("amines.smi", "CCN amine\nNCCS with_sulfur\n");
  Generator generator;
  ASSERT_TRUE(generator.ReadReactions({_reaction, sulfur}, ReactionFormat::kTextProto));
  ASSERT_TRUE(generator.ReadReagents({_amines, _acids})) << generator.last_error();
  auto failed = generator.Make({"amine", "acid"});
  EXPECT_EQ(failed._status, Status::kReactionFailed);
  EXPECT_EQ(failed._product, nullptr);
  auto result = generator.Make({"with_sulfur", "acid"});
  ASSERT_EQ(result._status, Status::kSuccess) << result._message;
  ASSERT_NE(result._product, nullptr);
  EXPECT_GE(result._product->atom_with_isotope(8), 0);
  EXPECT_EQ(result._product->name(), "with_sulfur + acid + sulfur");
}

TEST_F(GeneratorTest, EmbeddedAndExternalSourcesInOneReaction) {
  const auto reaction = Write("mixed.textproto", R"pb(
    scaffold { smarts: "N" }
    sidechain {
      id: 1
      smarts: "C"
      reagent: "C methyl"
      join { a1: 0 a2: 0 btype: SS_SINGLE_BOND }
    }
    sidechain {
      id: 2
      smarts: "O"
      join { a1: 0 a2: 0 btype: SS_SINGLE_BOND }
    }
  )pb");
  const auto oxygen = Write("oxygen.smi", "O oxygen\n");
  Generator generator;
  ASSERT_TRUE(generator.ReadReactions({reaction}, ReactionFormat::kTextProto));
  EXPECT_EQ(generator.number_sidechains(0), 2);
  EXPECT_EQ(generator.number_reagent_sets(), 2);
  ASSERT_TRUE(generator.ReadReagents({_amines, oxygen})) << generator.last_error();
  auto result = generator.Make({"amine", "oxygen"}, "prefix");
  ASSERT_EQ(result._status, Status::kSuccess) << result._message;
  ASSERT_NE(result._product, nullptr);
  Molecule expected;
  ASSERT_TRUE(expected.build_from_smiles("CCN(C)O"));
  EXPECT_EQ(result._product->unique_smiles(), expected.unique_smiles());
  EXPECT_EQ(result._product->name(), "prefix + amine + methyl + oxygen");
}

TEST_F(GeneratorTest, StandardisationAndOptionsAreAppliedBeforeMatching) {
  Options options;
  options.set_reduce_reagents_to_largest_fragment(true);
  options.set_remove_product_isotopes(true);
  Generator generator(options);
  // Changing the caller's options cannot change this generator's configuration.
  options.set_reduce_reagents_to_largest_fragment(false);
  options.set_remove_product_isotopes(false);
  auto standardisation = std::make_unique<Chemical_Standardisation>();
  standardisation->activate_all();
  ASSERT_TRUE(generator.SetStandardisation(std::move(standardisation)));
  _amines = Write("amines.smi", "[7CH3]C[NH3+].CN amine\n");
  _acids = Write("acids.smi", "CC(=O)[O-] acid\n");
  ASSERT_TRUE(Load(generator)) << generator.last_error();
  CheckAmide(generator.Make({"amine", "acid"}));
}

TEST_F(GeneratorTest, ExplicitFileTypeAndSeparator) {
  Options options;
  options.set_component_separator("_");
  Generator generator(options);
  ASSERT_TRUE(generator.ReadReactions({_reaction}, ReactionFormat::kTextProto));
  _amines = Write("amines.data", "CCN amine\n");
  _acids = Write("acids.data", "CC(=O)O acid\n");
  EXPECT_FALSE(generator.ReadReagents({_amines, _acids}));
  EXPECT_FALSE(generator.ready());
  ASSERT_TRUE(generator.ReadReagents({_amines, _acids}, FILE_TYPE_SMI))
      << generator.last_error();
  auto result = generator.Make({"amine", "acid"}, "series");
  ASSERT_EQ(result._status, Status::kSuccess) << result._message;
  ASSERT_NE(result._product, nullptr);
  EXPECT_EQ(result._product->name(), "series_amine_acid");
}

}  // namespace
}  // namespace make_these_molecules
