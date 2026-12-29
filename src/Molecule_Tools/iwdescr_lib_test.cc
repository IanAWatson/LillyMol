#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <unordered_set>
#include <vector>

#include "gtest/gtest.h"

#include "Foundational/cmdline/cmdline.h"
#include "Molecule_Lib/molecule.h"
#include "Molecule_Tools/iwdescr_lib.h"

namespace {

int
DescriptorIndex(const IWDescr& iwdescr, const char* name) {
  for (int i = 0; i < iwdescr.number_descriptors(); ++i) {
    if (iwdescr.descriptor_name(i) == name) {
      return i;
    }
  }

  return -1;
}

float
DescriptorValue(const IWDescr& iwdescr, const std::vector<float>& values, const char* name) {
  const int index = DescriptorIndex(iwdescr, name);
  EXPECT_GE(index, 0) << name;
  if (index < 0) {
    return std::numeric_limits<float>::quiet_NaN();
  }

  return values[index];
}

TEST(IWDescr, InitialiseAllAndProcess) {
  if (getenv("LILLYMOL_HOME") == nullptr) {
    GTEST_SKIP() << "LILLYMOL_HOME is not defined";
  }

  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.InitialiseAll());
  ASSERT_GT(iwdescr.number_descriptors(), 0);

  std::unordered_set<std::string> names;
  for (int i = 0; i < iwdescr.number_descriptors(); ++i) {
    const std::string name = iwdescr.descriptor_name(i).AsString();
    EXPECT_FALSE(name.empty()) << i;
    EXPECT_TRUE(names.insert(name).second) << name;
  }

  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCO"));
  std::vector<float> values(iwdescr.number_descriptors());
  ASSERT_TRUE(iwdescr.Process(m, values.data()));

  int finite_values = 0;
  for (float value : values) {
    finite_values += std::isfinite(value);
  }
  EXPECT_GT(finite_values, 0);
}

TEST(IWDescr, SpinachRotatableBondDescriptors) {
  if (getenv("LILLYMOL_HOME") == nullptr) {
    GTEST_SKIP() << "LILLYMOL_HOME is not defined";
  }

  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.InitialiseAll());

  Molecule biphenyl;
  ASSERT_TRUE(biphenyl.build_from_smiles("c1ccccc1-c1ccccc1"));
  std::vector<float> biphenyl_values(iwdescr.number_descriptors());
  ASSERT_TRUE(iwdescr.Process(biphenyl, biphenyl_values.data()));
  EXPECT_EQ(DescriptorValue(iwdescr, biphenyl_values, "rotbond"), 1.0f);
  EXPECT_EQ(DescriptorValue(iwdescr, biphenyl_values, "scafrotb"), 1.0f);
  EXPECT_EQ(DescriptorValue(iwdescr, biphenyl_values, "spchrotb"), 0.0f);
  EXPECT_EQ(DescriptorValue(iwdescr, biphenyl_values, "maxrotbgrp"), 1.0f);

  Molecule hexane;
  ASSERT_TRUE(hexane.build_from_smiles("CCCCCC"));
  std::vector<float> hexane_values(iwdescr.number_descriptors());
  ASSERT_TRUE(iwdescr.Process(hexane, hexane_values.data()));
  EXPECT_EQ(DescriptorValue(iwdescr, hexane_values, "rotbond"), 3.0f);
  EXPECT_EQ(DescriptorValue(iwdescr, hexane_values, "scafrotb"), 0.0f);
  EXPECT_EQ(DescriptorValue(iwdescr, hexane_values, "spchrotb"), 3.0f);
  EXPECT_EQ(DescriptorValue(iwdescr, hexane_values, "maxrotbgrp"), 3.0f);
}

TEST(IWDescr, AromaticCarbocycles) {
  const char* argv[] = {"iwdescr_test", "-O", "none"};
  Command_Line cl(3, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  std::vector<float> values(iwdescr.number_descriptors());

  struct TestCase {
    const char* smiles;
    int expected;
  };
  // Values independently checked with RDKit NumAromaticCarbocycles. Reusing
  // the generator also exercises resetting this descriptor for ringless input.
  for (const TestCase& test : {
           TestCase{"c1ccccc1", 1},          // Benzene.
           TestCase{"CCO", 0},               // No rings, after a nonzero result.
           TestCase{"c1ccncc1", 0},          // Pyridine.
           TestCase{"c1ccc2ccccc2c1", 2},    // Naphthalene.
           TestCase{"c1ccc2ncccc2c1", 1},    // Quinoline: one carbocycle.
           TestCase{"c1ccc2[nH]ccc2c1", 1},  // Indole.
           TestCase{"c1ccccc1-c1ccccc1", 2}, // Biphenyl.
           TestCase{"C1CCCCC1", 0},          // Saturated carbocycle.
           TestCase{"c1ccc2CCCCc2c1", 1},    // Aromatic/aliphatic fused pair.
           TestCase{"Oc1ccccc1", 1},         // Exocyclic heteroatom is allowed.
           TestCase{"c1ccoc1", 0},           // Furan.
           TestCase{"CC", 0}}) {
    SCOPED_TRACE(test.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(test.smiles));
    ASSERT_TRUE(iwdescr.Process(m, values.data()));
    EXPECT_EQ(DescriptorValue(iwdescr, values, "aromcarbocycle"), test.expected);
  }
}

TEST(IWDescr, GasteigerPartialChargeExtrema) {
  const char* argv[] = {"iwdescr_test", "-O", "none", "-O", "gasteiger"};
  Command_Line cl(5, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  std::vector<float> values(iwdescr.number_descriptors());

  struct TestCase {
    const char* smiles;
    double maximum;
    double minimum;
    double abs_minimum;
    double abs_maximum;
  };
  // Independent RDKit reference values; acetic acid distinguishes the smaller
  // absolute extremum from the atom whose charge is closest to zero.
  for (const TestCase& test : {
           TestCase{"CCO", 0.04022058174908642, -0.3966637147812598,
                    0.04022058174908642, 0.3966637147812598},
           TestCase{"CC(=O)O", 0.2996845531582142, -0.481433475172105,
                    0.2996845531582142, 0.481433475172105},
           TestCase{"C[NH3+]", 0.06338932543724714, -0.35999973441742666,
                    0.06338932543724714, 0.35999973441742666},
           TestCase{"c1ccccc1", -0.062268570782092456, -0.062268570782092456,
                    0.062268570782092456, 0.062268570782092456},
           TestCase{"FF", 0, 0, 0, 0},
           TestCase{"CS(=O)(=O)C", 0.1441041774452434, -0.2294144591416005,
                    0.1441041774452434, 0.2294144591416005}}) {
    SCOPED_TRACE(test.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(test.smiles));
    ASSERT_TRUE(iwdescr.Process(m, values.data()));
    EXPECT_NEAR(DescriptorValue(iwdescr, values, "maxpartialcharge"), test.maximum, 1e-6);
    EXPECT_NEAR(DescriptorValue(iwdescr, values, "minpartialcharge"), test.minimum, 1e-6);
    EXPECT_NEAR(DescriptorValue(iwdescr, values, "minabspartialcharge"), test.abs_minimum, 1e-6);
    EXPECT_NEAR(DescriptorValue(iwdescr, values, "maxabspartialcharge"), test.abs_maximum, 1e-6);
  }

  Molecule unsupported;
  ASSERT_TRUE(unsupported.build_from_smiles("CC[Se]CC"));
  ASSERT_TRUE(iwdescr.Process(unsupported, values.data()));
  for (const char* name : {"maxpartialcharge", "minpartialcharge",
                           "minabspartialcharge", "maxabspartialcharge"}) {
    EXPECT_TRUE(std::isnan(DescriptorValue(iwdescr, values, name))) << name;
  }
  Molecule ethanol;
  ASSERT_TRUE(ethanol.build_from_smiles("CCO"));
  ASSERT_TRUE(iwdescr.Process(ethanol, values.data()));
  EXPECT_NEAR(DescriptorValue(iwdescr, values, "maxpartialcharge"), 0.04022058174908642, 1e-6);
}

TEST(IWDescr, GasteigerDescriptorsCanBeDisabled) {
  const char* argv[] = {"iwdescr_test", "-O", "none", "-O", "gasteiger",
                        "-O", "-gasteiger"};
  Command_Line cl(7, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  for (const char* name : {"maxpartialcharge", "minpartialcharge",
                           "minabspartialcharge", "maxabspartialcharge"}) {
    EXPECT_EQ(DescriptorIndex(iwdescr, name), -1) << name;
  }
}

TEST(IWDescr, InternalHydrogenBondPossibilities) {
  const char* argv[] = {"iwdescr_test", "-O", "none", "-O", "dm"};
  Command_Line cl(5, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  std::vector<float> values(iwdescr.number_descriptors());

  struct TestCase {
    const char* smiles;
    int expected;
  };
  for (const TestCase& test : {
           TestCase{"NCOC", 0},        // Too close.
           TestCase{"NCCOC", 1},       // Minimum separation: three bonds.
           TestCase{"NCCCOC", 1},
           TestCase{"NCCCCOC", 1},
           TestCase{"NCCCCCOC", 1},     // Maximum separation: six bonds.
           TestCase{"NCCCCCCOC", 0},    // Too far apart.
           TestCase{"NCC=COC", 0},     // Double bond on the connecting path.
           TestCase{"NC1CCOC1", 0},    // Ring bonds on the connecting path.
           TestCase{"NCCO", 0},        // Both endpoints have hydrogens.
           TestCase{"CN(C)CCOC", 0},   // Neither endpoint has hydrogens.
           TestCase{"NCC(=C)COC", 1},  // Off-path double bond must not reject it.
           TestCase{"COCC(=C)CN", 1},  // Same molecule, reversed atom ordering.
           TestCase{"COCC(N)CCOC", 2}}) {
    SCOPED_TRACE(test.smiles);
    Molecule molecule;
    ASSERT_TRUE(molecule.build_from_smiles(test.smiles));
    ASSERT_TRUE(iwdescr.Process(molecule, values.data()));
    EXPECT_EQ(DescriptorValue(iwdescr, values, "internalhbd"), test.expected);
  }
}

TEST(IWDescr, NovartisPsaPerAtom) {
  const char* argv[] = {"iwdescr_test", "-O", "none", "-O", "psa"};
  Command_Line cl(5, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  std::vector<float> values(iwdescr.number_descriptors());

  struct TestCase {
    const char* smiles;
    double psa;
    int natoms;
  };
  for (const TestCase& test : {TestCase{"CCO", 20.23, 3},
                              TestCase{"CC", 0.0, 2},
                              TestCase{"CN", 26.02, 2}}) {
    Molecule molecule;
    ASSERT_TRUE(molecule.build_from_smiles(test.smiles));
    ASSERT_TRUE(iwdescr.Process(molecule, values.data()));
    EXPECT_NEAR(DescriptorValue(iwdescr, values, "nvrtspsa"), test.psa, 0.0001);
    EXPECT_NEAR(DescriptorValue(iwdescr, values, "fnvrtspsa"),
                test.psa / test.natoms, 0.0001) << test.smiles;
  }
}

TEST(IWDescr, NovartisPsaPerAtomDisabledWithPsa) {
  const char* argv[] = {"iwdescr_test", "-O", "none"};
  Command_Line cl(3, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  std::vector<float> values(iwdescr.number_descriptors());
  Molecule molecule;
  ASSERT_TRUE(molecule.build_from_smiles("CCO"));
  ASSERT_TRUE(iwdescr.Process(molecule, values.data()));
  EXPECT_EQ(DescriptorIndex(iwdescr, "nvrtspsa"), -1);
  EXPECT_EQ(DescriptorIndex(iwdescr, "fnvrtspsa"), -1);
}

TEST(IWDescr, BiphenylCountIsWrittenToResults) {
  const char* argv[] = {"iwdescr_test", "-O", "none", "-O", "rcj"};
  Command_Line cl(5, const_cast<char**>(argv), "O:");
  IWDescr iwdescr;
  ASSERT_TRUE(iwdescr.Initialise(cl));
  std::vector<float> values(iwdescr.number_descriptors());

  struct TestCase {
    const char* smiles;
    float expected;
  };
  // Reuse the calculator to check that zero counts replace earlier values.
  for (const TestCase& test : {
           TestCase{"c1ccccc1-c1ccccc1", 1.0f},
           TestCase{"CCC", 0.0f},
           TestCase{"c1ccccc1-c1ccc(-c2ccccc2)cc1", 2.0f},
           TestCase{"c1ccc2ccccc2c1", 0.0f},
           TestCase{"c1ccncc1-c1ccccc1", 1.0f},
           TestCase{"c1ccccc1", 0.0f},
           TestCase{"c1ccccc1CCc1ccccc1", 0.0f},
           TestCase{"C1CCCCC1-C1CCCCC1", 0.0f}}) {
    Molecule molecule;
    ASSERT_TRUE(molecule.build_from_smiles(test.smiles));
    ASSERT_TRUE(iwdescr.Process(molecule, values.data()));
    EXPECT_FLOAT_EQ(DescriptorValue(iwdescr, values, "biphenyl"), test.expected)
        << test.smiles;
  }
}

TEST(IWDescr, InvalidGroupsDoNotExitHost) {
  for (const std::string group : {"help", "-help", "not_a_group", ""}) {
    EXPECT_EXIT({
      IWDescr engine;
      std::exit(engine.InitialiseGroups({group}) ? 43 : 42);
    }, testing::ExitedWithCode(42), "");
  }
}

TEST(IWDescr, SelectedGroupsExposeActiveColumns) {
  if (getenv("LILLYMOL_HOME") == nullptr) GTEST_SKIP();
  IWDescr core;
  IWDescr charges;
  ASSERT_TRUE(core.InitialiseGroups({"none"}));
  ASSERT_TRUE(charges.InitialiseGroups({"gasteiger"}));
  int core_count = 0;
  int charge_count = 0;
  for (int i = 0; i < core.number_descriptors(); ++i) {
    core_count += core.descriptor_active(i) != 0;
    charge_count += charges.descriptor_active(i) != 0;
    if (charges.descriptor_active(i)) {
      EXPECT_FALSE(charges.descriptor_name(i).empty());
    }
  }
  EXPECT_GT(core_count, 0);
  EXPECT_EQ(charge_count, core_count + 4);
  const int natoms = DescriptorIndex(core, "natoms");
  ASSERT_GE(natoms, 0);
  EXPECT_TRUE(core.descriptor_active(natoms));
  Molecule molecule;
  ASSERT_TRUE(molecule.build_from_smiles("CCO"));
  std::vector<float> values(charges.number_descriptors());
  ASSERT_TRUE(charges.Process(molecule, values.data()));
  EXPECT_FLOAT_EQ(values[natoms], 3);
}

}  // namespace
