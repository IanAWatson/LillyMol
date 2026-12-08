#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <vector>

#include "Foundational/data_source/iwstring_data_source.h"
#include "aromatic.h"
#include "gtest/gtest.h"
#include "molecule.h"

using lillymol::PartialChargeMethod;

namespace {
struct Reference {
  const char* smiles;
  PartialChargeMethod method;
  std::vector<double> charges;
};

// Unchanged Abraham/Huckel reference values from before the ownership refactor.
const Reference kReferences[] = {
    {"CCO",
     PartialChargeMethod::kAbraham,
     {0.0267742928, 0.125205487, -0.151979774}},
    {"CCO", PartialChargeMethod::kHuckel, {0, 0, 0}},
    {"c1ccncc1",
     PartialChargeMethod::kAbraham,
     {0.00630925223, 0.014011886, 0.109030113, -0.252393246, 0.109030113,
      0.014011886}},
    {"c1ccncc1",
     PartialChargeMethod::kHuckel,
     {0.0388657525, 0.0222741961, 0.0217242334, -0.126862615, 0.0217242334,
      0.0222741961}},
    {"C[NH3+]", PartialChargeMethod::kAbraham, {0.0881188139, -0.0881188139}},
    {"C[NH3+]", PartialChargeMethod::kHuckel, {0, 1}},
    {"CC(=O)O",
     PartialChargeMethod::kAbraham,
     {0.0722268447, 0.21715723, -0.175965771, -0.113418303}},
    {"CC(=O)O",
     PartialChargeMethod::kHuckel,
     {-0.0651821643, 0.164717659, -0.162823409, 0.0632879063}},
    {"CC.O", PartialChargeMethod::kHuckel, {0, 0, 0}}};

TEST(PartialCharges, ReferenceValues) {
  set_global_aromaticity_type(Daylight);
  for (const Reference& ref : kReferences) {
    SCOPED_TRACE(testing::Message()
                 << ref.smiles << ' ' << PartialChargeMethodName(ref.method));
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(ref.smiles));
    const IWString before = m.unique_smiles();
    auto charges = m.PartialCharges(ref.method);
    ASSERT_NE(charges, nullptr);
    ASSERT_EQ(ref.charges.size(), static_cast<size_t>(m.natoms()));
    for (int i = 0; i < m.natoms(); ++i) {
      EXPECT_NEAR(charges[i], ref.charges[i], 1e-6);
    }
    EXPECT_EQ(m.unique_smiles(), before);
  }
}

// RDKit 2026.09.3, ComputeGasteigerCharges(nIter=12,
// throwOnParamFailure=True), preserving explicit input H atoms. These examples
// use the same parameter choices in both implementations.
TEST(PartialCharges, GasteigerIndependentReference) {
  const Reference references[] = {
      {"C", PartialChargeMethod::kGasteiger, {-0.07755789119307553}},
      {"O", PartialChargeMethod::kGasteiger, {-0.4115095219374226}},
      {"N", PartialChargeMethod::kGasteiger, {-0.34392573610777344}},
      {"[Cl-]", PartialChargeMethod::kGasteiger, {-1.0}},
      {"CC",
       PartialChargeMethod::kGasteiger,
       {-0.06826238342059164, -0.06826238342059164}},
      {"CCO",
       PartialChargeMethod::kGasteiger,
       {-0.041838486154772384, 0.04022058174908642, -0.3966637147812598}},
      {"c1ccncc1",
       PartialChargeMethod::kGasteiger,
       {-0.05920938057632358, -0.04382007477142178, 0.02672876829526118,
        -0.264736970888988, 0.02672876829526118, -0.04382007477142178}},
      {"c1ccccc1",
       PartialChargeMethod::kGasteiger,
       {-0.062268570782092456, -0.062268570782092456, -0.062268570782092456,
        -0.062268570782092456, -0.062268570782092456, -0.062268570782092456}},
      {"CC(=O)[O-]",
       PartialChargeMethod::kGasteiger,
       {-0.02496536893238246, 0.03827859892113979, -0.5504770280073037,
        -0.5504770280073037}},
      {"CF",
       PartialChargeMethod::kGasteiger,
       {0.07850795711479129, -0.25472973849573893}},
      {"CBr",
       PartialChargeMethod::kGasteiger,
       {-0.0084787831631398, -0.09655150767721922}},
      {"CCl",
       PartialChargeMethod::kGasteiger,
       {0.010839185573870135, -0.13043063419853143}},
      {"CI",
       PartialChargeMethod::kGasteiger,
       {-0.012097334964143454, -0.09013435838830033}},
      {"[H]F",
       PartialChargeMethod::kGasteiger,
       {0.26871631884253583, -0.26871631884253583}},
      {"[H]Br",
       PartialChargeMethod::kGasteiger,
       {0.11360233309411218, -0.11360233309411218}},
      {"CCO.CC",
       PartialChargeMethod::kGasteiger,
       {-0.041838486154772384, 0.04022058174908642, -0.3966637147812598,
        -0.06826238342059164, -0.06826238342059164}},
      {"OO",
       PartialChargeMethod::kGasteiger,
       {-0.254557430614467, -0.254557430614467}},
      {"OBr",
       PartialChargeMethod::kGasteiger,
       {-0.3236044345094271, 0.09565653508420519}},
  };
  for (const Reference& ref : references) {
    SCOPED_TRACE(ref.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(ref.smiles));
    auto charges = m.PartialCharges(ref.method);
    ASSERT_NE(charges, nullptr);
    ASSERT_EQ(static_cast<size_t>(m.natoms()), ref.charges.size());
    for (int i = 0; i < m.natoms(); ++i) {
      EXPECT_NEAR(charges[i], ref.charges[i], 1e-6);
    }
  }
}

// Independent values from RDKit 2026.09.3, 12 iterations, strict parameters.
TEST(PartialCharges, RdkitCompatibility) {
  const std::vector<Reference> references = {
      {"C", PartialChargeMethod::kGasteigerRdkit, {-0.077557891193075532}},
      {"O", PartialChargeMethod::kGasteigerRdkit, {-0.41150952193742257}},
      {"N", PartialChargeMethod::kGasteigerRdkit, {-0.34392573610777344}},
      {"[Cl-]", PartialChargeMethod::kGasteigerRdkit, {-1}},
      {"CCO",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.041838486154772384, 0.040220581749086423, -0.39666371478125978}},
      {"CC(=O)O",
       PartialChargeMethod::kGasteigerRdkit,
       {0.033767593406775237, 0.29968455315821418, -0.25282043349657651,
        -0.481433475172105}},
      {"CC(=O)N",
       PartialChargeMethod::kGasteigerRdkit,
       {0.014604156473224196, 0.21379017959217533, -0.2756984620980148,
        -0.36992058791265336}},
      {"Nc1ccccc1",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.39872882948659094, 0.031347592591218637, -0.039173741204404429,
        -0.060221846523652353, -0.06211805302745204, -0.060221846523652353,
        -0.039173741204404429}},
      {"C[NH3+]",
       PartialChargeMethod::kGasteigerRdkit,
       {0.063389325437247138, -0.35999973441742666}},
      {"C[N+](C)(C)C",
       PartialChargeMethod::kGasteigerRdkit,
       {0.067460720220084855, -0.33335101916713727, 0.067460720220084855,
        0.067460720220084855, 0.067460720220084855}},
      {"[NH4+]", PartialChargeMethod::kGasteigerRdkit, {-0.36885902728094044}},
      {"NC(=[NH2+])N",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.29117842378156944, 0.33594785482095374, -0.29117842378156944,
        -0.29117842378156944}},
      {"CC(=O)[O-]",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.024965368932382461, 0.038278598921139793, -0.55047702800730369,
        -0.55047702800730369}},
      {"CS(=O)(=O)[O-]",
       PartialChargeMethod::kGasteigerRdkit,
       {0.0268493931312325, 0.09158333475675863, -0.24282467713830908,
        -0.24282467713830908, -0.74815613482235577}},
      {"CS(=O)(=O)C",
       PartialChargeMethod::kGasteigerRdkit,
       {0.038502576555269771, 0.1441041774452434, -0.2294144591416005,
        -0.2294144591416005, 0.038502576555269771}},
      {"CN(=O)=O",
       PartialChargeMethod::kGasteigerRdkit,
       {0.19399732388258517, 0.016283254749796156, -0.26483732574805025,
        -0.26483732574805025}},
      {"c1ccncc1",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.059209380576323578, -0.043820074771421781, 0.02672876829526118,
        -0.26473697088898801, 0.02672876829526118, -0.043820074771421781}},
      {"c1cc[nH]c1",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.044728066131323574, -0.044728066131323574, 0.00049584472846794878,
        -0.3676367128834121, 0.00049584472846794878}},
      {"CB(O)O",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.030040110876915251, 0.4475804652845547, -0.42723323061314766,
        -0.42723323061314766}},
      {"C[Si](C)(C)C",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.069747071490087062, 0.041113738195957476, -0.069747071490087062,
        -0.069747071490087062, -0.069747071490087062}},
      {"CP(=O)(O)O",
       PartialChargeMethod::kGasteigerRdkit,
       {0.0383382259888157, 0.32201633690688253, -0.2606991622381068,
        -0.3246140003873127, -0.3246140003873127}},
      {"N#CC",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.19865842592652341, 0.058714823771249057, 0.023600535810789185}},
      {"C=C",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.10631107461236379, -0.10631107461236379}},
      {"CC.O",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.068262383420591641, -0.068262383420591641, -0.41150952193742257}},
      {"CS(=O)(=O)NC(=O)C",
       PartialChargeMethod::kGasteigerRdkit,
       {0.058062584177647487, 0.23145997300866353, -0.20685305253383526,
        -0.20685305253383526, -0.25359157913767699, 0.22979550379228986,
        -0.27438463361413662, 0.015849581061566004}},
      {"CS(=O)(=O)N(C)c1ccccc1",
       PartialChargeMethod::kGasteigerRdkit,
       {0.058176663125280643, 0.23149182859113951, -0.20673328745733066,
        -0.20673328745733066, -0.27354492676449965, 0.022753643874041454,
        0.051117924705830591, -0.037738608694049727, -0.060174033360514308,
        -0.062116545610864229, -0.060174033360514308, -0.037738608694049727}},
      {"CC=NN",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.027523461587422325, 0.020875813504979322, -0.19619429462658344,
        -0.32362261344270471}},
      {"c1ccn(=O)cc1",
       PartialChargeMethod::kGasteigerRdkit,
       {-0.050314267336993415, 0.0033698234808808587, 0.17984324932881246,
        -0.17913332896578321, -0.61869351314367182, 0.17984324932881246,
        0.0033698234808808587}},
      {"C[N](=O)(C)C",
       PartialChargeMethod::kGasteigerRdkit,
       {0.067412571901118337, -0.36936221812731657, -0.63336034982935063,
        0.067412571901118337, 0.067412571901118337}},
      {"C[N+]([O-])(C)C",
       PartialChargeMethod::kGasteigerRdkit,
       {0.067412571901118337, -0.36936221812731657, -0.63336034982935063,
        0.067412571901118337, 0.067412571901118337}},
      {"CS(=O)(=O)N=C(C)C",
       PartialChargeMethod::kGasteigerRdkit,
       {0.059891524850840684, 0.24962030662193235, -0.20499017193752961,
        -0.20499017193752961, -0.17374037935827763, 0.025013477382465697,
        -0.025629053191389594, -0.025629053191389594}},
  };
  for (const Reference& ref : references) {
    SCOPED_TRACE(ref.smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(ref.smiles));
    const IWString original = m.smiles();
    auto charges = m.PartialCharges(ref.method);
    ASSERT_NE(charges, nullptr);
    EXPECT_EQ(m.smiles(), original);
    ASSERT_EQ(static_cast<size_t>(m.natoms()), ref.charges.size());
    for (int i = 0; i < m.natoms(); ++i) {
      EXPECT_NEAR(charges[i], ref.charges[i], 1e-6) << i;
    }
  }
}

TEST(PartialCharges, GasteigerModesDiffer) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C[NH3+]"));
  auto historical = m.PartialCharges(PartialChargeMethod::kGasteiger);
  auto rdkit = m.PartialCharges(PartialChargeMethod::kGasteigerRdkit);
  ASSERT_NE(historical, nullptr);
  ASSERT_NE(rdkit, nullptr);
  EXPECT_GT(std::abs(historical[1] - rdkit[1]), 0.1);
}

TEST(PartialCharges, ExplicitAndImplicitHydrogensAgree) {
  for (PartialChargeMethod method : {PartialChargeMethod::kGasteiger,
                                     PartialChargeMethod::kGasteigerRdkit}) {
    for (const char* smiles : {"CCO", "c1ccncc1", "CC(=O)O", "CC(=O)N",
                               "Nc1ccccc1", "CNc1c(C)cccc1C", "C[NH3+]",
                               "C[N+](C)(C)C", "[NH4+]", "CS(=O)(=O)[O-]"}) {
      SCOPED_TRACE(smiles);
      Molecule m;
      ASSERT_TRUE(m.build_from_smiles(smiles));
      const int original_atoms = m.natoms();
      const IWString original = m.unique_smiles();
      auto implicit = m.PartialCharges(method);
      ASSERT_NE(implicit, nullptr);
      EXPECT_EQ(m.natoms(), original_atoms);
      EXPECT_EQ(m.unique_smiles(), original);
      m.make_implicit_hydrogens_explicit();
      auto explicit_h = m.PartialCharges(method);
      ASSERT_NE(explicit_h, nullptr);
      for (int i = 0; i < original_atoms; ++i) {
        EXPECT_NEAR(implicit[i], explicit_h[i], 1e-6);
      }
      double sum = 0.0;
      for (int i = 0; i < m.natoms(); ++i) {
        sum += explicit_h[i];
      }
      EXPECT_NEAR(sum, m.net_formal_charge(), 1e-6);
    }
  }
}

TEST(PartialCharges, OxyanionChargeIsConserved) {
  for (const char* smiles :
       {"CC(=O)[O-]", "CS(=O)(=O)[O-]", "[O-]S(=O)(=O)[O-]"}) {
    SCOPED_TRACE(smiles);
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles(smiles));
    m.make_implicit_hydrogens_explicit();
    auto charges = m.PartialCharges(PartialChargeMethod::kGasteiger);
    ASSERT_NE(charges, nullptr);
    double sum = 0.0;
    for (int i = 0; i < m.natoms(); ++i) {
      sum += charges[i];
    }
    EXPECT_NEAR(sum, m.net_formal_charge(), 1e-6);
  }
}

TEST(PartialCharges, InvalidCachedTypesAreRejected) {
  for (atom_type_t invalid :
       {atom_type_t{25}, atom_type_t{99}, atom_type_t{100},
        std::numeric_limits<atom_type_t>::max()}) {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles("CC"));
    m.allocate_atom_types();
    m.set_atom_type(0, invalid);
    m.set_atom_type(1, 1);
    m.atom_types().set_type("SYBYL");
    for (auto method :
         {PartialChargeMethod::kGasteiger, PartialChargeMethod::kHuckel,
          PartialChargeMethod::kGasteigerHuckel}) {
      EXPECT_EQ(m.PartialCharges(method), nullptr);
    }
  }
}

TEST(PartialCharges, FailureReturnsNoArray) {
  for (auto method :
       {PartialChargeMethod::kAbraham, PartialChargeMethod::kGasteiger,
        PartialChargeMethod::kHuckel, PartialChargeMethod::kGasteigerHuckel}) {
    Molecule m;
    EXPECT_EQ(m.PartialCharges(method), nullptr);
  }
  Molecule disconnected;
  ASSERT_TRUE(disconnected.build_from_smiles("CC.O"));
  EXPECT_EQ(disconnected.PartialCharges(PartialChargeMethod::kAbraham),
            nullptr);
  EXPECT_EQ(disconnected.PartialCharges(static_cast<PartialChargeMethod>(-1)),
            nullptr);
}

TEST(PartialCharges, IndependentOwnership) {
  std::unique_ptr<charge_t[]> first;
  {
    Molecule m;
    ASSERT_TRUE(m.build_from_smiles("CCO"));
    first = m.PartialCharges(PartialChargeMethod::kGasteiger);
    ASSERT_NE(first, nullptr);
    auto second = m.PartialCharges(PartialChargeMethod::kAbraham);
    ASSERT_NE(second, nullptr);
    second[0] = 100;
    EXPECT_NEAR(first[0], -0.041838486154772384, 1e-7);
    m.remove_atom(0);
  }
  EXPECT_NEAR(first[2], -0.3966637147812598, 1e-7);
}

TEST(PartialCharges, ExternalArraysInWriters) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCO ethanol"));
  auto charges = m.PartialCharges(PartialChargeMethod::kGasteiger);
  ASSERT_NE(charges, nullptr);
  std::ostringstream with_charges;
  ASSERT_TRUE(m.write_molecule_mol2(with_charges, charges.get(), "GASTEIGER"));
  EXPECT_NE(with_charges.str().find("GASTEIGER\n"), std::string::npos);
  EXPECT_NE(with_charges.str().find("-0.3967"), std::string::npos);
  std::ostringstream without_charges;
  ASSERT_TRUE(m.write_molecule_mol2(without_charges));
  EXPECT_NE(without_charges.str().find("NO_CHARGES\n"), std::string::npos);
}

TEST(PartialCharges, ImportedChargesAreDiscarded) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCO ethanol"));
  auto charges = m.PartialCharges(PartialChargeMethod::kGasteiger);
  ASSERT_NE(charges, nullptr);
  for (FileType type : {FILE_TYPE_MOL2, FILE_TYPE_MRK}) {
    SCOPED_TRACE(static_cast<int>(type));
    const std::string path = testing::TempDir() + "partial_charges_input_" +
                             std::to_string(static_cast<int>(type));
    {
      std::ofstream output(path);
      ASSERT_TRUE(
          m.write_molecule(output, type, "", charges.get(), "GASTEIGER"));
    }
    iwstring_data_source input(path.c_str());
    ASSERT_TRUE(input.good());
    Molecule restored;
    ASSERT_TRUE(restored.read_molecule_ds(input, type));
    EXPECT_EQ(restored.unique_smiles(), m.unique_smiles());
    std::ostringstream output;
    ASSERT_TRUE(restored.write_molecule_mol2(output));
    EXPECT_NE(output.str().find("NO_CHARGES\n"), std::string::npos);
    std::remove(path.c_str());
  }
}

TEST(PartialCharges, Mol2FormalChargeInterpretationPreserved) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("C[NH3+] methylammonium"));
  const charge_t formal_charges[] = {0, 1};
  const std::string path = testing::TempDir() + "partial_charges_formal.mol2";
  {
    std::ofstream output(path);
    ASSERT_TRUE(m.write_molecule_mol2(output, formal_charges, "USER_CHARGES"));
  }
  Molecule restored;
  iwstring_data_source input(path.c_str());
  tripos::set_mol2_read_charge_column_contains_formal_charges(1);
  const int rc = restored.read_molecule_ds(input, FILE_TYPE_MOL2);
  tripos::set_mol2_read_charge_column_contains_formal_charges(0);
  ASSERT_TRUE(rc);
  EXPECT_EQ(restored.formal_charge(1), 1);
  std::remove(path.c_str());
}

}  // namespace
