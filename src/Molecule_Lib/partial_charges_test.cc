#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <vector>

#include "Foundational/data_source/iwstring_data_source.h"

#include "aromatic.h"
#include "molecule.h"

#include "gtest/gtest.h"

using lillymol::PartialChargeMethod;

namespace {
struct Reference {
  const char* smiles;
  PartialChargeMethod method;
  std::vector<double> charges;
};

// Captured from the original molecule-owned calculations before refactoring.
const Reference kReferences[] = {
    {"CCO", PartialChargeMethod::kAbraham, {0.0267742928, 0.125205487, -0.151979774}},
    {"CCO", PartialChargeMethod::kGasteiger, {0.0382364877, 0.182188362, -0.220424846}},
    {"CCO", PartialChargeMethod::kHuckel, {0, 0, 0}},
    {"CCO",
     PartialChargeMethod::kGasteigerHuckel,
     {0.0382364877, 0.182188362, -0.220424846}},
    {"c1ccncc1",
     PartialChargeMethod::kAbraham,
     {0.00630925223, 0.014011886, 0.109030113, -0.252393246, 0.109030113, 0.014011886}},
    {"c1ccncc1",
     PartialChargeMethod::kGasteiger,
     {0.003188428, 0.0206811186, 0.0988837853, -0.242318243, 0.0988837853, 0.0206811186}},
    {"c1ccncc1",
     PartialChargeMethod::kHuckel,
     {0.0388657525, 0.0222741961, 0.0217242334, -0.126862615, 0.0217242334,
      0.0222741961}},
    {"c1ccncc1",
     PartialChargeMethod::kGasteigerHuckel,
     {0.0309590325, 0.038717214, 0.0830306411, -0.274454743, 0.0830306411, 0.038717214}},
    {"C[NH3+]", PartialChargeMethod::kAbraham, {0.0881188139, -0.0881188139}},
    {"C[NH3+]", PartialChargeMethod::kGasteiger, {0.54451102, 0.45548901}},
    {"C[NH3+]", PartialChargeMethod::kHuckel, {0, 1}},
    {"C[NH3+]", PartialChargeMethod::kGasteigerHuckel, {0.54451102, 0.45548901}},
    {"CC(=O)O",
     PartialChargeMethod::kAbraham,
     {0.0722268447, 0.21715723, -0.175965771, -0.113418303}},
    {"CC(=O)O",
     PartialChargeMethod::kGasteiger,
     {0.108885154, 0.301998734, -0.261582792, -0.149301097}},
    {"CC(=O)O",
     PartialChargeMethod::kHuckel,
     {-0.0651821643, 0.164717659, -0.162823409, 0.0632879063}},
    {"CC(=O)O",
     PartialChargeMethod::kGasteigerHuckel,
     {0.100973226, 0.299424887, -0.308969289, -0.0914288312}},
    {"CC.O", PartialChargeMethod::kHuckel, {0, 0, 0}},
};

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

TEST(PartialCharges, FailureReturnsNoArray) {
  for (auto method :
       {PartialChargeMethod::kAbraham, PartialChargeMethod::kGasteiger,
        PartialChargeMethod::kHuckel, PartialChargeMethod::kGasteigerHuckel}) {
    Molecule m;
    EXPECT_EQ(m.PartialCharges(method), nullptr);
  }
  Molecule disconnected;
  ASSERT_TRUE(disconnected.build_from_smiles("CC.O"));
  EXPECT_EQ(disconnected.PartialCharges(PartialChargeMethod::kAbraham), nullptr);
  EXPECT_EQ(disconnected.PartialCharges(PartialChargeMethod::kGasteiger), nullptr);
  EXPECT_EQ(disconnected.PartialCharges(PartialChargeMethod::kGasteigerHuckel), nullptr);
  EXPECT_EQ(disconnected.PartialCharges(static_cast<PartialChargeMethod>(-1)), nullptr);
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
    EXPECT_NEAR(first[0], 0.0382364877, 1e-7);
    m.remove_atom(0);
  }
  EXPECT_NEAR(first[2], -0.220424846, 1e-7);
}

TEST(PartialCharges, ExternalArraysInWriters) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCO ethanol"));
  auto charges = m.PartialCharges(PartialChargeMethod::kGasteiger);
  ASSERT_NE(charges, nullptr);
  std::ostringstream with_charges;
  ASSERT_TRUE(m.write_molecule_mol2(with_charges, charges.get(), "GASTEIGER"));
  EXPECT_NE(with_charges.str().find("GASTEIGER\n"), std::string::npos);
  EXPECT_NE(with_charges.str().find("-0.2204"), std::string::npos);
  std::ostringstream without_charges;
  ASSERT_TRUE(m.write_molecule_mol2(without_charges));
  EXPECT_NE(without_charges.str().find("NO_CHARGES\n"), std::string::npos);
  std::ostringstream msi;
  ASSERT_TRUE(m.write_molecule_msi(msi, "", charges.get()));
  EXPECT_NE(msi.str().find("Charge"), std::string::npos);
}

TEST(PartialCharges, ImportedChargesAreDiscarded) {
  Molecule m;
  ASSERT_TRUE(m.build_from_smiles("CCO ethanol"));
  auto charges = m.PartialCharges(PartialChargeMethod::kGasteiger);
  ASSERT_NE(charges, nullptr);
  for (FileType type : {FILE_TYPE_MOL2, FILE_TYPE_MRK, FILE_TYPE_MSI}) {
    SCOPED_TRACE(static_cast<int>(type));
    const std::string path = testing::TempDir() + "partial_charges_input_" +
                             std::to_string(static_cast<int>(type));
    {
      std::ofstream output(path);
      ASSERT_TRUE(m.write_molecule(output, type, "", charges.get(), "GASTEIGER"));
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
