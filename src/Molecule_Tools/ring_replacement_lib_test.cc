#include "Molecule_Tools/ring_replacement_lib.h"

#include <filesystem>
#include <fstream>

#include "Molecule_Lib/molecule.h"

#include "gtest/gtest.h"

namespace {
TEST(RingReplacementLibrary, ReturnedProductsOutliveSourceStorage) {
  const auto path = std::filesystem::path(testing::TempDir()) / "replacement.textproto";
  {
    std::ofstream output(path);
    output
        << R"(smi: "[1CH]1=CC=[1CH]C=C1" smt: "[ax2r6D3]1:[ax2r6D2]:[ax2r6D2]:[ax2r6D3]:[ax2r6D2]:[ax2r6D2]:1" id: "example" n: 100 conn: true usmi: "[1cH]1cc[1cH]cc1")"
        << '\n';
  }
  ring_replacement::RingReplacement replacement;
  replacement.set_remove_isotopes(true);
  ASSERT_EQ(replacement.ReadReplacementRings(path.string()), 1u);
  Molecule starting;
  ASSERT_TRUE(starting.build_from_smiles("Nc1ccc(C)cc1 parent"));
  const IWString expected(starting.unique_smiles());
  // Repeated calls exercise disposal of the parent copy and all source product
  // allocations. LeakSanitizer also checks this path when linked with LSan.
  for (int i = 0; i < 20; ++i) {
    auto products = replacement.Process(starting);
    ASSERT_EQ(products.size(), 1u);
    EXPECT_EQ(products[0].unique_smiles(), expected);
    EXPECT_TRUE(products[0].valence_ok());
    EXPECT_EQ(starting.name(), "parent");
    products[0].set_name("changed product");
    EXPECT_EQ(starting.name(), "parent");
  }
  std::filesystem::remove(path);
}
}  // namespace
