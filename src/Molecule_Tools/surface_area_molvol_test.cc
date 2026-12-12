#include "Molecule_Tools/surface_area_molvol.h"

#include <cmath>
#include <limits>
#include <vector>

#include "Molecule_Lib/molecule.h"

#include "gtest/gtest.h"

// The legacy wrapper uses the application's verbosity flag.
int verbose = 0;

namespace {
TEST(SurfaceAreaMolvol, SingleCarbonAndCoordinateRestoration) {
  Molecule mol;
  ASSERT_TRUE(mol.build_from_smiles("C"));
  mol.setxyz(0, 1.0, 2.0, 3.0);
  Surface_Area_Molvol calculator;
  double radius;
  ASSERT_TRUE(assign_vdw_radii(mol, IW_VDW_MOLVOL, &radius));
  radius += 1.4;
  double atom_area, area, volume;
  ASSERT_TRUE(calculator.surface_area(mol, &atom_area, area, volume));
  const double pi = std::acos(-1.0);
  EXPECT_NEAR(area, 4 * pi * radius * radius, 1e-10);
  EXPECT_NEAR(volume, 4 * pi * radius * radius * radius / 3, 1e-10);
  EXPECT_EQ(area, atom_area);
  EXPECT_EQ(mol.x(0), 1.0);
  EXPECT_EQ(mol.y(0), 2.0);
  EXPECT_EQ(mol.z(0), 3.0);
}

TEST(SurfaceAreaMolvol, CoordinatesRestoredAfterFailedCalculation) {
  Molecule mol;
  std::vector<Coordinates> before;
  for (int i = 0; i < 500; ++i) {
    const atom_number_t atom = mol.add(new Atom(6));
    mol.setxyz(atom, 0.001 * (i % 10), 0.001 * ((i / 10) % 10), 0.001 * (i / 100));
    before.push_back(*mol.atomi(atom));
  }
  Surface_Area_Molvol calculator;
  calculator.set_max_wobble(0);
  std::vector<double> atom_area(500);
  double area = -1, volume = -1;
  // The initial wobble still happens, then the dense plane set exceeds the
  // fixed workspace. Original coordinates must be restored on failure too.
  EXPECT_FALSE(calculator.surface_area(mol, atom_area.data(), area, volume));
  for (int i = 0; i < mol.natoms(); ++i) {
    EXPECT_EQ(mol.x(i), before[i].x());
    EXPECT_EQ(mol.y(i), before[i].y());
    EXPECT_EQ(mol.z(i), before[i].z());
  }
}

TEST(SurfaceAreaMolvol, RejectInvalidInputWithoutStoppingProcess) {
  Surface_Area_Molvol calculator;
  Molecule mol;
  double atom_area = -1, area = -2, volume = -3;
  EXPECT_FALSE(calculator.surface_area(mol, &atom_area, area, volume));
  ASSERT_TRUE(mol.build_from_smiles("C"));
  EXPECT_FALSE(calculator.surface_area(mol, nullptr, area, volume));
  calculator.set_probe_radius(-1);
  EXPECT_FALSE(calculator.surface_area(mol, &atom_area, area, volume));
  calculator.set_probe_radius(0);
  calculator.set_max_wobble(-1);
  EXPECT_FALSE(calculator.surface_area(mol, &atom_area, area, volume));
  calculator.set_max_wobble(0);
  mol.setxyz(0, std::numeric_limits<float>::quiet_NaN(), 0, 0);
  EXPECT_FALSE(calculator.surface_area(mol, &atom_area, area, volume));
  EXPECT_EQ(area, -2);
  EXPECT_EQ(volume, -3);
  mol.setxyz(0, 0, 0, 0);
  EXPECT_TRUE(calculator.surface_area(mol, &atom_area, area, volume));
}
}  // namespace
