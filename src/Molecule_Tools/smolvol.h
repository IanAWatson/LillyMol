#ifndef LILLYMOL_MOLECULE_TOOLS_SMOLVOL_H_
#define LILLYMOL_MOLECULE_TOOLS_SMOLVOL_H_

#include <span>

namespace smolvol {
inline constexpr int kMaxSpheres = 901;

struct Sphere {
  double _x, _y, _z, _radius;
};

// Analytical union-of-spheres volume and exposed area, per input sphere.
// Radii include any desired probe radius. Coordinates are not modified.
// Returns false for invalid input or numerical failure; outputs are unchanged.
// Nonempty input, positive finite radii and matching output sizes required.
// Uses shared legacy workspace: concurrent calls are serialized.
bool Calculate(std::span<const Sphere> spheres, std::span<double> volumes,
               std::span<double> areas);
}  // namespace smolvol
#endif
