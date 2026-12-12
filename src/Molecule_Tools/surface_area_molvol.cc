/*
  interface to molvol
*/

#include <cmath>
#include <memory>
#include <vector>
#include <iostream>

#include "Molecule_Lib/molecule.h"

#include "surface_area_molvol.h"
#include "smolvol.h"
#include "jwrandom_preset_array.h"

using std::cerr;
using std::endl;

Surface_Area_Molvol::Surface_Area_Molvol ()
{
  _vdw_radius_type = IW_VDW_MOLVOL;

  _random_number_counter = 0;

  _probe_radius = 1.40;

  _molecules_processed = 0;
  _molecules_wobbled = 0;

  _max_wobble = 20;

  _wobble_amplitude = 0.05;

  _wobble_first = 1;

  _wobbled.resize (_max_wobble + 2);

  _save_coordinates = 1;

  return;
};

int
Surface_Area_Molvol::report (std::ostream & os) const
{
  os << "Surface_Area_Molvol::report: " <<  _molecules_processed << " molecules processed, " << _molecules_wobbled << " wobbled\n";

  if (_wobble_first)
    os << "All molecules wobbled before computation\n";

  for (int i = 0; i < _wobbled.number_elements (); i++)
  {
    int w = _wobbled.item (i);      // operator [] is non-const

    if (w)
        os << w << " molecules wobbled " << i << " times\n";
  }

  return os.good ();
}

/*
  We want to ensure that when we perturb the molecule, we actually move it.
  This function generates an offset that is somewhere between 0.1 and 1.0 of
  amplitude, or the same as a negative
*/

static coord_t
delta (coord_t amplitude, int counter)
{
  auto r = random_number_preset_array [counter];
  //  cout<<r<<" ";

  if (r < 0.0)
  {
    return -( amplitude * 0.2 - r * 0.8 * amplitude );
  }
  else
  {
    return  ( amplitude * 0.2 + r * 0.8 * amplitude );
  }
}

void
Surface_Area_Molvol::_wobble_structure (Molecule & m)
{
//cerr << "Wobbling structure, amplitude " << wobble_amplitude << endl;
  int matoms = m.natoms ();
  for (int i = 0; i < matoms; i++)
  {
    const Atom * a = m.atomi (i);

    coord_t x = a->x () + delta (_wobble_amplitude, _random_number_counter*3);
    coord_t y = a->y () + delta (_wobble_amplitude, _random_number_counter*3 +1);
    coord_t z = a->z () + delta (_wobble_amplitude, _random_number_counter*3 +2);

    _random_number_counter++;
    if (_random_number_counter>=MAX_RANDOM_NUMBER_TRIPLE)
      _random_number_counter = 0;

    m.setxyz (i, x, y, z);
  }

  return;
}

extern int verbose;

int
Surface_Area_Molvol::_molvol(Molecule& m, const vdw_radius_t* radii,
                           area_t* area, area_t& total_area, volume_t& volume) {
  const int matoms = m.natoms();
  std::vector<smolvol::Sphere> spheres(matoms);
  std::vector<double> atomic_volumes(matoms);
  for (int i = 0; i < matoms; ++i) {
    spheres[i]._radius = radii[i] + _probe_radius;
    if (!std::isfinite(spheres[i]._radius) || spheres[i]._radius <= 0) {
      return 0;
    }
  }

  int wobbles_this_molecule = 0;
  while (true) {
    for (int i = 0; i < matoms; ++i) {
      const Atom& atom = m.atom(i);
      spheres[i]._x = atom.x();
      spheres[i]._y = atom.y();
      spheres[i]._z = atom.z();
    }
    if (smolvol::Calculate(spheres, atomic_volumes, std::span<double>(area, matoms))) {
      break;
    }
    if (wobbles_this_molecule == _max_wobble) {
      return 0;
    }
    ++wobbles_this_molecule;
    if (verbose) {
      cerr << "Molecule needs to be wobbled " << wobbles_this_molecule << endl;
    }
    _wobble_structure(m);
  }

  _wobbled[wobbles_this_molecule]++;
  if (wobbles_this_molecule > 0) {
    ++_molecules_wobbled;
  }
  volume = 0.0;
  total_area = 0.0;
  for (int i = 0; i < matoms; ++i) {
    volume += atomic_volumes[i];
    total_area += area[i];
  }
  return 1;
}

int
Surface_Area_Molvol::surface_area(Molecule & m,
                                  area_t * area,
                                  area_t & total_area,
                                  volume_t & volume)
{
  int matoms = m.natoms ();

  if (matoms == 0 || matoms > smolvol::kMaxSpheres || area == nullptr ||
      _max_wobble < 0 || !std::isfinite(_probe_radius) || _probe_radius < 0)
  {
    cerr << "Surface_Area_Molvol::compute_surface_area: invalid input, atom count " << matoms << " in '" << m.name () << "'\n";
    return 0;
  }

  for (const Atom* atom : m) {
    if (!std::isfinite(atom->x()) || !std::isfinite(atom->y()) ||
        !std::isfinite(atom->z())) {
      cerr << "Surface_Area_Molvol::surface_area: non-finite coordinates\n";
      return 0;
    }
  }
  std::vector<vdw_radius_t> radii(matoms);
  if (! assign_vdw_radii (m, _vdw_radius_type, radii.data()))
  {
    cerr << "Cannot assign Van der Walls radii, type " << _vdw_radius_type << endl;
    return 0;
  }

  _molecules_processed++;

  std::unique_ptr<Coordinates[]> coords;

  if (_save_coordinates)
  {
    coords = std::make_unique<Coordinates[]>(matoms);
    m.get_coords(coords.get());
  }
  else
    coords = nullptr;

  if (_wobble_first)
    _wobble_structure (m);    // found things work better if we do a first wobble

  int rc = _molvol(m, radii.data(), area, total_area, volume);

  if (nullptr != coords)
  {
    m.setxyz(coords.get());
  }

  return rc;
}
