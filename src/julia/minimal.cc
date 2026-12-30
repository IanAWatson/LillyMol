#include <string>

#include "jlcxx/jlcxx.hpp"
#include "julia/atom_typing.h"
#include "julia/chemical_properties.h"
#include "julia/chirality.h"
#include "julia/io.h"
#include "julia/graph.h"
#include "julia/geometry.h"
#include "julia/editing.h"
#include "julia/properties.h"
#include "julia/reactions.h"
#include "julia/representations.h"
#include "julia/rings.h"
#include "julia/fingerprints.h"
#include "julia/descriptors.h"
#include "julia/atoms.h"
#include "julia/bonds.h"
#include "julia/standardise.h"
#include "julia/substructure.h"
#include "julia/symmetry.h"
#include "Molecule_Lib/aromatic.h"
#include "Molecule_Lib/molecule.h"

JLCXX_MODULE define_julia_module(jlcxx::Module& mod) {
  set_global_aromaticity_type(Daylight);
  mod.add_type<Molecule>("Molecule")
      .constructor<>()
      .method("build_from_smiles!", [](Molecule& m, const std::string& smiles) {
        return m.build_from_smiles(smiles.c_str()) != 0;
      })
      .method("natoms", [](const Molecule& m) { return m.natoms(); })
      .method("smiles", [](Molecule& m) {
        const IWString& s = m.smiles();
        return std::string(s.rawchars(), s.length());
      })
      .method("name", [](const Molecule& m) {
        const IWString& s = m.name();
        return std::string(s.rawchars(), s.length());
      })
      .method("_atomic_number", [](const Molecule& m, int atom) {
        return atom >= 0 && atom < m.natoms() ? m.atomic_number(atom) : -1;
      });
  BindJuliaAtoms(mod);
  BindJuliaBonds(mod);
  BindJuliaProperties(mod);
  BindJuliaRepresentations(mod);
  BindJuliaChemicalProperties(mod);
  BindJuliaGraph(mod);
  BindJuliaGeometry(mod);
  BindJuliaEditing(mod);
  BindJuliaIo(mod);
  BindJuliaSubstructure(mod);
  BindJuliaStandardise(mod);
  BindJuliaDescriptors(mod);
  BindJuliaFingerprints(mod);
  BindJuliaReactions(mod);
  BindJuliaRings(mod);
  BindJuliaAtomTyping(mod);
  BindJuliaSymmetry(mod);
  BindJuliaChirality(mod);
}
