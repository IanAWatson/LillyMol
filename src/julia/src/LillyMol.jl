"""Molecular operations backed by LillyMol C++. Atom identifiers are zero-based."""
module LillyMol
using CxxWrap
using Libdl
export Molecule, build_from_smiles!, natoms, smiles, atomic_number, name

const binding_library = joinpath(@__DIR__, "..", "lib", "lillymol_minimal.so")
@wrapmodule(() -> binding_library)
function __init__()
    @initcxx
end

"""
    Molecule()

Create an empty molecule owned by Julia's garbage collector.
Construct a molecule, then populate it with [`build_from_smiles!`](@ref), or use
[`MolFromSmiles`](@ref) to construct and parse in one call.
"""
Molecule

"""
    build_from_smiles!(m::Molecule, text::AbstractString) -> Bool

Replace the molecule contents by parsing a SMILES string.
Return `true` on success and `false` on failure. The molecule may be partially
modified after failure; discard it or rebuild it before further use.

```julia
m = Molecule()
build_from_smiles!(m, "CO")
```
"""
build_from_smiles!

"""
    natoms(m::Molecule) -> Integer

Return the number of atoms in the molecule.
Implicit hydrogens are not counted. Explicit hydrogen atoms are counted.
"""
natoms

"""
    smiles(m::Molecule) -> String

Return a SMILES representation of the molecule.
The returned string owns its storage independently of the molecule. This is
ordinary SMILES, not a canonical structural identity key.
"""
smiles

"""
    name(m::Molecule) -> String

Return the molecule identifier as an independently owned string.
For SMILES input this is the text following the SMILES; for SDF input it is the
molecule title unless the reader has been configured otherwise.
"""
name

"""
    atomic_number(m::Molecule, atom::Integer) -> Integer

Return the atomic number of the atom with the given zero-based identifier.
Valid identifiers are `0:natoms(m)-1`; invalid identifiers raise `BoundsError`.

```julia
m = Molecule()
build_from_smiles!(m, "CO")
atomic_number(m, 0)  # 6
atomic_number(m, 1)  # 8
```
"""
function atomic_number(m::Molecule, atom::Integer)
    return _atomic_number(m, _atom_index(m, atom))
end
include("atoms.jl")
include("iteration.jl")
include("bonds.jl")
include("properties.jl")
include("chemical_properties.jl")
include("graph.jl")
include("geometry.jl")
include("editing.jl")
include("representations.jl")
include("chemistry.jl")
include("diagnostics.jl")
include("metadata.jl")
include("io.jl")
include("substructure.jl")
include("standardise.jl")
include("descriptors.jl")
include("fingerprints.jl")
include("reactions.jl")
include("rings.jl")
include("atom_typing.jl")
include("symmetry.jl")
include("chirality.jl")

end
