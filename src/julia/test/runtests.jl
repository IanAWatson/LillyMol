using Test
using LillyMol
@testset "Minimal LillyMol binding" begin
    m = Molecule()
    @test build_from_smiles!(m, "CO")
    @test natoms(m) == 2
    @test atomic_number(m, 0) == 6
    @test atomic_number(m, 1) == 8
    @test_throws BoundsError atomic_number(m, -1)
    @test_throws BoundsError atomic_number(m, 2)
    @test !isempty(smiles(m))
    for i in 1:1000
        temporary = Molecule()
        @test build_from_smiles!(temporary, "c1ccccc1")
    end
    GC.gc()
    @test natoms(m) == 2
end

@testset "Molecule cases" begin
    for (text, expected_atoms) in [("C", 1), ("C.C", 2), ("[NH4+]", 1),
                                   ("c1ccccc1", 6), ("c1ccc2ccccc2c1", 10)]
        molecule = Molecule()
        @test build_from_smiles!(molecule, text)
        @test natoms(molecule) == expected_atoms
    end
end

include("documentation.jl")
include("runtime_check.jl")
include("io.jl")
include("substructure.jl")
include("atoms.jl")
include("writer.jl")
include("standardise.jl")
include("descriptors.jl")
include("fingerprints.jl")
include("reactions.jl")
include("reaction_text.jl")
include("reaction_reagents.jl")
include("reaction_additions.jl")
include("reaction_controls.jl")
include("rings.jl")
include("atom_typing.jl")

include("iteration.jl")

include("properties.jl")

include("graph.jl")
include("python_members.jl")

include("chemical_properties.jl")

include("editing.jl")

include("geometry.jl")

include("symmetry.jl")

include("chirality.jl")

include("chemistry.jl")

include("benchmark_workloads.jl")

include("graph_workloads.jl")

include("inspection.jl")

include("representations.jl")

include("preparation.jl")

include("bonds.jl")

include("diagnostics.jl")

include("metadata.jl")
