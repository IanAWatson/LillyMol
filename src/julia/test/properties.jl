@testset "Molecular identity, formula and validation" begin
    m, equivalent = Molecule(), Molecule()
    @test build_from_smiles!(m, "CCO ethanol")
    @test build_from_smiles!(equivalent, "OCC")
    @test unique_smiles(m) == unique_smiles(equivalent)
    @test name(m) == "ethanol"
    @test molecular_formula(m) == "C2OH6"
    @test molecular_weight(m) isa Float64
    @test molecular_weight(m) ≈ 46.069 atol=0.01
    @test valence_ok(m) === true
    @test all(valence_ok, m)
    @test valence_ok(m, 0) === true
    set_isotope!(m, 0, 10000)
    @test molecular_weight(m) ≈ molecular_weight(equivalent)
    @test unique_smiles(m) != unique_smiles(equivalent)
    @test build_from_smiles!(m, "FC(F)(F)(F)F")
    @test valence_ok(m) === false
    @test valence_ok(m, 1) === false
    for getter in (valence_ok, fragment_membership)
        @test_throws BoundsError getter(m, -1)
        @test_throws BoundsError getter(m, natoms(m))
    end
    @test build_from_smiles!(m, "[CH3:7][OH:8]")
    @test !occursin(":7", unique_smiles(m))
    @test occursin(":7", smiles(m))
    @test occursin(":8", smiles(m))
    @test molecular_formula(m) == "COH4"
end

@testset "Owned fragment membership snapshots" begin
    m = Molecule()
    @test number_fragments(m) == 0
    @test fragment_membership(m) == Int[]
    @test fragment_membership(m) isa Vector{Int}
    @test build_from_smiles!(m, "CC.O.[Na+]")
    @test number_fragments(m) == 3
    labels = fragment_membership(m)
    @test labels == [0, 0, 1, 2]
    @test [fragment_membership(m, a) for a in 0:3] == labels
    @test fragment_membership.(collect(m)) == labels
    labels[1] = 99
    @test fragment_membership(m, 0) == 0
    @test build_from_smiles!(m, "c1ccccc1")
    @test number_fragments(m) == 1
    @test fragment_membership(m) == zeros(Int, 6)
    @test labels == [99, 0, 1, 2]
    @test build_from_smiles!(m, "C.C")
    @test number_fragments(m) == 2
    @test fragment_membership(m) == [0, 1]
end
