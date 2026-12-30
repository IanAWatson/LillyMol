function chemical_molecule(text)
    m = Molecule()
    @test build_from_smiles!(m, text)
    return m
end

@testset "Atomic labels, bond-order properties and charge summaries" begin
    m = chemical_molecule("CC(=O)N.C#N.[Na+].[Cl-]")
    @test atomic_numbers(m) == [6, 6, 8, 7, 6, 7, 11, 17]
    @test atomic_numbers(m) isa Vector{Int}
    @test (@inferred atomic_numbers(m)) == [6, 6, 8, 7, 6, 7, 11, 17]
    @test atomic_symbol.(collect(m)) == ["C", "C", "O", "N", "C", "N", "Na", "Cl"]
    @test nbonds(m) == [1, 4, 2, 1, 3, 3, 0, 0]
    @test unsaturation(m) == [0, 1, 1, 0, 2, 2, 0, 0]
    @test saturated(m) == [true, false, false, true, false, false, true, true]
    @test nbonds(m) isa Vector{Int}
    @test unsaturation(m) isa Vector{Int}
    @test saturated(m) isa Vector{Bool}
    @test net_formal_charge(m) == 0
    @test number_formal_charges(m) == 2
    @test has_formal_charges(m) === true
    for (bulk, scalar) in ((nbonds, nbonds), (unsaturation, unsaturation), (saturated, saturated))
        @test bulk(m) == [scalar(m, i) for i in 0:natoms(m)-1]
        @test bulk(m) == scalar.(collect(m))
    end
    @test isotopes(m) == zeros(UInt32, natoms(m))
    @test isotopes(m) isa Vector{UInt32}
    @test number_isotopic_atoms(m) == 0
    set_isotope!(m, 0, typemax(UInt32))
    set_isotope!(m, 1, 10000)
    @test isotopes(m)[1:2] == UInt32[typemax(UInt32), 10000]
    @test number_isotopic_atoms(m) == 2
    labels = isotopes(m)
    labels[1] = 0
    @test isotope(m, 0) == typemax(UInt32)
    numbers = atomic_numbers(m)
    numbers[1] = 0
    @test atomic_number(m, 0) == 6
    set_formal_charge!(m, 6, 0)
    @test net_formal_charge(m) == -1
    @test number_formal_charges(m) == 1
    for getter in (atomic_symbol, nbonds, saturated, unsaturation, hybridization)
        @test_throws BoundsError getter(m, -1)
        @test_throws BoundsError getter(m, natoms(m))
        @test_throws BoundsError getter(Molecule(), 0)
    end
    empty = Molecule()
    for (getter, type) in ((atomic_numbers, Int), (isotopes, UInt32), (nbonds, Int),
                           (unsaturation, Int), (saturated, Bool), (hybridization, Symbol),
                           (bond_conjugation, Bool))
        @test getter(empty) == type[]
        @test getter(empty) isa Vector{type}
    end
    @test net_formal_charge(empty) == 0
    @test number_formal_charges(empty) == 0
    @test number_isotopic_atoms(empty) == 0
    @test has_formal_charges(empty) === false
end

@testset "Hybridisation and graph-based bond conjugation" begin
    cases = [("C", 0, :sp3), ("C#N", 0, :sp), ("C#N", 1, :sp),
             ("C=C=C", 1, :sp), ("CC(=O)N", 3, :sp2), ("CN(C)C", 1, :sp3),
             ("c1ccncc1", 3, :sp2), ("CS(=O)(=O)N", 4, :sp3),
             ("CS(=O)(=O)NC(=O)C", 4, :sp2), ("[NH4+]", 0, :sp3)]
    for (text, atom, expected) in cases
        m = chemical_molecule(text)
        before = unique_smiles(m)
        @test hybridization(m, atom) === expected
        @test (@inferred hybridization(m)) == hybridization(m)
        @test hybridization(m) == [hybridization(m, i) for i in 0:natoms(m)-1]
        @test hybridization.(collect(m)) == hybridization(m)
        @test unique_smiles(m) == before
    end
    for (text, expected) in (("CC(=O)N", [false, true, true]),
                              ("C=CC=C", [true, true, true]),
                              ("CN(=O)=O", [false, true, true]),
                              ("C[N+](=O)[O-]", [false, true, true]),
                              ("CCC", [false, false]))
        m = chemical_molecule(text)
        flags = bond_conjugation(m)
        @test flags == expected
        @test flags isa Vector{Bool}
        @test length(flags) == length(bonds(m))
        @test build_from_smiles!(m, "CC")
        @test flags == expected
        @test bond_conjugation(m) == [false]
    end
    aromatic = chemical_molecule("Cc1ccccc1")
    flags = bond_conjugation(aromatic)
    @test sum(flags) == 6
    @test all(flag == (bond.btype === :aromatic) for (bond, flag) in zip(bonds(aromatic), flags))
    @test unsaturation(aromatic) == nbonds(aromatic) .- ncon.(collect(aromatic))
end

@testset "Owned partial-charge arrays and method selection" begin
    m = chemical_molecule("CCO ethanol")
    before = unique_smiles(m)
    original_types = atomic_numbers(m)
    original_charge = net_formal_charge(m)
    original_name = name(m)
    original_isotopes = isotopes(m)
    methods = (:abraham, :gasteiger, :gasteiger_rdkit, :huckel, :gasteiger_huckel)
    for method in methods
        charges = partial_charges(m; method)
        @test charges isa Vector{Float32}
        @test length(charges) == natoms(m)
        @test all(isfinite, charges)
        @test charges ≈ partial_charges(m, method) atol=1e-6
        @test unique_smiles(m) == before
        @test atomic_numbers(m) == original_types
        @test net_formal_charge(m) == original_charge
        @test name(m) == original_name
        @test isotopes(m) == original_isotopes
        expected = copy(charges)
        charges[1] = 123
        @test partial_charges(m; method) ≈ expected atol=1e-6
        @test_throws ArgumentError partial_charges(Molecule(); method)
    end
    @test partial_charges(m) ≈ partial_charges(m; method=:gasteiger) atol=1e-6
    @test partial_charges(m; method=:abraham) ≈ Float32[0.0267743, 0.1252055, -0.1519798] atol=1e-6
    @test partial_charges(m; method=:huckel) ≈ zeros(Float32, 3) atol=1e-6
    saved = partial_charges(m)
    expected = copy(saved)
    @test build_from_smiles!(m, "C")
    GC.gc()
    @test saved == expected
    @test length(partial_charges(m)) == 1
    for invalid in (:unknown, "gasteiger", nothing, missing, 1)
        @test_throws ArgumentError partial_charges(m; method=invalid)
    end
    unsupported = chemical_molecule("[U]")
    @test_throws ArgumentError partial_charges(unsupported; method=:gasteiger_rdkit)
end
