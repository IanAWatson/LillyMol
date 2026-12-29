@testset "Molecule iteration and display" begin
    m = Molecule()
    @test isempty(collect(m))
    @test eltype(typeof(m)) === AtomView
    @test length(m) == 0
    @test repr(m) == "Molecule(\"\", 0 atoms, 0 bonds)"
    @test build_from_smiles!(m, "CCO ethanol")
    atoms = collect(m)
    @test atoms isa Vector{AtomView}
    @test length(m) == length(atoms) == 3
    @test atom_number.(atoms) == [0, 1, 2]
    @test atomic_number.(atoms) == [6, 6, 8]
    @test ncon.(atoms) == [1, 2, 1]
    for getter in (atomic_number, formal_charge, isotope, is_aromatic,
                   implicit_hydrogens, explicit_hydrogens, hcount, ncon, connections)
        @test getter.(atoms) == [getter(m, i) for i in 0:2]
    end
    set_isotope!(m, 2, 18)
    @test isotope(atoms[3]) == 18
    set_formal_charge!(m, 2, -1)
    @test formal_charge(atoms[3]) == -1
    @test repr(m) == "Molecule(\"ethanol\", 3 atoms, 2 bonds)"
    @test repr(atoms[3]) == "AtomView(atom=2, atomic_number=8, isotope=18, formal_charge=-1)"
    @test repr(MIME"text/plain"(), m) == repr(m)
    @test repr(MIME"text/plain"(), atoms[3]) == repr(atoms[3])
    @test_throws BoundsError AtomView(m, -1)
    @test_throws BoundsError AtomView(m, 3)
    @test build_from_smiles!(m, "C")
    @test_throws BoundsError atomic_number(atoms[3])
    # The view, not a separate Julia reference, keeps the native molecule alive.
    retained = let parent = Molecule()
        @test build_from_smiles!(parent, "N")
        first(parent)
    end
    GC.gc()
    @test atomic_number(retained) == 7
    @test hcount(retained) == 3
    @test !applicable(getindex, m, 1)
end
