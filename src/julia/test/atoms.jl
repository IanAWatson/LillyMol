@testset "Atom access and checked mutation" begin
    molecule = Molecule()
    @test build_from_smiles!(molecule, "CCO")
    @test ncon(molecule, 1) == 2
    @test nedges(molecule) == 2
    @test connections(molecule, 1) == [0, 2]
    @test implicit_hydrogens(molecule, 0) == 3
    @test explicit_hydrogens(molecule, 0) == 0
    @test hcount(molecule, 2) == 1
    @test formal_charge(molecule, 2) == 0
    @test isotope(molecule, 2) == 0
    @test is_aromatic(molecule, 0) === false
    original = smiles(molecule)  # Populate the SMILES cache before mutation.
    @test set_isotope!(molecule, 2, 18) === molecule
    @test isotope(molecule, 2) == 18
    @test smiles(molecule) != original
    @test occursin("18O", smiles(molecule))
    @test set_isotope!(molecule, 2, 0) === molecule
    @test isotope(molecule, 2) == 0
    @test set_isotope!(molecule, 0, typemax(UInt32)) === molecule
    @test isotope(molecule, 0) == typemax(UInt32)
    set_isotope!(molecule, 0, 0)
    @test set_isotopes!(molecule, [0, 2], 1) === molecule
    @test [isotope(molecule, a) for a in 0:2] == [1, 0, 1]
    @test set_isotopes!(molecule, Int[], 1) === molecule
    @test_throws BoundsError set_isotopes!(molecule, [1, 3], 2)
    @test [isotope(molecule, a) for a in 0:2] == [1, 0, 1] # No partial modification.
    for value in (-1, 1.5, true, big(typemax(UInt32)) + 1)
        @test_throws ArgumentError set_isotope!(molecule, 0, value)
        @test_throws ArgumentError set_isotopes!(molecule, [0], value)
    end
    for value in (1.5, true, big(typemax(Int32)) + 1)
        @test_throws ArgumentError set_formal_charge!(molecule, 0, value)
    end
    ammonia = Molecule()
    @test build_from_smiles!(ammonia, "N")
    @test set_formal_charge!(ammonia, 0, 1) === ammonia
    @test formal_charge(ammonia, 0) == 1
    @test occursin("+", smiles(ammonia))
    hydrogen = Molecule()
    @test build_from_smiles!(hydrogen, "[H]O")
    @test explicit_hydrogens(hydrogen, 1) == 1
    @test hcount(hydrogen, 1) == implicit_hydrogens(hydrogen, 1) + 1
    for getter in (atomic_number, formal_charge, isotope, is_aromatic, ncon,
                   implicit_hydrogens, explicit_hydrogens, hcount, connections)
        @test_throws BoundsError getter(molecule, -1)
        @test_throws BoundsError getter(molecule, 3)
        @test_throws BoundsError getter(Molecule(), 0)
    end
end

@testset "Bond snapshots and aromatic types" begin
    molecule = Molecule()
    @test build_from_smiles!(molecule, "C=CC#N.C")
    @test bond_type_between_atoms(molecule, 0, 1) === :double
    @test bond_type_between_atoms(molecule, 1, 2) === :single
    @test bond_type_between_atoms(molecule, 2, 3) === :triple
    @test bond_type_between_atoms(molecule, 0, 4) === nothing
    @test bond_type_between_atoms(molecule, 0, 0) === nothing
    @test_throws BoundsError bond_type_between_atoms(molecule, 0, 5)
    snapshots = bonds(molecule)
    @test length(snapshots) == nedges(molecule) == 3
    @test (a1=snapshots[1].a1,a2=snapshots[1].a2,btype=snapshots[1].btype) ==
          (a1=0,a2=1,btype=:double)
    neighbours = connections(molecule, 1)
    @test build_from_smiles!(molecule, "C")
    @test snapshots[1].btype === :double
    @test neighbours == [0, 2]
    @test isempty(bonds(molecule))
    @test isempty(connections(molecule, 0))
    @test isempty(bonds(Molecule()))
    @test build_from_smiles!(molecule, "c1ccccc1")
    @test all(is_aromatic(molecule, atom) for atom in 0:5)
    @test all(bond.btype === :aromatic for bond in bonds(molecule))
    @test bond_type_between_atoms(molecule, 0, 1) === :aromatic
end
