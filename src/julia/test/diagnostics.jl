@testset "Native atomic masses and strict isotope-ignoring weight" begin
    m = MolFromSmiles("[13CH3]CO masses")
    @test atomic_weight(m) isa Vector{Float64}
    @test atomic_weight(m) == atomic_weight.(collect(m))
    @test atomic_exact_masses(m) isa Vector{Union{Nothing,Float64}}
    @test atomic_exact_masses(m) == exact_mass.(collect(m))
    @test exact_mass(m,0) == 12.0
    @test atomic_weight(m,0) ≈ 12.0107 atol=1e-5
    @test exact_mass(m,2) ≈ 15.994915 atol=1e-6
    @test exact_mass(MolFromSmiles("C")) ≈ 16.0313 atol=1e-4
    for (text,expected) in (("C",16.04),("O",18.015),("CCO",46.069))
        molecule = MolFromSmiles(text)
        @test molecular_weight(molecule) ≈ expected atol=0.01
        explicit_atoms_only = sum(atomic_weight(molecule))
        hydrogen = atomic_weight(MolFromSmiles("[H]"),0)
        implicit_count = sum(implicit_hydrogens(molecule,i) for i in 0:natoms(molecule)-1)
        @test molecular_weight(molecule) ≈ explicit_atoms_only + implicit_count*hydrogen atol=1e-5
        expanded = copy(molecule)
        make_implicit_hydrogens_explicit!(expanded)
        @test molecular_weight(expanded) ≈ molecular_weight(molecule) atol=1e-5
    end
    values = atomic_weight(m)
    values[1] = 999
    @test atomic_weight(m,0) ≈ 12.0107 atol=1e-5
    before = isotopes(m)
    @test atomic_weight(m,0) == atomic_weight(MolFromSmiles("C"),0)
    @test molecular_weight_ignore_isotopes(m) ≈ molecular_weight(m) atol=1e-5
    @test isotopes(m) == before
    strict = MolFromSmiles("[13C]")
    @test molecular_weight_ignore_isotopes(strict) == atomic_weight(strict,0)
    @test molecular_weight(strict) > molecular_weight_ignore_isotopes(strict)+3.9
    @test isotopes(strict) == UInt32[13]
    @test implicit_hydrogens_known(strict,0)
    empty = Molecule()
    @test atomic_weight(empty) == Float64[]
    @test atomic_exact_masses(empty) == Union{Nothing,Float64}[]
    @test molecular_weight_ignore_isotopes(empty) == 0
    dummy = MolFromSmiles("*")
    @test exact_mass(dummy,0) === nothing
    @test atomic_exact_masses(dummy) == [nothing]
    for getter in (atomic_weight,exact_mass)
        @test_throws BoundsError getter(m,-1)
        @test_throws BoundsError getter(m,natoms(m))
        @test_throws BoundsError getter(m,big(2)^80)
        @test_throws BoundsError getter(empty,0)
    end
end

@testset "Native electron diagnostics distinguish failure from zero" begin
    for (text,pairs,pi) in (("C",[0],[0]),("N",[1],[2]),("O",[2],[2]),
                           ("C=O",[0,2],[1,3]),("C#N",[0,1],[2,2]))
        m = MolFromSmiles(text)
        @test lone_pair_count(m) == pairs
        @test pi_electrons(m) == pi
        @test lone_pair_count(m) isa Vector{Union{Nothing,Int}}
        @test pi_electrons(m) isa Vector{Union{Nothing,Int}}
        @test lone_pair_count.(collect(m)) == pairs
        @test pi_electrons.(collect(m)) == pi
        @test [lone_pair_count(m,i) for i in 0:natoms(m)-1] == pairs
        @test [pi_electrons(m,i) for i in 0:natoms(m)-1] == pi
    end
    for text in ("*", "[Fe+2]")
        m = MolFromSmiles(text)
        @test lone_pair_count(m,0) === nothing
        @test pi_electrons(m,0) === nothing
        @test lone_pair_count(m) == [nothing]
        @test pi_electrons(m) == [nothing]
    end
    invalid = MolFromSmiles("C")
    for charge in (9,typemax(Int16))
        set_formal_charge!(invalid,0,charge)
        @test lone_pair_count(invalid,0) === nothing
        @test pi_electrons(invalid,0) === nothing
    end
    empty = Molecule()
    @test isempty(lone_pair_count(empty))
    @test isempty(pi_electrons(empty))
    m = MolFromSmiles("CCO")
    old = lone_pair_count(m)
    set_atomic_number!(m,2,7)
    @test old == [0,0,2]
    @test lone_pair_count(m) == [0,0,1]
    for getter in (lone_pair_count,pi_electrons)
        @test_throws BoundsError getter(m,-1)
        @test_throws BoundsError getter(m,natoms(m))
        @test_throws BoundsError getter(empty,0)
    end
end

@testset "Isotope lookup and diagnostic atom-number labels" begin
    m = MolFromSmiles("CCO")
    set_isotopes!(m,UInt32[typemax(UInt32),7,7])
    set_atom_map_number!(m,0,99)
    @test first_atom_with_isotope(m,typemax(UInt32)) == 0
    @test first_atom_with_isotope(m,7) == 1
    @test first_atom_with_isotope(m,0) === nothing
    @test first_atom_with_isotope(m,5) === nothing
    old = isotopes(m)
    @test label_atoms_by_atom_number!(m) === m
    @test isotopes(m) == UInt32[0,1,2]
    @test old == UInt32[typemax(UInt32),7,7]
    @test first_atom_with_isotope(m,0) == 0
    @test first_atom_with_isotope(m,2) == 2
    @test atom_map_number(m,0) == 99
    for invalid in (-1,true,big(2)^80)
        @test_throws ArgumentError first_atom_with_isotope(m,invalid)
    end
    @test first_atom_with_isotope(Molecule(),0) === nothing
    @test label_atoms_by_atom_number!(Molecule()) isa Molecule
end

@testset "Explicit aromaticity perception and validated Kekule repair" begin
    empty = Molecule()
    @test compute_aromaticity_if_needed!(empty) === empty
    @test find_kekule_form!(empty,Bool[])
    @test_throws ArgumentError find_kekule_form!(empty,[1])
    for text in ("c1ccccc1", "n1ccccc1", "c1ccc2ccccc2c1", "[nH]1cccc1")
        m = MolFromSmiles(text)
        key = unique_smiles(m)
        @test compute_aromaticity_if_needed!(m) === m
        @test compute_aromaticity_if_needed!(m) === m
        @test unique_smiles(m) == key
        mask = is_aromatic.(collect(m))
        copy_mask = copy(mask)
        @test find_kekule_form!(m,mask)
        @test mask == copy_mask
        @test unique_smiles(m) == key
        @test valence_ok(m)
    end
    m = MolFromSmiles("C1CCCCC1 repair")
    @test molecular_formula(m) == "C6H12"  # Warm cached H and SMILES before repair.
    before = String(smiles(m))
    @test find_kekule_form!(m,trues(natoms(m)))
    @test aromatic_atom_count(m) == 6
    @test molecular_formula(m) == "C6H6"
    @test String(smiles(m)) != before
    @test name(m) == "repair"
    m = MolFromSmiles("C1CCCCC1")
    atoms = falses(natoms(m))
    bond_mask = trues(nedges(m))
    @test find_kekule_form!(m,atoms;aromatic_bonds=bond_mask)
    @test atoms == falses(natoms(m))
    @test all(bond_mask)
    @test aromatic_atom_count(m) == 6
    m = MolFromSmiles("CC")
    @test !find_kekule_form!(m,[0,0])  # Native finder rejects acyclic input even with no targets.
    @test !find_kekule_form!(m,[1,1])
    @test aromatic_atom_count(m) == 0  # No stale requested-aromatic flags on failure.
    @test valence_ok(m)
    ring = MolFromSmiles("c1ccccc1")
    key = unique_smiles(ring)
    for mask in ([1],fill(2,6),fill(-1,6),fill(1.0,6))
        @test_throws ArgumentError find_kekule_form!(ring,mask)
        @test unique_smiles(ring) == key
    end
    for mask in ([1],fill(2,6),fill(-1,6),fill(1.0,6),"111111")
        @test_throws ArgumentError find_kekule_form!(ring,trues(6);aromatic_bonds=mask)
        @test unique_smiles(ring) == key
    end
end
