@testset "SMILES factories, parsing failures and ownership" begin
    m = MolFromSmiles("CCO ethanol")
    @test m isa Molecule
    @test name(m) == "ethanol"
    @test molecular_formula(m) == "C2OH6"
    @test MolFromSmiles("not_a_smiles") === nothing
    @test_throws ArgumentError MolFromSmiles("C\0O")
    @test_throws ArgumentError MolFromSmiles(["C", "C\0O"])
    text = "xCCOy"
    @test natoms(MolFromSmiles(SubString(text, 2, 4))) == 3
    molecules = MolFromSmiles(["CO one", "not_a_smiles", "[NH4+] two", "c1ccccc1"])
    @test molecules isa Vector{Union{Nothing,Molecule}}
    @test isnothing(molecules[2])
    @test natoms(molecules[1]) == 2
    @test name(molecules[3]) == "two"
    @test atomic_number(molecules[3], 0) == 7
    @test isempty(MolFromSmiles(String[]))
    @test MolFromSmiles(String[]) isa Vector{Union{Nothing,Molecule}}
    GC.gc()
    @test smiles(molecules[1]) == "CO"
    # Repeated mixed success/failure exercises transfer and collection of boxes.
    for _ in 1:25
        batch = MolFromSmiles(["CC", "N", "O"])
        @test natoms.(batch) == [2, 1, 1]
    end
    @test set_name!(m, "new identifier") === m
    @test name(m) == "new identifier"
    @test_throws ArgumentError set_name!(m, "bad\0name")
    @test name(m) == "new identifier"
end

@testset "Independent native copies and Julia deepcopy aliases" begin
    m = MolFromSmiles("F[C@H](Cl)[13CH3] example")
    original = unique_smiles(m)
    for independent in (copy(m), deepcopy(m))
        @test independent !== m
        @test unique_smiles(independent) == original
        @test name(independent) == name(m)
        @test set_isotope!(independent, 0, 18) === independent
        @test isotope(m, 0) == 0
    end
    references = deepcopy([m, m])
    @test references[1] === references[2]
    @test references[1] !== m
    @test natoms(copy(Molecule())) == 0
    @test natoms(deepcopy(Molecule())) == 0
end

@testset "Atom and bond editing, validation and cache invalidation" begin
    m = Molecule()
    @test add_atom!(m, 6) == 0
    @test add_atom!(m, 8) == 1
    @test add_bond!(m, 0, 1) === m
    @test unique_smiles(m) == unique_smiles(MolFromSmiles("CO"))
    @test add_atom!(m, 7) == 2
    @test add_bond!(m, 1, 2, :single) === m
    @test bonds_between(m, 0, 2) == 2
    @test set_atomic_number!(m, 1, 6) === m
    @test set_bond_type_between_atoms!(m, 1, 2, :triple) === m
    @test bond_type_between_atoms(m, 1, 2) === :triple
    @test unique_smiles(m) == unique_smiles(MolFromSmiles("CC#N"))
    @test valence_ok(m)
    before = unique_smiles(m)
    for z in (-1, 119, typemax(Int32), big(typemax(Int32))+1, 1.5, true)
        @test_throws ArgumentError add_atom!(m, z)
        @test_throws ArgumentError set_atomic_number!(m, 0, z)
        @test unique_smiles(m) == before
    end
    for type in (:aromatic, :unknown, "single", 1, nothing)
        @test_throws ArgumentError add_bond!(m, 0, 2, type)
        @test_throws ArgumentError set_bond_type_between_atoms!(m, 0, 1, type)
    end
    @test_throws ArgumentError add_bond!(m, 0, 0)
    @test_throws ArgumentError add_bond!(m, 0, 1)
    @test_throws ArgumentError set_bond_type_between_atoms!(m, 0, 2, :single)
    @test_throws ArgumentError remove_bond_between_atoms!(m, 0, 2)
    @test_throws ArgumentError remove_bond_between_atoms!(m, 0, 0)
    @test unique_smiles(m) == before
    for edit in (add_bond!, remove_bond_between_atoms!)
        @test_throws BoundsError edit(m, -1, 0)
        @test_throws BoundsError edit(m, 0, 3)
    end
    @test_throws BoundsError set_atomic_number!(m, 3, 6)
    @test_throws BoundsError set_bond_type_between_atoms!(m, 0, 3, :single)
    @test remove_bond_between_atoms!(m, 1, 2) === m
    @test number_fragments(m) == 2
    @test bonds_between(m, 0, 2) == -1
    @test remove_all_bonds!(m) === m
    @test nedges(m) == 0
    @test number_fragments(m) == 3
    @test remove_atom!(m, 1) === m
    @test atomic_numbers(m) == [6, 7]
    @test remove_atoms!(m, [0, 1]) === m
    @test natoms(m) == 0
    @test remove_all_bonds!(m) === m
    @test add_atom!(m, 0) == 0
    @test atomic_number(m, 0) == 0
    @test remove_atom!(m, 0) === m
    @test natoms(m) == 0
end

@testset "Selections use original atom IDs and validate before editing" begin
    m = MolFromSmiles("COCNCC")
    before = unique_smiles(m)
    @test_throws BoundsError remove_atoms!(m, [0, 99])
    @test unique_smiles(m) == before
    @test_throws BoundsError remove_atom!(m, -1)
    @test remove_atoms!(m, Int[]) === m
    @test remove_atoms!(m, [4, 1, 4]) === m
    @test atomic_numbers(m) == [6, 6, 7, 6]
    @test number_fragments(m) == 3
    @test remove_atoms!(m, [3, 2, 1, 0]) === m
    @test natoms(m) == 0
end

@testset "Subsets, molecule addition and component ownership" begin
    parent = MolFromSmiles("CCO.N.[Na+] parent")
    parent_key = unique_smiles(parent)
    subset = create_subset(parent, [2, 0, 2, 1])
    @test atomic_numbers(subset) == [6, 6, 8]
    @test unique_smiles(subset) == unique_smiles(MolFromSmiles("CCO"))
    @test name(subset) == ""
    @test natoms(create_subset(parent, Int[])) == 0
    @test natoms(create_subset(Molecule(), Int[])) == 0
    @test_throws BoundsError create_subset(parent, [0, 5])
    @test unique_smiles(parent) == parent_key
    fragments = create_components(parent)
    @test fragments isa Vector{<:Molecule}
    @test length(fragments) == 3
    @test natoms.(fragments) == [3, 1, 1]
    @test atomic_number(fragments[2], 0) == 7
    @test atomic_number(fragments[3], 0) == 11
    @test unique_smiles(parent) == parent_key
    @test create_components(Molecule()) === nothing
    @test create_components(subset) === nothing
    @test set_isotope!(fragments[1], 0, 13) === fragments[1]
    @test isotope(parent, 0) == 0
    @test add_molecule!(subset, fragments[2]) === subset
    @test natoms(subset) == 4
    @test atomic_number(subset, 3) == 7
    @test number_fragments(subset) == 2
    @test natoms(fragments[2]) == 1
    @test add_molecule!(subset, Molecule()) === subset
    @test add_molecule!(subset, subset) === subset
    @test natoms(subset) == 8
    @test number_fragments(subset) == 4
    retained = let local_parent = MolFromSmiles("CO.N")
        create_components(local_parent)
    end
    GC.gc()
    @test natoms.(retained) == [2, 1]
    @test unique_smiles(retained[1]) == unique_smiles(MolFromSmiles("CO"))
end

@testset "Targeted molecular editing helpers" begin
    m = MolFromSmiles("CC(C)O")
    set_user_data_key!(m, 9)
    set_atom_user_data_key!(m, 1, 7)
    @test remove_bonds_to_atom!(m, 1) === m
    @test natoms(m) == 4
    @test nedges(m) == 0
    @test number_fragments(m) == 4
    @test user_data_key(m) == 9
    @test atom_user_data_key(m, 1) == 7
    @test remove_bonds_to_atom!(m, 1) === m
    @test_throws BoundsError remove_bonds_to_atom!(m, 4)
    chiral = MolFromSmiles("N[C@@](F)(Cl)Br")
    @test number_chiral_centres(chiral) == 1
    remove_bonds_to_atom!(chiral, 1)
    @test number_chiral_centres(chiral) == 0
    @test nedges(chiral) == 0
    ring = MolFromSmiles("C1CCCCC1")
    @test nrings(ring) == 1
    @test remove_bonds_to_atom!(ring, 0) === ring
    @test nrings(ring) == 0
    @test number_fragments(ring) == 2
    @test natoms(ring) == 6
    m = MolFromSmiles("[13CH3]O.[O-]C")
    @test remove_atoms_by_element!(m, 8) === m
    @test natoms(m) == 2
    @test atomic_numbers(m) == [6, 6]
    @test isotope(m, 0) == 13
    @test number_fragments(m) == 2
    before = smiles(m)
    for bad in (-1, true, typemax(Int32), big(typemax(Int32))+1)
        @test_throws ArgumentError remove_atoms_by_element!(m, bad)
        @test smiles(m) == before
    end
    @test remove_atoms_by_element!(m, 7) === m
    @test natoms(m) == 2
    @test remove_atoms_by_element!(m, 6) === m
    @test natoms(m) == 0
    @test remove_atoms_by_element!(m, 6) === m
    hydrogen = MolFromSmiles("[H]C([2H])([H])[H].[H+]")
    expected = copy(hydrogen)
    remove_explicit_hydrogens!(expected)
    @test remove_atoms_by_element!(hydrogen, 1) === hydrogen
    @test unique_smiles(hydrogen) == unique_smiles(expected)
    @test number_isotopic_atoms(hydrogen) == 1
    ordinary = MolFromSmiles("C[Na].C*")
    before = smiles(ordinary)
    @test remove_non_periodic_table_elements!(ordinary) === ordinary
    @test smiles(ordinary) == before
    @test remove_non_periodic_table_elements!(Molecule()) isa Molecule
    @test remove_atoms_by_element!(ordinary, 0) === ordinary
    @test atomic_numbers(ordinary) == [6, 11, 6]
end

@testset "Selective isotope removal" begin
    for unset_h in (false, true)
        m = MolFromSmiles("[13CH3][14CH2][15NH2]")
        set_user_data_key!(m, 3)
        set_atom_user_data_key!(m, 0, 5)
        @test all(implicit_hydrogens_known(m))
        @test remove_isotopes!(m, [0, 0, 2]; unset_implicit_h=unset_h) === m
        @test isotopes(m) == [0, 14, 0]
        @test implicit_hydrogens_known(m) == [false, true, false]
        @test user_data_key(m) == 3
        @test atom_user_data_key(m, 0) == 5
        @test natoms(m) == 3
        @test remove_isotopes!(m, Int[]) === m
        @test isotopes(m) == [0, 14, 0]
        before = smiles(m)
        @test_throws BoundsError remove_isotopes!(m, [1, 3])
        @test smiles(m) == before
        @test isotopes(m) == [0, 14, 0]
        remove_isotopes!(m, [1])
        @test number_isotopic_atoms(m) == 0
    end
    # A deliberately fixed, nonstandard H count survives only when reset is off.
    for unset_h in (false, true)
        fixed = MolFromSmiles("[13CH2]C")
        @test implicit_hydrogens_known(fixed, 0)
        remove_isotopes!(fixed, [0]; unset_implicit_h=unset_h)
        @test implicit_hydrogens_known(fixed, 0) == !unset_h
        @test implicit_hydrogens(fixed, 0) == (unset_h ? 3 : 2)
    end
    @test remove_isotopes!(Molecule(), Int[]) isa Molecule
end

@testset "Boolean/integer mask atom removal" begin
    for mask in (Bool[true,false,true,false,false], BitVector([1,0,1,0,0]),
                 [1,0,1,0,0], @view([1,9,0,9,1,9,0,9,0][1:2:9]))
        m = MolFromSmiles("[13CH3]CO.NCl")
        expected = copy(m)
        remove_atoms!(expected, [0,2])
        original = copy(mask)
        @test remove_atoms!(m; mask) === m
        @test unique_smiles(m) == unique_smiles(expected)
        @test mask == original
        @test natoms(m) == 3
    end
    m = MolFromSmiles("CCO.NCl")
    expected = copy(m)
    remove_atoms!(expected, [1,3])
    @test remove_atoms!(m; mask=[7,-5,7,-5,7], flag=-5) === m
    @test unique_smiles(m) == unique_smiles(expected)
    m = MolFromSmiles("CCO")
    before = smiles(m)
    @test_throws DimensionMismatch remove_atoms!(m; mask=[true,false])
    @test_throws DimensionMismatch remove_atoms!(m; mask=Bool[])
    @test smiles(m) == before
    @test remove_atoms!(m; mask=falses(3)) === m
    @test smiles(m) == before
    @test remove_atoms!(m; mask=trues(3)) === m
    @test natoms(m) == 0
    @test remove_atoms!(m; mask=Bool[]) === m
    # The keyword form keeps integer atom-ID vectors unambiguous.
    ids = MolFromSmiles("CCO")
    flags = copy(ids)
    remove_atoms!(ids, [0,1])
    remove_atoms!(flags; mask=[0,1,0])
    @test atomic_numbers(ids) == [8]
    @test atomic_numbers(flags) == [6,8]
    chiral = MolFromSmiles("N[C@@](F)(Cl)Br")
    expected = copy(chiral)
    remove_atom!(expected,0)
    remove_atoms!(chiral; mask=Bool[1,0,0,0,0])
    @test unique_smiles(chiral) == unique_smiles(expected)
end

@testset "Bond-index removal and checked native chop" begin
    for text in ("CCO", "C1CC1", "N[C@@](F)(Cl)Br")
        for index in 0:nedges(MolFromSmiles(text))-1
            m = MolFromSmiles(text)
            expected = copy(m)
            selected = bond(m,index)
            atom_count = natoms(m)
            remove_bond_between_atoms!(expected, selected.a1, selected.a2)
            @test remove_bond!(m,index) === m
            @test natoms(m) == atom_count
            @test !are_bonded(m,selected.a1,selected.a2)
            @test unique_smiles(m) == unique_smiles(expected)
        end
    end
    m = MolFromSmiles("CCO")
    before = smiles(m)
    for bad in (-1,2,big(typemax(Int32))+1)
        @test_throws BoundsError remove_bond!(m,bad)
        @test smiles(m) == before
    end
    @test_throws ArgumentError remove_bond!(m,true)
    @test_throws BoundsError remove_bond!(Molecule(),0)
    remove_bond!(m,0)
    @test remove_bond!(m,0) === m  # The second bond now occupies position zero.
    @test nedges(m) == 0
    for text in ("CCO", "C1CC1", "N[C@@](F)(Cl)Br", "CC.O")
        for n in 0:natoms(MolFromSmiles(text))
            m = MolFromSmiles(text)
            expected = copy(m)
            original_count = natoms(m)
            remove_atoms!(expected, collect(original_count-n:original_count-1))
            @test remove_last_atoms!(m,n) === m
            @test natoms(m) == original_count-n
            @test unique_smiles(m) == unique_smiles(expected)
        end
    end
    empty = Molecule()
    @test remove_last_atoms!(empty,0) === empty
    @test_throws ArgumentError remove_last_atoms!(empty,1)
    m = MolFromSmiles("CCO")
    before = smiles(m)
    for bad in (-1,4,true,big(typemax(Int32))+1)
        @test_throws ArgumentError remove_last_atoms!(m,bad)
        @test smiles(m) == before
    end
end
