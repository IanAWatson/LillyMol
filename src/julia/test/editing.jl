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
