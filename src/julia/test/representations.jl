@testset "SMILES variants preserve chemistry and atom identity" begin
    empty = Molecule()
    for getter in (aromatic_smiles,random_smiles,unique_kekule_smiles,isotopically_labelled_smiles)
        @test getter(empty) == "."
    end
    @test smarts(empty) == ""
    @test smiles_atom_order(empty) == Int[]
    @test atom_order_in_smiles(empty) == Int[]
    @test_throws BoundsError smiles_starting_with_atom(empty,0)
    for text in ("CCO", "CC(C)(O)C(=O)N", "c1ccncc1", "c1ccc2ccccc2c1",
                 "C1CCC2(CC1)CCCC2", "CC.O.[Na+]", "F[C@H](Cl)Br", "[13CH3]CO")
        m = MolFromSmiles(text * " original")
        expected = unique_smiles(m)
        numbers,labels,stereo = atomic_numbers(m),isotopes(m),chiral_centres(m)
        view = AtomView(m,0)
        for getter in (aromatic_smiles,random_smiles,unique_kekule_smiles)
            output = getter(m)
            @test output isa String
            rebuilt = MolFromSmiles(output)
            @test rebuilt !== nothing
            @test unique_smiles(rebuilt) == expected
            @test atomic_numbers(m) == numbers
            @test isotopes(m) == labels
            @test chiral_centres(m) == stereo
            @test atomic_number(view) == numbers[1]
            @test name(m) == "original"
        end
        # Native random output may repeat; assert structural equivalence, not diversity.
        @test all(unique_smiles(MolFromSmiles(random_smiles(m))) == expected for _ in 1:5)
        for atom in 0:natoms(m)-1
            output = smiles_starting_with_atom(m,atom)
            @test output isa String
            @test unique_smiles(MolFromSmiles(output)) == expected
        end
    end
end

@testset "SMILES traversal ranks versus textual appearance order" begin
    for text in ("CCO", "CC(C)(O)C(=O)N", "c1ccc2ccccc2c1", "CC.O.[Na+]", "F[C@H](Cl)Br")
        m = MolFromSmiles(text)
        for atom in 0:natoms(m)-1
            set_atom_map_number!(m,atom,atom+1)
        end
        for atom in 0:natoms(m)-1
            output = smiles_starting_with_atom(m,atom)
            @test output isa String
            ranks,appearance = smiles_atom_order(m),atom_order_in_smiles(m)
            @test ranks isa Vector{Int}
            @test appearance isa Vector{Int}
            @test sort(ranks) == collect(0:natoms(m)-1)
            @test sort(appearance) == collect(0:natoms(m)-1)
            @test appearance[1] == atom
            parsed = MolFromSmiles(output)
            @test atom_map_number(parsed) .- 1 == appearance
            @test smiles(m) == output
        end
        random_smiles(m)
        old = atom_order_in_smiles(m)
        @test atom_map_number(MolFromSmiles(smiles(m))) .- 1 == old
        old[1] = -99
        @test first(atom_order_in_smiles(m)) >= 0
        unique_smiles(m)
        @test atom_map_number(MolFromSmiles(smiles(m))) .- 1 == atom_order_in_smiles(m)
    end
    m = MolFromSmiles("CCO")
    output = aromatic_smiles(m)
    @test occursin(':',aromatic_smiles(MolFromSmiles("[cH:7]1ccccc1")))
    @test build_from_smiles!(m,"")
    @test smiles_atom_order(m) == Int[]
    @test atom_order_in_smiles(m) == Int[]
end

@testset "Atom maps, cache invalidation and diagnostic isotope SMILES" begin
    m = MolFromSmiles("CCO example")
    @test atom_map_number(m) == [0,0,0]
    @test atom_with_atom_map_number(m,0) == 0
    @test atom_with_atom_map_number(m,7) === nothing
    v = AtomView(m,1)
    @test set_atom_map_number!(v,7) === v
    @test atom_map_number(v) == 7
    @test set_atom_map_number!(m,2,7) === m
    @test atom_with_atom_map_number(m,7) == 1  # Duplicate maps: first native atom.
    @test occursin(":7",smiles(m))
    @test !occursin(":7",unique_smiles(m))
    @test occursin(":7",smiles(m))
    original = atom_map_number(m)
    original[1] = 99
    @test atom_map_number(m,0) == 0
    set_atom_map_number!(m,0,typemax(Int32))
    @test atom_map_number(m,0) == typemax(Int32)
    @test atom_with_atom_map_number(m,typemax(Int32)) == 0
    set_isotope!(m,0,typemax(UInt32))
    labels,maps = isotopes(m),atom_map_number(m)
    before = smiles(m)
    diagnostic = isotopically_labelled_smiles(m)
    parsed = MolFromSmiles(diagnostic)
    @test sort(isotopes(parsed)) == UInt32[0,1,2]
    @test isotopes(m) == labels
    @test atom_map_number(m) == maps
    @test smiles(m) == before
    unique_kekule_smiles(m)
    @test smiles(m) == before
    @test atom_map_number(m) == maps
    @test reset_atom_map_numbers!(m) === m
    @test atom_map_number(m) == [0,0,0]
    @test !occursin(':',smiles(m))
    @test isotopes(m) == labels
    @test set_atom_map_number!(m,0,0) === m
    for invalid in (-1,typemax(Int32)+big(1),big(2)^80,true,1.5,nothing)
        @test_throws ArgumentError set_atom_map_number!(m,0,invalid)
        @test_throws ArgumentError atom_with_atom_map_number(m,invalid)
    end
    for atom in (-1,natoms(m),big(2)^80)
        @test_throws BoundsError atom_map_number(m,atom)
        @test_throws BoundsError set_atom_map_number!(m,atom,1)
        @test_throws BoundsError smiles_starting_with_atom(m,atom)
        @test_throws BoundsError smarts_equivalent_for_atom(m,atom)
    end
    empty = Molecule()
    @test atom_map_number(empty) == Int[]
    @test atom_with_atom_map_number(empty,0) === nothing
    @test reset_atom_map_numbers!(empty) === empty
    m = MolFromSmiles("[CH3:5]c1ccccc1 aromatic")
    numbers,maps = atomic_numbers(m),atom_map_number(m)
    before = smiles_starting_with_atom(m,0)
    set_coordinates!(m,reshape(Float32.(1:3*natoms(m)),3,natoms(m)))
    coordinates = get_coordinates(m)
    view = AtomView(m,0)
    unique_kekule_smiles(m)
    @test atomic_numbers(m) == numbers
    @test atom_map_number(m) == maps
    @test atom_map_number(view) == 5
    @test name(m) == "aromatic"
    @test get_coordinates(m) == coordinates
    @test smiles(m) == before
end

@testset "Molecule SMARTS and atomic SMARTS preserve ordinary output" begin
    for text in ("CCO", "CC(=O)N", "c1ccncc1", "[NH4+]", "[13CH3]CO", "C1CCC2(CC1)CCCC2")
        m = MolFromSmiles(text)
        set_atom_map_number!(m,0,7)
        before = smiles(m)
        order = atom_order_in_smiles(m)
        query = smarts(m)
        @test query isa String
        @test matches(SubstructureQuery(query;max_matches=1),m)
        @test smiles(m) == before
        @test atom_order_in_smiles(m) == order
        @test smarts_equivalent_for_atom.(collect(m)) ==
              [smarts_equivalent_for_atom(m,i) for i in 0:natoms(m)-1]
        @test all(!isempty(smarts_equivalent_for_atom(m,i)) for i in 0:natoms(m)-1)
        @test all(smarts_equivalent_for_atom(m,i) isa String for i in 0:natoms(m)-1)
        @test atom_map_number(m,0) == 7
    end
    m = MolFromSmiles("C")
    for _ in 1:16
        query = smarts(m)
        @test matches(SubstructureQuery(query;max_matches=1),m)
        atom = add_atom!(m,6)
        add_bond!(m,atom-1,atom)
    end
    @test matches(SubstructureQuery(smarts(m);max_matches=1),m)
    @test sort(smiles_atom_order(m)) == collect(0:natoms(m)-1)
end
