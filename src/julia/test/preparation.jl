@testset "Fragment deletion and selection" begin
    m = MolFromSmiles("C.CCO.[Na+]")
    @test delete_fragment!(m,2) === m
    @test fragment_sizes(m) == [1,3]
    @test delete_all_fragments_except!(m,1) === m
    @test atomic_numbers(m) == [6,6,8]
    @test delete_all_fragments_except!(m,0) === m
    @test remove_fragment_containing_atom!(m,1) === m
    @test natoms(m) == 3  # Native convention retains a sole fragment.
    @test delete_fragment!(m,0) === m
    @test natoms(m) == 0
    @test reduce_to_largest_fragment!(m) === m
    for getter in (delete_fragment!,delete_all_fragments_except!)
        @test_throws BoundsError getter(m,0)
        @test_throws ArgumentError getter(m,true)
    end
    for text in ("C.CCC.CC", "CCC.CC", "CC.CCC", "CC.CC")
        m = MolFromSmiles(text)
        expected = maximum(fragment_sizes(m))
        @test reduce_to_largest_fragment!(m) === m
        @test natoms(m) == expected
        @test number_fragments(m) == 1
    end
    m = MolFromSmiles("[13CH3]C.CO")
    reduce_to_largest_fragment!(m)
    @test isotopes(m) == UInt32[13,0]
    m = MolFromSmiles("CC.O.N")
    @test remove_fragment_containing_atom!(m,2) === m
    @test atomic_numbers(m) == [6,6,7]
    before = String(smiles(m))
    for invalid in (-1,number_fragments(m),big(2)^80)
        @test_throws BoundsError delete_fragment!(m,invalid)
        @test_throws BoundsError delete_all_fragments_except!(m,invalid)
        @test String(smiles(m)) == before
    end
    @test_throws BoundsError remove_fragment_containing_atom!(m,natoms(m))
end

@testset "Validated permutations and native atom sorting" begin
    m = MolFromSmiles("F[C@](Cl)(Br)I reorder")
    set_isotopes!(m,collect(1:natoms(m)))
    for atom in 0:natoms(m)-1
        set_atom_map_number!(m,atom,10*(atom+1))
    end
    set_coordinates!(m,reshape(Float32.(1:3*natoms(m)),3,natoms(m)))
    key = unique_smiles(m)
    numbers,labels,maps,coords = atomic_numbers(m),isotopes(m),atom_map_number(m),get_coordinates(m)
    destination = [2,4,0,1,3]
    inverse = invperm(destination .+ 1)
    @test renumber_atoms!(m,destination) === m
    @test atomic_numbers(m) == numbers[inverse]
    @test isotopes(m) == labels[inverse]
    @test atom_map_number(m) == maps[inverse]
    @test get_coordinates(m) == coords[:,inverse]
    @test unique_smiles(m) == key
    @test name(m) == "reorder"
    @test number_chiral_centres(m) == 1
    for invalid in ([0], [0,1,2,3,3], [0,1,2,3,5], [-1,0,1,2,3], fill(true,5), fill(big(2)^80,5))
        @test_throws ArgumentError renumber_atoms!(m,invalid)
        @test unique_smiles(m) == key
        @test atomic_numbers(m) == numbers[inverse]
    end
    @test renumber_atoms!(Molecule(),Int[]) isa Molecule
    @test sort_atoms!(Molecule(),Int[]) isa Molecule
    for (keys,expected) in (([2,1,0],[7,6,8]),([1,0,1],[6,8,7]),([0,0,0],[8,6,7]))
        sorted = MolFromSmiles("OCN")
        expected_key = unique_smiles(sorted)
        @test sort_atoms!(sorted,view(keys,:)) === sorted
        @test atomic_numbers(sorted) == expected
        @test unique_smiles(sorted) == expected_key
    end
    @test_throws ArgumentError sort_atoms!(m,[1,2])
    @test_throws ArgumentError sort_atoms!(m,fill(big(2)^80,5))
    moved = MolFromSmiles("OCOC")
    set_isotopes!(moved,collect(1:4))
    key = unique_smiles(moved)
    @test move_to_end_of_connection_table!(moved,8) === moved
    @test atomic_numbers(moved) == [6,6,8,8]
    @test isotopes(moved) == UInt32[2,4,1,3]
    @test unique_smiles(moved) == key
    @test move_to_end_of_connection_table!(moved,17) === moved
    @test_throws ArgumentError move_to_end_of_connection_table!(moved,-1)
end

@testset "Owned scaffolds and retained terminal double-bonded atoms" begin
    for (text,expected) in (("CCO","CCO"),("CCc1ccccc1","c1ccccc1"),
                            ("O=C1CCCCC1","O=C1CCCCC1"),
                            ("c1ccccc1.CCO.[Na+]","c1ccccc1"),
                            ("CCc1ccccc1C(=O)O","c1ccccc1"),
                            ("CCc1ccccc1CCCc2ccccc2CC","c1ccccc1CCCc2ccccc2"))
        m = MolFromSmiles(text * " parent")
        original = unique_smiles(m)
        result = scaffold(m)
        @test result !== m
        @test unique_smiles(result) == unique_smiles(MolFromSmiles(expected))
        @test unique_smiles(m) == original
        @test name(m) == "parent"
        @test to_scaffold!(m) === m
        @test unique_smiles(m) == unique_smiles(result)
        @test name(m) == "parent"
    end
    @test natoms(scaffold(Molecule())) == 0
    @test to_scaffold!(Molecule()) isa Molecule
end

@testset "Native graph form and per-call controls" begin
    for text in ("c1ccncc1", "CC(=O)N", "C#N", "[13CH3][NH3+]", "F[C@H](Cl)Br", "[2H]OC")
        m = MolFromSmiles(text * " graph")
        default = copy(m)
        @test change_to_graph_form!(default) === default
        @test to_graph!(m) === m
        @test unique_smiles(m) == unique_smiles(default)
        @test number_chiral_centres(m) == 0
        @test natoms(m,1) == 0
        @test number_isotopic_atoms(m) == 0
        @test all(b.btype == :single for b in bonds(m))
        @test name(m) == "graph"
    end
    m = MolFromSmiles("N#CC")
    to_graph!(m;preserve_triple_bonds=true)
    @test bond_type_between_atoms(m,0,1) == :triple
    m = MolFromSmiles("F[C@H](Cl)Br")
    to_graph!(m;remove_chiral_centres=false)
    @test number_chiral_centres(m) == 1
    for text in ("[N+](C)(C)(C)C", "CC(=O)N")
        m = MolFromSmiles(text)
        to_graph!(m;all_atoms_carbon=true)
        @test all(==(6),atomic_numbers(m))
        @test net_formal_charge(m) == 0
    end
    for (text,expected) in (("OCCCC=C",1),("CCCC(Cl)=CC",0),("CCCCC=C",1))
        m = MolFromSmiles(text)
        to_graph!(m;preserve_cc_double_bonds_no_heteroatoms=true)
        @test count(b -> b.btype == :double,bonds(m)) == expected
    end
    m = MolFromSmiles("CC=CC")
    to_graph!(m;preserve_cc_double_bonds_saturated=true)
    @test count(b -> b.btype == :double,bonds(m)) == 1
    @test to_graph!(Molecule()) isa Molecule
end

@testset "Full per-atom UInt32 isotope assignment" begin
    m = MolFromSmiles("CCO")
    set_atom_map_number!(m,0,7)
    before = unique_smiles(m)
    labels = UInt32[0,13,typemax(UInt32)]
    @test set_isotopes!(m,labels) === m
    @test isotopes(m) == labels
    @test unique_smiles(m) != before
    @test atom_map_number(m,0) == 7
    snapshot = isotopes(m)
    for invalid in ([1,2],[-1,0,1],[0,1,big(2)^80],[true,false,true])
        @test_throws ArgumentError set_isotopes!(m,invalid)
        @test isotopes(m) == snapshot
    end
    values = [2,999,3,999,4]
    set_isotopes!(m,view(values,1:2:5))
    @test isotopes(m) == UInt32[2,3,4]
    set_isotopes!(m,zeros(Int,3))
    @test number_isotopic_atoms(m) == 0
    @test set_isotopes!(Molecule(),UInt32[]) isa Molecule
end
