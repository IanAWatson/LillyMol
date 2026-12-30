@testset "Inspection counts and owned atom/fragment arrays" begin
    empty = Molecule()
    for getter in (heavy_atom_count,aromatic_atom_count,aromatic_ring_count,
                   largest_ring_size,atoms_in_largest_fragment)
        @test getter(empty) == 0
    end
    @test fragment_sizes(empty) == Int[]
    @test attached_heteroatom_count(empty) == Int[]
    @test_throws BoundsError atoms_in_fragment(empty,0)
    for (text,heavy,sizes) in (("CCO",3,[3]),("C.CCC.CC",6,[1,3,2]),
                               ("CC.O.[Na+]",4,[2,1,1]),("CC.CC",4,[2,2]),
                               ("[2H]C([H])([H])[H]",1,[5]))
        m = MolFromSmiles(text)
        @test heavy_atom_count(m) == heavy
        snapshot = fragment_sizes(m)
        @test snapshot isa Vector{Int}
        @test snapshot == sizes
        @test sum(snapshot) == natoms(m)
        @test atoms_in_largest_fragment(m) == maximum(sizes)
        @test [atoms_in_fragment(m,f) for f in 0:number_fragments(m)-1] == sizes
        labels = fragment_membership(m)
        @test [count(==(f),labels) for f in 0:number_fragments(m)-1] == sizes
        for invalid in (-1,number_fragments(m),typemax(Int),big(2)^80)
            @test_throws BoundsError atoms_in_fragment(m,invalid)
        end
        @test_throws ArgumentError atoms_in_fragment(m,true)
        @test build_from_smiles!(m,"C")
        @test snapshot == sizes
        @test fragment_sizes(m) == [1]
    end
    for text in ("CC(=O)N", "[H]OC([F])([Cl])Br", "C#N", "[NH4+].[Cl-]", "c1ncc[nH]1")
        m = MolFromSmiles(text)
        expected = [count(a -> !(atomic_number(m,a) in (1,6)),connections(m,i)) for i in 0:natoms(m)-1]
        counts = attached_heteroatom_count(m)
        @test counts isa Vector{Int}
        @test counts == expected
        @test [attached_heteroatom_count(m,i) for i in 0:natoms(m)-1] == expected
        @test attached_heteroatom_count.(collect(m)) == expected
        for invalid in (-1,natoms(m),big(2)^80)
            @test_throws BoundsError attached_heteroatom_count(m,invalid)
        end
        counts[1] = 999
        @test attached_heteroatom_count(m,0) == expected[1]
    end
    m = MolFromSmiles("CO.O")
    old = fragment_sizes(m)
    add_bond!(m,1,2)
    @test fragment_sizes(m) == [3]
    @test old == [2,1]
    @test attached_heteroatom_count(m) == [1,1,1]
    remove_bond_between_atoms!(m,1,2)
    @test fragment_sizes(m) == [2,1]
end

@testset "Inspection ring predicates follow native ring snapshots" begin
    for (text,aromatoms,aromrings,largest) in (
        ("CCO",0,0,0),("c1ccccc1",6,1,6),("c1ccncc1",6,1,6),
        ("c1ccc2ccccc2c1",10,2,6),("C1CCC2(CC1)CCCC2",0,0,6),
        ("c1ccccc1-c2ccccc2",12,2,6),("c1ccccc1.O",6,1,6),
        ("c1ccc2c(c1)CCC1(CC2)CCCC1",6,1,7),
        ("C1CC2CCC1C2",0,0,5),("C12C3C4C1C5C2C3C45",0,0,4))
        m = MolFromSmiles(text)
        @test aromatic_atom_count(m) == aromatoms
        @test aromatic_ring_count(m) == aromrings
        @test largest_ring_size(m) == largest
        snapshot = rings(m)
        @test aromatic_ring_count(m) == count(r -> r.aromatic,snapshot)
        @test aromatic_atom_count(m) == count(is_aromatic,m)
        @test largest_ring_size(m) == maximum(length(r.atoms) for r in snapshot;init=0)
        groups = ring_systems(m)
        for a in 0:natoms(m)-1, b in 0:natoms(m)-1
            @test in_same_ring(m,a,b) == any(r -> a in r.atoms && b in r.atoms,snapshot)
            @test in_same_ring_system(m,a,b) == any(group -> a in group && b in group,groups)
        end
        for getter in (in_same_ring,in_same_ring_system)
            @test_throws BoundsError getter(m,-1,0)
            @test_throws BoundsError getter(m,0,natoms(m))
            @test_throws BoundsError getter(m,0,big(2)^80)
        end
    end
    m = MolFromSmiles("C1CCCCC1")
    @test largest_ring_size(m) == 6
    @test in_same_ring(m,0,3)
    remove_bond_between_atoms!(m,0,1)
    @test largest_ring_size(m) == 0
    @test !in_same_ring(m,0,3)
    @test !in_same_ring_system(m,0,3)
end
