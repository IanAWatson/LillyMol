@testset "Owned bond records, indexed access and endpoints" begin
    m = MolFromSmiles("C=CC#N.C")
    records = bonds(m)
    @test records isa Vector{BondSnapshot}
    @test length(records) == 3
    @test !ismutabletype(BondSnapshot)
    @test records[1].btype === :double
    @test records[2].kekule_type === :single
    @test records[3].btype === :triple
    @test is_double_bond(records[1]) === true
    @test is_single_bond(records[2]) === true
    @test is_triple_bond(records[3]) === true
    @test all(!is_aromatic(b) && !is_ring_bond(b) && nrings(b) == 0 && !is_directional(b) for b in records)
    for (i,b) in enumerate(records)
        @test bond(m,i-1) == b
        @test bond_between_atoms(m,b.a1,b.a2) == b
        @test bond_between_atoms(m,b.a2,b.a1) == b
        @test involves(b,b.a1) === true
        @test involves(b,b.a2) === true
        @test b.a1 in b
        @test b.a2 in b
        @test !involves(b,-1)
        @test !involves(b,big(2)^80)
        @test !(4 in b)  # Isolated atom is not an endpoint, even though nrings is zero.
        @test other_atom(b,b.a1) == b.a2
        @test other_atom(b,b.a2) == b.a1
        @test_throws ArgumentError other_atom(b,4)
        @test_throws ArgumentError involves(b,true)
        @test_throws ArgumentError other_atom(b,true)
    end
    for index in (-1,nedges(m),big(2)^80)
        @test_throws BoundsError bond(m,index)
    end
    @test_throws ArgumentError bond(m,true)
    @test bond_between_atoms(m,0,4) === nothing
    @test bond_between_atoms(m,0,0) === nothing
    @test_throws BoundsError bond_between_atoms(m,-1,0)
    @test_throws BoundsError bond_between_atoms(m,0,natoms(m))
    empty = Molecule()
    @test bonds(empty) isa Vector{BondSnapshot}
    @test isempty(bonds(empty))
    @test_throws BoundsError bond(empty,0)
    @test_throws BoundsError bond(MolFromSmiles("C.C"),0)
    for atom in 0:natoms(m)-1
        expected = connections(m,atom)
        @test [other_atom(m,atom,i) for i in 0:length(expected)-1] == expected
        @test [other_atom(AtomView(m,atom),i) for i in 0:length(expected)-1] == expected
        @test_throws BoundsError other_atom(m,atom,-1)
        @test_throws BoundsError other_atom(m,atom,length(expected))
        @test_throws BoundsError other_atom(m,atom,big(2)^80)
    end
    @test_throws BoundsError other_atom(m,-1,0)
    @test_throws ArgumentError other_atom(m,0,true)
    old = records[1]
    set_bond_type_between_atoms!(m,0,1,:single)
    @test is_double_bond(old)
    @test is_single_bond(bond_between_atoms(m,0,1))
    @test build_from_smiles!(m,"C")
    @test old.a1 == 0 && old.a2 == 1
    @test is_double_bond(old)
    orphan = let parent = MolFromSmiles("C#N")
        bond(parent,0)
    end
    GC.gc()
    @test is_triple_bond(orphan)
    @test other_atom(orphan,0) == 1
end

# Independent cyclic-edge oracle: remove one edge and look for another path.
function bond_on_cycle(m,b)
    seen = fill(false,natoms(m))
    seen[b.a1+1] = true
    queue = [b.a1]
    head = 1
    while head <= length(queue)
        atom = queue[head]
        head += 1
        for other in connections(m,atom)
            (atom == b.a1 && other == b.a2 || atom == b.a2 && other == b.a1) && continue
            seen[other+1] && continue
            seen[other+1] = true
            push!(queue,other)
        end
    end
    return seen[b.a2+1]
end

@testset "Bond ring counts and underlying aromatic Kekule order" begin
    for text in ("CCO", "C1CCCCC1", "c1ccccc1", "c1ccc2ccccc2c1",
                 "C1CCC2(CC1)CCCC2", "C1CC2CCC1C2", "C12C3C4C1C5C2C3C45",
                 "c1ccccc1-c2ccccc2", "c1ccccc1CCc2ccccc2", "c1ccccc1.O")
        m = MolFromSmiles(text)
        records = bonds(m)  # First operation: must perceive rings/aromaticity itself.
        for (i,b) in enumerate(records)
            @test nrings(b) isa Int
            @test nrings(b) >= 0
            @test is_ring_bond(b) == bond_on_cycle(m,b)
            @test is_aromatic(b) === (b.btype === :aromatic)
            @test bond(m,i-1) == b
            @test bond_between_atoms(m,b.a1,b.a2) == b
            @test bond_type_between_atoms(m,b.a1,b.a2) == b.btype
            @test count(identity,(is_single_bond(b),is_double_bond(b),is_triple_bond(b))) == 1
        end
    end
    benzene = bonds(MolFromSmiles("c1ccccc1"))
    @test all(is_aromatic,benzene)
    @test count(is_single_bond,benzene) == 3
    @test count(is_double_bond,benzene) == 3
    @test all(nrings(b) == 1 for b in benzene)
    naphthalene = bonds(MolFromSmiles("c1ccc2ccccc2c1"))
    @test count(b -> nrings(b) == 2,naphthalene) == 1
    spiro = bonds(MolFromSmiles("C1CCC2(CC1)CCCC2"))
    @test all(nrings(b) == 1 for b in spiro)
    biphenyl = MolFromSmiles("c1ccccc1-c2ccccc2")
    links = filter(b -> !is_ring_bond(b),bonds(biphenyl))
    @test length(links) == 1
    @test all(is_ring_atom(biphenyl,a) for a in (only(links).a1,only(links).a2))
    cube = MolFromSmiles("C12C3C4C1C5C2C3C45")
    cube_bonds = bonds(cube)
    @test length(rings(cube)) == 5
    @test all(nrings(b) == 2 for b in cube_bonds)  # Native cache includes a non-SSSR ring.
    ring = MolFromSmiles("C1CCCCC1")
    captured = bond(ring,1)
    @test is_ring_bond(captured)
    remove_bond_between_atoms!(ring,0,1)
    @test all(!is_ring_bond(b) && nrings(b) == 0 for b in bonds(ring))
    @test nrings(captured) == 1
end

@testset "Native bond direction flags are captured, not inferred stereo" begin
    for text in ("F/C=C/F", "F/C=C\\F")
        m = MolFromSmiles(text)
        captured = bonds(m)
        @test is_directional.(captured) == [true,false,true]
        @test is_single_bond.(captured) == [true,false,true]
        @test is_double_bond.(captured) == [false,true,false]
        revert_all_directional_bonds_to_non_directional!(m)
        @test all(!is_directional(b) for b in bonds(m))
        @test count(is_directional,captured) == 2
    end
    @test all(!is_directional(b) for b in bonds(MolFromSmiles("FC=CF")))
end
