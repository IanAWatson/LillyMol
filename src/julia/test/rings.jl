function ring_test_molecule(text)
    molecule = Molecule()
    @test build_from_smiles!(molecule, text)
    return molecule
end

@testset "Ring snapshots, atom membership and fusion indices" begin
    cases = [("C", 0), ("CC", 0), ("CCO", 0), ("C1CCCCC1", 1),
             ("c1ccncc1", 1), ("c1ccccc1", 1), ("c1ccc2ccccc2c1", 2),
             ("C1CCC2(CC1)CCCC2", 2), ("C1CC2CCC1C2", 2),
             ("C12C3C4C1C5C2C3C45", 5), ("c1ccccc1-c2ccccc2", 2),
             ("c1ccccc1CCc2ccccc2", 2), ("C(C)(C)(C)C", 0)]
    for (text, count) in cases
        molecule = ring_test_molecule(text)
        @test nrings(molecule) == count
        original = smiles(molecule)
        snapshot = rings(molecule)
        @test length(snapshot) == nrings(molecule)
        membership = ring_membership(molecule)
        cyclic_bonds = ring_bond_counts(molecule)
        @test length(membership) == natoms(molecule)
        @test membership isa Vector{Int}
        @test cyclic_bonds isa Vector{Int}
        reconstructed = zeros(Int, natoms(molecule))
        for (position, ring) in enumerate(snapshot)
            @test ring.aromatic isa Bool
            @test length(ring.atoms) >= 3
            @test length(unique(ring.atoms)) == length(ring.atoms)
            @test ring.strongly_fused_neighbours <= length(ring.fused_neighbours)
            @test ring.max_shared_bonds >= 0
            for (i, atom) in enumerate(ring.atoms)
                @test 0 <= atom < natoms(molecule)
                reconstructed[atom + 1] += 1
                other = ring.atoms[mod1(i + 1, length(ring.atoms))]
                @test !isnothing(bond_type_between_atoms(molecule, atom, other))
            end
            for neighbour in ring.fused_neighbours
                @test 1 <= neighbour <= length(snapshot)
                @test neighbour != position
                @test position in snapshot[neighbour].fused_neighbours
            end
        end
        @test membership == reconstructed
        for atom in 0:natoms(molecule)-1
            @test nrings(molecule, atom) == membership[atom + 1]
            @test is_ring_atom(molecule, atom) == (membership[atom + 1] > 0)
            @test ring_bond_count(molecule, atom) == cyclic_bonds[atom + 1]
            @test is_spiro_fused(molecule, atom) == (atom in spiro_atoms(molecule))
        end
        @test smiles(molecule) == original
    end
    benzene = ring_test_molecule("c1ccccc1")
    @test all(r.aromatic for r in rings(benzene))
    @test ring_membership(benzene) == ones(Int, 6)
    @test ring_bond_counts(benzene) == fill(2, 6)
    @test in_ring_of_given_size(benzene, 0, 6)
    @test !in_ring_of_given_size(benzene, 0, 5)
    naphthalene = ring_test_molecule("c1ccc2ccccc2c1")
    snapshot = rings(naphthalene)
    @test all(r.aromatic for r in snapshot)
    @test [r.fused_neighbours for r in snapshot] == [[2], [1]]
    @test all(r.max_shared_bonds == 1 for r in snapshot)
    @test all(r.strongly_fused_neighbours == 0 for r in snapshot)
    bridged = ring_test_molecule("C1CC2CCC1C2")
    @test all(r.strongly_fused_neighbours > 0 for r in rings(bridged))
    @test all(!r.aromatic for r in rings(bridged))
end

@testset "Ring-system spiro policy preserves overlapping groups" begin
    spiro = ring_test_molecule("C1CCC2(CC1)CCCC2")
    split = ring_systems(spiro)
    merged = ring_systems(spiro; include_spiro=true)
    @test length(split) == 2
    @test sort(length.(split)) == [5, 6]
    @test length(merged) == 1
    @test only(merged) == collect(0:natoms(spiro)-1)
    shared = intersect(split...)
    @test length(shared) == 1
    @test spiro_atoms(spiro) == shared
    @test all(isempty(r.fused_neighbours) for r in rings(spiro))
    for include_spiro in (false, true)
        labels = label_atoms_by_ring_system(spiro; include_spiro)
        groups = ring_systems(spiro; include_spiro)
        @test number_ring_systems(spiro; include_spiro) == length(groups)
        @test all(label > 0 for label in labels)
        @test maximum(labels) == length(groups)
        @test all(issorted, groups)
    end
    # Native split labels can record only one of the shared atom's two systems.
    labels = label_atoms_by_ring_system(spiro)
    @test labels[only(shared) + 1] in (1, 2)
    for text in ("c1ccccc1-c2ccccc2", "c1ccccc1CCc2ccccc2",
                 "c1ccc2ccccc2c1.c1ccc2ccccc2c1")
        molecule = ring_test_molecule(text)
        @test number_ring_systems(molecule) == 2
        @test number_ring_systems(molecule; include_spiro=true) == 2
        groups = ring_systems(molecule)
        @test isempty(intersect(groups...))
        ring_atoms = sort(unique(vcat(groups...)))
        @test ring_atoms == findall(>(0), ring_membership(molecule)) .- 1
        labels = label_atoms_by_ring_system(molecule)
        for atom in 0:natoms(molecule)-1
            @test (labels[atom + 1] == 0) == !is_ring_atom(molecule, atom)
        end
    end
    chain = ring_test_molecule("C1CCC2(CC1)CCC1(CC2)CCCCC1")
    @test number_ring_systems(chain) == 3
    @test number_ring_systems(chain; include_spiro=true) == 1
    @test length(spiro_atoms(chain)) == 2
    mixed = ring_test_molecule("c1ccc2c(c1)CCC1(CC2)CCCC1")
    @test number_ring_systems(mixed) == 2
    @test number_ring_systems(mixed; include_spiro=true) == 1
    @test length(intersect(ring_systems(mixed)...)) == 1
end

@testset "Owned ring arrays, bulk operations and molecule edits" begin
    molecules = ring_test_molecule.(["CCO", "c1ccccc1", "C1CCC2(CC1)CCCC2", "C12C3C4C1C5C2C3C45"])
    @test ring_membership(molecules) == ring_membership.(molecules)
    @test rings(molecules) == rings.(molecules)
    @test ring_membership(view(molecules, :)) == ring_membership.(molecules)
    for include_spiro in (false, true)
        @test label_atoms_by_ring_system(molecules; include_spiro) ==
              [label_atoms_by_ring_system(m; include_spiro) for m in molecules]
    end
    shared = molecules[2]
    membership = ring_membership([shared, shared])
    membership[1][1] = 99
    @test membership[2][1] == 1
    snapshot = rings([shared, shared])
    snapshot[1][1].atoms[1] = 99
    @test 99 ∉ snapshot[2][1].atoms
    @test 99 ∉ only(rings(shared)).atoms
    saved = rings(molecules[3])
    labels = label_atoms_by_ring_system(molecules[3])
    @test build_from_smiles!(molecules[3], "CC")
    GC.gc()
    @test length(saved) == 2
    @test sort(length.([r.atoms for r in saved])) == [5, 6]
    @test length(labels) == 10
    @test isempty(rings(molecules[3]))
    owned = let
        molecule = ring_test_molecule("c1ccc2ccccc2c1")
        rings(molecule)
    end
    GC.gc()
    @test length(owned) == 2
    @test owned[1].fused_neighbours == [2]
end

@testset "Empty ring results and checked arguments" begin
    empty = Molecule()
    @test nrings(empty) == 0
    @test isempty(rings(empty))
    @test isempty(ring_membership(empty))
    @test isempty(ring_bond_counts(empty))
    @test isempty(spiro_atoms(empty))
    @test isempty(ring_systems(empty))
    @test isempty(ring_systems(empty; include_spiro=true))
    @test isempty(label_atoms_by_ring_system(empty))
    @test number_ring_systems(empty) == 0
    @test isempty(rings(Molecule[]))
    @test rings(Molecule[]) isa Vector{<:Vector}
    @test isempty(ring_membership(Molecule[]))
    @test isempty(label_atoms_by_ring_system(Molecule[]))
    @test rings([empty]) == [rings(empty)]
    @test ring_membership([empty]) == [Int[]]
    @test label_atoms_by_ring_system([empty]) == [Int[]]
    molecule = ring_test_molecule("C1CC1")
    for atom in (-1, 3, big(typemax(Int64)) + 1)
        @test_throws BoundsError nrings(molecule, atom)
        @test_throws BoundsError is_ring_atom(molecule, atom)
        @test_throws BoundsError ring_bond_count(molecule, atom)
        @test_throws BoundsError is_spiro_fused(molecule, atom)
        @test_throws BoundsError in_ring_of_given_size(molecule, atom, 3)
    end
    for size in (0, 2, -1, true, 3.5, big(typemax(Int32)) + 1)
        @test_throws ArgumentError in_ring_of_given_size(molecule, 0, size)
    end
end


@testset "Fresh acyclic membership does not depend on allocated caches" begin
    for text in ("C", "CC", "CCO", "C(C)(C)(C)C")
        molecule = ring_test_molecule(text)
        @test ring_membership(molecule) == zeros(Int, natoms(molecule))
        fresh = ring_test_molecule(text)
        @test ring_membership([fresh]) == [zeros(Int, natoms(fresh))]
        fresh = ring_test_molecule(text)
        @test ring_bond_counts(fresh) == zeros(Int, natoms(fresh))
    end
end

@testset "Individual rings and owned SSSR membership summary" begin
    for text in ("", "CCC", "C1CCCCC1", "c1ccc2ccccc2c1", "C1CCC2(CC1)CCCC2",
                 "C1CC2CCC1C2", "C12C3C4C1C5C2C3C45", "c1ccccc1.CC.c1ccccc1")
        m = isempty(text) ? Molecule() : MolFromSmiles(text)
        info = ring_info(m)
        @test info.rings == rings(m)
        @test length(info.atom_membership) == natoms(m)
        @test length(info.bond_membership) == nedges(m)
        @test length(info.bond_rings) == length(info.rings)
        atoms = zeros(Int, natoms(m))
        edges = zeros(Int, nedges(m))
        all_bonds = bonds(m)
        for (position, record) in enumerate(info.rings)
            @test ring(m, position-1) == record
            @test length(info.bond_rings[position]) == length(record.atoms)
            for (i, atom) in enumerate(record.atoms)
                atoms[atom+1] += 1
                next = record.atoms[mod1(i+1, length(record.atoms))]
                id = info.bond_rings[position][i]
                edges[id+1] += 1
                @test Set((all_bonds[id+1].a1, all_bonds[id+1].a2)) == Set((atom,next))
            end
        end
        @test info.atom_membership == atoms
        @test info.bond_membership == edges
        @test_throws BoundsError ring(m, -1)
        @test_throws BoundsError ring(m, length(info.rings))
        @test_throws ArgumentError ring(m, false)
    end
    m = MolFromSmiles("c1ccc2ccccc2c1")
    info = ring_info(m)
    chosen = ring(m, 0)
    # Both representations are independent owned snapshots.
    info.rings[1].atoms[1] = 999
    @test !(999 in chosen.atoms)
    @test !(999 in ring(m, 0).atoms)
    @test ring(m, 0).fused_neighbours == [2]
    remove_all_bonds!(m)
    @test isempty(ring_info(m).rings)
    @test length(info.bond_rings) == 2
    m = nothing
    GC.gc()
    @test length(chosen.atoms) == 6
    @test length(info.bond_membership) == 11
end

@testset "Extra rings, native fused systems and spiro ambiguity" begin
    for text in ("C", "C1CCCCC1", "c1ccc2ccccc2c1", "C1CC2CCC1C2",
                 "C12C3C4C1C5C2C3C45", "C1CCC2(CC1)CCCC2", "CCc1ccccc1")
        m = MolFromSmiles(text)
        extra = non_sssr_rings(m)
        @test length(extra) == number_non_sssr_rings(m)
        all_bonds = bonds(m)
        for (i, record) in enumerate(extra)
            @test non_sssr_ring(m, i-1) == record
            @test record.aromatic isa Bool
            @test record.aromaticity_known isa Bool
            @test length(record.atoms) >= 3
            @test length(record.bond_numbers) == length(record.atoms)
            @test allunique(record.atoms)
            for (j, atom) in enumerate(record.atoms)
                next = record.atoms[mod1(j+1, length(record.atoms))]
                b = all_bonds[record.bond_numbers[j]+1]
                @test Set((b.a1,b.a2)) == Set((atom,next))
            end
        end
        @test_throws BoundsError non_sssr_ring(m, -1)
        @test_throws BoundsError non_sssr_ring(m, length(extra))
        @test_throws ArgumentError non_sssr_ring(m, true)
        ids = fused_system_identifier(m)
        sizes = fused_system_size(m)
        @test ids isa Vector{Int}
        @test sizes isa Vector{Int}
        @test length(ids) == length(sizes) == natoms(m)
        for a in m
            atom = atom_number(a)
            @test ids[atom+1] == fused_system_identifier(m, atom) == fused_system_identifier(a)
            @test sizes[atom+1] == fused_system_size(m, atom) == fused_system_size(a)
            if !is_ring_atom(m, atom)
                @test ids[atom+1] == -1
                @test sizes[atom+1] == 0
            else
                @test sizes[atom+1] >= 1
            end
        end
        @test_throws BoundsError fused_system_identifier(m, natoms(m))
        @test_throws BoundsError fused_system_size(m, -1)
    end
    empty = Molecule()
    @test fused_system_identifier(empty) == Int[]
    @test fused_system_size(empty) == Int[]
    @test isempty(non_sssr_rings(empty))
    @test number_non_sssr_rings(empty) == 0
    isolated = MolFromSmiles("C1CCCCC1")
    @test fused_system_size(isolated) == ones(Int,6)
    naph = MolFromSmiles("c1ccc2ccccc2c1")
    @test fused_system_size(naph) == fill(2,10)
    @test length(unique(fused_system_identifier(naph))) == 1
    spiro = MolFromSmiles("C1CCC2(CC1)CCCC2")
    @test fused_system_size(spiro) == ones(Int,natoms(spiro))
    @test length(ring_systems(spiro)) == 2
    @test length(ring_systems(spiro; include_spiro=true)) == 1
    cube = MolFromSmiles("C12C3C4C1C5C2C3C45")
    @test nrings(cube) == 5
    @test number_non_sssr_rings(cube) == 1
    extra = non_sssr_ring(cube,0)
    @test length(extra.atoms) == 4
    @test fused_system_size(cube) == fill(5,8)
    @test all(b.nrings == 2 for b in bonds(cube))
    @test any(count < 2 for count in ring_info(cube).bond_membership)
    extra.atoms[1] = 999
    @test !(999 in non_sssr_ring(cube,0).atoms)
    saved = non_sssr_rings(cube)
    remove_all_bonds!(cube)
    @test number_non_sssr_rings(cube) == 0
    @test !isempty(saved)
    @test all(0 <= a < 8 for a in saved[1].atoms)
end

@testset "Ring bond numbers follow edited bond-list positions" begin
    m = MolFromSmiles("CC1CC1.C12C3C4C1C5C2C3C45")
    ring_info(m)  # Populate bond numbers before edits shift the bond list.
    non_sssr_rings(m)
    remove_atom!(m, 0)
    for step in 1:3
        info = ring_info(m)
        records = [(r.atoms, ids) for (r, ids) in zip(info.rings, info.bond_rings)]
        append!(records, [(r.atoms, r.bond_numbers) for r in non_sssr_rings(m)])
        edges = bonds(m)
        for (atoms, ids) in records
            @test length(ids) == length(atoms)
            for (i, atom) in enumerate(atoms)
                next = atoms[mod1(i+1, length(atoms))]
                @test 0 <= ids[i] < length(edges)
                b = edges[ids[i]+1]
                @test Set((b.a1,b.a2)) == Set((atom,next))
            end
        end
        if step < 3
            added = add_atom!(m, 6)
            add_bond!(m, 0, added, :single)
        end
    end
end
