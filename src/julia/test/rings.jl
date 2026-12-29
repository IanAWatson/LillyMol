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
