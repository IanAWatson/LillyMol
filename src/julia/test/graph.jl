function graph_molecule(text)
    m = Molecule()
    @test build_from_smiles!(m, text)
    return m
end

# A small independent breadth-first oracle verifies distances, not a copy of
# the native distance-cache implementation used by the binding.
function graph_distances(m)
    n = natoms(m)
    result = fill(-1, n, n)
    for start in 0:n-1
        result[start+1, start+1] = 0
        queue = [start]
        for atom in queue
            for other in connections(m, atom)
                result[start+1, other+1] >= 0 && continue
                result[start+1, other+1] = result[start+1, atom+1] + 1
                push!(queue, other)
            end
        end
    end
    return result
end

@testset "Graph distances and paths with fresh and populated caches" begin
    for text in ("C", "CCO", "CC(C)C", "C1CCCCC1", "c1ccc2ccccc2c1",
                 "CC.O.CCC", "C.C", "C1CC2CCC1C2")
        m = graph_molecule(text)
        expected = graph_distances(m)
        # Run diameter before any native distance call to exercise a fresh cache.
        @test longest_path(m) == maximum(expected)
        @test topological_distance_matrix(m) == expected
        @test topological_distance_matrix(m) isa Matrix{Int}
        for i in 0:natoms(m)-1, j in 0:natoms(m)-1
            d = expected[i+1, j+1]
            @test bonds_between(m, i, j) == d
            @test are_bonded(m, i, j) === (d == 1)
            path = atoms_on_shortest_path(m, i, j)
            all = all_atoms_between(m, i, j)
            if d <= 1
                @test isnothing(path)
                @test isnothing(all)
            else
                @test length(path) == d-1
                route = [i; path; j]
                @test allunique(route)
                @test Base.all(are_bonded(m, route[k], route[k+1]) for k in 1:length(route)-1)
                wanted = Set(a for a in 0:natoms(m)-1 if a != i && a != j &&
                             expected[i+1,a+1] > 0 && expected[a+1,j+1] > 0 &&
                             expected[i+1,a+1] + expected[a+1,j+1] == d)
                @test Set(all) == wanted
            end
        end
        maximum_distance = maximum(expected)
        candidates = [(i, j) for i in 0:natoms(m)-1 for j in i+1:natoms(m)-1
                      if expected[i+1,j+1] == maximum_distance && maximum_distance > 0]
        @test most_distant_pair(m) == (isempty(candidates) ? nothing : first(candidates))
        snapshot = topological_distance_matrix(m)
        snapshot[1,1] = 100
        @test bonds_between(m, 0, 0) == 0
    end
    m = graph_molecule("CCC.O")
    for query in 1:3
        @test bonds_between(m, 0, 3) == -1
        @test bonds_between(m, 0, 2) == 2
        @test isnothing(atoms_on_shortest_path(m, 0, 3))
        @test bonds_between(m, 3, 0) == -1
    end
    old = topological_distance_matrix(m)
    @test build_from_smiles!(m, "CC")
    @test topological_distance_matrix(m) == [0 1; 1 0]
    @test size(old) == (4, 4)
    empty = Molecule()
    @test longest_path(empty) == 0
    @test isnothing(most_distant_pair(empty))
    @test size(topological_distance_matrix(empty)) == (0, 0)
    for query in (are_bonded, bond_between_atoms, bonds_between, atoms_on_shortest_path, all_atoms_between)
        @test_throws BoundsError query(m, -1, 0)
        @test_throws BoundsError query(m, 0, 2)
        @test_throws BoundsError query(empty, 0, 0)
    end
end

@testset "Owned bond lookup snapshots" begin
    m = graph_molecule("C=CC#N.c1ccccc1")
    snapshots = bonds(m)
    for bond in snapshots
        @test bond_between_atoms(m, bond.a1, bond.a2) == bond
        @test bond_between_atoms(m, bond.a2, bond.a1) == bond
    end
    @test bond_between_atoms(m, 0, 2) === nothing
    @test bond_between_atoms(m, 0, 0) === nothing
    @test bond_between_atoms(m, 0, 4) === nothing
    saved = bond_between_atoms(m, 0, 1)
    @test saved.btype === :double
    @test build_from_smiles!(m, "CC")
    @test saved.btype === :double
    @test bond_between_atoms(m, 0, 1).btype === :single
end
