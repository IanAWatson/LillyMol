include("../benchmarks/graph_workload.jl")
@testset "Host-language BFS and recursive paths" begin
    for (z,adjacency,distance,paths) in (
        (Int[],Vector{Int}[],0,0),
        ([8],[Int[]],0,0),
        ([8,7],[Int[],Int[]],0,0),
        ([8,6,7],[[1],[0,2],[1]],2,0),
        ([8,6,6,6,6,7],[[1],[0,2],[1,3],[2,4],[3,5],[4]],5,1),
        (fill(7,6),[[mod(i-1,6),mod(i+1,6)] for i in 0:5],3,6))
        neighbours = i -> adjacency[i+1]
        @test GraphWorkload.separation(z,neighbours) == distance
        @test GraphWorkload.paths(z,neighbours) == paths
    end
    for (smiles,distance) in (("OCCN",3),("N1CCOCC1",3),("OCC.O",0),("CC",0),("NCC(CO)CN",4))
        m = MolFromSmiles(smiles)
        graphs = GraphWorkload.extract([m])
        @test only(GraphWorkload.direct([m],GraphWorkload.separation)) == distance
        @test GraphWorkload.cached(graphs,GraphWorkload.separation) == GraphWorkload.direct([m],GraphWorkload.separation)
        @test GraphWorkload.cached(graphs,GraphWorkload.paths) == GraphWorkload.direct([m],GraphWorkload.paths)
    end
end
