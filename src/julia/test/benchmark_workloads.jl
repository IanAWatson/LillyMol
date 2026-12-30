include(joinpath(@__DIR__,"..","benchmarks","property_workload.jl"))

@testset "Host-language aromatic-acid and Lipinski workload definitions" begin
    molecules = slurp(joinpath(@__DIR__,"..","benchmarks","connection_examples.smi"))
    @test length(molecules) == 21
    for (i,m) in enumerate(molecules)
        @test PropertyWorkload.aromatic_acid_scalar(m) === (i <= 5)
        @test PropertyWorkload.aromatic_acid_views(m) === (i <= 5)
        # Whole-library counters are independent test oracles only. Timed
        # kernels themselves use primitive properties and neighbour traversal.
        expected = (lipinski_num_h_donors(m),lipinski_num_h_acceptors(m))
        @test PropertyWorkload.lipinski_scalar(m) == expected
        @test PropertyWorkload.lipinski_views(m) == expected
    end
    @test PropertyWorkload.lipinski_scalar(molecules[14]) == (3,1) # ammonia
    @test PropertyWorkload.lipinski_scalar(molecules[15]) == (4,1) # ammonium
    @test PropertyWorkload.lipinski_scalar(molecules[16]) == (3,1) # explicit H
    @test PropertyWorkload.lipinski_scalar(molecules[21]) == (2,1) # water
    @test PropertyWorkload.aromatic_acid_scalar(Molecule()) === false
    @test PropertyWorkload.lipinski_scalar(Molecule()) == (0,0)
end
