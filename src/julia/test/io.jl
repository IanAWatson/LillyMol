@testset "Bulk and streaming molecule input" begin
    mktempdir() do directory
        input = joinpath(directory, "input molecules.smi")
        write(input, "C methane\nCO methanol\nCCO ethanol\n")
        bulk = slurp(input)
        @test bulk isa Vector{<:Molecule}
        @test natoms.(bulk) == [1, 2, 3]
        @test name.(bulk) == ["methane", "methanol", "ethanol"]
        @test firstindex(bulk) == 1
        @test atomic_number(bulk[2], 1) == 8
        for limit in (0, 1, 2, 3, 10)
            expected = [1, 2, 3][1:min(limit, 3)]
            @test natoms.(slurp(input; max_molecules=limit)) == expected
            reader = MolReader(input; max_molecules=limit)
            @test natoms.(collect(reader)) == expected
            @test !isopen(reader)
            @test iterate(reader) === nothing
            close(reader)  # Idempotent.
        end
        @test MolReader(input) do reader
            natoms.(collect(reader)) == [1, 2, 3]
        end
        reader = MolReader(input)
        first_molecule = first(reader)
        @test isopen(reader)
        close(reader)
        @test !isopen(reader)
        @test natoms(first_molecule) == 1
        @test name(first_molecule) == "methane"
        @test iterate(reader) === nothing
        observed = Ref{Union{Nothing,MolReader}}(nothing)
        @test_throws ErrorException MolReader(input) do reader
            observed[] = reader
            error("test body failed")
        end
        @test !isopen(observed[])

        empty = joinpath(directory, "empty.smi")
        write(empty, "")
        @test isempty(slurp(empty))
        @test isempty(collect(MolReader(empty)))
        @test_throws ErrorException slurp(joinpath(directory, "missing.smi"))
        @test_throws ErrorException MolReader(joinpath(directory, "missing.smi"))
        @test_throws ErrorException slurp(joinpath(directory, "missing.smi"); max_molecules=0)
        for limit in (-1, 1.5, true, big(typemax(Int64)) + 1)
            @test_throws ArgumentError slurp(input; max_molecules=limit)
            @test_throws ArgumentError MolReader(input; max_molecules=limit)
        end
        @test_throws ArgumentError slurp(input; file_type=:unknown)
        @test_throws ArgumentError MolReader(input; file_type=:unknown)
        misleading = joinpath(directory, "actually_smiles.sdf")
        cp(input, misleading)
        @test natoms.(slurp(misleading; file_type=:smi)) == [1, 2, 3]
        @test natoms.(slurp(misleading; file_type="smi")) == [1, 2, 3]
        @test natoms.(slurp(misleading; file_type=:usmi)) == [1, 2, 3]
        extensionless = joinpath(directory, "molecules")
        cp(input, extensionless)
        @test natoms.(slurp(extensionless)) == [1, 2, 3]

        bad = joinpath(directory, "invalid.smi")
        write(bad, "C valid\nnot_a_smiles invalid\nCC later\n")
        @test_throws ErrorException slurp(bad)
        @test isempty(slurp(bad; max_molecules=0))
        @test natoms.(slurp(bad; max_molecules=1)) == [1]
        reader = MolReader(bad)
        retained = first(reader)
        @test_throws ErrorException iterate(reader)
        @test !isopen(reader)
        @test natoms(retained) == 1
        @test natoms.(collect(MolReader(bad; max_molecules=1))) == [1]

        sdf = joinpath(directory, "example.sdf")
        write(sdf, """methanol
  LillyMol

  2  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
\$\$\$\$
""")
        @test natoms.(slurp(sdf)) == [2]
        @test name(only(slurp(sdf))) == "methanol"
        @test natoms.(collect(MolReader(sdf; file_type=:sdf))) == [2]

        # Exercise ownership and GC during native array growth and after readers close.
        many = joinpath(directory, "many.smi")
        write(many, repeat("CCO ethanol\n", 5000))
        products = slurp(many)
        GC.gc()
        @test length(products) == 5000
        @test all(m -> natoms(m) == 3, products)
        @test build_from_smiles!(products[1], "C")
        @test natoms(products[2]) == 3
        survivor = products[end]
        products = nothing
        GC.gc()
        @test atomic_number(survivor, 2) == 8
        @test natoms.(bulk) == [1, 2, 3]
    end
end

@testset "Standard input and bounded reads" begin
    for mode in ("bulk", "stream")
        command = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, "stdin.jl")) $mode`
        text = "C methane\nCO methanol\nnot_a_smiles must_not_be_read\n"
        output = read(pipeline(command; stdin=IOBuffer(text)), String)
        @test occursin("stdin $mode passed", output)
    end
end
