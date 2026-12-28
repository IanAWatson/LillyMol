@testset "Writer round trips and cleanup" begin
    mktempdir() do directory
        input = joinpath(directory, "starting.smi")
        write(input, "CCO ethanol\nCO methanol\nCCC propane\n")
        query = SubstructureQuery("CO")
        for format in (:smi, :usmi, :sdf)
            suffix = format == :sdf ? "sdf" : "smi"
            output = joinpath(directory, "labelled_$(format).$suffix")
            observed = Ref{Union{Nothing,MolWriter}}(nothing)
            result = MolWriter(output; file_type=format) do writer
                observed[] = writer
                @test isopen(writer)
                MolReader(input) do reader
                    for molecule in reader
                        for embedding in embeddings(query, molecule)
                            set_isotopes!(molecule, embedding, 1)
                        end
                        @test write(writer, molecule) == 1
                    end
                end
                @test flush(writer) === nothing
                :completed
            end
            @test result === :completed
            @test !isopen(observed[])
            @test close(observed[]) === nothing
            @test_throws ArgumentError write(observed[], Molecule())
            @test_throws ArgumentError flush(observed[])
            loaded = slurp(output)
            @test name.(loaded) == ["ethanol", "methanol", "propane"]
            @test [sum(isotope(m, a) == 1 for a in 0:natoms(m)-1) for m in loaded] == [2, 2, 0]
            @test_throws ArgumentError MolWriter(output)
            @test length(slurp(output)) == 3  # Refusal did not truncate.
        end
        observed = Ref{Union{Nothing,MolWriter}}(nothing)
        output = joinpath(directory, "failed.smi")
        @test_throws ErrorException MolWriter(output) do writer
            observed[] = writer
            error("body failed")
        end
        @test !isopen(observed[])
        @test_throws ArgumentError MolWriter(input)
        @test length(slurp(input)) == 3
        @test_throws ErrorException MolWriter(joinpath(directory, "missing", "out.smi"))
        @test_throws ArgumentError MolWriter("")
        @test_throws ArgumentError MolWriter(joinpath(directory, "bad"); file_type=:bad)
        for (stem, expected) in [("stem", "stem.smi"), ("stem.", "stem.smi"),
                                 ("stem.txt", "stem.txt.smi")]
            output = joinpath(directory, expected)
            # stem and stem. deliberately resolve to the same output path.
            MolWriter(joinpath(directory, stem); overwrite=true) do writer
                @test writer.filename == output
            end
            @test isfile(output)
        end
        MolWriter(joinpath(directory, "unique.usmi")) do writer
            @test writer.filename == joinpath(directory, "unique.usmi.smi")
        end
        @test isfile(joinpath(directory, "unique.usmi.smi"))
        # Surface failures deferred by buffering, not just open failures.
        if Sys.islinux() && ispath("/dev/full")
            full = joinpath(directory, "full.smi")
            symlink("/dev/full", full)
            @test_throws ArgumentError MolWriter(full)
            writer = MolWriter(full; overwrite=true)
            molecule = Molecule()
            build_from_smiles!(molecule, "C")
            failed = false
            try
                write(writer, molecule)
                flush(writer)
            catch error
                @test error isa ErrorException
                failed = true
            finally
                try
                    close(writer)
                catch error
                    @test error isa ErrorException
                    failed = true
                end
            end
            @test failed
            @test !isopen(writer)
        end
    end
end

@testset "Writer stdout remains usable" begin
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, "writer_stdout.jl"))`
    output = read(command, String)
    @test occursin("[1", output)
    @test endswith(output, "WRITER_STDOUT_OK\n")
end
