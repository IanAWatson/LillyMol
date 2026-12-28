@testset "Reject incompatible Julia before running user code" begin
    mktempdir() do directory
        checker = joinpath(directory, "runtime_check.jl")
        cp(joinpath(@__DIR__, "..", "runtime_check.jl"), checker)
        mkpath(joinpath(directory, "lib"))
        write(joinpath(directory, "lib", "julia.version"), "0.0")
        log = joinpath(directory, "stderr.txt")
        process = open(log, "w") do io
            run(pipeline(ignorestatus(`$(Base.julia_cmd()) --startup-file=no -L $checker -e 'println("USER_CODE_RAN")'`),
                         stdout=io, stderr=io))
        end
        @test process.exitcode == 1
        output = read(log, String)
        @test occursin("Julia version mismatch", output)
        @test occursin("build_julia.sh", output)
        @test !occursin("USER_CODE_RAN", output)
    end
end
