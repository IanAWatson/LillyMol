# Run before/after rebuilding rings.cc; parsing and ring perception are untimed.
# Output includes full snapshot construction and Julia/C++ boundary costs.
using LillyMol
using Printf
using Statistics

function capture_rings(m, operation, iterations)
    checksum = 0
    for _ in 1:iterations
        if operation == :sssr
            info = ring_info(m)
            checksum += length(info.rings) + length(info.bond_rings)
        else
            extra = non_sssr_rings(m)
            checksum += length(extra)
        end
    end
    return checksum
end

function benchmark_ring_snapshots(label)
    cases = [("triangle", "C1CC1", 20000),
             ("two_triangles", "C1CC1.C1CC1", 20000),
             ("benzene", "c1ccccc1", 20000),
             ("naphthalene", "c1ccc2ccccc2c1", 15000),
             ("cubane", "C12C3C4C1C5C2C3C45", 10000),
             ("large_triangle", repeat("C",600)*"C1CC1", 1000),
             ("large_cubane", repeat("C",600)*"C12C3C4C1C5C2C3C45", 1000)]
    println("implementation\tcase\toperation\tatoms\titerations\tmedian_seconds")
    for (name, text, iterations) in cases
        m = MolFromSmiles(text)
        isnothing(m) && error("cannot parse $name")
        for operation in (:sssr, :extra)
            expected = capture_rings(m, operation, 1)
            capture_rings(m, operation, 100)  # Compile and populate native caches.
            timings = Float64[]
            for _ in 1:5
                GC.gc()
                elapsed = @elapsed actual = capture_rings(m, operation, iterations)
                actual == expected*iterations || error("inconsistent snapshot count")
                push!(timings, elapsed)
            end
            @printf("%s\t%s\t%s\t%d\t%d\t%.6f\n", label, name, operation,
                    natoms(m), iterations, median(timings))
        end
    end
end
benchmark_ring_snapshots(isempty(ARGS) ? "current" : ARGS[1])
