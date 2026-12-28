# Loaded by run_julia.sh before a script, -e expression, or interactive session.
module LillyMolRuntimeCheck
const package_dir = @__DIR__
const expected_version = strip(read(joinpath(package_dir, "lib", "julia.version"), String))
const actual_version = string(VERSION.major, ".", VERSION.minor)
if actual_version != expected_version
    println(stderr, "LillyMol Julia version mismatch: built for ", expected_version,
            ", running ", actual_version, ". Rebuild with src/julia/build_julia.sh.")
    exit(1)
end
end
