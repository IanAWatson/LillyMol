# Invoked by build_julia.sh with a private depot, not the user's default depot.
using TOML
using Pkg

prefix = abspath(only(ARGS))
artifacts = joinpath(first(DEPOT_PATH), "artifacts")
mkpath(artifacts)
# This override applies only to processes using the private LillyMol depot.
open(joinpath(artifacts, "Overrides.toml"), "w") do io
    TOML.print(io, Dict("3eaa8342-bff7-56a5-9981-c04077f7cee7" =>
                        Dict("libcxxwrap_julia" => prefix)))
end
Pkg.resolve()
Pkg.instantiate(; allow_autoprecomp=false)
using CxxWrap
realpath(CxxWrap.prefix_path()) == realpath(prefix) ||
    error("CxxWrap did not load the local libcxxwrap installation")
println("CxxWrap uses ", CxxWrap.prefix_path())
