# This inventory goes in the opposite direction from python_parity.toml:
# every source-declared named Python method must have an explicit Julia decision.
function python_member_counts(section)
    counts = Dict{String,Int}()
    for found in eachmatch(r"\.def(?:_prop_rw|_prop_ro)?\s*\(\s*\"([^\"]+)\"", section)
        name = found.captures[1]
        counts[name] = get(counts, name, 0) + 1
    end
    return counts
end

@testset "Complete Python core member inventory" begin
    source_root = normpath(joinpath(@__DIR__, "..", ".."))
    molecule = read(joinpath(source_root, "nanobind", "lillymol_nb_molecule.cc"), String)
    atom_bond = read(joinpath(source_root, "nanobind", "lillymol_nb_atom_bond.cc"), String)
    sections = Dict(
        "Molecule" => split(split(molecule, "nb::class_<Molecule>"; limit=2)[2],
                            "  m.def(\"set_copy_name"; limit=2)[1],
        "Atom" => split(split(atom_bond, "nb::class_<Atom>"; limit=2)[2],
                        "nb::class_<Bond>"; limit=2)[1],
        "Bond" => split(atom_bond, "nb::class_<Bond>"; limit=2)[2])
    entries = TOML.parsefile(joinpath(@__DIR__, "..", "docs", "python_members.toml"))["member"]
    keys = [(entry["class"], entry["name"]) for entry in entries]
    @test length(keys) == length(unique(keys))
    for (class, section) in sections
        expected = python_member_counts(section)
        recorded = Dict(entry["name"] => entry["overloads"] for entry in entries if entry["class"] == class)
        @test recorded == expected
    end
    for entry in entries
        @test entry["status"] in ("implemented", "partial", "deferred", "omitted")
        @test haskey(sections, entry["class"])
        @test !isempty(entry["notes"])
        @test !isempty(entry["group"])
        if entry["status"] in ("implemented", "partial")
            @test !isempty(entry["julia"])
            # Field/protocol alternatives are documented explicitly; exports
            # are checked by the existing forward parity inventory test.
            target = entry["julia"]
            if !startswith(target, "snapshot.")
                @test isdefined(LillyMol, Symbol(target)) || isdefined(Base, Symbol(target))
            end
        end
    end
end
