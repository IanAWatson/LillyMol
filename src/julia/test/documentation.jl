using TOML

# Inspect exports, rather than maintaining a second hand-written API list.
public_api(mod) = filter(name -> name != nameof(mod), names(mod))
function undocumented_public(mod)
    metadata = Base.Docs.meta(mod)
    return filter(public_api(mod)) do name
        !haskey(metadata, Base.Docs.Binding(mod, name))
    end
end

module DocumentationFixture
export undocumented
undocumented() = nothing
end

@testset "Documentation coverage and Python parity inventory" begin
    @test undocumented_public(DocumentationFixture) == [:undocumented]
    @test isempty(undocumented_public(LillyMol))
    entries = TOML.parsefile(joinpath(@__DIR__, "..", "docs", "python_parity.toml"))["operation"]
    mapped = Symbol[Symbol(entry["julia"]) for entry in entries]
    @test length(mapped) == length(unique(mapped))
    @test Set(mapped) == Set(public_api(LillyMol))
    for entry in entries
        name = Symbol(entry["julia"])
        @test isdefined(LillyMol, name)
        @test !isempty(entry["python"])
        @test !isempty(entry["notes"])
        # Keep the common description tied to the Julia help without requiring
        # language-specific signatures and examples to have identical wording.
        registered = Base.Docs.meta(LillyMol)[Base.Docs.Binding(LillyMol, name)]
        help = join((join(doc.text) for doc in values(registered.docs)), "\n")
        @test occursin(entry["summary"], help)
        println(entry["julia"], " ↔ ", entry["python"], ": ", entry["notes"])
    end
end

@testset "Molecule writer Base method documentation" begin
    metadata = Base.Docs.meta(LillyMol)
    for (name, signature) in ((:write, Tuple{MolWriter,Molecule}),
                              (:close, Tuple{MolWriter}),
                              (:flush, Tuple{MolWriter}),
                              (:isopen, Tuple{MolWriter}))
        binding = Base.Docs.Binding(Base, name)
        @test haskey(metadata, binding)
        @test haskey(metadata[binding].docs, signature)
    end
end

@testset "Standardisation constructor help includes application" begin
    registered = Base.Docs.meta(LillyMol)[Base.Docs.Binding(LillyMol, :ChemicalStandardisation)]
    help = join((join(doc.text) for doc in values(registered.docs)), "\n")
    @test occursin("changes = standardise!(standardisation, molecule)", help)
    @test occursin("modifies the molecule in place", help)
    @test occursin("transformation count", help)
end

@testset "Molecule iteration and display documentation" begin
    metadata = Base.Docs.meta(LillyMol)
    for (name, signature) in ((:length, Tuple{Molecule}),
                              (:iterate, Union{Tuple{Molecule},Tuple{Molecule,Int}}),
                              (:show, Tuple{IO,Molecule}),
                              (:show, Tuple{IO,AtomView}))
        binding = Base.Docs.Binding(Base, name)
        @test haskey(metadata, binding)
        @test haskey(metadata[binding].docs, signature)
    end
end

@testset "Molecule native copy documentation" begin
    metadata = Base.Docs.meta(LillyMol)
    binding = Base.Docs.Binding(Base, :copy)
    @test haskey(metadata, binding)
    @test haskey(metadata[binding].docs, Tuple{Molecule})
    help = join((join(doc.text) for doc in values(metadata[binding].docs)), "\n")
    @test occursin("deepcopy", help)
    @test occursin("user-data", help)
end
