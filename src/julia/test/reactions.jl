const reaction_test_directory = joinpath(@__DIR__, "reactions")
function reaction_test_molecule(text)
    molecule = Molecule()
    @test build_from_smiles!(molecule, text)
    return molecule
end

@testset "Reaction products, matches and bulk grouping" begin
    reaction = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    @test name(reaction) == "chlorine_to_fluorine"
    molecule = reaction_test_molecule("ClCCC(Cl)C start")
    original = smiles(molecule)
    products = apply_reaction(reaction, molecule)
    @test products isa Vector{<:Molecule}
    @test length(products) == 2
    @test all(natoms(product) == natoms(molecule) for product in products)
    for product in products
        numbers = [atomic_number(product, i) for i in 0:natoms(product)-1]
        @test count(==(9), numbers) == 1
        @test count(==(17), numbers) == 1
    end
    @test smiles(molecule) == original
    @test name(molecule) == "start"
    nonmatch = reaction_test_molecule("CCO")
    @test isempty(apply_reaction(reaction, nonmatch))
    groups = apply_reaction(reaction, [molecule, nonmatch, molecule])
    @test length.(groups) == [2, 0, 2]
    @test groups isa Vector{<:Vector{<:Molecule}}
    @test smiles.(groups[1]) == smiles.(groups[3])
    @test isempty(apply_reaction(reaction, Molecule[]))
    @test length.(apply_reaction(reaction, view([molecule, nonmatch], 1:2))) == [2, 0]
    set_isotope!(groups[1][1], 0, 23)
    @test all(isotope(product, 0) != 23 for product in groups[3])
    @test isotope(molecule, 0) == 0
    GC.gc()
    @test natoms(products[1]) == natoms(molecule)
end

@testset "Reaction embedding options and local deduplication" begin
    filename = joinpath(reaction_test_directory, "carbon_to_nitrogen.textproto")
    molecule = reaction_test_molecule("CC")
    reaction = Reaction(filename)
    @test length(apply_reaction(reaction, molecule; deduplicate=false)) == 2
    @test length(apply_reaction(reaction, molecule)) == 1
    @test length(apply_reaction(reaction, molecule)) == 1  # No persistent cache.
    @test length.(apply_reaction(reaction, [molecule, molecule])) == [1, 1]
    unique = Reaction(filename; unique_embeddings=true)
    @test length(apply_reaction(unique, molecule; deduplicate=false)) == 1
    @test read_proto!(unique, filename)
    @test length(apply_reaction(unique, molecule; deduplicate=false)) == 1
    @test_throws ArgumentError Reaction(filename; unique_embeddings=1)
    @test_throws ArgumentError Reaction(filename; unique_embeddings="true")
end

@testset "Fixed reaction reagents and real MedchemWizard transformations" begin
    fixed = Reaction(joinpath(reaction_test_directory, "fixed_reagents.textproto"))
    molecule = reaction_test_molecule("CCO")
    products = apply_reaction(fixed, molecule)
    @test length(products) == 2
    @test all(natoms(product) == 4 for product in products)
    @test any(atomic_number(product, 3) == 7 for product in products)
    @test natoms(molecule) == 3
    home = normpath(joinpath(@__DIR__, "..", "..", ".."))
    boc = Reaction(joinpath(home, "data", "MedchemWizard", "rmtboc.rxn"))
    protected = reaction_test_molecule("CC(C)(C)OC(=O)NCC")
    products = apply_reaction(boc, protected)
    @test length(products) == 1
    @test natoms(products[1]) == 3
    @test count(i -> isotope(products[1], i) == 1, 0:2) == 1
    @test natoms(protected) == 10
    insertion = Reaction(joinpath(home, "data", "MedchemWizard", "methoxy_to_benzofuran.rxn"))
    anisole = reaction_test_molecule("COc1ccccc1")
    products = apply_reaction(insertion, anisole)
    @test length(products) == 1
    @test natoms(products[1]) == natoms(anisole) + 1
    @test count(i -> is_aromatic(products[1], i), 0:natoms(products[1])-1) == 9
end

@testset "Reaction failures, transactional reload and owned lifetimes" begin
    filename = joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto")
    reaction = Reaction(filename)
    molecule = reaction_test_molecule("CCl")
    @test !read_proto!(reaction, "/no/such/reaction.textproto")
    @test name(reaction) == "chlorine_to_fluorine"
    @test length(apply_reaction(reaction, molecule)) == 1
    mktempdir() do directory
        bad = joinpath(directory, "bad.textproto")
        write(bad, "not_a_reaction: true")
        @test !read_proto!(reaction, bad)
        @test_throws ArgumentError Reaction(bad)
        external = joinpath(directory, "external.textproto")
        write(external, "scaffold { smarts: \"O\" } sidechain { id: 1 join { a1: 0 a2: 0 } }")
        @test !read_proto!(reaction, external)
        @test_throws ArgumentError Reaction(external)
        @test length(apply_reaction(reaction, molecule)) == 1
    end
    @test_throws ErrorException apply_reaction(reaction, Molecule())
    error = try
        apply_reaction(reaction, [molecule, Molecule()])
        nothing
    catch err
        err
    end
    @test error isa ErrorException
    @test occursin("row 2", sprint(showerror, error))
    @test length(apply_reaction(reaction, molecule)) == 1
    products = let
        temporary = Reaction(filename)
        apply_reaction(temporary, reaction_test_molecule("CCl"))
    end
    GC.gc()
    @test natoms(products[1]) == 2
    @test atomic_number(products[1], 1) == 9
end

@testset "Reaction maps, stereochemistry and relative query files" begin
    reaction = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    mapped = reaction_test_molecule("[Cl:17]CC")
    product = only(apply_reaction(reaction, mapped))
    @test occursin(":17]", smiles(product))  # Duplicate keys must not hide maps.
    @test occursin(":17]", smiles(mapped))
    chiral = reaction_test_molecule("F[C@H](Br)CCCl")
    set_isotope!(chiral, 3, 13)
    original = smiles(chiral)
    products = apply_reaction(reaction, chiral)
    @test smiles(chiral) == original
    @test occursin("@", smiles(only(products)))
    @test isotope(only(products), 3) == 13
    mktempdir(prefix="julia reactions ") do directory
        query = joinpath(directory, "chlorine query.textproto")
        write(query, "query { smarts: \"[Cl]\" }")
        filename = joinpath(directory, "reaction.textproto")
        write(filename, "name: \"relative_query\" scaffold { query_file: \"chlorine query.textproto\" change_element { atom: 0 element: \"F\" } }")
        relative = Reaction(filename)
        @test length(apply_reaction(relative, mapped)) == 1
        write(filename, "scaffold { }")
        @test !read_proto!(relative, filename)
        @test length(apply_reaction(relative, mapped)) == 1
    end
    mktempdir() do directory
        filename = joinpath(directory, "unique.textproto")
        source = read(joinpath(reaction_test_directory, "carbon_to_nitrogen.textproto"), String)
        write(filename, replace(source, "find_unique_embeddings: false" => "find_unique_embeddings: true"))
        molecule = reaction_test_molecule("CC")
        @test length(apply_reaction(Reaction(filename), molecule; deduplicate=false)) == 1
        @test length(apply_reaction(Reaction(filename; unique_embeddings=false), molecule; deduplicate=false)) == 2
    end
end

@testset "Reaction scaffold searches reuse substructure results" begin
    reaction = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    molecule = reaction_test_molecule("ClCCC(Cl)C")
    original = smiles(molecule)
    results = SubstructureResults()
    @test substructure_search(reaction, molecule) == 2
    @test matches(reaction, molecule) === true
    @test substructure_search(reaction, molecule, results) == 2
    @test number_embeddings(results) == 2
    @test hits_found(results) == 2
    @test Set(Tuple.(embeddings(results))) == Set([(0,), (4,)])
    @test embeddings(reaction, molecule) == embeddings(results)
    saved = embeddings(results)
    changed = results[1]
    changed[1] = 99
    @test results[1][1] != 99
    nonmatch = reaction_test_molecule("CCO")
    @test substructure_search(reaction, nonmatch, results) == 0
    @test isempty(results)
    @test hits_found(results) == 0
    @test !matches(reaction, nonmatch)
    @test isempty(embeddings(reaction, nonmatch))
    @test substructure_search(reaction, molecule, results) == 2
    @test substructure_search(reaction, Molecule(), results) == 0
    @test isempty(results)
    @test !matches(reaction, Molecule())
    @test smiles(molecule) == original
    GC.gc()
    @test saved == [[0], [4]]
    # The same result storage can alternate between ordinary and reaction queries.
    query = SubstructureQuery("O")
    @test substructure_search(query, nonmatch, results) == 1
    @test substructure_search(reaction, molecule, results) == 2
    @test length(results) == 2
end

@testset "Apply a reaction at a selected ordered embedding" begin
    reaction = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    molecule = reaction_test_molecule("ClCCC(Cl)C")
    sites = embeddings(reaction, molecule)
    for site in sites
        products = apply_reaction(reaction, molecule, site)
        @test length(products) == 1
        @test atomic_number(only(products), site[1]) == 9
        @test atomic_number(molecule, site[1]) == 17
    end
    @test length(apply_reaction(reaction, molecule)) == 2
    @test length(apply_reaction(reaction, molecule, view(sites[1], :))) == 1
    fixed = Reaction(joinpath(reaction_test_directory, "fixed_reagents.textproto"))
    alcohol = reaction_test_molecule("OCCO")
    for site in embeddings(fixed, alcohol)
        products = apply_reaction(fixed, alcohol, site)
        @test length(products) == 2
        @test all(natoms(product) == 5 for product in products)
        @test all(ncon(product, site[1]) == 2 for product in products)
        @test ncon(alcohol, site[1]) == 1
    end
    products = let
        temporary = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
        input = reaction_test_molecule("CCl")
        apply_reaction(temporary, input, only(embeddings(temporary, input)))
    end
    GC.gc()
    @test atomic_number(only(products), 1) == 9
    # Query order matters, even for two vectors containing the same atom set.
    mktempdir() do directory
        filename = joinpath(directory, "ordered.textproto")
        write(filename, "scaffold { smarts: \"[Cl]-[C]\" change_element { atom: 0 element: \"F\" } }")
        ordered = Reaction(filename)
        site = only(embeddings(ordered, reaction_test_molecule("CCl")))
        @test site == [1, 0]
        @test_throws ArgumentError apply_reaction(ordered, reaction_test_molecule("CCl"), reverse(site))
    end
end

@testset "Selected reaction embedding validation and recovery" begin
    reaction = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    molecule = reaction_test_molecule("ClCCC(Cl)C")
    for invalid in (Int[], [-1], [6], [true], [0.0], ["0"], [big(typemax(Int64)) + 1],
                    [1], [0, 4], [0, 0])
        @test_throws ArgumentError apply_reaction(reaction, molecule, invalid)
    end
    @test length(apply_reaction(reaction, molecule, [0])) == 1
    stale = first(embeddings(reaction, molecule))
    @test build_from_smiles!(molecule, "CCCCCC")
    @test_throws ArgumentError apply_reaction(reaction, molecule, stale)
    @test isempty(apply_reaction(reaction, molecule))
    @test isempty(embeddings(reaction, molecule))
    @test build_from_smiles!(molecule, "ClCCC(Cl)C")
    @test length(apply_reaction(reaction, molecule, stale)) == 1
    # Reloading a reaction invalidates embeddings that no longer satisfy its query.
    @test read_proto!(reaction, joinpath(reaction_test_directory, "fixed_reagents.textproto"))
    @test_throws ArgumentError apply_reaction(reaction, molecule, stale)
    @test_throws ArgumentError apply_reaction(reaction, Molecule(), [0])
end
