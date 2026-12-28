@testset "Substructure counts and owned embeddings" begin
    molecule = Molecule()
    @test build_from_smiles!(molecule, "CCO")
    query = SubstructureQuery("CO")
    results = SubstructureResults()
    @test isempty(results)
    @test embeddings(results) == Vector{Int}[]
    @test embeddings(results) isa Vector{Vector{Int}}
    @test substructure_search(query, molecule) == 1
    @test matches(query, molecule) === true
    @test substructure_search(query, molecule, results) == 1
    @test number_embeddings(results) == 1
    @test hits_found(results) == 1
    @test results[1] == [1, 2]
    @test results[end] == [1, 2]
    @test collect(results) == [[1, 2]]
    @test embeddings(results) == [[1, 2]]
    @test embeddings(query, molecule) == [[1, 2]]
    @test_throws BoundsError results[0]
    @test_throws BoundsError results[-1]
    @test_throws BoundsError results[2]
    @test_throws BoundsError results[big(typemax(Int)) + 1]

    saved = embeddings(results)
    first_copy = results[1]
    first_copy[1] = 99
    @test results[1] == [1, 2]
    @test build_from_smiles!(molecule, "C")
    @test !matches(query, molecule)
    @test substructure_search(query, molecule, results) == 0
    @test isempty(results)
    @test hits_found(results) == 0
    @test isempty(embeddings(results))
    @test saved == [[1, 2]]
    @test first_copy == [99, 2]
    @test reset!(results) === results
    @test isempty(results)
    @test substructure_search(query, Molecule(), results) == 0
    GC.gc()
    @test saved == [[1, 2]]

    @test build_from_smiles!(molecule, "OCCO")
    oxygen = SubstructureQuery("O")
    @test substructure_search(oxygen, molecule, results) == 2
    @test Set(Tuple.(embeddings(results))) == Set([(0,), (3,)])
    @test length(collect(results)) == 2  # Includes the final embedding.
    @test reset!(results) === results
    @test number_embeddings(results) == 0
    @test hits_found(results) == 0
end

@testset "Query construction, errors and configuration" begin
    molecule = Molecule()
    @test build_from_smiles!(molecule, "CCO")
    uninitialised = SubstructureQuery()
    @test_throws ArgumentError matches(uninitialised, molecule)
    @test_throws ArgumentError substructure_search(uninitialised, molecule)
    @test_throws ArgumentError embeddings(uninitialised, molecule)
    @test_throws ArgumentError SubstructureQuery("[")
    @test_throws ArgumentError SubstructureQuery("")
    @test_throws ArgumentError SubstructureQuery("O"; unique_embeddings=1)
    @test build_from_smarts!(uninitialised, "CO")
    @test !build_from_smarts!(uninitialised, "[")
    @test !build_from_smarts!(uninitialised, "")
    @test embeddings(uninitialised, molecule) == [[1, 2]]
    @test build_from_smarts!(uninitialised, "OC")
    @test embeddings(uninitialised, molecule) == [[2, 1]]
    @test !read_proto!(uninitialised, "/no/such/query.textproto")
    @test embeddings(uninitialised, molecule) == [[2, 1]]

    chain = Molecule()
    @test build_from_smiles!(chain, "CCCC")
    query = SubstructureQuery("CC"; unique_embeddings=true)
    @test length(embeddings(query, chain)) == 3
    @test set_find_unique_embeddings_only!(query, false) === query
    @test length(embeddings(query, chain)) == 6
    @test set_find_unique_embeddings_only!(query) === query
    @test length(embeddings(query, chain)) == 3
    @test set_max_matches_to_find!(query, 1) === query
    @test length(embeddings(query, chain)) == 1
    @test build_from_smarts!(query, "C")
    @test length(embeddings(query, chain)) == 1
    for invalid in (0, -1, 1.5, true, big(typemax(Int32)) + 1, nothing)
        @test_throws ArgumentError set_max_matches_to_find!(query, invalid)
        if invalid !== nothing
            @test_throws ArgumentError SubstructureQuery("C"; max_matches=invalid)
        end
    end
    fresh = SubstructureQuery("C"; max_matches=2)
    @test substructure_search(fresh, chain) == 2
end

@testset "Textproto queries and LillyMol SMARTS extensions" begin
    molecule = Molecule()
    @test build_from_smiles!(molecule, "OCCO")
    mktempdir() do directory
        filename = joinpath(directory, "oxygen query.textproto")
        write(filename, "query { smarts: \"O\" max_matches_to_find: 1 }\n")
        query = SubstructureQuery()
        @test read_proto!(query, filename)
        @test substructure_search(query, molecule) == 1
        # Explicit user options override settings in the loaded proto.
        override = SubstructureQuery(; max_matches=2)
        @test read_proto!(override, filename)
        @test substructure_search(override, molecule) == 2
        malformed = joinpath(directory, "bad.textproto")
        write(malformed, "not a valid protobuf")
        @test !read_proto!(query, malformed)
        @test substructure_search(query, molecule) == 1
    end
    benzene = Molecule()
    @test build_from_smiles!(benzene, "c1ccccc1")
    @test matches(SubstructureQuery("[/IWfss1c]"; max_matches=1), benzene)
    @test !matches(SubstructureQuery("[/IWfss2c]"; max_matches=1), benzene)
    # Recursive SMARTS are interpreted by LillyMol, not by Julia.
    @test matches(SubstructureQuery("[\$(O-C)]"), molecule)
end

@testset "Embedding vectors survive native object collection" begin
    retained = let
        molecule = Molecule()
        build_from_smiles!(molecule, repeat("C", 200))
        query = SubstructureQuery("C")
        results = SubstructureResults()
        @test substructure_search(query, molecule, results) == 200
        output = embeddings(results)
        reset!(results)
        output
    end
    GC.gc()
    @test length(retained) == 200
    @test Set(only.(retained)) == Set(0:199)
end

@testset "Molecule input and searching together" begin
    mktempdir() do directory
        input = joinpath(directory, "molecules.smi")
        write(input, "CCO ethanol\nCCC propane\nCO methanol\n")
        query = SubstructureQuery("CO"; unique_embeddings=true)
        selected = [(name(m), embeddings(query, m)) for m in slurp(input) if matches(query, m)]
        @test selected == [("ethanol", [[1, 2]]), ("methanol", [[0, 1]])]
        streamed = MolReader(input) do reader
            [name(m) for m in reader if matches(query, m)]
        end
        @test streamed == ["ethanol", "methanol"]
    end
end
