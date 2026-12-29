@testset "Reaction text construction and definition round trips" begin
    cases = [("chlorine_to_fluorine.textproto", "ClCCC(Cl)C"),
             ("carbon_to_nitrogen.textproto", "CC"),
             ("fixed_reagents.textproto", "CCO")]
    for (filename, text) in cases
        filename = joinpath(reaction_test_directory, filename)
        source = read(filename, String)
        original = Reaction(filename)
        from_text = Reaction(; textproto=source)
        molecule = reaction_test_molecule(text)
        @test name(from_text) == name(original)
        @test embeddings(from_text, molecule) == embeddings(original, molecule)
        @test smiles.(apply_reaction(from_text, molecule; deduplicate=false)) ==
              smiles.(apply_reaction(original, molecule; deduplicate=false))
        exported = to_textproto(from_text)
        @test exported isa String
        @test !isempty(exported)
        rebuilt = Reaction(; textproto=exported)
        @test to_textproto(rebuilt) == exported
        @test smiles.(apply_reaction(rebuilt, molecule; deduplicate=false)) ==
              smiles.(apply_reaction(original, molecule; deduplicate=false))
        @test build_from_textproto!(from_text, exported)
        @test name(from_text) == name(original)
    end
    reaction = Reaction(; textproto="""
        # Formatting comments are not retained, but proto comment fields are.
        name: "fluorinate α"
        comment: "first comment"
        comment: "second comment"
        scaffold { smarts: "Cl" change_element { atom: 0 element: "F" } }
        """)
    @test name(reaction) == "fluorinate α"
    exported = to_textproto(reaction)
    @test occursin("first comment", exported)
    @test occursin("second comment", exported)
    @test name(Reaction(; textproto=exported)) == "fluorinate α"
    @test !occursin("Formatting comments", exported)
    GC.gc()
    @test exported == to_textproto(reaction)
end

@testset "Reaction text failures preserve the previous native reaction and definition" begin
    source = read(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"), String)
    reaction = Reaction(; textproto=source)
    original = to_textproto(reaction)
    molecule = reaction_test_molecule("CCl")
    for invalid in ("", "not_a_reaction: true", "scaffold {}",
                    "scaffold { smarts: \"[\" }",
                    "scaffold { smarts: \"Cl\" } sidechain { id: 1 }")
        @test !build_from_textproto!(reaction, invalid)
        @test to_textproto(reaction) == original
        @test length(apply_reaction(reaction, molecule)) == 1
        @test_throws ArgumentError Reaction(; textproto=invalid)
    end
    @test_throws ArgumentError build_from_textproto!(reaction, source; directory="")
    @test_throws ArgumentError build_from_textproto!(reaction, source; directory="bad\0path")
    @test_throws ArgumentError Reaction(; textproto=source, unique_embeddings=1)
    @test !read_proto!(reaction, "/no/such/reaction.textproto")
    @test to_textproto(reaction) == original
    updated = replace(source, "chlorine_to_fluorine" => "new_name")
    @test build_from_textproto!(reaction, updated)
    @test name(reaction) == "new_name"
    @test occursin("new_name", to_textproto(reaction))
end

@testset "Reaction text relative query references and separate matching overrides" begin
    mktempdir(prefix="julia reaction text ") do directory
        query = joinpath(directory, "chlorine query.textproto")
        write(query, "query { smarts: \"Cl\" }")
        text = "scaffold { query_file: \"chlorine query.textproto\" change_element { atom: 0 element: \"F\" } }"
        files_before = readdir(directory)
        reaction = Reaction(; textproto=text, directory)
        molecule = reaction_test_molecule("CCl")
        @test length(apply_reaction(reaction, molecule)) == 1
        exported = to_textproto(reaction)
        @test occursin("query_file:", exported)
        @test occursin("chlorine query.textproto", exported)
        rebuilt = Reaction(; textproto=exported, directory)
        @test smiles.(apply_reaction(rebuilt, molecule)) == smiles.(apply_reaction(reaction, molecule))
        @test readdir(directory) == files_before  # No temporary input/output file.
    end
    text = read(joinpath(reaction_test_directory, "carbon_to_nitrogen.textproto"), String)
    molecule = reaction_test_molecule("CC")
    unique = Reaction(; textproto=text, unique_embeddings=true)
    @test length(embeddings(unique, molecule)) == 1
    @test build_from_textproto!(unique, text)
    @test length(embeddings(unique, molecule)) == 1
    exported = to_textproto(unique)
    @test length(embeddings(Reaction(; textproto=exported), molecule)) == 2
    @test length(embeddings(Reaction(; textproto=exported, unique_embeddings=true), molecule)) == 1
end

@testset "Reaction definition export preserves reaction-level stereochemistry" begin
    text = """
        name: "set_central_stereo"
        scaffold { smarts: "[CD4](F)(Cl)(Br)I" }
        cip_stereo { atom { component: 0 atom: 0 } rs: CIP_R }
        """
    reaction = Reaction(; textproto=text)
    molecule = reaction_test_molecule("FC(Cl)(Br)I")
    products = apply_reaction(reaction, molecule)
    @test length(products) == 1
    @test occursin("@", smiles(only(products)))
    exported = to_textproto(reaction)
    @test occursin("cip_stereo", exported)
    @test occursin("CIP_R", exported)
    rebuilt = Reaction(; textproto=exported)
    @test smiles.(apply_reaction(rebuilt, molecule)) == smiles.(products)
    @test !occursin("@", smiles(molecule))
end
