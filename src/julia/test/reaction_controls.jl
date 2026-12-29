@testset "Reachable-product chemistry is per reaction and exportable" begin
    text = """
        scaffold {
            smarts: "C-O-C"
            match_conditions { find_unique_embeddings: true }
            break_bond { a1: 0 a2: 1 }
            remove_fragment: 1
        }
        """
    reaction = Reaction(; textproto=text)
    other = Reaction(; textproto=text)
    molecule = reaction_test_molecule("COCC")
    @test reachable_product_semantics(reaction) === false
    @test natoms(only(apply_reaction(reaction, molecule))) == 1
    @test set_reachable_product_semantics!(reaction) === reaction
    @test reachable_product_semantics(reaction) === true
    @test !reachable_product_semantics(other)
    @test natoms(only(apply_reaction(reaction, molecule))) == 3
    exported = to_textproto(reaction)
    @test occursin("reachable_product_semantics: true", exported)
    rebuilt = Reaction(; textproto=exported)
    @test reachable_product_semantics(rebuilt)
    @test natoms(only(apply_reaction(rebuilt, molecule))) == 3
    @test build_from_textproto!(reaction, text)
    @test reachable_product_semantics(reaction)  # Explicit override survives reload.
    @test set_reachable_product_semantics!(reaction, false) === reaction
    @test !reachable_product_semantics(reaction)
    @test occursin("reachable_product_semantics: false", to_textproto(reaction))
    @test build_from_textproto!(reaction, exported)
    @test !reachable_product_semantics(reaction)  # Explicit false overrides loaded true.
    @test natoms(only(apply_reaction(reaction, molecule))) == 1
    @test !build_from_textproto!(reaction, "not_a_field: true")
    @test !reachable_product_semantics(reaction)
    @test build_from_smirks!(reaction, "[Cl:1]>>[F:1]")
    @test !reachable_product_semantics(reaction)
    @test set_reachable_product_semantics!(reaction) === reaction
    mktempdir() do directory
        path = joinpath(directory, "source.textproto")
        write(path, text)
        @test read_proto!(reaction, path)
        @test reachable_product_semantics(reaction)
        @test natoms(only(apply_reaction(reaction, molecule))) == 3
    end
end

@testset "Reaction scaffold matching controls and rebuilds" begin
    text = """
        scaffold {
            smarts: "[CD2](-[CD1])-[CD1]"
            match_conditions { find_unique_embeddings: false ignore_symmetry_related_matches: false }
            isotope { atom: 0 isotope: 1 }
        }
        """
    reaction = Reaction(; textproto=text)
    molecule = reaction_test_molecule("CCC")
    @test substructure_search(reaction, molecule) == 2
    definition = to_textproto(reaction)
    @test set_find_unique_embeddings_only!(reaction) === reaction
    @test substructure_search(reaction, molecule) == 1
    @test set_find_unique_embeddings_only!(reaction, false) === reaction
    @test substructure_search(reaction, molecule) == 2
    @test set_one_embedding_per_start_atom!(reaction) === reaction
    @test substructure_search(reaction, molecule) == 1
    @test to_textproto(reaction) == definition  # Matching overrides stay separate.
    @test build_from_textproto!(reaction, text)
    @test substructure_search(reaction, molecule) == 1
    @test set_one_embedding_per_start_atom!(reaction, false) === reaction
    @test substructure_search(reaction, molecule) == 2
    @test set_max_matches_to_find!(reaction, 1) === reaction
    @test substructure_search(reaction, molecule) == 1
    @test build_from_textproto!(reaction, text)
    @test substructure_search(reaction, molecule) == 1
    @test set_max_matches_to_find!(reaction, 2) === reaction
    @test substructure_search(reaction, molecule) == 2
    for invalid in (0, -1, 1.5, true, big(typemax(Int32)) + 1)
        @test_throws ArgumentError set_max_matches_to_find!(reaction, invalid)
    end
    @test substructure_search(reaction, molecule) == 2
    @test set_find_unique_embeddings_only!(reaction) === reaction
    smirks = "[C:1](-[C:2])-[C:3]>>[N:1](-[C:2])-[C:3]"
    @test build_from_smirks!(reaction, smirks)
    @test substructure_search(reaction, molecule) == 1
    @test set_find_unique_embeddings_only!(reaction, false) === reaction
    @test substructure_search(reaction, molecule) == 2
    mktempdir() do directory
        path = joinpath(directory, "source.textproto")
        write(path, text)
        set_one_embedding_per_start_atom!(reaction)
        @test read_proto!(reaction, path)
        @test substructure_search(reaction, molecule) == 1
    end
    # Product capping is independent of the scaffold search limit.
    halogen = Reaction(; smirks="[Cl:1]>>[F:1]")
    molecule = reaction_test_molecule("ClC(Cl)Cl")
    @test substructure_search(halogen, molecule) == 3
    set_max_matches_to_find!(halogen, 1)
    @test substructure_search(halogen, molecule) == 1
    @test length(apply_reaction(halogen, molecule; deduplicate=false)) == 1
    @test substructure_search(Reaction(; textproto=to_textproto(halogen)), molecule) == 3
end

@testset "One embedding per start also controls supplied reagent queries" begin
    text = """
        scaffold { smarts: "N" }
        sidechain {
            id: 1 smarts: "[CD2](-[CD1])-[CD1]"
            match_conditions { find_unique_embeddings: false ignore_symmetry_related_matches: false }
            join { a1: 0 a2: 0 }
        }
        """
    reaction = Reaction(; textproto=text)
    scaffold = reaction_test_molecule("CN")
    reagent = reaction_test_molecule("CCC")
    @test length(apply_reaction(reaction, scaffold; reagents=[reagent], deduplicate=false)) == 2
    set_one_embedding_per_start_atom!(reaction)
    @test length(apply_reaction(reaction, scaffold; reagents=[reagent], deduplicate=false)) == 1
    @test build_from_textproto!(reaction, text)
    @test length(apply_reaction(reaction, scaffold; reagents=[reagent], deduplicate=false)) == 1
    set_one_embedding_per_start_atom!(reaction, false)
    @test length(apply_reaction(reaction, scaffold; reagents=[reagent], deduplicate=false)) == 2
end

@testset "Kekule repair changes chemistry and persists as an exported flag" begin
    # Reuse the established Python/native benzimidazole regression.
    smirks = strip(read(joinpath(reaction_test_directory, "kekule_repair.smirks"), String))
    reaction = Reaction(; smirks)
    scaffold = reaction_test_molecule("CCC=O")
    reagent = reaction_test_molecule("Nc1cccc(CCCC=O)c1Nc1ccccc1")
    expected = SubstructureQuery("O=CCCCc1c2[n](c3ccccc3)c(CC)[n]c2ccc1")
    without = only(apply_reaction(reaction, scaffold; reagents=[reagent]))
    @test !matches(expected, without)
    @test set_find_kekule_forms_for_bad_valence!(reaction) === reaction
    repaired = only(apply_reaction(reaction, scaffold; reagents=[reagent]))
    @test matches(expected, repaired)
    exported = to_textproto(reaction)
    @test occursin("find_kekule_forms_for_bad_valence: true", exported)
    rebuilt = Reaction(; textproto=exported)
    @test matches(expected, only(apply_reaction(rebuilt, scaffold; reagents=[reagent])))
    @test build_from_smirks!(reaction, smirks)
    @test matches(expected, only(apply_reaction(reaction, scaffold; reagents=[reagent])))
    @test set_find_kekule_forms_for_bad_valence!(reaction, false) === reaction
    @test occursin("find_kekule_forms_for_bad_valence: false", to_textproto(reaction))
    @test build_from_textproto!(reaction, exported)
    @test !matches(expected, only(apply_reaction(reaction, scaffold; reagents=[reagent])))
end
