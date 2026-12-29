@testset "Paired bulk reagent rows and cleanup" begin
    reaction = Reaction(joinpath(reaction_test_directory, "amide_coupling.textproto"))
    acids = reaction_test_molecule.(["CC(=O)O", "CCC(=O)O", "CCl"])
    amines = reaction_test_molecule.(["NCC", "NC(C)CN", "NCC"])
    rows = [(amine,) for amine in amines]
    original = smiles.(vcat(acids, amines))
    groups = apply_reaction(reaction, acids; reagent_sets=rows)
    @test length.(groups) == [1, 2, 0]
    for i in eachindex(acids)
        expected = apply_reaction(reaction, acids[i]; reagents=[amines[i]])
        @test smiles.(groups[i]) == smiles.(expected)
    end
    @test smiles.(vcat(acids, amines)) == original
    @test length.(apply_reaction(reaction, view(acids, :); reagent_sets=[[amine] for amine in amines])) == [1, 2, 0]
    @test isempty(apply_reaction(reaction, Molecule[]; reagent_sets=Tuple[]))
    for invalid_rows in ([(amines[1],)], [()], [amines[1]], [(nothing,), (amines[2],), (amines[3],)])
        @test_throws ArgumentError apply_reaction(reaction, acids; reagent_sets=invalid_rows)
    end
    @test_throws ArgumentError apply_reaction(reaction, acids; reagent_sets=rows, reagents=[amines[1]])
    error = try
        apply_reaction(reaction, acids; reagent_sets=[(amines[1],), (Molecule(),), (amines[3],)])
        nothing
    catch err
        err
    end
    @test error isa ArgumentError
    @test occursin("row 2", sprint(showerror, error))
    @test length(apply_reaction(reaction, acids[1]; reagents=[amines[1]])) == 1
    @test_throws ErrorException apply_reaction(reaction, [acids[1], Molecule()]; reagent_sets=[rows[1], rows[1]])
    mixed = Reaction(joinpath(reaction_test_directory, "mixed_reagents.textproto"))
    scaffold = reaction_test_molecule("CN")
    ethane, nonmatch, propane = reaction_test_molecule.(["CC", "N", "CCC"])
    products = apply_reaction(mixed, [scaffold, scaffold, scaffold]; reagent_sets=[(ethane,), (nonmatch,), (propane,)])
    @test length.(products) == [1, 0, 1]
    @test natoms(only(products[1])) == 5
    @test natoms(only(products[3])) == 6
    @test number_sidechains_requiring_reagents(mixed) == 1
    GC.gc()
    @test natoms(only(groups[1])) == 6
    no_roles = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    @test length.(apply_reaction(no_roles, [acids[3], acids[3]]; reagent_sets=[(), ()])) == [1, 1]
end

@testset "Exact product limits count retained products per parent" begin
    reaction = Reaction(joinpath(reaction_test_directory, "amide_coupling.textproto"))
    acid = reaction_test_molecule("OC(=O)CC(=O)O")
    amine = reaction_test_molecule("NC(C)CN")
    for deduplicate in (true, false)
        all = apply_reaction(reaction, acid; reagents=[amine], deduplicate)
        for limit in 0:length(all)+1
            products = apply_reaction(reaction, acid; reagents=[amine], deduplicate, max_products=limit)
            @test length(products) == min(limit, length(all))
            @test smiles.(products) == smiles.(all[1:min(limit, length(all))])
        end
    end
    @test length.(apply_reaction(reaction, [acid, acid]; reagents=[amine], max_products=1)) == [1, 1]
    @test length.(apply_reaction(reaction, [acid, acid]; reagent_sets=[(amine,), (amine,)], max_products=1)) == [1, 1]
    site = first(embeddings(reaction, acid))
    @test length(apply_reaction(reaction, acid, site; reagents=[amine], max_products=1)) == 1
    @test isempty(apply_reaction(reaction, acid, site; reagents=[amine], max_products=0))
    @test length.(apply_reaction(reaction, [acid, acid]; reagent_sets=[(amine,), (amine,)], max_products=0)) == [0, 0]
    for limit in (-1, true, 1.5, big(typemax(Int32)) + 1, "1")
        @test_throws ArgumentError apply_reaction(reaction, acid; reagents=[amine], max_products=limit)
    end
    @test_throws ErrorException apply_reaction(reaction, Molecule(); reagents=[amine], max_products=0)
    duplicate = Reaction(joinpath(reaction_test_directory, "carbon_to_nitrogen.textproto"))
    ethane = reaction_test_molecule("CC")
    @test length(apply_reaction(duplicate, ethane; max_products=2)) == 1
    @test length(apply_reaction(duplicate, ethane; max_products=2, deduplicate=false)) == 2
end

@testset "SMIRKS constructors, transactional rebuild and native export" begin
    reaction = Reaction(; smirks="[Cl:1]>>[F:1]")
    molecule = reaction_test_molecule("ClCCC(Cl)C")
    @test length(apply_reaction(reaction, molecule)) == 2
    @test length(apply_reaction(reaction, molecule; max_products=1)) == 1
    definition = to_textproto(reaction)
    rebuilt = Reaction(; textproto=definition)
    @test smiles.(apply_reaction(rebuilt, molecule)) == smiles.(apply_reaction(reaction, molecule))
    for invalid in ("", "Cl", ">>", ">>F", "Cl>>", " >>F", "Cl>> ", "Cl>>F\0", "F:/no/such/file")
        @test !build_from_smirks!(reaction, invalid)
        @test to_textproto(reaction) == definition
        @test_throws ArgumentError Reaction(; smirks=invalid)
    end
    @test !build_from_smirks!(reaction, "[invalid:1]>>[F:1]")
    @test length(apply_reaction(reaction, molecule)) == 2
    @test build_from_smirks!(reaction, "[Br:1]>>[Cl:1]")
    @test isempty(apply_reaction(reaction, molecule))
    @test build_from_textproto!(reaction, definition)
    @test length(apply_reaction(reaction, molecule)) == 2
    @test_throws ArgumentError Reaction()
    @test_throws ArgumentError Reaction(; textproto=definition, smirks="Cl>>F")
    @test_throws ArgumentError Reaction(; smirks=1)
    @test_throws ArgumentError Reaction(; smirks="Cl>>F", directory="/tmp")
    unique = Reaction(joinpath(reaction_test_directory, "carbon_to_nitrogen.textproto"); unique_embeddings=true)
    @test build_from_smirks!(unique, "[C:1]-[C:2]>>[N:1]-[C:2]")
    @test length(apply_reaction(unique, reaction_test_molecule("CC"); deduplicate=false)) == 1
    coupling = Reaction(; smirks="[U]-[*:1].[U]-[*:2]>>[*:1]-[*:2]")
    scaffold = reaction_test_molecule("[U]CCN")
    reagent = reaction_test_molecule("[U]c1ccccc1")
    @test number_sidechains_requiring_reagents(coupling) == 1
    products = apply_reaction(coupling, scaffold; reagents=[reagent])
    @test length(products) == 1
    @test natoms(only(products)) == 9
    @test matches(SubstructureQuery("NCCc1ccccc1"), only(products))
    rebuilt = Reaction(; textproto=to_textproto(coupling))
    @test smiles.(apply_reaction(rebuilt, scaffold; reagents=[reagent])) == smiles.(products)
    # A newly introduced RHS fragment is a fixed reagent, not a caller role.
    fixed = Reaction(; smirks="[c:9][CH2:1][OH:2]>>[c:9][CH2:1][Cl]")
    benzyl = reaction_test_molecule("c1ccccc1CO")
    @test number_sidechains_requiring_reagents(fixed) == 0
    products = apply_reaction(fixed, benzyl)
    @test length(products) == 1
    @test natoms(only(products)) == 8
    rebuilt = Reaction(; textproto=to_textproto(fixed))
    @test smiles.(apply_reaction(rebuilt, benzyl)) == smiles.(products)
end

@testset "In-place application count, ambiguity and native failure semantics" begin
    reaction = Reaction(joinpath(reaction_test_directory, "chlorine_to_fluorine.textproto"))
    molecule = reaction_test_molecule("ClCCC(Cl)C")
    @test apply_reaction!(reaction, molecule) == 2
    @test count(i -> atomic_number(molecule, i) == 9, 0:natoms(molecule)-1) == 2
    @test apply_reaction!(reaction, molecule) == 0
    @test_throws ArgumentError apply_reaction!(reaction, Molecule())
    amide = Reaction(joinpath(reaction_test_directory, "amide_coupling.textproto"))
    acid = reaction_test_molecule("CC(=O)O")
    amine = reaction_test_molecule("NCC")
    @test apply_reaction!(amide, acid; reagents=[amine]) == 1
    @test natoms(acid) == 6
    @test matches(SubstructureQuery("CC(=O)NCC"), acid)
    fresh = reaction_test_molecule("CC(=O)O")
    diamine = reaction_test_molecule("NCCN")
    original = smiles(fresh)
    @test_throws ArgumentError apply_reaction!(amide, fresh; reagents=[diamine])
    @test smiles(fresh) == original
    nonmatch = reaction_test_molecule("CCO")
    @test apply_reaction!(amide, fresh; reagents=[nonmatch]) == 0
    @test smiles(fresh) == original
    @test apply_reaction!(amide, fresh; reagents=[amine]) == 1
    multiple_fixed = Reaction(joinpath(reaction_test_directory, "fixed_reagents.textproto"))
    alcohol = reaction_test_molecule("CCO")
    original = smiles(alcohol)
    @test_throws ArgumentError apply_reaction!(multiple_fixed, alcohol)
    @test smiles(alcohol) == original
    remove_dummy = Reaction(; smirks="[U]-[*:1]>>[*:1]")
    scaffold = reaction_test_molecule("[U]CCN")
    @test apply_reaction!(remove_dummy, scaffold) == 1
    @test natoms(scaffold) == 3
    failure = Reaction(; textproto="""
        scaffold { smarts: "Cl" change_element { atom: 0 element: "F" } }
        cip_stereo { atom { component: 0 atom: 0 } rs: CIP_R }
        """)
    scaffold = reaction_test_molecule("CCl")
    @test apply_reaction!(failure, scaffold) == 0
    @test atomic_number(scaffold, 1) == 9  # No rollback after a native failure.
end
