@testset "Caller-supplied reagents and shared bulk application" begin
    reaction = Reaction(joinpath(reaction_test_directory, "amide_coupling.textproto"))
    @test number_sidechains(reaction) == 1
    @test number_sidechains_requiring_reagents(reaction) == 1
    acid = reaction_test_molecule("CC(=O)O acid")
    amine = reaction_test_molecule("NCC external_amine_identifier")
    other_acid = reaction_test_molecule("CCC(=O)O")
    nonmatch = reaction_test_molecule("CCl")
    definition = to_textproto(reaction)
    original = (smiles(acid), smiles(amine), name(amine))
    @test matches(reaction, acid)  # Searching needs no sidechain molecules.
    @test !matches(reaction, nonmatch)
    products = apply_reaction(reaction, acid; reagents=[amine])
    @test length(products) == 1
    @test natoms(only(products)) == 6
    @test matches(SubstructureQuery("CC(=O)NCC"), only(products))
    @test (smiles(acid), smiles(amine), name(amine)) == original
    @test to_textproto(reaction) == definition
    @test number_sidechains_requiring_reagents(reaction) == 1
    @test length.(apply_reaction(reaction, [acid, other_acid, nonmatch]; reagents=[amine])) == [1, 1, 0]
    @test length(apply_reaction(reaction, acid; reagents=view([amine], :))) == 1
    @test isempty(apply_reaction(reaction, Molecule[]; reagents=[amine]))
    @test isempty(apply_reaction(reaction, nonmatch; reagents=[amine]))
    GC.gc()
    @test natoms(only(products)) == 6
    for bad in (nothing, Molecule[], [amine, amine], amine, [nothing], [Molecule()])
        @test_throws ArgumentError apply_reaction(reaction, acid; reagents=bad)
    end
    @test length(apply_reaction(reaction, acid; reagents=[amine])) == 1
    rebuilt = Reaction(; textproto=to_textproto(reaction))
    @test length(apply_reaction(rebuilt, acid; reagents=[amine])) == 1
end

@testset "External reagent embeddings, selected sites and no-match recovery" begin
    reaction = Reaction(joinpath(reaction_test_directory, "amide_coupling.textproto"))
    acid = reaction_test_molecule("CC(=O)O")
    symmetric = reaction_test_molecule("NCCN")
    @test length(apply_reaction(reaction, acid; reagents=[symmetric], deduplicate=false)) == 2
    @test length(apply_reaction(reaction, acid; reagents=[symmetric])) == 1
    asymmetric = reaction_test_molecule("NC(C)CN")
    @test length(apply_reaction(reaction, acid; reagents=[asymmetric])) == 2
    diacid = reaction_test_molecule("OC(=O)CC(=O)O")
    sites = embeddings(reaction, diacid)
    @test length(sites) == 2
    @test length(apply_reaction(reaction, diacid; reagents=[asymmetric], deduplicate=false)) == 4
    for site in sites
        @test length(apply_reaction(reaction, diacid, site; reagents=[asymmetric])) == 2
    end
    bad = reaction_test_molecule("CCO")
    @test isempty(apply_reaction(reaction, acid; reagents=[bad]))
    @test isempty(apply_reaction(reaction, diacid, sites[1]; reagents=[bad]))
    @test length.(apply_reaction(reaction, [acid, diacid]; reagents=[bad])) == [0, 0]
    @test_throws ErrorException apply_reaction(reaction, [acid, Molecule()]; reagents=[bad])
    @test_throws ErrorException apply_reaction(reaction, [acid, Molecule()]; reagents=[asymmetric])
    @test length(apply_reaction(reaction, acid; reagents=[asymmetric])) == 2
    chiral = reaction_test_molecule("N[C@H](C)CC")
    original = smiles(chiral)
    @test occursin("@", smiles(only(apply_reaction(reaction, acid; reagents=[chiral]))))
    @test smiles(chiral) == original
end

@testset "Fixed roles survive external reagent cleanup" begin
    reaction = Reaction(joinpath(reaction_test_directory, "mixed_reagents.textproto"))
    @test number_sidechains(reaction) == 2
    @test number_sidechains_requiring_reagents(reaction) == 1
    scaffold = reaction_test_molecule("CN")
    ethane = reaction_test_molecule("CC")
    fixed = reaction_test_molecule("C")
    nonmatch = reaction_test_molecule("N")
    definition = to_textproto(reaction)
    @test length(apply_reaction(reaction, scaffold; reagents=[ethane], deduplicate=false)) == 2
    @test natoms(only(apply_reaction(reaction, scaffold; reagents=[ethane]))) == 5
    @test isempty(apply_reaction(reaction, scaffold; reagents=[nonmatch]))
    @test_throws ArgumentError apply_reaction(reaction, scaffold; reagents=[fixed, ethane])
    @test number_sidechains_requiring_reagents(reaction) == 1
    @test natoms(only(apply_reaction(reaction, scaffold; reagents=[ethane]))) == 5
    @test to_textproto(reaction) == definition
    @test_throws ErrorException apply_reaction(reaction, [scaffold, Molecule()]; reagents=[ethane])
    @test natoms(only(apply_reaction(reaction, scaffold; reagents=[ethane]))) == 5
    fixed_only = Reaction(joinpath(reaction_test_directory, "fixed_reagents.textproto"))
    @test number_sidechains(fixed_only) == 1
    @test number_sidechains_requiring_reagents(fixed_only) == 0
    @test_throws ArgumentError apply_reaction(fixed_only, scaffold; reagents=[ethane])
end

@testset "Multiple external roles clean up after a partial match" begin
    reaction = Reaction(; textproto="""
        scaffold { smarts: "[ND1H2+0]" }
        sidechain { id: 1 smarts: "[OD1H1+0]" join { a1: 0 a2: 0 } }
        sidechain { id: 2 smarts: "[ND1H2+0]" join { a1: 0 a2: 0 } }
        """)
    @test number_sidechains_requiring_reagents(reaction) == 2
    scaffold = reaction_test_molecule("CN")
    alcohol = reaction_test_molecule("CO")
    amine = reaction_test_molecule("CN")
    bad = reaction_test_molecule("CC")
    @test length(apply_reaction(reaction, scaffold; reagents=[alcohol, amine])) == 1
    @test isempty(apply_reaction(reaction, scaffold; reagents=[alcohol, bad]))
    @test isempty(apply_reaction(reaction, scaffold; reagents=[amine, alcohol]))
    @test length(apply_reaction(reaction, scaffold; reagents=[alcohol, amine])) == 1
    owned = only(apply_reaction(reaction, scaffold; reagents=[alcohol, amine]))
    @test natoms(owned) == 6
    GC.gc()
    @test natoms(owned) == 6
end

@testset "Reagent Kekule failure is atomic and reusable" begin
    reaction = Reaction(; textproto="""
        scaffold { smarts: "O" }
        sidechain {
            id: 1 smarts: "[#6]~[#6]"
            toggle_kekule_form { bond { a1: 0 a2: 1 btype: SS_DOUBLE_BOND } }
            join { a1: 0 a2: 0 }
        }
        """)
    scaffold = reaction_test_molecule("O")
    invalid = reaction_test_molecule("c1ccccc1.CC")
    valid = reaction_test_molecule("c1ccccc1")
    @test isempty(apply_reaction(reaction, scaffold; reagents=[invalid]))
    @test !isempty(apply_reaction(reaction, scaffold; reagents=[valid]))
    @test number_sidechains_requiring_reagents(reaction) == 1
end

@testset "External reagent match restrictions remain effective" begin
    source = read(joinpath(reaction_test_directory, "amide_coupling.textproto"), String)
    acid = reaction_test_molecule("CC(=O)O")
    diamine = reaction_test_molecule("NC(C)CN")
    for condition in ("process_hit_number: 1", "max_matches_to_find: 1")
        text = replace(source, "join {" => "match_conditions { $condition } join {")
        reaction = Reaction(; textproto=text)
        @test length(apply_reaction(reaction, acid; reagents=[diamine], deduplicate=false)) == 1
        @test occursin(condition, to_textproto(reaction))
    end
end
