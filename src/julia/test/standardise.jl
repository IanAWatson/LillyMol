@testset "Reusable chemical standardisation and rule configuration" begin
    raw = "C[N+](=O)[O-]"
    molecule = Molecule()
    @test build_from_smiles!(molecule, raw)
    unchanged = smiles(molecule)
    standardisation = ChemicalStandardisation()
    @test active(standardisation) === false
    @test standardise!(standardisation, molecule) == 0
    @test smiles(molecule) == unchanged
    @test activate_all!(standardisation) === standardisation
    @test active(standardisation) === true
    @test standardise!(standardisation, molecule) > 0
    @test all(formal_charge(molecule, i) == 0 for i in 0:natoms(molecule)-1)
    @test standardise!(standardisation, molecule) == 0
    @test standardise!(standardisation, Molecule()) == 0

    @test configure!(standardisation, ["nitro", "-nitro"])
    @test build_from_smiles!(molecule, raw)
    @test standardise!(standardisation, molecule) == 0
    @test smiles(molecule) == unchanged
    @test configure!(standardisation, ["-nitro", "nitro"])
    @test standardise!(standardisation, molecule) > 0
    @test !configure!(standardisation, "not_a_standardisation_rule")
    @test build_from_smiles!(molecule, raw)
    @test standardise!(standardisation, molecule) > 0 # Previous valid rules survive.
    @test !configure!(standardisation, ["all", "beta-enehydrazine"])
    @test build_from_smiles!(molecule, raw)
    @test standardise!(standardisation, molecule) > 0
    @test configure!(standardisation, ["all", "-beta-hydrazone", "beta-enehydrazine"])
    @test configure!(standardisation, ["all", "beta-enehydrazine", "-beta-hydrazone"])
    @test configure!(standardisation, String[])
    @test !active(standardisation)
    @test_throws ArgumentError ChemicalStandardisation("not_a_standardisation_rule")
    for invalid in ("help", "", "all\0ignored", 1, ["all", 1])
        @test_throws ArgumentError ChemicalStandardisation(invalid)
        @test_throws ArgumentError configure!(standardisation, invalid)
    end
    # Enabling all must not poison an existing reverse-rule configuration.
    reverse = ChemicalStandardisation("beta-enehydrazine")
    @test_throws ArgumentError activate_all!(reverse)
    @test active(reverse)
    @test configure!(reverse, "nitro")

    named = ChemicalStandardisation(["nitro", "APP=JULIA_CHANGED"])
    @test build_from_smiles!(molecule, raw)
    @test standardise!(named, molecule) > 0
    @test occursin("JULIA_CHANGED", name(molecule))
    @test activate_all!(named) === named
    fresh = Molecule()
    @test build_from_smiles!(fresh, raw)
    @test standardise!(named, fresh) > 0
    @test occursin("JULIA_CHANGED", name(fresh)) # APP modifier survives activation.
    for text in (raw, "CC(=O)[O-]", "CCO")
        molecule = Molecule()
        @test build_from_smiles!(molecule, text)
        standardisation = ChemicalStandardisation("all")
        standardise!(standardisation, molecule)
        first_form = smiles(molecule)
        @test standardise!(standardisation, molecule) == 0
        @test smiles(molecule) == first_form
    end
end

@testset "External rules and paths containing spaces" begin
    mktempdir(prefix="julia standardisation ") do directory
        query = joinpath(directory, "anion.query.textproto")
        write(query, "query { smarts: \"[O-]\" }\n")
        rule = joinpath(directory, "neutral oxygen.textproto")
        write(rule, "query_file: \"anion.query.textproto\" smiles: \"O\" name: \"neutral_oxygen\"\n")
        standardisation = ChemicalStandardisation("EXT:$rule")
        molecule = Molecule()
        @test build_from_smiles!(molecule, "CC(=O)[O-]")
        @test standardise!(standardisation, molecule) > 0
        @test all(formal_charge(molecule, i) == 0 for i in 0:natoms(molecule)-1)
        @test standardise!(standardisation, molecule) == 0
        @test !configure!(standardisation, "EXT:$(joinpath(directory, "missing.textproto"))")
        @test build_from_smiles!(molecule, "CC(=O)[O-]")
        @test standardise!(standardisation, molecule) > 0
    end
end

@testset "Common molecule preparation" begin
    molecule = Molecule()
    @test build_from_smiles!(molecule, "[13CH3][C@H](F)Cl.[Na+]")
    @test natoms(molecule) == 5
    @test reduce_to_largest_fragment_carefully!(molecule) === molecule
    @test natoms(molecule) == 4
    @test occursin("@", smiles(molecule))
    @test remove_all_chiral_centres!(molecule) === molecule
    @test !occursin("@", smiles(molecule))
    @test remove_isotopes!(molecule) === molecule
    @test all(isotope(molecule, a) == 0 for a in 0:natoms(molecule)-1)
    @test remove_isotopes!(molecule; unset_implicit_h=false) === molecule
    known_h = Molecule()
    @test build_from_smiles!(known_h, "[13CH3]")
    @test implicit_hydrogens(known_h, 0) == 3
    remove_isotopes!(known_h; unset_implicit_h=false)
    @test implicit_hydrogens(known_h, 0) == 3
    @test build_from_smiles!(known_h, "[13CH3]")
    remove_isotopes!(known_h)
    @test implicit_hydrogens(known_h, 0) == 4
    @test reduce_to_largest_fragment_carefully!(molecule) === molecule
    @test natoms(molecule) == 4
    @test build_from_smiles!(molecule, "F/C=C/F")
    @test occursin("/", smiles(molecule)) || occursin("\\", smiles(molecule))
    @test revert_all_directional_bonds_to_non_directional!(molecule) === molecule
    @test !occursin("/", smiles(molecule)) && !occursin("\\", smiles(molecule))
    empty = Molecule()
    for prepare! in (reduce_to_largest_fragment_carefully!, remove_all_chiral_centres!,
                     remove_isotopes!, revert_all_directional_bonds_to_non_directional!)
        @test prepare!(empty) === empty
        @test natoms(empty) == 0
    end
end

@testset "Read, prepare, standardise, search and write" begin
    mktempdir() do directory
        input = joinpath(directory, "input.smi")
        output = joinpath(directory, "output.smi")
        write(input, "C[N+](=O)[O-].[Na+] nitro\n[13CH3][C@H](F)Cl.[Na+] chiral\n")
        standardisation = ChemicalStandardisation("all")
        query = SubstructureQuery("N(=O)=O"; unique_embeddings=true)
        MolReader(input) do reader
            MolWriter(output) do writer
                for molecule in reader
                    reduce_to_largest_fragment_carefully!(molecule)
                    remove_all_chiral_centres!(molecule)
                    remove_isotopes!(molecule)
                    standardise!(standardisation, molecule)
                    for embedding in embeddings(query, molecule)
                        set_isotopes!(molecule, embedding, 1)
                    end
                    write(writer, molecule)
                end
            end
        end
        molecules = slurp(output)
        @test name.(molecules) == ["nitro", "chiral"]
        @test natoms.(molecules) == [4, 4]
        @test sum(isotope(molecules[1], a) == 1 for a in 0:3) == 3
        @test all(isotope(molecules[2], a) == 0 for a in 0:3)
        @test all(!occursin("@", smiles(m)) for m in molecules)
    end
end
