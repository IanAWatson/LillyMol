function typing_test_molecule(text)
    molecule = Molecule()
    @test build_from_smiles!(molecule, text)
    return molecule
end

@testset "Reusable atom typing and exact UInt32 output" begin
    typer = AtomTyping()
    @test atom_typing_specification(typer) == "UST:AY"
    molecule = typing_test_molecule("CCO")
    types = assign_atom_types(typer, molecule)
    @test types isa Vector{UInt32}
    @test length(types) == 3
    @test types[1] == types[2]
    @test types[2] != types[3]
    @test assign_atom_types!(typer, molecule) == types
    atomic_number_typer = AtomTyping("z")
    @test assign_atom_types(atomic_number_typer, molecule) == UInt32[6, 6, 8]
    @test atom_typing_specification(atomic_number_typer) == "z"
    for spec in ("UST:Z", "UST:AY", "UST:ACHY", "UST:ay", "R:z", "z1", "complex", "bs", "sf", "sfx", "nox", "none")
        typer = AtomTyping(spec)
        @test atom_typing_specification(typer) == spec
        for text in ("C", "CCO", "[NH4+]", "CC(=O)[O-]", "[13CH3]O", "c1ccncc1",
                     "c1ccc2ccccc2c1", "C1CCC2(CC1)CCCC2", "C12C3C4C1C5C2C3C45", "CCO.[Na+]")
            molecule = typing_test_molecule(text)
            original = smiles(molecule)
            values = assign_atom_types(typer, molecule)
            @test values isa Vector{UInt32}
            @test length(values) == natoms(molecule)
            @test assign_atom_types!(typer, molecule) == values
            @test smiles(molecule) == original
        end
    end
end

@testset "Transactional atom typing configuration and guarded help" begin
    typer = AtomTyping("z")
    molecule = typing_test_molecule("CCO")
    original = assign_atom_types(typer, molecule)
    for invalid in ("", " ", "BAD", "R:", "UST:", "UST:!", "z\0x", "help", "R:help", "help1", "R:help9")
        @test !configure!(typer, invalid)
        @test atom_typing_specification(typer) == "z"
        @test assign_atom_types(typer, molecule) == original
        @test_throws ArgumentError AtomTyping(invalid)
    end
    @test configure!(typer, "UST:AY")
    @test assign_atom_types(typer, molecule) == assign_atom_types(AtomTyping(), molecule)
    @test configure!(typer, "z1")
    @test configure!(typer, "z")
    @test assign_atom_types(typer, molecule) == original  # Shell state does not accumulate.
    @test configure!(typer, "UST:ACHY")
    @test configure!(typer, "UST:Z")
    @test assign_atom_types(typer, molecule) == assign_atom_types(AtomTyping("UST:Z"), molecule)
end

@testset "Native bulk atom typing, arrays and failure rows" begin
    molecules = typing_test_molecule.(["C", "CCO", "c1ccccc1", "C1CCC2(CC1)CCCC2"])
    typer = AtomTyping("UST:AY")
    values = assign_atom_types(typer, molecules)
    @test values isa Vector{Vector{UInt32}}
    @test values == [assign_atom_types(typer, molecule) for molecule in molecules]
    @test assign_atom_types!(typer, molecules) == values
    @test assign_atom_types(typer, view(molecules, :)) == values
    @test assign_atom_types(typer, Molecule[]) isa Vector{Vector{UInt32}}
    @test isempty(assign_atom_types(typer, Molecule[]))
    @test assign_atom_types(typer, Molecule()) == UInt32[]
    @test assign_atom_types(typer, [Molecule()]) == [UInt32[]]
    repeated = assign_atom_types(typer, [molecules[2], molecules[2]])
    repeated[1][1] = typemax(UInt32)
    @test repeated[2] == values[2]
    @test assign_atom_types(typer, molecules[2]) == values[2]
    # An unsupported Sybyl element supplies a native failure after a good row.
    sybyl = AtomTyping("sb")
    uranium = typing_test_molecule("[U]")
    @test_throws ErrorException assign_atom_types(sybyl, uranium)
    err = try
        assign_atom_types(sybyl, [molecules[2], uranium])
        nothing
    catch error
        error
    end
    @test err isa ErrorException
    @test occursin("row 2", sprint(showerror, err))
    @test length(assign_atom_types(sybyl, molecules[2])) == 3
    owned = let
        temporary = AtomTyping("z")
        assign_atom_types(temporary, typing_test_molecule("CCO"))
    end
    GC.gc()
    @test owned == UInt32[6, 6, 8]
    @test build_from_smiles!(molecules[2], "N")
    @test values[2] == assign_atom_types(AtomTyping(), typing_test_molecule("CCO"))
end

@testset "External atom typing retains UInt32 values and query priority" begin
    mktempdir(prefix="julia atom typing ") do directory
        path = joinpath(directory, "external types.textproto")
        write(path, """
            query_and_value { query: "SMARTS:N" value: 4294967295 }
            query_and_value { query: "SMARTS:O" value: 2147483648 }
            query_and_value { query: "SMARTS:C" value: 17 }
            query_and_value { query: "SMARTS:N" value: 1 }
            """)
        typer = AtomTyping("EXT:" * path)
        molecule = typing_test_molecule("NCOCl")
        @test assign_atom_types(typer, molecule) == UInt32[typemax(UInt32), 17, 2147483648, 0]
        @test atom_typing_specification(typer) == "EXT:" * path
        @test !configure!(typer, "EXT:" * joinpath(directory, "missing.textproto"))
        @test assign_atom_types(typer, molecule)[1] == typemax(UInt32)
        empty = joinpath(directory, "empty.textproto")
        write(empty, "")
        @test !configure!(typer, "EXT:" * empty)
        @test assign_atom_types(typer, molecule)[3] == UInt32(2147483648)
    end
end

@testset "Pharmacophore preservation and explicit native mutation" begin
    mktempdir() do directory
        write(joinpath(directory, "amine.textproto"), "query { smarts: \"[/IWNv{1}ND1H2+0]\" }\n")
        write(joinpath(directory, "queries"), "amine.textproto\n")
        path = joinpath(directory, "pharmacophore.textproto")
        write(path, "charge_assigner: \"F:$(joinpath(directory, "queries"))\"\nother: \"UST:Z\"\n")
        typer = AtomTyping("PP=" * path)
        molecule = typing_test_molecule("NCC amine")
        original = smiles(molecule)
        values = assign_atom_types(typer, molecule)
        @test values isa Vector{UInt32}
        @test formal_charge(molecule, 0) == 0
        @test smiles(molecule) == original
        @test assign_atom_types(typer, [molecule, molecule]) == [values, values]
        @test formal_charge(molecule, 0) == 0
        @test assign_atom_types!(typer, molecule) == values
        @test formal_charge(molecule, 0) == 1
        @test name(molecule) == "amine"
        fresh = typing_test_molecule("NCC")
        @test assign_atom_types!(typer, [fresh, fresh]) == [values, values]
        @test formal_charge(fresh, 0) == 1
        @test assign_atom_types(typer, Molecule()) == UInt32[]
    end
end
