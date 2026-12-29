@testset "Descriptor vectors, matrix layout and ownership" begin
    calculator = DescriptorCalculator()
    columns = descriptor_names(calculator)
    @test columns isa Vector{String}
    @test !isempty(columns)
    @test all(!isempty, columns)
    @test length(unique(columns)) == length(columns)
    atom_column = findfirst(==("natoms"), columns)
    @test !isnothing(atom_column)
    ring_column = findfirst(==("nrings"), columns)
    @test !isnothing(ring_column)
    originals = ["CCO", "CC(=O)O", "c1ccccc1"]
    molecules = [Molecule() for text in originals]
    for (molecule, text) in zip(molecules, originals)
        @test build_from_smiles!(molecule, text)
    end
    values = descriptors(calculator, molecules[1])
    @test values isa Vector{Float32}
    @test length(values) == length(columns)
    @test values[atom_column] == 3
    @test values[ring_column] == 0
    matrix = descriptors(calculator, molecules)
    @test matrix isa Matrix{Float32}
    @test size(matrix) == (3, length(columns))
    @test matrix[:, atom_column] == Float32[3, 4, 6]
    @test matrix[:, ring_column] == Float32[0, 0, 1]
    for i in eachindex(molecules)
        @test isequal(matrix[i, :], descriptors(calculator, molecules[i]))
    end
    @test isequal(matrix[2:3, :], descriptors(calculator, @view molecules[2:3]))
    @test size(descriptors(calculator, Molecule[])) == (0, length(columns))
    @test size(descriptors!(calculator, Molecule[])) == (0, length(columns))
    saved = copy(values)
    descriptors(calculator, molecules[3])
    @test isequal(values, saved)
    columns[1] = "changed by caller"
    @test descriptor_names(calculator)[1] != columns[1]
    GC.gc()
    @test isequal(values, saved)
end

@testset "Descriptor selection and missing numeric values" begin
    core = DescriptorCalculator(; groups="none")
    minimal = DescriptorCalculator(; groups=String[])
    @test descriptor_names(core) == descriptor_names(minimal)
    charges = DescriptorCalculator(; groups="gasteiger")
    names = descriptor_names(charges)
    extrema = ["maxpartialcharge", "minpartialcharge", "minabspartialcharge", "maxabspartialcharge"]
    @test length(names) == length(descriptor_names(core)) + 4
    @test all(feature in names for feature in extrema)
    @test all(!(feature in descriptor_names(core)) for feature in extrema)
    ncon_calculator = DescriptorCalculator(; groups=["ncon", "gasteiger"])
    @test "ncon1" in descriptor_names(ncon_calculator)
    @test "maxpartialcharge" in descriptor_names(ncon_calculator)
    excluded = DescriptorCalculator(; groups=["all", "-gasteiger"])
    @test !("maxpartialcharge" in descriptor_names(excluded))
    @test_throws ErrorException DescriptorCalculator(; groups="not_a_group")
    for invalid in ("help", "-help", "", "all\0ignored", 1, ["none", 1])
        @test_throws ArgumentError DescriptorCalculator(; groups=invalid)
    end
    unsupported = Molecule()
    @test build_from_smiles!(unsupported, "CC[Se]CC")
    unavailable = descriptors(charges, unsupported)
    @test all(isnan(unavailable[findfirst(==(feature), names)]) for feature in extrema)
    ethanol = Molecule()
    @test build_from_smiles!(ethanol, "CCO")
    valid = descriptors(charges, ethanol)
    @test all(isfinite(valid[findfirst(==(feature), names)]) for feature in extrema)
end

@testset "Preserving and in-place descriptor calculations" begin
    calculator = DescriptorCalculator()
    molecule = Molecule()
    @test build_from_smiles!(molecule, "C[C@H](O)C(=O)O")
    original = smiles(molecule)
    @test occursin("@", original)
    preserved = descriptors(calculator, molecule)
    @test smiles(molecule) == original
    matrix = descriptors(calculator, [molecule, molecule])
    @test smiles(molecule) == original
    @test isequal(matrix[1, :], matrix[2, :])
    in_place = descriptors!(calculator, molecule)
    @test isequal(preserved, in_place)
    @test !occursin("@", smiles(molecule))
    charged = Molecule()
    @test build_from_smiles!(charged, "CCN")
    before = [formal_charge(charged, a) for a in 0:2]
    descriptors(calculator, charged)
    @test [formal_charge(charged, a) for a in 0:2] == before
end

@testset "Descriptor failures and calculator reuse" begin
    calculator = DescriptorCalculator(; groups="none")
    @test_throws ErrorException descriptors(calculator, Molecule())
    withenv("LILLYMOL_HOME" => nothing) do
        @test_throws ErrorException DescriptorCalculator()
    end
    valid = Molecule()
    @test build_from_smiles!(valid, "CCO")
    failure = try
        descriptors(calculator, [valid, Molecule()])
        nothing
    catch error
        error
    end
    @test failure isa ErrorException
    @test occursin("row 2", sprint(showerror, failure))
    @test_throws ErrorException descriptors!(calculator, [valid, Molecule()])
    names = descriptor_names(calculator)
    @test descriptors(calculator, valid)[findfirst(==("natoms"), names)] == 3
    retained = let
        temporary = DescriptorCalculator(; groups="none")
        descriptors(temporary, valid)
    end
    GC.gc()
    @test retained isa Vector{Float32}
    @test !isempty(retained)
end

@testset "Read, standardise and calculate a descriptor matrix" begin
    mktempdir() do directory
        input = joinpath(directory, "molecules.smi")
        write(input, "CCO ethanol\nC[N+](=O)[O-] nitromethane\n")
        molecules = slurp(input)
        preparation = ChemicalStandardisation("all")
        for molecule in molecules
            standardise!(preparation, molecule)
        end
        calculator = DescriptorCalculator(; groups=["none", "gasteiger"])
        values = descriptors(calculator, molecules)
        names = descriptor_names(calculator)
        @test size(values) == (2, length(names))
        @test name.(molecules) == ["ethanol", "nitromethane"]
        @test values[:, findfirst(==("natoms"), names)] == Float32[3, 4]
    end
end
