function fingerprint_test_molecule(text)
    molecule = Molecule()
    @test build_from_smiles!(molecule, text)
    return molecule
end

@testset "Packed fingerprints and native similarity searches" begin
    molecules = fingerprint_test_molecule.(["CCO", "CCO", "CCC", "c1ccccc1", "CC(=O)O"])
    for kind in (:standard, :ec, :formula)
        generator = FingerprintGenerator(; kind)
        singles = fingerprint.(Ref(generator), molecules)
        collection = fingerprints(generator, molecules)
        @test length(collection) == 5
        empty_collection = fingerprints(generator, Molecule[])
        @test isempty(empty_collection)
        @test isempty(fingerprint_distances(singles[1], empty_collection))
        @test isempty(nearest_neighbours(singles[1], empty_collection))
        for i in 1:5, j in 1:5
            value = fingerprint_distance(singles[i], singles[j])
            @test value isa Float32
            @test 0 <= value <= 1
            @test value ≈ fingerprint_distance(collection, i, j)
            @test value ≈ fingerprint_distance(singles[j], singles[i])
            @test tanimoto(collection, i, j) ≈ 1f0 - value
        end
        @test fingerprint_distances(singles[1], collection) ≈ fingerprint_distances(collection, 1)
        @test fingerprint_distance(singles[1], singles[1]) == 0
        @test tanimoto(singles[1], singles[1]) == 1
        neighbours = nearest_neighbours(singles[1], collection; k=100)
        @test length(neighbours) == 5
        @test [n.index for n in neighbours[1:2]] == [1, 2]
        @test issorted([(n.distance, n.index) for n in neighbours])
        @test neighbours[1].distance == 0
        @test all(n.index != 1 for n in nearest_neighbours(collection, 1; k=100))
        @test first(nearest_neighbours(collection, 1)).index == 2
        @test isempty(nearest_neighbours(collection, 1; k=0))
        @test_throws BoundsError fingerprint_distance(collection, 0, 1)
        @test_throws BoundsError nearest_neighbours(collection, 6)
        for k in (-1, true, 1.5, typemax(Int64))
            @test_throws ArgumentError nearest_neighbours(collection, 1; k)
        end
        equivalent = FingerprintGenerator(; kind)
        @test fingerprint_distance(singles[1], fingerprint(equivalent, molecules[1])) == 0
        incompatible = FingerprintGenerator(; kind, preprocess=false)
        other = fingerprint(incompatible, molecules[1])
        @test_throws ArgumentError fingerprint_distance(singles[1], other)
        @test_throws ArgumentError fingerprint_distances(other, collection)
        @test_throws ArgumentError nearest_neighbours(other, collection)
        @test_throws ErrorException fingerprint(generator, Molecule())
        @test_throws ErrorException fingerprints(generator, [molecules[1], Molecule()])
        @test length(fingerprints(generator, molecules)) == 5
    end
end

@testset "Fingerprint configuration, preparation and lifetimes" begin
    ethanol = fingerprint_test_molecule("CCO")
    ether = fingerprint_test_molecule("COC")
    for generator in (FingerprintGenerator(kind=:ec, radius=0),
                      FingerprintGenerator(kind=:ec, fixed_width=64),
                      FingerprintGenerator(kind=:formula, fixed_width=64))
        collection = fingerprints(generator, [ethanol, ether])
        @test fingerprint_distance(collection, 1, 2) ≈
              fingerprint_distance(fingerprint(generator, ethanol), fingerprint(generator, ether))
    end
    formula = FingerprintGenerator(kind=:formula, include_hydrogens=false)
    @test fingerprint_distance(fingerprint(formula, ethanol), fingerprint(formula, ether)) == 0
    salt = fingerprint_test_molecule("CCO.[Na+]")
    original = smiles(salt)
    standard = FingerprintGenerator()
    @test fingerprint_distance(fingerprint(standard, salt), fingerprint(standard, ethanol)) == 0
    @test smiles(salt) == original
    for kwargs in ((kind=:unknown,), (radius=-1,), (fixed_width=64,),
                   (kind=:ec, include_hydrogens=false), (kind=:formula, radius=1))
        @test_throws ArgumentError FingerprintGenerator(; kwargs...)
    end
    owned, collection = let
        generator = FingerprintGenerator(kind=:ec)
        mols = fingerprint_test_molecule.(["CCO", "CCC"])
        fingerprint(generator, mols[1]), fingerprints(generator, mols)
    end
    GC.gc()
    @test fingerprint_distances(owned, collection)[1] == 0
    @test first(nearest_neighbours(owned, collection)).index == 1
end
