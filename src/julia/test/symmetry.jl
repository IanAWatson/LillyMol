@testset "Owned symmetry classes, canonical ranks and equivalent atoms" begin
    for text in ("C","CC","CCO","CC(C)C","c1ccccc1","c1ccncc1","CC.CC","CC.O.[Na+]",
                 "C1CCC2(CC1)CCCC2","C1CC2CCC1C2","C12C3C4C1C5C2C3C45",
                 "F[C@H](Cl)Br","[13CH3]C","[NH4+].[Cl-]")
        m = MolFromSmiles(text)
        classes = symmetry_classes(m)
        ranks = canonical_ranks(m)
        @test classes isa Vector{Int}
        @test ranks isa Vector{Int}
        @test length(classes) == length(ranks) == natoms(m)
        @test all(>(0),classes)
        @test sort(ranks) == collect(1:natoms(m))
        @test number_symmetry_classes(m) == length(unique(classes))
        fresh = MolFromSmiles(text)
        @test canonical_ranks(fresh) == ranks
        @test symmetry_classes(fresh) == classes
        fresh_scalar = MolFromSmiles(text)
        @test canonical_rank(fresh_scalar,0) == ranks[1]
        @test symmetry_class.(collect(m)) == classes
        @test canonical_rank.(collect(m)) == ranks
        for atom in 0:natoms(m)-1
            @test symmetry_class(m,atom) == classes[atom+1]
            @test canonical_rank(m,atom) == ranks[atom+1]
            expected = [i for i in 0:natoms(m)-1 if i != atom && classes[i+1] == classes[atom+1]]
            @test symmetry_equivalents(m,atom) == expected
            @test symmetry_equivalents(AtomView(m,atom)) == expected
            @test symmetry_equivalents(m,atom) isa Vector{Int}
        end
        classes[1] = 0
        ranks[1] = -1
        @test symmetry_class(m,0) > 0
        @test canonical_rank(m,0) > 0
        @test symmetry_classes(m)[1] > 0
        @test canonical_ranks(m)[1] > 0
    end
    @test symmetry_equivalents(MolFromSmiles("CC"),0) == [1]
    @test symmetry_equivalents(MolFromSmiles("CCO"),0) == Int[]
    # Equivalence is not restricted to atoms in the same fragment.
    @test symmetry_equivalents(MolFromSmiles("CC.CC"),0) == [1,2,3]
    m = Molecule()
    @test symmetry_classes(m) == Int[]
    @test canonical_ranks(m) == Int[]
    @test symmetry_classes(m) isa Vector{Int}
    @test canonical_ranks(m) isa Vector{Int}
    @test number_symmetry_classes(m) == 0
    for operation in (symmetry_class,canonical_rank,symmetry_equivalents)
        @test_throws BoundsError operation(m,0)
        @test_throws BoundsError operation(MolFromSmiles("CC"),-1)
        @test_throws BoundsError operation(MolFromSmiles("CC"),2)
    end
end

@testset "Symmetry partitions across fixed random SMILES orderings" begin
    # Atom labels are only correspondence tags. Never ask for symmetry while
    # the unique isotope labels are still on the atoms: that destroys symmetry.
    path = joinpath(@__DIR__,"data","symmetry_orderings.tsv")
    baselines = Dict{String,Tuple{Molecule,Vector{Int}}}()
    examined = 0
    for line in eachline(path)
        (isempty(line) || startswith(line,"#")) && continue
        text, tagged = split(line,'\t')
        original, original_classes = get!(baselines,String(text)) do
            m = MolFromSmiles(text)
            (m,symmetry_classes(m))
        end
        reordered = MolFromSmiles(tagged)
        @test reordered isa Molecule
        correspondence = Int.(isotopes(reordered)) .- 1000
        @test sort(correspondence) == collect(0:natoms(original)-1)
        remove_isotopes!(reordered;unset_implicit_h=false)
        @test number_isotopic_atoms(reordered) == 0
        classes = symmetry_classes(reordered)
        @test number_symmetry_classes(reordered) == number_symmetry_classes(original)
        @test sort(canonical_ranks(reordered)) == collect(1:natoms(original))
        # Verify the permutation describes the same graph, then compare class
        # equality for every pair. Numeric class labels themselves may differ.
        for i in 0:natoms(reordered)-1
            oi = correspondence[i+1]
            @test atomic_number(reordered,i) == atomic_number(original,oi)
            @test formal_charge(reordered,i) == formal_charge(original,oi)
            @test hcount(reordered,i) == hcount(original,oi)
            for j in 0:natoms(reordered)-1
                oj = correspondence[j+1]
                @test are_bonded(reordered,i,j) == are_bonded(original,oi,oj)
                @test (classes[i+1] == classes[j+1]) ==
                      (original_classes[oi+1] == original_classes[oj+1])
            end
        end
        @test unique_smiles(reordered) == unique_smiles(original)
        examined += 1
    end
    @test examined == 92
    @test length(baselines) == 16
end

@testset "Symmetry caches follow edits, arrays remain owned and maps survive" begin
    m = MolFromSmiles("CC example")
    classes = symmetry_classes(m)
    ranks = canonical_ranks(m)
    equivalents = symmetry_equivalents(m,0)
    @test number_symmetry_classes(m) == 1
    set_isotope!(m,0,13)
    @test number_symmetry_classes(m) == 2
    @test symmetry_equivalents(m,0) == Int[]
    @test classes[1] == classes[2]
    @test equivalents == [1]
    remove_isotopes!(m;unset_implicit_h=false)
    @test number_symmetry_classes(m) == 1
    set_formal_charge!(m,0,1)
    @test number_symmetry_classes(m) == 2
    set_formal_charge!(m,0,0)
    @test number_symmetry_classes(m) == 1
    set_coordinates!(m,[1 3; 2 4; 3 5])
    @test symmetry_classes(m) == classes
    @test canonical_ranks(m) == ranks
    set_atomic_number!(m,0,7)
    @test number_symmetry_classes(m) == 2
    @test sort(canonical_ranks(m)) == [1,2]
    remove_atom!(m,1)
    @test length(symmetry_classes(m)) == 1
    @test canonical_ranks(m) == [1]
    @test length(classes) == length(ranks) == 2
    retained = let parent = MolFromSmiles("c1ccccc1")
        symmetry_classes(parent), canonical_ranks(parent), symmetry_equivalents(parent,0)
    end
    GC.gc()
    @test length(retained[1]) == length(retained[2]) == 6
    @test retained[3] == [1,2,3,4,5]
    mapped = MolFromSmiles("[CH3:7][CH3:8]")
    @test number_symmetry_classes(mapped) == 1
    @test sort(canonical_ranks(mapped)) == [1,2]
    # Unlike unique_smiles, these native computations do not replace the
    # ordinary SMILES cache with map-free text.
    @test occursin(":7",smiles(mapped))
    @test occursin(":8",smiles(mapped))
end
