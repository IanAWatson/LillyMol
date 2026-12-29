chiral_attachments(centre) = (centre.top_front,centre.top_back,centre.left_down,centre.right_down)

@testset "Owned chiral-centre records and explicit virtual attachments" begin
    cases = [("N[C@](F)(Cl)Br",1,0,0), ("N[C@H](C)O",1,1,0),
             ("[C@H](N)(C)O",0,1,0), ("[H][C@](N)(C)O",1,0,0),
             ("C[S@](=O)CC",1,0,1), ("C[P@](N)O",1,0,1),
             ("C[C@H]1CCCCO1",1,1,0)]
    for (text,atom,hydrogens,lone_pairs) in cases
        m = MolFromSmiles(text)
        @test number_chiral_centres(m) == 1
        records = chiral_centres(m)
        @test records isa Vector{<:NamedTuple}
        centre = only(records)
        @test !ismutable(centre)
        @test centre.atom == atom
        @test centre.chirality_known === true
        @test centre.complete === true
        @test centre.implicit_hydrogens == hydrogens
        @test centre.lone_pairs == lone_pairs
        @test count(==(:implicit_hydrogen),chiral_attachments(centre)) == hydrogens
        @test count(==(:lone_pair),chiral_attachments(centre)) == lone_pairs
        for attachment in chiral_attachments(centre)
            if attachment isa Integer
                @test 0 <= attachment < natoms(m)
                @test are_bonded(m,atom,attachment)
            else
                @test attachment in (:implicit_hydrogen,:lone_pair)
            end
        end
        @test chiral_centre_at_atom(m,atom) == centre
        @test chiral_centre_at_atom(AtomView(m,atom)) == centre
        for i in 0:natoms(m)-1
            i == atom && continue
            @test chiral_centre_at_atom(m,i) === nothing
        end
        @test chiral_centres(copy(m)) == records
        @test chiral_centres(deepcopy(m)) == records
        # Snapshots carry values only; later mutation does not rewrite them.
        old = centre
        invert_chirality_on_atom!(m,atom)
        @test old == centre
        @test old != chiral_centre_at_atom(m,atom)
    end
    centre = only(chiral_centres(MolFromSmiles("N[C@H](C)O")))
    @test centre.top_front == 0
    @test centre.top_back === :implicit_hydrogen
    @test (centre.left_down,centre.right_down) == (2,3)
    explicit = MolFromSmiles("[H][C@](N)(C)O")
    centre = only(chiral_centres(explicit))
    @test 0 in chiral_attachments(centre)
    @test atomic_number(explicit,0) == 1
    empty = Molecule()
    @test number_chiral_centres(empty) == 0
    @test isempty(chiral_centres(empty))
    @test eltype(chiral_centres(empty)) == eltype(chiral_centres(explicit))
    @test atom_chiral_tags(empty) == Int[]
    @test atom_chiral_tags(empty) isa Vector{Int}
    @test number_chiral_centres(MolFromSmiles("NC(C)O")) == 0
    @test atom_chiral_tags(MolFromSmiles("NC(C)O")) == zeros(Int,4)
    retained = let parent = MolFromSmiles("N[C@H](C)O")
        chiral_centres(parent)
    end
    GC.gc()
    @test only(retained).top_back === :implicit_hydrogen
end

@testset "Native tetrahedral tags, adjacency order and inversion" begin
    references = [("N[C@](F)(Cl)Br",1,2), ("N[C@@](F)(Cl)Br",1,1),
                  ("N[C@H](C)O",1,2), ("[C@H](N)(C)O",0,1),
                  ("[H][C@](N)(C)O",1,2), ("C[S@](=O)CC",1,2),
                  ("C[P@](N)O",1,2), ("C[C@H]1CCCCO1",1,1)]
    for (text,atom,tag) in references
        m = MolFromSmiles(text)
        expected = zeros(Int,natoms(m))
        expected[atom+1] = tag
        @test atom_chiral_tags(m) == expected
        @test atom_chiral_tags(m) isa Vector{Int}
        original = unique_smiles(m)
        original_record = chiral_centre_at_atom(m,atom)
        @test invert_chirality_on_atom!(m,atom) === m
        @test atom_chiral_tags(m)[atom+1] == 3-tag
        @test unique_smiles(m) != original
        @test invert_chirality_on_atom!(AtomView(m,atom)) === m
        @test atom_chiral_tags(m) == expected
        @test chiral_centre_at_atom(m,atom) == original_record
        @test unique_smiles(m) == original
        @test remove_all_chiral_centres!(m) === m
        @test atom_chiral_tags(m) == zeros(Int,natoms(m))
    end
    a = MolFromSmiles("N[C@](F)(Cl)Br")
    b = MolFromSmiles("N[C@@](Cl)(F)Br")
    @test unique_smiles(a) == unique_smiles(b)
    @test atom_chiral_tags(a)[2] == 3-atom_chiral_tags(b)[2]
    # The API reports stored chirality, not a stereogenicity assessment.
    not_stereogenic = MolFromSmiles("C[C@H](C)O")
    @test number_chiral_centres(not_stereogenic) == 1
    @test atom_chiral_tags(not_stereogenic)[2] in (1,2)
end

@testset "Individual removals and checked mutators" begin
    m = MolFromSmiles("N[C@H](C)[C@@H](O)C")
    @test number_chiral_centres(m) == 2
    @test [centre.atom for centre in chiral_centres(m)] == [1,3]
    initial = atom_chiral_tags(m)
    snapshot = chiral_centres(m)
    @test invert_chirality_on_atom!(m,1) === m
    @test atom_chiral_tags(m)[2] == 3-initial[2]
    @test atom_chiral_tags(m)[4] == initial[4]
    @test invert_chirality_on_atom!(m,1) === m
    @test atom_chiral_tags(m) == initial
    @test remove_chiral_centre_at_atom!(m,3) === m
    @test number_chiral_centres(m) == 1
    @test chiral_centre_at_atom(m,3) === nothing
    @test atom_chiral_tags(m)[4] == 0
    @test atom_chiral_tags(m)[2] == initial[2]
    @test length(snapshot) == 2
    @test remove_chiral_centre_at_atom!(m,3) === m
    @test remove_chiral_centre_at_atom!(AtomView(m,1)) === m
    @test number_chiral_centres(m) == 0
    @test_throws ArgumentError invert_chirality_on_atom!(m,1)
    @test_throws ArgumentError invert_chirality_on_atom!(AtomView(m,0))
    for operation in (chiral_centre_at_atom,invert_chirality_on_atom!,remove_chiral_centre_at_atom!)
        @test_throws BoundsError operation(m,-1)
        @test_throws BoundsError operation(m,natoms(m))
        @test_throws BoundsError operation(Molecule(),0)
    end
    # Tetrahedral removal does not remove independent double-bond directions.
    alkene = MolFromSmiles("F/C=C/[C@H](O)C")
    remove_chiral_centre_at_atom!(alkene,3)
    @test number_chiral_centres(alkene) == 0
    @test occursin('/',smiles(alkene)) || occursin('\\',smiles(alkene))
end

@testset "Copied and reacted molecules preserve stored chirality" begin
    root = joinpath(@__DIR__,"reactions")
    reaction = Reaction(joinpath(root,"chlorine_to_fluorine.textproto"))
    parent = MolFromSmiles("F[C@H](Br)CCCl")
    records = chiral_centres(parent)
    tags = atom_chiral_tags(parent)
    key = unique_smiles(parent)
    product = only(apply_reaction(reaction,parent))
    @test number_chiral_centres(product) == 1
    @test chiral_centres(product) == records
    @test atom_chiral_tags(product) == tags
    @test unique_smiles(product) == unique_smiles(MolFromSmiles("F[C@H](Br)CCF"))
    @test unique_smiles(parent) == key
    @test chiral_centres(parent) == records
    @test atom_chiral_tags(copy(parent)) == tags
    @test atom_chiral_tags(deepcopy(parent)) == tags
    coupling = Reaction(joinpath(root,"amide_coupling.textproto"))
    acid = MolFromSmiles("CC(=O)O")
    reagent = MolFromSmiles("N[C@H](C)CC")
    product = only(apply_reaction(coupling,acid;reagents=[reagent]))
    @test number_chiral_centres(product) == 1
    @test unique_smiles(product) == unique_smiles(MolFromSmiles("CC(=O)N[C@H](C)CC"))
    @test only(chiral_centres(product)).atom == 4
    @test atom_chiral_tags(product)[5] == atom_chiral_tags(reagent)[2]
    @test number_chiral_centres(reagent) == 1
end
