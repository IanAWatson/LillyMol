@testset "Element counts, exact masses and native classifications" begin
    m = MolFromSmiles("[13CH3]CO.Cl.[Na+]")
    @test natoms(m,6) == natoms(m,"C") == 2
    @test natoms(m,8) == natoms(m,"O") == 1
    @test natoms(m,17) == natoms(m,"Cl") == 1
    @test natoms(m,1) == 0  # Implicit H is not an explicit atom.
    @test natoms(m,999) == 0
    @test_throws ArgumentError natoms(m,-1)
    @test_throws ArgumentError natoms(m,true)
    @test_throws ArgumentError natoms(m,big(typemax(Int32))+1)
    for symbol in ("", "NotAnElement", "C\0N")
        @test_throws ArgumentError natoms(m,symbol)
    end
    ethanol = MolFromSmiles("CCO")
    @test exact_mass(ethanol) ≈ 46.0418648 atol=1e-5
    @test exact_mass(ethanol) isa Float64
    @test exact_mass(MolFromSmiles("[13CH3]CO")) ≈ exact_mass(ethanol) atol=1e-8
    @test organic_only(ethanol) === true
    @test organic_only(m) === false
    @test non_organic_atom_count(m) == 1
    @test is_organic.(collect(m)) == [true,true,true,true,false]
    @test is_halogen.(collect(m)) == [false,false,false,true,false]
    @test is_halogen(m,3) === true
    @test is_organic(m,4) === false
    @test exact_mass(Molecule()) == 0
    @test organic_only(Molecule()) === true
    @test non_organic_atom_count(Molecule()) == 0
    for getter in (is_organic,is_halogen,implicit_hydrogens_known)
        @test_throws BoundsError getter(m,-1)
        @test_throws BoundsError getter(m,natoms(m))
        @test_throws BoundsError getter(Molecule(),0)
    end
end

@testset "Historical Lipinski versus refined donor and acceptor counts" begin
    for (text,lipinski_d,lipinski_a,rdkit_d,rdkit_a) in
        (("N",3,1,1,1), ("[NH4+]",4,1,1,0), ("CC(=O)N",2,2,1,1),
         ("CS",0,0,1,1), ("c1ccncc1",0,1,0,1), ("[nH]1cccc1",1,1,1,0))
        m = MolFromSmiles(text)
        @test lipinski_num_h_donors(m) == lipinski_d
        @test lipinski_num_h_acceptors(m) == lipinski_a
        @test rdkit_num_h_donors(m) == rdkit_d
        @test rdkit_num_h_acceptors(m) == rdkit_a
    end
    for getter in (lipinski_num_h_donors,lipinski_num_h_acceptors,
                   rdkit_num_h_donors,rdkit_num_h_acceptors)
        @test getter(Molecule()) == 0
    end
end

@testset "Hydrogen flags and cache invalidation" begin
    ordinary = MolFromSmiles("C")
    @test implicit_hydrogens_known(ordinary,0) === false
    @test implicit_hydrogens(ordinary,0) == 4
    @test implicit_hydrogens_known(ordinary,0) === false
    m = MolFromSmiles("[CH2]C")
    @test implicit_hydrogens_known(m,0) === true
    @test implicit_hydrogens_known(first(m)) === true
    flags = implicit_hydrogens_known(m)
    @test flags isa Vector{Bool}
    @test flags == implicit_hydrogens_known.(collect(m))
    @test !valence_ok(m)
    original = unique_smiles(m)  # Populate caches before changing H information.
    @test number_symmetry_classes(m) == 2
    @test unset_all_implicit_hydrogen_information!(m,0) === m
    @test implicit_hydrogens_known(m,0) === false
    @test implicit_hydrogens(m,0) == 3
    @test valence_ok(m)
    @test number_symmetry_classes(m) == 1
    @test unique_smiles(m) != original
    @test unique_smiles(m) == unique_smiles(MolFromSmiles("CC"))
    @test flags[1] === true  # Owned snapshot of the original flags.
    bad = MolFromSmiles("[CH5]")
    original = unique_smiles(bad)
    @test !valence_ok(bad)
    @test remove_hydrogens_known_flag_to_fix_valence_errors!(bad) === bad
    @test valence_ok(bad)
    @test implicit_hydrogens(bad,0) == 4
    @test unique_smiles(bad) != original
    @test unique_smiles(bad) == unique_smiles(MolFromSmiles("C"))
    @test unset_all_implicit_hydrogen_information!(m) === m
    @test implicit_hydrogens_known(Molecule()) == Bool[]
    @test unset_all_implicit_hydrogen_information!(Molecule()) isa Molecule
    @test remove_hydrogens_known_flag_to_fix_valence_errors!(Molecule()) isa Molecule
    @test_throws BoundsError unset_all_implicit_hydrogen_information!(m,2)
end

@testset "Explicit hydrogen expansion, suppression and stereo round trips" begin
    for text in ("C","CCO","N","[NH4+]","c1ccncc1","N[C@H](C)O","C[S@](=O)CC","CC.O")
        m = MolFromSmiles(text)
        initial_atoms = natoms(m)
        initial_h = sum(implicit_hydrogens(m,i) for i in 0:initial_atoms-1)
        key = unique_smiles(m)
        formula = molecular_formula(m)
        mass = exact_mass(m)
        stored = number_chiral_centres(m)
        @test make_implicit_hydrogens_explicit!(m) === m
        @test natoms(m) == initial_atoms+initial_h
        @test natoms(m,1) == initial_h
        @test molecular_formula(m) == formula
        @test exact_mass(m) ≈ mass atol=1e-8
        @test number_chiral_centres(m) == stored
        @test all(implicit_hydrogens(m,i)==0 for i in 0:initial_atoms-1)
        @test make_implicit_hydrogens_explicit!(m) === m
        @test natoms(m) == initial_atoms+initial_h
        @test remove_explicit_hydrogens!(m) === m
        @test natoms(m) == initial_atoms
        @test unique_smiles(m) == key
        @test number_chiral_centres(m) == stored
    end
    selected = MolFromSmiles("CO")
    @test make_implicit_hydrogens_explicit!(selected,1) === selected
    @test natoms(selected) == 3
    @test implicit_hydrogens(selected,0) == 3
    @test implicit_hydrogens(selected,1) == 0
    @test_throws BoundsError make_implicit_hydrogens_explicit!(selected,-1)
    for text in ("[2H]C","[H-]","B[H]B","[H]")
        m = MolFromSmiles(text)
        count = natoms(m)
        @test remove_explicit_hydrogens!(m) === m
        @test natoms(m) == count
    end
    m = MolFromSmiles("[H][CH2]")
    @test remove_explicit_hydrogens!(m) === m
    @test natoms(m) == 1
    @test implicit_hydrogens(m,0) == 3
    @test make_implicit_hydrogens_explicit!(Molecule()) isa Molecule
    @test remove_explicit_hydrogens!(Molecule()) isa Molecule
end
