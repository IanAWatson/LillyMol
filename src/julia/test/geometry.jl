@testset "Owned Julia coordinate matrices and checked setters" begin
    m = MolFromSmiles("CC.O coordinates")
    original_key = unique_smiles(m)
    original = Float32[1 3 8; 2 4 9; 3 5 10]
    @test get_coordinates(m) isa Matrix{Float32}
    @test size(get_coordinates(m)) == (3, 3)
    @test set_coordinates!(m, Float64.(original)) === m
    @test get_coordinates(m) == original
    snapshot = get_coordinates(m)
    snapshot[1,1] = 999
    @test x(m, 0) == 1
    original[1,1] = 123
    @test x(m, 0) == 1
    @test unique_smiles(m) == original_key
    @test name(m) == "coordinates"
    @test number_fragments(m) == 2
    @test x.(collect(m)) == Float32[1,3,8]
    @test y.(collect(m)) == Float32[2,4,9]
    @test z.(collect(m)) == Float32[3,5,10]
    # Noncontiguous and transposed inputs must be materialised in Julia order.
    rows = [1 2 3; 4 5 6; 7 8 9; 10 11 12]
    four = MolFromSmiles("CCCC")
    @test set_coordinates!(four, transpose(rows)) === four
    @test get_coordinates(four) == Float32.(transpose(rows))
    @test set_coordinates!(m, @view rows[1:3, 1:3]) === m
    @test get_coordinates(m) == Float32.(rows[1:3,1:3])
    before = get_coordinates(m)
    @test_throws DimensionMismatch set_coordinates!(m, zeros(4,3))
    @test_throws DimensionMismatch set_coordinates!(m, zeros(3,4))
    for invalid in (NaN, Inf, -Inf, 1e100)
        bad = Float64.(before)
        bad[3,end] = invalid
        @test_throws ArgumentError set_coordinates!(m, bad)
        @test get_coordinates(m) == before
        @test_throws ArgumentError setxyz!(m, 0, 4, 5, invalid)
        @test get_coordinates(m) == before
    end
    retained = first(m)
    @test setx!(m, 0, 1.5) === m
    @test sety!(m, 0, -2) === m
    @test setz!(m, 0, 3) === m
    @test (x(retained), y(retained), z(retained)) == (1.5f0,-2f0,3f0)
    @test setxyz!(m, 0, 4, 5, 6) === m
    @test get_coordinates(m)[:,1] == Float32[4,5,6]
    for getter in (x,y,z)
        @test_throws BoundsError getter(m,-1)
        @test_throws BoundsError getter(m,3)
        @test getter(m,0) isa Float32
    end
    for setter in (setx!,sety!,setz!)
        @test_throws BoundsError setter(m,3,0)
        @test_throws ArgumentError setter(m,0,Inf)
    end
    @test_throws BoundsError setxyz!(m,3,0,0,0)
    empty = Molecule()
    @test size(get_coordinates(empty)) == (3,0)
    @test set_coordinates!(empty, zeros(3,0)) === empty
    @test_throws BoundsError x(empty,0)
    owned = let parent = MolFromSmiles("CO")
        set_coordinates!(parent, Float32[1 4; 2 5; 3 6])
        get_coordinates(parent)
    end
    GC.gc()
    @test owned == Float32[1 4; 2 5; 3 6]
end

@testset "Centroid arrays and translation across every fragment" begin
    m = MolFromSmiles("CC.O")
    set_coordinates!(m, [1 3 8; 2 4 9; 3 5 10])
    @test centroid(m) isa Vector{Float64}
    @test centroid(m) == [4,5,6]
    centre = centroid(m)
    centre[1] = 999
    @test centroid(m) == [4,5,6]
    before = get_coordinates(m)
    @test translate_coordinates!(m,-centroid(m)) === m
    @test centroid(m) == zeros(3)
    @test get_coordinates(m) == before .- [4,5,6]
    @test translate_coordinates!(m,4,5,6) === m
    @test get_coordinates(m) == before
    @test_throws DimensionMismatch translate_coordinates!(m,[1,2])
    @test_throws ArgumentError translate_coordinates!(m,[1,2,Inf])
    @test_throws ArgumentError translate_coordinates!(m,1,NaN,3)
    @test get_coordinates(m) == before
    @test_throws ArgumentError centroid(Molecule())
    @test translate_coordinates!(Molecule(),zeros(3)) isa Molecule
    one = MolFromSmiles("[Na+]")
    setxyz!(one,0,1.5,-2,3)
    @test centroid(one) == [1.5,-2,3]
    # Cancellation exposes float accumulation; retain the accurate double mean.
    set_coordinates!(m,[1e8 1 -1e8; 0 0 0; 0 0 0])
    @test centroid(m)[1] ≈ 1/3 atol=1e-15
end

@testset "Geometric distances, angles and native dimensionality" begin
    m = MolFromSmiles("CCCC")
    xyz = Float32[0 1 1 1; 0 0 1 1; 0 0 0 1]
    set_coordinates!(m,xyz)
    @test distance_between_atoms(m,0,0) == 0
    @test distance_between_atoms(m,0,3) ≈ sqrt(3) atol=1e-6
    @test distance_between_atoms(m,0,1) isa Float64
    @test bond_length(m,0,1) ≈ 1
    @test bond_length(m,0,2) === nothing
    @test bond_length(m,0,0) === nothing
    @test bond_angle(m,0,1,2) ≈ pi/2 atol=1e-6
    @test bond_angle(m,1,0,2) ≈ pi/4 atol=1e-6
    @test dihedral_angle(m,0,1,2,3) ≈ pi/2 atol=1e-6
    signed = signed_dihedral_angle(m,0,1,2,3)
    @test abs(signed) ≈ pi/2 atol=1e-6
    @test longest_intra_molecular_distance(m) ≈ sqrt(3) atol=1e-6
    @test highest_coordinate_dimensionality(m) == 3
    @test bump_check(m,1) == 0
    @test bump_check(m,1.5) == 2
    @test bump_check(m,0) == 0
    for invalid in (-1,Inf,NaN,1e100)
        @test_throws ArgumentError bump_check(m,invalid)
    end
    for metric in (distance_between_atoms,bond_length)
        @test_throws BoundsError metric(m,0,4)
        @test_throws BoundsError metric(m,-1,0)
    end
    @test_throws BoundsError bond_angle(m,0,1,4)
    @test_throws ArgumentError bond_angle(m,0,1,0)
    for angle in (dihedral_angle,signed_dihedral_angle)
        @test_throws BoundsError angle(m,0,1,2,4)
        @test_throws ArgumentError angle(m,0,1,1,3)
    end
    # Geometry updates leave graph topology unchanged and update measurements.
    translate_coordinates!(m,[2,-3,4])
    @test dihedral_angle(m,0,1,2,3) ≈ pi/2 atol=1e-6
    @test signed_dihedral_angle(m,0,1,2,3) ≈ signed atol=1e-6
    @test longest_intra_molecular_distance(m) ≈ sqrt(3) atol=1e-6
    setxyz!(m,3,10,0,0)
    @test distance_between_atoms(m,0,3) != sqrt(3)
    for (xyz,dim) in ((zeros(3,4),0),([1 2 3 4; 0 0 0 0; 0 0 0 0],1),
                       ([1 2 3 4; 2 3 4 5; 0 0 0 0],2))
        set_coordinates!(m,xyz)
        @test highest_coordinate_dimensionality(m) == dim
    end
    empty = Molecule()
    @test highest_coordinate_dimensionality(empty) == 0
    @test longest_intra_molecular_distance(empty) == 0
    @test bump_check(empty,1) == 0
    # Angles are geometric; the atoms need not form a connected path.
    loose = MolFromSmiles("C.C.C.C")
    set_coordinates!(loose, Float32[0 1 1 1; 0 0 1 1; 0 0 0 1])
    @test bond_angle(loose,0,1,2) ≈ pi/2 atol=1e-6
    @test dihedral_angle(loose,0,1,2,3) ≈ pi/2 atol=1e-6
end

@testset "Closest non-bonded pairs, error translation and tie ordering" begin
    for text in (nothing,"C","CC","C1CC1")
        m = isnothing(text) ? Molecule() : MolFromSmiles(text)
        @test shortest_nonbonded_distance(m) === nothing
    end
    m = MolFromSmiles("CCCC")
    set_coordinates!(m,[0 1 2 3; 0 0 0 0; 0 0 0 0])
    @test shortest_nonbonded_distance(m) == (distance=2.0,atom1=0,atom2=2)
    @test shortest_nonbonded_distance(m).distance isa Float64
    setxyz!(m,3,0.5,0,0)
    @test shortest_nonbonded_distance(m) == (distance=0.5,atom1=0,atom2=3)
    @test_throws ArgumentError shortest_nonbonded_distance(MolFromSmiles("CCC"))
    disconnected = MolFromSmiles("CC.O")
    set_coordinates!(disconnected,[0 10 1; 0 0 2; 0 0 2])
    @test shortest_nonbonded_distance(disconnected) == (distance=3.0,atom1=0,atom2=2)
    overlap = MolFromSmiles("C.C.C")
    set_coordinates!(overlap,[0 0 2; 0 0 0; 0 0 0])
    @test shortest_nonbonded_distance(overlap) == (distance=0.0,atom1=0,atom2=1)
    set_coordinates!(overlap,[1 1 1; 2 2 2; 3 3 3])
    @test_throws ArgumentError shortest_nonbonded_distance(overlap)
    large = MolFromSmiles("C.C")
    set_coordinates!(large,[-1e30 1e30; 0 0; 0 0])
    @test shortest_nonbonded_distance(large).distance ≈ 2e30 rtol=1e-6
    # The public setter rejects non-finite values, but file input/other native
    # paths may contain them. Exercise native validation via the private setter.
    for value in (NaN32,Inf32,-Inf32), axis in 1:3
        bad = zeros(Float32,3,3)
        bad[axis,end] = value
        LillyMol._set_coordinates(overlap,bad)
        @test_throws ArgumentError shortest_nonbonded_distance(overlap)
    end
end

@testset "Selected translation and normalized axis rotation" begin
    m = MolFromSmiles("CC.O")
    initial = Float32[1 0 2; 0 1 3; 0 0 4]
    set_coordinates!(m, initial)
    key = unique_smiles(m)
    retained = first(m)
    @test translate_coordinates!(m, [1,2,3]; atoms=[0,0,2]) === m
    wanted = copy(initial)
    wanted[:,[1,3]] .+= Float32[1,2,3]
    @test get_coordinates(m) == wanted
    @test x(retained) == wanted[1,1]
    @test translate_coordinates!(m, -1,-2,-3; selection=[7,0,7], flag=7) === m
    @test get_coordinates(m) == initial
    @test rotate_coordinates!(m, [0,0,8], pi/2; atoms=[0,2]) === m
    rotated = Float32[0 0 -3; 1 1 2; 0 0 4]
    @test get_coordinates(m) ≈ rotated atol=1e-6
    @test unique_smiles(m) == key
    @test rotate_coordinates!(m, [0,0,1], -pi/2; selection=Bool[1,0,1]) === m
    @test get_coordinates(m) ≈ initial atol=1e-6
    one = MolFromSmiles("C")
    set_coordinates!(one, reshape(Float32[1,0,0],3,1))
    @test rotate_coordinates!(one, [0,0,1], pi/2) === one
    @test get_coordinates(one) ≈ reshape(Float32[0,1,0],3,1) atol=1e-6
    before = get_coordinates(m)
    for run in (() -> rotate_coordinates!(m, [0,0,0], 1),
                () -> rotate_coordinates!(m, [0,Inf,1], 1),
                () -> rotate_coordinates!(m, [0,0,1], NaN),
                () -> rotate_coordinates!(m, [0,0], 1),
                () -> rotate_coordinates!(m, [0,0,1], 1; atoms=[0,3]),
                () -> translate_coordinates!(m, [1,2,3]; atoms=[0,-1]),
                () -> translate_coordinates!(m, [1,2,3]; selection=[1]),
                () -> rotate_coordinates!(m, [0,0,1], 1; atoms=[0], selection=[1,0,0]))
        @test_throws Exception run()
        @test get_coordinates(m) == before
    end
    @test translate_coordinates!(m, [1,2,3]; atoms=Int[]) === m
    @test rotate_coordinates!(m, [0,0,1], 1; atoms=Int[]) === m
    @test get_coordinates(m) == before
    @test rotate_coordinates!(Molecule(), [0,0,1], 1) isa Molecule
    @test translate_coordinates!(Molecule(), [1,2,3]; selection=Int[]) isa Molecule
end

@testset "Owned dihedral scan arrays and coordinate restoration" begin
    m = MolFromSmiles("CCCC.O")
    coords = Float32[-2 -1 0 1 8; 1 0 0 1 9; 0 0 0 0 10]
    set_coordinates!(m, coords)
    conformers = dihedral_scan(m, 1, 2, 45)
    @test conformers isa Array{Float32,3}
    @test size(conformers) == (3,5,7)
    @test get_coordinates(m) == coords
    @test conformers == dihedral_scan(m, 1, 2, -45)
    @test !(conformers[:,:,1] ≈ coords)
    @test all(conformers[:,2,k] == coords[:,2] for k in axes(conformers,3))
    @test all(conformers[:,3,k] == coords[:,3] for k in axes(conformers,3))
    @test all(conformers[:,5,k] == coords[:,5] for k in axes(conformers,3))
    @test size(dihedral_scan(m,1,2,45; bump_check=100)) == (3,5,0)
    @test get_coordinates(m) == coords
    @test size(dihedral_scan(m,1,2,121)) == (3,5,0)
    for angle in (0,1,180,Inf,NaN)
        @test_throws ArgumentError dihedral_scan(m,1,2,angle)
        @test get_coordinates(m) == coords
    end
    @test_throws ArgumentError dihedral_scan(m,0,2,45)
    @test_throws BoundsError dihedral_scan(m,1,5,45)
    @test_throws ArgumentError dihedral_scan(m,1,2,45; bump_check=-1)
    ring = MolFromSmiles("C1CCC1")
    set_coordinates!(ring, Float32[0 1 1 0; 0 0 1 1; 0 0 0 0])
    @test_throws ArgumentError dihedral_scan(ring,0,1,45)
    zero = MolFromSmiles("CC")
    @test_throws ArgumentError dihedral_scan(zero,0,1,45)
    set_coordinates!(m, conformers[:,:,1])
    @test get_coordinates(m) == conformers[:,:,1]
    conformers[1,1,1] = 99
    @test x(m,0) != 99
    GC.gc()
    @test size(conformers) == (3,5,7)
end

@testset "Native 3D carbon chirality perception" begin
    m = MolFromSmiles("FC(Cl)(Br)I")
    coords = Float32[1 0 -1 -1 1; 1 0 -1 1 -1; 1 0 1 -1 -1]
    set_coordinates!(m, coords)
    @test discern_chirality_from_3d_structure!(m) === true
    @test number_chiral_centres(m) == 1
    @test get_coordinates(m) == coords
    first_key = unique_smiles(m)
    @test discern_chirality_from_3d_structure!(m) === true
    @test unique_smiles(m) == first_key
    reflected = copy(coords)
    reflected[1,:] .*= -1
    set_coordinates!(m, reflected)
    @test discern_chirality_from_3d_structure!(m) === true
    @test unique_smiles(m) != first_key
    @test number_chiral_centres(m) == 1
    # Non-3D input leaves the existing centre intact.
    reflected[3,:] .= 0
    set_coordinates!(m, reflected)
    @test discern_chirality_from_3d_structure!(m) === false
    @test number_chiral_centres(m) == 1
    @test discern_chirality_from_3d_structure!(Molecule()) === false
    reflected[:,1] = reflected[:,2]
    reflected[3,3] = 1
    set_coordinates!(m, reflected)
    @test_throws ArgumentError discern_chirality_from_3d_structure!(m)
    @test number_chiral_centres(m) == 1
    implicit = MolFromSmiles("FC(Cl)Br")
    set_coordinates!(implicit, coords[:,1:4])
    @test discern_chirality_from_3d_structure!(implicit) === true
    @test number_chiral_centres(implicit) == 1
end

@testset "AtomView distance and bondedness share parent identity" begin
    m = MolFromSmiles("CC.O")
    set_coordinates!(m, Float32[0 3 0; 0 4 0; 0 0 12])
    a, b, c = collect(m)
    @test distance_between_atoms(a,b) == 5
    @test distance_between_atoms(a,c) == 12
    @test distance_between_atoms(a,a) == 0
    @test are_bonded(a,b) === true
    @test are_bonded(a,c) === false
    @test are_bonded(a,a) === false
    setxyz!(m,1,0,0,5)
    @test distance_between_atoms(a,b) == 5
    different = MolFromSmiles("CC.O")
    copied = copy(m)
    for other in (first(different), first(copied))
        @test_throws ArgumentError distance_between_atoms(a,other)
        @test_throws ArgumentError are_bonded(a,other)
    end
    remove_last_atoms!(m,1)
    @test_throws BoundsError distance_between_atoms(a,c)
    @test_throws BoundsError are_bonded(a,c)
    # Views keep their original parent alive; no native Atom pointers are retained.
    m = nothing
    GC.gc()
    @test distance_between_atoms(a,b) == 5
    @test are_bonded(a,b)
end
