export get_coordinates, set_coordinates!, x, y, z, setx!, sety!, setz!, setxyz!
export centroid, translate_coordinates!, distance_between_atoms, bond_length, bond_angle
export dihedral_angle, signed_dihedral_angle, shortest_nonbonded_distance
export longest_intra_molecular_distance, highest_coordinate_dimensionality, bump_check

"""
    get_coordinates(m::Molecule) -> Matrix{Float32}

Return an owned 3 by N coordinate matrix with one atom per column.
Column i+1 is [x, y, z] for zero-based atom i. This is an ordinary Julia matrix,
independent of the molecule; modifying it does not modify m. An empty molecule
returns a 3 by 0 matrix. Coordinates retain native units, normally Angstroms.
Python returns a flat xyz array; vec(get_coordinates(m)) has the same layout.
"""
get_coordinates(m::Molecule) = _get_coordinates(m)

"""
    set_coordinates!(m::Molecule, coordinates::AbstractMatrix{<:Real})

Copy a 3 by N coordinate matrix into the molecule and return m.
Validates shape and all Float32-converted values before modifying any atom.
Wrong shape raises `DimensionMismatch`; non-finite/overflowing values raise
`ArgumentError`. Float64, integer, transposed and view inputs are materialised
as needed. The molecule retains no reference to the input matrix. Atom views
and topological embeddings remain valid; previous geometric snapshots are stale.
"""
function set_coordinates!(m::Molecule, coordinates::AbstractMatrix{<:Real})
    size(coordinates) == (3, natoms(m)) ||
        throw(DimensionMismatch("coordinates must have shape (3, $(natoms(m))) with one atom per column"))
    values = coordinates isa Matrix{Float32} ? coordinates : Matrix{Float32}(coordinates)
    all(isfinite, values) || throw(ArgumentError("coordinates must be finite and representable as Float32"))
    _set_coordinates(m, values)
    return m
end

function _coordinate_value(value::Real)
    converted = Float32(value)
    isfinite(converted) || throw(ArgumentError("coordinate must be finite and representable as Float32"))
    return converted
end

"""
    x(m::Molecule, atom::Integer) -> Float32
    x(atom::AtomView) -> Float32

Return the x coordinate of a zero-based atom.
Invalid atom identifiers raise `BoundsError`; units are native coordinate units.
"""
x(m::Molecule, atom::Integer) = _x(m, _atom_index(m, atom))
x(atom::AtomView) = x(atom.molecule, atom.index)

"""
    y(m::Molecule, atom::Integer) -> Float32
    y(atom::AtomView) -> Float32

Return the y coordinate of a zero-based atom.
Invalid atom identifiers raise `BoundsError`; units are native coordinate units.
"""
y(m::Molecule, atom::Integer) = _y(m, _atom_index(m, atom))
y(atom::AtomView) = y(atom.molecule, atom.index)

"""
    z(m::Molecule, atom::Integer) -> Float32
    z(atom::AtomView) -> Float32

Return the z coordinate of a zero-based atom.
Invalid atom identifiers raise `BoundsError`; units are native coordinate units.
"""
z(m::Molecule, atom::Integer) = _z(m, _atom_index(m, atom))
z(atom::AtomView) = z(atom.molecule, atom.index)

"""
    setx!(m::Molecule, atom::Integer, value::Real)

Set one atom's x coordinate and return m.
Invalid IDs raise `BoundsError`; non-finite/overflowing values raise `ArgumentError`.
Atom views remain valid; previous geometric snapshots are stale.
"""
function setx!(m::Molecule, atom::Integer, value::Real)
    _setx(m, _atom_index(m, atom), _coordinate_value(value))
    return m
end

"""
    sety!(m::Molecule, atom::Integer, value::Real)

Set one atom's y coordinate and return m.
Invalid IDs raise `BoundsError`; non-finite/overflowing values raise `ArgumentError`.
Atom views remain valid; previous geometric snapshots are stale.
"""
function sety!(m::Molecule, atom::Integer, value::Real)
    _sety(m, _atom_index(m, atom), _coordinate_value(value))
    return m
end

"""
    setz!(m::Molecule, atom::Integer, value::Real)

Set one atom's z coordinate and return m.
Invalid IDs raise `BoundsError`; non-finite/overflowing values raise `ArgumentError`.
Atom views remain valid; previous geometric snapshots are stale.
"""
function setz!(m::Molecule, atom::Integer, value::Real)
    _setz(m, _atom_index(m, atom), _coordinate_value(value))
    return m
end

"""
    setxyz!(m::Molecule, atom::Integer, x::Real, y::Real, z::Real)

Set one atom's three coordinates and return m.
All values are checked before mutation. Invalid IDs raise `BoundsError`;
non-finite/overflowing values raise `ArgumentError`. Views remain valid.
"""
function setxyz!(m::Molecule, atom::Integer, x::Real, y::Real, z::Real)
    atom = _atom_index(m, atom)
    values = (_coordinate_value(x), _coordinate_value(y), _coordinate_value(z))
    _setxyz(m, atom, values...)
    return m
end

"""
    centroid(m::Molecule) -> Vector{Float64}

Return the geometric centroid of all atoms across all fragments.
The owned three-element Julia vector uses double-precision accumulation and
retains double precision, unlike Python's Float32 Coordinates object. It is not
mass weighted. Empty input raises `ArgumentError`. To centre the molecule use
`translate_coordinates!(m, -centroid(m))`. No coordinates are changed by centroid.
"""
function centroid(m::Molecule)
    result = _centroid(m)
    isnothing(result) && throw(ArgumentError("centroid requires a non-empty molecule"))
    return result
end

"""
    translate_coordinates!(m::Molecule, delta::AbstractVector{<:Real})
    translate_coordinates!(m::Molecule, dx::Real, dy::Real, dz::Real)

Translate every atom by a three-component displacement and return m.
Accepts the array returned by centroid, including `-centroid(m)`. Coordinates
and displacements use native units and Float32 arithmetic. Wrong vector length
raises `DimensionMismatch`; non-finite/overflowing displacement values raise
`ArgumentError`. Empty input is a no-op. Views and topology remain valid;
recompute geometric snapshots afterwards. Use `atoms=[0,2]` to move selected
zero-based atoms, or `selection=mask, flag=1` to move atoms whose per-atom
integer/Bool mask entry equals flag. The selection forms are mutually exclusive
and fully validated before mutation. Existing coordinates must be finite.
"""
function translate_coordinates!(m::Molecule, delta::AbstractVector{<:Real}; atoms=nothing, selection=nothing, flag=1)
    length(delta) == 3 || throw(DimensionMismatch("translation requires a three-element displacement"))
    values = map(_coordinate_value, Tuple(delta))
    mask = isnothing(atoms) && isnothing(selection) ? nothing :
        _coordinate_selection(m, atoms, selection, flag)
    _finite_coordinates(m) || throw(ArgumentError("molecule coordinates must be finite"))
    if isnothing(mask)
        _translate_coordinates(m, values...)
    elseif !isempty(mask)
        _translate_selected(m, mask, values...)
    end
    return m
end
function translate_coordinates!(m::Molecule, dx::Real, dy::Real, dz::Real; kwargs...)
    return translate_coordinates!(m, [dx,dy,dz]; kwargs...)
end

"""
    distance_between_atoms(m::Molecule, a1::Integer, a2::Integer) -> Float64

Return the geometric distance between two zero-based atoms, bonded or not.
Includes pairs in different fragments. Identical IDs return zero. Invalid IDs
raise `BoundsError`. Uses native units/calculation precision; not bond distance.
"""
distance_between_atoms(m::Molecule, a1::Integer, a2::Integer) =
    _distance_between_atoms(m, _atom_index(m, a1), _atom_index(m, a2))

"""
    bond_length(m::Molecule, a1::Integer, a2::Integer)

Return geometric distance for bonded atoms, or nothing for unbonded endpoints.
Invalid zero-based IDs raise `BoundsError`. Uses native coordinate units and
calculation precision; the numeric return is Float64.
"""
function bond_length(m::Molecule, a1::Integer, a2::Integer)
    result = _bond_length(m, _atom_index(m, a1), _atom_index(m, a2))
    return result < 0 ? nothing : result
end

function _distinct_geometry_atoms(m::Molecule, atoms::Integer...)
    indices = map(atom -> _atom_index(m, atom), atoms)
    allunique(indices) || throw(ArgumentError("angle calculations require distinct atom identifiers"))
    return indices
end

"""
    bond_angle(m::Molecule, a1::Integer, a2::Integer, a3::Integer) -> Float64

Return the geometric angle a1-a2-a3 in radians, with a2 as the vertex.
Atoms need not be bonded. IDs are zero-based and must be distinct. Invalid IDs
raise `BoundsError`; repeated IDs raise `ArgumentError`. Native numerical
behaviour is retained for degenerate coordinates. Python's argument names are
misleading: its first argument is named centre, but its actual vertex is also the
second atom. This function follows actual native positional behaviour.
"""
bond_angle(m::Molecule, a1::Integer, a2::Integer, a3::Integer) =
    _bond_angle(m, _distinct_geometry_atoms(m, a1, a2, a3)...)

"""
    dihedral_angle(m::Molecule, a1::Integer, a2::Integer, a3::Integer, a4::Integer) -> Float64

Return the unsigned geometric dihedral angle in radians.
Uses native atom order and calculation precision, with range zero to pi. Atoms
need not be bonded. Invalid zero-based IDs raise `BoundsError`; repeated IDs
raise `ArgumentError`. Native behaviour is retained for degenerate geometry.
"""
dihedral_angle(m::Molecule, a1::Integer, a2::Integer, a3::Integer, a4::Integer) =
    _dihedral_angle(m, _distinct_geometry_atoms(m, a1, a2, a3, a4)...)

"""
    signed_dihedral_angle(m::Molecule, a1::Integer, a2::Integer, a3::Integer, a4::Integer) -> Float64

Return the signed geometric dihedral angle in radians using native conventions.
Range is -pi to pi; native near-planar sign handling is retained. Atoms need not
be bonded. Invalid zero-based IDs raise `BoundsError`; repeated IDs raise
`ArgumentError`. Native behaviour is retained for degenerate geometry.
"""
signed_dihedral_angle(m::Molecule, a1::Integer, a2::Integer, a3::Integer, a4::Integer) =
    _signed_dihedral_angle(m, _distinct_geometry_atoms(m, a1, a2, a3, a4)...)

"""
    shortest_nonbonded_distance(m::Molecule)

Return the closest non-bonded pair as (distance, atom1, atom2), or nothing.
The owned named tuple contains a Float64 distance and zero-based atom IDs. All
fragments and 2D/3D coordinates are included; directly bonded pairs are excluded.
Ties retain the first pair in input atom order. Returns `nothing` if no eligible
pair exists. Non-finite coordinates or all eligible distances zero raise
`ArgumentError`. A zero minimum is valid if another eligible pair has a nonzero
distance. Calls the native double-precision calculation without a distance matrix
or preliminary dimensionality pass; work is quadratic in atom count.
"""
function shortest_nonbonded_distance(m::Molecule)
    message, distance, a1, a2 = _shortest_nonbonded_distance(m)
    isempty(message) || throw(ArgumentError(message))
    a1 < 0 && return nothing
    return (distance=distance, atom1=Int(a1), atom2=Int(a2))
end

"""
    longest_intra_molecular_distance(m::Molecule) -> Float64

Return the largest geometric atom-pair distance, including different fragments.
Empty or single-atom input returns zero. Uses native units and calculation
precision. Work is quadratic; no topological distance matrix is needed.
"""
longest_intra_molecular_distance(m::Molecule) = _longest_intra_molecular_distance(m)

"""
    highest_coordinate_dimensionality(m::Molecule) -> Integer

Return the native coordinate-dimensionality heuristic, from zero to three.
Uses nonzero coordinate components, not affine rank or a fitted plane. It depends
on coordinate origin/orientation and preserves native special-case behaviour;
it is not a test for valid coordinates. Empty/all-zero input reports zero.
"""
highest_coordinate_dimensionality(m::Molecule) = _highest_coordinate_dimensionality(m)

"""
    bump_check(m::Molecule, threshold::Real) -> Integer

Count non-bonded atom pairs with geometric distance strictly below threshold.
Includes pairs across fragments and uses native distance precision. Threshold
must be nonnegative, finite and representable as Float32, otherwise `ArgumentError`.
Unlike shortest_nonbonded_distance, native bump_check does not reject all-zero
coordinates. This returns a count, not a Boolean. Work is quadratic.
"""
function bump_check(m::Molecule, threshold::Real)
    value = _coordinate_value(threshold)
    value >= 0 || throw(ArgumentError("bump threshold must be nonnegative"))
    return _bump_check(m, value)
end

export rotate_coordinates!, dihedral_scan, discern_chirality_from_3d_structure!

# Both user-facing selection forms become a native 0/1 mask. Validate everything
# before entering a mutating operation; no selection is retained by C++.
function _coordinate_selection(m::Molecule, atoms, selection, flag)
    isnothing(atoms) || isnothing(selection) ||
        throw(ArgumentError("specify atoms or selection, not both"))
    if !isnothing(atoms)
        atoms isa AbstractVector{<:Integer} || throw(ArgumentError("atoms must be an integer vector"))
        mask = zeros(Int32, natoms(m))
        for atom in _unique_atom_indices(m, atoms)
            mask[atom+1] = 1
        end
        return mask
    elseif !isnothing(selection)
        selection isa AbstractVector{<:Integer} || throw(ArgumentError("selection must be an integer mask"))
        length(selection) == natoms(m) || throw(DimensionMismatch("selection needs one entry per atom"))
        flag isa Integer || throw(ArgumentError("flag must be an integer"))
        return Int32[value == flag for value in selection]
    end
    return ones(Int32, natoms(m))
end

function _geometry_vector3(values::AbstractVector{<:Real}, description)
    length(values) == 3 || throw(DimensionMismatch("$description requires three components"))
    converted = Float64.(values)
    all(isfinite, converted) || throw(ArgumentError("$description must be finite"))
    return converted
end

"""
    rotate_coordinates!(m::Molecule, axis::AbstractVector{<:Real}, radians::Real;
                        atoms=nothing, selection=nothing, flag=1)

Rotate coordinates around an axis through the origin and return the molecule.
The axis is normalized automatically and must be finite and nonzero. The angle
is in radians, unlike dihedral_scan's degree increments. Uses native double
precision rotation with Float32 coordinate storage. Empty input is a no-op.

By default every atom moves. Supply zero-based `atoms=[0,2]` (duplicates ignored),
or a per-atom integer/Bool `selection` mask: entries equal to `flag` move.
The two selection forms are mutually exclusive. All indices, selection lengths,
axis/angle and existing coordinates are validated before mutation. A zero angle
or empty selection is a no-op. Atom IDs, views and stored chiral centres remain
unchanged; refresh geometric snapshots. Selecting part of a molecule can distort
bonds or invert its geometry without updating stored stereo.

For rotation around another point, translate that point to the origin, rotate,
then translate back, applying the same selection to each step.
"""
function rotate_coordinates!(m::Molecule, axis::AbstractVector{<:Real}, radians::Real;
                             atoms=nothing, selection=nothing, flag=1)
    direction = _geometry_vector3(axis, "axis")
    length_axis = hypot(direction...)
    length_axis > 0 && isfinite(length_axis) || throw(ArgumentError("axis must be nonzero with a finite norm"))
    direction ./= length_axis
    angle = Float64(radians)
    isfinite(angle) || throw(ArgumentError("rotation angle must be finite"))
    mask = _coordinate_selection(m, atoms, selection, flag)
    _finite_coordinates(m) || throw(ArgumentError("molecule coordinates must be finite"))
    (angle == 0 || !any(==(1), mask)) && return m
    _rotate_selected(m, mask, direction..., angle) != 0 || error("native rotation failed")
    return m
end

"""
    dihedral_scan(m::Molecule, a2::Integer, a3::Integer, degrees::Real; bump_check=0)

Return owned scan coordinates as a 3 by N by K Float32 array.
Conformer k is `coords[:,:,k]` and may be applied with `set_coordinates!`.
The starting coordinates are restored by the native scan and are not included
in its output. Native incremental rotations generate `floor(360/abs(degrees))-1`
candidates; the native routine returns no conformers if this is fewer than two.
The increment must satisfy `1 < abs(degrees) < 180`. Negative increments
are treated as positive, matching the native API. This is geometric sampling,
not energy minimisation or a check that rotating this bond is chemically sensible.

The distinct bonded zero-based endpoints must have a nonzero-length axis and
must not be in a ring. The a3 side rotates; both axis atoms stay fixed. A terminal
a3 therefore generates repeated starting coordinates. `bump_check` must be a
finite non-negative distance in native units. When positive, native checking
rejects close nonbonded pairs across the moving/fixed partition (axis atoms are
excluded); no survivors yields a 3 by N by 0 array. Invalid arguments raise
`ArgumentError` or `BoundsError` before mutation. Unlike Python, invalid degree
increments and ring bonds raise rather than returning an empty list. Coordinates
must be finite; output storage grows with atom and conformer counts.
"""
function dihedral_scan(m::Molecule, a2::Integer, a3::Integer, degrees::Real; bump_check::Real=0)
    from, to = _atom_index(m, a2), _atom_index(m, a3)
    _are_bonded(m, from, to) || throw(ArgumentError("scan endpoints must be distinct bonded atoms"))
    angle = abs(_coordinate_value(degrees))
    1 < angle < 180 || throw(ArgumentError("scan increment requires 1 < abs(degrees) < 180"))
    bump = _coordinate_value(bump_check)
    bump >= 0 || throw(ArgumentError("bump_check must be non-negative"))
    _finite_coordinates(m) || throw(ArgumentError("molecule coordinates must be finite"))
    axis_length = distance_between_atoms(m, from, to)
    isfinite(axis_length) && axis_length > 0 ||
        throw(ArgumentError("scan bond must have finite nonzero length"))
    isnothing(down_the_bond(m, from, to; include_endpoint=true)) &&
        throw(ArgumentError("cannot scan a ring bond"))
    return _dihedral_scan(m, from, to, angle, bump)
end

"""
    discern_chirality_from_3d_structure!(m::Molecule) -> Bool

Replace stored tetrahedral carbon chirality using native 3D perception.
Returns the native success flag, not a count or the molecule. Non-3D input
returns false without changing stored centres. For 3D input, existing centres
are removed first; failure may leave a partially perceived set. This is not
transactional and creates no hidden molecule copy. Refresh stereo-dependent
snapshots and embeddings afterwards; coordinates and atom IDs are unchanged.

The native method considers singly bonded carbon atoms with three or four
connections and distinct substituents, including implicit H where appropriate.
It does not perceive nitrogen chirality, assign CIP R/S or infer double-bond
stereo. Geometrically ambiguous/near-planar centres have no general tolerance
filter here; this is the existing native algorithm. All coordinates must be
finite and bonded atoms must be at least 0.001 units apart, otherwise
`ArgumentError` is raised before removing centres.
"""
function discern_chirality_from_3d_structure!(m::Molecule)
    _finite_coordinates(m) || throw(ArgumentError("molecule coordinates must be finite"))
    highest_coordinate_dimensionality(m) < 3 && return false
    _nondegenerate_geometry_bonds(m) ||
        throw(ArgumentError("chirality perception requires nondegenerate bonds"))
    return _discern_chirality_from_3d_structure(m)
end


"""
    distance_between_atoms(a::AtomView, b::AtomView) -> Float64

Return the geometric distance between two views in the same parent molecule.
Uses the existing native distance method and native coordinate units. Atoms may
be bonded, unbonded or in different components of that same molecule. The same
atom has distance zero. Views from different molecules raise `ArgumentError`,
including separately copied identical structures. Removed/out-of-range IDs raise
`BoundsError`. Reacquire views after structural edits; in-range reordered indices
cannot be detected as stale. This is spatial distance, not bond separation.
"""
distance_between_atoms(a::AtomView, b::AtomView) =
    distance_between_atoms(_shared_atom_view_parent(a,b), a.index, b.index)
