export are_bonded, bond_between_atoms, bonds_between, atoms_on_shortest_path
export all_atoms_between, longest_path, most_distant_pair, topological_distance_matrix

"""
    are_bonded(m::Molecule, a1::Integer, a2::Integer) -> Bool

Return whether two zero-based atoms are directly bonded.
An atom is not bonded to itself. Invalid identifiers raise `BoundsError`.
"""
are_bonded(m::Molecule, a1::Integer, a2::Integer) =
    _are_bonded(m, _atom_index(m, a1), _atom_index(m, a2))

"""
    bond_between_atoms(m::Molecule, a1::Integer, a2::Integer)

Return an owned bond snapshot, or nothing for an unbonded pair.
The BondSnapshot record has the same fields as `bonds(m)`; endpoints follow
native bond orientation, not argument order. Ring/aromaticity perception is
completed before capture. See `BondSnapshot` for the full owned data.
Unlike Python's borrowed Bond, this snapshot survives edits but describes the old
graph. Invalid zero-based atom identifiers raise `BoundsError`.
"""
function bond_between_atoms(m::Molecule, a1::Integer, a2::Integer)
    raw = _bond_between_atoms(m, _atom_index(m, a1), _atom_index(m, a2))
    isempty(raw) && return nothing
    return _bond_record(raw)
end

"""
    bonds_between(m::Molecule, a1::Integer, a2::Integer) -> Integer

Return the shortest bond distance between two zero-based atoms.
Returns zero for identical atoms and -1 for different connected components.
Invalid identifiers raise `BoundsError`. May populate the native distance cache.
"""
bonds_between(m::Molecule, a1::Integer, a2::Integer) =
    _bonds_between(m, _atom_index(m, a1), _atom_index(m, a2))

function _path_atoms_checked(m::Molecule, a1::Integer, a2::Integer, all::Bool)
    result = _path_atoms(m, _atom_index(m, a1), _atom_index(m, a2), all)
    return isempty(result) ? nothing : result
end

"""
    atoms_on_shortest_path(m::Molecule, a1::Integer, a2::Integer)

Return owned internal atoms of one shortest path, excluding both endpoints.
Returns zero-based IDs ordered from a1 towards a2. Ties follow native connection
order and need not be canonical. Returns `nothing` for identical, directly bonded
or disconnected endpoints, matching Python's empty-result convention. Invalid
identifiers raise `BoundsError`.
"""
atoms_on_shortest_path(m::Molecule, a1::Integer, a2::Integer) =
    _path_atoms_checked(m, a1, a2, false)

"""
    all_atoms_between(m::Molecule, a1::Integer, a2::Integer)

Return the union of internal atoms on all shortest paths, excluding endpoints.
The owned zero-based IDs follow native breadth-first discovery order; this is
not a single ordered path. Returns `nothing` when there are no internal atoms
(including disconnected endpoints). Invalid identifiers raise `BoundsError`.
"""
all_atoms_between(m::Molecule, a1::Integer, a2::Integer) =
    _path_atoms_checked(m, a1, a2, true)

"""
    longest_path(m::Molecule) -> Integer

Return the largest finite shortest-path distance within any component.
This is the graph diameter, not the longest simple path. Returns zero for empty
molecules or isolated atoms. Uses native distance calculations and ignores pairs
in different components; work can be quadratic in atom count.
"""
longest_path(m::Molecule) = _graph_diameter(m)[1]

"""
    most_distant_pair(m::Molecule)

Return the first zero-based atom pair with maximum finite bond distance.
Ties use input atom order with a1 < a2. Returns `nothing` if there is no connected
pair of distinct atoms; Python returns (-1, -1) in that case. Disconnected pairs
are excluded. Can require quadratic work and native distance-cache storage.
"""
function most_distant_pair(m::Molecule)
    _, a1, a2 = _graph_diameter(m)
    return a1 < 0 ? nothing : (Int(a1), Int(a2))
end

"""
    topological_distance_matrix(m::Molecule) -> Matrix{Int}

Return an owned matrix of shortest bond distances between all atoms.
Entry [i+1, j+1] describes zero-based atoms i and j. The diagonal is zero and
unconnected pairs are -1. An empty molecule gives a 0 by 0 matrix. Storage and
output work are quadratic in atom count. This returns data; Python's
`compute_distance_matrix()` only populates the internal cache.
"""
topological_distance_matrix(m::Molecule) = _topological_distance_matrix(m)


export atoms_by_radius, down_the_bond

"""
    atoms_by_radius(m::Molecule, starting_atoms::AbstractVector{<:Integer}, max_radius::Integer)

Return owned atom shells by minimum bond distance from the starting set.
The result is `Vector{Vector{Int}}`: `shells[r+1]` contains zero-based atom IDs
at distance r. Radius zero contains the unique starting atoms. Every shell is
sorted by atom ID, including radius zero; ordering within a shell can differ
from Python's discovery order. The vector always contains `max_radius+1` shells,
including trailing empty shells. Disconnected components without a seed are
excluded; empty seeds yield all-empty shells, even for an empty molecule.

`max_radius` must be a non-negative Int32-sized integer (not Bool); invalid atom
IDs raise `BoundsError`. Duplicates in the starting set are ignored. Traversal
runs in C++ without populating the all-pairs distance cache. Large radii allocate
many empty vectors, so request only the shells needed. Snapshots survive edits,
but their atom IDs describe the molecule before editing.

```julia
shells = atoms_by_radius(MolFromSmiles("CCCCC"), [2], 3)
# [[2], [1, 3], [0, 4], Int[]]
region = reduce(vcat, shells)  # all atoms within the requested radius
```
"""
function atoms_by_radius(m::Molecule, starting_atoms::AbstractVector{<:Integer}, max_radius::Integer)
    !(max_radius isa Bool) && 0 <= max_radius <= typemax(Int32) ||
        throw(ArgumentError("max_radius must be a non-negative Int32-sized integer"))
    seeds = _unique_atom_indices(m, starting_atoms)
    distances = _atoms_by_radius(m, seeds, Int32(max_radius))
    shells = [Int[] for _ in 0:Int(max_radius)]
    for (index, distance) in enumerate(distances)
        distance < 0 && continue
        push!(shells[distance+1], index-1)
    end
    return shells
end

"""
    down_the_bond(m::Molecule, from::Integer, to::Integer; include_endpoint=false)

Return owned atoms reached on the destination side of a directed bond.
Conceptually remove the from-to bond and collect the component containing `to`.
The source is always excluded. By default the destination is also excluded,
matching Python; `include_endpoint=true` includes it. IDs are zero-based and
sorted by atom number. A terminal destination gives `Int[]` by default.

Return `nothing` if the bond belongs to a ring, because there is another route
back to the source. Rings entirely on the destination side are allowed. Other
connected components are excluded. Identical or unbonded endpoints raise
`ArgumentError`; invalid IDs raise `BoundsError`. The molecule is not modified.
Native traversal does not need ring perception or an all-pairs distance matrix.
The returned snapshot survives editing, but refers to the old atom numbering.

```julia
m = MolFromSmiles("CCO")
down_the_bond(m, 0, 1)                         # [2]
down_the_bond(m, 0, 1; include_endpoint=true)  # [1, 2]
```
"""
function down_the_bond(m::Molecule, from::Integer, to::Integer; include_endpoint::Bool=false)
    a1, a2 = _atom_index(m, from), _atom_index(m, to)
    _are_bonded(m, a1, a2) || throw(ArgumentError("from and to must be distinct bonded atoms"))
    return _down_the_bond(m, a1, a2, include_endpoint)
end


"""
    are_bonded(a::AtomView, b::AtomView) -> Bool

Return whether two views in the same parent molecule are directly bonded.
Views from different native molecules raise `ArgumentError`, even if their
structures are identical. An atom is not bonded to itself. Removed/out-of-range
atom IDs raise `BoundsError`. As with all AtomViews, reordering/rebuilding the
parent invalidates views even when their indices still happen to be in range.
"""
are_bonded(a::AtomView, b::AtomView) =
    are_bonded(_shared_atom_view_parent(a,b), a.index, b.index)
