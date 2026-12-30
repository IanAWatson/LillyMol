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
