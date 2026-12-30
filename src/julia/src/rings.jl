export nrings, rings, ring_membership, ring_bond_count, ring_bond_counts
export is_ring_atom, in_ring_of_given_size, is_spiro_fused, spiro_atoms
export ring_systems, label_atoms_by_ring_system, number_ring_systems

const _RingSnapshot = NamedTuple{(:atoms, :aromatic, :fused_neighbours, :strongly_fused_neighbours, :max_shared_bonds),
    Tuple{Vector{Int},Bool,Vector{Int},Int,Int}}

function _ring_records(payload)
    isnothing(payload) && error("Native ring fusion neighbour was absent from the ring snapshot")
    atoms, aromatic, neighbours, strong, shared = payload
    return _RingSnapshot[(atoms=atoms[i], aromatic=aromatic[i] != 0,
        fused_neighbours=neighbours[i], strongly_fused_neighbours=Int(strong[i]),
        max_shared_bonds=Int(shared[i])) for i in eachindex(atoms)]
end
_ring_input(molecules) = molecules isa Vector ? molecules : collect(molecules)

"""
    nrings(molecule::Molecule) -> Integer
    nrings(molecule::Molecule, atom::Integer) -> Integer

Return the native ring count for a molecule or zero-based atom.
The molecular count uses native cache/Euler behaviour; atom membership uses the
perceived ring basis. Counts and ring sets follow LillyMol's current SSSR/ESSR
settings, not an enumeration of every possible cycle. Invalid atoms raise BoundsError.
"""
nrings(molecule::Molecule) = Int(_nrings(molecule))
nrings(molecule::Molecule, atom::Integer) = Int(_atom_nrings(molecule, _atom_index(molecule, atom)))

"""
    rings(molecule::Molecule)
    rings(molecules::AbstractVector{<:Molecule})

Return owned snapshots of the native perceived rings and their fusion relationships.
Each record has `atoms` (zero-based IDs in cyclic order), `aromatic` (Bool),
`fused_neighbours` (one-based positions in this returned ring list),
`strongly_fused_neighbours` (a count) and `max_shared_bonds`. Ring size is
`length(record.atoms)`. A spiro connection alone is not a bond fusion.

Aromaticity is computed before reading flags. These are ordinary Julia records
and arrays, not borrowed Ring objects; they survive edits, cache invalidation,
and collection of the molecule. After an edit they describe the old graph, so
recompute when current properties are required. Ring order, basis and fusion
counts can depend on atom order and SSSR choices, especially in cage systems.
The bulk form returns one snapshot list per molecule in one native call.
"""
rings(molecule::Molecule) = _ring_records(_ring_snapshots(molecule))
function rings(molecules::AbstractVector{<:Molecule})
    payload = _rings_many(_ring_input(molecules), Int32(0), false)
    isnothing(payload) && error("Native ring snapshot failed")
    return Vector{_RingSnapshot}[_ring_records(row) for row in payload]
end

"""
    ring_membership(molecule::Molecule) -> Vector{Int}
    ring_membership(molecules::AbstractVector{<:Molecule}) -> Vector{Vector{Int}}

Return owned per-atom counts of membership in the native perceived ring basis.
Entry `atom+1` corresponds to zero-based atom `atom`; zero means non-ring.
SSSR membership counts can depend on the basis, unlike cyclic bond membership.
Bulk input is processed inside C++ without copying molecules across the boundary.
"""
ring_membership(molecule::Molecule) = _ring_membership(molecule)
ring_membership(molecules::AbstractVector{<:Molecule}) = _rings_many(_ring_input(molecules), Int32(1), false)

"""
    ring_bond_count(molecule::Molecule, atom::Integer) -> Integer

Return the number of cyclic bonds incident on a zero-based atom.
Invalid atom identifiers raise BoundsError. This differs from counting the
number of selected SSSR rings that contain the atom.
"""
ring_bond_count(molecule::Molecule, atom::Integer) = Int(_ring_bond_count(molecule, _atom_index(molecule, atom)))

"""
    ring_bond_counts(molecule::Molecule) -> Vector{Int}

Return an owned vector of cyclic bond counts for all atoms in one native call.
Entry `atom+1` corresponds to zero-based atom `atom`. Empty molecules return an
empty vector and acyclic atoms have zero counts.
"""
ring_bond_counts(molecule::Molecule) = _ring_bond_counts(molecule)

"""
    is_ring_atom(molecule::Molecule, atom::Integer) -> Bool

Return whether a zero-based atom belongs to any ring.
Invalid atom identifiers raise BoundsError. Ring perception is performed as needed.
"""
is_ring_atom(molecule::Molecule, atom::Integer) = _is_ring_atom(molecule, _atom_index(molecule, atom))

"""
    in_ring_of_given_size(molecule::Molecule, atom::Integer, size::Integer) -> Bool

Return whether a zero-based atom belongs to a perceived ring of the requested size.
The size must be an integer from 3 through typemax(Int32), excluding Bool.
This tests the native selected ring basis, not every possible molecular cycle.
"""
function in_ring_of_given_size(molecule::Molecule, atom::Integer, size)
    size isa Integer && !(size isa Bool) && 3 <= size <= typemax(Int32) ||
        throw(ArgumentError("ring size must be an integer in 3:typemax(Int32)"))
    return _in_ring_size(molecule, _atom_index(molecule, atom), Int32(size))
end

"""
    is_spiro_fused(molecule::Molecule, atom::Integer) -> Bool

Return the native spiro-fusion classification of a zero-based atom.
Invalid atom identifiers raise BoundsError. This follows native ring perception;
it does not classify every possible overlap between arbitrary graph cycles.
"""
is_spiro_fused(molecule::Molecule, atom::Integer) = _is_spiro_fused(molecule, _atom_index(molecule, atom))

"""
    spiro_atoms(molecule::Molecule) -> Vector{Int}

Return owned zero-based identifiers of native spiro-fused atoms in one native call.
Identifiers are in increasing atom order. Empty and acyclic molecules give no entries.
"""
spiro_atoms(molecule::Molecule) = _spiro_atoms(molecule)

"""
    ring_systems(molecule::Molecule; include_spiro=false) -> Vector{Vector{Int}}

Return owned atom groups for ring systems with explicit treatment of spiro fusions.
False groups native bond-fused rings, keeping spiro-connected systems separate:
the shared spiro atom appears in both groups. True uses native labelling that
joins systems across spiro atoms. Non-ring atoms are excluded, including chains
joining different rings. Atom IDs are zero-based and sorted within each group;
group positions are one-based and follow native ring discovery, not canonical order.
Ring systems and their underlying ring basis should be recomputed after edits.
"""
ring_systems(molecule::Molecule; include_spiro::Bool=false) = _ring_systems(molecule, include_spiro)

"""
    label_atoms_by_ring_system(molecule::Molecule; include_spiro=false) -> Vector{Int}
    label_atoms_by_ring_system(molecules::AbstractVector{<:Molecule}; include_spiro=false)

Return owned native ring-system labels for every atom, with zero for non-ring atoms.
Positive labels start at one. Entry `atom+1` describes zero-based atom `atom`.
True spans spiro fusions. With false a shared spiro atom receives only one of its
systems' labels, depending on native ring order: a scalar cannot represent both.
Use `ring_systems` to preserve overlapping membership when keeping spiro systems
separate. Labels are not canonical identifiers. The bulk form uses one native call.
"""
label_atoms_by_ring_system(molecule::Molecule; include_spiro::Bool=false) = _ring_labels(molecule, include_spiro)
label_atoms_by_ring_system(molecules::AbstractVector{<:Molecule}; include_spiro::Bool=false) =
    _rings_many(_ring_input(molecules), Int32(2), include_spiro)

"""
    number_ring_systems(molecule::Molecule; include_spiro=false) -> Integer

Return the number of ring-system groups under the requested spiro policy.
Matches `length(ring_systems(molecule; include_spiro))`; non-ring fragments do not
contribute. False keeps spiro systems separate and true joins them.
"""
number_ring_systems(molecule::Molecule; include_spiro::Bool=false) = Int(_ring_system_count(molecule, include_spiro))

export aromatic_atom_count, aromatic_ring_count, largest_ring_size, in_same_ring, in_same_ring_system

"""
    aromatic_atom_count(m::Molecule) -> Int

Return the number of aromatic atoms under the native LillyMol aromaticity model.
Perception is performed as needed. Includes all components, with zero for empty
or acyclic molecules. Connectivity and atom ordering are unchanged.
"""
aromatic_atom_count(m::Molecule) = Int(_aromatic_atom_count(m))

"""
    aromatic_ring_count(m::Molecule) -> Int

Return the number of aromatic rings in the native perceived ring basis.
Aromaticity is computed as needed. Returns zero for empty or acyclic molecules.
This is not an enumeration of every aromatic cycle: SSSR/ESSR choices can affect
ring counts in fused and cage systems. No molecular edits are performed.
"""
aromatic_ring_count(m::Molecule) = Int(_aromatic_ring_count(m))

"""
    largest_ring_size(m::Molecule) -> Int

Return the largest ring size in the native perceived ring basis, or zero if acyclic.
Empty molecules return zero. This does not search for the longest possible cycle;
SSSR/ESSR choices apply, including for fused and cage systems.
"""
largest_ring_size(m::Molecule) = Int(_largest_ring_size(m))

"""
    in_same_ring(m::Molecule, a1::Integer, a2::Integer) -> Bool

Return whether both zero-based atoms belong to a common perceived ring.
Uses the native selected ring basis, not every possible cycle. Identical atoms
return their ring membership. Invalid identifiers raise `BoundsError`. A chain
atom never shares a ring, including with itself.
"""
function in_same_ring(m::Molecule, a1::Integer, a2::Integer)
    first,second = _atom_index(m,a1),_atom_index(m,a2)
    first == second && return is_ring_atom(m,a1)
    return _in_same_ring(m,first,second)
end

"""
    in_same_ring_system(m::Molecule, a1::Integer, a2::Integer) -> Bool

Return whether both zero-based atoms belong to a common bond-fused ring system.
Spiro-only connections and chain links do not merge systems. A shared spiro atom
can belong to either adjoining system: this tests membership rather than equality
of scalar ring-system labels. Identical atoms return their ring membership.
Invalid identifiers raise `BoundsError`. Native ring-basis choices apply.
For spiro-spanning groups use `ring_systems(m; include_spiro=true)` instead.
"""
function in_same_ring_system(m::Molecule, a1::Integer, a2::Integer)
    first,second = _atom_index(m,a1),_atom_index(m,a2)
    first == second && return is_ring_atom(m,a1)
    return _in_same_ring_system(m,first,second)
end
