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

export ring, non_sssr_ring, non_sssr_rings, number_non_sssr_rings
export fused_system_identifier, fused_system_size, ring_info

function _native_ring_index(index::Integer, count::Integer)
    index isa Bool && throw(ArgumentError("ring index must be an integer, not Bool"))
    0 <= index < count || throw(BoundsError(0:count-1, index))
    return Int32(index)
end

"""
    ring(m::Molecule, index::Integer)

Return an owned snapshot of one native SSSR ring using a zero-based index.
The fields match `rings(m)[index+1]`. Fused-neighbour positions remain one-based
positions in the complete `rings(m)` list, even though only one ring is returned.
Invalid indices raise `BoundsError`; Bool is rejected. Native perception and
aromaticity are populated as needed. Atom IDs and ring selection depend on the
current graph and native ring basis. The snapshot survives edits and collection
of its source molecule, but then describes the old graph.
"""
ring(m::Molecule, index::Integer) =
    only(_ring_records(_ring_snapshot(m, _native_ring_index(index, nrings(m)))))

"""
    number_non_sssr_rings(m::Molecule) -> Int

Return the number of additional non-SSSR rings retained by native perception.
This is Python's count-returning `non_sssr_rings()`. Julia's `non_sssr_rings(m)`
returns the actual snapshots instead. The additional set is not an enumeration
of every graph cycle and can depend on atom order and native ring settings.
Empty and acyclic molecules return zero.
"""
number_non_sssr_rings(m::Molecule) = Int(_number_non_sssr_rings(m))

const _NonSSSRRingSnapshot = NamedTuple{(:atoms, :bond_numbers, :aromatic, :aromaticity_known),
    Tuple{Vector{Int},Vector{Int},Bool,Bool}}
function _non_sssr_records(payload)
    atoms, bonds, aromatic, known = payload
    return _NonSSSRRingSnapshot[(atoms=atoms[i], bond_numbers=bonds[i],
        aromatic=aromatic[i] != 0, aromaticity_known=known[i] != 0) for i in eachindex(atoms)]
end

"""
    non_sssr_rings(m::Molecule)

Return owned snapshots of additional rings retained outside the native SSSR set.
Each record has cyclic zero-based `atoms`, corresponding zero-based bond-list
`bond_numbers`, `aromatic` and `aromaticity_known`. These records deliberately
omit SSSR fusion metadata, which is not maintained equivalently for extra rings.
An unknown aromaticity flag must not be interpreted as nonaromatic: inspect
`aromaticity_known`. Native aromaticity perception is requested first, without
inventing classifications from the individual atoms or bonds.

This is not every possible cycle, nor a larger independent ring basis. Ring
choice and order can depend on atom ordering/settings. Empty input gives an
empty vector. Snapshots own all their arrays and survive molecule edits or GC;
recapture them to describe the current graph. Julia returns records here;
Python's method of this name returns a count (`number_non_sssr_rings` in Julia).
"""
non_sssr_rings(m::Molecule) = _non_sssr_records(_non_sssr_snapshots(m, Int32(-1)))

"""
    non_sssr_ring(m::Molecule, index::Integer)

Return one owned non-SSSR ring snapshot using a zero-based index.
Fields match `non_sssr_rings(m)[index+1]`; see that function for aromaticity and
ring-basis limitations. Invalid indices raise `BoundsError`; Bool is rejected.
The native molecule and its caches are not copied.
"""
non_sssr_ring(m::Molecule, index::Integer) = only(_non_sssr_records(
    _non_sssr_snapshots(m, _native_ring_index(index, number_non_sssr_rings(m)))))

"""
    fused_system_identifier(m::Molecule, atom::Integer) -> Int
    fused_system_identifier(m::Molecule) -> Vector{Int}
    fused_system_identifier(atom::AtomView) -> Int

Return the native bond-fused system identifier for an atom, or -1 for non-ring atoms.
The no-atom form returns an owned vector in atom order. IDs are opaque native
labels, not positions in `ring_systems(m)` and not canonical structural keys.
Spiro-only connections do not merge systems, but a shared spiro atom can have
only one scalar ID: native ring order selects one of its systems. Use
`ring_systems(m)` when overlapping memberships must be retained. Invalid atom
IDs raise `BoundsError`. Recompute after structural edits.
"""
fused_system_identifier(m::Molecule, atom::Integer) = Int(_fused_system_identifier(m, _atom_index(m, atom)))
fused_system_identifier(m::Molecule) = _fused_system_values(m, false)
fused_system_identifier(a::AtomView) = fused_system_identifier(a.molecule, a.index)

"""
    fused_system_size(m::Molecule, atom::Integer) -> Int
    fused_system_size(m::Molecule) -> Vector{Int}
    fused_system_size(atom::AtomView) -> Int

Return the number of native SSSR rings in the atom's selected bond-fused system.
Zero means non-ring; an isolated ring has size one. This counts rings, not atoms,
and excludes non-SSSR extras. A shared spiro atom selects one system according
to native ring order; it does not sum both systems. The no-atom form returns an
owned vector. Invalid atom IDs raise `BoundsError`. Native SSSR choices apply,
especially in bridged/cage systems; IDs, sizes and snapshots can change on edits.
"""
fused_system_size(m::Molecule, atom::Integer) = Int(_fused_system_size(m, _atom_index(m, atom)))
fused_system_size(m::Molecule) = _fused_system_values(m, true)
fused_system_size(a::AtomView) = fused_system_size(a.molecule, a.index)

"""
    ring_info(m::Molecule)

Return an owned SSSR summary with rings and atom/bond membership arrays.
The named fields are `rings` (the existing owned ring records), `bond_rings`
(cyclic zero-based bond-list IDs for each SSSR ring), `atom_membership` (per-atom
SSSR membership counts) and `bond_membership` (per-bond SSSR membership counts).
Julia vectors and ring-neighbour positions are one-based; stored atom and bond
IDs are zero-based. Membership arrays include zero entries for acyclic atoms and
bonds. All fields describe the same perceived ring basis captured in one native
call. Native sequential bond numbers are refreshed once to match current bond-list
positions; this changes derived bookkeeping, not chemistry. No hidden molecule
copy or borrowed Ring/RingInfo pointer is retained.

This replaces Python's `ring_info()`/`GetRingInfo()` views without a second Julia
alias. Use `length(info.rings)` for the ring count and `info.rings[i].atoms` for
atom rings. `bond_membership` counts this SSSR set explicitly; it can differ from
a native bond's nrings when non-SSSR rings contribute (for example in cubane).
Extra rings are available separately through `non_sssr_rings`. Snapshot arrays
survive mutation/GC but refer to the graph and numbering at capture time.
"""
function ring_info(m::Molecule)
    records, bonds, atom_counts, bond_counts = _ring_info(m)
    return (rings=_ring_records(records), bond_rings=bonds,
            atom_membership=atom_counts, bond_membership=bond_counts)
end
