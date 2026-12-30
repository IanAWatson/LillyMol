export BondSnapshot, bond, is_single_bond, is_double_bond, is_triple_bond
export is_ring_bond, is_directional, involves, other_atom

"""
    BondSnapshot

Immutable owned bond data returned by bonds, bond and bond_between_atoms.
Fields are `a1`, `a2` (zero-based endpoints), `btype` (aromaticity-first symbol),
`kekule_type` (underlying :single/:double/:triple, or :unknown), `aromatic`
(Bool), `nrings` (native cached ring count), and `directional` (Bool).

The previous a1/a2/btype field access is preserved; snapshots are now immutable
Julia records rather than three-field named tuples. There is no native Bond
pointer or parent reference. Data survives mutation or collection of the parent,
but describes the graph at capture time. Recompute after edits or perception
settings change. Prefer capture functions over constructing records manually.

Ring perception is completed before capture. Native ring counts can include
non-SSSR rings and need not equal counts reconstructed from `rings(m)`; they
are not counts of every possible cycle. Aromatic bonds can simultaneously have
a single or double underlying Kekule order. Directional denotes native slash
up/down flags, not wedge bonds or an inferred E/Z assignment.
"""
struct BondSnapshot
    a1::Int
    a2::Int
    btype::Symbol
    kekule_type::Symbol
    aromatic::Bool
    nrings::Int
    directional::Bool
end

function _bond_record(raw)
    return BondSnapshot(Int(raw[1]),Int(raw[2]),_bond_symbols[raw[3]+1],
                        _bond_symbols[raw[4]+1],raw[5] != 0,Int(raw[6]),raw[7] != 0)
end

"""
    bond(m::Molecule, index::Integer) -> BondSnapshot

Return an owned snapshot at a zero-based native bond-list index.
`bond(m,0)` corresponds to `bonds(m)[1]`; Julia vector positions remain one-based.
Completes ring/aromaticity perception before capture. Invalid indices raise
`BoundsError`, including for bondless molecules; Bool is rejected. This is not
an assigned native Bond.bond_number, which is separate internal bookkeeping.
"""
function bond(m::Molecule, index::Integer)
    index isa Bool && throw(ArgumentError("bond index must not be Bool"))
    0 <= index < nedges(m) || throw(BoundsError(m,index))
    return _bond_record(_bond_snapshot(m,Int32(index)))
end

"""
    is_single_bond(b::BondSnapshot) -> Bool

Return whether a captured bond has underlying native single-bond order.
Can be true for an aromatic bond. This examines `kekule_type`, not the
aromaticity-first `btype` symbol, without consulting the original molecule.
"""
is_single_bond(b::BondSnapshot) = b.kekule_type === :single

"""
    is_double_bond(b::BondSnapshot) -> Bool

Return whether a captured bond has underlying native double-bond order.
Can be true for an aromatic bond. This is a stored Kekule assignment, not a
fractional aromatic bond order or a canonical choice across atom permutations.
"""
is_double_bond(b::BondSnapshot) = b.kekule_type === :double

"""
    is_triple_bond(b::BondSnapshot) -> Bool

Return whether a captured bond has underlying native triple-bond order.
Uses owned snapshot data, with no native call or live molecule access.
"""
is_triple_bond(b::BondSnapshot) = b.kekule_type === :triple

"""
    is_aromatic(b::BondSnapshot) -> Bool

Return the aromatic flag captured under the native LillyMol aromaticity model.
This is independent of the underlying single/double Kekule order. Perception
was completed on capture; later edits/settings changes do not update a snapshot.
"""
is_aromatic(b::BondSnapshot) = b.aromatic

"""
    nrings(b::BondSnapshot) -> Int

Return the captured native bond ring-membership count.
Includes native non-SSSR contributions where present, rather than necessarily
counting only the rings returned by `rings(m)`. For example, cubane bonds can
all have count two despite a five-ring SSSR list. Not every possible cycle is
counted. Perception/model choices apply; the value is fixed at capture time.
"""
nrings(b::BondSnapshot) = b.nrings

"""
    is_ring_bond(b::BondSnapshot) -> Bool

Return whether the captured bond belongs to a ring, from its native ring count.
This tests the bond itself, not whether both endpoints are ring atoms: a
biphenyl-like link is not a ring bond. Uses owned snapshot data only.
"""
is_ring_bond(b::BondSnapshot) = b.nrings > 0

"""
    is_directional(b::BondSnapshot) -> Bool

Return whether native slash up/down directional flags were set at capture.
This is not an E/Z assignment, a wedge-bond test or a validity assessment of
stereochemical information. Later molecule edits do not update this flag.
"""
is_directional(b::BondSnapshot) = b.directional

"""
    involves(b::BondSnapshot, atom::Integer) -> Bool
    atom in b

Return whether a zero-based atom identifier equals either captured endpoint.
IDs outside the endpoints, including negative/large integers, return false.
Bool is rejected with `ArgumentError`. No parent molecule is needed, so this
cannot validate IDs against the current atom count of an edited molecule.
"""
function involves(b::BondSnapshot, atom::Integer)
    atom isa Bool && throw(ArgumentError("atom identifier must not be Bool"))
    return atom == b.a1 || atom == b.a2
end
"""
    in(atom::Integer, b::BondSnapshot) -> Bool

Test captured bond endpoint membership, equivalent to involves(b, atom).
No molecule access is needed. Non-endpoint integer IDs return false; Bool is
rejected with ArgumentError. This does not search the values of record fields.
"""
Base.in(atom::Integer, b::BondSnapshot) = involves(b,atom)

"""
    other_atom(b::BondSnapshot, atom::Integer) -> Int
    other_atom(m::Molecule, atom::Integer, connection::Integer) -> Int
    other_atom(atom::AtomView, connection::Integer) -> Int

Return the opposite bond endpoint, or a neighbour by zero-based connection index.
Snapshot input requires atom to be an endpoint; otherwise raises `ArgumentError`.
The snapshot needs no live parent. Molecule/AtomView input checks atom and native
connection indices, raising `BoundsError` when invalid. Connection order is the
same as `connections(m,atom)`; it is not a global bond-list index. Connection
indices and snapshot atom IDs cannot be Bool. Results are zero-based atom IDs.
"""
function other_atom(b::BondSnapshot, atom::Integer)
    involves(b,atom) || throw(ArgumentError("atom is not an endpoint of this bond"))
    return atom == b.a1 ? b.a2 : b.a1
end
function other_atom(m::Molecule, atom::Integer, connection::Integer)
    index = _atom_index(m,atom)
    connection isa Bool && throw(ArgumentError("connection index must not be Bool"))
    0 <= connection < ncon(m,atom) || throw(BoundsError(m,connection))
    return Int(_other_atom(m,index,Int32(connection)))
end
other_atom(atom::AtomView, connection::Integer) = other_atom(atom.molecule,atom.index,connection)
