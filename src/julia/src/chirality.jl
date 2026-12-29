export number_chiral_centres, chiral_centres, chiral_centre_at_atom, atom_chiral_tags
export invert_chirality_on_atom!, remove_chiral_centre_at_atom!

const _ChiralAttachment = Union{Int,Symbol}
const _ChiralCentreSnapshot = NamedTuple{
    (:atom, :top_front, :top_back, :left_down, :right_down, :chirality_known,
     :complete, :implicit_hydrogens, :lone_pairs),
    Tuple{Int,_ChiralAttachment,_ChiralAttachment,_ChiralAttachment,_ChiralAttachment,
          Bool,Bool,Int,Int}}

function _chiral_attachment(value::Integer)
    value >= 0 && return Int(value)
    value == _chiral_implicit_hydrogen && return :implicit_hydrogen
    value == _chiral_lone_pair && return :lone_pair
    value == _chiral_unspecified && return :unspecified
    error("unrecognised native chiral attachment $value")
end

function _chiral_record(raw)
    attachments = ntuple(i -> _chiral_attachment(raw[i+1]), 4)
    return _ChiralCentreSnapshot((Int(raw[1]), attachments..., raw[6] != 0, raw[7] != 0,
        count(==(:implicit_hydrogen),attachments),count(==(:lone_pair),attachments)))
end

"""
    number_chiral_centres(m::Molecule) -> Int

Return the number of stored native chiral-centre objects.
Does not discover stereogenic atoms or assess whether stored centres are actually
chiral. Unknown/incomplete stored objects also count. Empty input returns zero.
"""
number_chiral_centres(m::Molecule) = Int(_number_chiral_centres(m))

"""
    chiral_centres(m::Molecule)

Return owned immutable records of all stored chiral centres.
Records follow native centre-list order, with fields atom, top_front, top_back,
left_down, right_down, chirality_known, complete, implicit_hydrogens and lone_pairs.
The four named attachments retain native ordering: zero-based atom IDs, or
:implicit_hydrogen, :lone_pair and :unspecified for non-atom attachments.
The last symbol represents an unfilled slot in an incomplete object. Counts cover
virtual attachments only; an explicit hydrogen remains an ordinary atom ID.

These are snapshots, not mutable native centre objects. They remain usable after
molecule destruction but must be refreshed after structural or chirality edits.
The ordering is not CIP R/S and does not describe double-bond stereo. This reads
stored data; it neither perceives chirality from coordinates nor validates actual
stereogenicity. Empty input returns a typed empty vector.
"""
function chiral_centres(m::Molecule)
    raw = _chiral_centres(m)
    return _ChiralCentreSnapshot[_chiral_record(@view raw[:,i]) for i in axes(raw,2)]
end

"""
    chiral_centre_at_atom(m::Molecule, atom::Integer)
    chiral_centre_at_atom(atom::AtomView)

Return an owned chiral-centre record, or nothing if no centre is stored there.
Uses the same record fields and attachment symbols as chiral_centres(m). The
atom identifier is zero-based; invalid IDs raise `BoundsError`.
"""
function chiral_centre_at_atom(m::Molecule, atom::Integer)
    raw = _chiral_centre_at_atom(m, _atom_index(m,atom))
    return isnothing(raw) ? nothing : _chiral_record(raw)
end
chiral_centre_at_atom(atom::AtomView) = chiral_centre_at_atom(atom.molecule,atom.index)

"""
    atom_chiral_tags(m::Molecule) -> Vector{Int}

Return owned native tetrahedral tags relative to atom adjacency order.
Entry i+1 describes zero-based atom i: 0 unspecified, 1 clockwise, 2
counterclockwise. Implicit hydrogen or lone-pair attachments come last in this
reference order. Unknown, incomplete or unsupported stored centres receive zero.
Tags are not CIP R/S and do not assess actual stereogenicity. They can change
when neighbours are reordered even if the enantiomer is unchanged. Recompute
after structural or chirality edits; empty input returns Int[].
"""
atom_chiral_tags(m::Molecule) = _atom_chiral_tags(m)

"""
    invert_chirality_on_atom!(m::Molecule, atom::Integer)
    invert_chirality_on_atom!(atom::AtomView)

Invert a stored complete chiral centre and return its parent molecule.
Invalid zero-based IDs raise `BoundsError`. Missing or incomplete centres raise
`ArgumentError`; no centre is created. Native attachment order is inverted and
its existing chirality_known flag is retained. SMILES/ranking caches are
invalidated through the native molecule API. Atom IDs and views remain valid;
refresh stereo-dependent embeddings, centre snapshots and tags. No CIP or
three-dimensional coordinate changes are performed.
"""
function invert_chirality_on_atom!(m::Molecule, atom::Integer)
    index = _atom_index(m,atom)
    _invert_chirality_on_atom(m,index) != 0 ||
        throw(ArgumentError("atom $atom does not have a complete stored chiral centre"))
    return m
end
invert_chirality_on_atom!(atom::AtomView) = invert_chirality_on_atom!(atom.molecule,atom.index)

"""
    remove_chiral_centre_at_atom!(m::Molecule, atom::Integer)
    remove_chiral_centre_at_atom!(atom::AtomView)

Remove a stored chiral centre and return its parent molecule.
A valid atom with no stored centre is a quiet no-op. Invalid zero-based IDs raise
`BoundsError`. Unlike Python's Boolean change status, this returns m for chaining.
Native hydrogen/cache updates apply; atom IDs and views remain valid, but stored
centre snapshots, tags and stereo-dependent embeddings must be refreshed. This
does not remove directional double-bond information or change coordinates.
"""
function remove_chiral_centre_at_atom!(m::Molecule, atom::Integer)
    _remove_chiral_centre_at_atom(m,_atom_index(m,atom))
    return m
end
remove_chiral_centre_at_atom!(atom::AtomView) = remove_chiral_centre_at_atom!(atom.molecule,atom.index)
