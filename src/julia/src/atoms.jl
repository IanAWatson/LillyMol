export formal_charge, isotope, is_aromatic, implicit_hydrogens, explicit_hydrogens, hcount
export ncon, nedges, connections, bonds, bond_type_between_atoms
export set_isotope!, set_isotopes!, set_formal_charge!

function _atom_index(m::Molecule, atom::Integer)
    0 <= atom < natoms(m) || throw(BoundsError(m, atom))
    return Int32(atom)
end

"""
    formal_charge(m::Molecule, atom::Integer) -> Integer

Return the formal charge of a zero-based atom.
Invalid identifiers raise `BoundsError`.
"""
formal_charge(m::Molecule, atom::Integer) = _formal_charge(m, _atom_index(m, atom))

"""
    isotope(m::Molecule, atom::Integer) -> UInt32

Return the isotope label of a zero-based atom, or zero if unlabelled.
Invalid identifiers raise `BoundsError`.
"""
isotope(m::Molecule, atom::Integer) = _isotope(m, _atom_index(m, atom))

"""
    is_aromatic(m::Molecule, atom::Integer) -> Bool

Return whether a zero-based atom is aromatic under the current LillyMol model.
Aromaticity is perceived when needed. Invalid identifiers raise `BoundsError`.
"""
is_aromatic(m::Molecule, atom::Integer) = _is_aromatic(m, _atom_index(m, atom))

"""
    implicit_hydrogens(m::Molecule, atom::Integer) -> Integer

Return the implicit hydrogen count of a zero-based atom.
Invalid identifiers raise `BoundsError`.
"""
implicit_hydrogens(m::Molecule, atom::Integer) = _implicit_hydrogens(m, _atom_index(m, atom))

"""
    explicit_hydrogens(m::Molecule, atom::Integer) -> Integer

Return the number of explicit hydrogen atoms bonded to a zero-based atom.
Invalid identifiers raise `BoundsError`.
"""
explicit_hydrogens(m::Molecule, atom::Integer) = _explicit_hydrogens(m, _atom_index(m, atom))

"""
    hcount(m::Molecule, atom::Integer) -> Integer

Return the sum of implicit and explicit bonded hydrogens for a zero-based atom.
Invalid identifiers raise `BoundsError`.
"""
hcount(m::Molecule, atom::Integer) = _hcount(m, _atom_index(m, atom))

"""
    ncon(m::Molecule, atom::Integer) -> Integer

Return the number of bonds incident to a zero-based atom.
This counts connections, not the sum of bond orders. Invalid identifiers raise `BoundsError`.
"""
ncon(m::Molecule, atom::Integer) = _ncon(m, _atom_index(m, atom))

"""
    nedges(m::Molecule) -> Integer

Return the number of bonds in the molecule.
"""
nedges(m::Molecule) = _nedges(m)

"""
    connections(m::Molecule, atom::Integer) -> Vector{Int}

Return owned zero-based identifiers of the neighbours of an atom.
The vector is one-based and is a snapshot, not a view into the molecule.
Invalid atom identifiers raise `BoundsError`.
"""
connections(m::Molecule, atom::Integer) = _connections(m, _atom_index(m, atom))

const _bond_symbols = (:unknown, :single, :double, :triple, :aromatic)

"""
    bond_type_between_atoms(m::Molecule, a1::Integer, a2::Integer)

Return a bond-type symbol for two zero-based atoms, or nothing if unbonded.
Symbols are `:single`, `:double`, `:triple`, `:aromatic`, or `:unknown` for an
unrecognised native bond type. Aromaticity takes precedence over Kekule order.
Invalid atom identifiers raise `BoundsError`.
"""
function bond_type_between_atoms(m::Molecule, a1::Integer, a2::Integer)
    i, j = _atom_index(m, a1), _atom_index(m, a2)
    i == j && return nothing
    code = _bond_type(m, i, j)
    return code < 0 ? nothing : _bond_symbols[code + 1]
end

"""
    bonds(m::Molecule)

Return owned BondSnapshot records with endpoints, bond orders and perception flags.
Entries follow native bond-list order. The vector is one-based, endpoints are
zero-based, and `btype` uses the symbols from [`bond_type_between_atoms`](@ref).
Each undirected bond occurs once. Recompute snapshots after molecular edits.
Existing a1/a2/btype field access is preserved; these are now immutable records
rather than three-field named tuples. Ring/aromaticity perception is completed
before capture. See `BondSnapshot` for native ring-count and Kekule conventions.
Python exposes borrowed Bond objects instead.
"""
function bonds(m::Molecule)
    raw = _bonds(m)::Matrix{Int}
    return BondSnapshot[_bond_record(view(raw,:,i)) for i in axes(raw,2)]
end

function _isotope_value(label)
    label isa Integer && !(label isa Bool) && 0 <= label <= typemax(UInt32) ||
        throw(ArgumentError("isotope must be an integer in 0:typemax(UInt32)"))
    return UInt32(label)
end

"""
    set_isotope!(m::Molecule, atom::Integer, label::Integer)

Set an isotope label on a zero-based atom and return the molecule.
Zero removes the label. The label must fit UInt32. Invalid labels raise
`ArgumentError`; invalid atom identifiers raise `BoundsError`.
"""
function set_isotope!(m::Molecule, atom::Integer, label)
    index = _atom_index(m, atom)
    value = _isotope_value(label)
    _set_isotope(m, index, value)
    return m
end

"""
    set_isotopes!(m::Molecule, atoms::AbstractVector{<:Integer}, label::Integer)

Set one isotope label on a collection of zero-based atoms in one native call.
All identifiers and the UInt32 label are checked before any atom is modified.
An empty collection is allowed. Returns the molecule. This accepts a matched
embedding directly: `set_isotopes!(m, results[1], 1)`.
"""
function set_isotopes!(m::Molecule, atoms::AbstractVector{<:Integer}, label)
    value = _isotope_value(label)
    count = natoms(m)
    indices = Int32[]
    sizehint!(indices, length(atoms))
    for atom in atoms
        0 <= atom < count || throw(BoundsError(m, atom))
        push!(indices, Int32(atom))
    end
    _set_isotopes(m, indices, value)
    return m
end

"""
    set_formal_charge!(m::Molecule, atom::Integer, charge::Integer)

Set the formal charge of a zero-based atom and return the molecule.
The charge must fit Int32; chemically invalid values are not corrected.
Invalid values raise `ArgumentError`; invalid atom identifiers raise `BoundsError`.
"""
function set_formal_charge!(m::Molecule, atom::Integer, charge)
    index = _atom_index(m, atom)
    charge isa Integer && !(charge isa Bool) && typemin(Int32) <= charge <= typemax(Int32) ||
        throw(ArgumentError("formal charge must be an integer fitting Int32"))
    _set_formal_charge(m, index, Int32(charge))
    return m
end

"""
    set_isotopes!(m::Molecule, labels::AbstractVector{<:Integer})

Assign one UInt32 isotope label per atom in one native call and return m.
Labels follow current native atom order; entry i+1 describes zero-based atom i.
Zero clears a label. Length and every label are validated before any mutation.
Empty labels are valid only for an empty molecule. Noncontiguous array views
are accepted and copied into contiguous storage. Atom IDs and atom maps are
unchanged, and SMILES is invalidated by the native isotope setters.
"""
function set_isotopes!(m::Molecule, labels::AbstractVector{<:Integer})
    length(labels) == natoms(m) || throw(ArgumentError("one isotope label is required per atom"))
    values = UInt32[_isotope_value(label) for label in labels]
    _set_isotope_array(m,values)
    return m
end
