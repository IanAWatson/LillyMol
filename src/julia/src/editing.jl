export MolFromSmiles, set_name!, add_atom!, set_atomic_number!, add_bond!
export set_bond_type_between_atoms!, remove_bond_between_atoms!, remove_all_bonds!
export remove_atom!, remove_atoms!, add_molecule!, create_subset, create_components

function _text_without_nul(text::AbstractString)
    occursin('\0', text) && throw(ArgumentError("text must not contain a NUL character"))
    return String(text)
end

"""
    MolFromSmiles(text::AbstractString) -> Union{Nothing,Molecule}
    MolFromSmiles(texts::AbstractVector{<:AbstractString})

Build independently owned molecules from SMILES, returning nothing on parse failure.
Preserves native SMILES/name interpretation without standardisation or valence
validation. Parser diagnostics may be written to stderr. Embedded NUL characters
raise `ArgumentError`. Successfully parsed empty structures remain molecules.

The bulk form parses all strings in one native call and returns a one-based
`Vector{Union{Nothing,Molecule}}`, with `nothing` for each invalid entry. Python's
bulk form instead supplies empty molecules for failed entries. No molecule values
are copied across the language boundary. For files, prefer `slurp` or `MolReader`.
"""
MolFromSmiles(text::AbstractString) = _mol_from_smiles(_text_without_nul(text))
function MolFromSmiles(texts::AbstractVector{<:AbstractString})
    input = String[_text_without_nul(text) for text in texts]
    result = Vector{Union{Nothing,Molecule}}(nothing, length(input))
    _mols_from_smiles(input, result)
    return result
end

"""
    copy(m::Molecule) -> Molecule

Return an independently owned native copy of the molecule.
Connectivity, atom properties, coordinates and supported stereochemistry follow
the native Molecule copy constructor, including its configured name/user-data
copy policies. Derived caches may be recomputed. Neither copy nor deepcopy
recursively copies external objects referenced by native user-data pointers.
Julia `deepcopy(m)` also makes one native molecule copy; aliases are preserved
when copying larger Julia containers.
"""
Base.copy(m::Molecule) = _copy_molecule(m)
function Base.deepcopy_internal(m::Molecule, dict::IdDict)
    haskey(dict, m) && return dict[m]
    result = copy(m)
    dict[m] = result
    return result
end

"""
    set_name!(m::Molecule, text::AbstractString)

Replace the molecule identifier and return the molecule.
Embedded NUL characters raise `ArgumentError`. This changes metadata only and
does not invalidate atom views.
"""
function set_name!(m::Molecule, text::AbstractString)
    _set_name(m, _text_without_nul(text))
    return m
end

function _element_number(z)
    z isa Integer && !(z isa Bool) && 0 <= z <= typemax(Int32) ||
        throw(ArgumentError("atomic number must be a nonnegative integer fitting Int32"))
    value = Int32(z)
    _valid_atomic_number(value) || throw(ArgumentError("no registered element with atomic number $z"))
    return value
end

"""
    add_atom!(m::Molecule, atomic_number::Integer) -> Int

Append an unbonded atom and return its zero-based atom identifier.
The atomic number must identify a registered native element; zero denotes the
dummy element. Invalid values raise `ArgumentError`. No valence validation is
performed. This structural edit invalidates existing views and embeddings.
Unlike most Julia mutators here, this returns the new identifier, not m.
"""
add_atom!(m::Molecule, z) = Int(_add_atom(m, _element_number(z)))

"""
    set_atomic_number!(m::Molecule, atom::Integer, atomic_number::Integer)

Change the element of a zero-based atom and return the molecule.
Invalid atom IDs raise `BoundsError`; unregistered element numbers raise
`ArgumentError`. No chemical validation or standardisation is performed.
Discard derived snapshots and existing atom views after this structural edit.
"""
function set_atomic_number!(m::Molecule, atom::Integer, z)
    index = _atom_index(m, atom)
    value = _element_number(z)
    _set_atomic_number(m, index, value) != 0 || error("native element change failed")
    return m
end

function _bond_type_code(type)
    type === :single && return Int32(1)
    type === :double && return Int32(2)
    type === :triple && return Int32(3)
    throw(ArgumentError("bond type must be :single, :double or :triple"))
end

"""
    add_bond!(m::Molecule, a1::Integer, a2::Integer, type=:single)

Add a single, double or triple bond between zero-based atoms and return m.
Invalid IDs raise `BoundsError`; self bonds, existing bonds and unsupported
bond-type symbols raise `ArgumentError`. Aromatic/directional bond construction
is not supported here; use SMILES for aromatic input. No valence check is applied.
This structural edit invalidates existing views, embeddings and snapshots.
"""
function add_bond!(m::Molecule, a1::Integer, a2::Integer, type=:single)
    i, j = _atom_index(m, a1), _atom_index(m, a2)
    code = _bond_type_code(type)
    i == j && throw(ArgumentError("cannot bond an atom to itself"))
    _add_bond(m, i, j, code) != 0 || throw(ArgumentError("cannot add bond: atoms are already bonded or native addition failed"))
    return m
end

"""
    set_bond_type_between_atoms!(m::Molecule, a1::Integer, a2::Integer, type)

Change an existing bond to :single, :double or :triple and return m.
Invalid zero-based IDs raise `BoundsError`; missing bonds and unsupported types
raise `ArgumentError`. Native aromaticity/chirality handling applies; this does
not repair aromatic Kekule forms or ensure chemical validity. This structural
edit invalidates views, embeddings and snapshots.
"""
function set_bond_type_between_atoms!(m::Molecule, a1::Integer, a2::Integer, type)
    i, j = _atom_index(m, a1), _atom_index(m, a2)
    code = _bond_type_code(type)
    _set_bond_type(m, i, j, code) != 0 || throw(ArgumentError("cannot change bond type: atoms are not bonded"))
    return m
end

"""
    remove_bond_between_atoms!(m::Molecule, a1::Integer, a2::Integer)

Remove an existing bond between zero-based atoms and return m.
Invalid IDs raise `BoundsError`; unbonded or identical endpoints raise
`ArgumentError`. Atom IDs are retained, but discard views, embeddings and derived
snapshots after this structural edit. Native implicit-hydrogen/stereo handling
applies without general chemical validation.
"""
function remove_bond_between_atoms!(m::Molecule, a1::Integer, a2::Integer)
    i, j = _atom_index(m, a1), _atom_index(m, a2)
    _remove_bond(m, i, j) != 0 || throw(ArgumentError("cannot remove bond: atoms are not bonded"))
    return m
end

"""
    remove_all_bonds!(m::Molecule)

Remove all bonds and chiral centres, retaining atoms, and return m.
Uses native bond-removal behaviour. Empty molecules are allowed. This structural
edit invalidates views, embeddings and derived snapshots.
"""
function remove_all_bonds!(m::Molecule)
    _remove_all_bonds(m)
    return m
end

"""
    remove_atom!(m::Molecule, atom::Integer)

Remove a zero-based atom and its incident bonds, then return m.
Later atom identifiers shift down. Invalid IDs raise `BoundsError`. This edit
invalidates views and embeddings; recompute all derived snapshots afterwards.
"""
function remove_atom!(m::Molecule, atom::Integer)
    _remove_atom(m, _atom_index(m, atom)) != 0 || error("native atom removal failed")
    return m
end

function _unique_atom_indices(m::Molecule, atoms::AbstractVector{<:Integer})
    # Validate the complete selection before mutation; duplicates are harmless.
    return unique!(Int32[_atom_index(m, atom) for atom in atoms])
end

"""
    remove_atoms!(m::Molecule, atoms::AbstractVector{<:Integer})

Remove selected zero-based atoms using their original identifiers and return m.
Validates all identifiers before mutation and ignores duplicates. An empty list
is a no-op. Invalid IDs raise `BoundsError`. Surviving atoms retain relative
order but receive dense new IDs; discard views, embeddings and old snapshots.
This takes an atom-ID list, not Python's optional per-atom flag-mask overload.
"""
function remove_atoms!(m::Molecule, atoms::AbstractVector{<:Integer})
    indices = _unique_atom_indices(m, atoms)
    isempty(indices) && return m
    _remove_atoms(m, indices) == length(indices) || error("native atom removal failed; molecule may be partially modified")
    return m
end

"""
    add_molecule!(m::Molecule, other::Molecule)

Append a copy of another molecule as disconnected components and return m.
The appended atoms start at the old natoms(m); other is unchanged. The native
metadata, coordinate and stereochemistry copy policies apply. m retains its
name. Self-addition uses a temporary native copy to avoid aliasing growing data.
Failure raises an error and may leave m partially modified. This structural edit
invalidates existing views, embeddings and snapshots.
"""
function add_molecule!(m::Molecule, other::Molecule)
    _add_molecule(m, other) != 0 || error("native molecule addition failed; molecule may be partially modified")
    return m
end

"""
    create_subset(m::Molecule, atoms::AbstractVector{<:Integer}) -> Molecule

Return an independently owned induced subgraph of selected zero-based atoms.
Selection order does not reorder atoms: native parent order is retained, with
new dense identifiers. Duplicates are ignored; an empty selection gives an empty
molecule. Invalid IDs raise `BoundsError`. Native subset hydrogen/stereochemistry
rules apply; names are not copied. The parent and its views remain valid.
This uses native create_subset, not a round trip through SMILES.
"""
function create_subset(m::Molecule, atoms::AbstractVector{<:Integer})
    result = _create_subset(m, _unique_atom_indices(m, atoms))
    isnothing(result) && error("native subset construction failed")
    return result
end

"""
    create_components(m::Molecule)

Split a multi-fragment molecule into independently owned component molecules.
Returns a one-based Vector{<:Molecule} in native fragment discovery order, with
zero-based atom IDs within each component. Returns `nothing` for empty or
single-fragment input, matching Python. Parent topology is unchanged. Native
subset name/hydrogen/stereochemistry behaviour applies; no value copies cross
the language boundary. Returned molecules remain valid after parent destruction.
"""
create_components(m::Molecule) = _create_components(m)
