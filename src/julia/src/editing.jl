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
This positional argument is an atom-ID list. Use the keyword `mask` overload
for a per-atom Boolean/integer selection, avoiding ambiguity with integer IDs.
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

export delete_fragment!, delete_all_fragments_except!, remove_fragment_containing_atom!
export reduce_to_largest_fragment!, renumber_atoms!, sort_atoms!, move_to_end_of_connection_table!
export scaffold, to_scaffold!, change_to_graph_form!, to_graph!

function _fragment_index(m::Molecule, fragment::Integer)
    fragment isa Bool && throw(ArgumentError("fragment identifier must not be Bool"))
    0 <= fragment < number_fragments(m) || throw(BoundsError(m,fragment))
    return Int32(fragment)
end

"""
    delete_fragment!(m::Molecule, fragment::Integer)

Delete a zero-based connected component and return m.
Deleting the sole fragment empties the molecule. Invalid fragment IDs raise
`BoundsError`; Bool is rejected. Surviving atoms retain relative order but IDs
and fragment numbers can change. Discard views, embeddings and snapshots.
Python also calls this remove_fragment; Julia exposes one spelling.
"""
function delete_fragment!(m::Molecule, fragment::Integer)
    _delete_fragment(m,_fragment_index(m,fragment)) > 0 || error("native fragment deletion failed")
    return m
end

"""
    delete_all_fragments_except!(m::Molecule, fragment::Integer)

Keep one zero-based connected component and return m.
Invalid fragment IDs raise `BoundsError`; Bool is rejected. Keeping fragment
zero of a single-component molecule is a no-op, unlike Python's ValueError.
Empty molecules have no valid fragment ID. This structural edit can change atom
and fragment IDs; discard views, embeddings and old snapshots.
"""
function delete_all_fragments_except!(m::Molecule, fragment::Integer)
    _keep_fragment(m,_fragment_index(m,fragment))
    return m
end

"""
    remove_fragment_containing_atom!(m::Molecule, atom::Integer)

Remove the connected component containing a zero-based atom and return m.
Matches the native/Python convention of doing nothing for a sole component.
Use `delete_fragment!` if that component should be deleted too. Invalid atom
IDs raise `BoundsError`. On removal, atom/fragment IDs can change; discard
views, embeddings and snapshots. No diagnostic is emitted for the no-op case.
"""
function remove_fragment_containing_atom!(m::Molecule, atom::Integer)
    _remove_fragment_containing_atom(m,_atom_index(m,atom))
    return m
end

"""
    reduce_to_largest_fragment!(m::Molecule)

Keep the component with most explicit atoms and return m.
Implicit H does not count; explicit isotope-labelled H does. Ties select the
first native component. Empty and single-component molecules are no-ops.
Unlike the careful variant, no organic-fragment preference is applied.
Atom/fragment IDs can change; discard views, embeddings and old snapshots.
"""
function reduce_to_largest_fragment!(m::Molecule)
    _reduce_to_largest_fragment(m)
    return m
end

function _int32_atom_values(m::Molecule, values::AbstractVector{<:Integer})
    length(values) == natoms(m) || throw(ArgumentError("one value is required per atom"))
    all(v -> !(v isa Bool) && typemin(Int32) <= v <= typemax(Int32),values) ||
        throw(ArgumentError("values must be integers fitting Int32, excluding Bool"))
    return Int32[v for v in values]
end

"""
    renumber_atoms!(m::Molecule, destinations::AbstractVector{<:Integer})

Reorder atoms using a validated old-ID to new-ID permutation and return m.
Entry old+1 gives the new zero-based ID of old. It is not a list of old IDs in
new order. Requires each ID 0:natoms(m)-1 exactly once, excluding Bool. All input
is checked before mutation, with `ArgumentError` on invalid mappings. Empty input
is valid for an empty molecule. Properties/coordinates move with atoms; native
bond/chirality renumbering applies. Discard all old views, embeddings and IDs.
"""
function renumber_atoms!(m::Molecule, destinations::AbstractVector{<:Integer})
    mapping = _int32_atom_values(m,destinations)
    sort(mapping) == collect(Int32(0):Int32(natoms(m)-1)) ||
        throw(ArgumentError("destinations must be a permutation of zero-based atom IDs"))
    _renumber_atoms(m,mapping) != 0 || error("native atom renumbering failed")
    return m
end

"""
    sort_atoms!(m::Molecule, keys::AbstractVector{<:Integer})

Sort atoms by ascending per-atom integer keys and return m.
Ties retain original atom order. Keys are not destination IDs and need not be
unique. Requires one signed Int32-range key per atom, excluding Bool; all are
validated before mutation. Empty arrays and noncontiguous views are accepted.
Properties/coordinates move with atoms using native renumbering. Discard old
views, embeddings, atom IDs and snapshots after sorting.
"""
function sort_atoms!(m::Molecule, keys::AbstractVector{<:Integer})
    values = _int32_atom_values(m,keys)
    _sort_atoms(m,values) != 0 || error("native atom sort failed")
    return m
end

"""
    move_to_end_of_connection_table!(m::Molecule, atomic_number::Integer)

Move all atoms of an element to the end, preserving relative order, and return m.
The element number must be registered and nonnegative, excluding Bool. No atoms
are added or removed. Absent elements and empty molecules are no-ops. Uses native
connection-table movement; discard old views, embeddings, IDs and snapshots.
"""
function move_to_end_of_connection_table!(m::Molecule, number)
    _move_to_end(m,_element_number(number))
    return m
end

"""
    to_scaffold!(m::Molecule)

Remove native sidechains while retaining ring/linker scaffold atoms and return m.
Matches Python's scaffold definition: terminal double-bonded atoms directly
attached to the retained scaffold are kept. All components are considered.
Acyclic molecules are unchanged rather than becoming empty. When rings are
present, disconnected acyclic components can be removed too. This is not a
canonical scaffold grouping algorithm; element, ring and bond distinctions are
retained. Atom IDs can change; discard views, embeddings and snapshots.
"""
function to_scaffold!(m::Molecule)
    _to_scaffold(m)
    return m
end

"""
    scaffold(m::Molecule) -> Molecule

Return an independently owned molecule containing the native ring/linker scaffold.
Uses the same terminal-double-bond retention as `to_scaffold!`. Acyclic input
returns a copy unchanged. Parent atom IDs, views and properties remain valid.
Native molecule-copy name/user-data policies apply. No molecule value is copied
through the language boundary; Julia owns the returned native object.
"""
scaffold(m::Molecule) = _scaffold(m)

"""
    change_to_graph_form!(m::Molecule)

Convert to the legacy default native graph form and return m.
Retains element identities, reduces bond orders, removes explicit H (including
labelled H), isotope labels and stereochemical markings, and generally clears
charges except tetraconnected nitrogen. Native global triple-bond settings apply.
This deliberately broadens structural equivalence and is not standardisation or
an all-carbon skeleton. Atom IDs and chemistry can change; discard old views,
embeddings and snapshots. Use `to_graph!` for explicit per-call controls.
"""
function change_to_graph_form!(m::Molecule)
    _change_to_graph_form(m)
    return m
end

"""
    to_graph!(m::Molecule; preserve_triple_bonds=false, all_atoms_carbon=false,
              remove_chiral_centres=true, remove_directional_bonds=true,
              preserve_cc_double_bonds_saturated=false,
              preserve_cc_double_bonds_no_heteroatoms=false)

Convert to native graph form with per-call Mol2Graph controls and return m.
All keywords are Bool. Native bond-preservation heuristics apply; the C=C options
are heuristic controls, not SMARTS patterns. Defaults reduce bond orders, clear
isotopes and implicit-H flags, remove all explicit H, clear most formal charges,
and remove tetrahedral/directional stereo. Tetraconnected N retains its charge
unless all atoms are converted to carbon. No global settings are changed.
This broadens structural equivalence and can change atom IDs; discard views,
embeddings and snapshots. Molecule name is retained. There is no Julia config
object; the chemically effective Mol2Graph controls are keyword arguments.
"""
function to_graph!(m::Molecule; preserve_triple_bonds::Bool=false, all_atoms_carbon::Bool=false,
                   remove_chiral_centres::Bool=true, remove_directional_bonds::Bool=true,
                   preserve_cc_double_bonds_saturated::Bool=false,
                   preserve_cc_double_bonds_no_heteroatoms::Bool=false)
    _to_graph(m,preserve_triple_bonds,all_atoms_carbon,remove_chiral_centres,
              remove_directional_bonds,preserve_cc_double_bonds_saturated,
              preserve_cc_double_bonds_no_heteroatoms)
    return m
end


export remove_bonds_to_atom!, remove_atoms_by_element!, remove_non_periodic_table_elements!

"""
    remove_bonds_to_atom!(m::Molecule, atom::Integer)

Remove every bond attached to a zero-based atom and return the molecule.
Retains all atoms and their numbering. An isolated atom is a no-op. Invalid
IDs raise `BoundsError` before mutation. Uses native stereo cleanup with
`preserve_chirality=0`; chiral centres involving the disconnected atom are removed.
Ring, fragment, hydrogen and SMILES caches follow native invalidation. Discard
views, embeddings and derived snapshots after this structural edit. This does
not remove the atom or check the resulting molecule's valence.
"""
function remove_bonds_to_atom!(m::Molecule, atom::Integer)
    _remove_bonds_to_atom(m, _atom_index(m, atom))
    return m
end

"""
    remove_atoms_by_element!(m::Molecule, atomic_number::Integer)

Remove atoms of a specified element and return the molecule.
Uses native `remove_all`; the element number must identify a registered element
(zero denotes the dummy element). Invalid element numbers raise `ArgumentError`
before mutation. Missing elements and empty molecules are no-ops. All fragments
are processed; surviving atoms retain relative order and receive dense IDs.

Hydrogen is special: removable explicit H atoms are suppressed with native
hydrogen/stereo handling, retaining isotope-labelled, charged, bridging or
otherwise non-removable H. This is equivalent to `remove_explicit_hydrogens!`
and Python's `RemoveHs` alias. Other elements are removed regardless of isotope
or charge. Discard atom views, embeddings and snapshots after structural edits.
"""
function remove_atoms_by_element!(m::Molecule, atomic_number::Integer)
    _remove_atoms_by_element(m, _element_number(atomic_number))
    return m
end

"""
    remove_non_periodic_table_elements!(m::Molecule)

Remove native custom-element atoms and return the molecule.
Uses `remove_all_non_natural_elements`, which removes atoms whose atomic number
is the native NOT_AN_ELEMENT sentinel. Registered periodic elements, including
metals, are retained. Dummy atoms (`*`, atomic number zero) are also retained.
Missing custom elements and empty molecules are no-ops. This does not mean
remove non-organic elements. Surviving atoms are renumbered; discard views,
embeddings and derived snapshots after this structural edit.
"""
function remove_non_periodic_table_elements!(m::Molecule)
    _remove_non_periodic_table_elements(m)
    return m
end


export remove_bond!, remove_last_atoms!

"""
    remove_atoms!(m::Molecule; mask::AbstractVector{<:Integer}, flag::Integer=1)

Remove atoms selected by a per-atom Boolean or integer mask and return m.
The mask must have exactly natoms(m) entries; entries equal to flag are removed.
With a Bool/BitVector mask and the default flag, true entries are removed. Mask
positions are one-based, while the removed atom IDs are position minus one.
All lengths and comparisons are resolved before mutation. A wrong length raises
`DimensionMismatch`. Masks are copied into native 0/1 flags; the caller's array
is unchanged. Empty/all-unselected masks are no-ops. A positional integer vector
still means an atom-ID list, not a mask. All-selected masks clear the molecule.
Native hydrogen/stereo handling applies. Survivors retain relative order and
receive dense IDs; discard views, embeddings and snapshots after this edit.
"""
function remove_atoms!(m::Molecule; mask::AbstractVector{<:Integer}, flag::Integer=1)
    length(mask) == natoms(m) || throw(DimensionMismatch("mask needs one entry per atom"))
    flags = Int32[value == flag for value in mask]
    selected = count(==(1), flags)
    selected == 0 && return m
    _remove_atoms_mask(m, flags) == selected ||
        error("native mask removal failed; molecule may be partially modified")
    return m
end

"""
    remove_bond!(m::Molecule, index::Integer)

Remove a bond by its zero-based native bond-list index and return m.
The index identifies `bonds(m)[index+1]` or `bond(m,index)`, not a bond from an
older snapshot after edits. Invalid indices raise `BoundsError`; Bool raises
`ArgumentError`. All atoms and their IDs are retained, but subsequent bond-list
positions can shift. Native stereo/hydrogen and cache updates apply. Discard
views, embeddings and derived snapshots after this structural edit. Use
`remove_bond_between_atoms!` when selecting by endpoint IDs instead.
"""
function remove_bond!(m::Molecule, index::Integer)
    index isa Bool && throw(ArgumentError("bond index must not be Bool"))
    0 <= index < nedges(m) || throw(BoundsError(m,index))
    _remove_bond_by_index(m, Int32(index)) != 0 || error("native bond removal failed")
    return m
end

"""
    remove_last_atoms!(m::Molecule, n::Integer)

Remove the last n atoms using native chop and return the molecule.
The count must be in 0:natoms(m); negative, oversized and Bool values raise
`ArgumentError` before mutation. Zero is a no-op; removing natoms(m) clears the
molecule. Surviving atom IDs are unchanged. Native incident-bond, hydrogen,
stereochemistry and cache updates apply. Discard views, embeddings and derived
snapshots after this structural edit. This is not capacity reservation or a
SMILES/string truncation operation.
"""
function remove_last_atoms!(m::Molecule, n::Integer)
    !(n isa Bool) && 0 <= n <= natoms(m) ||
        throw(ArgumentError("count must be an integer in 0:natoms(m), not Bool"))
    n == 0 && return m
    remaining = natoms(m)-Int(n)
    _remove_last_atoms(m, Int32(n))
    natoms(m) == remaining || error("native chop failed; molecule may be partially modified")
    return m
end
