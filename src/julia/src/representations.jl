export aromatic_smiles, random_smiles, unique_kekule_smiles, isotopically_labelled_smiles
export smiles_starting_with_atom, smiles_atom_order, atom_order_in_smiles
export smarts, smarts_equivalent_for_atom
export atom_map_number, atom_with_atom_map_number, set_atom_map_number!, reset_atom_map_numbers!

"""
    aromatic_smiles(m::Molecule) -> String

Return an owned noncanonical SMILES with native aromatic atom notation enabled.
Uses the current LillyMol aromaticity model and includes all components.
Connectivity, atom IDs and labels are unchanged. Updates the shared native
SMILES cache, so a subsequent `smiles(m)` can return this representation.
Native aromatic-output settings are temporarily changed and restored; simultaneous
representation/perception operations are not supported. Empty output is ".".
"""
aromatic_smiles(m::Molecule) = String(_aromatic_smiles(m))

"""
    random_smiles(m::Molecule) -> String

Return an owned SMILES generated using a random native traversal.
Does not reorder atoms in the molecule, remove labels or standardise chemistry.
Repeated calls may produce the same string. Uses native random state with no
per-call seed setting. Updates the shared SMILES cache; empty output is ".".
"""
random_smiles(m::Molecule) = String(_random_smiles(m))

"""
    unique_kekule_smiles(m::Molecule) -> String

Return an owned canonical native Kekule representation without rebuilding m.
The native routine rebuilds its receiver from canonical SMILES, so this wrapper
uses a molecule copy. Atom IDs, views, names, maps, coordinates and the original
SMILES cache are preserved. This is more expensive than `unique_smiles` and
can differ from Python, whose native receiver can be rebuilt and renumbered.
Canonical text ignores atom maps. Native Kekule/aromaticity rules apply;
this is not a promise of uppercase-only atom symbols. Empty output is ".".
"""
unique_kekule_smiles(m::Molecule) = String(_unique_kekule_smiles(m))

"""
    isotopically_labelled_smiles(m::Molecule) -> String

Return an owned diagnostic SMILES with isotope labels replaced by zero-based atom IDs.
Atom zero has isotope zero and normally appears without a label. Operates on a
copy so original labels, including full UInt32 values, and caches are preserved.
Existing isotope information is replaced only in the returned depiction; this
text is not chemically identical to an isotope-labelled input. Atom maps may
also appear. No atom reordering or mutation of m occurs. Empty output is ".".
"""
isotopically_labelled_smiles(m::Molecule) = String(_isotopically_labelled_smiles(m))

"""
    smiles_starting_with_atom(m::Molecule, atom::Integer) -> String

Return an owned SMILES whose traversal starts at the specified zero-based atom.
Includes every component, starting with the component containing that atom.
Does not reorder the molecule or change labels. Updates the shared SMILES cache.
Invalid atom identifiers raise `BoundsError`, including for an empty molecule.
"""
smiles_starting_with_atom(m::Molecule, atom::Integer) =
    String(_smiles_starting_with_atom(m,_atom_index(m,atom)))

"""
    smiles_atom_order(m::Molecule) -> Vector{Int}

Return the owned native per-atom traversal-order array used for SMILES generation.
Entry atom+1 describes zero-based atom atom, with zero-based traversal ranks.
This is Python's `smiles_atom_order` array, not the list of atoms in textual
appearance order; use `atom_order_in_smiles` for that list. Generates SMILES if
needed and returns an empty vector for empty input. After `unique_smiles(m)`,
which invalidates the shared cache to protect map output, it regenerates ordinary
SMILES rather than recovering the discarded canonical string's order.
"""
smiles_atom_order(m::Molecule) = _smiles_atom_order(m)::Vector{Int}

"""
    atom_order_in_smiles(m::Molecule) -> Vector{Int}

Return owned zero-based atom IDs in their textual SMILES appearance order.
Generates ordinary SMILES if no cached representation is available. Entry one
identifies the first textual atom; this is distinct from per-atom traversal ranks
returned by `smiles_atom_order`. Empty input returns an empty vector. Capture
this immediately after generating the SMILES of interest; later generation or
structural edits can change its order. Copy-based output and `smarts` leave the
original SMILES cache unchanged. `unique_smiles` discards its cached order.
"""
atom_order_in_smiles(m::Molecule) = _atom_order_in_smiles(m)::Vector{Int}

"""
    smarts(m::Molecule) -> String

Return an owned native molecule-derived SMARTS using a separate output buffer.
Uses LillyMol atom, bond, hydrogen, ring, charge and isotope SMARTS conventions;
this is not a general canonical query or a full mol2qry configuration interface.
It may contain LillyMol extensions. Perception caches can be populated, but
ordinary SMILES output and atom numbering are preserved. Empty input returns
an empty string, not a usable query. Native SMARTS settings apply and concurrent
changes to those settings are unsupported.
"""
smarts(m::Molecule) = String(_smarts(m))

"""
    smarts_equivalent_for_atom(m::Molecule, atom::Integer) -> String
    smarts_equivalent_for_atom(atom::AtomView) -> String

Return the owned native atomic SMARTS expression for a zero-based atom.
Reflects current element, isotope, charge, ring and connectivity conventions,
not the entire surrounding substructure. Invalid IDs raise `BoundsError`.
Does not change the shared SMILES cache.
"""
smarts_equivalent_for_atom(m::Molecule, atom::Integer) =
    String(_smarts_equivalent_for_atom(m,_atom_index(m,atom)))
smarts_equivalent_for_atom(atom::AtomView) = smarts_equivalent_for_atom(atom.molecule,atom.index)

function _map_number(value)
    value isa Integer && !(value isa Bool) && 0 <= value <= typemax(Int32) ||
        throw(ArgumentError("atom map number must be a nonnegative integer fitting Int32"))
    return Int32(value)
end

"""
    atom_map_number(m::Molecule, atom::Integer) -> Int
    atom_map_number(atom::AtomView) -> Int
    atom_map_number(m::Molecule) -> Vector{Int}

Return atom map numbers, with zero denoting an unmapped atom.
The no-atom form returns an owned array in one native call, with entry i+1 for
zero-based atom i. Empty input gives an empty array. Invalid IDs raise
`BoundsError`. Maps are independent of isotope labels and are not unique IDs.
"""
atom_map_number(m::Molecule, atom::Integer) = Int(_atom_map_number(m,_atom_index(m,atom)))
atom_map_number(atom::AtomView) = atom_map_number(atom.molecule,atom.index)
atom_map_number(m::Molecule) = _atom_map_numbers(m)::Vector{Int}

"""
    atom_with_atom_map_number(m::Molecule, number::Integer) -> Union{Nothing,Int}

Return the first zero-based atom with the requested map number, or nothing if absent.
Duplicate numbers are allowed and resolved by atom order. Looking up zero finds
the first unmapped atom. Numbers must be nonnegative integers fitting Int32,
excluding Bool. Python returns -1 rather than nothing when no atom is found.
"""
function atom_with_atom_map_number(m::Molecule, number)
    atom = Int(_atom_with_atom_map_number(m,_map_number(number)))
    return atom < 0 ? nothing : atom
end

"""
    set_atom_map_number!(m::Molecule, atom::Integer, number::Integer)
    set_atom_map_number!(atom::AtomView, number::Integer)

Set or clear an atom map number and return the molecule (or AtomView).
Zero clears the map. Numbers must be nonnegative integers fitting Int32,
excluding Bool; invalid atom IDs raise `BoundsError`. Existing maps are
replaced and duplicate numbers are permitted. Isotopes are unchanged. Native
SMILES invalidation ensures subsequent output reflects the new map.
"""
function set_atom_map_number!(m::Molecule, atom::Integer, number)
    _set_atom_map_number(m,_atom_index(m,atom),_map_number(number))
    return m
end
function set_atom_map_number!(atom::AtomView, number)
    set_atom_map_number!(atom.molecule,atom.index,number)
    return atom
end

"""
    reset_atom_map_numbers!(m::Molecule)

Clear all atom maps using the native reset operation and return m.
Preserves atom order and isotope labels. As in Python, native reset also unsets
unnecessary fixed implicit-H flags when maps were present and invalidates SMILES.
This is not isotope removal, standardisation or a structural edit.
"""
function reset_atom_map_numbers!(m::Molecule)
    _reset_atom_map_numbers(m)
    return m
end
