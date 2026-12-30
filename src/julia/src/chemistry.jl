export exact_mass, organic_only, non_organic_atom_count, is_organic, is_halogen
export lipinski_num_h_donors, lipinski_num_h_acceptors, rdkit_num_h_donors, rdkit_num_h_acceptors
export implicit_hydrogens_known, unset_all_implicit_hydrogen_information!
export remove_hydrogens_known_flag_to_fix_valence_errors!
export make_implicit_hydrogens_explicit!, remove_explicit_hydrogens!

"""
    natoms(m::Molecule, atomic_number::Integer) -> Int
    natoms(m::Molecule, symbol::AbstractString) -> Int

Count explicit atoms of the specified element, including isotope-labelled atoms.
Implicit hydrogens are not separate atoms. Atomic numbers must be nonnegative
and fit Int32; a number absent from the molecule returns zero, including an
unregistered number. Symbols use native element lookup; unknown, empty or
NUL-containing symbols raise `ArgumentError`. No isotope removal is performed.
"""
function natoms(m::Molecule, number::Integer)
    !(number isa Bool) && 0 <= number <= typemax(Int32) ||
        throw(ArgumentError("atomic number must be a nonnegative integer fitting Int32"))
    return Int(_natoms_atomic_number(m,Int32(number)))
end
function natoms(m::Molecule, symbol::AbstractString)
    isempty(symbol) && throw(ArgumentError("element symbol must not be empty"))
    value = _natoms_symbol(m,_text_without_nul(symbol))
    value >= 0 || throw(ArgumentError("unrecognised element symbol $(repr(symbol))"))
    return Int(value)
end

"""
    exact_mass(m::Molecule) -> Float64

Return the native sum of monoisotopic element masses, including implicit H.
Includes all fragments. Native isotope labels are ignored, so this is not an
isotope-specific mass and differs from RDKit for explicitly labelled isotopes.
No electron-mass correction is applied for formal charge. Native unsupported
mass handling is retained: the convenience API returns zero on failure.
"""
exact_mass(m::Molecule) = _exact_mass(m)

"""
    organic_only(m::Molecule) -> Bool

Return whether every atom has the native organic-element flag.
This uses LillyMol's element classification, not a carbon-presence test.
An empty molecule returns true.
"""
organic_only(m::Molecule) = _organic_only(m)

"""
    non_organic_atom_count(m::Molecule) -> Int

Count atoms whose elements lack the native organic flag.
This is not a count of metals or atoms other than carbon.
"""
non_organic_atom_count(m::Molecule) = Int(_non_organic_atom_count(m))

"""
    is_organic(m::Molecule, atom::Integer) -> Bool
    is_organic(atom::AtomView) -> Bool

Return the native organic-element flag of a zero-based atom.
Invalid atom identifiers raise `BoundsError`.
"""
is_organic(m::Molecule, atom::Integer) = _is_organic(m,_atom_index(m,atom))
is_organic(atom::AtomView) = is_organic(atom.molecule,atom.index)

"""
    is_halogen(m::Molecule, atom::Integer) -> Bool
    is_halogen(atom::AtomView) -> Bool

Return whether a zero-based atom is a halogen under the native definition.
Invalid atom identifiers raise `BoundsError`.
"""
is_halogen(m::Molecule, atom::Integer) = _is_halogen(m,_atom_index(m,atom))
is_halogen(atom::AtomView) = is_halogen(atom.molecule,atom.index)

"""
    lipinski_num_h_donors(m::Molecule) -> Int

Return the historical Lipinski sum of hydrogens attached to nitrogen and oxygen.
Counts hydrogens, not donor atoms/sites: NH2 contributes two. Both implicit and
explicit attached hydrogens count. This deliberately differs from refined HBD.
"""
lipinski_num_h_donors(m::Molecule) = Int(_lipinski_num_h_donors(m))

"""
    lipinski_num_h_acceptors(m::Molecule) -> Int

Return the historical Lipinski nitrogen-plus-oxygen atom count.
No chemical acceptor exclusions are applied. This deliberately differs from a
refined HBA count for amides, charged atoms and other functional groups.
"""
lipinski_num_h_acceptors(m::Molecule) = Int(_lipinski_num_h_acceptors(m))

"""
    rdkit_num_h_donors(m::Molecule) -> Int

Return the native refined RDKit-style hydrogen-bond donor site count.
Uses native connectivity/aromaticity rather than importing RDKit. This counts
donor sites, unlike lipinski_num_h_donors. Aromaticity-model differences can
remain; no standardisation or fragment selection is performed.
"""
rdkit_num_h_donors(m::Molecule) = Int(_rdkit_num_h_donors(m))

"""
    rdkit_num_h_acceptors(m::Molecule) -> Int

Return the native refined RDKit-style hydrogen-bond acceptor site count.
Includes functional-group/charge exclusions rather than simply counting N/O.
Uses native connectivity/aromaticity; no RDKit dependency. Aromaticity-model
differences can remain. No standardisation or fragment selection is performed.
"""
rdkit_num_h_acceptors(m::Molecule) = Int(_rdkit_num_h_acceptors(m))

"""
    implicit_hydrogens_known(m::Molecule, atom::Integer) -> Bool
    implicit_hydrogens_known(atom::AtomView) -> Bool
    implicit_hydrogens_known(m::Molecule) -> Vector{Bool}

Return the native sticky implicit-hydrogen flag, or an owned array of all flags.
True means a hydrogen count was explicitly fixed, not merely that a count has
already been computed. Ordinary atoms can have computed H counts with false
flags. Bulk entry i+1 describes zero-based atom i. Invalid IDs raise `BoundsError`.
"""
implicit_hydrogens_known(m::Molecule, atom::Integer) =
    _implicit_hydrogens_known(m,_atom_index(m,atom))
implicit_hydrogens_known(atom::AtomView) = implicit_hydrogens_known(atom.molecule,atom.index)
implicit_hydrogens_known(m::Molecule) = _implicit_hydrogens_known_values(m)

"""
    unset_all_implicit_hydrogen_information!(m::Molecule)
    unset_all_implicit_hydrogen_information!(m::Molecule, atom::Integer)

Discard fixed/computed implicit-hydrogen information and return m.
The default processes all atoms in one native call; the optional zero-based ID
limits it to one atom. Invalid IDs raise `BoundsError`. Subsequent H counts are
recomputed from native valence rules. This can change chemical interpretation,
including radicals or intentionally hydrogen-deficient bracket atoms; it is not
just clearing an innocuous cache. Molecule caches are invalidated after native
flag changes. Refresh chemical snapshots and query results afterwards.
"""
function unset_all_implicit_hydrogen_information!(m::Molecule)
    _unset_implicit_hydrogen_information(m,Int32(-1))
    return m
end
function unset_all_implicit_hydrogen_information!(m::Molecule, atom::Integer)
    _unset_implicit_hydrogen_information(m,_atom_index(m,atom))
    return m
end

"""
    remove_hydrogens_known_flag_to_fix_valence_errors!(m::Molecule)

Clear fixed H flags only where doing so resolves a native valence error.
Uses the native repair heuristic; unsuccessful changes are restored. Returns m,
not Python's number of repaired atoms. Molecule caches are invalidated when
repairs occur. This can change hydrogen counts and is not general standardisation.
"""
function remove_hydrogens_known_flag_to_fix_valence_errors!(m::Molecule)
    _repair_implicit_hydrogen_flags(m)
    return m
end

"""
    make_implicit_hydrogens_explicit!(m::Molecule)
    make_implicit_hydrogens_explicit!(m::Molecule, atom::Integer)

Add explicit hydrogen atoms using native hydrogen expansion and return m.
The default expands all atoms; the optional zero-based ID limits expansion to
one atom. Native stereochemistry updates and coordinate placement apply.
Invalid IDs raise `BoundsError`; native failure raises an error and may leave
partial changes. This is a structural edit: discard views, embeddings, atom
indices and derived snapshots before further processing. Repeated expansion is
normally a no-op once all hydrogens are explicit.
"""
function make_implicit_hydrogens_explicit!(m::Molecule)
    _make_implicit_hydrogens_explicit(m,Int32(-1)) != 0 ||
        error("native hydrogen expansion failed; molecule may be partially modified")
    return m
end
function make_implicit_hydrogens_explicit!(m::Molecule, atom::Integer)
    _make_implicit_hydrogens_explicit(m,_atom_index(m,atom)) != 0 ||
        error("native hydrogen expansion failed; molecule may be partially modified")
    return m
end

"""
    remove_explicit_hydrogens!(m::Molecule)

Suppress removable explicit hydrogens with native H-count/stereo preservation.
Returns m. Isotopic, charged, bridging and otherwise non-removable hydrogens are
retained. Python's RemoveHs alias calls remove_all(1), which delegates to the
same native hydrogen-removal method. Atom IDs can change. Discard views,
embeddings and old atom-indexed snapshots after this structural edit. Empty input is allowed.
"""
function remove_explicit_hydrogens!(m::Molecule)
    _remove_explicit_hydrogens(m)
    return m
end
