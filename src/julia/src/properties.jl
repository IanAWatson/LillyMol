export unique_smiles, molecular_formula, molecular_weight, valence_ok
export number_fragments, fragment_membership

"""
    unique_smiles(m::Molecule) -> String

Return an owned canonical SMILES structural identity key.
No standardisation, isotope removal or fragment selection is performed. Atom maps
are ignored in the key. The shared SMILES cache is invalidated afterwards so a
later `smiles(m)` regenerates ordinary output including any atom maps.
Canonicalisation may populate derived caches but does not change connectivity.
"""
unique_smiles(m::Molecule) = _unique_smiles(m)

"""
    molecular_formula(m::Molecule) -> String

Return the native LillyMol molecular formula as an owned string.
Includes implicit hydrogens and all disconnected components. Native ordering
places hydrogens after the non-hydrogen organic elements: ethanol is `C2OH6`,
not Hill-order `C2H6O`. Formula formatting
and isotope handling follow the native implementation; this is not an identity
key and does not distinguish isomers.
"""
molecular_formula(m::Molecule) = _molecular_formula(m)

"""
    molecular_weight(m::Molecule) -> Float64

Return average molecular weight with isotope labels treated as labels.
Uses the same calculation as Python `Molecule.amw()`: isotope numbers are not
interpreted as isotope masses. Includes implicit hydrogens and all components.
For labelled molecules the native helper uses a copy with labels removed and
implicit hydrogen counts recomputed. This is not exact mass. Native
unsupported-element handling is retained.
"""
molecular_weight(m::Molecule) = _molecular_weight(m)

"""
    valence_ok(m::Molecule) -> Bool
    valence_ok(m::Molecule, atom::Integer) -> Bool
    valence_ok(atom::AtomView) -> Bool

Check native LillyMol valence validity for a molecule or a zero-based atom.
Returns a Boolean; it does not repair invalid valences. Invalid atom identifiers
raise `BoundsError`. This checks valence, not general chemical plausibility.
"""
valence_ok(m::Molecule) = _valence_ok(m)
valence_ok(m::Molecule, atom::Integer) = _atom_valence_ok(m, _atom_index(m, atom))
valence_ok(atom::AtomView) = valence_ok(atom.molecule, atom.index)

"""
    number_fragments(m::Molecule) -> Integer

Return the number of connected components in the molecule.
An empty molecule has zero fragments. No fragment is removed or reordered.
"""
number_fragments(m::Molecule) = _number_fragments(m)

"""
    fragment_membership(m::Molecule) -> Vector{Int}
    fragment_membership(m::Molecule, atom::Integer) -> Integer
    fragment_membership(atom::AtomView) -> Integer

Return zero-based connected-component identifiers in native atom order.
The owned vector is indexed by one-based Julia position: entry `i + 1` describes
atom `i`. Component identifiers start at zero and follow native discovery order;
they are not canonical labels. Recompute the snapshot after structural edits.
Invalid atom identifiers raise `BoundsError`.
"""
fragment_membership(m::Molecule) = _fragment_membership(m)
fragment_membership(m::Molecule, atom::Integer) =
    _atom_fragment_membership(m, _atom_index(m, atom))
fragment_membership(atom::AtomView) = fragment_membership(atom.molecule, atom.index)
