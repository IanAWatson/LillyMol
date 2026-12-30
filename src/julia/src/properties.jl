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
interpreted as isotope masses. Includes implicit and explicit hydrogens across
all components; methane is about 16.04 and ethanol about 46.07. This differs
from the per-atom element masses returned by atomic_weight.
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

export heavy_atom_count, fragment_sizes, atoms_in_fragment, atoms_in_largest_fragment

"""
    heavy_atom_count(m::Molecule) -> Int

Return the number of explicit atoms other than hydrogen.
Isotope-labelled hydrogen is excluded too. Implicit H never contributes to the
atom count. All components are included; an empty molecule returns zero.
"""
heavy_atom_count(m::Molecule) = Int(_heavy_atom_count(m))

"""
    fragment_sizes(m::Molecule) -> Vector{Int}

Return owned atom counts for the connected components in native fragment order.
Entry f+1 describes zero-based fragment f. Explicit H atoms count, implicit H
does not. The array is filled in one native call, is empty for an empty molecule,
and remains an old snapshot after edits. No atoms are removed or reordered.
"""
fragment_sizes(m::Molecule) = _fragment_sizes(m)::Vector{Int}

"""
    atoms_in_fragment(m::Molecule, fragment::Integer) -> Int

Return the atom count of a zero-based connected component.
Explicit H atoms count; implicit H does not. Invalid fragment identifiers raise
`BoundsError`, including every identifier for an empty molecule. Bool is not a
fragment identifier. Fragment numbering follows native discovery order.
"""
function atoms_in_fragment(m::Molecule, fragment::Integer)
    fragment isa Bool && throw(ArgumentError("fragment identifier must not be Bool"))
    0 <= fragment < number_fragments(m) || throw(BoundsError(m,fragment))
    return Int(_atoms_in_fragment(m,Int32(fragment)))
end

"""
    atoms_in_largest_fragment(m::Molecule) -> Int

Return the largest connected-component atom count, or zero for an empty molecule.
Explicit H atoms count; implicit H does not. No fragment selection or mutation
is performed, and ties do not affect the returned count.
"""
atoms_in_largest_fragment(m::Molecule) = Int(_atoms_in_largest_fragment(m))
