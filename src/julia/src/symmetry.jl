export symmetry_classes, symmetry_class, symmetry_equivalents, number_symmetry_classes
export canonical_ranks, canonical_rank

"""
    symmetry_classes(m::Molecule) -> Vector{Int}

Return owned native atom symmetry classes in one C++ call.
Entry i+1 describes zero-based atom i. Equal labels indicate equivalent atoms
under current native canonicalisation settings, including isotope, charge and
supported stereochemistry treatment. Labels are opaque positive integers, not
atom identifiers or stable class names across reordered molecules. Compare
partitions, not label values. Empty input returns Int[]. Native perception caches
may be populated; recompute snapshots after structural/isotope/charge edits.
"""
symmetry_classes(m::Molecule) = _symmetry_classes(m)

"""
    symmetry_class(m::Molecule, atom::Integer) -> Int
    symmetry_class(atom::AtomView) -> Int

Return the native symmetry class of one zero-based atom.
This agrees with symmetry_classes(m)[atom+1]. Labels are opaque positive native
integers, not atom IDs. Invalid atom identifiers raise `BoundsError`.
"""
symmetry_class(m::Molecule, atom::Integer) = Int(_symmetry_class(m, _atom_index(m, atom)))
symmetry_class(atom::AtomView) = symmetry_class(atom.molecule, atom.index)

"""
    symmetry_equivalents(m::Molecule, atom::Integer) -> Vector{Int}
    symmetry_equivalents(atom::AtomView) -> Vector{Int}

Return owned zero-based IDs of other atoms in the same symmetry class.
Excludes the specified atom, matching Python. Results follow increasing input
atom order and can span identical disconnected fragments. An asymmetric atom
has no equivalents and returns Int[]. Invalid IDs raise `BoundsError`.
"""
symmetry_equivalents(m::Molecule, atom::Integer) =
    _symmetry_equivalents(m, _atom_index(m, atom))
symmetry_equivalents(atom::AtomView) = symmetry_equivalents(atom.molecule, atom.index)

"""
    number_symmetry_classes(m::Molecule) -> Int

Return the number of distinct native atom symmetry classes.
An empty molecule has zero classes. This is not an automorphism count.
"""
number_symmetry_classes(m::Molecule) = Int(_number_symmetry_classes(m))

"""
    canonical_ranks(m::Molecule) -> Vector{Int}

Return owned native canonical atom ranks in one C++ call.
Entry i+1 describes zero-based atom i. Native ranks are the permutation 1:N;
they are ranking values, not zero-based atom identifiers. Unlike symmetry class
labels, ranks distinguish equivalent atoms by native tie-breaking. Individual
ranks must not be used as stable atom correspondence across reordered molecules,
particularly with symmetry or disconnected components. Empty input returns Int[].
Native perception caches may be populated; recompute after chemical edits. This
neither reorders atoms nor generates/caches a map-free unique SMILES string.
"""
canonical_ranks(m::Molecule) = _canonical_ranks(m)

"""
    canonical_rank(m::Molecule, atom::Integer) -> Int
    canonical_rank(atom::AtomView) -> Int

Return the native canonical rank of one zero-based atom.
This agrees with canonical_ranks(m)[atom+1]. The rank is a positive native ranking
value, not an atom identifier. Invalid atom identifiers raise `BoundsError`.
"""
canonical_rank(m::Molecule, atom::Integer) = Int(_canonical_rank(m, _atom_index(m, atom)))
canonical_rank(atom::AtomView) = canonical_rank(atom.molecule, atom.index)
