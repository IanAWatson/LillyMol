export atomic_symbol, atomic_numbers, isotopes, nbonds, saturated, unsaturation
export net_formal_charge, number_formal_charges, has_formal_charges, number_isotopic_atoms
export hybridization, bond_conjugation, partial_charges

"""
    atomic_symbol(m::Molecule, atom::Integer) -> String
    atomic_symbol(atom::AtomView) -> String

Return the atomic symbol of a zero-based atom as an owned string.
Returns the element symbol, without isotope or charge notation. Invalid atom
identifiers raise `BoundsError`.
"""
atomic_symbol(m::Molecule, atom::Integer) = _atomic_symbol(m, _atom_index(m, atom))
atomic_symbol(atom::AtomView) = atomic_symbol(atom.molecule, atom.index)

"""
    atomic_numbers(m::Molecule) -> Vector{Int}

Return an owned array of atomic numbers in native atom order.
Entry i+1 describes zero-based atom i. An empty molecule gives an empty array.
The entire array is produced in one native call.
"""
atomic_numbers(m::Molecule) = _atomic_numbers(m)::Vector{Int}

"""
    isotopes(m::Molecule) -> Vector{UInt32}

Return owned unsigned isotope labels in native atom order.
Zero denotes an unlabelled atom. Entry i+1 describes zero-based atom i. Unlike
Python's signed integer representation, the full native UInt32 range is preserved.
"""
isotopes(m::Molecule) = _isotopes(m)

"""
    nbonds(m::Molecule, atom::Integer) -> Integer
    nbonds(atom::AtomView) -> Integer
    nbonds(m::Molecule) -> Vector{Int}

Return native bond-order sums, not the number of distinct bonds.
Implicit hydrogen bonds are excluded. A double bond contributes two and a triple
bond three. Aromatic atoms use underlying Kekule bond orders; these values are
not fractional aromatic bond orders. The no-atom form returns an owned array.
Invalid zero-based atom identifiers raise `BoundsError`.
"""
nbonds(m::Molecule, atom::Integer) = _nbonds(m, _atom_index(m, atom))
nbonds(atom::AtomView) = nbonds(atom.molecule, atom.index)
nbonds(m::Molecule) = _bond_order_sums(m)

"""
    saturated(m::Molecule, atom::Integer) -> Bool
    saturated(atom::AtomView) -> Bool
    saturated(m::Molecule) -> Vector{Bool}

Return whether native bond-order sum equals connection count.
This is a graph property, not a geometry or valence-validity test. Aromatic atoms
use underlying Kekule bond orders. The no-atom form returns an owned array.
Invalid zero-based atom identifiers raise `BoundsError`.
"""
saturated(m::Molecule, atom::Integer) = _saturated(m, _atom_index(m, atom))
saturated(atom::AtomView) = saturated(atom.molecule, atom.index)
saturated(m::Molecule) = _saturated_atoms(m)

"""
    unsaturation(m::Molecule, atom::Integer) -> Integer
    unsaturation(atom::AtomView) -> Integer
    unsaturation(m::Molecule) -> Vector{Int}

Return native bond-order sum minus connection count for each requested atom.
This is not molecular degree of unsaturation or a ring count. Implicit hydrogens
are excluded; aromatic atoms use Kekule orders. The no-atom form returns an owned
array. Invalid zero-based atom identifiers raise `BoundsError`.
"""
unsaturation(m::Molecule, atom::Integer) = _unsaturation(m, _atom_index(m, atom))
unsaturation(atom::AtomView) = unsaturation(atom.molecule, atom.index)
unsaturation(m::Molecule) = _unsaturation_values(m)

"""
    net_formal_charge(m::Molecule) -> Integer

Return the sum of formal charges over all atoms and fragments.
This is independent of any partial-charge calculation.
"""
net_formal_charge(m::Molecule) = _net_formal_charge(m)

"""
    number_formal_charges(m::Molecule) -> Integer

Return the number of atoms with a nonzero formal charge.
Opposite charges count separately even when net formal charge is zero.
"""
number_formal_charges(m::Molecule) = _number_formal_charges(m)

"""
    has_formal_charges(m::Molecule) -> Bool

Return whether any atom has a nonzero formal charge.
A charge-separated molecule may have formal charges despite zero net charge.
"""
has_formal_charges(m::Molecule) = _has_formal_charges(m)

"""
    number_isotopic_atoms(m::Molecule) -> Integer

Return the number of atoms carrying nonzero isotope labels.
All labels count, including labels used as application markers.
"""
number_isotopic_atoms(m::Molecule) = _number_isotopic_atoms(m)

const _hybridization_symbols = (:unspecified, :s, :sp, :sp2, :sp3, :sp2d, :sp3d, :sp3d2, :other)

"""
    hybridization(m::Molecule, atom::Integer) -> Symbol
    hybridization(atom::AtomView) -> Symbol
    hybridization(m::Molecule) -> Vector{Symbol}

Return native RDKit-like hybridisation assignments as Julia symbols.
Values are :unspecified, :s, :sp, :sp2, :sp3, :sp2d, :sp3d, :sp3d2 and :other.
Uses molecular connectivity and aromaticity, not atomic coordinates. No state is
stored on the atom. These are native LillyMol assignments, not a guarantee of
complete RDKit equivalence. The no-atom form computes all atoms in one native
call and returns an owned array. Invalid atom identifiers raise `BoundsError`.
"""
hybridization(m::Molecule, atom::Integer) =
    _hybridization_symbols[_hybridization(m, _atom_index(m, atom)) + 1]
hybridization(atom::AtomView) = hybridization(atom.molecule, atom.index)
hybridization(m::Molecule) = Symbol[_hybridization_symbols[i+1] for i in (_hybridizations(m)::Vector{Int})]

"""
    bond_conjugation(m::Molecule) -> Vector{Bool}

Return owned graph-based conjugation flags in bonds(m) order.
One flag per undirected bond; pair with bond snapshots using `zip(bonds(m),
bond_conjugation(m))`. Aromaticity is perceived as needed. Handles neutral and
charge-separated nitro forms. This is not a geometry-based orbital assessment.
Recompute after bond-order or topology edits. No bonds gives an empty array.
"""
bond_conjugation(m::Molecule) = _bond_conjugation(m)

const _partial_charge_methods = (:abraham, :gasteiger, :gasteiger_rdkit, :huckel, :gasteiger_huckel)

"""
    partial_charges(m::Molecule; method=:gasteiger) -> Vector{Float32}
    partial_charges(m::Molecule, method::Symbol) -> Vector{Float32}

Compute independently owned partial charges in native atom order.
Methods are :abraham, :gasteiger (corrected historical LillyMol/SYBYL parameters),
:gasteiger_rdkit (RDKit-compatible parameterisation), :huckel and :gasteiger_huckel.
No standardisation, atom insertion or fragment selection is performed. Native
perception caches may be populated. Values are not stored on the molecule.
Only charges on existing atoms are returned; implicit-hydrogen charges are not
separate entries, so the returned sum need not equal the net formal charge.
Native algorithm limitations remain, including unsupported elements or structures.
Invalid methods, empty molecules and calculation failures raise `ArgumentError`.
"""
function partial_charges(m::Molecule; method=:gasteiger)
    method isa Symbol || throw(ArgumentError("partial-charge method must be a Symbol; use one of $(_partial_charge_methods)"))
    code = findfirst(==(method), _partial_charge_methods)
    isnothing(code) && throw(ArgumentError("unknown partial-charge method $(repr(method)); use one of $(_partial_charge_methods)"))
    result = _partial_charges(m, Int32(code - 1))
    isnothing(result) && throw(ArgumentError("partial charge calculation failed: empty molecule or unsupported structure (method=$method)"))
    return result
end
partial_charges(m::Molecule, method::Symbol) = partial_charges(m; method)

export attached_heteroatom_count

"""
    attached_heteroatom_count(m::Molecule, atom::Integer) -> Int
    attached_heteroatom_count(atom::AtomView) -> Int
    attached_heteroatom_count(m::Molecule) -> Vector{Int}

Count directly bonded neighbours whose atomic numbers are neither 1 nor 6.
Counts atoms, not bond orders: a double-bonded O contributes one. Implicit and
explicit H are excluded. The no-atom form returns an owned array in one native
call, with entry i+1 describing zero-based atom i. Empty input gives an empty
array. Invalid atom identifiers raise `BoundsError`.
"""
attached_heteroatom_count(m::Molecule, atom::Integer) =
    Int(_attached_heteroatom_count(m,_atom_index(m,atom)))
attached_heteroatom_count(atom::AtomView) = attached_heteroatom_count(atom.molecule,atom.index)
attached_heteroatom_count(m::Molecule) = _attached_heteroatom_counts(m)::Vector{Int}
