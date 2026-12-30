export atomic_weight, atomic_exact_masses, molecular_weight_ignore_isotopes
export lone_pair_count, pi_electrons, first_atom_with_isotope, label_atoms_by_atom_number!
export compute_aromaticity_if_needed!, find_kekule_form!

"""
    atomic_weight(m::Molecule, atom::Integer) -> Float64
    atomic_weight(atom::AtomView) -> Float64
    atomic_weight(m::Molecule) -> Vector{Float64}

Return native average element masses for explicit atoms, excluding attached H.
Isotope labels and formal charge do not change the element mass. This is not
whole-molecule molecular weight. The no-atom form returns an owned array in one
native call. Native zero masses for unknown/dummy elements are retained. Invalid
zero-based atom IDs raise `BoundsError`.
"""
atomic_weight(m::Molecule, atom::Integer) = Float64(_atomic_weight(m,_atom_index(m,atom)))
atomic_weight(atom::AtomView) = atomic_weight(atom.molecule,atom.index)
atomic_weight(m::Molecule) = _atomic_weights(m)::Vector{Float64}

"""
    exact_mass(m::Molecule, atom::Integer) -> Union{Nothing,Float64}
    exact_mass(atom::AtomView) -> Union{Nothing,Float64}

Return native monoisotopic element mass for one atom, or nothing if unavailable.
Excludes implicit/attached H and ignores isotope labels and charge: this is an
element-table mass, not an isotope-specific mass or electron-mass correction.
Invalid zero-based IDs raise `BoundsError`. The existing `exact_mass(m)` form
continues to return whole-molecule mass including implicit H, with native zero
on failure. Use `atomic_exact_masses(m)` for a one-call per-atom array.
"""
function exact_mass(m::Molecule, atom::Integer)
    value = Float64(_atomic_exact_mass(m,_atom_index(m,atom)))
    return value == 0 ? nothing : value
end
exact_mass(atom::AtomView) = exact_mass(atom.molecule,atom.index)

"""
    atomic_exact_masses(m::Molecule) -> Vector{Union{Nothing,Float64}}

Return owned per-atom native monoisotopic element masses in one native call.
Entry i+1 describes zero-based atom i. Unsupported masses are nothing, not zero.
Like the atomic exact_mass overload, excludes attached H, ignores isotope labels
and does not correct for electron mass. Empty input returns an empty array.
"""
function atomic_exact_masses(m::Molecule)
    raw = _atomic_exact_masses(m)::Vector{Float64}
    return Union{Nothing,Float64}[value == 0 ? nothing : value for value in raw]
end

"""
    molecular_weight_ignore_isotopes(m::Molecule) -> Float64

Return native average molecular weight ignoring isotope masses but retaining H counts.
Includes all components and current implicit H. Unlike `molecular_weight(m)`,
this does not erase labels on a copy and recompute fixed hydrogen counts. Thus
[13C] weighs as a carbon atom here, whereas the label-normalising helper weighs
it as methane. Neither function interprets the isotope number as a nuclear mass.
Native unsupported-element handling returns zero and may issue diagnostics.
No label or fixed-H flag is changed.
"""
molecular_weight_ignore_isotopes(m::Molecule) = Float64(_molecular_weight_ignore_isotopes(m))

_electron_result(value) = value < 0 ? nothing : Int(value)
function _electron_array(m::Molecule, pi::Bool)
    raw = _electron_counts(m,pi)::Vector{Int}
    return Union{Nothing,Int}[_electron_result(value) for value in raw]
end

"""
    lone_pair_count(m::Molecule, atom::Integer) -> Union{Nothing,Int}
    lone_pair_count(atom::AtomView) -> Union{Nothing,Int}
    lone_pair_count(m::Molecule) -> Vector{Union{Nothing,Int}}

Return native lone-pair counts, with nothing for unsupported or inconsistent cases.
Zero is a successful zero count. Uses native bond order, charge, valence and H
rules, not a quantum calculation; unusual elements/valences may be unsupported.
The no-atom form fills owned per-atom data in one native call. Invalid zero-based
IDs raise `BoundsError`. Native diagnostics may be emitted on chemical failure.
Unlike Python's convenience wrapper, failed calculations are not silently zero.
"""
lone_pair_count(m::Molecule, atom::Integer) =
    _electron_result(_electron_count(m,_atom_index(m,atom),false))
lone_pair_count(atom::AtomView) = lone_pair_count(atom.molecule,atom.index)
lone_pair_count(m::Molecule) = _electron_array(m,false)

"""
    pi_electrons(m::Molecule, atom::Integer) -> Union{Nothing,Int}
    pi_electrons(atom::AtomView) -> Union{Nothing,Int}
    pi_electrons(m::Molecule) -> Vector{Union{Nothing,Int}}

Return native per-atom pi-electron estimates, or nothing when unavailable.
This uses native element/charge/connection/H rules; it is not a molecular orbital
population or just the count of double bonds. Native rules can clamp strange
chemistry to zero. Unsupported elements or an invalid electron budget give
nothing. The no-atom form returns an owned array in one native call. Invalid IDs
raise `BoundsError`. Python's convenience wrapper returns zero on native failure.
"""
pi_electrons(m::Molecule, atom::Integer) =
    _electron_result(_electron_count(m,_atom_index(m,atom),true))
pi_electrons(atom::AtomView) = pi_electrons(atom.molecule,atom.index)
pi_electrons(m::Molecule) = _electron_array(m,true)

"""
    first_atom_with_isotope(m::Molecule, label::Integer) -> Union{Nothing,Int}

Return the first zero-based atom with an isotope label, or nothing if absent.
Accepts the full UInt32 range, excluding Bool. Zero finds the first unlabelled
atom. Ties follow native atom order. Maps are independent. Python returns -1
rather than nothing for an absent label.
"""
function first_atom_with_isotope(m::Molecule, label)
    atom = Int(_first_atom_with_isotope(m,_isotope_value(label)))
    return atom < 0 ? nothing : atom
end

"""
    label_atoms_by_atom_number!(m::Molecule)

Replace isotope labels with zero-based atom identifiers and return m.
Every atom is relabelled, including atom zero whose old label is cleared. Atom
zero normally appears unlabelled in SMILES. This is a diagnostic labelling
operation, not isotope-preserving chemistry. Maps/coordinates and atom ordering
are retained. Native isotope setters invalidate affected caches. Empty input is
allowed. Old label snapshots remain owned but no longer describe m.
"""
function label_atoms_by_atom_number!(m::Molecule)
    _label_atoms_by_atom_number(m)
    return m
end

"""
    compute_aromaticity_if_needed!(m::Molecule)

Ensure native aromaticity perception is populated and return m.
Uses the current LillyMol aromaticity model; repeated calls reuse existing
perception. Empty input is allowed. This explicit bang operation updates derived
state, not atom IDs, labels or connectivity. It is not general Kekule repair or
chemical standardisation. Python returns a native status instead of m.
"""
function compute_aromaticity_if_needed!(m::Molecule)
    _compute_aromaticity_if_needed(m)
    return m
end

function _aromatic_mask(values::AbstractVector, size::Integer, description)
    length(values) == size || throw(ArgumentError("$description requires $size 0/1 flags; got $(length(values))"))
    all(v -> v isa Integer && (v == 0 || v == 1),values) ||
        throw(ArgumentError("$description flags must be Bool or integer 0/1"))
    return Int32[v for v in values]
end

"""
    find_kekule_form!(m::Molecule, aromatic_atoms::AbstractVector;
                      aromatic_bonds=nothing) -> Bool

Attempt native Kekule assignment for explicitly requested aromatic atoms and bonds.
The atom input is a per-atom 0/1 mask of length natoms(m), not an atom-ID list.
Bool/BitVector masks and integer flags are accepted. Optional bond flags have
length nedges(m) in current native bond-list order. All flags and lengths are
validated before mutation and copied, since native code can update its masks.
Bond flags can additionally mark their endpoints for processing. Empty masks for
an empty molecule succeed. The caller's mask arrays are unchanged.

Returns true for native success and false for failure, unlike usual m-returning
mutators. This can change bond orders/H handling and invalidate views, IDs,
embeddings and snapshots; derived caches are discarded on either result. Failure
is not transactional and may leave chemical changes. Copy explicitly first if
rollback is required. This is not canonical Kekule SMILES generation or an
aromaticity detector; a repair mask does not prove the requested aromaticity is
possible. Nonempty acyclic molecules can return false even for an all-zero mask.
Native perception settings and diagnostics apply.
"""
function find_kekule_form!(m::Molecule, aromatic_atoms::AbstractVector; aromatic_bonds=nothing)
    atoms = _aromatic_mask(aromatic_atoms,natoms(m),"atom mask")
    use_bonds = aromatic_bonds !== nothing
    bonds = if !use_bonds
        Int32[]
    elseif aromatic_bonds isa AbstractVector
        _aromatic_mask(aromatic_bonds,nedges(m),"bond mask")
    else
        throw(ArgumentError("aromatic_bonds must be a vector or nothing"))
    end
    return _find_kekule_form(m,atoms,bonds,use_bonds)
end
