export AtomView, atom_number

"""
    AtomView(m::Molecule, atom::Integer)

Create a view of a zero-based atom that keeps its parent molecule alive.
Property access reflects current isotope, charge and coordinate edits. Structural edits,
including rebuilding or reordering the molecule, invalidate all existing views.
Bounds checks catch removed indices, but cannot detect reordering or replacement
with another molecule of the same size. Do not structurally edit during iteration.
Use `collect(m)` for a vector of views, not independent atom copies.
"""
struct AtomView
    molecule::Molecule
    index::Int32
    AtomView(m::Molecule, atom::Integer) = new(m, _atom_index(m, atom))
end

"""
    atom_number(atom::AtomView) -> Int

Return the zero-based identifier of an atom view.
This is an identifier in the parent molecule, not a one-based Julia position.
"""
atom_number(atom::AtomView) = Int(atom.index)

# Delegate through the checked molecule API; never retain a native Atom pointer.
for getter in (:atomic_number, :formal_charge, :isotope, :is_aromatic,
               :implicit_hydrogens, :explicit_hydrogens, :hcount, :ncon, :connections)
    @eval begin
        @doc """
            $($getter)(atom::AtomView)

        Read this property through the atom view's parent molecule.
        Structural edits invalidate views; invalid indices raise `BoundsError`.
        """
        $getter(atom::AtomView) = $getter(atom.molecule, atom.index)
    end
end

"""
    length(m::Molecule) -> Int

Return the number of atoms yielded by molecule iteration.
"""
Base.length(m::Molecule) = Int(natoms(m))
Base.eltype(::Type{<:Molecule}) = AtomView
Base.IteratorSize(::Type{<:Molecule}) = Base.HasLength()
Base.IteratorEltype(::Type{<:Molecule}) = Base.HasEltype()

"""
    iterate(m::Molecule[, state])

Iterate over parent-owned `AtomView` objects in native atom order.
Atom identifiers are zero-based. Do not structurally edit the molecule during
iteration. No atom copies or derived chemical calculations are needed.
"""
function Base.iterate(m::Molecule, state::Int=0)
    state >= natoms(m) && return nothing
    return (AtomView(m, state), state + 1)
end

"""
    show(io::IO, m::Molecule)

Display the molecule name, atom count and bond count without generating SMILES
or computing aromaticity or rings.
"""
function Base.show(io::IO, m::Molecule)
    print(io, "Molecule(")
    show(io, name(m))
    print(io, ", ", natoms(m), " atoms, ", nedges(m), " bonds)")
end

"""
    show(io::IO, atom::AtomView)

Display the atom identifier, atomic number, isotope and formal charge.
The view must still refer to a valid atom in its parent molecule.
"""
function Base.show(io::IO, atom::AtomView)
    print(io, "AtomView(atom=", atom_number(atom),
          ", atomic_number=", atomic_number(atom),
          ", isotope=", isotope(atom), ", formal_charge=", formal_charge(atom), ")")
end

Base.show(io::IO, ::MIME"text/plain", m::Molecule) = show(io, m)
Base.show(io::IO, ::MIME"text/plain", atom::AtomView) = show(io, atom)


function _shared_atom_view_parent(a::AtomView, b::AtomView)
    (a.molecule === b.molecule || _same_molecule(a.molecule, b.molecule)) ||
        throw(ArgumentError("atom views must belong to the same molecule"))
    return a.molecule
end
