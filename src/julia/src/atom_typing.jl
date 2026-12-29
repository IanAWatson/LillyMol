export AtomTyping, atom_typing_specification, assign_atom_types, assign_atom_types!

"""
    AtomTyping(specification::AbstractString="UST:AY")

Create a reusable native atom typer from a LillyMol specification.
The default UST:AY combines aromaticity and heavy-halogen-compressed atomic number.
Other supported native specifications include `z`, `UST:Z`, composed UST types,
ring/shell qualifiers, `EXT:file.textproto`, and configured `PP` pharmacophores.
No standardisation or largest-fragment selection is applied automatically.

Use `assign_atom_types(typer, molecule)` or pass a molecule vector for one native
bulk call. Returned UInt32 arrays own their storage. Inputs are preserved by the
non-bang method; PP requires a native molecule copy because its assigners may
change charges. Other schemes compute directly without that copy. The bang
variant uses native in-place behaviour, matching Python.

Invalid specifications raise ArgumentError. Help variants are rejected rather
than exiting Julia. External/PP data use native file and environment lookup;
missing resources cause configuration failure. Reuse a typer serially because
it can contain mutable substructure-query state.
"""
struct AtomTyping
    native::_NativeAtomTyping
    function AtomTyping(specification::AbstractString="UST:AY")
        native = _NativeAtomTyping()
        typer = new(native)
        configure!(typer, specification) || throw(ArgumentError(_atom_typing_error(native)))
        return typer
    end
end

"""
    configure!(typer::AtomTyping, specification::AbstractString) -> Bool

Replace atom typing without changing the previous configuration on failure.
A fresh native specification is built before swapping it into the typer, so UST
bits, shell settings and loaded queries do not accumulate across reconfiguration.
Return false for invalid specifications or missing data, with diagnostics on
stderr. Empty, NUL-containing and process-exiting help forms are rejected.
"""
function configure!(typer::AtomTyping, specification::AbstractString)
    ok = _atom_typing_configure(typer.native, String(specification))
    ok || println(stderr, _atom_typing_error(typer.native))
    return ok
end

"""
    atom_typing_specification(typer::AtomTyping) -> String

Return the accepted atom-typing specification as an owned string.
This retains the original text, including UST spelling and file references;
it does not use the native string formatter, which cannot describe every mode.
Referenced external files are not embedded or copied into this string.
"""
atom_typing_specification(typer::AtomTyping) = _atom_typing_specification(typer.native)

"""
    assign_atom_types(typer::AtomTyping, molecule::Molecule) -> Vector{UInt32}
    assign_atom_types(typer::AtomTyping, molecules::AbstractVector{<:Molecule}) -> Vector{Vector{UInt32}}

Assign owned UInt32 atom-type arrays while preserving input molecules.
Entry `atom+1` corresponds to zero-based atom `atom`; no atom identifiers are
renumbered. The native UInt32 arithmetic/overflow semantics are retained.
All fragments are included. Bulk input runs inside C++ without copying molecules
across the boundary; only pharmacophore typing needs a temporary native molecule
copy. Other modes can populate derived caches, but do not change the input graph.

Empty molecules return UInt32[] and an empty input vector returns an empty typed
vector of vectors. Native failure raises an exception; bulk failures identify a
one-based row and return no partial result. External query order and ring-basis
choices follow native LillyMol behaviour. Compute again after molecular edits.
"""
assign_atom_types(typer::AtomTyping, molecule::Molecule) = _assign_atom_types(typer, molecule, true)
assign_atom_types(typer::AtomTyping, molecules::AbstractVector{<:Molecule}) = _assign_atom_types(typer, molecules, true)

"""
    assign_atom_types!(typer::AtomTyping, molecule::Molecule) -> Vector{UInt32}
    assign_atom_types!(typer::AtomTyping, molecules::AbstractVector{<:Molecule}) -> Vector{Vector{UInt32}}

Assign atom types using native in-place behaviour without preserving copies.
This matches Python AtomTypingSpecification.assign_atom_types. Pharmacophore
charge assignment can modify formal charges, isotopes or chirality according to
its native configuration. Common UST/named schemes only compute derived caches.
Results, indexing and error handling otherwise match `assign_atom_types`.
On failure, earlier bulk rows or the current native operation may already have
modified molecules. Repeated references are processed in input order.
"""
assign_atom_types!(typer::AtomTyping, molecule::Molecule) = _assign_atom_types(typer, molecule, false)
assign_atom_types!(typer::AtomTyping, molecules::AbstractVector{<:Molecule}) = _assign_atom_types(typer, molecules, false)

function _assign_atom_types(typer, molecule::Molecule, preserve)
    result = _atom_typing_one(typer.native, molecule, preserve)
    isnothing(result) && error(_atom_typing_error(typer.native))
    return result
end
function _assign_atom_types(typer, molecules::AbstractVector{<:Molecule}, preserve)
    input = molecules isa Vector ? molecules : collect(molecules)
    result = _atom_typing_many(typer.native, input, preserve)
    isnothing(result) && error("Atom typing failed at row $(_atom_typing_error_row(typer.native)): $(_atom_typing_error(typer.native))")
    return result
end
