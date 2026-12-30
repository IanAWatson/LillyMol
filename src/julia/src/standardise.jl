export ChemicalStandardisation, configure!, activate_all!, active, standardise!
export reduce_to_largest_fragment_carefully!, remove_all_chiral_centres!, remove_isotopes!
export revert_all_directional_bonds_to_non_directional!

"""
    ChemicalStandardisation(rules=String[])

Create a reusable chemical standardisation object with an ordered list of rules.
With no arguments no transformations are enabled, matching Python `Standardise`.
Use `ChemicalStandardisation("all")` for the CLI's `-g all` configuration.
A string is one `-g` argument; pass a vector for multiple arguments, e.g.
`["all", "-nitro"]`. Strings are not split, so EXT paths may contain spaces.
CLI modifiers such as `EXT:...`, `APP=...`, `KETO`, `ENOL`, `usmi`, and exclusions
are handled by the native CLI parser. Invalid configuration raises `ArgumentError`.
The special CLI argument `help` is rejected because it would terminate Julia;
use `fileconv -g help` for the native rule list.

Apply the configured rules with [`standardise!`](@ref):

```julia
standardisation = ChemicalStandardisation("all")
molecule = Molecule()
build_from_smiles!(molecule, "C[N+](=O)[O-]")
changes = standardise!(standardisation, molecule)
smiles(molecule)  # "CN(=O)=O"
```

`standardise!(standardisation, molecule)` modifies the molecule in place and
returns the native transformation count, not the number of changed atoms.
Construct once and reuse across molecules. Standardisation changes chemical
representations and sometimes atom counts, isotope labels or chirality. Prepare
molecules before searching; atom identifiers and saved embeddings can become stale
when atoms are removed or reordered. Concurrent standardisation calls have no
thread-safety guarantee: the native implementation uses mutable statistics and
global settings.
"""
struct ChemicalStandardisation
    native::_NativeStandardisation
    function ChemicalStandardisation(rules=String[])
        object = new(_NativeStandardisation())
        configure!(object, rules) || throw(ArgumentError("Invalid chemical standardisation configuration"))
        return object
    end
end

"""
    configure!(standardisation::ChemicalStandardisation, rules) -> Bool

Replace the standardisation configuration without discarding it on failure.
Accept one string or a vector of strings in CLI `-g` order. An empty vector
replaces the configuration with an inactive object. Unknown rules or incompatible
rule combinations return `false`, retaining the previous valid configuration.
Invalid argument types, empty strings, embedded NULs and `help` raise `ArgumentError`.
"""
function configure!(standardisation::ChemicalStandardisation, rules)
    entries = rules isa AbstractString ? [String(rules)] :
              rules isa AbstractVector && all(x -> x isa AbstractString, rules) ? String.(rules) :
              throw(ArgumentError("rules must be a string or vector of strings"))
    for entry in entries
        (isempty(entry) || entry == "help" || occursin('\0', entry)) &&
            throw(ArgumentError("Empty, NUL-containing and help directives cannot be used in Julia; use fileconv -g help"))
    end
    return _standardise_configure(standardisation.native, entries)
end

"""
    activate_all!(standardisation::ChemicalStandardisation)

Enable all built-in standardisation rules, retaining other configured settings.
Returns the object. This is Python's `Standardise.activate_all` with a Julia
mutation name. Built-in all does not automatically load the distributed EXT
rules. For conflicting forward/reverse preferences, configure an explicit ordered
rule list instead. Invalid combinations raise `ArgumentError`.
"""
function activate_all!(standardisation::ChemicalStandardisation)
    _standardise_activate_all(standardisation.native) ||
        throw(ArgumentError("Conflicting rules after activate_all!; use configure! with exclusions"))
    return standardisation
end

"""
    active(standardisation::ChemicalStandardisation) -> Bool

Return whether chemical standardisation is enabled on the object.
This is the native active flag; individual rules can all be excluded while the
object still reports enabled. An empty configuration is inactive.
"""
active(standardisation::ChemicalStandardisation) = _standardise_active(standardisation.native)

"""
    standardise!(standardisation::ChemicalStandardisation, molecule::Molecule) -> Integer

Apply enabled standardisations and return the native transformation count.
This count is not the number of changed atoms. Inactive objects and empty molecules
return zero. Names are retained unless CLI APP modifiers request changes. Normal
rule interactions and tautomer choices are those of the C++ implementation;
standardisation is not a general guarantee of chemical equivalence or valence repair.
"""
standardise!(standardisation::ChemicalStandardisation, molecule::Molecule) =
    _standardise_process(standardisation.native, molecule)

"""
    reduce_to_largest_fragment_carefully!(molecule::Molecule)

Keep the fragment chosen by LillyMol's careful largest-fragment selection.
Uses the native organic-fragment preference and tie-breaking, not a plain maximum
atom-count rule. Empty and single-fragment molecules are allowed. Returns the
molecule, rather than Python's native integer status. Atom numbers can change;
discard previous embeddings and atom/bond snapshots before further processing.
"""
function reduce_to_largest_fragment_carefully!(molecule::Molecule)
    _reduce_largest_carefully(molecule)
    return molecule
end

"""
    remove_all_chiral_centres!(molecule::Molecule)

Remove tetrahedral chiral-centre objects and return the molecule.
This does not remove double-bond directional information. Unlike Python's method,
which returns a count, this mutation returns the molecule for chaining.
"""
function remove_all_chiral_centres!(molecule::Molecule)
    _remove_chiral_centres(molecule)
    return molecule
end

"""
    remove_isotopes!(molecule::Molecule; unset_implicit_h=true)

Clear isotope labels from all atoms and return the molecule.
By default implicit-hydrogen information on affected atoms is unset, matching
Python's `remove_isotopes` default. Set `unset_implicit_h=false` to avoid an
unconditional reset. Native isotope clearing can still relax a fixed H flag
when the stored H count agrees with normal valence.
Unlike Python's count-returning method, this returns the molecule for chaining.
"""
function remove_isotopes!(molecule::Molecule; unset_implicit_h::Bool=true)
    _remove_isotopes(molecule, unset_implicit_h)
    return molecule
end

"""
    remove_isotopes!(molecule::Molecule, atoms::AbstractVector{<:Integer}; unset_implicit_h=true)

Clear isotope labels only on selected zero-based atoms and return the molecule.
Other labels are preserved. Validate all atom IDs before mutation; duplicates
are ignored and an empty selection is a no-op. Invalid IDs raise `BoundsError`.
By default implicit-H information is unset only on atoms whose nonzero label
was cleared, matching the all-atoms overload. Set `unset_implicit_h=false` to
avoid an unconditional reset; native isotope clearing can still relax a fixed H
flag when its count agrees with normal valence. No atoms are removed or
renumbered. Recompute derived snapshots after changes; molecule and atom
metadata keys are retained.
"""
function remove_isotopes!(molecule::Molecule, atoms::AbstractVector{<:Integer}; unset_implicit_h::Bool=true)
    indices = _unique_atom_indices(molecule, atoms)
    isempty(indices) || _remove_selected_isotopes(molecule, indices, unset_implicit_h)
    return molecule
end

"""
    revert_all_directional_bonds_to_non_directional!(molecule::Molecule)

Remove directional bond marks and return the molecule.
This removes double-bond stereochemical encoding, independently of tetrahedral
chiral centres. The mutation returns the molecule for chaining.
"""
function revert_all_directional_bonds_to_non_directional!(molecule::Molecule)
    _remove_directional_bonds(molecule)
    return molecule
end
