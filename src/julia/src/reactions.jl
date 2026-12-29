export Reaction, apply_reaction, apply_reaction!, build_from_textproto!, build_from_smirks!, to_textproto
export number_sidechains, number_sidechains_requiring_reagents
export set_find_kekule_forms_for_bad_valence!, set_reachable_product_semantics!
export reachable_product_semantics, set_one_embedding_per_start_atom!

function _reaction_unique_option(unique_embeddings)
    (isnothing(unique_embeddings) || unique_embeddings isa Bool) ||
        throw(ArgumentError("unique_embeddings must be Bool or nothing"))
    return Int32(isnothing(unique_embeddings) ? -1 : Int(unique_embeddings))
end

"""
    Reaction(filename::AbstractString; unique_embeddings=nothing)
    Reaction(; textproto::AbstractString, directory=".", unique_embeddings=nothing)
    Reaction(; smirks::AbstractString, unique_embeddings=nothing)

Create a reusable reaction from a file, textproto text or SMIRKS.
Scaffold-only reactions, fixed reagents embedded in the definition, and external
sidechain reagents supplied to `apply_reaction` are supported. Legacy reaction
files are not accepted. Use `smirks` for inline SMIRKS with the native parser's
limitations (see [`build_from_smirks!`](@ref)). Use the `textproto` keyword to construct directly from text; `directory` supplies the base directory
for referenced query files. See [`build_from_textproto!`](@ref).

`unique_embeddings=nothing` preserves the file's query settings. `true` or
`false` overrides suppression of embeddings covering the same atom set. Other query conditions remain as specified in the definition unless explicitly
changed by a matching setter. Use `name(reaction)` to retrieve the reaction's name.

Apply with `products = apply_reaction(reaction, molecule)`. Products are owned
molecules; each transformation starts from the original input. The reaction has
mutable search state: do not apply the same object concurrently.
"""
struct Reaction
    native::_NativeReaction
    function Reaction(filename::AbstractString; unique_embeddings=nothing)
        native = _NativeReaction(_reaction_unique_option(unique_embeddings))
        reaction = new(native)
        read_proto!(reaction, filename) || throw(ArgumentError(_reaction_error(native)))
        return reaction
    end
    function Reaction(; textproto=nothing, smirks=nothing, directory::AbstractString=".",
                      unique_embeddings=nothing)
        (isnothing(textproto) != isnothing(smirks)) ||
            throw(ArgumentError("Specify exactly one of textproto or smirks"))
        source = isnothing(smirks) ? textproto : smirks
        source isa AbstractString || throw(ArgumentError("Reaction source must be a string"))
        !isnothing(smirks) && directory != "." &&
            throw(ArgumentError("directory applies only to textproto construction"))
        native = _NativeReaction(_reaction_unique_option(unique_embeddings))
        reaction = new(native)
        ok = isnothing(smirks) ? build_from_textproto!(reaction, source; directory) :
                               build_from_smirks!(reaction, source)
        ok || throw(ArgumentError(_reaction_error(native)))
        return reaction
    end
end

"""
    read_proto!(reaction::Reaction, filename::AbstractString) -> Bool

Replace a reaction from a textproto file, retaining the previous reaction on failure.
Explicit matching and chemistry overrides persist. Return `false` for read, parse,
construction failures; diagnostics go to stderr.
Referenced query files are resolved by the native reaction reader.
"""
function read_proto!(reaction::Reaction, filename::AbstractString)
    occursin('\0', filename) && throw(ArgumentError("filename must not contain NUL"))
    ok = _reaction_read(reaction.native, String(filename))
    ok || println(stderr, _reaction_error(reaction.native))
    return ok
end

"""
    name(reaction::Reaction) -> String

Return the name stored in a reaction file.
"""
name(reaction::Reaction) = _reaction_name(reaction.native)

"""
    apply_reaction(reaction::Reaction, molecule::Molecule; deduplicate=true) -> Vector{Molecule}
    apply_reaction(reaction::Reaction, molecules::AbstractVector{<:Molecule}; deduplicate=true)

Generate independent products at each scaffold embedding without changing the input graph.
Fixed reagent combinations are enumerated when present. A nonmatching molecule
returns an empty vector. Bulk input is processed in one native call and returns
a vector of product vectors in starting-molecule order, including empty groups.

`deduplicate=true` retains the first product for each native unique SMILES within
one starting molecule. No cache persists across calls or across bulk rows.
`false` retains repeated products. Query match restrictions still apply.
Inputs retain their structures, names, isotopes, maps and stereochemistry;
searches may populate native cached properties. Products follow native reaction
name handling, with no Julia-added suffix or implicit standardisation.
Native transformation failures or empty inputs raise an exception; bulk failures
report a one-based row and return no partial results. Successful native products
are not additionally filtered for valence or aromaticity preservation.
"""
function apply_reaction(reaction::Reaction, molecule::Molecule; deduplicate::Bool=true,
                        reagents=nothing, max_products=nothing)
    supplied = _reaction_reagents(reaction, reagents)
    result = _reaction_one(reaction.native, molecule, deduplicate, supplied, _reaction_product_limit(max_products))
    isnothing(result) && error(_reaction_error(reaction.native))
    return result
end
function apply_reaction(reaction::Reaction, molecules::AbstractVector{<:Molecule};
                        deduplicate::Bool=true, reagents=nothing, reagent_sets=nothing,
                        max_products=nothing)
    input = molecules isa Vector ? molecules : collect(molecules)
    paired = !isnothing(reagent_sets)
    paired && !isnothing(reagents) &&
        throw(ArgumentError("Specify either shared reagents or paired reagent_sets, not both"))
    supplied = paired ? _reaction_reagent_sets(reaction, input, reagent_sets) :
                        _reaction_reagents(reaction, reagents)
    result = _reaction_many(reaction.native, input, deduplicate, supplied,
                            _reaction_product_limit(max_products), paired)
    if isnothing(result)
        message = "Reaction failed at row $(_reaction_error_row(reaction.native)): $(_reaction_error(reaction.native))"
        _reaction_argument_error(reaction.native) && throw(ArgumentError(message))
        error(message)
    end
    return result
end

"""
    substructure_search(reaction::Reaction, molecule::Molecule) -> Integer
    substructure_search(reaction::Reaction, molecule::Molecule, results::SubstructureResults) -> Integer

Search a reaction's scaffold without generating products.
Uses the reaction's query restrictions and embedding override. The explicit
results form replaces saved embeddings, including clearing them on a nonmatch.
Empty molecules return zero matches. Count semantics follow native query/global
constraints and need not equal the number of saved embeddings.
"""
substructure_search(reaction::Reaction, molecule::Molecule) =
    _reaction_count(reaction.native, molecule)
substructure_search(reaction::Reaction, molecule::Molecule, results::SubstructureResults) =
    _reaction_search(reaction.native, molecule, results.native)

"""
    matches(reaction::Reaction, molecule::Molecule) -> Bool

Return whether the molecule satisfies a reaction's scaffold query.
Does not generate products or alter the query's matching limits. Empty molecules
return false. The reaction retains mutable search state and must be used serially.
"""
matches(reaction::Reaction, molecule::Molecule) = substructure_search(reaction, molecule) > 0

"""
    embeddings(reaction::Reaction, molecule::Molecule) -> Vector{Vector{Int}}

Return owned vectors of zero-based matched atom identifiers for a reaction scaffold.
No products are generated. These vectors have the same query-atom order as native
search results. The outer and inner arrays are one-based; stored atom identifiers
are zero-based. No matches gives an empty vector. Editing the vectors cannot
change the native search results.
"""
function embeddings(reaction::Reaction, molecule::Molecule)
    results = SubstructureResults()
    substructure_search(reaction, molecule, results)
    return embeddings(results)
end

"""
    apply_reaction(reaction::Reaction, molecule::Molecule, embedding::AbstractVector; deduplicate=true)

Generate products at one selected scaffold embedding.
Pass a vector returned by `embeddings(reaction, molecule)` or `results[i]` after
searching the reaction. Values are zero-based atom identifiers in query order;
this is not an embedding index or an unordered atom set.

The selected-site call reruns the scaffold search and verifies the complete
ordered embedding before applying the transformation. Invalid identifiers,
wrong lengths, duplicates, nonmatches, or vectors no longer accepted under the
current molecule/query settings raise `ArgumentError`. Existing bulk enumeration
still searches only once per parent. Fixed reagent combinations at the selected
site are enumerated and `deduplicate` applies within this call. Return an owned
product vector, preserving the input, as for the other `apply_reaction` forms.
"""
function apply_reaction(reaction::Reaction, molecule::Molecule, embedding::AbstractVector;
                        deduplicate::Bool=true, reagents=nothing, max_products=nothing)
    supplied = _reaction_reagents(reaction, reagents)
    isempty(embedding) && throw(ArgumentError("embedding must not be empty"))
    count = natoms(molecule)
    all(atom -> atom isa Integer && !(atom isa Bool) &&
                0 <= atom < count && atom <= typemax(Int32), embedding) ||
        throw(ArgumentError("embedding must contain valid zero-based integer atom identifiers"))
    selected = Int32.(collect(embedding))
    result = _reaction_selected(reaction.native, molecule, selected, deduplicate, supplied,
                                _reaction_product_limit(max_products))
    if isnothing(result)
        message = _reaction_error(reaction.native)
        _reaction_invalid_embedding(reaction.native) && throw(ArgumentError(message))
        error(message)
    end
    return result
end


"""
    build_from_textproto!(reaction::Reaction, text::AbstractString; directory=".") -> Bool

Replace a reaction from textproto text without changing it on failure.
Parse and construct a temporary native reaction, then replace the previous one
only on success. Explicit matching and chemistry overrides persist. External
sidechain definitions can be loaded before supplying reagents for application.

`directory` supplies a base for relative `query_file` references, without writing
a temporary file. Native lookup first checks the query path relative to the
current working directory, then this directory; environment variables in query
paths are expanded by the native reader. The default is the current directory.
Return false on parse/construction failures, with diagnostics on stderr.
"""
function build_from_textproto!(reaction::Reaction, text::AbstractString;
                              directory::AbstractString=".")
    (isempty(directory) || occursin('\0', directory)) &&
        throw(ArgumentError("directory must be nonempty and must not contain NUL"))
    # Native query lookup accepts an owning filename, rather than a directory.
    # This is only a lookup base; no file is created.
    filename = joinpath(abspath(directory), "__julia_reaction__.textproto")
    ok = _reaction_build_text(reaction.native, String(text), filename)
    ok || println(stderr, _reaction_error(reaction.native))
    return ok
end

"""
    to_textproto(reaction::Reaction) -> String

Export the loaded reaction definition as a textproto string.
For textproto inputs, the owned string preserves all accepted fields, including stereochemistry
not yet emitted by the native reaction exporter. SMIRKS construction stores the
native export, so it retains that exporter's limitations. Comments/formatting
are not preserved. Explicit chemistry flags update this definition. Matching overrides
(`unique_embeddings`, maximum matches and one embedding per start atom) are
separate and must be reapplied when reconstructing an exported definition.
Query-file references remain references; supply a suitable `directory` when
reconstructing text with relative paths. Referenced files are not embedded.

```julia
text = to_textproto(reaction)
rebuilt = Reaction(; textproto=text)
```
"""
function to_textproto(reaction::Reaction)
    result = _reaction_to_textproto(reaction.native)
    isnothing(result) && error(_reaction_error(reaction.native))
    return result
end


"""
    number_sidechains(reaction::Reaction) -> Integer

Return the total number of sidechain roles, including fixed-reagent roles.
Sidechain roles follow their order in the reaction definition.
"""
number_sidechains(reaction::Reaction) = Int(_reaction_sidechains(reaction.native))

"""
    number_sidechains_requiring_reagents(reaction::Reaction) -> Integer

Return the number of external reagents required for one application.
Supply one molecule per non-fixed sidechain, in definition order, using
`apply_reaction(reaction, scaffold; reagents=[...])`. Fixed roles are omitted.
The returned count does not change after applying the reaction.
"""
number_sidechains_requiring_reagents(reaction::Reaction) = Int(_reaction_required(reaction.native))

function _reaction_reagents(reaction::Reaction, reagents)
    required = number_sidechains_requiring_reagents(reaction)
    supplied = isnothing(reagents) ? Molecule[] : reagents
    supplied isa AbstractVector{<:Molecule} ||
        throw(ArgumentError("reagents must be a vector of Molecule objects; use [reagent] for one role"))
    length(supplied) == required ||
        throw(ArgumentError("Reaction requires $required external reagent(s), got $(length(supplied)); omit fixed-reagent roles"))
    for (i, molecule) in enumerate(supplied)
        natoms(molecule) > 0 || throw(ArgumentError("Reagent $i is empty"))
    end
    return supplied isa Vector ? supplied : collect(supplied)
end

"""
    apply_reaction(reaction, scaffold; reagents=[reagent1, ...], deduplicate=true)
    apply_reaction(reaction, scaffolds; reagents=[reagent1, ...], deduplicate=true)
    apply_reaction(reaction, scaffold, embedding; reagents=[reagent1, ...], deduplicate=true)

Supply one reagent for each external sidechain role, in reaction-definition order.
Omit roles with fixed reagents; they are used automatically. The wrong count,
non-molecule entries and empty reagents raise `ArgumentError`. With no admitted
reagent match (including native reagent-preparation rejection), return no products.
A bulk call returns an empty group per parent in that case, while still rejecting
empty parents. Scaffold searching itself never requires supplied reagents.

All admitted reagent embeddings are enumerated, respecting query restrictions
and any explicit `process_hit_number`. This enables regioisomer generation even
if `make_new_reagent_for_each_hit` was absent or false in the definition.
Deduplication applies across combinations within each parent (or selected-site
call). Bulk input uses the same supplied molecules for every scaffold; it is not
a Cartesian product of reagent libraries. Reagents are prepared once per bulk
call, inside C++. They are copied natively for matching/preparation, not copied
across the Julia boundary, and are removed on success, nonmatch or failure.
Fixed reagents survive. Inputs remain unchanged and no supplied reagent becomes
part of the exported definition or persists to a later call.
"""
apply_reaction


function _reaction_product_limit(value)
    isnothing(value) && return Int32(-1)
    value isa Integer && !(value isa Bool) && 0 <= value <= typemax(Int32) ||
        throw(ArgumentError("max_products must be nothing or a non-negative Int32 integer"))
    return Int32(value)
end

# Normalize containers of references, not Molecule values. Type/count validation
# is Julia-only; C++ checks emptiness while processing rows, avoiding a native
# call for each reagent in a large paired batch.
function _reaction_reagent_sets(reaction, molecules, sets)
    sets isa AbstractVector || throw(ArgumentError("reagent_sets must be a vector of reagent tuples or vectors"))
    length(sets) == length(molecules) ||
        throw(ArgumentError("reagent_sets must have one row per scaffold"))
    required = number_sidechains_requiring_reagents(reaction)
    result = Vector{Vector{Molecule}}(undef, length(sets))
    for (i, row) in enumerate(sets)
        (row isa Tuple || row isa AbstractVector) ||
            throw(ArgumentError("Reagent row $i must be a tuple or vector"))
        length(row) == required ||
            throw(ArgumentError("Reagent row $i requires $required external molecule(s), got $(length(row))"))
        all(molecule -> molecule isa Molecule, row) ||
            throw(ArgumentError("Reagent row $i must contain only Molecule objects"))
        result[i] = Molecule[row...]
    end
    return result
end

"""
    build_from_smirks!(reaction::Reaction, text::AbstractString) -> Bool

Replace a reaction from inline SMIRKS without changing it on failure.
Uses LillyMol's existing SMIRKS parser, not a broader compatibility layer. Pass
nonempty `reactants>>products` text; file shorthand and agent sections are not
supported here. Explicit atom mapping is preferable. Chirality and other SMIRKS
features follow the native parser's limitations; use a LillyMol textproto when
precise reaction behaviour is important. No parser-global switches are changed.

A successful build retains the native textproto export as its exportable
definition. Matching overrides remain separate; explicit chemistry flag
overrides are included in that definition. Rebuild failure
preserves the previous native reaction and definition. Constructors also accept
`Reaction(; smirks=text)`. See the trxn documentation for SMIRKS recommendations.
"""
function build_from_smirks!(reaction::Reaction, text::AbstractString)
    ok = _reaction_build_smirks(reaction.native, String(text))
    ok || println(stderr, _reaction_error(reaction.native))
    return ok
end

"""
    apply_reaction!(reaction::Reaction, molecule::Molecule; reagents=nothing) -> Integer

Apply a reaction across its matched sites in place and return the native count.
This is cumulative application to one molecule, not product enumeration. Uses
native in-place matching, including inactive-site filtering. Supplied reagents
are prepared and cleaned up as usual. Every sidechain must have exactly one
prepared reagent embedding; ambiguous reagents or multiple fixed choices raise
`ArgumentError` before the molecule is modified. Empty input is an argument error.

Zero means no application, including a nonmatching reagent or native failure.
Native failure can leave the molecule partially modified: there is no copy or
rollback. Check the result and discard/rebuild a failed molecule when necessary.
Overlapping matches and stereochemical behaviour follow the native method.
Product limits and deduplication do not apply to this mutating operation.
"""
function apply_reaction!(reaction::Reaction, molecule::Molecule; reagents=nothing)
    supplied = _reaction_reagents(reaction, reagents)
    result = _reaction_in_place(reaction.native, molecule, supplied)
    result < 0 && throw(ArgumentError(_reaction_error(reaction.native)))
    return Int(result)
end

"""
    apply_reaction(reaction, scaffolds; reagent_sets=[(reagent1, ...), ...], max_products=nothing)

Apply paired scaffold/reagent rows in one native call.
Each row contains one molecule per external role, omitting fixed roles. Rows may
be tuples or vectors. Counts/types are checked before generation. Native errors
identify a one-based row and return no partial result; empty reagent molecules
are argument errors. Outputs remain grouped by scaffold and all inputs remain
unchanged. Supplied reagents are cleaned up between rows and on failure.
`reagent_sets` and shared `reagents` are mutually exclusive. No Cartesian product
of the input rows is formed.

All non-mutating `apply_reaction` forms accept `max_products=nothing` (unlimited)
or a non-negative Int32 integer. The limit counts retained products after
optional deduplication and applies independently per parent or selected-site
call. Zero returns no products. Generation stops when the count is reached;
query searches and reagent preparation are not themselves capped. Truncation
retains native enumeration order and is not random sampling. A full-sized result
alone does not establish that additional products were available.
"""
apply_reaction


"""
    set_find_kekule_forms_for_bad_valence!(reaction::Reaction, enabled::Bool=true)

Control the native attempt to repair bad valence through a different Kekule form.
This is the native specialised repair for over-valent carbon in six-membered
rings, not a general valence fixer or an aromaticity-preservation guarantee.
The flag is per reaction, persists across successful file/text/SMIRKS rebuilds,
and is written to the exported definition. Explicit false also persists.
Returns the reaction for chaining. Native application/failure semantics are unchanged.
"""
function set_find_kekule_forms_for_bad_valence!(reaction::Reaction, enabled::Bool=true)
    _reaction_repair_kekule(reaction.native, enabled)
    return reaction
end

"""
    set_reachable_product_semantics!(reaction::Reaction, enabled::Bool=true)

Control retention of atoms reachable from kept product anchors during fragment removal.
True selects the native RDKit-like reachable-product policy; false selects
historical whole-fragment removal. This changes chemical output, not just speed.
The flag is per reaction, persists across successful file/text/SMIRKS rebuilds,
and is written to exported textproto. Explicit false also persists.
Returns the reaction for chaining.
"""
function set_reachable_product_semantics!(reaction::Reaction, enabled::Bool=true)
    _reaction_set_reachable(reaction.native, enabled)
    return reaction
end

"""
    reachable_product_semantics(reaction::Reaction) -> Bool

Return whether the reaction uses reachable-product fragment removal.
Reflects the loaded definition unless an explicit setter has overridden it.
"""
reachable_product_semantics(reaction::Reaction) = _reaction_reachable(reaction.native)

"""
    set_one_embedding_per_start_atom!(reaction::Reaction, enabled::Bool=true)

Control whether each starting atom can yield only one embedding in reaction queries.
Matches Python's reaction-wide setter: it affects scaffold and sidechain queries.
It does not redo fixed reagent embeddings that were prepared while loading the
reaction. It affects subsequent searches, including supplied reagent matching.
Other constraints, such as atom-set uniqueness and symmetry, still apply.

The explicit override persists across successful file/text/SMIRKS rebuilds and
is reapplied after loading. It is separate from the exported definition, like
other matching overrides. Returns the reaction for chaining.
"""
function set_one_embedding_per_start_atom!(reaction::Reaction, enabled::Bool=true)
    _reaction_one_per_start(reaction.native, enabled)
    return reaction
end

"""
    set_find_unique_embeddings_only!(reaction::Reaction, enabled::Bool=true)

Control suppression of scaffold embeddings covering the same atom set.
Changes the same policy as the constructor's `unique_embeddings` option. It is
not a general symmetry-equivalence test and does not alter sidechain queries.
The override persists across successful rebuilds and remains separate from the
exported definition. Returns the reaction for chaining.
"""
function set_find_unique_embeddings_only!(reaction::Reaction, enabled::Bool=true)
    _reaction_unique(reaction.native, enabled)
    return reaction
end

"""
    set_max_matches_to_find!(reaction::Reaction, count)

Request a positive maximum number of matches per scaffold query component.
The count must fit Int32; booleans are rejected. Native hit-count/global
constraints can require searching beyond this limit. It is not a hard cap on
products: use `max_products` for that. Sidechain query limits are unchanged.
The explicit override persists across successful rebuilds and remains separate
from exported textproto. Returns the reaction for chaining.
"""
function set_max_matches_to_find!(reaction::Reaction, count)
    count isa Integer && !(count isa Bool) && 0 < count <= typemax(Int32) ||
        throw(ArgumentError("count must be a positive integer fitting Int32"))
    _reaction_max_matches(reaction.native, Int32(count))
    return reaction
end
