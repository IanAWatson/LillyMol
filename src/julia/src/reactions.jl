export Reaction, apply_reaction, build_from_textproto!, to_textproto
export number_sidechains, number_sidechains_requiring_reagents

function _reaction_unique_option(unique_embeddings)
    (isnothing(unique_embeddings) || unique_embeddings isa Bool) ||
        throw(ArgumentError("unique_embeddings must be Bool or nothing"))
    return Int32(isnothing(unique_embeddings) ? -1 : Int(unique_embeddings))
end

"""
    Reaction(filename::AbstractString; unique_embeddings=nothing)
    Reaction(; textproto::AbstractString, directory=".", unique_embeddings=nothing)

Load a reusable transformation from a LillyMol reaction textproto.
Scaffold-only reactions, fixed reagents embedded in the definition, and external
sidechain reagents supplied to `apply_reaction` are supported. Legacy reaction
files and SMIRKS strings are not accepted by this interface. Use the `textproto`
keyword to construct directly from text; `directory` supplies the base directory
for referenced query files. See [`build_from_textproto!`](@ref).

`unique_embeddings=nothing` preserves the file's query settings. `true` or
`false` overrides suppression of embeddings covering the same atom set. Other
query conditions, including symmetry suppression and match limits, remain as
specified in the file. Use `name(reaction)` to retrieve the reaction's name.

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
    function Reaction(; textproto::AbstractString, directory::AbstractString=".",
                      unique_embeddings=nothing)
        native = _NativeReaction(_reaction_unique_option(unique_embeddings))
        reaction = new(native)
        build_from_textproto!(reaction, textproto; directory) ||
            throw(ArgumentError(_reaction_error(native)))
        return reaction
    end
end

"""
    read_proto!(reaction::Reaction, filename::AbstractString) -> Bool

Replace a reaction from a textproto file, retaining the previous reaction on failure.
The constructor's embedding override persists. Return `false` for read, parse,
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
function apply_reaction(reaction::Reaction, molecule::Molecule; deduplicate::Bool=true, reagents=nothing)
    supplied = _reaction_reagents(reaction, reagents)
    result = _reaction_one(reaction.native, molecule, deduplicate, supplied)
    isnothing(result) && error(_reaction_error(reaction.native))
    return result
end
function apply_reaction(reaction::Reaction, molecules::AbstractVector{<:Molecule}; deduplicate::Bool=true, reagents=nothing)
    input = molecules isa Vector ? molecules : collect(molecules)
    supplied = _reaction_reagents(reaction, reagents)
    result = _reaction_many(reaction.native, input, deduplicate, supplied)
    isnothing(result) && error("Reaction failed at row $(_reaction_error_row(reaction.native)): $(_reaction_error(reaction.native))")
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
                        deduplicate::Bool=true, reagents=nothing)
    supplied = _reaction_reagents(reaction, reagents)
    isempty(embedding) && throw(ArgumentError("embedding must not be empty"))
    count = natoms(molecule)
    all(atom -> atom isa Integer && !(atom isa Bool) &&
                0 <= atom < count && atom <= typemax(Int32), embedding) ||
        throw(ArgumentError("embedding must contain valid zero-based integer atom identifiers"))
    selected = Int32.(collect(embedding))
    result = _reaction_selected(reaction.native, molecule, selected, deduplicate, supplied)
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
only on success. The constructor's embedding override persists. External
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
The owned string preserves all accepted proto fields, including stereochemistry
not yet emitted by the native reaction exporter. Comments/formatting are not
preserved. This exports the definition, not native search state: constructor
`unique_embeddings` overrides are separate and must be reapplied when rebuilding.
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
