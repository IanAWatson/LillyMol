export SubstructureQuery, SubstructureResults, build_from_smarts!, read_proto!
export substructure_search, matches, embeddings, number_embeddings, hits_found, reset!
export set_find_unique_embeddings_only!, set_max_matches_to_find!

"""
    SubstructureQuery(; unique_embeddings=nothing, max_matches=nothing)
    SubstructureQuery(smarts; unique_embeddings=nothing, max_matches=nothing)

Create an owned substructure query from SMARTS, or an empty query to populate later.
SMARTS includes LillyMol extensions. Invalid SMARTS in the constructor raises
`ArgumentError`; searching an uninitialised query also raises `ArgumentError`.

Options leave native query settings unchanged when `nothing`. Set
`unique_embeddings=true` to suppress embeddings covering the same atom set,
and `max_matches=n` to request an early stopping limit. Options persist across
successful rebuilds. A query loaded from a proto retains its settings unless an
option explicitly overrides them. Query objects hold mutable search state and
must not be shared by simultaneous searches.
"""
struct SubstructureQuery
    native::_NativeQuery
    function SubstructureQuery(; unique_embeddings=nothing, max_matches=nothing)
        query = new(_NativeQuery())
        if !isnothing(unique_embeddings)
            unique_embeddings isa Bool || throw(ArgumentError("unique_embeddings must be Bool or nothing"))
            set_find_unique_embeddings_only!(query, unique_embeddings)
        end
        if !isnothing(max_matches)
            set_max_matches_to_find!(query, max_matches)
        end
        return query
    end
end
function SubstructureQuery(smarts::AbstractString; kwargs...)
    query = SubstructureQuery(; kwargs...)
    build_from_smarts!(query, smarts) || throw(ArgumentError("Invalid SMARTS: $smarts"))
    return query
end

"""
    build_from_smarts!(query::SubstructureQuery, smarts::AbstractString) -> Bool

Build a substructure query from SMARTS without replacing it on failure.
Return `false` for invalid SMARTS, leaving any previous valid query usable.
No C++ query object is copied during a rebuild.
"""
build_from_smarts!(query::SubstructureQuery, smarts::AbstractString) =
    _query_build(query.native, smarts, false)

"""
    read_proto!(query::SubstructureQuery, filename::AbstractString) -> Bool

Load a query from a LillyMol textproto file.
Return `false` on an open or parse failure and retain any previous valid query.
This accepts query messages, not reaction files or command-line `-q` prefixes.
"""
read_proto!(query::SubstructureQuery, filename::AbstractString) =
    _query_build(query.native, filename, true)

"""
    set_find_unique_embeddings_only!(query::SubstructureQuery, enabled::Bool=true)

Control whether embeddings covering the same atom set are collapsed.
This is an atom-set criterion, not a general symmetry-equivalence criterion.
The override applies to future rebuilds too. Returns the query for chaining.
"""
function set_find_unique_embeddings_only!(query::SubstructureQuery, enabled::Bool=true)
    _query_unique(query.native, enabled)
    return query
end

"""
    set_max_matches_to_find!(query::SubstructureQuery, count::Integer)

Request a positive maximum number of matches per query component.
The count must fit a C++ integer. As in Python, native hit-count constraints may
prevent early stopping; this is not a hard limit for arbitrary composite queries.
The setting persists across rebuilds. Returns the query for chaining.
"""
function set_max_matches_to_find!(query::SubstructureQuery, count)
    count isa Integer && !(count isa Bool) && 0 < count <= typemax(Int32) ||
        throw(ArgumentError("count must be a positive integer fitting Int32"))
    _query_max(query.native, Int32(count))
    return query
end

"""
    SubstructureResults()

Create reusable storage for substructure search results.
Pass this object to [`substructure_search`](@ref). Each search replaces the
previous contents. `length(results)`, iteration and `results[i]` access saved
embeddings. Collection positions are one-based; their atom identifiers remain
zero-based. Returned vectors own their storage and survive reuse of the results.
"""
struct SubstructureResults
    native::_NativeResults
    SubstructureResults() = new(_NativeResults())
end

function _require_ready(query::SubstructureQuery)
    _query_ready(query.native) || throw(ArgumentError("Build or load a query before searching"))
end

"""
    substructure_search(query::SubstructureQuery, molecule::Molecule) -> Integer
    substructure_search(query::SubstructureQuery, molecule::Molecule, results::SubstructureResults) -> Integer

Search a molecule and return the LillyMol match count.
The three-argument form replaces `results` with the saved embeddings. The
returned count follows native query/global hit constraints; do not assume it
always equals the number of saved embeddings for every kind of query.

```julia
query = SubstructureQuery("CO")
results = SubstructureResults()
for molecule in slurp("input.smi")
    if substructure_search(query, molecule, results) > 0
        println(name(molecule), " ", embeddings(results))
    end
end
```
"""
function substructure_search(query::SubstructureQuery, molecule::Molecule)
    _require_ready(query)
    return _query_count(query.native, molecule)
end
function substructure_search(query::SubstructureQuery, molecule::Molecule, results::SubstructureResults)
    _require_ready(query)
    return _query_search(query.native, molecule, results.native)
end

"""
    matches(query::SubstructureQuery, molecule::Molecule) -> Bool

Return whether the molecule satisfies the query.
Uses the same search settings as `substructure_search`; it does not change the
query's match limit. Set `max_matches=1` when appropriate for existence searches.
"""
matches(query::SubstructureQuery, molecule::Molecule) = substructure_search(query, molecule) > 0

"""
    number_embeddings(results::SubstructureResults) -> Integer

Return the number of saved embeddings in the results.
Equivalent to Julia's `length(results)`.
"""
number_embeddings(results::SubstructureResults) = _results_count(results.native)

"""
    hits_found(results::SubstructureResults) -> Integer

Return the native hit count recorded during the search.
The count can differ from the number of saved embeddings for specialised queries.
"""
hits_found(results::SubstructureResults) = _results_hits(results.native)

"""
    reset!(results::SubstructureResults)

Clear saved embeddings and search counters for reuse.
Returns the results object. Normal searches already reset their results argument.
"""
function reset!(results::SubstructureResults)
    _results_reset(results.native)
    return results
end

Base.length(results::SubstructureResults) = Int(number_embeddings(results))
Base.firstindex(::SubstructureResults) = 1
Base.lastindex(results::SubstructureResults) = length(results)
Base.eltype(::Type{SubstructureResults}) = Vector{Int}
Base.IteratorSize(::Type{SubstructureResults}) = Base.HasLength()
function Base.getindex(results::SubstructureResults, index::Integer)
    1 <= index <= length(results) || throw(BoundsError(results, index))
    return _results_embedding(results.native, Int32(index - 1))
end
function Base.iterate(results::SubstructureResults, index=1)
    index > length(results) && return nothing
    return results[index], index + 1
end

"""
    embeddings(results::SubstructureResults) -> Vector{Vector{Int}}
    embeddings(query::SubstructureQuery, molecule::Molecule) -> Vector{Vector{Int}}

Return owned vectors of zero-based matched atom identifiers.
The results form copies all embeddings in one native call. The query form first
runs a search using temporary results. No matches gives an empty vector. The
outer and inner Julia arrays are one-based; their stored atom identifiers are not
shifted. The vectors remain valid after resetting results or discarding the query
and molecule. Mutating returned vectors cannot change native search results.
"""
embeddings(results::SubstructureResults) = _results_embeddings(results.native)
function embeddings(query::SubstructureQuery, molecule::Molecule)
    results = SubstructureResults()
    substructure_search(query, molecule, results)
    return embeddings(results)
end
