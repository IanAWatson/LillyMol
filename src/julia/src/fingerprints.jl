export FingerprintGenerator, Fingerprint, FingerprintCollection, fingerprint, fingerprints
export tanimoto, fingerprint_distance, fingerprint_distances, nearest_neighbours

function _fingerprint_integer(value, argument; minimum=0)
    value isa Integer && !(value isa Bool) && minimum <= value <= typemax(Int32) ||
        throw(ArgumentError("$argument must be an integer in $minimum:typemax(Int32)"))
    return Int32(value)
end

"""
    FingerprintGenerator(; kind=:standard, preprocess=true, radius=3,
                         atom_type="UST:Z", fixed_width=0, include_hydrogens=true)

Create a reusable generator backed by the native GFP context.
`:standard` selects the standard path, MACCS-key and molecular-property composite.
`:ec` selects counted sparse EC fingerprints with configurable radius/atom typing;
`:formula` selects the native counted formula fingerprint. `fixed_width>0` folds
EC/formula features to a binary bitvector of that width, discarding counts.
Formula fingerprints optionally include counts of atoms bearing hydrogens.

`preprocess=true` matches Python GFPContext's default: copy the molecule, reduce
to the careful largest fragment, remove tetrahedral/directional stereochemistry,
and apply built-in chemical standardisation. Inputs remain unchanged.
`preprocess=false` skips that copy/preparation and fingerprints the supplied graph;
native calculations can populate cached properties. No EXT rules are implicit.
Options irrelevant to a selected kind must retain their defaults. Generators are
mutable native calculation state: use them serially. Fingerprints retain their
context after a generator is collected.
"""
struct FingerprintGenerator
    native::_NativeFingerprintGenerator
    function FingerprintGenerator(; kind=:standard, preprocess::Bool=true, radius=3,
                                  atom_type::AbstractString="UST:Z", fixed_width=0,
                                  include_hydrogens::Bool=true)
        kind in (:standard, :ec, :formula) || throw(ArgumentError("kind must be :standard, :ec or :formula"))
        radius = _fingerprint_integer(radius, "radius")
        width = _fingerprint_integer(fixed_width, "fixed_width")
        (isempty(atom_type) || occursin('\0', atom_type) || atom_type == "help") &&
            throw(ArgumentError("atom_type must be a nonempty atom-typing specification"))
        if kind != :ec && (radius != 3 || atom_type != "UST:Z")
            throw(ArgumentError("radius and atom_type apply only to :ec"))
        end
        kind == :standard && width != 0 && throw(ArgumentError("fixed_width applies only to :ec and :formula"))
        kind != :formula && !include_hydrogens && throw(ArgumentError("include_hydrogens applies only to :formula"))
        code = kind == :standard ? 1 : kind == :ec ? 2 : 3
        native = _NativeFingerprintGenerator(Int32(code), radius, String(atom_type), width,
                                             preprocess, include_hydrogens)
        _fingerprint_ready(native) || error("Cannot initialise fingerprint generator; check atom typing and options")
        new(native)
    end
end

"""
    Fingerprint

An owned fingerprint with its generation context retained.
Create with [`fingerprint`](@ref). Similarity requires matching kind, parameters,
representation and preprocessing policy, even across separate generators.
This opaque object does not expose mutable bit arrays.
"""
struct Fingerprint
    native::_NativeFingerprint
end

"""
    FingerprintCollection

A packed native fingerprint collection in input-molecule order.
Create with [`fingerprints`](@ref). `length` and `isempty` inspect row count;
this is a search collection, not an indexable Julia vector of fingerprint objects.
Use collection row numbers with [`fingerprint_distance`](@ref),
[`fingerprint_distances`](@ref), and [`nearest_neighbours`](@ref).
Rows and returned neighbour indices are one-based; molecule atom identifiers stay
zero-based. Keep the input molecule vector if names or structures are needed.
The collection owns its storage/context and does not depend on molecule lifetimes.
"""
struct FingerprintCollection
    native::_NativeFingerprintCollection
end
Base.length(collection::FingerprintCollection) = Int(_fingerprint_size(collection.native))
Base.isempty(collection::FingerprintCollection) = length(collection) == 0

"""
    fingerprint(generator::FingerprintGenerator, molecule::Molecule) -> Fingerprint

Generate one owned fingerprint from a molecule.
Empty molecules or native generation failures raise an exception. Preparation is
controlled by the generator; no atom numbers are returned or shifted.
"""
function fingerprint(generator::FingerprintGenerator, molecule::Molecule)
    result = _fingerprint_one(generator.native, molecule)
    isnothing(result) && error("Fingerprint generation failed for '$(name(molecule))' (empty molecules are not supported)")
    return Fingerprint(result)
end

"""
    fingerprints(generator::FingerprintGenerator, molecules::AbstractVector{<:Molecule})

Generate a packed collection in one native call without per-molecule Julia calls.
Rows retain the input order. An empty vector gives an empty collection. A native
failure reports the one-based row and returns no partial collection. The native
preparation path copies molecules only when `preprocess=true`.
"""
function fingerprints(generator::FingerprintGenerator, molecules::AbstractVector{<:Molecule})
    input = molecules isa Vector ? molecules : collect(molecules)
    result = _fingerprint_many(generator.native, input)
    if isnothing(result)
        row = Int(_fingerprint_error_row(generator.native))
        error("Fingerprint generation failed at row $row (empty molecules are not supported)")
    end
    return FingerprintCollection(result)
end

function _fingerprint_row(collection::FingerprintCollection, row::Integer)
    1 <= row <= length(collection) || throw(BoundsError(collection, row))
    return Int32(row - 1)
end
function _checked_fingerprint_distance(value)
    isfinite(value) || throw(ArgumentError("Incompatible fingerprint configurations or native distance failure"))
    return value
end

"""
    fingerprint_distance(lhs::Fingerprint, rhs::Fingerprint) -> Float32
    fingerprint_distance(collection::FingerprintCollection, i::Integer, j::Integer) -> Float32

Return the native GFP distance, one minus similarity.
For EC/formula this is native counted Tanimoto (or binary when folded). Standard
GFP uses the native weighted composite of its component similarities, including
molecular properties; it is not one flattened bitvector Tanimoto.
Collection indices are one-based. Incompatible protocols raise `ArgumentError`;
invalid row indices raise `BoundsError`.
"""
fingerprint_distance(lhs::Fingerprint, rhs::Fingerprint) =
    _checked_fingerprint_distance(_fingerprint_distance(lhs.native, rhs.native))
function fingerprint_distance(collection::FingerprintCollection, i::Integer, j::Integer)
    a, b = _fingerprint_row(collection, i), _fingerprint_row(collection, j)
    return _checked_fingerprint_distance(_fingerprint_row_distance(collection.native, a, b))
end

"""
    tanimoto(lhs::Fingerprint, rhs::Fingerprint) -> Float32
    tanimoto(collection::FingerprintCollection, i::Integer, j::Integer) -> Float32

Return native fingerprint similarity, one minus fingerprint distance.
See [`fingerprint_distance`](@ref) for counted, binary and composite semantics.
"""
tanimoto(lhs::Fingerprint, rhs::Fingerprint) = 1f0 - fingerprint_distance(lhs, rhs)
tanimoto(collection::FingerprintCollection, i::Integer, j::Integer) =
    1f0 - fingerprint_distance(collection, i, j)

"""
    fingerprint_distances(query::Fingerprint, targets::FingerprintCollection) -> Vector{Float32}
    fingerprint_distances(targets::FingerprintCollection, query_row::Integer) -> Vector{Float32}

Compute distances to every collection row inside one native loop.
Output order matches the collection. The row-query form includes its own zero
distance; a standalone query is compared with every entry, including duplicates.
An external query against an empty collection returns an empty vector.
Incompatible protocols raise `ArgumentError`. Arrays own their storage.
"""
function fingerprint_distances(query::Fingerprint, targets::FingerprintCollection)
    result = _fingerprint_distances(query.native, targets.native)
    isnothing(result) && throw(ArgumentError("Incompatible fingerprint configurations"))
    all(isfinite, result) || error("Native fingerprint distance calculation failed")
    return result
end
function fingerprint_distances(targets::FingerprintCollection, query_row::Integer)
    row = _fingerprint_row(targets, query_row)
    result = _fingerprint_row_distances(targets.native, row)
    isnothing(result) && error("Native fingerprint distance calculation failed")
    all(isfinite, result) || error("Native fingerprint distance calculation failed")
    return result
end

function _fingerprint_neighbour_records(payload)
    isnothing(payload) && throw(ArgumentError("Incompatible fingerprint configurations"))
    indices, distances = payload
    all(isfinite, distances) || error("Native nearest-neighbour calculation failed")
    return [(index=Int(indices[i]), distance=distances[i]) for i in eachindex(indices)]
end

"""
    nearest_neighbours(query::Fingerprint, targets::FingerprintCollection; k=10)
    nearest_neighbours(targets::FingerprintCollection, query_row::Integer; k=10)

Find the nearest collection rows using the native GFP search implementation.
Return owned `(index, distance)` named tuples sorted by increasing distance, with
collection index breaking ties. Indices are one-based and distances are Float32.
The row-query form excludes that row, retaining other duplicate fingerprints.
A standalone query searches every row. `k` must be a non-negative Int32 integer;
zero or an empty target returns an empty vector, and an oversized k is harmless.
No Julia callback occurs for each candidate. Incompatible protocols raise
`ArgumentError`; invalid query rows raise `BoundsError`.
"""
function nearest_neighbours(query::Fingerprint, targets::FingerprintCollection; k=10)
    count = _fingerprint_integer(k, "k")
    return _fingerprint_neighbour_records(_fingerprint_nearest(query.native, targets.native, count))
end
function nearest_neighbours(targets::FingerprintCollection, query_row::Integer; k=10)
    row = _fingerprint_row(targets, query_row)
    count = _fingerprint_integer(k, "k")
    return _fingerprint_neighbour_records(_fingerprint_row_nearest(targets.native, row, count))
end
