export MolReader, slurp

function _read_options(file_type, max_molecules)
    type = if isnothing(file_type)
        0
    elseif file_type in (:smi, "smi")
        1
    elseif file_type in (:sdf, "sdf")
        2
    elseif file_type in (:usmi, "usmi")
        3
    else
        throw(ArgumentError("file_type must be nothing, :smi, :sdf or :usmi"))
    end
    limit = if isnothing(max_molecules)
        Int64(-1)
    elseif max_molecules isa Integer && !(max_molecules isa Bool) &&
           0 <= max_molecules <= typemax(Int64)
        Int64(max_molecules)
    else
        throw(ArgumentError("max_molecules must be nothing or a non-negative Int64 integer"))
    end
    return Int32(type), limit
end

"""
    MolReader(filename; file_type=nothing, max_molecules=nothing)
    MolReader(function, filename; kwargs...)

Stream independently owned molecules from a file.
File type is inferred from the filename; unknown suffixes default to SMILES,
matching Python `slurp`. Specify `file_type=:smi`, `:sdf` or `:usmi` to override
inference (the corresponding strings are also accepted). For stdin, use `"-"`
and specify the type explicitly.

`max_molecules=nothing` reads to EOF; a non-negative integer limits the number
returned. Zero opens the file but reads no molecules. The limit never requires
reading the rest of the file. Invalid options raise `ArgumentError`; open and
parse failures raise `ErrorException`. Parse failures discard no earlier yielded
molecules: those remain usable after the reader closes.

Use `close(reader)` for early termination. EOF, a reached limit and read errors
close the file automatically; subsequent iteration over a closed reader is empty.
Julia also closes unreachable readers through their native finalizer. The `do`
form always closes the reader, including when the body throws:

```julia
MolReader("input.smi"; max_molecules=100) do reader
    for molecule in reader
        println(natoms(molecule))
    end
end
```

Julia collections of molecules are one-based. Atom identifiers within each
molecule remain zero-based. The initial reader supports molecule structures;
Python's preprocessing, filtering and SDF metadata options are not yet exposed.
"""
struct MolReader
    native::_NativeMolReader
    filename::String
    function MolReader(filename::AbstractString; file_type=nothing, max_molecules=nothing)
        type, limit = _read_options(file_type, max_molecules)
        native = _NativeMolReader(filename, type, limit)
        _reader_isopen(native) || error("Cannot open molecule input '$(filename)'")
        new(native, String(filename))
    end
end

function MolReader(f::Function, filename::AbstractString; kwargs...)
    reader = MolReader(filename; kwargs...)
    try
        return f(reader)
    finally
        close(reader)
    end
end

Base.isopen(reader::MolReader) = _reader_isopen(reader.native)
Base.close(reader::MolReader) = (_reader_close(reader.native); nothing)
Base.IteratorSize(::Type{MolReader}) = Base.SizeUnknown()
Base.eltype(::Type{MolReader}) = Molecule
function Base.iterate(reader::MolReader, state=nothing)
    isopen(reader) || return nothing
    molecule = _reader_next(reader.native)
    if isnothing(molecule)
        _reader_failed(reader.native) && error("Error reading molecule input '$(reader.filename)'")
        return nothing
    end
    return molecule, nothing
end

"""
    slurp(filename; file_type=nothing, max_molecules=nothing) -> Vector{<:Molecule}

Read molecules in bulk without copying them across the language boundary.
Parsing and array assembly run inside C++ in one call. Each returned molecule
has its own Julia finalizer and remains valid independently of the other entries.
All file-type and limit options have the same meaning as [`MolReader`](@ref).
An empty file or zero limit returns an empty vector. Open or parse errors raise
`ErrorException`; a parse error discards the partial result. Unlike Python's
`slurp`, failures raise an exception rather than returning `None`.

```julia
molecules = slurp("input.smi"; max_molecules=100)
for molecule in molecules
    println(smiles(molecule))
end
```
"""
function slurp(filename::AbstractString; file_type=nothing, max_molecules=nothing)
    MolReader(filename; file_type, max_molecules) do reader
        result = _reader_slurp(reader.native)
        isnothing(result) && error("Error reading molecule input '$(filename)'")
        return result
    end
end
