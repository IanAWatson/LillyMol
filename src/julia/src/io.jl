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
    MolReader(filename; file_type=nothing, max_molecules=nothing, keep_sdf_tags::Bool=false)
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
Use `keep_sdf_tags=true` to retain ordered SDF text records for `text_info` and
`sdf_tags`. Python preprocessing and filtering options are not yet exposed.
"""
struct MolReader
    native::_NativeMolReader
    filename::String
    function MolReader(filename::AbstractString; file_type=nothing, max_molecules=nothing, keep_sdf_tags::Bool=false)
        type, limit = _read_options(file_type, max_molecules)
        native = _NativeMolReader(filename, type, limit, keep_sdf_tags)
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
    slurp(filename; file_type=nothing, max_molecules=nothing, keep_sdf_tags::Bool=false) -> Vector{<:Molecule}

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
function slurp(filename::AbstractString; file_type=nothing, max_molecules=nothing, keep_sdf_tags::Bool=false)
    MolReader(filename; file_type, max_molecules, keep_sdf_tags) do reader
        result = _reader_slurp(reader.native)
        isnothing(result) && error("Error reading molecule input '$(filename)'")
        return result
    end
end

export MolWriter

"""
    MolWriter(filename; file_type=nothing, overwrite=false)
    MolWriter(function, filename; kwargs...)

Write molecules using LillyMol SMILES, unique SMILES or SDF output.
`file_type` accepts the same symbols/strings as [`MolReader`](@ref). The default
is inferred from `.smi`, `.usmi` or `.sdf`, falling back to SMILES. A missing or
mismatched suffix is appended, e.g. `out.txt` with `:smi` becomes `out.txt.smi`.
Both ordinary and unique SMILES use the native `.smi` suffix (thus a requested
`unique.usmi` becomes `unique.usmi.smi`). `writer.filename` records the actual
output path. `"-"` writes stdout.

Existing paths are refused unless `overwrite=true`; do not enable overwriting
for a path used by an input reader. Open, write, flush and close errors raise
exceptions. `write(writer, molecule)` returns 1 on success (one molecule, not a
byte count). `flush(writer)` checks buffered output; `close(writer)` flushes and
closes, and is idempotent. Prefer a `do` block to ensure explicit error-checked
cleanup. A native finalizer also closes an unreachable writer, but cannot report
errors to its caller.

```julia
MolWriter("labelled.smi") do writer
    for molecule in slurp("input.smi")
        write(writer, molecule)
    end
end
```
"""
struct MolWriter
    native::_NativeMolWriter
    filename::String
    function MolWriter(filename::AbstractString; file_type=nothing, overwrite::Bool=false)
        type, _ = _read_options(file_type, nothing)
        filename = String(filename)
        isempty(filename) && throw(ArgumentError("output filename must not be empty"))
        if type == 0
            type = endswith(filename, ".sdf") ? 2 : endswith(filename, ".usmi") ? 3 : 1
        end
        suffix = type == 2 ? ".sdf" : ".smi"
        if filename != "-" && !endswith(filename, suffix)
            filename *= endswith(filename, ".") ? suffix[2:end] : suffix
        end
        if filename != "-" && !overwrite && (ispath(filename) || islink(filename))
            throw(ArgumentError("Output '$filename' already exists; use a new path or overwrite=true"))
        end
        native = _NativeMolWriter(filename, Int32(type))
        _writer_isopen(native) || error("Cannot open molecule output '$filename'")
        new(native, filename)
    end
end

function MolWriter(f::Function, filename::AbstractString; kwargs...)
    writer = MolWriter(filename; kwargs...)
    try
        return f(writer)
    finally
        close(writer)
    end
end
"""
    isopen(writer::MolWriter) -> Bool

Return whether the molecule writer is open. This does not test stream health;
write, flush and close report output errors.
"""
Base.isopen(writer::MolWriter) = _writer_isopen(writer.native)
"""
    write(writer::MolWriter, molecule::Molecule) -> Int

Write one molecule and return 1, counting molecules rather than bytes.
Raises on a closed writer or write failure. Use `flush` or `close` to detect
errors deferred by buffering.
"""
function Base.write(writer::MolWriter, molecule::Molecule)
    isopen(writer) || throw(ArgumentError("Molecule writer is closed"))
    _writer_write(writer.native, molecule) || error("Error writing molecule output '$(writer.filename)'")
    return 1
end
"""
    flush(writer::MolWriter)

Flush buffered molecules, raising an exception on failure or a closed writer.
Returns `nothing` on success.
"""
function Base.flush(writer::MolWriter)
    isopen(writer) || throw(ArgumentError("Molecule writer is closed"))
    _writer_flush(writer.native) || error("Error flushing molecule output '$(writer.filename)'")
    return nothing
end
"""
    close(writer::MolWriter)

Flush and close the molecule writer, raising an exception on output failure.
Closing an already closed writer is harmless. Stdout is flushed but not closed.
Returns `nothing` on success.
"""
function Base.close(writer::MolWriter)
    _writer_close(writer.native) || error("Error closing molecule output '$(writer.filename)'")
    return nothing
end
