export DescriptorCalculator, descriptor_names, descriptors, descriptors!

"""
    DescriptorCalculator(; groups="all")

Create a reusable iwdescr calculator with optional descriptor-group selection.
Apply it with [`descriptors`](@ref) to preserve input molecules, or
[`descriptors!`](@ref) for the faster in-place path. Group names are the CLI `-O`
names. Supply one string or an ordered vector, e.g. `groups=["all", "-gasteiger"]`
or `groups=["ncon", "gasteiger"]`. Optional groups start disabled before applying
this selection; core descriptors always remain enabled. `groups=String[]` or
`"none"` selects only the core. The default matches Python's all-family IWDescr.

Initialisation loads the standard charge and donor/acceptor queries using the
native default environment lookup (`LILLYMOL_HOME` and the supported corporate
data environment). The native setup requires `LILLYMOL_HOME`; the launcher sets it. Missing data or unknown
groups raise an exception; `help` is rejected rather than exiting Julia.
Construct once and reuse serially: one calculator cannot serve concurrent calls.
No molecular preprocessing is applied automatically.

```julia
calculator = DescriptorCalculator()
columns = descriptor_names(calculator)
values = descriptors(calculator, molecule)
matrix = descriptors(calculator, molecules)
```
"""
struct DescriptorCalculator
    native::_NativeDescriptorCalculator
    function DescriptorCalculator(; groups="all")
        entries = groups isa AbstractString ? [String(groups)] :
                  groups isa AbstractVector && all(x -> x isa AbstractString, groups) ? String.(groups) :
                  throw(ArgumentError("groups must be a string or vector of strings"))
        any(x -> isempty(x) || occursin('\0', x) || x in ("help", "-help"), entries) &&
            throw(ArgumentError("empty, NUL-containing and help groups are not allowed; use iwdescr -O help"))
        native = _NativeDescriptorCalculator(entries)
        _descriptor_ready(native) || error("Cannot initialise IWDescr; check groups and default charge/donor-acceptor query data under LILLYMOL_HOME")
        new(native)
    end
end

"""
    descriptor_names(calculator::DescriptorCalculator) -> Vector{String}

Return owned descriptor names in exactly the output column order.
Only enabled columns are returned; names use the raw library/Python spelling
(e.g. `natoms`), without the CLI's `w_` prefix. Changing the returned vector does
not affect the calculator. Different group selections can produce different
column sets. Always pair values with names from the same calculator.
"""
descriptor_names(calculator::DescriptorCalculator) = _descriptor_names(calculator.native)

"""
    descriptors(calculator::DescriptorCalculator, molecule::Molecule) -> Vector{Float32}
    descriptors(calculator::DescriptorCalculator, molecules::AbstractVector{<:Molecule}) -> Matrix{Float32}

Compute iwdescr values while preserving the input molecules.
The native library can change formal charges and remove chirality, so this form
uses a temporary C++ molecule copy for each calculation. The bulk form loops
entirely in C++ with one molecule copy at a time. Molecules are rows, descriptor
names are columns, and input order is retained. An empty molecule vector gives a
0-by-number-of-descriptors matrix. Returned arrays own their storage.

Unavailable individual descriptor values are `NaN`, matching Python. Empty
molecules and native calculation failures raise an exception; bulk failures
report the one-based row and return no partial matrix. Use [`descriptors!`](@ref)
when native mutation is acceptable and avoiding molecule copies is important.
"""
function descriptors(calculator::DescriptorCalculator, molecule::Molecule)
    return _calculate_descriptors(calculator, molecule, true)
end
function descriptors(calculator::DescriptorCalculator, molecules::AbstractVector{<:Molecule})
    return _calculate_descriptors(calculator, molecules, true)
end

"""
    descriptors!(calculator::DescriptorCalculator, molecule::Molecule) -> Vector{Float32}
    descriptors!(calculator::DescriptorCalculator, molecules::AbstractVector{<:Molecule}) -> Matrix{Float32}

Compute iwdescr values in place without copying molecules.
This matches Python IWDescr.process/process_list mutation: chirality can be
removed and charges changed. Repeated references in a batch are processed in
sequence, so later rows see any earlier mutations. On failure, earlier rows'
molecules can already be changed. Array layout, NaNs, ownership and failure
handling are otherwise the same as [`descriptors`](@ref).
"""
function descriptors!(calculator::DescriptorCalculator, molecule::Molecule)
    return _calculate_descriptors(calculator, molecule, false)
end
function descriptors!(calculator::DescriptorCalculator, molecules::AbstractVector{<:Molecule})
    return _calculate_descriptors(calculator, molecules, false)
end

function _calculate_descriptors(calculator::DescriptorCalculator, molecule::Molecule, preserve::Bool)
    result = _descriptor_one(calculator.native, molecule, preserve)
    isnothing(result) && error("IWDescr calculation failed for molecule '$(name(molecule))' (empty molecules are not supported)")
    return result
end
function _calculate_descriptors(calculator::DescriptorCalculator, molecules::AbstractVector{<:Molecule}, preserve::Bool)
    input = molecules isa Vector ? molecules : collect(molecules)
    result = _descriptor_many(calculator.native, input, preserve)
    if isnothing(result)
        row = Int(_descriptor_error_row(calculator.native))
        1 <= row <= length(input) || error("IWDescr calculator received an invalid batch")
        error("IWDescr calculation failed at row $row for molecule '$(name(input[row]))' (empty molecules are not supported)")
    end
    return result
end
