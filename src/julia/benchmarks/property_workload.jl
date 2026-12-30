module PropertyWorkload
using LillyMol
using Printf
using Statistics

function fraction_scalar(m::Molecule)
    carbons = sp3 = 0
    for atom in 0:natoms(m)-1
        atomic_number(m,atom) == 6 || continue
        carbons += 1
        sp3 += hybridization(m,atom) === :sp3
    end
    return carbons == 0 ? 0.0 : sp3/carbons
end

function fraction_views(m::Molecule)
    carbons = sp3 = 0
    for atom in m
        atomic_number(atom) == 6 || continue
        carbons += 1
        sp3 += hybridization(atom) === :sp3
    end
    return carbons == 0 ? 0.0 : sp3/carbons
end

function fraction_bulk(m::Molecule)
    numbers = atomic_numbers(m)
    states = hybridization(m)
    carbons = sp3 = 0
    for i in eachindex(numbers)
        numbers[i] == 6 || continue
        carbons += 1
        sp3 += states[i] === :sp3
    end
    return carbons == 0 ? 0.0 : sp3/carbons
end

function attached_hydrogens(m::Molecule, atom::Integer)
    hydrogens = implicit_hydrogens(m,atom)
    for neighbour in connections(m,atom)
        hydrogens += atomic_number(m,neighbour) == 1
    end
    return hydrogens
end

function lipinski_scalar(m::Molecule)
    donors = acceptors = 0
    for atom in 0:natoms(m)-1
        atomic_number(m,atom) in (7,8) || continue
        acceptors += 1
        donors += attached_hydrogens(m,atom)
    end
    return donors,acceptors
end

function lipinski_views(m::Molecule)
    donors = acceptors = 0
    for atom in m
        atomic_number(atom) in (7,8) || continue
        acceptors += 1
        donors += attached_hydrogens(m,atom_number(atom))
    end
    return donors,acceptors
end

function acid_neighbours(m::Molecule, carbon::Integer)
    carbonyl = hydroxyl = aromatic = false
    for neighbour in connections(m,carbon)
        bond = bond_type_between_atoms(m,carbon,neighbour)
        if bond === :single && is_aromatic(m,neighbour)
            aromatic = true
        end
        (atomic_number(m,neighbour) == 8 && formal_charge(m,neighbour) == 0) || continue
        if bond === :double && ncon(m,neighbour) == 1
            carbonyl = true
        elseif bond === :single && attached_hydrogens(m,neighbour) == 1
            heavy = 0
            for attached in connections(m,neighbour)
                heavy += atomic_number(m,attached) != 1
            end
            hydroxyl = heavy == 1
        end
    end
    return carbonyl && hydroxyl && aromatic
end

function aromatic_acid_scalar(m::Molecule)
    for carbon in 0:natoms(m)-1
        (atomic_number(m,carbon) == 6 && ncon(m,carbon) == 3 &&
         formal_charge(m,carbon) == 0 && !is_aromatic(m,carbon)) || continue
        acid_neighbours(m,carbon) && return true
    end
    return false
end

function aromatic_acid_views(m::Molecule)
    for atom in m
        (atomic_number(atom) == 6 && ncon(atom) == 3 &&
         formal_charge(atom) == 0 && !is_aromatic(atom)) || continue
        acid_neighbours(m,atom_number(atom)) && return true
    end
    return false
end

value_columns(value::Tuple) = value
value_columns(value) = (value,)
encoded(value) = join((@sprintf("%.17g",item) for item in value_columns(value)),',')
function checksum(values)
    columns = length(value_columns(first(values)))
    return join((@sprintf("%.12g",sum(value_columns(value)[column] for value in values))
                 for column in 1:columns),',')
end

const usage = """
Usage: property_workload.jl input.smi [--workload fraction_sp3|aromatic_acid|lipinski]
       [--limit 10000] [--repeats 5] [--values output.txt]
Time warm in-memory host-language molecular-property calculations. Startup/JIT and input are
excluded from calculation timings; input time is reported separately. No
standardisation or silent record skipping. All selection/counting uses Julia and primitive C++ atom/graph accessors. No
SMARTS or whole-property routine is called. fraction_sp3 also has a bulk-array
variant; the other workloads currently compare scalar and AtomView paths.
"""

function main(args)
    if isempty(args) || any(arg -> arg in ("--help","-h"),args)
        println(usage)
        return
    end
    input = args[1]
    workload = "fraction_sp3"
    limit = 10000
    repeats = 5
    values_file = nothing
    i = 2
    while i <= length(args)
        i < length(args) || throw(ArgumentError("missing value for $(args[i])"))
        option, value = args[i], args[i+1]
        if option == "--workload"
            workload = value
        elseif option == "--limit"
            limit = parse(Int,value)
        elseif option == "--repeats"
            repeats = parse(Int,value)
        elseif option == "--values"
            values_file = value
        else
            throw(ArgumentError("unrecognised option $option"))
        end
        i += 2
    end
    workload in ("fraction_sp3","aromatic_acid","lipinski") || throw(ArgumentError("unknown workload $workload"))
    limit > 0 && repeats > 0 || throw(ArgumentError("limit and repeats must be positive"))
    if !isnothing(values_file)
        same_path = abspath(values_file) == abspath(input)
        same_existing = isfile(values_file) && Base.Filesystem.samefile(values_file,input)
        (same_path || same_existing) && throw(ArgumentError("values output must not overwrite input"))
    end
    molecules = nothing
    read_seconds = @elapsed molecules = slurp(input;max_molecules=limit)
    isempty(molecules) && throw(ArgumentError("input contains no molecules"))
    println("# Julia $VERSION, LillyMol; warm in-memory calculation, startup/JIT excluded")
    println("backend\tworkload\tmolecules\tread_seconds\tkernel\tmin_seconds\tmedian_seconds\tchecksum")
    reference = nothing
    kernels = workload == "fraction_sp3" ? (("scalar",fraction_scalar),("views",fraction_views),("bulk",fraction_bulk)) :
              workload == "aromatic_acid" ? (("scalar",aromatic_acid_scalar),("views",aromatic_acid_views)) :
              (("scalar",lipinski_scalar),("views",lipinski_views))
    for (label, function_) in kernels
        warm = map(function_,molecules)  # Compile and populate perception caches outside timing.
        if isnothing(reference)
            reference = warm
        else
            warm == reference || error("$label differs from scalar results")
        end
        timings = Float64[]
        for _ in 1:repeats
            GC.gc()
            values = nothing
            elapsed = @elapsed values = map(function_,molecules)
            push!(timings,elapsed)
            values == reference || error("results changed between repetitions")
        end
        @printf("julia/lillymol\t%s\t%d\t%.6f\t%s\t%.6f\t%.6f\t%s\n",
                workload,length(molecules),read_seconds,label,minimum(timings),median(timings),checksum(reference))
    end
    if !isnothing(values_file)
        open(values_file,"w") do output
            for value in reference
                println(output,encoded(value))
            end
        end
    end
end
end

if abspath(PROGRAM_FILE) == @__FILE__
    PropertyWorkload.main(ARGS)
end
