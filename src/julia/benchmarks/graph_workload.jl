module GraphWorkload
using LillyMol, Statistics, Printf

function separation(numbers, neighbours)
    hetero = [i-1 for i in eachindex(numbers) if !(numbers[i] in (1,6))]
    best = 0
    for source in hetero
        distances = fill(-1,length(numbers))
        distances[source+1] = 0
        queue = [source]
        head = 1
        while head <= length(queue)
            atom = queue[head]
            head += 1
            for other in neighbours(atom)
                distances[other+1] >= 0 && continue
                distances[other+1] = distances[atom+1]+1
                push!(queue,other)
            end
        end
        for other in hetero
            best = max(best,distances[other+1])
        end
    end
    return best
end

function visit(atom, remaining, seen, neighbours)
    remaining == 0 && return 1
    seen[atom+1] = true
    count = 0
    for other in neighbours(atom)
        if !seen[other+1]
            count += visit(other,remaining-1,seen,neighbours)
        end
    end
    seen[atom+1] = false
    return count
end
function paths(numbers, neighbours, depth=5)
    seen = fill(false,length(numbers))
    count = 0
    for atom in 0:length(numbers)-1
        count += visit(atom,depth,seen,neighbours)
    end
    return count ÷ 2
end

numbers(m) = [atomic_number(m,i) for i in 0:natoms(m)-1]
# The annotation documents the existing owned-array return and enables inference.
neighbours(m,i) = connections(m,i)::Vector{Int}
extract(ms) = [(numbers(m),[neighbours(m,i) for i in 0:natoms(m)-1]) for m in ms]
direct(ms,algorithm) = [algorithm(numbers(m),i -> neighbours(m,i)) for m in ms]
cached(graphs,algorithm) = [algorithm(z,i -> adjacency[i+1]) for (z,adjacency) in graphs]
function measure(f,repeats)
    reference = f()
    times = Float64[]
    for _ in 1:repeats
        GC.gc()
        result = nothing
        push!(times,@elapsed result = f())
        result == reference || error("results changed across repetitions")
    end
    return median(times),reference
end
function main(args)
    if isempty(args) || "--help" in args
        println("graph_workload.jl input.smi [--limit 10000] [--repeats 5] [--values file]")
        return
    end
    input = first(args)
    limit,repeats = 10000,5
    output = nothing
    isodd(length(args)) || error("options require values")
    for i in 2:2:length(args)
        key,value = args[i:i+1]
        if key == "--limit"
            limit = parse(Int,value)
        elseif key == "--repeats"
            repeats = parse(Int,value)
        elseif key == "--values"
            output = value
        else
            error("unknown option $key")
        end
    end
    limit > 0 && repeats > 0 || error("limit and repeats must be positive")
    if output !== nothing
        (abspath(output) == abspath(input) ||
         (isfile(output) && Base.Filesystem.samefile(output,input))) && error("values must not overwrite input")
    end
    ms = nothing
    read_time = @elapsed ms = slurp(input;max_molecules=limit)
    isempty(ms) && error("empty input")
    extraction,graphs = measure(() -> extract(ms),repeats)
    println("backend\tworkload\tphase\tmolecules\tmedian_seconds\tchecksum")
    @printf("julia/lillymol\tgraph\tread\t%d\t%.6f\t0\n",length(ms),read_time)
    @printf("julia/lillymol\tgraph\textract\t%d\t%.6f\t0\n",length(ms),extraction)
    outputs = []
    for (name,algorithm) in (("hetero_separation",separation),("paths5",paths))
        dt,reference = measure(() -> direct(ms,algorithm),repeats)
        ct,values = measure(() -> cached(graphs,algorithm),repeats)
        tt,total_values = measure(() -> cached(extract(ms),algorithm),repeats)
        reference == values == total_values || error("direct and extracted results differ")
        push!(outputs,reference)
        for (phase,seconds) in (("direct",dt),("cached",ct),("total",tt))
            @printf("julia/lillymol\t%s\t%s\t%d\t%.6f\t%d\n",name,phase,length(ms),seconds,sum(reference))
        end
    end
    if output !== nothing
        open(output,"w") do io
            for (a,b) in zip(outputs...)
                println(io,"$a,$b")
            end
        end
    end
end
end
if abspath(PROGRAM_FILE) == @__FILE__
    GraphWorkload.main(ARGS)
end
