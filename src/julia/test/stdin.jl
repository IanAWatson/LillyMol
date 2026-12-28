using LillyMol
mode = only(ARGS)
reader = mode == "bulk" ? slurp("-"; file_type=:smi, max_molecules=2) :
                         MolReader("-"; file_type=:smi, max_molecules=2)
molecules = collect(reader)
@assert natoms.(molecules) == [1, 2]
@assert name.(molecules) == ["methane", "methanol"]
println("stdin ", mode, " passed")
