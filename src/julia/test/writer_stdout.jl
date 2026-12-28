using LillyMol
molecule = Molecule()
@assert build_from_smiles!(molecule, "CO")
set_isotope!(molecule, 0, 1)
MolWriter("-") do writer
    @assert write(writer, molecule) == 1
end
println("WRITER_STDOUT_OK")
