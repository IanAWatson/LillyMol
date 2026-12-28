# LillyMol Julia bindings

The restarted interface supports bulk and streaming molecule input, molecule
construction, names, SMILES output, atom counts, atomic numbers, and substructure
searching. Atom identifiers are **zero-based**.
The abandoned bindings have been removed. This package is the supported
starting point; representative molecule cases are retained in the new tests.

From `src`, first build the optional dependency:

```sh
BUILD_JULIA=1 bash build_third_party.sh
```

Then configure the private Julia environment, build the binding, and run tests:

```sh
julia/build_julia.sh
```

Julia 1.10 or later, CMake, a C++ compiler, and Bazelisk are required. `JULIA`
selects the Julia executable; `BAZEL` selects Bazel/Bazelisk. Additional arguments
to the build script are passed to `bazel build`, for example `--jobs=2`.
The first setup needs network access to install Julia packages.

The package pins CxxWrap 0.17.5 and uses the locally built libcxxwrap-julia
0.14.11 under `third_party`. Package installations and the artifact override
are confined to `src/julia/.depot`; the user's default depot is not modified.
The binding is copied into `src/julia/lib`, and library loading is relative to
the package location rather than the working directory. Rebuild after moving
the checkout or changing Julia, since the native dependency embeds runtime paths.

For interactive use after building, from the repository root:

```sh
./run_julia.sh
```

```julia
using LillyMol
m = Molecule()
build_from_smiles!(m, "CO")
natoms(m)                 # 2
atomic_number(m, 0)       # 6
atomic_number(m, 1)       # 8
smiles(m)
```

Run a script or expression from any working directory:

```sh
/path/to/LillyMol/run_julia.sh analysis.jl 'input molecules.smi'
/path/to/LillyMol/run_julia.sh -e 'using LillyMol; println(natoms(Molecule()))'
```

`JULIA` selects the interpreter for both building and running. The launcher
selects the checkout's project, private depot and runtime checks, sets
`LILLYMOL_HOME`, and forwards arguments unchanged. It does not install packages
or build libraries. Rebuild if its Julia major/minor version check fails.
It disables user startup code and excludes the default user package environment.
The package module lives in `src/LillyMol.jl` relative to this directory.

## Documentation and Python parity

Every exported operation has a Julia docstring, available through Julia help
(e.g. `?atomic_number`). The tests inspect the exports and require explicit
registered documentation, including a check that the detector finds an
undocumented fixture. Current operations have one shared description covering
all supported argument forms; methods with different behaviour should receive
signature-specific documentation when introduced.

[docs/python_parity.toml](docs/python_parity.toml) maps each public operation to
its Python equivalent, records intentional differences, and gives its core
description. Tests require every export to have exactly one mapping and its
description to occur in Julia help. The test run prints the parity inventory.
This is a checklist for the implemented subset, not a claim that the full Python
API is available. Comparing Python help text automatically is deferred; native
calling syntax and examples are expected to differ.

Run the molecule and documentation tests after building:

```sh
/path/to/LillyMol/run_julia.sh /path/to/LillyMol/src/julia/test/runtests.jl
python3 /path/to/LillyMol/src/julia/test/launcher_test.py
```

Atom identifiers always remain zero-based in both languages. When collections
are added, Julia collection positions will be one-based: the first entry of an
embedding can be `embedding[1] == 0`.


CxxWrap owns constructed molecules and deletes them through Julia finalizers.
This interface does not expose borrowed Atom/Bond pointers. Embedding vectors
own their storage, independently of the query, results and molecule.

## Reading molecules

Prefer `slurp` when the data fits in memory. Parsing and array assembly happen
inside C++ without copying Molecule objects through the binding:

```julia
using LillyMol
molecules = slurp("input.smi"; max_molecules=1000)
for molecule in molecules
    println(name(molecule), " ", natoms(molecule))
end
```

Use a `MolReader` for streaming. Julia's `do` form closes it even if processing
stops early or throws:

```julia
MolReader("input.sdf") do reader
    for molecule in reader
        println(name(molecule), " ", smiles(molecule))
    end
end
```

A reader can also be explicitly closed with `close(reader)`. It closes
automatically at EOF, on a parse error, or when a molecule limit is reached.
Molecules already returned remain valid independently of the reader. Both
interfaces accept `max_molecules=nothing` (unlimited) or a non-negative integer;
zero reads no molecules, and a limit larger than the file is harmless.

Type inference uses the filename, with unknown suffixes treated as SMILES to
match Python `slurp`. Override it with `file_type=:smi`, `:usmi`, or `:sdf`.
For stdin use `MolReader("-"; file_type=:smi)` or
`slurp("-"; file_type=:smi)`. File-open and parse failures raise an exception;
bulk input discards partial results rather than silently returning an incomplete
collection. Julia collections are one-based, while atom identifiers are zero-based.
Python's preprocessing, skip/filter and SDF metadata options are not yet exposed.

## Substructure searching

Build a query from SMARTS, then count hits or request explicit embeddings:

```julia
query = SubstructureQuery("CO"; unique_embeddings=true)
results = SubstructureResults()
molecule = Molecule()
build_from_smiles!(molecule, "CCO")
substructure_search(query, molecule, results)  # 1
length(results)                               # 1
results[1]                                   # [1, 2]
embeddings(results)                          # [[1, 2]]
```

Both levels of Julia arrays are one-based. The values `[1, 2]` above are the
unchanged, zero-based molecule atom identifiers. `results[0]` raises
`BoundsError`. Iterating results yields independent vectors; modifying those
vectors cannot change native results. A subsequent search replaces the contents
of a `SubstructureResults`, but vectors already returned remain valid.

For existence tests, use `matches(query, molecule)`. Configure `max_matches=1`
when appropriate; `matches` uses the query's existing settings and does not
silently alter them. `embeddings(query, molecule)` is a convenience form that
searches and returns all saved embeddings, or an empty vector if unmatched.

LillyMol SMARTS extensions and native query files are available:

```julia
isolated_aromatic = SubstructureQuery("[/IWfss1c]"; max_matches=1)
query_from_file = SubstructureQuery()
read_proto!(query_from_file, "query.textproto") || error("Cannot load query")
```

`read_proto!` reads query textprotos, not reaction files or `-q` command-line
prefixes. An empty query cannot be searched. A failed `build_from_smarts!` or
`read_proto!` returns `false` and retains the previous valid query. The SMARTS
constructor raises `ArgumentError` if parsing fails.

The optional `unique_embeddings` and `max_matches` constructor keywords leave
native defaults or proto settings unchanged when omitted. Explicit settings can
also be made with `set_find_unique_embeddings_only!` and
`set_max_matches_to_find!`; these overrides persist when rebuilding the query.
Uniqueness means the same target atom set, not all forms of chemical symmetry.
Match limits apply per component and remain subject to native hit-count
constraints. For specialised queries, the match count, `hits_found(results)` and
`number_embeddings(results)` need not all agree.

Queries contain mutable search state. Use separate query and results objects
for concurrent searches. This initial API does not yet expose every Python
query option; the parity inventory records the supported subset.
