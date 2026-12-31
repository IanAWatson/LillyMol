# LillyMol Julia bindings

The restarted interface supports bulk and streaming molecule input, molecule
construction, atom/bond properties, isotope and charge edits, molecule output,
substructure searching, chemical standardisation, iwdescr descriptor arrays,
fingerprints/similarity searches, reaction application, ring systems, atom typing,
molecular properties, graph distances/paths, coordinates, geometry, symmetry and
stored tetrahedral chirality. Atom identifiers
are **zero-based**.
The abandoned bindings have been removed. This package is the supported
starting point; representative molecule cases are retained in the new tests.

To include Julia in an ordinary full build, from the repository root:

```sh
BUILD_JULIA=1 make
# Or select a Julia executable explicitly:
BUILD_JULIA=1 JULIA=/path/to/julia make
```

This builds libcxxwrap-julia, configures the private Julia environment, builds
and stages the binding, and runs its test suite. Julia is opt-in;
`BUILD_JULIA=0` disables it. The binding build honours `THREADS` and
`BUILD_NATIVE=0`. Python-only and library-only builds retain their restricted
scope and do not build the Julia bindings.

For a separate Julia build, from `src`, first build the optional dependency:

```sh
BUILD_JULIA=1 bash build_third_party.sh
```

Then configure the private Julia environment, build the binding, and run tests:

```sh
julia/build_julia.sh
```

Julia 1.10 or later, CMake, a C++ compiler, and Bazelisk are required. `JULIA`
selects the Julia executable; `BAZEL` selects Bazel/Bazelisk. Additional arguments
to the build script are passed to Bazel, for example `--jobs=2`.
The standalone script also honours `BUILD_NATIVE=0` (native targeting is the default).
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
undocumented fixture. Operations document their supported argument forms and shared semantics;
methods with different behaviour have signature-specific help where needed.

[docs/python_parity.toml](docs/python_parity.toml) maps each public operation to
its Python equivalent, records intentional differences, and gives its core
description. Tests require every export to have exactly one mapping and its
description to occur in Julia help. The test run prints the parity inventory.
This is a checklist for the implemented subset, not a claim that the full Python
API is available. Comparing Python help text automatically is deferred; native
calling syntax and examples are expected to differ.

[Python functionality roadmap](docs/PythonParity.md) inventories the Python
`Molecule`, `Atom` and `Bond` methods, including explicit deferred and omitted
entries. Tests keep names and overload counts aligned with the binding sources.
It also documents graph inspection, path conventions and the remaining batches.

Run the molecule and documentation tests after building:

```sh
/path/to/LillyMol/run_julia.sh /path/to/LillyMol/src/julia/test/runtests.jl
python3 /path/to/LillyMol/src/julia/test/launcher_test.py
```

Atom identifiers always remain zero-based in both languages. Julia collection
positions are one-based: the first entry of an embedding can be
`embedding[1] == 0`.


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

## Atom and bond properties

Atom properties are accessed through the molecule and a zero-based identifier:

```julia
m = Molecule()
build_from_smiles!(m, "CCO")
atomic_number(m, 2)        # 8
formal_charge(m, 2)        # 0
isotope(m, 2)              # 0
is_aromatic(m, 2)          # false
hcount(m, 2)               # 1 (implicit + explicitly bonded hydrogens)
ncon(m, 1)                 # 2
connections(m, 1)         # [0, 2]
bond_type_between_atoms(m, 0, 1)  # :single
```

`implicit_hydrogens` and `explicit_hydrogens` provide separate counts.
`nedges(m)` counts bonds. `bonds(m)` returns a one-based vector of owned named
tuples with `a1`, `a2`, and `btype` fields. Endpoints remain zero-based.
Bond types are `:single`, `:double`, `:triple`, `:aromatic` or `:unknown`;
`bond_type_between_atoms` returns `nothing` for unbonded atoms. Aromatic bond
perception takes precedence over the stored Kekule order. This differs from
Python's Bond/BondType objects and is recorded in the parity inventory.
Snapshots remain valid after molecule edits; request them again to see changes.

`set_isotope!` and `set_formal_charge!` mutate an atom and return the molecule.
`set_isotopes!(m, atoms, label)` accepts a vector of zero-based atom identifiers
and applies the labels in one C++ call. All indices are checked before modifying
any atom. Isotopes must fit UInt32; formal charges must fit Int32. Invalid atom
identifiers raise `BoundsError`; invalid property values raise `ArgumentError`.
These operations do not chemically standardise the molecule or repair valence.

## Read, search, label and write

```julia
using LillyMol
query = SubstructureQuery("CO"; unique_embeddings=true)
results = SubstructureResults()
MolReader("input.smi") do reader
    MolWriter("labelled.smi") do writer
        for molecule in reader
            substructure_search(query, molecule, results)
            for embedding in results
                set_isotopes!(molecule, embedding, 1)
            end
            write(writer, molecule)
        end
    end
end
```

Names and all molecules, including nonmatches, are retained. Each embedding's
atoms receive isotope 1; other isotope labels are left unchanged. Overlapping
embeddings simply set the same isotope again.

`MolWriter` supports `:smi`, `:usmi`, and `:sdf`, using filename inference when
`file_type` is omitted. Both SMILES formats use a `.smi` suffix and SDF uses
`.sdf`. Missing or mismatched suffixes are appended, preserving the supplied
stem: `MolWriter("out.txt")` writes `out.txt.smi`, and
`MolWriter("out.usmi")` writes unique SMILES to `out.usmi.smi`.
`writer.filename` contains the resolved name. Use `MolWriter("out.smi";
file_type=:usmi)` to produce canonical SMILES with an ordinary `.smi` filename.

Existing output paths are refused by default. Explicit `overwrite=true` permits
replacement, but must not be used for an input file. This differs from Python's
writer, which overwrites existing outputs. Prefer `do` blocks for reliable,
error-checked cleanup. `close` is idempotent, `flush` reports buffered failures,
and writing to a closed writer raises an error. `write(writer, molecule)` returns
1 on success, counting molecules rather than bytes. Native finalizers close
unreachable writers but cannot report errors to the caller. A filename of `"-"`
writes stdout; closing the writer flushes stdout without closing it.

## Chemical standardisation and preparation

Configure once, then reuse the same native standardisation object:

```julia
standardisation = ChemicalStandardisation("all")
for molecule in slurp("input.smi")
    changes = standardise!(standardisation, molecule)
    println(name(molecule), " ", changes, " ", smiles(molecule))
end
```

`ChemicalStandardisation()` is inactive, like Python's `Standardise()`.
`activate_all!(standardisation)` enables the built-in rules. `active` returns the
native enabled flag. `standardise!` returns the native transformation count,
not the number of atoms modified. All chemistry is implemented in C++.

For multiple CLI `-g` specifications, supply an ordered vector. A single string
is one complete argument and is not shell-tokenised:

```julia
standardisation = ChemicalStandardisation(["all", "-beta-hydrazone", "beta-enehydrazine"])
configure!(standardisation, ["nitro", "APP=CHANGED"]) || error("Invalid rules")
```

`configure!` replaces the whole configuration. Unknown rules or incompatible
combinations return `false` and leave the previous configuration intact; the
constructor raises `ArgumentError` on those failures. Invalid argument types,
empty/NUL-containing strings and `help` raise `ArgumentError`. `help` is never
forwarded to the native CLI parser because it would exit Julia; use
`fileconv -g help` for the rule list. An empty vector restores an inactive object.
The same parser handles exclusions, `APP=...`, `KETO`/`ENOL` and canonical-order
modifiers as the CLI. Modifiers must accompany a rule, as on the CLI.

The built-in `all` selection does not implicitly load EXT rules. Add them
explicitly when desired:

```julia
extra = joinpath(ENV["LILLYMOL_HOME"], "data", "standardisation", "guanine.textproto")
standardisation = ChemicalStandardisation(["all", "EXT:$extra"])
```

Paths containing spaces remain single arguments. Relative query filenames inside
an EXT rule are resolved by the native loader relative to its rule file.

The common preparation functions mutate and return the molecule for chaining:

- `reduce_to_largest_fragment_carefully!` uses LillyMol's organic-fragment
  preferences and tie-breaking, rather than simply choosing by atom count.
- `remove_all_chiral_centres!` removes tetrahedral centres.
- `revert_all_directional_bonds_to_non_directional!` separately removes
  double-bond directional marks.
- `remove_isotopes!` clears isotope labels, unsetting implicit-hydrogen information
  on affected atoms by default. Its `unset_implicit_h=false` keyword preserves it.

These return values differ from the integer statuses/counts of the corresponding
Python preparation methods. For example, a complete workflow can choose its
preparation steps before searching:

```julia
standardisation = ChemicalStandardisation("all")
query = SubstructureQuery("N(=O)=O"; unique_embeddings=true)
MolReader("input.smi") do reader
    MolWriter("prepared.smi") do writer
        for molecule in reader
            reduce_to_largest_fragment_carefully!(molecule)
            remove_all_chiral_centres!(molecule)
            remove_isotopes!(molecule)
            standardise!(standardisation, molecule)
            for embedding in embeddings(query, molecule)
                set_isotopes!(molecule, embedding, 1)
            end
            write(writer, molecule)
        end
    end
end
```

Standardisation can change atom counts, ordering and chemical representations;
fragment reduction also renumbers atoms. Discard earlier atom identifiers,
embeddings and bond snapshots after such changes, and search the prepared
molecule afresh. Names are retained unless `APP` modifiers request changes.
Standardisation currently has no concurrency guarantee: its native implementation
uses mutable statistics and global settings.

## Molecular descriptors

Use a reusable calculator backed by the same `IWDescr` engine as Python:

```julia
calculator = DescriptorCalculator()
columns = descriptor_names(calculator)
values = descriptors(calculator, molecule)    # Vector{Float32}
matrix = descriptors(calculator, molecules)  # Matrix{Float32}
```

The bulk calculation loops inside C++. Molecules occupy **rows** and features
occupy **columns**, in the same order as `descriptor_names(calculator)`. Both
axes are one-based. Column names use the raw Python/library names, such as
`natoms`, without the CLI output prefix `w_`. Arrays and name vectors own their
storage and remain valid after later calculations or calculator collection.
An empty molecule vector returns a matrix with zero rows and the same columns.

`descriptors` preserves inputs by copying one molecule at a time inside C++.
The native descriptor engine can assign formal charges and remove chiral
centres. For the faster, copy-free path, opt into that behaviour explicitly:

```julia
matrix = descriptors!(calculator, molecules)
```

This matches Python `IWDescr.process_list` mutation. Repeated references to the
same molecule are processed sequentially and can therefore see earlier changes.
Disabling the chiral group does not make computation non-mutating; the native
path can remove chiral centres even in a core-only calculation.

The default selects all optional families, matching Python's calculator. Select
families with the CLI `-O` names, applied in order starting with optional groups
disabled. Core descriptors are always included:

```julia
core = DescriptorCalculator(; groups="none")
small = DescriptorCalculator(; groups=["ncon", "gasteiger"])
most = DescriptorCalculator(; groups=["all", "-gasteiger", "-psymm"])
```

Selection changes both column count and names. Use names from the same calculator
as its values. Unknown groups raise an exception rather than exiting Julia;
`help` is deliberately rejected. Use `iwdescr -O help` for the current group list.
Initialisation uses the native default charge and donor/acceptor query lookup;
`run_julia.sh` supplies `LILLYMOL_HOME`. Missing query data raises an exception.
No preprocessing is performed automatically. For a complete calculation:

```julia
molecules = slurp("input.smi")
standardisation = ChemicalStandardisation("all")
for molecule in molecules
    reduce_to_largest_fragment_carefully!(molecule)
    standardise!(standardisation, molecule)
end
calculator = DescriptorCalculator()
columns = descriptor_names(calculator)
matrix = descriptors(calculator, molecules)
```

Unavailable individual descriptor values are `NaN`, as in Python, rather than
Julia `missing`, so results remain dense Float32 arrays. Empty molecules and
native calculation failures raise an exception. Batch errors identify the
one-based failing row and return no partial matrix; `descriptors!` can already
have modified earlier molecules. Do not use one calculator concurrently from
multiple threads. Its group selection is fixed at construction.

## Fingerprints and similarity

Generate standard GFP, counted EC or counted formula fingerprints with the same
native implementation used by Python's `GFPContext`. Generate a collection in
one C++ call, then search it without crossing back into Julia for each pair:

```julia
molecules = slurp("input.smi")
generator = FingerprintGenerator(kind=:ec, radius=3, atom_type="UST:Z")
collection = fingerprints(generator, molecules)

# Collection positions are one-based; molecule atom identifiers stay zero-based.
distance = fingerprint_distance(collection, 1, 2)
similarity = tanimoto(collection, 1, 2)
all_distances = fingerprint_distances(collection, 1)  # includes row 1, distance 0
for neighbour in nearest_neighbours(collection, 1; k=10)  # excludes row 1
    println(name(molecules[neighbour.index]), " ", neighbour.distance)
end

# A standalone query searches all rows, including an identical structure.
query = fingerprint(generator, molecules[1])
neighbours = nearest_neighbours(query, collection; k=10)
```

`FingerprintGenerator()` selects standard GFP: the native weighted composite of
path fingerprints, MACCS keys and molecular properties. Its similarity is not
Tanimoto over one flattened bitvector. `kind=:ec` uses counted sparse Tanimoto;
`kind=:formula` uses the native counted formula fingerprint. EC and formula can
be folded into binary fingerprints with `fixed_width=1024`, discarding counts.
Formula fingerprints accept `include_hydrogens=false` to omit counts of atoms
bearing hydrogens.

By default, native preprocessing copies each input, keeps its careful largest
fragment, removes tetrahedral/directional stereochemistry and applies built-in
chemical standardisation. No external standardisations are implicit. To use
an already prepared graph, set `preprocess=false`; native cached properties may
still be computed. Comparisons require the same kind, parameters, representation
and preprocessing policy. Separate generators with identical settings work.

Collections own packed native storage and retain their context after the
molecules and generator are collected. They support `length` and `isempty`, but
are not indexable vectors of fingerprint objects. Keep the input molecules for
names and structures. Neighbours are owned `(index, distance)` named tuples,
sorted by distance then collection position; oversized `k` is harmless and
`k=0` returns no neighbours. Empty molecule inputs fail without returning a
partial collection. Use each generator serially; weights and Tversky options
are not exposed in this initial interface.

## Reactions

Load a LillyMol reaction textproto and generate one independent product for each
matching scaffold embedding. Reactions may also contain fixed reagents in their
`sidechain` messages; those combinations are enumerated internally. Supply
external reagents with the `reagents` keyword described below.

```julia
reaction_file = joinpath(ENV["LILLYMOL_HOME"], "data", "MedchemWizard", "rmtboc.rxn")
reaction = Reaction(reaction_file)
println(name(reaction))
molecules = slurp("protected.smi")

# One native call; groups[i] contains products from molecules[i].
groups = apply_reaction(reaction, molecules)
MolWriter("deprotected.smi") do writer
    for products in groups, product in products
        write(writer, product)
    end
end

# Streaming avoids retaining products for the entire input collection.
MolReader("protected.smi") do reader
    for molecule in reader
        products = apply_reaction(reaction, molecule; deduplicate=true)
        # Consume products here.
    end
end
```

Inputs keep their graphs, names, isotopes, atom maps and stereochemistry; searches
can populate native caches. Every product is a separately owned molecule and
survives collection of its input and reaction. Products follow native naming
rules, with no Julia-added suffix or automatic chemical standardisation. This
applies the reaction once at each site, rather than cumulatively changing all
sites in one product. Nonmatching parents have empty product vectors.

By default, identical native unique SMILES are deduplicated within each parent,
keeping the first product. `deduplicate=false` retains duplicates. No duplicate
cache carries across calls or between bulk rows. This does not override the
query's own matching restrictions: `Reaction(file; unique_embeddings=true)`
suppresses embeddings covering the same atom set; `false` permits those
embeddings. The default `nothing` preserves the file's settings. Other conditions,
including symmetry suppression and match limits, remain as specified in the file.

`read_proto!(reaction, another_file)` replaces a reaction on success and leaves
its previous definition usable on failure. Empty input molecules and native
transformation failures raise errors. Bulk failures identify a one-based parent
row and return no partial result. Successful native products are not additionally
filtered for valence or aromaticity preservation. Check these separately when
exploring reactions that may generate problematic products. Use textproto reaction files or the inline `smirks` constructor described below;
legacy reaction files are not accepted. Reaction objects
hold mutable search state and must be used serially.

### Inspect and select reaction sites

Reaction scaffold searches use the same functions and results objects as ordinary
substructure queries, without generating products:

```julia
results = SubstructureResults()
if matches(reaction, molecule)
    count = substructure_search(reaction, molecule, results)
    sites = embeddings(results)          # owned vectors of zero-based atom IDs
    products = apply_reaction(reaction, molecule, sites[1])
end
# Or retrieve all sites directly:
sites = embeddings(reaction, molecule)
```

`results[1]` selects the first embedding; its values are still zero-based atom
identifiers in query order. The selected-site form accepts that vector, not its
ordinal position or an unordered atom set. It reruns the scaffold search and
requires an exact ordered match under the current query settings before applying
the reaction. Wrong lengths, invalid identifiers, duplicates and stale/nonmatching
vectors raise `ArgumentError`. Fixed reagent combinations are generated at that
one site, with the usual per-call deduplication. Ordinary bulk enumeration still
searches once per parent. Empty molecules give zero search matches; applying a
reaction to an empty molecule remains an error.

### Construct and export reaction definitions as text

Use textproto strings when building reactions programmatically, without temporary
files:

```julia
reaction = Reaction(; textproto="""
    name: "chlorine_to_fluorine"
    scaffold {
        smarts: "[Cl]"
        change_element { atom: 0 element: "F" }
    }
    """)
text = to_textproto(reaction)
rebuilt = Reaction(; textproto=text)

# Replace an existing definition; failure leaves it usable and unchanged.
ok = build_from_textproto!(reaction, text)
```

Both construction and replacement accept `directory="/path/to/queries"` for
relative `query_file` references. Native lookup first tries the query path from
the current directory, then from this base directory. File construction uses the
reaction file's directory as its base. Query-path environment variables are
expanded by the native reader.

For textproto input, `to_textproto` exports the accepted definition, preserving
all proto fields. This intentionally avoids the native exporter, which does not
yet emit every reaction-level stereochemical directive. For SMIRKS input, the
stored definition is generated by the native exporter and retains its limitations. Formatting and `#` comments are lost;
proto `comment` fields remain. Query-file references stay as references, so
provide the appropriate directory when reconstructing their text elsewhere.
External reagent definitions can be loaded before supplying reagents for application.

Matching overrides, whether constructor options or explicit setters, are separate
from the definition. For example,
when rebuilding an exported reaction originally created with
`unique_embeddings=true`, pass that keyword again to retain the override.
Successful `read_proto!` and `build_from_textproto!` calls replace the stored
exportable definition, while failed calls preserve both definition and native
reaction. Exporting does not depend on previous searches or product generation.


### Supply external sidechain reagents

Pass one molecule for each non-fixed sidechain role, in definition order. Roles
with fixed reagents are omitted and are used automatically. The test fixtures
include a small [amide-coupling definition](test/reactions/amide_coupling.textproto):

```julia
reaction = Reaction("amide_coupling.textproto")
println(number_sidechains(reaction))
println(number_sidechains_requiring_reagents(reaction))
products = apply_reaction(reaction, acid; reagents=[amine])

# The same amine is prepared once for this entire bulk call.
groups = apply_reaction(reaction, acids; reagents=[amine])

# Choose one scaffold site, while enumerating admitted amine embeddings there.
site = first(embeddings(reaction, acid))
products = apply_reaction(reaction, acid, site; reagents=[amine])
```

The reagent count must exactly equal `number_sidechains_requiring_reagents`.
There is no full-length alternative that overrides fixed roles. Wrong counts,
non-molecule entries and empty reagent molecules raise `ArgumentError`. A reagent
that does not match its role, or is rejected by native preparation, produces an
empty product vector (an empty group for each bulk parent). Empty parents remain
errors. Searching a reaction's scaffold does not require supplying reagents.

Admitted reagent embeddings are enumerated even when
`make_new_reagent_for_each_hit` was absent or false. Explicit query restrictions,
match limits and `process_hit_number` still apply. Products are generated
independently for each scaffold embedding and reagent combination; deduplication
covers all combinations within one parent. Bulk calls use the same reagent list
for every parent, rather than interpreting it as a reagent library.

Reagents are passed by reference through the Julia boundary, then copied inside
C++ for native matching/preparation. Neither scaffold nor reagent inputs are
changed. Supplied reagents are removed after success, nonmatch or failure; fixed
reagents survive. No reagent is retained for a later call or added to the
exported definition. Objects remain serial-use because native matching state
and temporary reagent storage are mutable.


### Pair scaffolds with different reagent tuples

Use `reagent_sets` to associate a separate reagent tuple or vector with each
scaffold, while keeping the enumeration inside C++:

```julia
groups = apply_reaction(reaction, [acid1, acid2];
                        reagent_sets=[(amine1,), (amine2,)])
```

The number of rows must equal the number of scaffolds. Each row contains exactly
one molecule for each external role, in definition order, omitting fixed roles.
`groups[i]` belongs to scaffold `i`; there is no Cartesian product across rows.
Use either `reagent_sets` or shared `reagents`, never both. Types/counts are
validated before generation. Empty reagents or native errors identify the
one-based row and return no partial results. Reagent state is cleared between
rows and on failure, and fixed reagents survive.

### Limit generated products

Every non-mutating `apply_reaction` form accepts `max_products=n`:

```julia
products = apply_reaction(reaction, acid; reagents=[amine], max_products=100)
groups = apply_reaction(reaction, acids; reagents=[amine], max_products=100)
```

The default `nothing` is unlimited. A non-negative Int32 integer caps the number
of retained products **after deduplication**, independently per parent (or per
selected-site call). Zero returns no products. The cap stops generation but does
not cap query searching or reagent preparation. It retains native enumeration
order, rather than taking a random sample. A result whose length equals the cap
does not by itself prove that additional products existed.

### Apply transformations in place

```julia
reaction = Reaction(; smirks="[Cl:1]>>[F:1]")
count = apply_reaction!(reaction, molecule)
```

`apply_reaction!` cumulatively applies the native in-place method across its
matched sites and returns its integer application count. It does not produce
independent product molecules. External reagents use the same `reagents` keyword.
Every sidechain must have exactly one prepared reagent embedding; ambiguous
reagents and multiple fixed alternatives raise an argument error before mutation.
Empty input is also an argument error.

Zero means no application, including native failure. **There is no rollback:** a
native failure can leave a partially modified molecule. Check the return value;
discard or rebuild a failed molecule as needed. This preserves the native
in-place semantics, including inactive-site filtering and overlapping matches.
Deduplication and product limits apply only to non-mutating enumeration.

### Construct from inline SMIRKS

```julia
reaction = Reaction(; smirks="[Cl:1]>>[F:1]")
ok = build_from_smirks!(reaction, "[Br:1]>>[Cl:1]")
```

This exposes LillyMol's existing parser without changing global parser settings.
Use inline `reactants>>products` with nonempty sides; agent sections and `F:` file
shorthand are not supported by this wrapper. Explicit atom mapping is preferable.
A failed rebuild preserves the preceding reaction and exportable definition.
Fixed RHS fragments and external reagent roles use the existing application API.

The SMIRKS parser is limited, including its stereochemical handling. For precise
or complicated transformations, prefer native LillyMol textproto reactions; see
[trxn](../../docs/Molecule_Tools/trxn.md) for recommendations. SMIRKS-derived
`to_textproto` output uses the native exporter, with its serialization limitations;
it is not a preservation of the original SMIRKS string. Matching
overrides remain separate and should be supplied again when rebuilding.


### Control reaction chemistry and matching

The setters return the reaction for chaining and affect only that object:

```julia
set_find_kekule_forms_for_bad_valence!(reaction, true)
set_reachable_product_semantics!(reaction, true)
println(reachable_product_semantics(reaction))  # Bool

set_find_unique_embeddings_only!(reaction, true)
set_one_embedding_per_start_atom!(reaction, true)
set_max_matches_to_find!(reaction, 100)
```

| Setter | Scope | Included in exported textproto |
| --- | --- | --- |
| `set_find_kekule_forms_for_bad_valence!` | Native specialised bad-valence repair | Yes |
| `set_reachable_product_semantics!` | Product fragment removal policy | Yes |
| `set_find_unique_embeddings_only!` | Scaffold embeddings covering the same atom set | No |
| `set_one_embedding_per_start_atom!` | Scaffold and sidechain queries | No |
| `set_max_matches_to_find!` | Maximum matches per scaffold query component | No |

Explicit settings, including false, persist across successful file, textproto
and SMIRKS rebuilds. Failed rebuilds retain the previous reaction and controls.
Chemistry setters update both the active reaction and exportable definition;
matching overrides remain separate and must be reapplied to a newly constructed
object after export. Untouched settings continue to follow the loaded definition.

Kekule repair uses the existing native mechanism for over-valent carbon in
six-membered rings. It is not a general valence fixer or a guarantee of retained
aromaticity. Reachable-product semantics changes chemical output: atoms reachable
from kept product anchors can survive where historical whole-fragment removal
would delete them. It is not merely a performance option.

The one-embedding-per-start setter matches Python's reaction-wide scope,
including sidechain queries used for subsequent supplied-reagent matching.
It does not redo fixed reagent choices already prepared during loading. Other
constraints, including uniqueness and symmetry restrictions, still apply.
Maximum matches must be a positive Int32 integer; native hit-count constraints
can require further searching. Use `max_products` to cap retained products.

A current Python binding caveat: inherited uniqueness and maximum-match setters
can affect only the base query, missing scaffold queries stored by textproto
reactions. The Julia methods call the reaction-specific native setters and cover
these cases. The parity inventory records this difference.


## Rings and ring systems

Ring access returns owned arrays and named records, rather than borrowed native
Ring objects:

```julia
molecule = Molecule()
build_from_smiles!(molecule, "c1ccc2ccccc2c1")
println(nrings(molecule))
snapshot = rings(molecule)
for ring in snapshot
    println(length(ring.atoms), " atoms: ", ring.atoms,
            " aromatic: ", ring.aromatic,
            " fused neighbours: ", ring.fused_neighbours)
end
counts = ring_membership(molecule)
cyclic_bonds = ring_bond_counts(molecule)
```

Each ring record contains:

| Field | Meaning |
| --- | --- |
| `atoms` | Zero-based atom identifiers in cyclic order |
| `aromatic` | Ring aromaticity after native aromaticity perception |
| `fused_neighbours` | One-based positions in this returned ring list |
| `strongly_fused_neighbours` | Native count of strongly fused neighbouring rings |
| `max_shared_bonds` | Largest native number of bonds shared with another ring |

A spiro connection alone is not a bond fusion. Snapshot arrays survive molecule
edits, rebuilding and garbage collection. After an edit they still describe the
old graph; call the functions again for current properties. Editing a returned
array cannot alter the molecule. When comparing fusion relationships with Python,
use `molecule.ring(i)` views: the native Ring copies returned by Python's
`molecule.rings()` omit fused-neighbour links, while these snapshots retain them.

`nrings(molecule, atom)`, `is_ring_atom(molecule, atom)`,
`ring_bond_count(molecule, atom)`, `in_ring_of_given_size(molecule, atom, size)` and
`is_spiro_fused(molecule, atom)` provide checked scalar access. Atom identifiers
remain zero-based. Per-atom vectors use `atom+1` as their Julia array position.
`spiro_atoms(molecule)` returns all native spiro atom identifiers in one call.

### Choose how spiro fusions define a system

```julia
build_from_smiles!(molecule, "C1CCC2(CC1)CCCC2")
separate = ring_systems(molecule)                      # two overlapping groups
combined = ring_systems(molecule; include_spiro=true)  # one group
labels = label_atoms_by_ring_system(molecule; include_spiro=true)
count = number_ring_systems(molecule; include_spiro=true)
```

By default, systems join rings through native bond fusions, including strongly
fused rings, and keep spiro-connected systems separate. The shared spiro atom
appears in **both** atom groups. `include_spiro=true` uses native labelling that
also joins systems across spiro atoms. Groups contain sorted zero-based atom
identifiers and exclude non-ring atoms. A chain or single non-ring bond joining
two rings does not merge their systems. Non-ring fragments contribute no systems.

Native scalar labels use zero for non-ring atoms and positive system labels
starting at one. With `include_spiro=false`, a shared spiro atom receives only
one label, determined by native ring order; a scalar cannot express membership
in both systems. Use the full `ring_systems` groups when that distinction matters.
System labels and group positions are not canonical identifiers.

### Bulk access and ring-basis limitations

```julia
molecules = slurp("input.smi")
memberships = ring_membership(molecules)
snapshots = rings(molecules)
labels = label_atoms_by_ring_system(molecules; include_spiro=true)
```

These bulk forms process the molecule vector inside C++, avoiding per-molecule
or per-atom Julia/C++ calls. Outputs retain input order; empty molecules yield
empty arrays and snapshot lists. Molecules are passed by reference and only
native derived caches are populated.

The returned rings are LillyMol's selected perceived ring basis, not all graph
cycles. SSSR/ESSR settings and atom ordering can affect the particular rings,
ring sizes, atom membership counts and fusion relationships, especially for
bridged and cage molecules. `nrings` follows native cache/Euler behaviour; its
fast count is not a list of every possible cycle. Cyclic bond counts answer a
different question from the number of selected rings containing an atom. Reuse
native semantics when comparing with Python, and avoid treating a particular
SSSR basis or discovery order as a canonical molecular identifier.


## Atom typing

Create a typer once and reuse it with the standard LillyMol specifications:

```julia
typer = AtomTyping("UST:AY")  # also the no-argument default
molecules = slurp("input.smi")
values = assign_atom_types(typer, molecules[1])  # Vector{UInt32}
rows = assign_atom_types(typer, molecules)      # Vector{Vector{UInt32}}
println(atom_typing_specification(typer))

# Failed reconfiguration leaves the previous typer usable.
ok = configure!(typer, "UST:ACHY")
```

Values are native atom-type codes, not necessarily literal atomic numbers or
compact categorical indices. Legacy `z` returns atomic numbers; composed UST
schemes use their native encodings. The output at position `atom+1` corresponds
to zero-based atom `atom`. UInt32 values and native arithmetic semantics are
preserved, including values above the signed 32-bit range. Arrays own their
storage and remain valid after editing or collecting molecules or the typer.

The bulk form loops inside C++, retaining input order and avoiding repeated
Julia/C++ crossings. It does not copy molecules across the boundary. All fragments
are processed; no standardisation or largest-fragment selection is implicit.
Empty molecules return `UInt32[]`, and an empty collection returns a typed empty
vector of vectors. Native failures raise errors; bulk errors identify a one-based
row and return no partial result.

The default `assign_atom_types` preserves input molecules. Common UST and named
schemes compute directly, only populating derived caches. Pharmacophore (`PP`)
typing can assign charges, so this mode uses one temporary native molecule copy
at a time. Use the explicit bang method to obtain native/Python mutation without
that copy:

```julia
typer = AtomTyping("PP=/path/to/pharmacophore.textproto")
values = assign_atom_types!(typer, molecule)
rows = assign_atom_types!(typer, molecules)
```

In-place pharmacophore processing can change charges and other properties under
its native configuration. Earlier rows may already be modified if a bulk call
fails; repeated references are processed sequentially. Non-bang processing avoids
those graph changes. Reuse each typer serially because its queries contain
mutable matching state.

Native named types, composed UST schemes, ring/shell qualifiers and
`EXT:/path/to/types.textproto` queries use the existing C++ implementation.
External query priority and native ring-basis behaviour are preserved. External
and pharmacophore modes require their configured files/environment resources;
PP textproto configuration is preferable to older configuration files.
See [atom typing](../../docs/Molecule_Lib/atom_typing.md) for the available
specifications. Configured native output options are honoured too.

`atom_typing_specification` returns the accepted source string, including file
references, rather than using the native string formatter, which does not
support every UST mode. File contents are not embedded in this string. A successful
`configure!` replaces all native typing state, including shell iteration and
loaded queries. Failure preserves the previous state. Help specifications,
including ring/shell-qualified help forms, are rejected rather than exiting Julia.

Python equivalents are `AtomTypingSpecification` and its `assign_atom_types`
method. Python's no-argument constructor is inactive, whereas Julia's default is
configured as `UST:AY`. Julia's bang method matches native/Python mutation; its
non-bang method additionally preserves pharmacophore inputs.

## Iterating over atoms and displaying objects

A molecule is iterable. Each element is an `AtomView` that keeps its parent
molecule alive and uses a zero-based atom identifier:

```julia
for atom in m
    println(atom_number(atom), " ", atomic_number(atom), " ", ncon(atom))
end
atoms = collect(m)       # A one-based Vector{AtomView}, not atom copies.
length(m)               # Number of atoms.
isotope(atoms[1])        # Property of atom zero.
```

Views support `atomic_number`, `formal_charge`, `isotope`, `is_aromatic`,
`implicit_hydrogens`, `explicit_hydrogens`, `hcount`, `ncon` and `connections`.
Use the existing molecule-and-index mutation functions to change properties.
Isotope and charge changes remain visible through existing views.

Structural edits invalidate views: discard them after adding/removing atoms,
reordering atoms, rebuilding the molecule or applying structural transformations.
Bounds checks detect indices that no longer exist, but cannot detect a rebuild
or reordering with the same atom count. Do not structurally edit during iteration.
Molecules deliberately do not implement `m[index]`; use `AtomView(m, atom_id)`
for explicit zero-based access.

Julia's `show` supplies interactive displays and `repr`, corresponding to Python's
`__repr__`. Molecules show their name, atom count and bond count; views show the
atom identifier, atomic number, isotope and formal charge. These displays do not
generate SMILES or perceive rings or aromaticity.

## Molecular identity, properties and connected components

```julia
unique_smiles(m)          # Canonical identity key, without preprocessing.
molecular_formula(m)     # Native formula, including implicit hydrogens.
molecular_weight(m)      # Average molecular weight; isotope numbers are labels.
valence_ok(m)            # Bool; also valence_ok(m, atom_id) or valence_ok(atom_view).
number_fragments(m)      # Number of connected components.
fragment_membership(m)   # Owned Vector{Int} of zero-based component labels.
```

Formula and weight include all components. Weight matches Python `amw()` and
ignores isotope labels as mass specifications. Valence validity does not imply
chemical plausibility. Membership vector position `i + 1` describes atom `i`;
labels start at zero, reflect native discovery order, and are not canonical.
`fragment_membership(m, atom_id)` and `fragment_membership(atom_view)` return a
single label. Recompute membership snapshots after structural edits.

Canonical SMILES distinguishes structures under LillyMol's current settings; it
does not standardise tautomers or remove isotopes or fragments. Atom maps are
ignored in the key. The Julia wrapper invalidates the shared SMILES cache after
copying the key, allowing a subsequent `smiles(m)` to regenerate ordinary output
with atom maps intact. Returned strings and membership arrays own their storage.

## Chemical properties, hybridisation and partial charges

```julia
atomic_symbol(m, 0)       # Owned element symbol; also accepts an AtomView.
atomic_numbers(m)        # Owned Vector{Int}, native atom order.
isotopes(m)              # Owned Vector{UInt32}; full native label range.
nbonds(m, 0)             # Bond-order sum; different from ncon(m, 0).
nbonds(m)                # Bulk bond-order sums in one native call.
saturated(m)             # Owned Vector{Bool}; scalar/AtomView forms also available.
unsaturation(m)          # Bond-order sum minus connection count, per atom.
net_formal_charge(m)     # Sum across all atoms and fragments.
number_formal_charges(m) # Number of nonzero formal-charge atoms.
has_formal_charges(m)    # Bool; opposite charges still count.
number_isotopic_atoms(m) # Number of nonzero isotope labels.
hybridization(m, 0)      # Symbol such as :sp2 or :sp3; also accepts AtomView.
hybridization(m)         # Bulk Vector{Symbol} in one native call.

for (bond, conjugated) in zip(bonds(m), bond_conjugation(m))
    println(bond.a1, " ", bond.a2, " ", conjugated)
end
charges = partial_charges(m; method=:gasteiger_rdkit)
```

All returned arrays own their storage. Entry `i + 1` describes zero-based atom
`i`; conjugation flags instead follow the one-based `bonds(m)` collection order,
with one flag per undirected bond. Recompute snapshots after molecular edits.
Bond-order sums, saturation and unsaturation use native underlying Kekule orders
for aromatic atoms, not fractional bond orders. Unsaturation is an atom-level
bond property, not the molecular degree of unsaturation.

Hybridisation returns `:unspecified`, `:s`, `:sp`, `:sp2`, `:sp3`, `:sp2d`,
`:sp3d`, `:sp3d2` or `:other`, using the existing native RDKit-like assignments.
Conjugation is graph-based and handles both neutral and charge-separated nitro
representations. Neither calculation assesses three-dimensional orbital overlap.

Partial-charge methods are `:abraham`, `:gasteiger`, `:gasteiger_rdkit`, `:huckel`
and `:gasteiger_huckel`. The default is corrected historical LillyMol Gasteiger;
request `:gasteiger_rdkit` explicitly for the RDKit-compatible parameterisation.
Results are owned `Vector{Float32}` arrays; nothing is stored on the molecule.
No standardisation or explicit-hydrogen insertion is performed. Charges cover
existing atoms only, so implicit-hydrogen contributions can mean that the sum
is different from net formal charge. Empty molecules, unsupported calculations
and invalid method names raise `ArgumentError`. Native chemical limitations are
retained. Ordinary property getters may populate native perception caches.

## SMILES factories, copying and molecular editing

```julia
m = MolFromSmiles("CCO ethanol")   # Owned Molecule, or nothing on parse failure.
molecules = MolFromSmiles(["CCO", "not_a_smiles", "N"])
# molecules[2] is nothing; successful entries are independently owned.

independent = copy(m)             # One native copy; deepcopy(m) is also supported.
set_name!(independent, "edited")
n = add_atom!(independent, 7)      # Returns the new zero-based atom ID.
add_bond!(independent, 2, n)       # Default :single; :double and :triple also work.
set_atomic_number!(independent, n, 8)
set_bond_type_between_atoms!(independent, 0, 1, :double)
remove_bond_between_atoms!(independent, 2, n)
remove_atoms!(independent, [n])    # Original zero-based IDs; duplicates ignored.

subset = create_subset(m, [0, 1]) # Owned induced subgraph, native parent order.
add_molecule!(subset, MolFromSmiles("N"))
components = create_components(subset)
```

The scalar factory follows Python's `MolFromSmiles`: parse failure returns
`nothing`; native diagnostics can appear on stderr. The bulk form uses one native
call and returns `Vector{Union{Nothing,Molecule}}`. Its invalid entries are
`nothing`, whereas Python's bulk form uses empty molecules. There is no implicit
standardisation or valence validation. Embedded NUL characters are rejected.
For reading files, `slurp` and `MolReader` remain the preferred interfaces.

Most mutators return the molecule for chaining; `add_atom!` returns its new atom
ID. `remove_atom!` and `remove_atoms!` renumber surviving atoms densely while
preserving relative order. Bulk removal checks all IDs before mutation and
interprets them against the original molecule. `remove_all_bonds!` retains atoms
and removes native chiral centres. Bond construction/type edits accept only
`:single`, `:double` and `:triple`; aromatic and directional bond construction
are not supported here. These operations do not ensure chemically valid output;
use `valence_ok` when appropriate.

**Discard atom views, embeddings and derived snapshots after structural edits.**
Molecule-index views cannot detect rebuilding or renumbering that leaves an
index in range. A name change alone does not invalidate views. Native failures
during an edit can leave partial changes; argument validation occurs first where
possible, but no general rollback copy is made.

`copy` and `deepcopy` make independently owned native copies, following native
name and user-data copy policies. External objects referenced by native user-data
pointers are not recursively copied. Julia `deepcopy` preserves aliases when
copying a larger Julia container. `add_molecule!` retains the destination name,
appends independent atom data, and leaves its source unchanged. Self-addition
uses a temporary native snapshot.

`create_subset` keeps selected atoms in native parent order, independent of
selection order, and does not copy the name. Duplicate selections are ignored;
empty selections yield empty molecules. Native hydrogen and stereochemistry
rules apply. `create_components` follows Python's behaviour: it returns
`nothing` for fewer than two fragments, otherwise an owned `Vector{<:Molecule}` in
native fragment discovery order. Components are transferred to Julia ownership
without intermediate molecule value copies. Neither operation changes parent
connectivity; returned molecules remain usable after the parent is collected.

## Native Julia coordinates and geometry

```julia
m = MolFromSmiles("CCCC")
xyz = Float32[0 1 1 1;
              0 0 1 1;
              0 0 0 1]
set_coordinates!(m, xyz)
xyz = get_coordinates(m)          # Ordinary owned Matrix{Float32}, shape 3 × N.
xyz[:, 1]                        # Atom zero's [x, y, z].
xyz .+= [2, 3, 4]                 # Julia broadcasting; m is unchanged.
set_coordinates!(m, xyz)          # Copy the modified values into m.

centre = centroid(m)              # Owned Vector{Float64}, all atoms/fragments.
translate_coordinates!(m, -centre)
# Equivalently, operate on the array and write it back:
set_coordinates!(m, get_coordinates(m) .- centroid(m))

distance_between_atoms(m, 0, 3)   # Geometric distance, independent of bonding.
bond_length(m, 0, 1)              # nothing when endpoints are not bonded.
bond_angle(m, 0, 1, 2)            # Radians; vertex is the middle atom, 1.
dihedral_angle(m, 0, 1, 2, 3)     # Unsigned, zero to pi.
signed_dihedral_angle(m, 0, 1, 2, 3)
closest = shortest_nonbonded_distance(m)
closest.distance                 # Float64; also closest.atom1 and closest.atom2.
longest_intra_molecular_distance(m)
bump_check(m, 1.5)               # Count of non-bonded pairs strictly closer than 1.5.
highest_coordinate_dimensionality(m)
```

These functions use existing coordinates; they do not generate a depiction or
3D conformer. SMILES input normally has zero coordinates. Set coordinates or read
a coordinate-bearing format such as SDF before interpreting geometric results.
Native units are retained, normally Angstroms; angles are **radians**.

Each coordinate matrix column stores one atom's x/y/z values contiguously,
matching Julia's column-major storage. Column `i + 1` describes zero-based atom
`i`. `vec(get_coordinates(m))` has the same flattened layout as Python's xyz
arrays. There are no custom array objects or live coordinate aliases. Float64,
integer, matrix-view and transposed inputs to `set_coordinates!` are converted to
a contiguous `Matrix{Float32}` when needed. Shape and all converted values are
checked before mutation. Non-finite/overflowing values raise `ArgumentError`;
wrong shapes raise `DimensionMismatch`. Empty coordinates have shape `(3, 0)`.

`centroid` accumulates in double precision across all atoms and fragments and
returns a regular three-element `Vector{Float64}`. Python returns a Float32
`Coordinates` object, so small rounding differences are expected. The centroid
is geometric, not mass weighted, and empty molecules raise `ArgumentError`.
`translate_coordinates!` accepts this vector or three scalar displacements.
Native coordinate storage and translation arithmetic remain Float32.

Scalar `x`, `y`, `z` accept a molecule and zero-based atom ID, or an `AtomView`.
`setx!`, `sety!`, `setz!` and `setxyz!` perform checked coordinate edits. These
edits leave atom views and topological embeddings valid; existing geometric
snapshots must be recomputed. They do not perceive or update stereochemistry.

Distance/angle outputs are Float64 Julia scalars, but retain native calculation
precision. `shortest_nonbonded_distance` uses the native double-precision routine
and returns an owned `(distance=..., atom1=..., atom2=...)` named tuple. It ignores
direct bonds, includes pairs across fragments, and resolves ties by input atom
order. It returns `nothing` when no eligible pair exists; all eligible distances
zero or any non-finite coordinates raise `ArgumentError`. A zero closest distance
is valid if some other eligible distance is nonzero. It requires no topological
distance matrix or preliminary dimensionality pass.

Angles require distinct, valid atom IDs but do not require bonded paths. Python's
bond-angle argument names are misleading: the actual vertex is its **second**
atom, which Julia documents explicitly. Native behaviour for degenerate geometry
and near-planar signed dihedrals is retained. The dimensionality method preserves
the native component-based heuristic; it is not an affine-rank calculation or a
coordinate-validity test. Longest distance and bump checks retain native behaviour
on zero coordinates; only the shortest-distance routine has the all-zero guard.

## Symmetry classes and canonical atom ranks

```julia
m = MolFromSmiles("c1ccccc1")
classes = symmetry_classes(m)     # Owned Vector{Int}; one native call.
number_symmetry_classes(m)        # 1 for benzene.
symmetry_class(m, 0)              # Native class label for atom zero.
symmetry_equivalents(m, 0)        # [1, 2, 3, 4, 5]; excludes atom zero itself.
ranks = canonical_ranks(m)        # Owned Vector{Int}; distinct values 1:N.
canonical_rank(m, 0)              # ranks[1].

for atom in m
    println(atom_number(atom), " ", symmetry_class(atom), " ", canonical_rank(atom))
end
```

Both arrays use one-based Julia positions: entry `i + 1` describes zero-based
atom `i`. Symmetry labels are opaque positive native integers. Equal values
within one molecule identify its native atom-equivalence classes; the numeric
labels should not be compared across different atom orderings. Equivalent atoms
can belong to identical disconnected components. `symmetry_equivalents` returns
an owned array of **other** equivalent atom IDs in increasing input order; an
asymmetric atom returns an empty array.

Canonical ranks are a permutation of `1:natoms(m)`, even for symmetric atoms.
These are native ranking values, **not atom identifiers**. Their assignments to
equivalent atoms follow native tie-breaking and are not stable cross-order atom
correspondence. Disconnected-component ordering also matters. Use structural
matching when atom correspondence is needed and `unique_smiles` for molecular
identity; neither numeric class labels nor ranks are portable identity keys.

All calculations use the native canonicalisation settings and may populate
aromaticity/ranking caches. They do not reorder atoms or replace ordinary SMILES
with a map-free canonical string. Returned arrays own their storage and survive
molecule destruction, but must be recomputed after structural, isotope or formal
charge edits. Empty molecules return empty arrays and zero symmetry classes.
Invalid scalar atom IDs raise `BoundsError`. Coordinate-only edits leave these
graph-based properties unchanged.

Regression tests compare symmetry partitions for 92 fixed `random_smiles`
permutations across 16 molecules, including aromatic/fused, spiro, bridged/cage,
charged, disconnected and stereochemical examples. Temporary isotope tags track
atom correspondence and are removed before computing symmetry; leaving those
unique labels in place would destroy the symmetry being tested. The tests compare
which atom pairs share a class, rather than requiring unchanged numeric labels.

## Stored tetrahedral chirality

```julia
m = MolFromSmiles("N[C@H](C)O")
number_chiral_centres(m)          # 1 stored centre; not a stereogenicity count.
centres = chiral_centres(m)       # Owned immutable named-tuple snapshots.
centre = chiral_centre_at_atom(m, 1)
centre.atom                      # 1: zero-based central atom ID.
centre.top_back                  # :implicit_hydrogen for this SMILES.
centre.implicit_hydrogens         # 1 virtual attachment.
centre.lone_pairs                # 0.
centre.chirality_known            # true.
centre.complete                  # true.
atom_chiral_tags(m)               # [0, 2, 0, 0], relative to adjacency order.

invert_chirality_on_atom!(m, 1)    # Returns m; invalidates native SMILES/rank caches.
atom_chiral_tags(m)               # [0, 1, 0, 0].
invert_chirality_on_atom!(m, 1)    # Restores the original stored configuration.
remove_chiral_centre_at_atom!(m, 1)
chiral_centre_at_atom(m, 1)        # nothing.
```

Records have fields `atom`, `top_front`, `top_back`, `left_down`, `right_down`,
`chirality_known`, `complete`, `implicit_hydrogens` and `lone_pairs`. The four
named attachments retain LillyMol's native ordering. Actual atoms are zero-based
IDs. Virtual attachments use `:implicit_hydrogen` and `:lone_pair`; an unfilled
slot in an incomplete stored object uses `:unspecified`. An explicit hydrogen is
an ordinary atom ID, not a virtual attachment. The hydrogen/lone-pair count fields
count only their virtual symbols.

The snapshots contain no borrowed pointers and remain valid as values after the
parent is modified or collected. They describe the old configuration after edits;
request new records to inspect the updated molecule. Mutating a detached centre
object is deliberately not part of this interface. `chiral_centre_at_atom`,
`invert_chirality_on_atom!` and `remove_chiral_centre_at_atom!` also accept
`AtomView`. Atom IDs and views remain valid during these chirality-only edits,
but centre snapshots, tags and stereo-dependent query results must be refreshed.
No coordinates are changed.

`atom_chiral_tags` returns an owned `Vector{Int}` in native atom order: zero means
unspecified, one clockwise and two counterclockwise, relative to the atom's bond
adjacency order with a virtual hydrogen or lone pair placed last. These are
**not CIP R/S labels**. Reordering neighbours can reverse a tag without changing
the enantiomer. Unknown, incomplete or unsupported stored centres receive zero.

These functions inspect stored tetrahedral information; they neither discover
stereogenic atoms nor test whether a stored centre is actually chiral. For
example, a stored centre with equivalent substituents can still produce a tag.
Counts include unknown/incomplete stored objects. No double-bond stereo or
chirality perception from coordinates is added by this interface.

Inversion requires a complete stored centre; otherwise it raises `ArgumentError`.
Its known/unknown flag is retained. Removal of a valid atom with no stored centre
is a quiet no-op. Both mutators return the parent molecule; Python instead returns
a Boolean change status for individual removal. Invalid atom IDs raise
`BoundsError`. Empty molecules return zero centres and typed empty arrays.
Double-bond directional information is preserved by individual centre removal.

## Element counts and hydrogen operations

```julia
natoms(m, "C")                    # Counts explicit carbon atoms, including labels.
natoms(m, 7)                      # Explicit nitrogen count.
exact_mass(m)                     # Native monoisotopic element-mass sum.
organic_only(m)
non_organic_atom_count(m)
is_organic(m, 0)                  # Also accepts AtomView.
is_halogen(m, 0)                  # Also accepts AtomView.

lipinski_num_h_donors(m)           # Historical sum of N/O-attached hydrogens.
lipinski_num_h_acceptors(m)        # Historical N + O atom count.
rdkit_num_h_donors(m)              # Refined donor-site count.
rdkit_num_h_acceptors(m)           # Refined acceptor-site count.

implicit_hydrogens_known(m)        # Owned Vector{Bool}; sticky flags, not cache status.
make_implicit_hydrogens_explicit!(m)
remove_explicit_hydrogens!(m)
```

Element counts do not count implicit hydrogens as separate atoms. Unknown element
symbols raise `ArgumentError`; an absent atomic number counts zero. Native
organic/halogen classifications are retained. The organic flag is neither a
carbon-presence test nor the inverse of a metal flag.

`exact_mass` matches LillyMol Python: it sums native monoisotopic element masses,
including implicit H and all fragments, **ignoring isotope labels**. It has no
formal-charge electron-mass correction. This differs from RDKit's treatment of
isotopically specified atoms. Native unsupported-mass handling is retained.

The historical Lipinski functions intentionally retain simple definitions: NH2
contributes two to the donor count, and every N/O atom contributes to the acceptor
count. The `rdkit_num_h_*` functions instead count refined sites with native
functional-group/charge handling. They use LillyMol chemistry without importing
RDKit; aromaticity-model differences can remain.

Hydrogen expansion appends real hydrogen atoms using native stereo and coordinate
handling. The optional atom argument limits expansion to one zero-based atom.
Expansion of an already expanded or empty molecule is a successful no-op.
Suppression preserves implicit-H/stereo information and retains isotope-labelled,
charged, bridging and other non-removable H atoms. Python's `RemoveHs` alias
delegates to the same native suppression method. Both mutators return the molecule and invalidate
old views, embeddings and atom-indexed snapshots as structural edits.

`implicit_hydrogens_known` inspects the native fixed/sticky flag; a computed H
count does not imply a true flag. The scalar form accepts a zero-based atom or
AtomView. Expert hydrogen-state operations are also available:

```julia
unset_all_implicit_hydrogen_information!(m, atom_id)  # Or omit ID for all atoms.
remove_hydrogens_known_flag_to_fix_valence_errors!(m)
```

Clearing H information can change chemistry, including deliberately hydrogen-poor
bracket atoms/radicals; it is not merely discarding a harmless cache. The repair
function clears flags only where the native heuristic resolves a valence error.
The wrappers invalidate molecule caches after changes to prevent stale SMILES or
symmetry data. Neither operation is general chemical standardisation.

For an example combining host-language logic and native chemistry, see the
[fraction-sp3-carbon benchmark](benchmarks/README.md), comparing Julia/LillyMol,
Python/LillyMol and Python/RDKit.

## Everyday molecular inspection

These functions use native chemistry and graph caches without altering the
molecule or selecting fragments:

```julia
m = MolFromSmiles("c1ccncc1.O")
heavy_atom_count(m)              # 7; excludes explicit/implicit H, including labelled H
aromatic_atom_count(m)           # 6
aromatic_ring_count(m)           # 1
largest_ring_size(m)             # 6
fragment_sizes(m)               # [6, 1], an owned Julia Vector{Int}
atoms_in_fragment(m, 0)          # 6; fragment identifiers are zero-based
atoms_in_largest_fragment(m)     # 6
attached_heteroatom_count(m, 0)   # Direct neighbours other than C/H
attached_heteroatom_count(m)      # Owned per-atom counts in one native call
in_same_ring(m, 0, 3)            # true
in_same_ring_system(m, 0, 3)     # true
in_same_ring_system(m, 0, 6)     # false; atom 6 is the separate water oxygen
```

`attached_heteroatom_count` also accepts an `AtomView`. Bond order does not
multiply the count; a carbonyl oxygen is one neighbouring heteroatom.
Fragment sizes count explicit atoms, including explicit hydrogens, but not
implicit hydrogens. Heavy-atom counts exclude every hydrogen isotope. Empty
molecules return zero counts and empty arrays. Invalid atom or fragment IDs
raise `BoundsError`; fragment IDs equal to `number_fragments(m)` are invalid.
Returned arrays are independent snapshots, so refresh them after molecular edits.

Aromaticity and ring membership follow LillyMol's native model and current
SSSR/ESSR ring basis. The largest perceived ring is not the largest possible
graph cycle. `in_same_ring_system` means a bond-fused system: spiro-only
connections do not merge systems. A shared spiro atom can belong to either
neighbouring system; testing equality of scalar ring-system labels cannot
represent that overlap. For spiro-spanning groups, use
`ring_systems(m; include_spiro=true)`. A same-atom pair returns whether that
atom is in a ring, without invoking the native distinct-atom-pair routines.

## SMILES, SMARTS and atom maps

```julia
m = MolFromSmiles("CC(O)c1ccccc1 example")
aromatic_smiles(m)                 # Aromatic notation, noncanonical
random_smiles(m)                   # Random traversal, same molecular graph
unique_kekule_smiles(m)            # Canonical native Kekule representation
isotopically_labelled_smiles(m)    # Diagnostic isotope labels are original atom IDs
smiles_starting_with_atom(m, 2)    # Start at the oxygen, without reordering m
smiles_atom_order(m)              # Per-atom native traversal ranks
atom_order_in_smiles(m)           # Atom IDs in textual SMILES appearance order
query = SubstructureQuery(smarts(m); max_matches=1)
matches(query, m)                  # true
smarts_equivalent_for_atom(m, 2)  # Atomic SMARTS, not a whole surrounding query

set_atom_map_number!(m, 2, 17)
atom_map_number(m, 2)             # 17
atom_map_number(m)                # Owned array, zero means unmapped
atom_with_atom_map_number(m, 17)  # 2; nothing if absent
reset_atom_map_numbers!(m)
```

All strings and arrays are owned. Atom IDs and traversal ranks are zero-based;
Julia array positions are one-based. The native `smiles_atom_order` method
returns a per-atom traversal-order array, which must not be confused with the
actual list of atoms in textual order. `atom_order_in_smiles` exposes that
separate native appearance-order list. Capture either immediately after the
SMILES generation of interest. Ordinary, aromatic, random and atom-rooted
SMILES share a native cache; later calls can change the cached representation.
`unique_smiles` deliberately invalidates its map-free cached result, so asking
for order afterwards regenerates ordinary SMILES rather than recovering the
previous canonical order.

Canonical Kekule generation natively rebuilds and can renumber its receiver.
Julia performs it on a copy, keeping the original atom IDs, views, coordinates,
name and maps intact. Diagnostic isotope SMILES also uses a copy to preserve
full UInt32 isotope labels. Its returned text replaces isotopes with atom IDs,
so it is not an isotope-preserving chemical representation. Atom zero normally
has no isotope label. Both functions leave the original SMILES cache untouched.
These copy-based functions cost more than ordinary SMILES generation.

Molecule-to-SMARTS uses a separate output buffer, also preserving the ordinary
SMILES cache and safely rebuilding its output storage after edits. It follows
native query conventions and settings, potentially including LillyMol-specific
SMARTS; this is not the full configurable `mol2qry` interface. Empty molecules
return "." for SMILES variants, but an empty string for SMARTS (no usable query).
Atom-rooted output and atomic SMARTS require a valid atom and raise `BoundsError`
on an empty molecule.

Map numbers must be nonnegative integers fitting Int32, excluding Bool; zero
clears a map. Duplicate numbers are allowed and lookup returns the first atom.
Looking up zero finds the first unmapped atom. Map setters invalidate SMILES
without changing isotope labels. Native map reset additionally removes
unnecessary fixed implicit-H flags, matching Python. AtomView map access/editing
and atomic SMARTS access are supported. Representation operations use native
settings/random state; concurrent representation/perception or settings changes
are not supported.

The representation tests exercise aromatic/fused/spiro systems, disconnected
molecules, stored tetrahedral chirality, labelled isotopes and map duplicates.
They verify rooted output by reparsing its atom maps, SMARTS self-matches, cache
invalidation after map edits, full UInt32 isotope preservation, and unchanged
coordinates/identity after copy-based output. The implementation was also checked
against Python on 108 molecules (eight fixtures plus the first 100 `rand10k.smi`
records): aromatic/Kekule/diagnostic SMILES, SMARTS, atomic SMARTS, rooted SMILES,
traversal ranks and map arrays agreed exactly. Random traversal is tested by
structural equivalence rather than requiring matching random strings.

```sh
../run_julia.sh -e 'using Test,LillyMol; include("julia/test/representations.jl")'
```

## Fragment editing, reordering, scaffolds and graph form

```julia
m = MolFromSmiles("CCO.[Na+]")
delete_fragment!(m, 1)             # Zero-based component ID, leaving CCO
reduce_to_largest_fragment!(m)     # Explicit atom count; first component wins ties
# reduce_to_largest_fragment_carefully! uses the separate organic-preference heuristic.

m = MolFromSmiles("C.CCO.O")
delete_all_fragments_except!(m, 1) # Keep CCO; valid sole-component selection is a no-op
remove_fragment_containing_atom!(m, 0) # Native convention: sole component stays
# delete_fragment!(m, 0) would delete that sole component too.

m = MolFromSmiles("OCN")
renumber_atoms!(m, [2, 0, 1])     # Old atom 0 -> new 2; old 1 -> new 0; old 2 -> new 1
atomic_numbers(m)                 # [6, 7, 8]
sort_atoms!(m, [2, 1, 0])        # Ascending keys, not destination IDs; ties stable
move_to_end_of_connection_table!(m, 8)
set_isotopes!(m, UInt32[0, 13, 10000]) # One label per current atom, in one native call

m = MolFromSmiles("CCc1ccccc1C(=O)O")
core = scaffold(m)                # Independently owned; m unchanged
to_scaffold!(m)                   # In place, retaining native ring/linker scaffold
# Terminal double-bonded atoms directly on retained scaffold atoms are kept:
smiles(scaffold(MolFromSmiles("O=C1CCCCC1"))) # Carbonyl oxygen remains

m = MolFromSmiles("N#CC(=O)O")
to_graph!(m; preserve_triple_bonds=true) # Keep the C#N bond; reduce the carbonyl
change_to_graph_form!(m)                # Legacy default graph reduction
```

Fragment IDs are zero-based native connected-component labels. Invalid IDs
raise `BoundsError`, and fragment IDs cannot be Bool. Fragment deletion and
reordering can change atom and fragment IDs; discard views, embeddings and old
snapshots afterwards. These mutators return the molecule rather than Python's
native counts/status codes. Empty largest-fragment selection is harmless;
explicit fragment selection on an empty molecule has no valid ID.

`renumber_atoms!` requires an **old-ID to new-ID mapping**, a complete permutation
of `0:natoms(m)-1`, validated before any mutation. `sort_atoms!` instead takes one
signed Int32-range key per atom, sorts ascending and retains input order for
ties. The Python binding's previously reversed direction has been corrected to
match its documented ascending behaviour. Native atom/bond/chirality renumbering
is used; coordinates, maps and isotope labels follow their atoms.

Per-atom `set_isotopes!` checks the complete array, including UInt32 bounds,
before changing any label. Noncontiguous Julia views are accepted. This is a
second calling form alongside uniform labelling of selected atoms:
`set_isotopes!(m, atom_ids, label)`. Atom-map numbers are independent of isotopes.

Scaffold extraction follows Python's ring/linker definition and keeps terminal
double-bonded atoms directly attached to it. Acyclic molecules remain unchanged;
this is not a rule that maps acyclic structures to a shared empty scaffold.
When some components contain rings, disconnected acyclic components are removed
as sidechains too.
The shared C++ implementation has an explicit retention option; existing
no-argument C++ `ToScaffold()` behaviour remains unchanged. `scaffold(m)` copies
natively and transfers ownership directly to Julia; `to_scaffold!` edits in place.

Graph conversion **broadens structural equivalence**, removing distinctions
that may be chemically important. It retains elements by default, reduces bond
orders, removes explicit H (including isotopic H), clears isotope labels and
fixed implicit-H flags, removes stereo markings and generally neutralises formal
charges, with the native tetraconnected-N exception. It is not chemical
standardisation or automatically an all-carbon skeleton. `change_to_graph_form!`
uses the legacy native defaults, including its global triple-bond setting.

`to_graph!` uses local native Mol2Graph settings, with Bool keywords:

| Keyword | Default | Effect |
|---|---|---|
| `preserve_triple_bonds` | `false` | Keep triple bonds |
| `all_atoms_carbon` | `false` | Convert surviving atoms to neutral carbon |
| `remove_chiral_centres` | `true` | Remove stored tetrahedral centres |
| `remove_directional_bonds` | `true` | Clear directional bond marks |
| `preserve_cc_double_bonds_saturated` | `false` | Native C=C preservation heuristic based on saturated neighbours |
| `preserve_cc_double_bonds_no_heteroatoms` | `false` | Additional exclusion for heteroatoms directly on C=C endpoints |

The C=C controls use native heuristics, including their precedence when combined;
they are not arbitrary substructure conditions. The no-heteroatom test now checks
the actual double-bond endpoints, correcting an argument-placement error in the
native implementation. In-place graph/scaffold operations retain the molecule name; scaffold copies
follow the native name-copy policy. Recompute derived properties after edits; retaining stereo does not guarantee
that transformed atoms remain stereogenic.

Preparation regressions check fragment boundaries and tie selection, validation
without partial mutation, preservation of isotope/map/coordinate correspondence
and tetrahedral identity under permutations, stable ascending sorting, scaffold
ownership, and default/configured graph chemistry. Native tests cover both the
unchanged legacy scaffold definition and terminal-double-bond retention, plus
the corrected C=C endpoint test. Python regressions cover the corrected ascending
sort and stable ties. Fragment selection, scaffolds, default graph reduction and
atom reordering were also compared on 112 molecules (12 fixtures plus 100 random
collection records). The comparisons agreed; legacy staged Python sorting was
adapted to ascending keys, and the rebuilt Python binding was checked separately.

```sh
../run_julia.sh -e 'using Test,LillyMol; include("julia/test/preparation.jl")'
```

## Owned bond inspection

```julia
m = MolFromSmiles("c1ccccc1-c2ccccc2")
b = bond(m, 0)                   # Zero-based native bond-list index
b == bonds(m)[1]                  # Julia vector positions are one-based
b.a1, b.a2, b.btype              # Existing fields remain available
b.kekule_type                    # Underlying :single/:double/:triple, or :unknown
is_aromatic(b)                   # true for this aromatic-ring bond
is_single_bond(b)                # Underlying native Kekule flag
is_double_bond(b)                # Can be true at the same time as is_aromatic(b)
is_triple_bond(b)
nrings(b)                        # Captured native bond ring count
is_ring_bond(b)
is_directional(b)                # Native slash up/down flag, not inferred E/Z
b.a1 in b                        # Endpoint membership
other_atom(b, b.a1) == b.a2
other_atom(m, 0, 0)              # Atom 0, connection 0; not global bond index 0
other_atom(AtomView(m, 0), 0)    # Same neighbour through a parent-retaining view
link = only(filter(b -> !is_ring_bond(b), bonds(m)))
# Both endpoints of the biphenyl link are ring atoms, but the link is not cyclic.
```

`bonds`, `bond` and `bond_between_atoms` return immutable **BondSnapshot** records
containing `a1`, `a2`, `btype`, `kekule_type`, `aromatic`, `nrings` and
`directional`. They replace the earlier three-field named tuples while retaining
`.a1`, `.a2` and `.btype` field access. No native Bond pointer or molecule reference
is retained. Records survive parent edits or collection, but represent old data:
recapture them when current chemistry is needed. Endpoint helpers and predicates
run entirely in Julia on that captured data.

Ring/aromaticity perception is completed before capture. `btype` still gives
aromaticity precedence, matching `bond_type_between_atoms`; `kekule_type` and
single/double/triple predicates separately expose the underlying assignment.
Aromaticity and single/double status are not mutually exclusive. Kekule choices
can change with atom order or aromaticity settings.

`nrings(b)` preserves the native cached count, including non-SSSR contributions
where present. It must not be reconstructed simply by counting the exported
`rings(m)` records. In cubane the native cache gives two rings per bond while
the SSSR list contains five rings. This is not a count of every possible cycle;
native ring-perception choices still matter. `is_ring_bond` tests whether that
count is positive, rather than checking that the endpoints are ring atoms.

Indexed bond access uses a **zero-based bond-list position**, not a native assigned
`bond_number`. The list order can change after edits. Invalid positions raise
`BoundsError`; Bool is rejected. A connection index in `other_atom(m, atom, i)`
is also zero-based but indexes only that atom's native connection list.
`other_atom(snapshot, atom)` raises `ArgumentError` for a non-endpoint;
`involves`/`atom in snapshot` instead return false. Snapshot helpers do not consult
the current molecule, so they cannot validate IDs against an edited parent.

Direction flags report native slash up/down markings only. They do not report
wedge bonds, infer E/Z, or certify chemically valid stereo. No additional bond
stereo interpretation is introduced.

Bond regressions cover empty/bondless and disconnected molecules, bounds and
endpoint errors, native connection ordering, parent mutation/collection,
aromatic Kekule flags, spiro/fused/cage counts, the noncyclic biphenyl link and
slash flags before/after removal. A separate edge-removal graph traversal checks
ring-bond membership independently. All captured flags/counts/endpoints and
connection-index lookups were also compared with Python on 114 molecules
(14 fixtures plus 100 random collection records), agreeing exactly.

```sh
../run_julia.sh -e 'using Test,LillyMol; include("julia/test/bonds.jl")'
```

## Chemical diagnostics and Kekule repair

```julia
m = MolFromSmiles("CC(=O)N")
atomic_weight(m, 0)               # Average mass of element C, not CH3
atomic_weight(m)                  # Owned Vector{Float64}, one value per explicit atom
exact_mass(m, 0)                  # Monoisotopic element mass, excluding attached H
atomic_exact_masses(m)            # Owned per-atom array; nothing for unsupported masses
exact_mass(m)                    # Existing whole-molecule calculation, including implicit H
lone_pair_count(m, 2)             # Native oxygen lone-pair count
pi_electrons(m)                   # Owned native per-atom estimates, not orbital populations
compute_aromaticity_if_needed!(m)

strict = MolFromSmiles("[13C]")
molecular_weight_ignore_isotopes(strict) # About 12.01: honours declared zero H
molecular_weight(strict)          # About 16.04: normalises isotope labels and H on a copy

set_isotope!(m, 2, 10000)
first_atom_with_isotope(m, 10000)  # 2, or nothing if absent
label_atoms_by_atom_number!(m)    # Replaces all isotopes with 0,1,2,...; clears atom zero
```

`molecular_weight(m)` includes implicit and explicit hydrogen atoms: methane is
about 16.04 and ethanol about 46.07. `atomic_weight(m)` instead returns element
masses for the explicit atoms only.

Mass/electron getters also accept `AtomView`. Atom masses are native element-table
values: they ignore isotope labels and charge and do not include attached H.
The new atomic `exact_mass` overload returns `nothing` when native data is
unavailable. Existing whole-molecule `exact_mass(m)` retains its native zero-on-
failure convention. Strict `molecular_weight_ignore_isotopes` preserves current
hydrogen counts; it is deliberately distinct from the existing label-normalising
`molecular_weight` helper. Both include all components and leave original labels
unchanged. No electron-mass correction is applied.

Lone-pair/pi-electron results are native valence/element heuristics, not quantum
calculations or simply counts of multiple bonds. Scalar results are Int or
`nothing`; bulk forms return owned `Vector{Union{Nothing,Int}}` arrays in one
native call. A genuine zero count is distinguishable from unsupported elements
or inconsistent electron budgets. Failure/overflow checks live in C++, including
the lone-pair assertion replacement; Julia just translates native status.
Native clamping/diagnostics on strange chemistry
remain applicable. Python's convenience getters historically map native failure
to zero; Julia preserves the distinction. Invalid atom IDs raise `BoundsError`.

Isotope lookup accepts the full UInt32 range; zero finds an unlabelled atom and
missing labels return `nothing` rather than Python's -1. Diagnostic labelling
changes isotope chemistry: maps/coordinates and ordering remain, but original
isotope labels are replaced. Atom zero's previous label is cleared too; the Python
helper has been corrected to include that atom.

Kekule repair requires an **explicit per-atom mask**, not a list of atom IDs:

```julia
m = MolFromSmiles("C1CCCCC1")
requested = trues(natoms(m))
ok = find_kekule_form!(m, requested) # Request aromatic Kekule assignment; not an inference
# Native success here produces a benzene-like bond arrangement.
# requested remains unchanged.
```

Bool/BitVector or integer 0/1 masks must have exactly `natoms(m)` entries. Optional
`aromatic_bonds=mask` takes `nedges(m)` flags in current native bond-list order;
those flags can additionally mark their endpoints. Inputs are fully checked and
copied before mutation, because native code can update masks. Python's atom-mask
binding now also rejects wrong lengths and values instead of risking invalid
array access. Empty masks on an empty molecule succeed.

The bang function returns **Bool**, since repair can fail. It may change bond
orders, H handling and native state; failure is not transactional. Copy the
molecule explicitly first if rollback is needed, and discard old views, embeddings
and snapshots. Derived caches are invalidated on success and failure, including
early failures that leave requested-aromatic flags in native temporary state.
Do not equate a repair request with evidence that aromaticity is chemically
possible. Nonempty acyclic input can return false even with an all-zero mask.
This is a different operation from canonical Kekule SMILES generation.

Diagnostic regressions cover element versus molecular masses, isotope-labelled
zero-H atoms, owned arrays, unsupported elements, invalid electron budgets,
full-range isotope lookup, relabelling atom zero, mask validation, untouched input
masks and successful/failed repair after cached SMILES/H calculations. Supported
mass/count values and isotope lookups were compared with Python on 114 molecules
(14 fixtures plus 100 random collection records), agreeing at the printed mass
precision. Unsupported-case conventions are tested separately because Julia
returns `nothing` where Python's convenience wrappers return zero. Python
regressions cover invalid repair masks, failure cache invalidation and atom-zero
labelling.

```sh
../run_julia.sh -e 'using Test,LillyMol; include("julia/test/diagnostics.jl")'
```

### Application metadata and SDF records

Read with `slurp("molecules.sdf"; keep_sdf_tags=true)` or the equivalent
`MolReader` option. `text_info(m)` returns owned raw records;
`sdf_tags(m)` returns ordered `Pair{String,String}` entries, retaining duplicate
tags and multiline values. `Dict(sdf_tags(m))` is a convenient lossy conversion.
Tag names retain spaces; Python's dictionary accessor replaces spaces with
underscores and retains only the last duplicate value.

For application data, a Julia container is often the clearest choice:

```julia
struct AnnotatedMolecule{T}
    molecule::Molecule
    metadata::T
end
sample = AnnotatedMolecule(MolFromSmiles("CCO"), (activity=3.2, series="A"))
```

Alternatively, `set_user_data_key!(m, 17)` and
`set_atom_user_data_key!(m, 0, 23)` store plain pointer-width `UInt` values.
They can mean IDs, flags, or indices into a user-owned registry:

```julia
registry = Dict{UInt,Any}(17 => (activity=3.2,))
set_user_data_key!(sample.molecule, 17)
metadata = registry[user_data_key(sample.molecule)]
```

Keep the registry alive for as long as its keys are used. Zero clears a slot;
clearing slots or collecting molecules does not remove registry entries.
Avoid reusing keys while old molecules still refer to them. These slots never
own or dereference their contents: do not store unrooted Julia object pointers.
There is no automatic global registry or dynamic-attribute allocation.

Native defaults apply: `copy(m)` clears the molecule key but retains atom keys;
`create_subset` clears the molecule key but retains atom keys. Adding a molecule
copies its atom keys. Atom keys
move with atoms during reordering; reacquire atom views after structural edits.
The C++ file-scope setting
`set_copy_user_specified_void_ptr_in_molecule_copy_constructor(int)` controls
copying the molecule key (default off). The similarly named
`set_copy_user_specified_atom_void_ptrs_during_create_subset(int)` and
`set_copy_atom_based_user_specified_void_pointers_during_add_molecule(int)`
currently have no effect: the Atom copy constructor always copies the slot.
These process-wide controls are not exposed as Julia settings.
Text records are owned by the molecule and returned as independent snapshots;
integer keys are not serialized as SDF metadata.

### Graph-region traversal

```julia
m = MolFromSmiles("CCCO")
shells = atoms_by_radius(m, [0], 2)  # [[0], [1], [2]]
region = reduce(vcat, shells)       # [0, 1, 2]
side = down_the_bond(m, 0, 1; include_endpoint=true)  # [1, 2, 3]
```

Shells use minimum bond distance to any seed; Julia entry `shells[r+1]` holds
radius r. Repeated seeds are ignored, trailing empty shells are retained, and
unreachable components are excluded. Each shell is sorted by atom ID.
`down_the_bond` excludes both endpoints by default, matching Python. Include the
destination with `include_endpoint=true`; the source is always excluded.
A ring bond returns `nothing`, while a terminal destination gives an empty
vector by default. Unbonded or identical endpoints raise `ArgumentError`.
Both operations return owned arrays of zero-based IDs. Radius traversal is shared
with Python via `Molecule_Lib/graph_regions.h`; bond-side traversal calls
`Molecule::DownTheBond`. Neither populates the all-pairs distance cache. After structural edits these
snapshots retain the old IDs; capture new results for the edited molecule.

### Targeted molecular edits

```julia
m = MolFromSmiles("[13CH3]OCC[15NH2]")
remove_isotopes!(m, [0])       # clear carbon label, retain nitrogen label
remove_bonds_to_atom!(m, 1)   # disconnect oxygen, retain atoms and IDs
remove_atoms_by_element!(m, 8)  # remove oxygen atoms, renumber survivors
remove_non_periodic_table_elements!(m)  # remove native custom-element atoms
```

All return the molecule. Atom selections and element numbers are validated before
mutation. Selective isotope clearing uses the same `unset_implicit_h=true` default
as all-atom `remove_isotopes!`; false avoids an unconditional H reset. Native
isotope clearing can still relax a fixed H flag if its count agrees with normal
valence.
Element-based hydrogen removal preserves labelled, charged, bridging and otherwise
non-removable hydrogens, just like `remove_explicit_hydrogens!`. The custom-element
helper retains periodic elements (including metals) and dummy atoms (`*`).
Discard views, embeddings and derived snapshots after structural edits. Isotope
clearing preserves atom numbering and application metadata keys.

### Rotation, dihedral sampling and 3D stereo

```julia
translate_coordinates!(m, [1,0,0]; atoms=[0,2])
translate_coordinates!(m, [0,1,0]; selection=[1,0,1,0], flag=1) # four atoms
rotate_coordinates!(m, [0,0,1], pi/2)  # normalized axis through origin; radians
conformers = dihedral_scan(m, 1, 2, 45; bump_check=1.0)  # degrees, native units
size(conformers)  # (3, natoms(m), number of surviving conformers)
set_coordinates!(m, conformers[:,:,1])  # only if at least one survives
success = discern_chirality_from_3d_structure!(m)
```

Rotation and translation accept either zero-based atom IDs via `atoms`, or a
per-atom integer/Bool `selection` mask whose entries equal `flag`. Omitting both
moves all atoms; an empty atom list moves none. Arguments are validated before
mutation. Partial selections can distort bonds without changing stored stereo.
Rotation normalizes its nonzero axis; it does not rotate around the centroid
unless you first translate there. Coordinate storage remains Float32.

Dihedral scanning uses the existing native method, returns owned coordinate
arrays and restores the starting coordinates. The original conformation is not
included. The destination side of a non-ring bond rotates; increments must satisfy
`1 < abs(degrees) < 180`, and negative increments are treated as positive.
Bump checking rejects close nonbonded pairs across the moving/fixed partition,
excluding axis atoms. This is sampling, not minimization or a chemical assessment
of whether the bond should rotate. Invalid arguments raise before scanning.

3D chirality perception returns the native Boolean success flag. Non-3D input
returns false and retains any existing centres. On 3D input it removes existing
centres and perceives tetrahedral carbon centres; it does not assign CIP R/S,
nitrogen chirality or double-bond stereo. Failure may leave a partially updated
set. Finite coordinates and nondegenerate bonds are checked first, but the native
algorithm has no general near-planarity filter. Refresh stereo snapshots and
embeddings after perception. Atom IDs and coordinates are unchanged.

### Complete ring snapshots

```julia
m = MolFromSmiles("C12C3C4C1C5C2C3C45")  # cubane
first_ring = ring(m, 0)                  # direct ring index is zero-based
info = ring_info(m)                      # owned SSSR summary
length(info.rings)                       # 5
info.bond_rings                          # zero-based bond-list IDs per SSSR ring
info.atom_membership                    # per-atom SSSR counts
info.bond_membership                    # per-bond SSSR counts
number_non_sssr_rings(m)                 # 1 extra retained square
extra = non_sssr_ring(m, 0)
extra.aromaticity_known                  # inspect before interpreting aromatic
fused_system_size(m)                     # 5 rings at each of the eight atoms
fused_system_identifier(m, 0)            # opaque native ID, not a group position
```

`rings(m)` keeps its existing owned record format. `ring(m, i)` returns only one
record, with fusion-neighbour positions still referring to the complete one-based
ring list. `non_sssr_rings(m)` returns owned extra-ring records; unlike Python's
same-named count method, use `number_non_sssr_rings(m)` for the count. Extra records
contain atoms, bond-list IDs, aromaticity and its known flag. SSSR fusion metadata
is not maintained equivalently for those rings and is not invented here.

`ring_info(m)` replaces Python's borrowed `ring_info`/`GetRingInfo` object with
ordinary owned Julia arrays and records. Its memberships count only its captured
SSSR rings. Native bond membership can also include non-SSSR extras, so the two
counts can differ in cage systems such as cubane. Neither set enumerates every
possible cycle. Recompute all snapshots after edits or reordering.

Fused-system ID/size functions accept a molecule and zero-based atom ID, an
AtomView, or a molecule alone for an owned per-atom array. Sizes count SSSR rings,
not atoms. A spiro atom selects one native system in these scalar representations;
use `ring_systems` when the atom must be represented in both overlapping groups.
Use `label_atoms_by_ring_system(m; include_spiro=true)` for spiro-spanning labels;
there is no separate NumPy-specific alias in Julia.


Ring bond IDs use native sequential bond numbering rather than a pointer-to-index
hash map. See the [ring snapshot benchmark](benchmarks/README.md#native-bond-numbers-versus-pointer-maps-in-ring-snapshots)
for the size-dependent timings and test methodology.

### Atom views and editing selections

```julia
m = MolFromSmiles("CCO")
a, b, c = collect(m)
are_bonded(a,b)                       # true
distance_between_atoms(a,c)           # geometric distance from current coordinates
remove_atoms!(m; mask=[false,true,false]) # remove atom 1
m = MolFromSmiles("CCO")              # fresh graph for bond-list editing
remove_bond!(m, 0)                    # zero-based current bond-list index
remove_last_atoms!(m, 1)              # native chop; count checked before mutation
```

AtomView-pair operations require the same native parent molecule. Copies or
separately parsed identical structures are different parents and are rejected.
Coordinate changes remain visible through views. Structural edits invalidate
views; bounds checks detect removed indices but cannot detect an in-range index
whose atom has changed after reordering or deletion.

Mask removal is a keyword to distinguish it from positional atom-ID lists:
`remove_atoms!(m, [0,2])` removes those IDs, while
`remove_atoms!(m; mask=[true,false,true])` selects entries by position. Integer
masks use equality to `flag` (default 1); mask length must equal natoms(m).
Inputs are not modified. Last-N removal accepts zero through natoms(m), with
complete removal allowed. Bond removal uses current native bond-list positions;
reacquire snapshots after edits. These mutators return the molecule.


The native resize/chop path now invalidates cached hydrogen counts on surviving
atoms that lose neighbours, matching ordinary bond removal and respecting its
file-scope H-known reset policy. Previously a truncated tetrahedral carbon could
retain a stale zero-H count. Atoms whose neighbours are unchanged retain their
fixed H information.
