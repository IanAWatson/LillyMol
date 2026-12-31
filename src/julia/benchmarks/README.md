# Mixed-language molecular-property benchmark

These scripts keep chemical selection and counting in Python or Julia, using
primitive C++ atom/connection-table accessors. Workloads are selected with
`--workload`:

- **`aromatic_acid`:** return whether any neutral, non-aromatic carbon with three
  connections has a terminal neutral double-bonded oxygen, a neutral hydroxyl
  oxygen, and a single bond to an aromatic atom (`Ar–C(=O)–OH`). The hydroxyl has
  one attached hydrogen and exactly one heavy-atom neighbour. Aromatic atoms can
  belong to heterocycles. Carboxylates, esters, amides and phenylacetic acids are
  excluded. Explicit hydrogen nodes and bracket/implicit H are handled. Search
  stops at the first qualifying group. No SMARTS/substructure search is used.
- **`lipinski`:** return `(donors, acceptors)` using historical LillyMol Lipinski
  definitions: sum hydrogens attached to N/O, and count N/O atoms. NH2 contributes
  two donors; charges do not exclude atoms. This is **not** a refined donor/site
  count or the full four-property rule-of-five calculation. Host code counts
  explicit H neighbours and reads per-atom implicit/bracket H properties. No
  library donor/acceptor descriptor routine is called in timed code.
- **`fraction_sp3` (default):** count sp3 carbons divided by total carbons, or zero
  when there is no carbon. The original workload is retained. An optional RDKit
  native whole-descriptor reference is separate from interface comparisons.

Run from `src`, using interpreters compatible with the installed bindings:

```sh
../run_python.sh julia/benchmarks/property_workload.py --backend lillymol input.smi \
    --limit 10000 --repeats 5 --values /tmp/python_lillymol.values
../run_python.sh julia/benchmarks/property_workload.py --backend rdkit input.smi \
    --limit 10000 --repeats 5 --values /tmp/python_rdkit.values
../run_julia.sh julia/benchmarks/property_workload.jl input.smi \
    --limit 10000 --repeats 5 --values /tmp/julia_lillymol.values
```

For either new connection-table workload, use the same flag on all backends:

```sh
../run_python.sh julia/benchmarks/property_workload.py --backend lillymol input.smi \
    --workload aromatic_acid --values /tmp/acid_python_lillymol.values > /tmp/acid_python_lillymol.tsv
../run_python.sh julia/benchmarks/property_workload.py --backend rdkit input.smi \
    --workload aromatic_acid --values /tmp/acid_python_rdkit.values > /tmp/acid_python_rdkit.tsv
../run_julia.sh julia/benchmarks/property_workload.jl input.smi \
    --workload aromatic_acid --values /tmp/acid_julia.values > /tmp/acid_julia.tsv
python3 julia/benchmarks/report_workloads.py \
    /tmp/acid_python_lillymol.tsv /tmp/acid_python_rdkit.tsv /tmp/acid_julia.tsv \
    --values /tmp/acid_python_lillymol.values /tmp/acid_python_rdkit.values /tmp/acid_julia.values
```

Replace `aromatic_acid` with `lipinski` and change output paths to run the other
workload. `--values` writes one row per molecule; Lipinski rows contain two
comma-separated integer values in donor,acceptor order. The summary helper checks
per-row agreement when supplied these files and exits nonzero on disagreement.
It computes **speed versus slowest = slowest interface median / row median**:
the slowest supplied scalar/view path is 1.00× and larger numbers mean faster. Absolute
median seconds are retained. Whole-native references never set this baseline;
array paths are shown separately relative to the same interface baseline.

`--native-reference` explicitly adds the RDKit C++ descriptor for `fraction_sp3`.
It is off by default and not available for the two connection-table workloads.
The Julia and Python scalar paths below do not call this native descriptor.

Set `PYTHON`/`JULIA` for the launcher if needed. A compatible installed wheel can
run the Python script directly. RDKit is required only for its benchmark backend,
not for LillyMol or its Julia tests. `examples.smi` provides a small fraction-sp3
input; `connection_examples.smi` contains positive/negative aromatic-acid cases
and hydrogen-count edge cases.

Each backend reads the same prefix of a headerless SMILES file. Parse failures
are fatal rather than silently changing the dataset. LillyMol input uses bulk
`slurp`; RDKit uses its native SMILES supplier. No standardisation or fragment
selection is added by the scripts. Toolkit parsing/sanitisation defaults remain.
Optional value files retain input order and allow per-molecule comparison;
matching aggregate checksums alone does not establish agreement.

Input/setup time is reported separately and can include initial reader-wrapper
compilation. Property timings use memory-resident molecules, one full warm-up
per kernel, and five repetitions by default. Julia warm-up excludes JIT
compilation and populates native perception caches. Garbage collection is run
before each timed pass in both languages; allocating the result array remains
inside timing. Startup, imports, input parsing, validation and value-file output
are excluded from calculation timings. Run the backends **sequentially**, not
concurrently, when comparing times. Small datasets can be dominated by Julia
startup/compilation, which these kernel timings deliberately do not measure.

## Kernels and what they measure

- **Python/LillyMol scalar:** Python loops over atom IDs and performs the selected
  workload using primitive native atom and connection-table calls.
- **Python/RDKit scalar:** Python loops over RDKit atom objects and performs the
  same workload using primitive native atom and connection-table calls.
- **Julia/LillyMol scalar:** Julia loops over atom IDs using the equivalent
  checked scalar property functions, with selection/counting in Julia.
- **Julia/LillyMol views:** Julia loops over parent-retaining `AtomView` objects.
- **Julia/LillyMol bulk (fraction_sp3 only):** Julia obtains atomic-number and hybridisation arrays,
  then counts using Julia arrays. There are two native calls, but hybridisation
  is computed for every atom, including heteroatoms, and arrays are allocated.
- **Python/RDKit native (opt-in):** `CalcFractionCSP3` performs the whole property in C++.
  This is a separate native baseline, **not the same host-language workload**.

The scripts verify all kernels for one backend return identical values. Native
chemistry, stored versus recomputed atom properties, object wrappers, bounds
checks and allocation strategies differ across toolkits. These measurements
compare practical API paths; they do not isolate the cost of Python versus Julia
or establish that one toolkit is universally faster.

## Local pilot: 10,000 molecules

Measured on an Intel Core i7-8700K, Ubuntu, using Julia 1.12.5, Python 3.15.2,
RDKit 2026.09.2 and the optimised native LillyMol build. Input was
`/home/ian/rand10k.smi`; all 10,000 records were accepted by both toolkits.
The input SHA-256 was
`15334810b21ae2dcfcfc25d8010b2df1a99e9d9ff8e7026d5e4b2a716c441523`.
The following final measurements were run sequentially. Times are seconds for
one complete warm pass over the collection; five repetitions were measured.

### Aromatic-acid detection

All three backends agreed for every molecule: 281 contained a qualifying acid.
These kernels contain the graph-walking logic in the host language; no SMARTS or
whole-property C++ implementation is involved.

| Interface path | Median seconds | Speed vs slowest |
|---|---:|---:|
| Julia/LillyMol scalar | 0.040932 | 12.14× |
| Julia/LillyMol AtomView | 0.056587 | 8.78× |
| Python/LillyMol scalar | 0.075888 | 6.55× |
| Python/RDKit scalar | 0.496886 | 1.00× |

### Connection-table Lipinski counts

Both counts agreed per molecule across all three backends. Collection totals
were 17,818 N/O-attached hydrogens and 64,779 N/O atoms. No native Lipinski
counter was used inside the timed kernels; those counters serve only as test
oracles outside timing.

| Interface path | Median seconds | Speed vs slowest |
|---|---:|---:|
| Julia/LillyMol scalar | 0.032173 | 10.96× |
| Julia/LillyMol AtomView | 0.042684 | 8.26× |
| Python/LillyMol scalar | 0.053924 | 6.54× |
| Python/RDKit scalar | 0.352469 | 1.00× |

### Fraction-sp3-carbon pilot

The earlier fraction-sp3 measurements are retained with normalised ratios. The
fully native descriptor is separated, since it does not exercise the same host
logic and interface work.

| Interface path | Median seconds | Speed vs slowest |
|---|---:|---:|
| Julia/LillyMol scalar | 0.020711 | 17.85× |
| Julia/LillyMol AtomView | 0.032869 | 11.25× |
| Python/LillyMol scalar | 0.052768 | 7.01× |
| Python/RDKit scalar | 0.369776 | 1.00× |

The Julia bulk-array path took 0.020288 seconds (18.23× relative to the same
interface baseline). The separate RDKit fully native descriptor took 0.012613
seconds; it has no interface-comparison ratio.

For this workload Julia's scalar path was about 2.5 times faster than the
Python/LillyMol loop and 18 times faster than the Python/RDKit loop. RDKit's
fully native property remained faster than either mixed-language Julia path.
The bulk path was roughly tied with Julia scalar here: fewer language crossings
are offset by arrays and hybridisation of heteroatoms that the scalar kernel
skips. Atom views were convenient but measurably slower than direct atom IDs.

The pilot also exposed a Julia inference issue: raw native array results left
array element types unknown to Julia. Asserting the documented `Vector{Int}`
return types for atomic numbers and the private hybridisation codes reduced the
bulk median from about 0.141 to 0.020 seconds, without changing values. A separate
sequential control process reinstated only the two old, untyped wrapper
definitions and confirmed the 0.141-second result. No native calculation changed.

### Fraction-sp3 chemical agreement

Julia/LillyMol and Python/LillyMol agreed for every molecule. RDKit agreed for
9,999 of 10,000 molecules. The difference was record 3145, CHEMBL3815234:

```text
C1=CC=C2C(=C1)C1=C(C(O2)C2=CC=C(I)C=C2)S[C+](S1)N(CC)CC
```

LillyMol returned 0.30 and RDKit 0.25. The three-connected carbon cation is
assigned sp3 by LillyMol's current native fallback and sp2 by RDKit. This is a
native hybridisation difference for further review, not a Julia binding error.
It has been retained and reported rather than filtered out or corrected by the
benchmark. Consequently the two toolkit checksums differ; the per-molecule
value files identify why.

### Why not molecular refractivity first?

LillyMol has the native `iwdescr` descriptor `cmr`, but it uses the historical
contribution model and scaling, not RDKit's Crippen MolMR model. Calling the whole
iwdescr calculator also computes other enabled/core descriptors. Those timings
would conflate different chemistry and different amounts of native work. A
refractivity comparison remains useful if those differences are measured and
reported explicitly; fraction sp3 carbon gives a clearer first mixed-language
example.

## Validation and next workload

Run the focused Python tests with the binding launcher and the Julia tests with
its launcher:

```sh
../run_python.sh julia/benchmarks/test_workloads.py
../run_julia.sh -e 'using Test,LillyMol; include("julia/test/benchmark_workloads.jl")'
```

The fixtures include benzoic/heteroaromatic acids, multiple acid groups, explicit
OH hydrogens, phenylacetic acid, esters, amides, carboxylates, ammonia/ammonium and
water. RDKit tests exercise hydrogen nodes both retained and suppressed. Library
Lipinski counts are independent test oracles, never timed implementations. The
normalisation test deliberately gives a native reference the largest time and
verifies that it cannot change the scalar/view ratios.

## Graph traversal and recursion

`graph_workload.py` and `graph_workload.jl` add two host-language workloads:

- `hetero_separation`: breadth-first search from every heteroatom (anything
  other than C/H), returning the maximum finite shortest-path bond distance to
  another heteroatom. Disconnected pairs are ignored; no connected heteroatom
  pair returns zero. No native distance matrix or graph algorithm is called.
- `paths5`: recursively count simple paths of exactly five bonds, visiting no
  atom twice within a path. All atom types participate. Reverse traversals are
  divided out, so each undirected path is counted once. Different paths with
  the same endpoints are distinct. This is a bounded recursion benchmark, not
  a search for the longest simple path.

Each workload has three separately timed phases:

- `direct`: obtain atomic numbers once per molecule using scalar calls, and
  obtain neighbours from the native molecule each time an atom is traversed.
- `cached`: traverse previously extracted, host-owned adjacency arrays and
  atomic numbers. No molecule access occurs within this phase.
- `total`: extract atomic numbers/adjacency and then traverse them, including
  allocation of those arrays. Extraction is repeated in every timed run.

`extract` is also timed separately. Reading, imports, Julia compilation and
warmup are excluded from the calculation phases. The cold read measurement is
informational and should not be used as a controlled parsing comparison; the
report does not assign speed ratios to it. The RDKit loader uses
`SmilesParserParams.removeHs=False` to retain explicit input hydrogen atoms
(the SMILES supplier removes them). This loading difference is outside the
calculation timings.
The host representations use zero-based atom identities, including in Julia;
Julia array indexing adds one. Both languages use an array-backed BFS queue
with a moving head and a visited array for recursion. These are deliberately
straightforward implementations, not maximally tuned graph algorithms.
Julia annotates the existing owned connection-array return type so traversal
can be inferred; this does not change the binding or the native calculation.

Run the three backends sequentially to avoid timing interference:

```shell
PYTHON=/path/to/python ../run_python.sh julia/benchmarks/graph_workload.py \
  input.smi --backend lillymol --values /tmp/graph-lm.values > /tmp/graph-lm.tsv
PYTHON=/path/to/python ../run_python.sh julia/benchmarks/graph_workload.py \
  input.smi --backend rdkit --values /tmp/graph-rd.values > /tmp/graph-rd.tsv
../run_julia.sh julia/benchmarks/graph_workload.jl \
  input.smi --values /tmp/graph-jl.values > /tmp/graph-jl.tsv
python3 julia/benchmarks/report_graph_workloads.py \
  /tmp/graph-lm.tsv /tmp/graph-rd.tsv /tmp/graph-jl.tsv \
  --values /tmp/graph-lm.values /tmp/graph-rd.values /tmp/graph-jl.values
```

Defaults are 10,000 molecules and five warm repetitions. Results contain one
`distance,path_count` pair per molecule. The report checks exact per-molecule
agreement before printing comparisons. Each phase has its own slowest=1 speed
baseline; compare absolute times when assessing extraction/traversal costs.
Retaining all adjacency arrays increases memory consumption. Recursive counts
can grow rapidly for large, highly connected molecules; these timings describe
the sampled collection and are not general toolkit speed guarantees.

Focused graph tests:

```shell
PYTHON=/path/to/python ../run_python.sh julia/benchmarks/test_graph_workload.py
../run_julia.sh -e 'using Test,LillyMol; include("julia/test/graph_workloads.jl")'
```

Fixtures cover empty/single-atom graphs, disconnected heteroatoms, a chain,
cyclic shortest paths, branching, reversal counting and rejection of revisits.
Python checks a native RDKit distance-matrix oracle outside the timed kernels.
A CLI regression retains explicit hydrogen nodes and compares all 21 molecular
fixtures between Python backends. The Julia graph tests also run in the full
Julia suite.

### Graph results: 10,000 molecules

Measured on the same Intel Core i7-8700K Ubuntu host as the property workloads,
using Julia 1.12.5, Python 3.15.2, RDKit 2026.09.2 and the native optimised
LillyMol build. Five warm repetitions per phase; backends ran sequentially
with no concurrent test jobs. Reading/imports and compilation are excluded.
All 10,000 per-molecule `(distance,path_count)` pairs agreed across all three
backends, including agreement between direct, cached and total variants.
Distance checksum was 119,888 and path-count checksum was 991,022.

#### Adjacency extraction

| Phase | Backend | Median seconds | Speed vs slowest in phase |
|---|---|---:|---:|
| extract | julia/lillymol | 0.050563 | 16.64× |
| extract | python/lillymol | 0.219677 | 3.83× |
| extract | python/rdkit | 0.841124 | 1.00× |

#### Heteroatom separation

| Phase | Backend | Median seconds | Speed vs slowest in phase |
|---|---|---:|---:|
| direct | julia/lillymol | 0.357249 | 11.06× |
| direct | python/lillymol | 0.772821 | 5.11× |
| direct | python/rdkit | 3.950521 | 1.00× |
| cached | julia/lillymol | 0.049125 | 8.11× |
| cached | python/lillymol | 0.390591 | 1.02× |
| cached | python/rdkit | 0.398483 | 1.00× |
| total | julia/lillymol | 0.119907 | 9.97× |
| total | python/lillymol | 0.580575 | 2.06× |
| total | python/rdkit | 1.195677 | 1.00× |

#### Recursive five-bond paths

| Phase | Backend | Median seconds | Speed vs slowest in phase |
|---|---|---:|---:|
| direct | julia/lillymol | 0.662059 | 11.42× |
| direct | python/lillymol | 1.550113 | 4.88× |
| direct | python/rdkit | 7.559511 | 1.00× |
| cached | julia/lillymol | 0.082357 | 9.93× |
| cached | python/rdkit | 0.813786 | 1.00× |
| cached | python/lillymol | 0.817433 | 1.00× |
| total | julia/lillymol | 0.131872 | 12.09× |
| total | python/lillymol | 1.005263 | 1.59× |
| total | python/rdkit | 1.593829 | 1.00× |


Direct molecule traversal shows Python/LillyMol about 4.9–5.1 times faster than
Python/RDKit for these workloads, and Julia/LillyMol another 2.2–2.3 times
faster than Python/LillyMol. When traversal uses only host-owned arrays, the
Python implementations are essentially equal, while Julia is about 8 times
faster for BFS and 10 times faster for recursive path counting. This supports
separating molecule-access overhead from host-language execution rather than
assuming a single speed ratio for all workloads.

Extraction also matters: for a single calculation, compare `total`, not just
`cached`. For example, heteroatom separation takes 0.120 seconds in Julia,
0.581 seconds in Python/LillyMol and 1.196 seconds in Python/RDKit including
extraction. Extracted arrays can be reused for multiple calculations, provided
the molecule has not changed. Timing differences include allocations and
wrapper/API design as well as language execution; they do not isolate a
single underlying cause or predict every application.


## Native bond numbers versus pointer maps in ring snapshots

`ring_snapshots.jl` measures warmed `ring_info` (`sssr`) and
`non_sssr_rings` (`extra`) calls. Parsing, initial ring/aromaticity perception and
compilation are outside timed loops. Each reported value is the median of five
batches, with a full Julia GC before each batch. Timings include snapshot
construction, owned Julia arrays and the language boundary; they do not isolate
the bond-index lookup. C++ allocations are included in elapsed time.

Run against each built implementation, saving output before rebuilding:

```sh
JULIA=/path/to/julia ../run_julia.sh julia/benchmarks/ring_snapshots.jl pointer_map > /tmp/rings-map.tsv
# Rebuild the binding with native sequential bond numbering.
JULIA=/path/to/julia ../run_julia.sh julia/benchmarks/ring_snapshots.jl bond_numbers > /tmp/rings-numbers.tsv
```

Local results on Intel i7-8700K, Julia 1.12.5, optimized native build:

| Molecule | Operation | Atoms | Pointer map µs/call | Bond numbers µs/call | Speed ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| triangle | sssr | 3 | 4.13 | 3.93 | 1.05× |
| triangle | extra | 3 | 1.25 | 1.14 | 1.10× |
| two_triangles | sssr | 6 | 5.94 | 5.34 | 1.11× |
| two_triangles | extra | 6 | 1.32 | 1.13 | 1.18× |
| benzene | sssr | 6 | 4.68 | 4.00 | 1.17× |
| benzene | extra | 6 | 1.33 | 1.13 | 1.18× |
| naphthalene | sssr | 10 | 6.24 | 5.51 | 1.13× |
| naphthalene | extra | 10 | 1.43 | 1.18 | 1.22× |
| cubane | sssr | 8 | 10.73 | 9.51 | 1.13× |
| cubane | extra | 8 | 2.88 | 2.02 | 1.42× |
| large_triangle | sssr | 603 | 57.95 | 6.18 | 9.37× |
| large_triangle | extra | 603 | 52.19 | 1.14 | 45.86× |
| large_cubane | sssr | 608 | 65.78 | 11.72 | 5.61× |
| large_cubane | extra | 608 | 58.62 | 3.13 | 18.70× |

The two-triangle case has disconnected cyclopropanes. The large cases attach a
600-carbon chain to a triangle or cubane. Small cases show modest gains, with
the single-triangle difference close enough to noise that it should not be
interpreted precisely. The large-molecule improvement is much clearer: the old
map allocated a node per bond even though only a small ring system was visited.
Native numbering is a sequential pass followed by short atom-connection scans.
No previous-bond optimisation was added.

`extra` on triangle, benzene and naphthalene cases returns an empty ring list;
these rows measure an empty result, not ring traversal. The revised implementation
also skips numbering when there are no ring records to return. It therefore avoids
the old whole-molecule map construction even in empty-result cases.

Numbers are refreshed unconditionally once per nonempty snapshot operation, so
they match current zero-based bond-list positions after edits. Tests verify SSSR
and non-SSSR bond IDs following atom removal and bond additions. This changes
native derived bond-number bookkeeping, not chemical connectivity.
