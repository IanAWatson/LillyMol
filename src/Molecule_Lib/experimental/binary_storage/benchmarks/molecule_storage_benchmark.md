# SMILES versus molecule protobuf timing

Build and run from `src`:

```shell
bazel $(./output_user_root.sh) build -c opt --config=native \
  //Molecule_Lib/experimental/binary_storage:molecule_storage_benchmark
python3 Molecule_Lib/experimental/binary_storage/benchmarks/run_molecule_storage_benchmark.py ~/rand100k.smi \
  --executable bazel-bin/Molecule_Lib/experimental/binary_storage/molecule_storage_benchmark \
  --output-dir /tmp/molecule_storage_results --repeats 3
```

Use `--workload rings` to repeat only the full-ring workload.

This is a single-threaded benchmark. `--limit` is the number of input records
examined, not the number retained. The default is 100,000. No chemical
standardisation or stereochemistry removal is applied. Invalid or unsupported
records are counted and omitted from *both* formats. A unique-SMILES and name
comparison verifies every retained molecule before timing.

The driver creates `supported.smi` and `supported.tfdata` from the same molecules,
plus gzip level-6 copies, `memory.csv`, `stream.csv`, logs, and `metadata.json`.
It refuses to continue if formats give different aggregate workload checksums.
The gzip measurements describe size and compression time; compressed read
throughput is not benchmarked.

## What is timed

All reconstruction measurements create fresh Molecule objects, perform the
requested work and destroy them. Whole-batch steady-clock timing avoids a clock
call per molecule. Each workload is independent, not a continuation of the
previous measurement. Format execution order reverses on alternate repetitions.
Results include medians, minima and maxima; tiny subgroups should not be treated
as reliable microbenchmarks.

| Format | Work before optional downstream operation |
| --- | --- |
| `smiles` | Parse structure and identifier from the original record |
| `smiles_structure` | Parse only the pre-extracted structure, omitting the identifier |
| `protobuf` | Decode bytes into a reusable proto and call BuildFromProto |
| `protobuf_fresh` | Decode into a fresh proto and reconstruct, including proto destruction |
| `decoded_proto` | Reconstruct from an already decoded proto; excludes decoding |

Downstream workloads are full SSSR perception (`sssr_rings()`), aromaticity,
and unique SMILES. Neither `nrings()` nor `number_sssr_rings()` alone is used: both can return
an Euler count without perceiving the rings. Timings include reconstruction; subtracting
the reconstruction median gives an approximate, not independently measured,
incremental perception cost.

In-memory inputs include all serialized records and decoded protos. Their peak
RSS is therefore a corpus/benchmark memory cost, not a streaming reader's memory
requirement. Streaming measurements use a separate process for each format,
workload and repetition, including file opening, reading, TFDataRecord CRC checks,
decoding and reconstruction. Startup time is excluded from C++ timings, but the
driver records process wall time separately. Prepared files will normally be in
the filesystem cache; these are warm-cache comparisons, not disk benchmarks.

Serialization measurements start from freshly reconstructed, equivalent molecules
on each repetition. Molecule construction is outside the timer. SMILES generation
includes structure, identifier and newline; protobuf writing includes ToProto and
SerializeToString with reusable output objects. Prepared-record file-writing
measurements are separate and do not include serialization or fsync.

Groups are `all`, `acyclic`, `ordinary_ring`, `complex_ring` (strongly fused or
spiro), and `large_60plus`. The three topology categories partition the
input; large molecules overlap the topology categories. Categorisation and
correctness checks happen outside the timer. Neither geometry nor fragment caches
are stored in this baseline.

## Interpretation

The goal is to distinguish decoding, graph construction, and perception costs.
Protobuf is not assumed to be faster. The SMILES input spelling matters:
aromatic SMILES can require Kekule assignment while explicit Kekule input may
avoid that work. Record the input dataset and build settings when comparing runs.
Results from one machine or collection are not universal throughput claims.

Before adding ring caches, compare reconstruction with reconstruction-plus-rings,
and inspect the cyclic subgroups. A ring cache can potentially save perception
work, but cannot eliminate graph construction or protobuf decoding. Cache read,
validation and allocation costs would need their own measurements.

## Baseline: rand100k, 2026-11-30

Measured on an Intel Core i7-8700K (6 cores/12 logical CPUs), Ubuntu x86-64,
GCC 15.2.0, Bazel `-c opt --config=native`. Each timing is the median of three
runs. All 100,000 records were supported; none were filtered out. Every retained
molecule passed unique-SMILES/name round-trip checks. Topology groups contained
735 acyclic, 92,543 ordinary cyclic, and 6,722 strongly fused/spiro molecules.
There were no molecules with 60 or more atoms, so larger molecules still need a
separate dataset.

Raw summaries: [in-memory CSV](molecule_storage_results/memory.csv),
[streaming CSV](molecule_storage_results/stream.csv), and
[environment and file metadata](molecule_storage_results/metadata.json).
Ring rows were measured separately after verifying that full perception requires
`sssr_rings()`. The two runs used identical SMILES and protobuf files (SHA256
checksums are in the metadata).

### In-memory processing

Seconds for 100,000 molecules, including reconstruction and destruction:

| Representation | Reconstruct | + full rings | + aromaticity | + unique SMILES |
| --- | ---: | ---: | ---: | ---: |
| SMILES, including identifiers | 1.035 | 2.252 | 2.524 | 5.879 |
| Protobuf, reused decoder | 1.010 | 2.259 | 2.570 | 5.896 |
| Already decoded proto | 0.967 | 2.178 | 2.505 | 5.870 |
| Protobuf, fresh decoder | 1.229 | 2.451 | 2.797 | 6.062 |

A fresh protobuf decoder is slower than reusing one. Excluding decoding saves
little in the in-memory measurements; this suggests that graph construction and
allocation deserve profiling before assuming parsing is the main cost.

Full rings add about 1.25 seconds to protobuf processing here. On the complex-ring
subset, reconstruction is 0.078 seconds and reconstruction plus full rings is
0.332 seconds. A ring cache therefore has a measurable opportunity, especially
for complex systems. Those differences are only an upper bound on potential
savings: reading and constructing a ring cache would have its own cost.

### Streaming

Seconds for the same 100,000 records, with file I/O and reusable protobuf decoding:

| Representation | Reconstruct | + full rings | + aromaticity | + unique SMILES |
| --- | ---: | ---: | ---: | ---: |
| SMILES | 0.638 | 1.377 | 1.591 | 3.926 |
| Protobuf TFDataRecord | 0.613 | 1.397 | 1.589 | 3.804 |

Streaming peak RSS was approximately 7.4–7.6 MiB for both formats. The in-memory
benchmark peaked at about 1,158 MiB because it retains the entire corpus and
constructs another batch for serialization. Its working set and allocator state
are different; compare formats within each mode rather than interpreting the
difference between modes as a pure I/O cost. Small read-speed differences should
not be treated as significant: see the min/max ranges in the raw CSVs.

### Storage and writing

| File format | Bytes | Gzip level 6 bytes |
| --- | ---: | ---: |
| SMILES, identifiers and newlines | 7,449,205 | 1,982,059 |
| Protobuf TFDataRecord | 41,309,465 | 6,329,929 |

The protobuf payload alone is 39,709,465 bytes. TFDataRecord adds 16 bytes per
molecule, bringing the uncompressed ratio to 5.55 times SMILES. With gzip the
ratio is 3.19. Compression/decompression throughput is not compared here.

Generating serialized records from freshly reconstructed molecules took 0.565
seconds for SMILES and 0.188 seconds for protobuf, about a threefold difference.
Writing already prepared records to files took approximately 0.013 seconds and
0.030 seconds respectively, without fsync; these are warm buffered writes.

This baseline shows a write-speed advantage, but no clear read-speed advantage
for protobuf on this collection. Ring caching could save real work; it should
be evaluated against its storage and reconstruction costs rather than assumed
to be free. Additional aromatic-SMILES and larger-molecule datasets are needed
before generalising these results.

## RDKit side comparison

The same `/home/ian/rand100k.smi` was tested with RDKit 2026.09.2, Python
3.15.0a7, on the same machine. This is an in-memory Python benchmark, not a
controlled C++ toolkit comparison. It should be used to compare representations
within RDKit, rather than to attribute differences from LillyMol to one cause.

The benchmark uses RDKit's native `Mol.ToBinary()` and `Chem.Mol(binary)`
interfaces, rather than Python `pickle.dumps`/`loads`. See RDKit's
[preservation documentation](https://www.rdkit.org/docs/GettingStartedInPython.html#preserving-molecules).
SMILES were parsed with default sanitisation before serializing. Binary decoding
does not rerun sanitisation. Molecules are reconstructed and destroyed one at a
time, with a common atom-count checksum. Input splitting, preparation, round-trip
validation and file writing are outside the timed loops. Five modes run in
alternating order for three repetitions, after a small untimed warm-up.

RDKit accepted 99,999 of the 100,000 input records. Record 81,214,
`CHEMBL3924478`, failed with an explicit-valence-five nitrogen error:

```text
C1=CC=N2=NC(=CN12)C1=CC=C(C=C1)C(F)(F)F
```

There was no fallback to unsanitised molecules. All timing modes use the same
99,999 retained records. For both binary variants, every molecule passed a
canonical isomeric-SMILES comparison against its sanitised source. Immediately
after decoding, before SMILES generation could fill caches, ring counts matched
and `NeedsUpdatePropertyCache()` was false for every molecule.

| Operation | Median seconds | Molecules/second |
| --- | ---: | ---: |
| SMILES, default sanitisation | 14.933 | 6,696 |
| SMILES, sanitisation and name property | 15.274 | 6,547 |
| SMILES, sanitisation disabled (not equivalent readiness) | 2.114 | 47,311 |
| Native binary, default properties | 5.798 | 17,248 |
| Native binary, name preserved | 5.787 | 17,281 |

Default binary reconstruction is 2.58 times faster than default sanitised SMILES
parsing here. With names preserved, the ratio is 2.64. Unsanitised SMILES parsing
is faster still, but does not produce equivalently processed molecules. This
supports the interpretation that avoiding repeated chemical processing is the
important advantage, rather than avoiding SMILES syntax alone.

Default binary pickling omits the molecule name. A second variant uses
`MolProps | PrivateProps` (17) to retain `_Name`, without requesting all computed
properties. Both variants preserve the molecular graph and its stereochemical
representation; the canonical isomeric-SMILES validation checks their round trip.

| Binary variant | Payload bytes | With 8-byte record lengths | Gzip level 6, framed |
| --- | ---: | ---: | ---: |
| Default | 41,793,126 | 42,593,118 | 7,484,268 |
| Name preserved | 45,771,309 | 46,571,301 | 8,140,459 |

For scale, the original 100,000 SMILES records occupy 7,449,205 bytes including
identifiers/newlines; the binary sizes above exclude the one rejected record.
Gzip is a size comparison only, not part of decoding timings. No binary files
are added to the repository.

Raw data: [timings](molecule_storage_results/rdkit_timings.csv) and
[versions, sizes, failures and individual samples](molecule_storage_results/rdkit_metadata.json).
Reproduce with an environment containing RDKit:

```shell
python3 Molecule_Lib/experimental/binary_storage/benchmarks/rdkit_storage_benchmark.py ~/rand100k.smi   --output-dir /tmp/rdkit_storage_results --limit 100000 --repeats 3
```

The original run used `/home/ian/venv_3.15/bin/python`. Python 3.15.0a7 is a
prerelease interpreter; these timings are an estimate for this environment.
The script requires Python 3.8 or later. No LillyMol Python bindings are needed.

For a closer comparison, see [both toolkits in the same Python interpreter](python_storage_comparison.md).
