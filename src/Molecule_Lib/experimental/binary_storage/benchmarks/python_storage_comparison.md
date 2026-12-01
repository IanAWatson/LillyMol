# LillyMol and RDKit storage through the same Python interpreter

On this collection, LillyMol can read SMILES and perceive rings/aromaticity
faster than RDKit restores its native binary representation. This is a more
direct comparison than the earlier C++ versus Python measurements, but does not
make the toolkits' chemical processing identical.

## Conditions

These measurements used the original prototype methods on Molecule. The
archived benchmark uses `lillymol_binary_storage.to_proto(molecule)` and
`lillymol_binary_storage.from_proto(bytes)` instead; the recorded results are
historical, not a rerun of the archival refactor.

- Same process, CPython 3.14.4, RDKit 2026.09.2, and the nanobind LillyMol module.
- Same Intel Core i7-8700K; LillyMol built with `-c opt --config=native`.
- Same input `rand100k.smi`. RDKit rejected `CHEMBL3924478` for a five-valent N;
  all modes use the remaining 99,999 molecules, in the same order.
- Every representation preserves names. RDKit uses native `ToBinary` with
  `MolProps | PrivateProps`, not Python pickle.
- The RDKit binary records, including their length framing, are byte-for-byte
  identical to the earlier name-preserving RDKit run.
- All records are memory resident. Molecules are created, used and destroyed one
  at a time in the same Python loop; byte decoding is included. No I/O, setup,
  serialization or correctness checking is included in the timed loops.
- Three repetitions, reversing case order on alternate repetitions, after an
  untimed warm-up. Aggregate atom-count checksums agree across every case.
- Each toolkit's binary round trips preserve its own canonical isomeric structure
  and names. Atom counts agree across toolkits. RDKit ring counts and ready
  property caches were checked immediately after decoding.

The environment was isolated under `/tmp`, including a temporary staging tree
and a copy of `run_python.sh`. The existing installed LillyMol libraries were
not changed. The earlier standalone RDKit run used Python 3.15.0a7; use the
same-interpreter results here for this comparison.

## Results

Median seconds for 99,999 molecules:

| Toolkit | Input | Work after reconstruction | Seconds |
| --- | --- | --- | ---: |
| lillymol | SMILES | None (lazy state) | 0.611 |
| lillymol | SMILES | Full ring membership | 1.563 |
| lillymol | SMILES | Rings and aromaticity | 1.939 |
| lillymol | Protobuf bytes | None (lazy state) | 1.031 |
| lillymol | Protobuf bytes | Full ring membership | 1.956 |
| lillymol | Protobuf bytes | Rings and aromaticity | 2.404 |
| lillymol | Protobuf bytes with fragment cache | None (lazy state) | 1.051 |
| lillymol | Protobuf bytes with fragment cache | Full ring membership | 1.943 |
| lillymol | Protobuf bytes with fragment cache | Rings and aromaticity | 2.397 |
| rdkit | SMILES | RDKit processed state | 13.549 |
| rdkit | Native binary bytes | RDKit processed state | 5.259 |

The most useful readiness comparison is LillyMol's **aromaticity** rows against
RDKit's **processed** rows. RDKit's default SMILES path includes sanitisation,
valence checks, aromaticity, conjugation, hybridisation and stereochemistry
processing. Its binary restores processed state without repeating sanitisation.
LillyMol's requested aromaticity work forces rings and aromaticity, but is not
an equivalent implementation of every RDKit sanitisation operation. Do not
interpret the ratios as a universal ranking of toolkit speed or correctness.

On this workload:

- RDKit binary decoding is 2.58 times faster than its sanitised SMILES path.
- LillyMol SMILES plus aromaticity is 2.71 times faster than RDKit binary decoding.
- LillyMol protobuf plus aromaticity is 2.19 times faster than RDKit binary decoding.
- Within LillyMol, protobuf plus aromaticity is about 24% slower than SMILES plus
  aromaticity through these scalar Python APIs. Protobuf-only reconstruction is
  1.031 seconds versus 0.611 seconds from SMILES, but neither includes perception.
- Restoring the fragment cache gives no material speed advantage here.

The Python factory creates a fresh protobuf decoder for each call; the C++
benchmark also tested reusing a decoder. Batch APIs or decoder allocation reuse
might reduce overhead, but have not been measured by this script. The LillyMol
C++ work releases the GIL during protobuf reads; this run is single-threaded.

## Size

All payloads include identifiers and omit coordinates. Identical eight-byte
little-endian length framing is used for both binary formats. Sizes therefore
do not include TFDataRecord CRC overhead.

| Representation | Payload bytes | Framed bytes | Framed gzip level 6 bytes |
| --- | ---: | ---: | ---: |
| LillyMol protobuf | 39,709,220 | 40,509,212 | 5,331,315 |
| LillyMol protobuf + fragments | 42,980,200 | 43,780,192 | 5,653,908 |
| RDKit native binary | 45,771,309 | 46,571,301 | 8,140,455 |

Gzip is a size measurement only; decoding timings operate on individual,
uncompressed, in-memory byte strings. The original 100,000 SMILES file occupies
7,449,205 bytes, including the one rejected record. No binary corpus is committed.

## Reproduce

Explicitly build and stage the experimental module as described in
[the package README](../README.md). Use a Python environment that matches the
staged LillyMol ABI and contains RDKit:

```shell
PYTHON=/path/to/matching/python ${LILLYMOL_HOME}/run_python.sh \
  ${LILLYMOL_HOME}/src/Molecule_Lib/experimental/binary_storage/benchmarks/python_storage_comparison.py \
  ~/rand100k.smi --output-dir /tmp/python_storage_comparison \
  --limit 100000 --repeats 3
```

The script requires Python 3.8 or later and no Python protobuf package. A small
`--limit 1000 --repeats 1` smoke run is useful before the full experiment.

Raw results: [CSV](molecule_storage_results/python_comparison_timings.csv) and
[environment, failures, sizes and individual samples](molecule_storage_results/python_comparison_metadata.json).

See also the [C++ baseline and standalone RDKit comparison](molecule_storage_benchmark.md).
