# Binary Storage

A binary protobuf representation of a LillyMol molecule was implemented and
benchmarked. The motivation was straightforward: RDKit benefits from storing
molecules in its native binary form, so the same approach seemed promising for
LillyMol. The experiments did not support that expectation for LillyMol.

## What the measurements showed

In a single Python 3.14 process, using the same 99,999 molecules and the median
of three runs:

| Toolkit and representation | Work included | Seconds |
| --- | --- | ---: |
| LillyMol SMILES | Reconstruction, rings and aromaticity | 1.94 |
| LillyMol protobuf | Reconstruction, rings and aromaticity | 2.40 |
| RDKit SMILES | Reconstruction and default sanitisation | 13.55 |
| RDKit native binary | Restoration of processed molecular state | 5.26 |

RDKit sanitisation does additional work; these are not identical chemical
processing contracts. Nevertheless, the within-toolkit comparison is clear:
RDKit gained substantially from binary storage, while LillyMol did not.
LillyMol SMILES processing was already fast, even when including ring and
aromaticity perception. Protobuf was slower in this Python comparison.

The earlier C++ storage comparison required 41.31 MB of TFDataRecord-framed
protobuf for a 7.45 MB SMILES file: about **5.5 times larger**. Gzip reduced the
ratio to about 3.2. The same-interpreter comparison used identical eight-byte
framing for both binary formats and also preserved molecule identifiers.
See the reports for payload sizes, framing details, input hashes and timings.

## Why development stopped

The protobuf representation stored connectivity and atom state, with optional
coordinates and fragment membership. It did not store rings or aromaticity.
Ring perception accounted for measurable work, but storing the full ring state
would add complexity and size: LillyMol maintains SSSR and non-SSSR rings,
fused-neighbour relationships and other derived information. Reading those
caches would itself have a cost, and their consistency would need managing.
No ring-cache implementation was attempted.

For the measured workloads, the storage penalty and lack of a read-speed benefit
did not justify adding binary storage to default LillyMol. This is evidence
from a particular collection and machine, not a claim that no specialised
application could benefit. The code is kept so future work can begin with a
working implementation and reproducible measurements.

## Retained experiment

The [experimental package](/src/Molecule_Lib/experimental/binary_storage/README.md)
contains the schema, C++ free-function API, separate optional Python extension,
round-trip tests, benchmark drivers and recorded results. It is excluded from
default builds and installations. There are no ToProto/from_proto methods on
the standard Molecule API.

- [C++ baseline and RDKit storage comparison](/src/Molecule_Lib/experimental/binary_storage/benchmarks/molecule_storage_benchmark.md)
- [Same-interpreter Python comparison](/src/Molecule_Lib/experimental/binary_storage/benchmarks/python_storage_comparison.md)

The useful lesson was to measure the assumed benefit: an optimisation that
helped one toolkit did not necessarily help another.
