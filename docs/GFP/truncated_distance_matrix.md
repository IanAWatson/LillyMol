# Truncated Distance Matrix

`TruncatedDistanceMatrix` is a C++ and Python API for fast lookup of
precomputed pair-wise GFP distances when the full dense distance matrix is too
large to store. It is intended for large collections where only short distances
are useful and all omitted pairs can be treated as a constant large distance.

The object reads TFDataRecord files containing serialized near-neighbour protos,
builds an identifier table, and stores only the distances present in the file.
A query for a stored pair returns that stored distance. A query for an omitted
pair can either return `std::nullopt`/`None`, or return the object's default
distance. The default distance will default to the longest distance encountered
in the input file, but can be set to any larger value.

## Generating Input

Generate fingerprints, then write near-neighbour TFDataRecord output with a
distance threshold. The threshold form is important because it produces a
truncated symmetric distance matrix: all neighbours within the threshold are
written, and all omitted pairs are interpreted as far away.

```shell
gfp_make.sh file.smi > file.gfp
gfp_nearneighbours_single_file_tbb -T 0.4 -h 8 -S file.nn.tfdata file.gfp
```

The file must contain one record for every molecule whose identifier should be
known to the matrix, including molecules with no neighbours. Do not use `-z` for
files that will be loaded as a complete truncated distance matrix, because `-z`
omits no-neighbour records and the loader cannot infer those missing
identifiers.

By default, `-S` output from `gfp_nearneighbours_single_file_tbb` writes
`nnbr::NearNeighbours` records whose neighbours are identified by name. Add the
`indexed` keyword to write `nnbr::NearNeighboursIndices` records instead:

```shell
gfp_nearneighbours_single_file_tbb -T 0.4 -h 8 -S indexed -S file.nn.tfdata file.gfp
```

Indexed records are the preferred form for new truncated distance matrix files.
They are smaller and faster to load because neighbour identifiers are stored as
input row numbers rather than strings. The record `name` field is still written
for every molecule so the matrix can support identifier lookup.

## Distance Semantics

Distances are stored as bytes using

```text
byte = round(clamp(distance, 0.0, 1.0) * 255)
distance = byte / 255.0
```

The matrix is symmetric. Internally, each pair is stored once with canonical
ordering. If both directions are present in the input, duplicate distances must
agree. Duplicate distances that differ by one byte are accepted, counted, and
resolved by storing the smaller byte value. Larger disagreements are rejected as
malformed input.

The default distance is initialized to the largest stored distance observed in
the file. It can be raised by the caller, but cannot be lowered below the largest
stored distance. The diagonal distance is always zero.

## Storage Modes

Two storage modes are available.

`row_sparse` stores row offsets, sorted column indices, and byte distances. It is
the default and usually the best first choice for large data because it has low
and predictable memory overhead. Lookup performs a binary search within one
row.

`row_hash` stores one hash map per row. It uses more memory, but can be faster
for random lookup workloads where memory is available.

The public API is the same for both modes, so callers can switch storage mode
without changing lookup code.

## C++ API

The C++ class is `truncated_distance_matrix::TruncatedDistanceMatrix` in
`Utilities/GFP_Tools/truncated_distance_matrix.h`.

```cpp
#include "Utilities/GFP_Tools/truncated_distance_matrix.h"

using truncated_distance_matrix::ProtoType;
using truncated_distance_matrix::Storage;
using truncated_distance_matrix::TruncatedDistanceMatrix;

TruncatedDistanceMatrix dm;
if (! dm.Build("file.nn.tfdata", Storage::kRowSparse, ProtoType::kNearNeighbours)) {
  // handle malformed or unreadable input
}

std::optional<uint32_t> maybe_index = dm.Index("CHEMBL123");
std::optional<float> maybe_distance = dm.Distance(10, 17);
float distance = dm.DistanceOrDefault(10, 17);

dm.SetDefaultDistance(1.0f);
```

Important methods include:

| Method | Description |
| --- | --- |
| `Build(fname, storage, proto_type)` | Read a TFDataRecord near-neighbour file |
| `size()` | Number of molecule records known to the matrix |
| `number_distances()` | Number of stored pair distances after symmetric duplicate merging |
| `Index(name)` | Return the row index for an identifier, or `std::nullopt` |
| `Name(i)` | Return the identifier for row `i` |
| `Distance(i, j)` | Return a stored distance, zero for diagonal, or `std::nullopt` |
| `DistanceOrDefault(i, j)` | Return a stored distance, zero for diagonal, or the default distance |
| `DistancesOrDefault(i, j)` | Batch lookup for matching vectors of row indices |
| `MaxStoredDistance()` | Largest stored distance after byte discretisation |
| `DefaultDistance()` | Current default distance for omitted pairs |
| `SetDefaultDistance(d)` | Raise or set the default distance; fails if below max stored distance |
| `duplicate_distances_differing_by_one()` | Count of symmetric duplicate pairs resolved by one-byte tolerance |

## Python API

The Python binding is in `lillymol_tools`.

```python
from lillymol_tools import (
    TruncatedDistanceMatrix,
    TruncatedDistanceMatrixStorage,
    TruncatedDistanceMatrixProto,
)

dm = TruncatedDistanceMatrix(
    "file.nn.tfdata",
    storage=TruncatedDistanceMatrixStorage.ROW_SPARSE,
    proto_type=TruncatedDistanceMatrixProto.NEARNEIGHBOURS,
)

indexed_dm = TruncatedDistanceMatrix(
    "file.indexed.nn.tfdata",
    storage=TruncatedDistanceMatrixStorage.ROW_SPARSE,
    proto_type=TruncatedDistanceMatrixProto.NEARNEIGHBOURS_INDICES,
)

idx = dm.index("CHEMBL123")
print(dm.name(17))
print(dm.distance(10, 17))            # float or None
print(dm.distance_or_default(10, 17))
print(dm.distances_or_default([0, 1], [2, 3]))

dm.set_default_distance(1.0)
```

Invalid row indices raise `IndexError`. Unknown names return `None`. Build
failures, including duplicate identifiers or conflicting symmetric distances,
raise `RuntimeError` in Python.

For training loops, prefer `distances_or_default` over calling
`distance_or_default` once per pair from Python. The batch method still returns a
Python list today, but it avoids some per-call overhead and gives a natural place
for future NumPy support.

## GFPList vs TruncatedDistanceMatrix for Python distance(i, j) lookups

Two approaches can answer `distance(i, j)` for a large collection from Python:

* **In-memory fingerprint pool** - load a `.gfp` file into a `GFPList` and
  compute the Tanimoto-based composite distance on demand for every query.
* **Precomputed truncated distance matrix** - load a `.nn.tfdata` file into a
  `TruncatedDistanceMatrix` and look up the answer, falling back to the
  default distance outside the truncation radius.

Recall that truncation is deliberate, not a limitation: distances beyond the
threshold are not chemically meaningful for most use cases, so collapsing them
to one default value is a feature, and `TruncatedDistanceMatrix` is built
around that assumption.

### Benchmark methodology

`src/nanobind/benchmarks/benchmark_distance.py` benchmarks both approaches
against the same collection, using the Python bindings on both sides (this is
a Python-binding-layer benchmark, not a raw C++ comparison). Given a `.gfp`
file and a matching `.nn.tfdata` truncated near-neighbour file for the same
collection, it can generate:

* `--mode random` - uniformly random `(i, j)` pairs. This is the realistic
  case for most applications: two arbitrary molecules from the pool, most of
  which are not similar.
* `--mode neighbours` - pairs sampled directly from the matrix's own stored
  near-neighbours, giving a benchmark restricted to genuine within-radius
  pairs (impractical to obtain via brute-force fingerprint search).

Use `--trials N` to repeat a benchmark `N` times against the same loaded
pool/matrix (no reloading in between) and report the mean/stdev/min/max
spread, rather than a single measurement. Loading a multi-GB `.nn.tfdata`
file takes over a minute, so this is far cheaper than re-invoking the script
per trial.

```shell
python3 benchmark_distance.py \
  --gfp collection.gfp.gz --tdm collection.nn.tfdata \
  --storage sparse --mode random --pairs 20000 --trials 6
```

### Results

Measured against a ChEMBL collection of 2,747,901 molecules with a truncated
matrix built at radius 0.24 (132,269,420 stored distances), 6 trials of
20,000 pairs each, on a typical shared machine with ample free RAM (memory
was never a constraint in these measurements, so RSS figures below are for
context only, not a tuning target):

| | A: fingerprint recompute | B: matrix lookup (single call) | B: matrix lookup (batched) |
| --- | --- | --- | --- |
| Random pairs, `ROW_SPARSE` | 1.06M pairs/s (±4%) | 3.3M pairs/s (±20%) | 9.1M pairs/s (±15%) |
| Random pairs, `ROW_HASH` | ~1.1M pairs/s | 4.1M pairs/s | 16.4M pairs/s |
| True neighbour pairs, `ROW_SPARSE` | 1.5M pairs/s (±19%) | 4.7M pairs/s (±35%) | 8.2M pairs/s (±23%) |

Loading `chembl.gfp.gz` (fingerprints) took ~20s and +1.7 GiB RSS. Loading
`chembl.nn.tfdata` (truncated matrix) took ~110s and +3.8 GiB RSS
(`ROW_SPARSE`) or +5.2 GiB RSS (`ROW_HASH`).

Findings:

1. **The truncated distance matrix wins outright**, even restricted to
   genuine within-radius pairs where the fingerprint pool has no wasted work
   to avoid. Batched lookup is roughly an order of magnitude faster than
   on-demand fingerprint recomputation; even single-call lookup is several
   times faster.
2. **Batch the lookups.** `distances_or_default` on a list of pairs is
   consistently 2-3x faster than the same number of single-call
   `distance_or_default` invocations, because it pays the Python/C++ call
   boundary cost once instead of once per pair.
3. **`ROW_SPARSE` is a reasonable default.** It was not slower than
   `ROW_HASH` for single-call lookups in these measurements despite the
   O(log k) vs O(1) difference, because the number of neighbours stored per
   row is small enough (tens, at this radius) that a binary search stays
   cache-friendly. `ROW_HASH` uses noticeably more memory with no clear
   single-call benefit; prefer it only if profiling on your own data shows an
   actual win.
4. **Throughput is noisier than a single run suggests, and the noise is
   driven by memory/page-cache locality of the access pattern, not by
   fingerprint chemistry.** Uniformly random pairs give the most
   *reproducible* numbers (~±4% for approach A across repeated trials)
   because every query is equally cache-unfriendly. Restricting queries to
   genuine near-neighbour pairs can look faster in a naive benchmark, but
   much of that apparent speedup can come from the *sampling* touching a
   narrow, cache-warm slice of the underlying arrays rather than from
   anything about the pairs being true neighbours - this benchmark's own
   first draft made exactly that mistake (sampling only from the start of
   the file) before being corrected to sample from scattered offsets across
   the file. Treat any single benchmark run, on either approach, as a point
   estimate with a real spread, not an exact number - the `--trials` flag
   exists specifically to see that spread.
5. Approach A and approach B's single-call lookups agree on distance to
   within 1 part in 255 (the matrix's byte-quantized storage, see above);
   larger checksum differences between the two approaches indicate an
   identifier-mapping bug, not quantization.

### Recommendation

For the common case of answering `distance(i, j)` between arbitrary pairs in
a large, static collection: build a `TruncatedDistanceMatrix` once, at a
radius appropriate to the application, and query it with
`distances_or_default` in batches. Fall back to the in-memory fingerprint
pool (`GFPList`) only when the collection changes too often to justify
rebuilding the matrix, or when exact distances beyond the truncation radius
are actually required.
