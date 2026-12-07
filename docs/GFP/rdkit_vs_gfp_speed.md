# RDKit vs LillyMol GFP: Nearest-Neighbour Speed Comparison

## Overview

This compares two workflows for the same task - given a smiles file, find
each molecule's nearest neighbour by fingerprint similarity - done "the
RDKit way" and "the LillyMol way." Both start from the same smiles file and
are timed stage by stage: reading molecules, generating fingerprints, and
running an exhaustive nearest-neighbour search.

**This is a speed comparison, not an accuracy/chemistry comparison.** Three
LillyMol fingerprint configurations are compared against RDKit baselines:

* **Binary EC, fixed-width (2048 bit).** RDKit: Morgan fingerprint at
  radius 3, folded via `rdFingerprintGenerator.GetMorganGenerator(radius=3,
  fpSize=2048)`. LillyMol: `GFP.ec(radius=3, atom_type="UST:Z",
  fixed_width=2048)` - LillyMol's sparse EC fingerprint folded in-place into
  a 2048-bit vector. (LillyMol's own `-EC<r>`/`-FEC<r>` naming convention
  uses the radius directly, so "ECFP3" here means radius=3; some
  RDKit-community literature uses diameter-based naming and would call this
  same fingerprint "ECFP6.") Both sides generate exactly one circular
  fingerprint per molecule, same radius, same bit width - the closest
  matched-algorithm comparison in this report, though RDKit's Morgan atom
  invariants and LillyMol's `UST:Z` atom typing still differ.
* **LillyMol `standard` bundle vs the same RDKit binary EC baseline.**
  `GFPContext.standard()` = `MPR` (8 molecular properties) + `FPIW` (a
  linear fingerprint) + `FPMK` + `FPMK2` (two maccskeys variants) - four
  fingerprint types combined into one Tanimoto-weighted composite distance.
  This is each toolkit's own normal default, not a matched-algorithm
  microbenchmark.
* **Sparse, counted EC (new in this report).** RDKit:
  `GetMorganGenerator(radius=3).GetSparseCountFingerprint(mol)` - unfolded,
  counted (`UIntSparseIntVect`). LillyMol: `GFP.ec(radius=3,
  atom_type="UST:Z")` with `fixed_width` omitted (defaults to 0), which
  takes the sparse/counted code path instead of folding to a fixed-width
  binary vector. Both compared via bulk Tanimoto
  (`DataStructs.BulkTanimotoSimilarity` / `GFPList.nearest_neighbours`),
  same call shape as the other two rows. This is the slow case both
  toolkits warn about, and it needed a much smaller pool (see Data) to stay
  within a reasonable run time - see Results.

**Build configuration matters enormously and remains the headline finding of
this report** - see "Build configuration" immediately below before reading
any of the numbers.

## Build configuration

LillyMol here was built with:

```shell
bazel build -c opt --config=native --config=py314 //nanobind:lillymol //nanobind:lillymol_soabi
```

`--config=native` is a `.bazelrc` alias (`--copt=-march=native
--cxxopt=-march=native --cxxopt=-mtune=native`); `-c opt` is bazel's real
optimization mode (bazel's *default* `fastbuild` mode is close to
unoptimized). An earlier draft of this comparison used an unoptimized
LillyMol build and concluded RDKit was faster or at parity on every stage;
under `-c opt`, that conclusion reverses. A prior run of this report
established `-c opt` as the dominant lever (~3x on its own) versus
`--config=native` alone (~5%) - see git history of this file if that
investigation is needed again; it is not repeated here.

**This run adds one thing the previous version of this report did not
have**: `FixedBitVector::BitsInCommon` now dispatches to an AVX-512
VPOPCNTDQ popcount kernel at runtime
([`Foundational/iwbits/bits_in_common_avx.cc`](https://github.com/ianawatsom/LillyMol/blob/jul2026/src/Foundational/iwbits/bits_in_common_avx.cc))
when the CPU supports it (`__builtin_cpu_supports`, no special build flags
required), falling back to the portable scalar POPCNT path otherwise. The
binary-EC nn_search throughput below (34.5M comparisons/s) is noticeably
higher than this report's own previous measurement on the same machine
before this kernel existed (21.6M comparisons/s) - see Results.

## Data

`chembl_100k.smi` - the first 100,000 lines (`smiles id` per line) of
`/lrlhps/data/c3tk/prd/collections/chembl/chembl_raw.smi` - and
`chembl_20k.smi`, its first 20,000 lines, both reused unchanged from the
previous version of this report.

For the two fixed-width/binary comparisons, n=20,000 (`chembl_20k.smi`)
keeps total run time in the low tens of seconds. Sparse/counted comparisons
are far more expensive per pair (no popcount trick - hash/list intersection
instead), so that row uses a smaller n=8,000 slice
(`chembl_8k.smi`, first 8,000 lines), sized from a small calibration run so
the slower side (RDKit) finishes in well under 5 minutes. First-N rather
than random is fine for a timing study and keeps every run reproducible.

## Method

All configurations go through the same three timed stages, each timed
separately:

1. **Read molecules into a list.**
   - RDKit: `Chem.MolFromSmiles` per line into a list of `Mol` objects
     (implicit sanitization).
   - LillyMol `standard` bundle: `lillymol.slurp(...)` - one bulk C++ call,
     whole file, no explicit standardisation step.
   - LillyMol EC-only (binary and sparse): `lillymol.MolReaderContext(fname)`
     one molecule at a time (matching RDKit's per-line read), with
     `lillymol.Standardise().process(mol)` run on each molecule as it's read
     - the explicit LillyMol counterpart to RDKit's implicit sanitization.

   **The `standard`-bundle read is not directly comparable to the two
   EC-only reads** - it's a single bulk read with no standardisation, while
   the EC-only reads are per-molecule with explicit standardisation. Each is
   comparable to RDKit's row on its own terms.
2. **Generate fingerprints from the molecule list**, once per configuration
   (RDKit's generator call; `GFPList.standard(...)`; or a single
   `GFP.ec(...)` spec through `GFPContext`/`GFPList`, with or without
   `fixed_width`).
3. **Nearest-neighbour search, one bulk call per query molecule** - an
   exhaustive all-against-all scan, n² comparisons total.
   - RDKit: for each `i`, `DataStructs.BulkTanimotoSimilarity(fps[i], fps)`,
     best match excluding self.
   - LillyMol: for each `i`, `gfp.nearest_neighbours(i, 1)` - a full C++
     bulk scan against the pool per call, self excluded automatically.

Scripts (all in `src/nanobind/benchmarks/`):
`benchmark_rdkit_ecfp.py`, `benchmark_lillymol_standard.py`,
`benchmark_lillymol_ec.py` (binary rows); `benchmark_rdkit_ecfp_sparse.py`,
`benchmark_lillymol_ec_sparse.py` (sparse row, new in this report).

```shell
python3 benchmark_rdkit_ecfp.py        --smi chembl_20k.smi --radius 3 --nbits 2048 --trials 1 --json
python3 benchmark_lillymol_standard.py --smi chembl_20k.smi --trials 1 --json
python3 benchmark_lillymol_ec.py       --smi chembl_20k.smi --radius 3 --nbits 2048 --trials 1 --json

python3 benchmark_rdkit_ecfp_sparse.py    --smi chembl_8k.smi --radius 3 --trials 1 --json
python3 benchmark_lillymol_ec_sparse.py   --smi chembl_8k.smi --radius 3 --trials 1 --json
```

## Results

Measured on one shared machine, single trial, LillyMol built with
`bazel build -c opt --config=native`:

| Config | n | Read | Fp gen | NN search | Comparisons/s | End-to-end | Mean best score |
| --- | --- | --- | --- | --- | --- | --- | --- |
| RDKit ECFP3, 2048 bit | 20,000 | 2.61s | 1.34s | 40.27s | 9.9M/s | 44.22s | similarity 0.6197 |
| LillyMol EC-only, fixed-width 2048 | 20,000 | 1.00s | 1.39s | 11.60s | **34.5M/s** | 13.99s | distance 0.3241 |
| LillyMol `standard` bundle | 20,000 | 0.36s | 6.42s | 28.11s | 14.2M/s | 34.89s | distance 0.1301 |
| RDKit sparse, counted Morgan r=3 | 8,000 | 1.33s | 0.64s | 205.28s | 0.31M/s | 207.25s | similarity 0.6058 |
| LillyMol EC-only, sparse counted | 8,000 | 0.53s | 0.78s | 36.54s | **1.75M/s** | 37.85s | distance 0.3220 |

(The "mean best score" numbers use different atom typing/invariants and
different fingerprint definitions across toolkits, so are not expected to
match - each being in a plausible, non-degenerate range is the relevant
sanity check, not agreement across rows.)

### Binary EC (fixed-width) and the `standard` bundle

Both LillyMol configs beat RDKit's throughput at n=20,000: **3.5x faster**
for the matched-algorithm EC-only comparison (34.5M vs 9.9M comparisons/s),
**1.4x faster** for the `standard` bundle (14.2M vs 9.9M comparisons/s, while
also computing four fingerprint types per molecule instead of RDKit's one).
The EC-only number is up from this report's previous measurement on the same
machine (21.6M/s, a 1.6x further gain) - consistent with the newly-adopted
AVX-512 popcount kernel (see Build configuration), though this run did not
isolate AVX-512's contribution from ordinary run-to-run noise on a
single-trial measurement (see Caveats).

Fingerprint generation is the one stage where RDKit remains faster in
absolute terms per molecule - 1.34s vs LillyMol's 1.39s (EC-only, within
noise) and 6.42s (`standard` bundle, four fingerprint types vs RDKit's one).

### Sparse, counted EC

This is the slow case, and it lives up to its reputation: nn_search
throughput drops by roughly **20x for LillyMol** (34.5M/s binary ->
1.75M/s sparse) and roughly **32x for RDKit** (9.9M/s binary -> 0.31M/s
sparse) versus each toolkit's own binary-EC row above. Comparing the two
sparse implementations directly, LillyMol's sparse/counted Tanimoto search
is **5.6x faster than RDKit's** (1.75M vs 0.31M comparisons/s) - a bigger
relative LillyMol advantage than the binary comparison (3.5x), because
RDKit's counted-sparse path degrades further than LillyMol's does. Whether
RDKit's sparse-fingerprint performance has improved since older informal
comparisons is not something this report can answer on its own (no baseline
from "several years ago" to compare against) - only that, on current RDKit
and current LillyMol, sparse/counted remains dramatically slower than binary
fixed-width on both sides, and LillyMol's implementation currently has the
larger relative edge in this mode.

n=8,000 here (vs 20,000 for the binary rows) exists purely to keep the
slower side (RDKit) under 5 minutes - see Data. Both sides' `mean best
score` still land in a plausible, non-degenerate range at this smaller n,
so it's not expected to distort the qualitative binary-vs-sparse or
LillyMol-vs-RDKit conclusions, only the absolute times.

## Caveats

* **Different fingerprints, on purpose (`standard`-bundle row).** The
  `standard` bundle compares each toolkit's normal default fingerprint
  choice, not a matched-algorithm benchmark. The EC-only rows are the
  closer, matched-algorithm comparisons (same radius, same atom count basis,
  still different atom typing).
* **Single trial, and two different pool sizes.** Every number above is a
  single point estimate (`--trials 1`), not a stable mean - there is no
  stdev/min/max to show run-to-run spread. The sparse row uses n=8,000
  rather than n=20,000 specifically to stay under a 5-minute run-time
  budget (RDKit's sparse nn_search alone took 3m28s at n=8,000); don't
  compare absolute times across rows with different n, only the
  comparisons/s rate and the relative RDKit-vs-LillyMol ratios within a row.
* **Bug found and fixed in the middle of this report's own data collection:**
  `MolecularProperties::BuildFromArray`
  ([`Utilities/GFP_Tools/gfp_context.cc`](https://github.com/ianawatson/LillyMol/blob/jul2026/src/Utilities/GFP_Tools/gfp_context.cc))
  was hard-rejecting (aborting the entire `add_molecules` batch) whenever any
  of the 8 molecular properties exceeded 255 - e.g. any molecule with more
  than 255 atoms. This is part of independently-in-progress, uncommitted
  work on the molecular-properties path, not something introduced by this
  report. It was hit immediately when running the `standard`-bundle
  benchmark against `chembl_20k.smi` (a 325-atom molecule triggered it) and
  changed here to saturate/clamp to `[0, 255]` instead of rejecting, so a
  handful of outsized molecules no longer aborts fingerprint generation for
  the whole pool. Flagged for separate review since it touches code this
  report didn't otherwise need to change.
* **New feature, but not a new distance code path (binary EC-only row).**
  LillyMol's fixed-width binary EC fingerprint (`GFP.ec(...,
  fixed_width=N)`) folds through `Sparse_Fingerprint_Creator::ToFixedBinary`
  and the same dense `kFixedBinary` array / `IWDYFP::tanimoto()` call used by
  `FPIW`/`FPMK`/`FPMK2`. Any residual risk from this being a newer code path
  is in fingerprint *generation*, not in how it's compared.
* **New feature (sparse EC row).** `GFP.ec(...)` with `fixed_width=0`
  (the default) and `GFP.atom_pair(...)` similarly are recent additions to
  `gfp_context.cc` - this report is among their first exercise at any scale.
  The underlying sparse-Tanimoto distance calculation itself is not new
  (shared with `AtomPair`'s long-standing sparse path).
* **Build flags dominate this entire report; check yours before trusting any
  RDKit-vs-LillyMol delta.** `-c opt` is a ~3x nn_search effect on its own,
  confirmed in earlier work on this report (see prior git history of this
  file for the fastbuild-vs-opt breakdown, not repeated here). A LillyMol
  `.so` built with plain `bazel build` (bazel's default `fastbuild` mode) is
  not a fair comparison point against an optimized RDKit wheel.
* **One shared machine.** Absolute times will vary by hardware; the relative
  comparisons (RDKit vs LillyMol per stage, binary vs sparse, build-flag
  deltas) are the more portable takeaway. This machine's CPU supports
  AVX-512 VPOPCNTDQ, which the binary-EC/`standard`-bundle rows now benefit
  from automatically; older hardware without it falls back to the portable
  scalar POPCNT path with no separate build required.
