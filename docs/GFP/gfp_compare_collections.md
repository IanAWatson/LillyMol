# Compare collections by fingerprint distances

`gfp_compare_collections` estimates distances between a streamed query collection
and a reference collection held in memory. It samples a fresh set of reference
fingerprints for every query and can stop when an uncertainty bound reaches the
requested tolerance.

```shell
gfp_compare_collections -p chembl.gfp -h 8 -S profile queries.gfp > summary.csv
```

The default compares each query against 256 uniformly sampled references and
checks the cumulative distribution against an absolute probability tolerance of
0.01 at 95% confidence. Small reference collections use all their members.
Snapshots are written as `profile0.csv`, `profile1.csv`, and so on. The final
summary goes to stdout.

For distances *within* one collection, see
[gfp_internal_diversity](gfp_internal_diversity.md). These tools measure average
pairwise separation; they do not measure coverage in the same way as a
[spread selection](gfp_spread.md).

## Prepare the inputs

Both inputs must contain standard GFP components: eight `MPR` molecular
properties, a 2048-bit `FPIW` fingerprint, and equal-sized `FPMK` and `FPMK2`
fingerprints. MACCS sizes must be positive multiples of 32 bits, no larger than
256 bits. The complete layout is checked once on the first reference fingerprint;
later reference and query records are assumed compatible. Component tag order
can differ.

```shell
gfp_make.sh chembl.smi > chembl.gfp
shuf virtual.smi | gfp_make.sh - | \
  gfp_compare_collections -p chembl.gfp -h 8 -S virtual_vs_chembl - > summary.csv
```

**Randomise the query order before using early stopping.** A synthetic library
ordered by scaffold, reagent or enumeration step can have a stable but
unrepresentative prefix. Sampling references does not solve this problem.
The inference assumes independent representative query draws, or a uniformly
random permutation of a fixed query collection. Arbitrarily ordered or correlated
query streams do not receive that guarantee.

The reference collection is fixed for the analysis. With `-s N`, only its first
`N` records are loaded. Randomise that file or deliberately choose a representative
prefix. The uncertainty bounds do not account for whether this prefix represents
a larger reference collection.

Distinct records remain distinct members, even if their identifiers or
fingerprints are identical. Cross-collection identity matches contribute their
zero distances; there is no self-neighbour exclusion.

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-p file` | Reference fingerprints, loaded into a contiguous array | required |
| `-s N` | Allocate/read at most N references; a larger allocation than the file is harmless | count file |
| `-k N` | Reference comparisons per query, sampled uniformly with replacement | 256 |
| `-k all` | Compare each query with every loaded reference exactly once | |
| `-M mean` | Stop on the mean-distance uncertainty bound | |
| `-M distribution` | Stop on simultaneous uncertainty at all CDF bin edges | selected |
| `-a tolerance` | Absolute distance error for mean, or absolute probability error for distribution | .001 / .01 |
| `-c confidence` | Confidence level strictly between 0 and 1 | .95 |
| `-f N` | Minimum queries/first scheduled check, at least 10 | 1000 |
| `-n N` | Queries between subsequent scheduled checks; positive | 1000 |
| `-N N` | Maximum queries to process, at least `-f` | unlimited |
| `-T distance` | Cap distances at this value, greater than 0 and at most 1 | 1 |
| `-S stem` | Histogram snapshots named `stem0.csv`, `stem1.csv`, ... | required |
| `-h threads` | OpenMP threads; positive | 1 |
| `-Y seed=N` | Random seed; zero is allowed | 5489 |
| `-Y batch=N` | Number of query fingerprints held/processed per batch; positive | 256 |
| `-Y bins=N` | Number of positive-distance histogram intervals, plus a zero-distance bin | 1000 |
| `-Y help` | Display miscellaneous settings, without requiring input files | |
| `-v` | Report checkpoints, mean distance, stopping reason and timings | off |

Only one query input is accepted; use `-` for stdin. A reference input of `-`
requires `-s`. Do not use stdin for both inputs. Empty inputs, malformed records,
invalid options and output failures return nonzero status.

`-k N` uses all references without sampling if the loaded collection has at most
N members. Otherwise draws are with replacement; occasional repeated references
are intentional. Each query makes the same number of comparisons, so queries
receive equal weight. Increasing `-k` reduces reference-sampling noise, but costs
more calculations per streamed query. The uncertainty bounds remain based on
query count, rather than treating all these distances as independent evidence.

## Examples

Use a capped mean as the stopping criterion:

```shell
gfp_compare_collections -p chembl.gfp -M mean -a .005 -T .8 \
  -h 8 -S mean_profile queries.gfp > summary.csv
```

Examine at most 50,000 queries and use 64 reference comparisons per query:

```shell
gfp_compare_collections -p chembl.gfp -k 64 -f 2000 -n 1000 -N 50000 \
  -Y seed=123 -h 8 -S sampled queries.gfp > summary.csv
```

Compare every query with every reference, without early stopping on a small
input (the first scheduled check is beyond the file length):

```shell
gfp_compare_collections -p small_reference.gfp -k all -f 1000000 \
  -S exact small_queries.gfp > summary.csv
```

## Distance capping

Every distance contributes `min(distance,T)`. Pairs beyond `-T` are **retained at
the cap**, rather than discarded. Both the mean and the histogram describe these
capped values. `capped_fraction` reports the proportion whose original distance
was strictly greater than the cap. Use identical caps and fingerprints when
comparing different collection profiles.

## Output and stopping reasons

The summary CSV contains:

```text
queries,comparisons,references,references_per_query,reference_method,mean,mean_error,cdf_error,capped_fraction,stop,threads,seed,cap,tolerance,confidence,checks
```

`reference_method` is `all` or `sampled`. `mean` uses the actual capped distances,
not histogram representatives. Its confidence interval is `mean +/- mean_error`,
intersected with `[0,T]`. `cdf_error` is a simultaneous absolute probability
bound at all reported CDF edges. Numeric output uses portable formatting with
eight significant digits; calculations use double precision.

`stop` distinguishes:

- `converged`: the selected bound reached tolerance at a scheduled check after
  the minimum query count.
- `maximum`: `-N` was reached before convergence; later input is not read.
- `eof`: the query input ended before convergence, with reference sampling active.
- `exact`: the query input was read through EOF and every query was compared
  with every loaded reference. Both sampling errors are zero for these supplied
  collections, regardless of their order. This is not a claim about a larger
  population from which the inputs might have been selected.

All four are successful calculations. **Success does not imply convergence.**
Check `stop` and the error columns in automated workflows. Reaching `-N` does
not prove that EOF was reached, even if the limit happens to equal the file size.

Each scheduled check writes a cumulative histogram snapshot. A final partial
batch is included at EOF or the limit; a final snapshot is written if that set of
queries was not already written. Histogram columns are:

```text
Dist,Count,Fraction,CumulativeFraction
```

`Dist` is the upper bin edge. The zero bin contains exact zero distances;
positive bins cover `(0,T/B]`, `(T/B,2T/B]`, ..., `(T-T/B,T]`. The last bin includes
capped distances. `Count` is the integer comparison count. Fractions divide by
the total comparison count, and the final cumulative fraction is one. The CDF
bounds concern bin edges, **not histogram heights or the unresolved shape inside
each bin**. Changing the bin count changes both display resolution and the
simultaneous confidence bound slightly.

## Query-level uncertainty

Distances sharing a query molecule are related. A query contributes one bounded
mean in `[0,T]`, and a normalised cumulative fraction in `[0,1]` at each bin edge.
Confidence calculations use the number of queries `q`, not `q * references_per_query`.
Reference-sampling noise and variation between queries both enter these bounded
query-level observations. Since the comparison count per query is fixed,
aggregating integer histogram counts is equivalent to averaging per-query CDFs;
there is no need to construct an individual CDF for every query.

`mean_error` describes uncertainty in the estimated mean distance. `cdf_error`
protects all reported CDF edges simultaneously. The selected bound must reach
`-a` before the tool reports convergence, after the minimum number of queries.
The calculation accounts for repeated checks and assumes representative,
randomised queries.

These bounds are conservative and depend on query count, rather than observed
variance or the number of references sampled per query. This estimates precision;
it is not a hypothesis test of whether the collections differ. See
[Appendix: interpreting the confidence bounds](#appendix-interpreting-the-confidence-bounds)
for the reasoning, formulas, and a worked example.

## Parallelism and reproducibility

Fingerprints are read serially into a query batch; OpenMP processes its queries
in parallel. Each query's random generator is seeded by the master seed and its
zero-based stream position. Thread scheduling and batch size therefore do not
change the selected reference indices. Private integer histograms are merged
after the distance loops, and query means are accumulated in input order.
Fixed input order, sampling settings and seed give identical results across
thread counts and batch sizes. Changing query order or the seed changes sampling.
Batches are split at checkpoints and the query limit so their sizes do not alter
which queries are processed.

The random sampling utilities and repeated-check budget are shared with
`gfp_internal_diversity`; that tool's independent-pair distribution bound is not
used for this clustered streaming calculation.

## Local measurements

With 5,000 queries and 10,000 stored references, eight threads, an optimised native
build, and three seeds/runs per setting:

| References per query | Comparisons | Query processing (median) | Largest observed mean error | Largest observed CDF-edge error |
| --- | ---: | ---: | ---: | ---: |
| All 10,000 | 50,000,000 | .445 s | 0 | 0 |
| 64 | 320,000 | .049 s | .000289 | .00227 |
| 256 | 1,280,000 | .062 s | .000121 | .00100 |
| 1024 | 5,120,000 | .105 s | .0000746 | .000543 |

Observed errors are measured against the complete cross-collection calculation
for these inputs. Processing times include query reading and histogram snapshots,
but exclude reference loading. The sampled runs ended at EOF: their conservative
reported mean/CDF bounds were approximately .0279/.0383, substantially larger than
these particular observed errors. This supports 256 as a useful initial speed/
precision compromise, not a universally optimal setting. Machine, data and query
population will affect the result.

## Changes from the earlier interface

The successive-histogram absolute/relative change tests have been replaced with
uncertainty-based stopping; `-r` relative tolerance has been removed. `-a` now
specifies uncertainty tolerance. `-T` now caps distances instead of rejecting them.
The previous `-b` batch option is now `-Y batch=N`. Histograms include counts and
cumulative fractions, and stdout now supplies a regular summary CSV.

Build and test from `src`:

```shell
bazel build -c opt //Utilities/GFP_Tools:gfp_compare_collections
bazel test -c opt //Utilities/GFP_Tools:gfp_compare_collections_test \
  //Utilities/GFP_Tools:internal_diversity_test \
  //Utilities/GFP_Tools:gfp_internal_diversity_test
```

## Appendix: interpreting the confidence bounds

### Uncertainty estimation, rather than a significance test

The tool does not calculate a p-value or test whether the collections are
statistically different. It asks: "How accurately have we estimated their
cross-collection distances?" A precisely estimated mean is not necessarily a
biologically useful similarity measure, nor evidence that two collections are
meaningfully different.

Each query supplies one observation. If it is compared with 256 references, its
contributions are its mean capped distance and, at each histogram edge, the
fraction of those comparisons at or below that distance. These contributions
are averaged across queries. The 256 distances are not counted as 256 independent
observations, because they share a query molecule. Variation between queries and
reference-sampling noise both enter the query-level contributions.

### What the bounds protect

The confidence bounds use [Hoeffding's inequality](https://doi.org/10.1080/01621459.1963.10500830).
This requires bounded observations, rather than a normal distribution: query
means lie in `[0,T]`, where `T` is the distance cap, and cumulative fractions lie
in `[0,1]`.

- `mean_error` gives an interval of `mean +/- mean_error`, intersected with
  `[0,T]`.
- `cdf_error` gives an error band around the estimated cumulative probabilities,
  simultaneously covering all reported histogram edges. It does not bound
  individual histogram heights or the unresolved distribution inside a bin.

For example, `cdf_error=0.02` means an absolute probability error of two
percentage points at the reported edges; it is not a two-percent relative error.
A 95% confidence statement describes the coverage of this sampling procedure
across repeated random samples. It is not a posterior probability assigned to
the particular interval printed in one run.

### Why repeated checking needs an adjustment

Repeatedly checking an ordinary fixed-sample 95% interval and stopping when it
looks sufficiently narrow would not preserve its intended coverage. At check
number `j`, the tool instead allocates a failure probability of

```text
alpha_j = (1-confidence) / (j*(j+1))
```

These allocations sum to the total allowed failure probability: 0.05 at 95%
confidence. Half each allocation protects the mean; the other half is split
across the `J=B+1` CDF edges. A union bound protects both reported quantities
across all scheduled checks, including the check that stops the calculation.
Final uncertainty is also assessed when EOF or a query limit falls between
scheduled checks.

With `q` queries, cap `T`, and `J` reported edges, the errors are

```text
mean_error = T * min(1, sqrt(log(4/alpha_j)/(2*q)))
cdf_error  =     min(1, sqrt(log(4*J/alpha_j)/(2*q)))
```

The clipping restricts each error to its maximum possible range. Once the
selected bound falls below `-a`, after the minimum query count, the calculation
stops. Notice that the sample size in these formulas is `q`, not the total
number of pairwise comparisons.

The query-level interpretation also applies to a uniform random permutation of
a fixed query collection: reference draws for each query are independent, and
sampling query records without replacement gives the corresponding bounded-sum
concentration. For a fully consumed query file with sampled references, the
bounds also remain conservative about reference-sampling error.

### A numerical example and the cost of conservatism

After 5,000 queries and five checks, with 95% confidence, cap 1, and 1,001
reported edges, the mean and CDF errors are approximately **0.0279 and 0.0383**.
Thus a mean estimate of 0.62 has an interval approximately `[0.5921,0.6479]`,
and each reported CDF value has an error band of approximately 3.83 percentage
points, clipped to `[0,1]`.

In the local benchmark, the observed differences from an exhaustive calculation
were much smaller. With 256 reference comparisons per query, the largest mean
and CDF-edge differences across three seeds were about 0.000121 and 0.00100.
Those observed errors do not replace the confidence bounds or establish that
similarly small errors will occur for other collections.

The bounds deliberately do not exploit low observed variance. Increasing the
reference sample can improve the actual estimate without narrowing these
particular bounds. Consequently sample sizes 64, 256, and 1024 reach the same
scheduled stopping count when all other settings are identical. Variance-sensitive
bounds could be a future improvement; small datasets or tight tolerances may
currently end without convergence.

### Assumptions and exact calculations

Early stopping assumes representative random queries. No confidence calculation
can make an ordered scaffold-specific prefix representative of the whole
library. Randomise the stream before applying early stopping. The bounds also
concern the loaded reference collection; they do not account for how well a
prefix selected by `-s` represents a larger reference file.

If both supplied collections are examined exhaustively through EOF, their
cross-collection distances are known without sampling uncertainty. Both errors
then become zero and `stop=exact`, even if the minimum query count was not reached.
This describes the supplied collections, not uncertainty about a larger molecular
population. With sampled references, EOF alone does not remove the remaining
reference-sampling uncertainty.
