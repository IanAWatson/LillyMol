# Internal diversity from pairwise distances

`gfp_internal_diversity` estimates the mean fingerprint distance within a
collection, optionally writing its distance distribution. Small collections are
examined exhaustively; larger collections are sampled until an uncertainty bound
meets the requested tolerance, or the comparison budget is exhausted.

```shell
gfp_internal_diversity -h 8 collection.gfp > diversity.csv
```

Larger means indicate greater average separation **for the selected fingerprint
and distance cap**. This measures average pairwise separation; it does not measure
coverage in the way a [spread selection](gfp_spread.md) does. Two very
different collections can have similar mean distances, and very distant pairs
can dominate the mean. Inspect the distribution when this distinction matters.

## Examples

Write just the mean, capping distances at 0.8:

```shell
gfp_internal_diversity -h 8 -T 0.8 -q collection.gfp
```

Estimate the whole cumulative distribution to an absolute probability tolerance
of 0.01, with 95% confidence, and write a histogram:

```shell
gfp_internal_diversity -h 8 -M distribution -a 0.01 -c 0.95 \
  -S distances.csv collection.gfp > summary.csv
```

Force sampling, increasing the comparison budget and specifying a seed:

```shell
gfp_internal_diversity -Y exact=0 -n 10000 -N 5000000 -Y batch=10000 \
  -Y seed=12345 -h 8 collection.gfp
```

Read up to 200,000 fingerprints from multiple files as one collection, or read
up to 100,000 from standard input (both require `-s`):

```shell
gfp_internal_diversity -s 200000 first.gfp second.gfp
cat collection.gfp | gfp_internal_diversity -s 100000 -h 8 -
```

Without `-s`, the tool counts identifier records in a single seekable file before
allocating the fingerprint array. With `-s N`, space for `N` fingerprints is
allocated and reading stops once that many have been read, even if further records
or files remain. If fewer are present, the number actually read is used without a
warning. At least two fingerprints are required. Standard input and multiple input
files require `-s`; use it for compressed or other non-seekable inputs too.
The `-Y tag=...` identifier tag is also used for automatic counting.

All fingerprint objects are held in a contiguous array in memory. Distinct records
with identical fingerprints remain distinct members and contribute zero-distance
pairs. Identifiers need not be unique. A record is never compared with itself.

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `-s count` | Allocate/read at most this many fingerprints; required for stdin or multiple files | count single file |
| `-M mean` | Stop using the mean error bound | selected |
| `-M distribution` | Stop using a uniform cumulative distribution error bound | |
| `-a tolerance` | Absolute error tolerance; distance units for mean, probability units for distribution | 0.001 / 0.01 |
| `-c confidence` | Confidence level strictly between 0 and 1 | 0.95 |
| `-n count` | Minimum sampled comparisons, at least 2 | 10000 |
| `-N count` | Maximum comparisons; must be at least `-n` | 1000000 |
| `-T distance` | Cap distances at this value, greater than 0 and at most 1 | 1 |
| `-h threads` | Requested OpenMP threads | 1 |
| `-S filename` | Write histogram CSV; `-` writes it to stdout and sends the summary to stderr | none |
| `-q` | Write only the estimated mean | off |
| `-v` | Report reading and calculation times, actual thread count and stopping reason | off |

### Miscellaneous settings

Pass each setting as its own `-Y` argument. `-Y help` displays these settings
without requiring input files or other valid options.

| Option | Meaning | Default |
| --- | --- | --- |
| `-Y tag=PCN` | Identifier tag, also used for automatic counting | PCN |
| `-Y seed=N` | Random seed; zero is allowed | 5489 |
| `-Y batch=N` | Total comparisons between checks, across all threads; positive | 10000 |
| `-Y exact=N` | Enumerate exactly if the unordered pair count is at most N and `-N` | 1000000 |
| `-Y exact=0` | Force sampling with replacement | |
| `-Y bins=N` | Positive number of histogram bins; requires `-S` | 1000 |

For example:

```shell
gfp_internal_diversity -Y seed=12345 -Y batch=20000 collection.gfp
```

The usual `-F`, `-P` and `-Q` GFP component, property, weight and metric options
are accepted. Standard, non-standard fixed-width and sparse fingerprints are
supported. Use symmetric similarities bounded by 0 and 1. Non-finite or out-of-range
distances are errors. The first fingerprint must contain a usable component;
subsequent records and files are expected to use the same compatible layout.
Atom-count windows and asymmetric Tversky distances are not supported in this
version: restricting eligible pairs would change the population being estimated.

For `n` fingerprints there are `n(n-1)/2` unordered pairs. With the defaults, up
to 1,414 fingerprints are processed exhaustively. Exact runs do not need the
minimum sampled comparison count, and have zero sampling uncertainty. A sampled
run does not become exhaustive merely because its comparison count exceeds the
number of possible pairs: sampling is with replacement.

## Distance cap

Each calculated distance `d` contributes `min(d,T)`, where `T` is the `-T` value.
Pairs above the cap are retained at the cap; they are not discarded. This limits
the influence of large, potentially uninformative distances. Capped distances
supply both the mean and the histogram. The summary also reports the fraction of
comparisons whose original distance was strictly greater than the cap.

Always use the same fingerprint specifications, weights and cap when comparing
collections. The uncertainty bound concerns sampling error within the given
collection; it says nothing about the biological relevance of the fingerprint
or how representative the collection is.

## Output

The default output is a CSV header and one summary row:

```text
molecules,comparisons,mean,mean_error,cdf_error,capped_fraction,method,stop,threads,seed,cap,tolerance,confidence,checks
```

`mean_error` is the half-width of the mean confidence interval. Intersect
`mean +/- mean_error` with `[0,T]`. `cdf_error` bounds the absolute difference
between the sampled and collection cumulative distributions at every distance.
Both bounds are reported regardless of which one controls stopping.

`stop` distinguishes:

- `exact`: every unordered pair was evaluated once; both error bounds are zero.
- `converged`: the selected error bound reached the requested tolerance.
- `maximum`: the comparison budget was exhausted first. The estimate and its
  bounds are still reported, and the command succeeds; this is **not** a claim
  of convergence. Check this column when using the results automatically.

`-q` omits this diagnostic information. Use the default summary when it is
important to establish that the tolerance was met. Numeric output uses portable
formatting with eight significant digits; all statistical calculations use
`double` precision.

The histogram columns are:

```text
upper_distance,count,fraction,cumulative_fraction
```

The first bin is `[0,T/B]`; subsequent bins are open at the lower end and closed
at the upper end. The last bin includes capped distances. Fractions use the
number of comparisons, not the number of molecules. Cumulative fractions are
CDF estimates at the upper bin edges. `-S` alone does not change the stopping
criterion: use `-M distribution` for distribution-based stopping. Counts are
exact integers; printed fractions are rounded.

## Uncertainty and repeated checks

Sampled comparisons are independent uniform draws of distinct record indices,
with replacement. No table of previously sampled pairs is maintained. Each
thread owns a random generator and private statistics. Duplicate draws are
intentional and do not invalidate the sampling model.

The first check follows `-n` comparisons. Further checks occur after each total
batch of `-Y batch=...` comparisons, with the last batch shortened to respect `-N` exactly.
At check `k`, the failure budget is

```text
alpha_k = (1-confidence) / (k*(k+1))
```

These budgets sum to `1-confidence`. Half of each budget is assigned to the mean
bound and half to the CDF bound. A union bound therefore protects both reported
bounds across every scheduled check, including the check that stops the run.
A fixed-sample confidence interval repeatedly tested without this adjustment
would not provide the same guarantee.

For `m` sampled distances, sample variance `s2`, cap `T`, and
`delta = alpha_k/2`, the mean half-width is

```text
min(T, sqrt(2*s2*log(4/delta)/m) + 7*T*log(4/delta)/(3*(m-1)))
```

This is a two-sided version of the empirical Bernstein bound from
[Maurer and Pontil, Theorem 4](https://www.learningtheory.org/colt2009/papers/012.pdf).
It adapts to the observed variance while retaining a nonzero uncertainty term
when every sampled distance happens to be identical.

The CDF error is

```text
min(1, sqrt(log(2/delta)/(2*m)))
```

using the Dvoretzky–Kiefer–Wolfowitz inequality with the
[Massart constant](https://doi.org/10.1214/aop/1176990746). It controls the entire
CDF, not individual histogram heights or relative errors in sparsely populated
bins. This conservative bound depends on the number of samples, rather than the
observed variability. Very small tolerances can require many comparisons;
`maximum` is a useful, expected outcome when the budget is insufficient.

## Parallelism and reproducibility

Exact calculations partition the upper triangle into contiguous slices with
nearly equal pair counts. Sampled calculations use one persistent OpenMP team,
private random engines, accumulators and optional histograms. Statistics are
merged in worker order at checkpoints; no pair-level locks or atomics are used.

A fixed seed, input order, actual thread count, minimum and batch size reproduce
the sampled comparisons. Changing the thread count changes the random streams;
results should agree within sampling uncertainty, not necessarily bit for bit.
Floating-point summation can also change in the last bits between thread counts.
The actual team size is included in the summary. Exact pair coverage is independent
of thread count.

Local measurements with an optimised native build (median of three runs;
calculation time excludes fingerprint loading):

| Calculation | 1 thread | 8 threads |
| --- | ---: | ---: |
| All 49,995,000 pairs, 10k fingerprints | 3.43 s | 0.586 s |
| 1,000,000 sampled pairs, 100k fingerprints | 0.369 s | 0.084 s |

These measurements use the contiguous fingerprint array and automatic counting.
Loading the 100k collection, including counting, took about 0.18 seconds with warm
filesystem caches. For short sampled calculations, input parsing can dominate
elapsed time. Supplying `-s` avoids the counting pass.

A direct comparison against the earlier vector of individually allocated
fingerprint objects produced identical summary output for fixed seeds and thread
counts. Calculation times were similar: at eight threads, sampling took about
0.084 seconds with either layout; exhaustive calculation took 0.596 seconds with
the pointer layout and 0.586 seconds with the array. This change simplifies
allocation and removes a level of pointer indirection, but these measurements do
not establish a substantial speed improvement.

These timings describe this machine and fingerprint layout, not a guaranteed
speedup on other systems.

Build from `src` with:

```shell
bazel build -c opt //Utilities/GFP_Tools:gfp_internal_diversity
bazel test -c opt //Utilities/GFP_Tools:internal_diversity_test \
  //Utilities/GFP_Tools:gfp_internal_diversity_test
```
