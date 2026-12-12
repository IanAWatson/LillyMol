# Weighted rigid alignment with u3b

`Molecule_Lib/u3b.h` provides weighted least-squares rigid alignment without
Eigen, a Fortran compiler or the f2c header/runtime. The native C++ implementation
retains the analytical eigensystem calculation and the existing C-callable
`u3b_` interface. All mutable workspace is local to each call; independent fits
can run concurrently without locking or heap allocation.

## Calling convention

Coordinates are contiguous `xyz` triples for each point. The returned rotation
is a column-major 3 by 3 matrix. For each source point, the transformed coordinate
is `t[j] + sum(u[j + 3*k] * x[k], k=0..2)`.

Pass `long int` values for the point count, mode and status, as before:

```cpp
const long int n = weights.size();
const long int mode = 1;
long int status;
double residual, rotation[9], translation[3];
u3b_(weights.data(), source.data(), target.data(), &n, &mode,
     &residual, rotation, translation, &status);
```

Mode 0 computes only the residual; mode 1 also computes rotation and translation.
For compatibility, any nonzero mode requests the transform. Supply all output
buffers in either mode. The function's integer return value remains zero;
**check `status`**, not that return value:

- `0`: unique optimal fit, within the algorithm's numerical tolerances.
- `-1`: a nonunique optimal fit. This is a usable result, including one-point
  and collinear fits; multiple rotations may be equally good.
- `-2`: invalid input or numerical failure. Do not use the result.

The value named `rms` in the interface is the weighted **sum of squared
residuals**, not RMSD. Weighted RMSD is `sqrt(residual / sum(weights))`.
There is no scale fitting and reflections are excluded (rotation determinant +1).
Weights must be finite and nonnegative, with a positive finite sum. Coordinates
must be finite. Empty input is now rejected with status -2; previously it
returned -1 despite having no fit. Non-finite arithmetic is reported as failure.
Non-finite inputs are detected through the centroid/weight accumulations to
avoid adding coordinate checks inside the per-point loop. Builds using
`-ffast-math` are not supported by these checks.

## Conversion and numerical validation

The original sources are retained without build targets in
`src/Obsolete/u3b`. The conversion replaces f2c types/macros and removes the
pointer-before-array adjustments used to emulate Fortran indexing. The old
implementation already needed only standard maths at link time; the conversion
removes its remaining f2c header dependency.

A collinear-fit status depended on FMA/native compilation in the original:
roundoff in the cubic eigenvalue calculation could turn a repeated zero root
into an apparent second nonzero singular value. A covariance-minor check,
normalized to avoid scale overflow, now resolves this case. It runs only when
the estimated second singular value is already very small. Other geometric
thresholds and the analytical algorithm are retained.

Tests cover weighted rotation/translation, residual-only mode, proper rotations
on reflected data, planar/collinear/coincident/single-point fits, zero weights,
invalid and overflowing input, and concurrent calls. Randomized original/native
comparisons found identical residuals, rotation matrices and translations across
768 fits. GCC and Clang were checked; 14,000 randomized fits were also exercised
under AddressSanitizer and UBSan. The Python binding tests and all 106 `trxn`
executable regressions passed.

In a local pinned-core benchmark, four-point native fits were about 4–5% slower,
and 30–70-point fits about 2–5% faster than the original C translation. Treat
these small differences as workload/machine dependent, not a general speedup.
The benchmark excludes input preparation from timing and uses the best of five
runs of 500,000 fits per point-count/mode combination.

## Reproduce the comparison

From the repository root, using GCC:

```shell
gcc -O3 -Du3b_=u3b_original -I src/Molecule_Lib -c \
  src/Obsolete/u3b/u3b.c -o /tmp/u3b_original.o
g++ -std=c++20 -O3 -I src -c src/Molecule_Lib/u3b.cc -o /tmp/u3b_cpp.o
g++ -std=c++20 -O3 -I src \
  src/Molecule_Lib/benchmarks/u3b_comparison.cc \
  /tmp/u3b_original.o /tmp/u3b_cpp.o -o /tmp/u3b_comparison
/tmp/u3b_comparison
```

The executable reports numerical disagreements and timings, and returns nonzero
if any compared values differ. An optional positional argument changes the
number of fits per timing trial. Use the same optimization/architecture flags
for both implementations. Degenerate-fit status changes described above are
covered separately by regression tests.

The separate Eigen-based `kabsch` implementation estimates scale and selectively
normalizes input vectors; it is not a drop-in replacement for this weighted
rigid-alignment contract.
