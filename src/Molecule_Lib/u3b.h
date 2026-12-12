#ifndef MOLECULE_LIB_U3B_H_
#define MOLECULE_LIB_U3B_H_

#ifdef __cplusplus
extern "C" {
#endif

// Weighted least-squares alignment of x onto y. Coordinates and the rotation
// matrix use Fortran column-major order (coordinates: xyz for each atom).
// n, mode, and ier retain long int for compatibility with existing callers.
// mode = 0 computes only the residual; mode = 1 also computes rotation u and
// translation t. rms is the weighted sum of squared distances, not its root.
// ier = 0: unique fit; -1: nonunique fit; -2: invalid input or numerical failure.
// n must be positive; weights must be finite, nonnegative and sum to a positive
// finite value; coordinates must be finite. Outputs are not usable when ier=-2.
// All workspace is local, so independent calls may run concurrently.
int u3b_(const double* w, const double* x, const double* y, const long int* n,
         const long int* mode, double* rms, double* u, double* t, long int* ier);

#ifdef __cplusplus
}
#endif

#endif  // MOLECULE_LIB_U3B_H_
