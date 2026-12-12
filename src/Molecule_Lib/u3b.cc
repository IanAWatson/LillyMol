// Native C++ adaptation of the original u3b Fortran/f2c implementation.
// Preserve the analytical eigensystem and operation ordering; no Eigen or
// Fortran runtime is required. The original sources are in Obsolete/u3b.
#include "Molecule_Lib/u3b.h"

#include <algorithm>
#include <cmath>

namespace {
// The cubic eigensolver loses relative precision at a repeated zero root.
// Only used when its second singular value is already very small. Normalize
// before taking minors to avoid scale-dependent overflow/underflow.
bool
NearlyRankOne(const double* covariance) {
  double largest = 0;
  for (int i = 0; i < 9; ++i) {
    largest = std::max(largest, std::abs(covariance[i]));
  }
  if (largest == 0) {
    return true;
  }
  double scaled[9];
  for (int i = 0; i < 9; ++i) {
    scaled[i] = covariance[i] / largest;
  }
  for (int row = 0; row < 2; ++row) {
    for (int other_row = row + 1; other_row < 3; ++other_row) {
      for (int col = 0; col < 2; ++col) {
        for (int other_col = col + 1; other_col < 3; ++other_col) {
          const double minor = scaled[row + 3 * col] * scaled[other_row + 3 * other_col] -
                               scaled[row + 3 * other_col] * scaled[other_row + 3 * col];
          if (std::abs(minor) > 1e-12) {
            return false;
          }
        }
      }
    }
  }
  return true;
}
}  // namespace

/* ccccccccccccccc Calculate sum of (r_d-r_m)^2 cccccccccccccccccccccccccc */
/*  w    - w(m) is weight for atom pair  c m           (given) */
/*  x    - x(i,m) are coordinates of atom c m in set x       (given) */
/*  y    - y(i,m) are coordinates of atom c m in set y       (given) */
/*  n    - n is number of atom pairs                         (given) */
/*  mode  - 0:calculate rms only                             (given) */
/*          1:calculate rms,u,t                              (takes longer) */
/*  rms   - sum of w*(ux+t-y)**2 over all atom pairs         (result) */
/*  u    - u(i,j) is   rotation  matrix for best superposition  (result) */
/*  t    - t(i)   is translation vector for best superposition  (result) */
/*  ier  - 0: a unique optimal superposition has been determined(result) */
/*       -1: superposition is not unique but optimal */
/*       -2: no result obtained because of negative weights w */
/*           or all weights equal to zero. */
/* ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc */
/* Subroutine */ int
u3b_(const double* w, const double* x, const double* y, const long int* n,
     const long int* mode, double* rms, double* u, double* t, long int* ier) {
  if (ier == nullptr) {
    return 0;
  }
  *ier = -2;
  if (w == nullptr || x == nullptr || y == nullptr || n == nullptr || mode == nullptr ||
      rms == nullptr || u == nullptr || t == nullptr) {
    return 0;
  }
  /* Per-call workspace: concurrent alignments must not share mutable state. */

  /* Initialized data */

  static const double sqrt3 = 1.73205080756888;
  static const double tol = .01;
  static const double zero = 0.;
  static const double one = 1.;
  static const double two = 2.;
  static const double three = 3.;
  static const long int ip[9] = {1, 2, 4, 2, 3, 5, 4, 5, 6};
  static const long int ip2312[4] = {2, 3, 1, 2};

  /* System generated locals */
  long int i__1;
  double d__1, d__2;
  double equiv_5[6], equiv_11[6], equiv_14[3];

  /* Local variables */
  double a[9] /* was [3][3] */, b[9] /* was [3][3] */, d__;
#define e (equiv_14)
  double g, h__;
  long int i__, j, k, l, m;
  double p, r__[9] /* was [3][3] */, e0;
#define e1 (equiv_14)
#define e2 (equiv_14 + 1)
#define e3 (equiv_14 + 2)
  long int m1;
  double wc, xc[3], yc[3];
#define rr (equiv_5)
#define ss (equiv_11)
#define rr1 (equiv_5)
#define rr2 (equiv_5 + 1)
#define rr3 (equiv_5 + 2)
#define rr4 (equiv_5 + 3)
#define rr5 (equiv_5 + 4)
#define rr6 (equiv_5 + 5)
#define ss1 (equiv_11)
#define ss2 (equiv_11 + 1)
#define ss3 (equiv_11 + 2)
#define ss4 (equiv_11 + 3)
#define ss5 (equiv_11 + 4)
#define ss6 (equiv_11 + 5)
  double cof, det, cth, sth, spur, sigma, sqrth;

  /* Function Body */
  /* 156 "rms.for" */
  wc = zero;
  *rms = 0.f;
  e0 = zero;
  for (i__ = 1; i__ <= 3; ++i__) {
    xc[i__ - 1] = zero;
    yc[i__ - 1] = zero;
    t[(i__)-1] = 0.f;
    for (j = 1; j <= 3; ++j) {
      d__ = zero;
      if (i__ == j) {
        d__ = one;
      }
      u[(i__ + j * 3) - 4] = d__;
      a[i__ + j * 3 - 4] = d__;
      /* L1: */
      r__[i__ + j * 3 - 4] = zero;
    }
  }
  *ier = -2;
  /* **** DETERMINE CENTROIDS OF BOTH VECTOR SETS X AND Y */
  /* 170 "rms.for" */
  if (*n < 1) {
    return 0;
  }
  /* 172 "rms.for" */
  *ier = -2;
  i__1 = *n;
  for (m = 1; m <= i__1; ++m) {
    if (w[(m)-1] < 0.f) [[unlikely]] {
      return 0;
    }
    wc += w[(m)-1];
    for (i__ = 1; i__ <= 3; ++i__) {
      xc[i__ - 1] += w[(m)-1] * x[(i__ + m * 3) - 4];
      /* L2: */
      yc[i__ - 1] += w[(m)-1] * y[(i__ + m * 3) - 4];
    }
  }
  // Non-finite weights propagate to wc; non-finite coordinates propagate to
  // a centroid even at zero weight. Check these accumulated values instead of
  // adding six finite checks per point in the hot loop.
  if (!std::isfinite(wc) || wc <= zero) [[unlikely]] {
    return 0;
  }
  for (i__ = 1; i__ <= 3; ++i__) {
    xc[i__ - 1] /= wc;
    /* **** DETERMINE CORRELATION MATRIX R BETWEEN VECTOR SETS Y AND X */
    /* 182 "rms.for" */
    /* L3: */
    yc[i__ - 1] /= wc;
    if (!std::isfinite(xc[i__ - 1]) || !std::isfinite(yc[i__ - 1])) [[unlikely]] {
      return 0;
    }
  }
  /* 184 "rms.for" */
  i__1 = *n;
  for (m = 1; m <= i__1; ++m) {
    for (i__ = 1; i__ <= 3; ++i__) {
      /* Computing 2nd power */
      d__1 = x[(i__ + m * 3) - 4] - xc[i__ - 1];
      /* Computing 2nd power */
      d__2 = y[(i__ + m * 3) - 4] - yc[i__ - 1];
      e0 += w[(m)-1] * (d__1 * d__1 + d__2 * d__2);
      /* 187 "rms.for" */
      d__ = w[(m)-1] * (y[(i__ + m * 3) - 4] - yc[i__ - 1]);
      for (j = 1; j <= 3; ++j) {
        /* **** CALCULATE DETERMINANT OF R(I,J) */
        /* 189 "rms.for" */
        /* L4: */
        r__[i__ + j * 3 - 4] += d__ * (x[(j + m * 3) - 4] - xc[j - 1]);
      }
    }
  }
  /* 191 "rms.for" */
  if (!std::isfinite(e0)) [[unlikely]] {
    return 0;
  }
  for (double value : r__) {
    if (!std::isfinite(value)) [[unlikely]] {
      return 0;
    }
  }
  det = r__[0] * (r__[4] * r__[8] - r__[7] * r__[5]) -
        r__[3] * (r__[1] * r__[8] - r__[7] * r__[2]) +
        r__[6] * (r__[1] * r__[5] - r__[4] * r__[2]);
  /* **** FORM UPPER TRIANGLE OF TRANSPOSED(R)*R */
  /* 194 "rms.for" */
  sigma = det;
  /* 196 "rms.for" */
  m = 0;
  for (j = 1; j <= 3; ++j) {
    i__1 = j;
    for (i__ = 1; i__ <= i__1; ++i__) {
      ++m;
      /* ***************** EIGENVALUES ***************************************** */
      /* **** FORM CHARACTERISTIC CUBIC  X**3-3*SPUR*X**2+3*COF*X-DET=0 */
      /* 200 "rms.for" */
      /* L5: */
      rr[m - 1] = r__[i__ * 3 - 3] * r__[j * 3 - 3] + r__[i__ * 3 - 2] * r__[j * 3 - 2] +
                  r__[i__ * 3 - 1] * r__[j * 3 - 1];
    }
  }
  /* 203 "rms.for" */
  spur = (*rr1 + *rr3 + *rr6) / three;
  cof = (*rr3 * *rr6 - *rr5 * *rr5 + *rr1 * *rr6 - *rr4 * *rr4 + *rr1 * *rr3 -
         *rr2 * *rr2) /
        three;
  /* 205 "rms.for" */
  det *= det;
  for (i__ = 1; i__ <= 3; ++i__) {
    /* L6: */
    e[i__ - 1] = spur;
  }
  /* **** REDUCE CUBIC TO STANDARD FORM Y**3-3HY+2G=0 BY PUTTING X=Y+SPUR */
  /* 208 "rms.for" */
  if (spur <= zero) {
    goto L40;
  }
  /* 210 "rms.for" */
  d__ = spur * spur;
  h__ = d__ - cof;
  /* **** SOLVE CUBIC. ROOTS ARE E1,E2,E3 IN DECREASING ORDER */
  /* 212 "rms.for" */
  g = (spur * cof - det) / two - spur * h__;
  /* 214 "rms.for" */
  if (h__ <= zero) {
    goto L8;
  }
  sqrth = std::sqrt(h__);
  d__ = h__ * h__ * h__ - g * g;
  if (d__ < zero) {
    d__ = zero;
  }
  d__ = std::atan2(std::sqrt(d__), -g) / three;
  cth = sqrth * std::cos(d__);
  sth = sqrth * sqrt3 * std::sin(d__);
  *e1 = spur + cth + cth;
  *e2 = spur - cth + sth;
  *e3 = spur - cth - sth;
  /* .....HANDLE SPECIAL CASE OF 3 IDENTICAL ROOTS */
  /* 224 "rms.for" */
  if (*mode != 0) {
    goto L10;
  } else {
    goto L50;
  }
/* **************** EIGENVECTORS ***************************************** */
/* 226 "rms.for" */
L8:
  if (*mode != 0) {
    goto L30;
  } else {
    goto L50;
  }
/* 228 "rms.for" */
L10:
  for (l = 1; l <= 3; l += 2) {
    d__ = e[l - 1];
    *ss1 = (d__ - *rr3) * (d__ - *rr6) - *rr5 * *rr5;
    *ss2 = (d__ - *rr6) * *rr2 + *rr4 * *rr5;
    *ss3 = (d__ - *rr1) * (d__ - *rr6) - *rr4 * *rr4;
    *ss4 = (d__ - *rr3) * *rr4 + *rr2 * *rr5;
    *ss5 = (d__ - *rr1) * *rr5 + *rr2 * *rr4;
    *ss6 = (d__ - *rr1) * (d__ - *rr3) - *rr2 * *rr2;
    j = 1;
    if (std::abs(*ss1) >= std::abs(*ss3)) {
      goto L12;
    }
    j = 2;
    if (std::abs(*ss3) >= std::abs(*ss6)) {
      goto L13;
    }
  L11:
    j = 3;
    goto L13;
  L12:
    if (std::abs(*ss1) < std::abs(*ss6)) {
      goto L11;
    }
  L13:
    d__ = zero;
    j = (j - 1) * 3;
    for (i__ = 1; i__ <= 3; ++i__) {
      k = ip[i__ + j - 1];
      a[i__ + l * 3 - 4] = ss[k - 1];
      /* L14: */
      d__ += ss[k - 1] * ss[k - 1];
    }
    if (d__ > zero) {
      d__ = one / std::sqrt(d__);
    }
    for (i__ = 1; i__ <= 3; ++i__) {
      /* L15: */
      a[i__ + l * 3 - 4] *= d__;
    }
  }
  d__ = a[0] * a[6] + a[1] * a[7] + a[2] * a[8];
  m1 = 3;
  m = 1;
  if (*e1 - *e2 > *e2 - *e3) {
    goto L16;
  }
  m1 = 1;
  m = 3;
L16:
  p = zero;
  for (i__ = 1; i__ <= 3; ++i__) {
    a[i__ + m1 * 3 - 4] -= d__ * a[i__ + m * 3 - 4];
    /* L17: */
    /* Computing 2nd power */
    d__1 = a[i__ + m1 * 3 - 4];
    p += d__1 * d__1;
  }
  if (p <= tol) {
    goto L19;
  }
  p = one / std::sqrt(p);
  for (i__ = 1; i__ <= 3; ++i__) {
    /* L18: */
    a[i__ + m1 * 3 - 4] *= p;
  }
  goto L21;
L19:
  p = one;
  for (i__ = 1; i__ <= 3; ++i__) {
    if (p < (d__1 = a[i__ + m * 3 - 4], std::abs(d__1))) {
      goto L20;
    }
    p = (d__1 = a[i__ + m * 3 - 4], std::abs(d__1));
    j = i__;
  L20:;
  }
  k = ip2312[j - 1];
  l = ip2312[j];
  /* Computing 2nd power */
  d__1 = a[k + m * 3 - 4];
  /* Computing 2nd power */
  d__2 = a[l + m * 3 - 4];
  p = std::sqrt(d__1 * d__1 + d__2 * d__2);
  if (p <= tol) {
    goto L40;
  }
  a[j + m1 * 3 - 4] = zero;
  a[k + m1 * 3 - 4] = -(a[l + m * 3 - 4] / p);
  a[l + m1 * 3 - 4] = a[k + m * 3 - 4] / p;
L21:
  a[3] = a[7] * a[2] - a[1] * a[8];
  a[4] = a[8] * a[0] - a[2] * a[6];
  /* ****************** ROTATION MATRIX ************************************ */
  /* 282 "rms.for" */
  a[5] = a[6] * a[1] - a[0] * a[7];
/* 284 "rms.for" */
L30:
  for (l = 1; l <= 2; ++l) {
    d__ = zero;
    for (i__ = 1; i__ <= 3; ++i__) {
      b[i__ + l * 3 - 4] = r__[i__ - 1] * a[l * 3 - 3] + r__[i__ + 2] * a[l * 3 - 2] +
                           r__[i__ + 5] * a[l * 3 - 1];
      /* 288 "rms.for" */
      /* L31: */
      /* Computing 2nd power */
      d__1 = b[i__ + l * 3 - 4];
      d__ += d__1 * d__1;
    }
    if (d__ > zero) {
      d__ = one / std::sqrt(d__);
    }
    for (i__ = 1; i__ <= 3; ++i__) {
      /* L32: */
      b[i__ + l * 3 - 4] *= d__;
    }
  }
  d__ = b[0] * b[3] + b[1] * b[4] + b[2] * b[5];
  p = zero;
  for (i__ = 1; i__ <= 3; ++i__) {
    b[i__ + 2] -= d__ * b[i__ - 1];
    /* L33: */
    /* Computing 2nd power */
    d__1 = b[i__ + 2];
    p += d__1 * d__1;
  }
  if (p <= tol) {
    goto L35;
  }
  p = one / std::sqrt(p);
  for (i__ = 1; i__ <= 3; ++i__) {
    /* L34: */
    b[i__ + 2] *= p;
  }
  goto L37;
L35:
  p = one;
  for (i__ = 1; i__ <= 3; ++i__) {
    if (p < (d__1 = b[i__ - 1], std::abs(d__1))) {
      goto L36;
    }
    p = (d__1 = b[i__ - 1], std::abs(d__1));
    j = i__;
  L36:;
  }
  k = ip2312[j - 1];
  l = ip2312[j];
  /* Computing 2nd power */
  d__1 = b[k - 1];
  /* Computing 2nd power */
  d__2 = b[l - 1];
  p = std::sqrt(d__1 * d__1 + d__2 * d__2);
  if (p <= tol) {
    goto L40;
  }
  b[j + 2] = zero;
  b[k + 2] = -(b[l - 1] / p);
  b[l + 2] = b[k - 1] / p;
L37:
  b[6] = b[1] * b[5] - b[4] * b[2];
  b[7] = b[2] * b[3] - b[5] * b[0];
  b[8] = b[0] * b[4] - b[3] * b[1];
  for (i__ = 1; i__ <= 3; ++i__) {
    for (j = 1; j <= 3; ++j) {
      /* ****************** TRANSLATION VECTOR ********************************* */
      /* 320 "rms.for" */
      /* L39: */
      u[(i__ + j * 3) - 4] =
          b[i__ - 1] * a[j - 1] + b[i__ + 2] * a[j + 2] + b[i__ + 5] * a[j + 5];
    }
  }
L40:
  for (i__ = 1; i__ <= 3; ++i__) {
    /* ********************** RMS ERROR ************************************** */
    /* 323 "rms.for" */
    /* L41: */
    t[(i__)-1] = yc[i__ - 1] - u[(i__ + 3) - 4] * xc[0] - u[(i__ + 6) - 4] * xc[1] -
                 u[(i__ + 9) - 4] * xc[2];
  }
L50:
  for (i__ = 1; i__ <= 3; ++i__) {
    if (e[i__ - 1] < zero) {
      e[i__ - 1] = zero;
    }
    /* L51: */
    e[i__ - 1] = std::sqrt(e[i__ - 1]);
  }
  *ier = 0;
  if (*e2 <= *e1 * 1e-5 || (*e2 <= *e1 * 1e-3 && NearlyRankOne(r__))) {
    *ier = -1;
  }
  d__ = *e3;
  if (sigma >= 0.f) {
    goto L52;
  }
  d__ = -d__;
  if (*e2 - *e3 <= *e1 * 1e-5) {
    *ier = -1;
  }
L52:
  d__ = d__ + *e2 + *e1;
  *rms = e0 - d__ - d__;
  if (*rms < 0.f) {
    *rms = 0.f;
  }
  if (!std::isfinite(*rms)) [[unlikely]] {
    *ier = -2;
    return 0;
  }
  if (*mode != 0) {
    for (int i = 0; i < 9; ++i) {
      if (!std::isfinite(u[i])) [[unlikely]] {
        *ier = -2;
        return 0;
      }
    }
    for (int i = 0; i < 3; ++i) {
      if (!std::isfinite(t[i])) [[unlikely]] {
        *ier = -2;
        return 0;
      }
    }
  }
  return 0;
} /* u3b_ */

#undef ss6
#undef ss5
#undef ss4
#undef ss3
#undef ss2
#undef ss1
#undef rr6
#undef rr5
#undef rr4
#undef rr3
#undef rr2
#undef rr1
#undef ss
#undef rr
#undef e3
#undef e2
#undef e1
#undef e
