/*
 * cholesky.h -- solution of A x = b for A symmetric positive definite,
 * by the Cholesky factorisation A = L L^T (L lower triangular, l_jj > 0).
 *
 * Algorithm (row-oriented, "Cholesky-Crout", Golub & Van Loan alg. 4.2.1):
 *   for j = 0 .. n-1:
 *     d = a_jj - sum_{k<j} l_jk^2           ; d <= 0 (or NaN) => not SPD
 *     l_jj = sqrt(d)
 *     for i = j+1 .. n-1:
 *       l_ij = (a_ij - sum_{k<j} l_ik l_jk) / l_jj
 *   then L y = b (forward), L^T x = y (backward).
 *
 * ONLY THE LOWER TRIANGLE of A is read. This matters for decompressed
 * matrices: lossy compression breaks exact symmetry, and the result is then
 * the Cholesky factor of the symmetric matrix built from the lower triangle.
 *
 * Cost: n^3/3 + O(n^2) flops (factorisation) + 2n^2 (two triangular solves),
 * half of Gaussian elimination, no pivoting needed (SPD => stable).
 */
#ifndef GC_CHOLESKY_H
#define GC_CHOLESKY_H

#include <stddef.h>

#include "matrix.h"

/* In place: on success the lower triangle of A holds L (upper part untouched).
 * Returns GC_ERR_NOT_SPD (failed_at = column) if a non-positive pivot appears. */
int cholesky_factor(matrix_t *A, size_t *failed_at);

/* Solves L L^T x = b given L in the lower triangle of Lmat. x may alias b. */
int cholesky_substitute(const matrix_t *L, const double *b, double *x);

/* Full solve without modifying A, b; W (n x n) is caller-provided workspace. */
int cholesky_solve_ws(const matrix_t *A, const double *b, double *x, matrix_t *W,
                      size_t *failed_at);
int cholesky_solve(const matrix_t *A, const double *b, double *x, size_t *failed_at);

/* n^3/3 + 2n^2 (leading terms). */
double cholesky_flops(size_t n);

#endif /* GC_CHOLESKY_H */
