/*
 * gauss.h -- solution of A x = b by Gaussian elimination with partial pivoting.
 *
 * Algorithm (Golub & Van Loan, alg. 3.4.1; Higham ch. 9):
 *   for k = 0 .. n-2:
 *     p = argmax_{i >= k} |a_ik|            (partial pivoting: largest |entry|
 *     swap rows k and p of A and of b         of column k on or below the diagonal)
 *     for i = k+1 .. n-1:
 *       l = a_ik / a_kk                    (multiplier, |l| <= 1 thanks to pivoting)
 *       a_ij -= l * a_kj   (j = k+1..n-1)
 *       b_i  -= l * b_k
 *   then back substitution on the upper-triangular system U x = c.
 *
 * Cost: 2n^3/3 + O(n^2) flops (elimination) + n^2 flops (back substitution).
 *
 * Singularity test: a pivot is declared negligible when
 *     |a_kk| <= n * eps * max_ij |a_ij|          (eps = DBL_EPSILON)
 * i.e. when it is at the level of the round-off committed on the matrix
 * itself. The solver then stops with GC_ERR_SINGULAR instead of dividing by a
 * meaningless value. This is a relative (scale-invariant) threshold.
 */
#ifndef GC_GAUSS_H
#define GC_GAUSS_H

#include <stddef.h>

#include "matrix.h"

typedef struct {
    size_t swaps;          /* number of row interchanges performed */
    double min_pivot;      /* min_k |u_kk| (after pivoting) */
    double max_pivot;      /* max_k |u_kk| */
    double growth;         /* max|U| / max|A| on the final U (stability indicator) */
    double pivot_tol;      /* singularity threshold actually used */
    size_t failed_at;      /* step k at which a negligible pivot was met (if any) */
} gauss_info_t;

/*
 * In-place elimination: on return A holds U in its upper triangle (the strict
 * lower triangle is left with garbage multipliers, not used) and b holds the
 * transformed right-hand side c. info may be NULL.
 */
int gauss_eliminate(matrix_t *A, double *b, gauss_info_t *info);

/* Back substitution U x = c (U upper triangular, nonzero diagonal). */
int gauss_back_substitute(const matrix_t *U, const double *c, double *x);

/*
 * Convenience driver: solves A x = b without modifying A or b
 * (works on internal copies; the copies are part of the measured cost).
 */
int gauss_solve(const matrix_t *A, const double *b, double *x, gauss_info_t *info);

/* Same, but uses caller-provided workspace (no allocation in the timed loop):
 * W must be n x n, w must hold n doubles. */
int gauss_solve_ws(const matrix_t *A, const double *b, double *x, matrix_t *W, double *w,
                   gauss_info_t *info);

/* Flop count of the elimination + back substitution, 2n^3/3 + 3n^2/2 (leading terms). */
double gauss_flops(size_t n);

#endif /* GC_GAUSS_H */
