/*
 * multiplication.h -- classical dense matrix product C = A * B.
 *
 * Textbook triple loop (i, j, k), O(m*n*p) operations, i.e. O(n^3) for
 * square matrices: exactly 2*n^3 floating-point operations (n^3 mul + n^3 add).
 * No blocking, no BLAS, no vectorisation intrinsics: the project specification
 * asks for the "implementation classique" so that the measured energy reflects
 * the plain algorithm.
 */
#ifndef GC_MULTIPLICATION_H
#define GC_MULTIPLICATION_H

#include "matrix.h"

/*
 * C (m x p) = A (m x n) * B (n x p).
 * C must be pre-allocated with the right shape and must not alias A or B.
 * Returns GC_OK, GC_ERR_NULL, GC_ERR_DIM or GC_ERR_ALIAS.
 */
int matmul_naive(const matrix_t *A, const matrix_t *B, matrix_t *C);

/* Optimised variants of the same product (same 2*n^3 operations, other
 * memory access order), measured to compare their energy with matmul_naive.
 *   matmul_ikj   : loop order (i, k, j); the inner loop reads B and C by rows
 *                  (unit stride) instead of B by columns (stride n).
 *   matmul_tiled : (i, k, j) on MATMUL_TILE x MATMUL_TILE tiles, so that the
 *                  three tiles in use (3 x 32 KiB) stay in the L2 cache. */
#ifndef MATMUL_TILE
#define MATMUL_TILE 64
#endif
int matmul_ikj(const matrix_t *A, const matrix_t *B, matrix_t *C);
int matmul_tiled(const matrix_t *A, const matrix_t *B, matrix_t *C);

/* Same product, loop order (i, k, j). Used ONLY as an independent reference
 * in the tests (different summation order, same exact result on integer data). */
int matmul_ikj_reference(const matrix_t *A, const matrix_t *B, matrix_t *C);

/* y (m) = A (m x n) * x (n). y must not alias x. Used to build b = A * x. */
int matvec(const matrix_t *A, const double *x, double *y);

/* Number of floating-point operations of an (m x n) * (n x p) product. */
double matmul_flops(size_t m, size_t n, size_t p);

#endif /* GC_MULTIPLICATION_H */
