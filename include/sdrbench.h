/*
 * sdrbench.h -- reading square blocks from SDRBench raw files and building
 * the test matrices of the experiments.
 *
 * SDRBench CESM-ATM files: 2D, ny x nx = 1800 x 3600, float32, little endian,
 * C order (nx = fastest dimension). See data/PROVENANCE.md.
 * A block is converted to double precision (exact conversion float -> double).
 */
#ifndef GC_SDRBENCH_H
#define GC_SDRBENCH_H

#include <stddef.h>

#include "matrix.h"

#define SDR_CESM_NY 1800
#define SDR_CESM_NX 3600

/*
 * Reads the n x n block whose top-left corner is (i0, j0) of a ny x nx
 * float32 file into out (n x n, preallocated). Checks the file size and that
 * the block fits. Returns GC_OK, GC_ERR_IO, GC_ERR_DIM or GC_ERR_NULL.
 * Non-finite values or values >= 1e30 (SDRBench fill values) give GC_ERR_IO.
 */
int sdr_read_block(const char *path, size_t ny, size_t nx, size_t i0, size_t j0,
                   matrix_t *out);

/* Top-left corner of the n x n block centred in a ny x nx field. */
void sdr_centre_block(size_t ny, size_t nx, size_t n, size_t *i0, size_t *j0);

/*
 * Gauss test matrix (decision of 2026-12-13, see report sec. 4.2.4):
 *     A = B + diag( sum_j |b_ij| )
 * A may alias B (in-place). O(n^2).
 */
int build_shifted(const matrix_t *B, matrix_t *A);

/*
 * Cholesky test matrix: S = (B + B^T)/2,  A = S + diag( sum_j |s_ij| + delta )
 * with delta = max_ij |s_ij| > 0: symmetric, strictly diagonally dominant with
 * positive diagonal => SPD (Gershgorin). A must not alias B. O(n^2).
 * Returns GC_ERR_NOT_SPD if B is identically zero (delta = 0).
 */
int build_spd(const matrix_t *B, matrix_t *A);

/* min and max of the entries. */
void matrix_range(const matrix_t *M, double *mn, double *mx);

#endif /* GC_SDRBENCH_H */
