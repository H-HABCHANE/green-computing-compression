/*
 * validation.h -- numerical error metrics between a reference array x
 * and an approximation y (both of length N).
 *
 *   max_abs   = max_i |x_i - y_i|                       (L-infinity error)
 *   rmse      = sqrt( (1/N) * sum_i (x_i - y_i)^2 )
 *   rel_l2    = ||x - y||_2 / ||x||_2                   (Frobenius for matrices)
 *   max_rel   = max_abs / max_i |x_i|                   (normwise, never / 0)
 *
 * Sums use long double accumulation to limit round-off on large N.
 */
#ifndef GC_VALIDATION_H
#define GC_VALIDATION_H

#include <stddef.h>

#include "matrix.h"

typedef struct {
    double max_abs;
    double rmse;
    double rel_l2;
    double max_rel;
} error_stats_t;

error_stats_t compare_arrays(const double *ref, const double *approx, size_t n);
error_stats_t compare_matrices(const matrix_t *ref, const matrix_t *approx);

/*
 * Normwise relative backward error of an approximate solution x of A x = b
 * (Rigal-Gaches):
 *     eta(x) = ||b - A x||_inf / ( ||A||_inf * ||x||_inf + ||b||_inf )
 * eta ~ eps means x is the exact solution of a nearby system: the solver is
 * backward stable whatever the conditioning. The residual b - A x is
 * accumulated in long double so that its own round-off does not dominate.
 * If r_out != NULL it receives ||b - A x||_inf.
 */
double relative_residual(const matrix_t *A, const double *x, const double *b, double *r_out);

/* Infinity norm of a matrix (max row sum of |a_ij|). */
double matrix_norm_inf(const matrix_t *A);

/* Euclidean norm. */
double vec_norm2(const double *x, size_t n);

#endif /* GC_VALIDATION_H */
