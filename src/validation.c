/* validation.c -- error metrics. */
#include "validation.h"

#include <math.h>

error_stats_t compare_arrays(const double *ref, const double *approx, size_t n)
{
    error_stats_t e = {0.0, 0.0, 0.0, 0.0};
    if (!ref || !approx || n == 0)
        return e;

    long double sq_diff = 0.0L, sq_ref = 0.0L;
    double max_abs = 0.0, max_ref = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = ref[i] - approx[i];
        if (isnan(d)) { /* never hide a NaN (fmax would silently drop it) */
            e.max_abs = e.rmse = e.rel_l2 = e.max_rel = NAN;
            return e;
        }
        if (fabs(d) > max_abs)
            max_abs = fabs(d);
        if (fabs(ref[i]) > max_ref)
            max_ref = fabs(ref[i]);
        sq_diff += (long double)d * d;
        sq_ref += (long double)ref[i] * ref[i];
    }
    e.max_abs = max_abs;
    e.rmse = sqrt((double)(sq_diff / (long double)n));
    e.rel_l2 = sq_ref > 0.0L ? sqrt((double)(sq_diff / sq_ref)) : sqrt((double)sq_diff);
    e.max_rel = max_ref > 0.0 ? max_abs / max_ref : max_abs;
    return e;
}

error_stats_t compare_matrices(const matrix_t *ref, const matrix_t *approx)
{
    error_stats_t none = {NAN, NAN, NAN, NAN};
    if (!ref || !approx || ref->rows != approx->rows || ref->cols != approx->cols)
        return none;
    return compare_arrays(ref->data, approx->data, ref->rows * ref->cols);
}

double vec_norm2(const double *x, size_t n)
{
    long double s = 0.0L;
    for (size_t i = 0; i < n; i++)
        s += (long double)x[i] * x[i];
    return sqrt((double)s);
}

double matrix_norm_inf(const matrix_t *A)
{
    double m = 0.0;
    for (size_t i = 0; i < A->rows; i++) {
        double s = 0.0;
        for (size_t j = 0; j < A->cols; j++)
            s += fabs(MAT(A, i, j));
        if (s > m || isnan(s))
            m = s;
    }
    return m;
}

double relative_residual(const matrix_t *A, const double *x, const double *b, double *r_out)
{
    if (!A || !x || !b || A->rows != A->cols)
        return NAN;
    const size_t n = A->rows;
    double rmax = 0.0, xmax = 0.0, bmax = 0.0;
    for (size_t i = 0; i < n; i++) {
        long double r = b[i];
        for (size_t j = 0; j < n; j++)
            r -= (long double)MAT(A, i, j) * x[j];
        double ar = fabs((double)r);
        if (ar > rmax || isnan(ar))
            rmax = ar;
        if (fabs(x[i]) > xmax || isnan(x[i]))
            xmax = fabs(x[i]);
        if (fabs(b[i]) > bmax)
            bmax = fabs(b[i]);
    }
    if (r_out)
        *r_out = rmax;
    double den = matrix_norm_inf(A) * xmax + bmax;
    return den > 0.0 ? rmax / den : rmax;
}
