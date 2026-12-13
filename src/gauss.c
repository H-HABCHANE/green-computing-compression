/* gauss.c -- Gaussian elimination with partial pivoting. */
#include "gauss.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double max_abs_entry(const matrix_t *A)
{
    double m = 0.0;
    size_t N = A->rows * A->cols;
    for (size_t i = 0; i < N; i++)
        if (fabs(A->data[i]) > m)
            m = fabs(A->data[i]);
    return m;
}

static void swap_rows(matrix_t *A, size_t r1, size_t r2)
{
    double *p = &MAT(A, r1, 0), *q = &MAT(A, r2, 0);
    for (size_t j = 0; j < A->cols; j++) {
        double t = p[j];
        p[j] = q[j];
        q[j] = t;
    }
}

int gauss_eliminate(matrix_t *A, double *b, gauss_info_t *info)
{
    if (!A || !A->data || !b)
        return GC_ERR_NULL;
    if (A->rows != A->cols)
        return GC_ERR_DIM;

    const size_t n = A->rows;
    const double amax = max_abs_entry(A);
    const double tol = (double)n * DBL_EPSILON * amax;
    gauss_info_t loc = {0, INFINITY, 0.0, 0.0, tol, (size_t)-1};
    double umax = 0.0;

    if (amax == 0.0) { /* zero matrix */
        loc.failed_at = 0;
        loc.min_pivot = 0.0;
        if (info)
            *info = loc;
        return GC_ERR_SINGULAR;
    }

    for (size_t k = 0; k < n; k++) {
        /* 1. partial pivoting: row with the largest |a_ik|, i >= k */
        size_t p = k;
        double pmax = fabs(MAT(A, k, k));
        for (size_t i = k + 1; i < n; i++) {
            double v = fabs(MAT(A, i, k));
            if (v > pmax) {
                pmax = v;
                p = i;
            }
        }
        /* 2. negligible pivot => (numerically) singular matrix */
        if (!(pmax > tol)) { /* also catches NaN */
            loc.failed_at = k;
            loc.min_pivot = pmax;
            if (info)
                *info = loc;
            return GC_ERR_SINGULAR;
        }
        if (p != k) {
            swap_rows(A, k, p);
            double t = b[k];
            b[k] = b[p];
            b[p] = t;
            loc.swaps++;
        }
        if (pmax < loc.min_pivot)
            loc.min_pivot = pmax;
        if (pmax > loc.max_pivot)
            loc.max_pivot = pmax;

        /* 3. elimination below the pivot (rank-1 update of the trailing block) */
        const double akk = MAT(A, k, k);
        const double *rowk = &MAT(A, k, 0);
        for (size_t i = k + 1; i < n; i++) {
            double *rowi = &MAT(A, i, 0);
            const double l = rowi[k] / akk;
            rowi[k] = l; /* store multiplier (L factor), not used afterwards */
            if (l == 0.0)
                continue;
            for (size_t j = k + 1; j < n; j++)
                rowi[j] -= l * rowk[j];
            b[i] -= l * b[k];
        }
    }
    /* growth factor rho = max|u_ij| / max|a_ij|, computed on the final U
       (O(n^2), outside the O(n^3) loop so that timing is not perturbed) */
    for (size_t i = 0; i < n; i++)
        for (size_t j = i; j < n; j++)
            if (fabs(MAT(A, i, j)) > umax)
                umax = fabs(MAT(A, i, j));
    loc.growth = umax / amax;
    if (info)
        *info = loc;
    return GC_OK;
}

int gauss_back_substitute(const matrix_t *U, const double *c, double *x)
{
    if (!U || !U->data || !c || !x)
        return GC_ERR_NULL;
    if (U->rows != U->cols)
        return GC_ERR_DIM;
    const size_t n = U->rows;
    for (size_t ii = n; ii-- > 0;) {
        const double *row = &MAT(U, ii, 0);
        double s = c[ii];
        for (size_t j = ii + 1; j < n; j++)
            s -= row[j] * x[j];
        if (row[ii] == 0.0)
            return GC_ERR_SINGULAR;
        x[ii] = s / row[ii];
    }
    return GC_OK;
}

int gauss_solve_ws(const matrix_t *A, const double *b, double *x, matrix_t *W, double *w,
                   gauss_info_t *info)
{
    if (!A || !b || !x || !W || !w)
        return GC_ERR_NULL;
    if (A->rows != A->cols || W->rows != A->rows || W->cols != A->cols)
        return GC_ERR_DIM;
    matrix_copy(W, A);
    memcpy(w, b, A->rows * sizeof *w);
    int rc = gauss_eliminate(W, w, info);
    if (rc != GC_OK)
        return rc;
    return gauss_back_substitute(W, w, x);
}

int gauss_solve(const matrix_t *A, const double *b, double *x, gauss_info_t *info)
{
    if (!A || !b || !x)
        return GC_ERR_NULL;
    if (A->rows != A->cols)
        return GC_ERR_DIM;
    matrix_t *W = matrix_create(A->rows, A->cols);
    double *w = malloc(A->rows * sizeof *w);
    int rc = (W && w) ? gauss_solve_ws(A, b, x, W, w, info) : GC_ERR_ALLOC;
    matrix_free(W);
    free(w);
    return rc;
}

double gauss_flops(size_t n)
{
    double d = (double)n;
    return 2.0 * d * d * d / 3.0 + 1.5 * d * d;
}
