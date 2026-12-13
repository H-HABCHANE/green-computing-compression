/* cholesky.c -- Cholesky factorisation A = L L^T and triangular solves. */
#include "cholesky.h"

#include <math.h>

int cholesky_factor(matrix_t *A, size_t *failed_at)
{
    if (!A || !A->data)
        return GC_ERR_NULL;
    if (A->rows != A->cols)
        return GC_ERR_DIM;
    const size_t n = A->rows;
    for (size_t j = 0; j < n; j++) {
        double *rowj = &MAT(A, j, 0);
        double d = rowj[j];
        for (size_t k = 0; k < j; k++)
            d -= rowj[k] * rowj[k];
        if (!(d > 0.0)) { /* also catches NaN */
            if (failed_at)
                *failed_at = j;
            return GC_ERR_NOT_SPD;
        }
        const double ljj = sqrt(d);
        rowj[j] = ljj;
        for (size_t i = j + 1; i < n; i++) {
            double *rowi = &MAT(A, i, 0);
            double s = rowi[j];
            for (size_t k = 0; k < j; k++) /* both rows read contiguously */
                s -= rowi[k] * rowj[k];
            rowi[j] = s / ljj;
        }
    }
    return GC_OK;
}

int cholesky_substitute(const matrix_t *L, const double *b, double *x)
{
    if (!L || !L->data || !b || !x)
        return GC_ERR_NULL;
    if (L->rows != L->cols)
        return GC_ERR_DIM;
    const size_t n = L->rows;
    /* forward: L y = b (y stored in x) */
    for (size_t i = 0; i < n; i++) {
        const double *row = &MAT(L, i, 0);
        double s = b[i];
        for (size_t k = 0; k < i; k++)
            s -= row[k] * x[k];
        x[i] = s / row[i];
    }
    /* backward: L^T x = y, column-oriented on L (i.e. row of L^T) */
    for (size_t ii = n; ii-- > 0;) {
        x[ii] /= MAT(L, ii, ii);
        const double xi = x[ii];
        const double *row = &MAT(L, ii, 0);
        for (size_t k = 0; k < ii; k++)
            x[k] -= row[k] * xi;
    }
    return GC_OK;
}

int cholesky_solve_ws(const matrix_t *A, const double *b, double *x, matrix_t *W,
                      size_t *failed_at)
{
    if (!A || !b || !x || !W)
        return GC_ERR_NULL;
    if (A->rows != A->cols || W->rows != A->rows || W->cols != A->cols)
        return GC_ERR_DIM;
    matrix_copy(W, A);
    int rc = cholesky_factor(W, failed_at);
    if (rc != GC_OK)
        return rc;
    return cholesky_substitute(W, b, x);
}

int cholesky_solve(const matrix_t *A, const double *b, double *x, size_t *failed_at)
{
    if (!A)
        return GC_ERR_NULL;
    matrix_t *W = matrix_create(A->rows, A->cols);
    int rc = W ? cholesky_solve_ws(A, b, x, W, failed_at) : GC_ERR_ALLOC;
    matrix_free(W);
    return rc;
}

double cholesky_flops(size_t n)
{
    double d = (double)n;
    return d * d * d / 3.0 + 2.0 * d * d;
}
