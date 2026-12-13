/* multiplication.c -- classical O(n^3) matrix product. */
#include "multiplication.h"

static int check_args(const matrix_t *A, const matrix_t *B, const matrix_t *C)
{
    if (!A || !B || !C || !A->data || !B->data || !C->data)
        return GC_ERR_NULL;
    if (A->cols != B->rows || C->rows != A->rows || C->cols != B->cols)
        return GC_ERR_DIM;
    if (C == A || C == B || C->data == A->data || C->data == B->data)
        return GC_ERR_ALIAS;
    return GC_OK;
}

int matmul_naive(const matrix_t *A, const matrix_t *B, matrix_t *C)
{
    int rc = check_args(A, B, C);
    if (rc != GC_OK)
        return rc;

    const size_t m = A->rows, n = A->cols, p = B->cols;
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < p; j++) {
            double s = 0.0; /* accumulate in a register */
            for (size_t k = 0; k < n; k++)
                s += MAT(A, i, k) * MAT(B, k, j);
            MAT(C, i, j) = s;
        }
    }
    return GC_OK;
}

int matmul_ikj_reference(const matrix_t *A, const matrix_t *B, matrix_t *C)
{
    int rc = check_args(A, B, C);
    if (rc != GC_OK)
        return rc;

    const size_t m = A->rows, n = A->cols, p = B->cols;
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < p; j++)
            MAT(C, i, j) = 0.0;
        for (size_t k = 0; k < n; k++) {
            const double a = MAT(A, i, k);
            for (size_t j = 0; j < p; j++)
                MAT(C, i, j) += a * MAT(B, k, j);
        }
    }
    return GC_OK;
}

int matmul_ikj(const matrix_t *A, const matrix_t *B, matrix_t *C)
{
    int rc = check_args(A, B, C);
    if (rc != GC_OK)
        return rc;

    const size_t m = A->rows, n = A->cols, p = B->cols;
    for (size_t i = 0; i < m; i++) {
        double *c = &MAT(C, i, 0);
        for (size_t j = 0; j < p; j++)
            c[j] = 0.0;
        for (size_t k = 0; k < n; k++) {
            const double a = MAT(A, i, k);
            const double *b = &MAT(B, k, 0);
            for (size_t j = 0; j < p; j++)
                c[j] += a * b[j];
        }
    }
    return GC_OK;
}

static size_t min_sz(size_t a, size_t b) { return a < b ? a : b; }

int matmul_tiled(const matrix_t *A, const matrix_t *B, matrix_t *C)
{
    int rc = check_args(A, B, C);
    if (rc != GC_OK)
        return rc;

    const size_t m = A->rows, n = A->cols, p = B->cols, T = MATMUL_TILE;
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < p; j++)
            MAT(C, i, j) = 0.0;
    for (size_t ii = 0; ii < m; ii += T) {
        const size_t ie = min_sz(ii + T, m);
        for (size_t kk = 0; kk < n; kk += T) {
            const size_t ke = min_sz(kk + T, n);
            for (size_t jj = 0; jj < p; jj += T) {
                const size_t je = min_sz(jj + T, p);
                for (size_t i = ii; i < ie; i++) {
                    double *c = &MAT(C, i, 0);
                    for (size_t k = kk; k < ke; k++) {
                        const double a = MAT(A, i, k);
                        const double *b = &MAT(B, k, 0);
                        for (size_t j = jj; j < je; j++)
                            c[j] += a * b[j];
                    }
                }
            }
        }
    }
    return GC_OK;
}

int matvec(const matrix_t *A, const double *x, double *y)
{
    if (!A || !A->data || !x || !y)
        return GC_ERR_NULL;
    if (x == y)
        return GC_ERR_ALIAS;
    for (size_t i = 0; i < A->rows; i++) {
        const double *row = &MAT(A, i, 0);
        double s = 0.0;
        for (size_t j = 0; j < A->cols; j++)
            s += row[j] * x[j];
        y[i] = s;
    }
    return GC_OK;
}

double matmul_flops(size_t m, size_t n, size_t p)
{
    return 2.0 * (double)m * (double)n * (double)p;
}
