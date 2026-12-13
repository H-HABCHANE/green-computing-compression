/*
 * test_cholesky.c -- unit tests of cholesky.c on SPD systems with known solution.
 */
#include <float.h>
#include <math.h>
#include <stdlib.h>

#include "cholesky.h"
#include "gauss.h"
#include "matrix.h"
#include "multiplication.h"
#include "test_common.h"
#include "validation.h"

/* Classic example: A = [4 12 -16; 12 37 -43; -16 -43 98] = L L^T, L = [2 0 0; 6 1 0; -8 5 3]
 * (all intermediate values are small integers: the factor must be exact). */
static void test_known_factor(void)
{
    matrix_t *A = matrix_create(3, 3);
    const double a[] = {4, 12, -16, 12, 37, -43, -16, -43, 98};
    const double l[] = {2, 0, 0, 6, 1, 0, -8, 5, 3};
    for (int i = 0; i < 9; i++)
        A->data[i] = a[i];
    CHECK(cholesky_factor(A, NULL) == GC_OK, "3x3 factor OK");
    int ok = 1;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j <= i; j++)
            ok &= MAT(A, i, j) == l[i * 3 + j];
    CHECK(ok, "L exact");
    CHECK(MAT(A, 0, 1) == 12 && MAT(A, 0, 2) == -16 && MAT(A, 1, 2) == -43,
          "upper triangle untouched");
    /* b = A * [1 1 1] = [0 6 39] */
    const double b[] = {0, 6, 39};
    double x[3];
    CHECK(cholesky_substitute(A, b, x) == GC_OK, "substitution OK");
    CHECK(x[0] == 1 && x[1] == 1 && x[2] == 1, "x = [1 1 1], got [%.17g %.17g %.17g]", x[0],
          x[1], x[2]);
    matrix_free(A);
}

/* Only the lower triangle is read: garbage in the strict upper part must not matter. */
static void test_lower_only(void)
{
    matrix_t *A = matrix_create(3, 3);
    const double a[] = {4, 1e300, NAN, 12, 37, -1, -16, -43, 98};
    for (int i = 0; i < 9; i++)
        A->data[i] = a[i];
    const double b[] = {0, 6, 39};
    double x[3];
    CHECK(cholesky_solve(A, b, x, NULL) == GC_OK, "upper garbage ignored");
    CHECK(x[0] == 1 && x[1] == 1 && x[2] == 1, "x = [1 1 1] despite garbage");
    matrix_free(A);
}

static void test_not_spd(void)
{
    matrix_t *A = matrix_create(2, 2);
    size_t at = 99;
    A->data[0] = 1; A->data[1] = 2; A->data[2] = 2; A->data[3] = 1; /* eigenvalues 3, -1 */
    double b[2] = {1, 1}, x[2];
    CHECK(cholesky_solve(A, b, x, &at) == GC_ERR_NOT_SPD && at == 1, "indefinite detected at col 1");
    A->data[0] = -1;
    CHECK(cholesky_solve(A, b, x, &at) == GC_ERR_NOT_SPD && at == 0, "negative a11 detected");
    A->data[0] = 0;
    CHECK(cholesky_solve(A, b, x, NULL) == GC_ERR_NOT_SPD, "zero pivot detected");
    A->data[0] = NAN;
    CHECK(cholesky_solve(A, b, x, NULL) == GC_ERR_NOT_SPD, "NaN detected");
    matrix_free(A);
    matrix_t *R = matrix_create(2, 3);
    CHECK(cholesky_solve(R, b, x, NULL) == GC_ERR_DIM, "non-square rejected");
    CHECK(cholesky_solve(NULL, b, x, NULL) == GC_ERR_NULL, "NULL rejected");
    matrix_free(R);
}

/*
 * Project protocol on the SPD construction used in the experiments:
 * S = (B + B^T)/2, A = S + diag(sum_j |s_ij|) (+1 to stay strictly dominant):
 * symmetric, strictly diagonally dominant with positive diagonal => SPD.
 * x* = ones, b = A x*; Cholesky must agree with Gauss and with x*.
 */
static void test_random_protocol(size_t n)
{
    matrix_t *A = matrix_create(n, n);
    double *xs = malloc(n * sizeof *xs), *b = malloc(n * sizeof *b);
    double *x = malloc(n * sizeof *x), *xg = malloc(n * sizeof *xg);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j <= i; j++)
            MAT(A, i, j) = MAT(A, j, i) = rng_uniform();
    for (size_t i = 0; i < n; i++) {
        double s = 0;
        for (size_t j = 0; j < n; j++)
            s += fabs(MAT(A, i, j));
        MAT(A, i, i) += s + 1.0;
        xs[i] = 1.0;
    }
    matvec(A, xs, b);
    int rc = cholesky_solve(A, b, x, NULL);
    CHECK(rc == GC_OK, "SPD n=%zu solve OK (%s)", n, gc_strerror(rc));
    double eta = relative_residual(A, x, b, NULL);
    CHECK(eta <= 10.0 * (double)n * DBL_EPSILON, "n=%zu backward error %.2e", n, eta);
    CHECK(compare_arrays(xs, x, n).max_abs <= 1e-12, "n=%zu forward error %.2e", n,
          compare_arrays(xs, x, n).max_abs);
    gauss_solve(A, b, xg, NULL);
    CHECK(compare_arrays(xg, x, n).max_abs <= 1e-12, "n=%zu Cholesky == Gauss (%.2e)", n,
          compare_arrays(xg, x, n).max_abs);
    free(xs);
    free(b);
    free(x);
    free(xg);
    matrix_free(A);
}

int main(void)
{
    test_known_factor();
    test_lower_only();
    test_not_spd();
    for (size_t n = 1; n <= 512; n *= 2)
        test_random_protocol(n);
    test_random_protocol(37);
    return TEST_SUMMARY("test_cholesky");
}
