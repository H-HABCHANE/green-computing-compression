/*
 * test_gauss.c -- unit tests of gauss.c (elimination with partial pivoting)
 * on systems whose exact solution is known.
 */
#include <float.h>
#include <math.h>
#include <stdlib.h>

#include "gauss.h"
#include "matrix.h"
#include "multiplication.h"
#include "test_common.h"
#include "validation.h"

/* Hand-computed 3x3 system. A = [2 1 -1; -3 -1 2; -2 1 2], b = [8 -11 -3], x = [2 3 -1]. */
static void test_small_known(void)
{
    matrix_t *A = matrix_create(3, 3);
    const double a[] = {2, 1, -1, -3, -1, 2, -2, 1, 2};
    const double b[] = {8, -11, -3};
    double x[3];
    for (int i = 0; i < 9; i++)
        A->data[i] = a[i];
    gauss_info_t info;
    CHECK(gauss_solve(A, b, x, &info) == GC_OK, "3x3 solve OK");
    CHECK(fabs(x[0] - 2) < 1e-14 && fabs(x[1] - 3) < 1e-14 && fabs(x[2] + 1) < 1e-14,
          "3x3 solution [2 3 -1], got [%.17g %.17g %.17g]", x[0], x[1], x[2]);
    CHECK(info.swaps >= 1, "pivoting swapped rows (|-3| > |2|)");
    CHECK(A->data[0] == 2.0 && A->data[3] == -3.0, "gauss_solve leaves A untouched");
    matrix_free(A);
}

/* Zero leading pivot: impossible without pivoting, trivial with it. */
static void test_zero_pivot(void)
{
    matrix_t *A = matrix_create(2, 2);
    A->data[0] = 0; A->data[1] = 1;
    A->data[2] = 1; A->data[3] = 1;
    const double b[] = {1, 2}; /* x = [1 1] */
    double x[2];
    gauss_info_t info;
    CHECK(gauss_solve(A, b, x, &info) == GC_OK, "a11 = 0 handled by pivoting");
    CHECK(x[0] == 1.0 && x[1] == 1.0, "x = [1 1], got [%g %g]", x[0], x[1]);
    CHECK(info.swaps == 1, "exactly one swap");
    matrix_free(A);
}

/* Singular and NaN matrices must be reported, not "solved". */
static void test_singular(void)
{
    matrix_t *A = matrix_create(3, 3);
    const double a[] = {1, 2, 3, 2, 4, 6, 1, 0, 1}; /* row2 = 2*row1 */
    for (int i = 0; i < 9; i++)
        A->data[i] = a[i];
    const double b[] = {1, 1, 1};
    double x[3];
    CHECK(gauss_solve(A, b, x, NULL) == GC_ERR_SINGULAR, "rank-deficient matrix detected");
    matrix_fill(A, 0.0);
    CHECK(gauss_solve(A, b, x, NULL) == GC_ERR_SINGULAR, "zero matrix detected");
    matrix_set_identity(A);
    A->data[4] = NAN;
    CHECK(gauss_solve(A, b, x, NULL) == GC_ERR_SINGULAR, "NaN pivot detected");
    matrix_free(A);

    matrix_t *R = matrix_create(2, 3);
    CHECK(gauss_solve(R, b, x, NULL) == GC_ERR_DIM, "non-square rejected");
    CHECK(gauss_solve(NULL, b, x, NULL) == GC_ERR_NULL, "NULL rejected");
    matrix_free(R);
}

/*
 * Project protocol on random matrices: x* = ones, b = A x*, solve, compare.
 * Partial pivoting is backward stable: residual eta ~ n*eps, forward error
 * <= cond(A) * eta. Random uniform matrices are well conditioned (cond ~ n),
 * so the forward error must be tiny too.
 */
static void test_random_protocol(size_t n)
{
    matrix_t *A = matrix_create(n, n);
    double *xs = malloc(n * sizeof *xs), *b = malloc(n * sizeof *b), *x = malloc(n * sizeof *x);
    for (size_t i = 0; i < n * n; i++)
        A->data[i] = rng_uniform();
    for (size_t i = 0; i < n; i++)
        xs[i] = 1.0;
    matvec(A, xs, b);
    gauss_info_t info;
    int rc = gauss_solve(A, b, x, &info);
    CHECK(rc == GC_OK, "random n=%zu solve OK (%s)", n, gc_strerror(rc));
    double eta = relative_residual(A, x, b, NULL);
    double ferr = compare_arrays(xs, x, n).max_abs;
    CHECK(eta <= 10.0 * (double)n * DBL_EPSILON, "n=%zu backward error %.2e <= 10 n eps", n, eta);
    CHECK(ferr <= 1e-8, "n=%zu forward error %.2e", n, ferr);
    CHECK(info.growth <= (double)n, "n=%zu growth factor %.2f small", n, info.growth);
    free(xs);
    free(b);
    free(x);
    matrix_free(A);
}

/* Permutation matrix: pivoting must recover the exact solution with n-1 or fewer swaps. */
static void test_permutation(size_t n)
{
    matrix_t *P = matrix_create(n, n);
    double *b = malloc(n * sizeof *b), *x = malloc(n * sizeof *x);
    for (size_t i = 0; i < n; i++) {
        MAT(P, i, (i * 7 + 3) % n) = 1.0; /* gcd(7,n)=1 for powers of two */
        b[i] = (double)((i * 7 + 3) % n);  /* => x_j = j */
    }
    CHECK(gauss_solve(P, b, x, NULL) == GC_OK, "permutation n=%zu OK", n);
    int ok = 1;
    for (size_t j = 0; j < n; j++)
        ok &= x[j] == (double)j;
    CHECK(ok, "permutation n=%zu solved exactly", n);
    free(b);
    free(x);
    matrix_free(P);
}

int main(void)
{
    test_small_known();
    test_zero_pivot();
    test_singular();
    for (size_t n = 8; n <= 512; n *= 2) {
        test_permutation(n);
        test_random_protocol(n);
    }
    test_random_protocol(1);
    test_random_protocol(37);
    return TEST_SUMMARY("test_gauss");
}
