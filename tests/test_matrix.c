/*
 * test_matrix.c -- unit tests of matrix.c, validation.c and multiplication.c
 * on cases whose exact result is known.
 */
#include <float.h>
#include <math.h>
#include <stdlib.h>

#include "matrix.h"
#include "multiplication.h"
#include "test_common.h"
#include "validation.h"

static void test_alloc(void)
{
    matrix_t *m = matrix_create(3, 5);
    CHECK(m && m->rows == 3 && m->cols == 5, "create 3x5");
    int zero = 1;
    for (size_t i = 0; i < 15; i++)
        zero &= m->data[i] == 0.0;
    CHECK(zero, "matrix_create zero-initialises");
    CHECK(((uintptr_t)m->data % 64) == 0, "64-byte alignment");
    matrix_free(m);

    CHECK(matrix_create(0, 4) == NULL, "0 rows rejected");
    CHECK(matrix_create(SIZE_MAX / 2, 4) == NULL, "size overflow rejected");
    matrix_free(NULL); /* must not crash */
}

/* Hand-computed 2x3 * 3x2 product. */
static void test_small_known(void)
{
    matrix_t *A = matrix_create(2, 3), *B = matrix_create(3, 2), *C = matrix_create(2, 2);
    const double a[] = {1, 2, 3, 4, 5, 6};
    const double b[] = {7, 8, 9, 10, 11, 12};
    for (int i = 0; i < 6; i++) {
        A->data[i] = a[i];
        B->data[i] = b[i];
    }
    CHECK(matmul_naive(A, B, C) == GC_OK, "2x3*3x2 returns OK");
    /* [1 2 3;4 5 6]*[7 8;9 10;11 12] = [58 64;139 154] */
    CHECK(MAT(C, 0, 0) == 58 && MAT(C, 0, 1) == 64 && MAT(C, 1, 0) == 139 &&
              MAT(C, 1, 1) == 154,
          "2x3*3x2 exact result, got [%g %g; %g %g]", MAT(C, 0, 0), MAT(C, 0, 1),
          MAT(C, 1, 0), MAT(C, 1, 1));
    matrix_free(A);
    matrix_free(B);
    matrix_free(C);
}

/* I * B = B and B * I = B, exactly. */
static void test_identity(size_t n)
{
    matrix_t *I = matrix_create(n, n), *B = matrix_create(n, n), *C = matrix_create(n, n);
    matrix_set_identity(I);
    for (size_t i = 0; i < n * n; i++)
        B->data[i] = rng_uniform();
    matmul_naive(I, B, C);
    CHECK(compare_matrices(B, C).max_abs == 0.0, "I*B == B exactly (n=%zu)", n);
    matmul_naive(B, I, C);
    CHECK(compare_matrices(B, C).max_abs == 0.0, "B*I == B exactly (n=%zu)", n);
    matrix_free(I);
    matrix_free(B);
    matrix_free(C);
}

/* ones(n) * ones(n) = n * ones(n), exactly. */
static void test_ones(size_t n)
{
    matrix_t *A = matrix_create(n, n), *C = matrix_create(n, n), *B = matrix_create(n, n);
    matrix_fill(A, 1.0);
    matrix_fill(B, 1.0);
    matmul_naive(A, B, C);
    int ok = 1;
    for (size_t i = 0; i < n * n; i++)
        ok &= C->data[i] == (double)n;
    CHECK(ok, "ones*ones == n (n=%zu)", n);
    matrix_free(A);
    matrix_free(B);
    matrix_free(C);
}

/*
 * Random small-integer matrices: every partial sum is an integer of magnitude
 * < 2^53, hence computed exactly in double whatever the summation order.
 * The (i,j,k) and (i,k,j) loop orders must therefore agree bit for bit.
 */
static void test_integer_vs_reference(size_t m, size_t n, size_t p)
{
    matrix_t *A = matrix_create(m, n), *B = matrix_create(n, p);
    matrix_t *C1 = matrix_create(m, p), *C2 = matrix_create(m, p);
    for (size_t i = 0; i < m * n; i++)
        A->data[i] = rng_int(8);
    for (size_t i = 0; i < n * p; i++)
        B->data[i] = rng_int(8);
    matmul_naive(A, B, C1);
    matmul_ikj_reference(A, B, C2);
    CHECK(compare_matrices(C1, C2).max_abs == 0.0, "integer product exact (%zux%zu * %zux%zu)",
          m, n, n, p);
    matrix_free(A);
    matrix_free(B);
    matrix_free(C1);
    matrix_free(C2);
}

/*
 * Random real matrices: the two loop orders differ only by round-off.
 * Standard bound |C1 - C2| <= 2 * gamma_n * (|A||B|), gamma_n ~ n*eps.
 */
static void test_real_vs_reference(size_t n)
{
    matrix_t *A = matrix_create(n, n), *B = matrix_create(n, n);
    matrix_t *C1 = matrix_create(n, n), *C2 = matrix_create(n, n);
    for (size_t i = 0; i < n * n; i++) {
        A->data[i] = rng_uniform();
        B->data[i] = rng_uniform();
    }
    matmul_naive(A, B, C1);
    matmul_ikj_reference(A, B, C2);
    /* |A||B| <= n entrywise here since |a|,|b| <= 1 */
    double bound = 2.0 * (double)n * DBL_EPSILON * (double)n;
    double err = compare_matrices(C1, C2).max_abs;
    CHECK(err <= bound, "real product round-off %.3e <= %.3e (n=%zu)", err, bound, n);
    matrix_free(A);
    matrix_free(B);
    matrix_free(C1);
    matrix_free(C2);
}

/*
 * Optimised variants (matmul_ikj, matmul_tiled) against matmul_naive:
 * bit-exact on integer data (any summation order is exact), including sizes
 * that are not multiples of the tile (partial tiles), round-off bound on reals.
 */
typedef int (*matmul_fn)(const matrix_t *, const matrix_t *, matrix_t *);

static void test_variant(matmul_fn f, const char *name, size_t m, size_t n, size_t p, int integer)
{
    matrix_t *A = matrix_create(m, n), *B = matrix_create(n, p);
    matrix_t *C1 = matrix_create(m, p), *C2 = matrix_create(m, p);
    for (size_t i = 0; i < m * n; i++)
        A->data[i] = integer ? rng_int(8) : rng_uniform();
    for (size_t i = 0; i < n * p; i++)
        B->data[i] = integer ? rng_int(8) : rng_uniform();
    for (size_t i = 0; i < m * p; i++)
        C2->data[i] = 12345.0; /* the variant must overwrite C, not accumulate */
    matmul_naive(A, B, C1);
    CHECK(f(A, B, C2) == GC_OK, "%s returns OK (%zux%zu * %zux%zu)", name, m, n, n, p);
    double err = compare_matrices(C1, C2).max_abs;
    if (integer)
        CHECK(err == 0.0, "%s integer product exact (%zux%zu * %zux%zu)", name, m, n, n, p);
    else {
        double bound = 2.0 * (double)n * DBL_EPSILON * (double)n;
        CHECK(err <= bound, "%s real round-off %.3e <= %.3e (n=%zu)", name, err, bound, n);
    }
    matrix_free(A);
    matrix_free(B);
    matrix_free(C1);
    matrix_free(C2);
}

static void test_variants(void)
{
    const matmul_fn fs[] = {matmul_ikj, matmul_tiled};
    const char *names[] = {"ikj", "tiled"};
    const size_t sz[][3] = {{1, 1, 1}, {7, 13, 5}, {64, 64, 64}, {65, 63, 66},
                            {100, 37, 250}, {130, 70, 200}, {256, 256, 256}};
    for (size_t v = 0; v < 2; v++) {
        for (size_t s = 0; s < sizeof sz / sizeof sz[0]; s++)
            test_variant(fs[v], names[v], sz[s][0], sz[s][1], sz[s][2], 1);
        test_variant(fs[v], names[v], 200, 200, 200, 0);
        test_variant(fs[v], names[v], 512, 512, 512, 0);
        matrix_t *S = matrix_create(4, 4), *T = matrix_create(4, 4), *U = matrix_create(3, 4);
        CHECK(fs[v](S, T, S) == GC_ERR_ALIAS, "%s aliasing detected", names[v]);
        CHECK(fs[v](U, U, T) == GC_ERR_DIM, "%s dimension mismatch detected", names[v]);
        CHECK(fs[v](NULL, T, S) == GC_ERR_NULL, "%s NULL detected", names[v]);
        matrix_free(S);
        matrix_free(T);
        matrix_free(U);
    }
}

static void test_errors(void)
{
    matrix_t *A = matrix_create(2, 3), *B = matrix_create(2, 3), *C = matrix_create(2, 3);
    matrix_t *S = matrix_create(3, 3), *T = matrix_create(3, 3);
    CHECK(matmul_naive(A, B, C) == GC_ERR_DIM, "inner dimension mismatch detected");
    CHECK(matmul_naive(NULL, B, C) == GC_ERR_NULL, "NULL detected");
    CHECK(matmul_naive(S, T, S) == GC_ERR_ALIAS, "aliasing C==A detected");
    CHECK(matmul_naive(S, T, T) == GC_ERR_ALIAS, "aliasing C==B detected");
    matrix_free(A);
    matrix_free(B);
    matrix_free(C);
    matrix_free(S);
    matrix_free(T);
}

static void test_validation(void)
{
    double x[] = {1, 2, 3, 4}, y[] = {1, 2, 3, 6};
    error_stats_t e = compare_arrays(x, y, 4);
    CHECK(e.max_abs == 2.0, "max_abs = 2");
    CHECK(fabs(e.rmse - 1.0) < 1e-15, "rmse = sqrt(4/4) = 1");
    CHECK(fabs(e.rel_l2 - 2.0 / sqrt(30.0)) < 1e-15, "rel_l2 = 2/sqrt(30)");
    CHECK(e.max_rel == 0.5, "max_rel = 2/4");
    y[1] = NAN;
    CHECK(isnan(compare_arrays(x, y, 4).max_abs), "NaN propagated, not hidden");
}

int main(void)
{
    test_alloc();
    test_validation();
    test_small_known();
    test_errors();
    for (size_t n = 1; n <= 64; n *= 2) {
        test_identity(n);
        test_ones(n);
        test_real_vs_reference(n);
    }
    test_identity(100);
    test_real_vs_reference(256);
    test_integer_vs_reference(1, 1, 1);
    test_integer_vs_reference(7, 13, 5);   /* rectangular, odd sizes */
    test_integer_vs_reference(64, 64, 64);
    test_integer_vs_reference(128, 128, 128);
    test_integer_vs_reference(100, 37, 250);
    test_variants();
    return TEST_SUMMARY("test_matrix");
}
