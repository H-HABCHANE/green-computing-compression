/*
 * bench_multiplication.c -- timing of matmul_naive for several sizes.
 *
 * Purpose (step 5): check that the cost grows as O(n^3) and estimate how long
 * one product takes, to size the PowerJoular measurement windows later
 * (PowerJoular samples every 1 s, so a single product of a few ms cannot be
 * measured alone). This is NOT an energy measurement.
 *
 * Output: CSV on stdout: n,reps,t_min_s,t_median_s,t_max_s,gflops_median
 */
#include <stdio.h>
#include <stdlib.h>

#include "matrix.h"
#include "measurement.h"
#include "multiplication.h"
#include "test_common.h"

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

int main(int argc, char **argv)
{
    int reps = argc > 1 ? atoi(argv[1]) : 10;
    if (reps < 1)
        reps = 1;
    const size_t sizes[] = {64, 128, 256, 512};
    double *t = malloc((size_t)reps * sizeof *t);

    fprintf(stderr, "clock resolution: %.1e s\n", gc_clock_resolution());
    printf("n,reps,t_min_s,t_median_s,t_max_s,gflops_median\n");
    for (size_t s = 0; s < sizeof sizes / sizeof *sizes; s++) {
        size_t n = sizes[s];
        matrix_t *A = matrix_create(n, n), *B = matrix_create(n, n), *C = matrix_create(n, n);
        if (!A || !B || !C) {
            fprintf(stderr, "allocation failed for n=%zu\n", n);
            return 1;
        }
        for (size_t i = 0; i < n * n; i++) {
            A->data[i] = rng_uniform();
            B->data[i] = rng_uniform();
        }
        matmul_naive(A, B, C); /* warm-up: caches, page faults, frequency */
        volatile double sink = 0.0;
        for (int r = 0; r < reps; r++) {
            double t0 = gc_now();
            matmul_naive(A, B, C);
            t[r] = gc_now() - t0;
            sink += C->data[r % (n * n)]; /* keep the result alive */
        }
        (void)sink;
        qsort(t, (size_t)reps, sizeof *t, cmp_double);
        double med = reps % 2 ? t[reps / 2] : 0.5 * (t[reps / 2 - 1] + t[reps / 2]);
        printf("%zu,%d,%.6e,%.6e,%.6e,%.3f\n", n, reps, t[0], med, t[reps - 1],
               matmul_flops(n, n, n) / med * 1e-9);
        fflush(stdout);
        matrix_free(A);
        matrix_free(B);
        matrix_free(C);
    }
    free(t);
    return 0;
}
