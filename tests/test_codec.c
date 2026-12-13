/*
 * test_codec.c -- tests of sdrbench.c (reader, matrix constructions) and of
 * codec.c (zfp / SZ3 wrappers): error bound respected, determinism, ratio.
 * Real-data tests use data/extracted/1800x3600/TS_1_1800_3600.f32 (skipped,
 * with a message, if the file is absent).
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "cholesky.h"
#include "codec.h"
#include "matrix.h"
#include "sdrbench.h"
#include "test_common.h"
#include "validation.h"

#define TS_PATH "data/extracted/1800x3600/TS_1_1800_3600.f32"

static int have_ts(void)
{
    FILE *f = fopen(TS_PATH, "rb");
    if (f)
        fclose(f);
    return f != NULL;
}

/* Independent read of one value with plain fseek/fread. */
static double read_one(size_t i, size_t j)
{
    float v = NAN;
    FILE *f = fopen(TS_PATH, "rb");
    if (f && fseek(f, (long)((i * SDR_CESM_NX + j) * sizeof(float)), SEEK_SET) == 0 &&
        fread(&v, sizeof v, 1, f) == 1) {
    }
    if (f)
        fclose(f);
    return (double)v;
}

static void test_reader(void)
{
    if (!have_ts()) {
        printf("  (skip reader tests: %s absent)\n", TS_PATH);
        return;
    }
    size_t n = 64, i0, j0;
    sdr_centre_block(SDR_CESM_NY, SDR_CESM_NX, n, &i0, &j0);
    CHECK(i0 == 868 && j0 == 1768, "centred block corner (868,1768), got (%zu,%zu)", i0, j0);
    matrix_t *B = matrix_create(n, n);
    CHECK(sdr_read_block(TS_PATH, SDR_CESM_NY, SDR_CESM_NX, i0, j0, B) == GC_OK, "read TS block");
    CHECK(MAT(B, 0, 0) == read_one(i0, j0) && MAT(B, 63, 63) == read_one(i0 + 63, j0 + 63) &&
              MAT(B, 10, 37) == read_one(i0 + 10, j0 + 37),
          "values match independent reads");
    double mn, mx;
    matrix_range(B, &mn, &mx);
    CHECK(mn > 150 && mx < 350 && mx > mn, "TS in Kelvin range [%g, %g]", mn, mx);
    CHECK(sdr_read_block(TS_PATH, SDR_CESM_NY, SDR_CESM_NX, 1790, 0, B) == GC_ERR_DIM,
          "block outside the field rejected");
    CHECK(sdr_read_block(TS_PATH, 100, 100, 0, 0, B) == GC_ERR_IO, "wrong file size rejected");
    CHECK(sdr_read_block("does/not/exist", SDR_CESM_NY, SDR_CESM_NX, 0, 0, B) == GC_ERR_IO,
          "missing file rejected");
    matrix_free(B);
}

static void test_constructions(void)
{
    size_t n = 50;
    matrix_t *B = matrix_create(n, n), *A = matrix_create(n, n), *S = matrix_create(n, n);
    for (size_t i = 0; i < n * n; i++)
        B->data[i] = rng_uniform();
    build_shifted(B, A);
    int ok = 1;
    for (size_t i = 0; i < n; i++) {
        double off = 0;
        for (size_t j = 0; j < n; j++)
            if (j != i) {
                ok &= MAT(A, i, j) == MAT(B, i, j);
                off += fabs(MAT(A, i, j));
            }
        ok &= MAT(A, i, i) >= off - 1e-12; /* b_ii + sum|b_ij| >= off-diagonal sum */
    }
    CHECK(ok, "shifted: off-diagonal unchanged, diagonally dominant");
    build_shifted(B, B); /* in place */
    CHECK(compare_matrices(A, B).max_abs == 0.0, "shifted in place == out of place");

    CHECK(build_spd(A, S) == GC_OK, "build_spd OK");
    ok = 1;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            ok &= MAT(S, i, j) == MAT(S, j, i);
    CHECK(ok, "SPD construction exactly symmetric");
    CHECK(cholesky_factor(S, NULL) == GC_OK, "SPD construction accepted by Cholesky");
    CHECK(build_spd(A, A) == GC_ERR_ALIAS, "build_spd aliasing rejected");
    matrix_fill(A, 0.0);
    CHECK(build_spd(A, S) == GC_ERR_NOT_SPD, "zero matrix rejected");
    matrix_free(A);
    matrix_free(B);
    matrix_free(S);
}

/* Compress/decompress M with every method and bound; check the contract. */
static void check_codec_on(const matrix_t *M, const char *label)
{
    const size_t r = M->rows, c = M->cols;
    double mn, mx;
    matrix_range(M, &mn, &mx);
    const double range = mx - mn > 0 ? mx - mn : 1.0;
    matrix_t *D = matrix_create(r, c), *D2 = matrix_create(r, c);
    const double rel[] = {1e-2, 1e-4, 1e-6};
    for (int m = CODEC_RAW; m <= CODEC_SZ; m++) {
        for (int k = 0; k < 3; k++) {
            if (m == CODEC_RAW && k > 0)
                break;
            const double eb = rel[k] * range;
            codec_t cd;
            int rc = codec_init(&cd, (codec_method_t)m, r, c, eb);
            CHECK(rc == GC_OK, "%s init %s", label, codec_name((codec_method_t)m));
            if (rc != GC_OK)
                continue;
            rc = codec_compress(&cd, M);
            CHECK(rc == GC_OK, "%s %s compress (%s)", label, codec_name(cd.method),
                  gc_strerror(rc));
            rc = codec_decompress(&cd, D);
            CHECK(rc == GC_OK, "%s %s decompress", label, codec_name(cd.method));
            double err = compare_matrices(M, D).max_abs;
            if (m == CODEC_RAW)
                CHECK(err == 0.0 && cd.size == r * c * 8, "%s raw is lossless", label);
            else
                CHECK(err <= eb, "%s %s rel %.0e: max err %.3e <= eb %.3e (ratio %.1f)", label,
                      codec_name(cd.method), rel[k], err, eb, codec_ratio(&cd));
            /* determinism: second round trip gives bit-identical output and size */
            size_t s1 = cd.size;
            codec_compress(&cd, M);
            codec_decompress(&cd, D2);
            CHECK(cd.size == s1 && compare_matrices(D, D2).max_abs == 0.0,
                  "%s %s deterministic", label, codec_name(cd.method));
            if (m != CODEC_RAW && k == 0)
                CHECK(codec_ratio(&cd) > 4.0, "%s %s compresses at 1e-2 (ratio %.1f)", label,
                      codec_name(cd.method), codec_ratio(&cd));
            codec_free(&cd);
        }
    }
    matrix_free(D);
    matrix_free(D2);
}

static void test_codec_synthetic(void)
{
    /* smooth field + small noise, non-square and non multiple of 4 (zfp blocks are 4x4) */
    size_t r = 37, c = 70;
    matrix_t *M = matrix_create(r, c);
    for (size_t i = 0; i < r; i++)
        for (size_t j = 0; j < c; j++)
            MAT(M, i, j) = 280.0 + 10.0 * sin(0.1 * (double)i) * cos(0.07 * (double)j) +
                           1e-3 * rng_uniform();
    check_codec_on(M, "synthetic 37x70");
    matrix_free(M);
}

static void test_codec_real(void)
{
    if (!have_ts())
        return;
    for (size_t n = 64; n <= 512; n *= 2) {
        size_t i0, j0;
        sdr_centre_block(SDR_CESM_NY, SDR_CESM_NX, n, &i0, &j0);
        matrix_t *B = matrix_create(n, n);
        sdr_read_block(TS_PATH, SDR_CESM_NY, SDR_CESM_NX, i0, j0, B);
        char label[32];
        snprintf(label, sizeof label, "TS n=%zu", n);
        check_codec_on(B, label);
        matrix_free(B);
    }
}

static void test_codec_errors(void)
{
    codec_t cd;
    matrix_t *M = matrix_create(8, 8), *W = matrix_create(4, 8);
    CHECK(codec_init(&cd, CODEC_ZFP, 8, 8, 0.0) == GC_ERR_DIM, "eb = 0 rejected for zfp");
    CHECK(codec_init(&cd, CODEC_SZ, 8, 8, -1.0) == GC_ERR_DIM, "eb < 0 rejected for sz");
    codec_init(&cd, CODEC_ZFP, 8, 8, 1e-3);
    CHECK(codec_decompress(&cd, M) == GC_ERR_IO, "decompress before compress rejected");
    CHECK(codec_compress(&cd, W) == GC_ERR_DIM, "shape mismatch rejected");
    codec_free(&cd);
    codec_method_t m;
    CHECK(codec_parse("sz", &m) == GC_OK && m == CODEC_SZ, "parse sz");
    CHECK(codec_parse("lz4", &m) == GC_ERR_DIM, "unknown method rejected");
    matrix_free(M);
    matrix_free(W);
}

int main(void)
{
    test_reader();
    test_constructions();
    test_codec_errors();
    test_codec_synthetic();
    test_codec_real();
    return TEST_SUMMARY("test_codec");
}
