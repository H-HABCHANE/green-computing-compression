/* sdrbench.c -- SDRBench block reader and test-matrix constructions. */
#define _POSIX_C_SOURCE 200809L
#include "sdrbench.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

static int host_is_little_endian(void)
{
    const uint16_t one = 1;
    unsigned char c;
    memcpy(&c, &one, 1);
    return c == 1;
}

int sdr_read_block(const char *path, size_t ny, size_t nx, size_t i0, size_t j0,
                   matrix_t *out)
{
    if (!path || !out || !out->data)
        return GC_ERR_NULL;
    const size_t n = out->rows;
    if (out->cols != n || i0 + n > ny || j0 + n > nx)
        return GC_ERR_DIM;
    if (!host_is_little_endian()) /* would need byte swapping */
        return GC_ERR_IO;

    struct stat st;
    if (stat(path, &st) != 0 || (size_t)st.st_size != ny * nx * sizeof(float))
        return GC_ERR_IO;
    FILE *f = fopen(path, "rb");
    if (!f)
        return GC_ERR_IO;
    float *row = malloc(n * sizeof *row);
    int rc = row ? GC_OK : GC_ERR_ALLOC;
    for (size_t i = 0; i < n && rc == GC_OK; i++) {
        off_t off = (off_t)(((i0 + i) * nx + j0) * sizeof(float));
        if (fseeko(f, off, SEEK_SET) != 0 || fread(row, sizeof(float), n, f) != n) {
            rc = GC_ERR_IO;
            break;
        }
        for (size_t j = 0; j < n; j++) {
            if (!isfinite(row[j]) || fabsf(row[j]) >= 1e30f) {
                rc = GC_ERR_IO;
                break;
            }
            MAT(out, i, j) = (double)row[j];
        }
    }
    free(row);
    fclose(f);
    return rc;
}

void sdr_centre_block(size_t ny, size_t nx, size_t n, size_t *i0, size_t *j0)
{
    *i0 = ny >= n ? (ny - n) / 2 : 0;
    *j0 = nx >= n ? (nx - n) / 2 : 0;
}

int build_shifted(const matrix_t *B, matrix_t *A)
{
    if (!B || !A)
        return GC_ERR_NULL;
    if (B->rows != B->cols || A->rows != B->rows || A->cols != B->cols)
        return GC_ERR_DIM;
    const size_t n = B->rows;
    for (size_t i = 0; i < n; i++) {
        double s = 0.0;
        for (size_t j = 0; j < n; j++)
            s += fabs(MAT(B, i, j));
        if (A != B)
            memcpy(&MAT(A, i, 0), &MAT(B, i, 0), n * sizeof(double));
        MAT(A, i, i) += s;
    }
    return GC_OK;
}

int build_spd(const matrix_t *B, matrix_t *A)
{
    if (!B || !A)
        return GC_ERR_NULL;
    if (B->rows != B->cols || A->rows != B->rows || A->cols != B->cols)
        return GC_ERR_DIM;
    if (A == B)
        return GC_ERR_ALIAS;
    const size_t n = B->rows;
    double smax = 0.0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j <= i; j++) {
            double s = 0.5 * (MAT(B, i, j) + MAT(B, j, i));
            MAT(A, i, j) = MAT(A, j, i) = s;
            if (fabs(s) > smax)
                smax = fabs(s);
        }
    if (!(smax > 0.0))
        return GC_ERR_NOT_SPD;
    for (size_t i = 0; i < n; i++) {
        double r = 0.0;
        for (size_t j = 0; j < n; j++)
            r += fabs(MAT(A, i, j));
        MAT(A, i, i) += r + smax;
    }
    return GC_OK;
}

void matrix_range(const matrix_t *M, double *mn, double *mx)
{
    double lo = INFINITY, hi = -INFINITY;
    for (size_t i = 0; i < M->rows * M->cols; i++) {
        if (M->data[i] < lo)
            lo = M->data[i];
        if (M->data[i] > hi)
            hi = M->data[i];
    }
    *mn = lo;
    *mx = hi;
}
