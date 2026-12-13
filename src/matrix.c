/* matrix.c -- allocation and basic utilities for matrix_t. */
#include "matrix.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define GC_ALIGN 64 /* cache line */

matrix_t *matrix_create(size_t rows, size_t cols)
{
    if (rows == 0 || cols == 0)
        return NULL;
    if (rows > SIZE_MAX / cols || rows * cols > SIZE_MAX / sizeof(double))
        return NULL; /* size overflow */

    matrix_t *m = malloc(sizeof *m);
    if (!m)
        return NULL;

    size_t bytes = rows * cols * sizeof(double);
    /* aligned_alloc requires a size multiple of the alignment */
    size_t padded = (bytes + GC_ALIGN - 1) / GC_ALIGN * GC_ALIGN;
    m->data = aligned_alloc(GC_ALIGN, padded);
    if (!m->data) {
        free(m);
        return NULL;
    }
    memset(m->data, 0, padded);
    m->rows = rows;
    m->cols = cols;
    return m;
}

void matrix_free(matrix_t *m)
{
    if (!m)
        return;
    free(m->data);
    free(m);
}

int matrix_copy(matrix_t *dst, const matrix_t *src)
{
    if (!dst || !src)
        return GC_ERR_NULL;
    if (dst->rows != src->rows || dst->cols != src->cols)
        return GC_ERR_DIM;
    if (dst != src)
        memcpy(dst->data, src->data, matrix_bytes(src));
    return GC_OK;
}

matrix_t *matrix_clone(const matrix_t *src)
{
    if (!src)
        return NULL;
    matrix_t *m = matrix_create(src->rows, src->cols);
    if (m)
        matrix_copy(m, src);
    return m;
}

void matrix_set_identity(matrix_t *m)
{
    memset(m->data, 0, matrix_bytes(m));
    size_t k = m->rows < m->cols ? m->rows : m->cols;
    for (size_t i = 0; i < k; i++)
        MAT(m, i, i) = 1.0;
}

void matrix_fill(matrix_t *m, double value)
{
    size_t n = m->rows * m->cols;
    for (size_t i = 0; i < n; i++)
        m->data[i] = value;
}

size_t matrix_bytes(const matrix_t *m)
{
    return m->rows * m->cols * sizeof(double);
}

void matrix_print(FILE *out, const matrix_t *m, const char *name)
{
    fprintf(out, "%s (%zu x %zu):\n", name ? name : "M", m->rows, m->cols);
    for (size_t i = 0; i < m->rows; i++) {
        for (size_t j = 0; j < m->cols; j++)
            fprintf(out, " %12.6g", MAT(m, i, j));
        fputc('\n', out);
    }
}

const char *gc_strerror(int code)
{
    switch (code) {
    case GC_OK: return "success";
    case GC_ERR_NULL: return "NULL argument";
    case GC_ERR_DIM: return "incompatible dimensions";
    case GC_ERR_ALIAS: return "output aliases an input";
    case GC_ERR_ALLOC: return "memory allocation failed";
    case GC_ERR_SINGULAR: return "singular matrix (negligible pivot)";
    case GC_ERR_NOT_SPD: return "matrix not symmetric positive definite";
    case GC_ERR_IO: return "I/O error";
    default: return "unknown error";
    }
}
