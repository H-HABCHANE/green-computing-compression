/*
 * matrix.h -- dense matrix type shared by every module of the project.
 *
 * Storage: row-major (C order), contiguous, double precision.
 * Element (i, j) of an m x n matrix M is M->data[i * M->cols + j].
 * Row-major is the order of the SDRBench raw files (C order) and of the
 * zfp/SZ3 C APIs once the dimensions are given fastest-first.
 */
#ifndef GC_MATRIX_H
#define GC_MATRIX_H

#include <stddef.h>
#include <stdio.h>

typedef struct {
    size_t rows;
    size_t cols;
    double *data; /* rows * cols values, 64-byte aligned */
} matrix_t;

/* Error codes returned by the numerical routines (0 = success). */
enum {
    GC_OK = 0,
    GC_ERR_NULL = -1,      /* NULL pointer argument */
    GC_ERR_DIM = -2,       /* incompatible dimensions */
    GC_ERR_ALIAS = -3,     /* output aliases an input */
    GC_ERR_ALLOC = -4,     /* memory allocation failed */
    GC_ERR_SINGULAR = -5,  /* zero / negligible pivot */
    GC_ERR_NOT_SPD = -6,   /* matrix not symmetric positive definite */
    GC_ERR_IO = -7         /* file read error */
};

/* Access macro, no bounds checking (hot loops). */
#define MAT(M, i, j) ((M)->data[(size_t)(i) * (M)->cols + (size_t)(j)])

/* Allocation: zero-initialised. Returns NULL on failure or overflow. */
matrix_t *matrix_create(size_t rows, size_t cols);
void matrix_free(matrix_t *m);
matrix_t *matrix_clone(const matrix_t *src);
int matrix_copy(matrix_t *dst, const matrix_t *src);

/* Simple initialisers used by the tests. */
void matrix_set_identity(matrix_t *m);
void matrix_fill(matrix_t *m, double value);

/* Size in bytes of the payload (rows * cols * sizeof(double)). */
size_t matrix_bytes(const matrix_t *m);

void matrix_print(FILE *out, const matrix_t *m, const char *name);

/* Human-readable message for a GC_* error code. */
const char *gc_strerror(int code);

#endif /* GC_MATRIX_H */
