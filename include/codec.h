/*
 * codec.h -- uniform wrapper around the two lossy compressors (C APIs).
 *
 *   zfp 1.0.1 (system libzfp): fixed-accuracy mode, 2D field (nx = cols, the
 *       fastest dimension; ny = rows), exactly the calls of the course TD
 *       (zfp_field_2d, zfp_stream_set_accuracy, zfp_stream_maximum_size,
 *       stream_open, zfp_compress / zfp_decompress after zfp_stream_rewind).
 *   SZ3 3.4.0 (third_party/install, C API sz3c.h): SZ_compress_args in ABS
 *       mode, r2 = rows, r1 = cols (r1 = fastest), SZ_decompress.
 *
 * Both compressors receive the same ABSOLUTE error bound eb_abs, so that
 * |x_i - x~_i| <= eb_abs is the common contract (zfp's "tolerance" and SZ's
 * ABS bound). The experiments set eb_abs = r * (max - min) of the block.
 *
 * Memory policy (part of what is measured, documented in the report):
 *   zfp: the output buffer is allocated once (zfp_stream_maximum_size) at
 *        codec_init and reused; decompression writes directly into the caller
 *        matrix.
 *   SZ3: the C API allocates a new buffer at every compression and every
 *        decompression; codec_decompress copies the result into the caller
 *        matrix and frees it (one extra n^2 copy, unavoidable with this API).
 */
#ifndef GC_CODEC_H
#define GC_CODEC_H

#include <stddef.h>

#include "matrix.h"

typedef enum { CODEC_RAW = 0, CODEC_ZFP = 1, CODEC_SZ = 2 } codec_method_t;

typedef struct {
    codec_method_t method;
    size_t rows, cols;
    double eb_abs;
    unsigned char *buf; /* compressed bytes (zfp: owned buffer; sz: from SZ3) */
    size_t capacity;    /* zfp: allocated size */
    size_t size;        /* bytes of the last compressed stream */
    void *zfp_stream;   /* zfp_stream*  (zfp only) */
    void *zfp_field;    /* zfp_field*   (zfp only) */
    void *bitstream;    /* bitstream*   (zfp only) */
} codec_t;

const char *codec_name(codec_method_t m);
int codec_parse(const char *s, codec_method_t *m); /* "raw" | "zfp" | "sz" */

/* RAW: no-op codec (compress = copy into buf, decompress = copy back). */
int codec_init(codec_t *c, codec_method_t m, size_t rows, size_t cols, double eb_abs);
int codec_compress(codec_t *c, const matrix_t *in);
int codec_decompress(codec_t *c, matrix_t *out);
void codec_free(codec_t *c);

/* Compression ratio (original double bytes / compressed bytes) and bit rate (bits/value). */
double codec_ratio(const codec_t *c);
double codec_bitrate(const codec_t *c);

#endif /* GC_CODEC_H */
