/* codec.c -- zfp / SZ3 wrappers (see codec.h). */
#include "codec.h"

#include <stdlib.h>
#include <string.h>
#include <zfp.h>

#include "SZ3c/sz3c.h"

const char *codec_name(codec_method_t m)
{
    switch (m) {
    case CODEC_RAW: return "raw";
    case CODEC_ZFP: return "zfp";
    case CODEC_SZ: return "sz";
    }
    return "?";
}

int codec_parse(const char *s, codec_method_t *m)
{
    if (!s || !m)
        return GC_ERR_NULL;
    if (!strcmp(s, "raw")) *m = CODEC_RAW;
    else if (!strcmp(s, "zfp")) *m = CODEC_ZFP;
    else if (!strcmp(s, "sz")) *m = CODEC_SZ;
    else return GC_ERR_DIM;
    return GC_OK;
}

int codec_init(codec_t *c, codec_method_t m, size_t rows, size_t cols, double eb_abs)
{
    if (!c)
        return GC_ERR_NULL;
    memset(c, 0, sizeof *c);
    c->method = m;
    c->rows = rows;
    c->cols = cols;
    c->eb_abs = eb_abs;
    if (rows == 0 || cols == 0)
        return GC_ERR_DIM;
    if (m != CODEC_RAW && !(eb_abs > 0.0))
        return GC_ERR_DIM;

    switch (m) {
    case CODEC_RAW:
        c->capacity = rows * cols * sizeof(double);
        c->buf = malloc(c->capacity);
        return c->buf ? GC_OK : GC_ERR_ALLOC;
    case CODEC_ZFP: {
        /* field pointer is set at each call (compress: input, decompress: output) */
        zfp_field *field = zfp_field_2d(NULL, zfp_type_double, cols, rows);
        zfp_stream *zfp = zfp_stream_open(NULL);
        if (!field || !zfp) {
            zfp_field_free(field);
            zfp_stream_close(zfp);
            return GC_ERR_ALLOC;
        }
        zfp_stream_set_accuracy(zfp, eb_abs);
        c->capacity = zfp_stream_maximum_size(zfp, field);
        c->buf = malloc(c->capacity);
        bitstream *bs = c->buf ? stream_open(c->buf, c->capacity) : NULL;
        if (!bs) {
            free(c->buf);
            c->buf = NULL;
            zfp_field_free(field);
            zfp_stream_close(zfp);
            return GC_ERR_ALLOC;
        }
        zfp_stream_set_bit_stream(zfp, bs);
        c->zfp_stream = zfp;
        c->zfp_field = field;
        c->bitstream = bs;
        return GC_OK;
    }
    case CODEC_SZ:
        return GC_OK; /* SZ3 allocates its own buffers */
    }
    return GC_ERR_DIM;
}

static int same_shape(const codec_t *c, const matrix_t *m)
{
    return m && m->data && m->rows == c->rows && m->cols == c->cols;
}

int codec_compress(codec_t *c, const matrix_t *in)
{
    if (!c)
        return GC_ERR_NULL;
    if (!same_shape(c, in))
        return GC_ERR_DIM;
    switch (c->method) {
    case CODEC_RAW:
        memcpy(c->buf, in->data, c->capacity);
        c->size = c->capacity;
        return GC_OK;
    case CODEC_ZFP: {
        zfp_stream *zfp = c->zfp_stream;
        zfp_field_set_pointer(c->zfp_field, in->data); /* read only by zfp_compress */
        zfp_stream_rewind(zfp);
        size_t sz = zfp_compress(zfp, c->zfp_field);
        if (sz == 0)
            return GC_ERR_IO;
        c->size = sz;
        return GC_OK;
    }
    case CODEC_SZ: {
        if (c->buf) { /* previous stream */
            free_buf(c->buf);
            c->buf = NULL;
        }
        size_t out = 0;
        /* SZ3's C API takes a non-const pointer but does not modify the input */
        c->buf = SZ_compress_args(SZ_DOUBLE, in->data, &out, ABS, c->eb_abs, 0.0, 0.0, 0, 0, 0,
                                  c->rows, c->cols);
        if (!c->buf || out == 0)
            return GC_ERR_IO;
        c->size = out;
        return GC_OK;
    }
    }
    return GC_ERR_DIM;
}

int codec_decompress(codec_t *c, matrix_t *out)
{
    if (!c)
        return GC_ERR_NULL;
    if (!same_shape(c, out))
        return GC_ERR_DIM;
    if (!c->buf || c->size == 0)
        return GC_ERR_IO; /* nothing compressed yet */
    switch (c->method) {
    case CODEC_RAW:
        memcpy(out->data, c->buf, c->size);
        return GC_OK;
    case CODEC_ZFP: {
        zfp_stream *zfp = c->zfp_stream;
        zfp_field_set_pointer(c->zfp_field, out->data);
        zfp_stream_rewind(zfp);
        return zfp_decompress(zfp, c->zfp_field) ? GC_OK : GC_ERR_IO;
    }
    case CODEC_SZ: {
        double *d = SZ_decompress(SZ_DOUBLE, c->buf, c->size, 0, 0, 0, c->rows, c->cols);
        if (!d)
            return GC_ERR_IO;
        memcpy(out->data, d, c->rows * c->cols * sizeof(double));
        free_buf(d);
        return GC_OK;
    }
    }
    return GC_ERR_DIM;
}

void codec_free(codec_t *c)
{
    if (!c)
        return;
    switch (c->method) {
    case CODEC_RAW:
        free(c->buf);
        break;
    case CODEC_ZFP:
        if (c->bitstream)
            stream_close(c->bitstream);
        if (c->zfp_stream)
            zfp_stream_close(c->zfp_stream);
        if (c->zfp_field)
            zfp_field_free(c->zfp_field);
        free(c->buf);
        break;
    case CODEC_SZ:
        if (c->buf)
            free_buf(c->buf);
        break;
    }
    memset(c, 0, sizeof *c);
}

double codec_ratio(const codec_t *c)
{
    return c->size ? (double)(c->rows * c->cols * sizeof(double)) / (double)c->size : 0.0;
}

double codec_bitrate(const codec_t *c)
{
    return 8.0 * (double)c->size / (double)(c->rows * c->cols);
}
