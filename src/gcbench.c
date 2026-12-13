/*
 * gcbench.c -- single measurement program of the project.
 *
 * One process = one configuration (algo, method, n, error bound) and one
 * measured phase. The phase is executed in a loop during a fixed window
 * (>= --duration seconds), because PowerJoular samples once per second and a
 * single kernel call lasts from 0.1 ms to 0.5 s (method of powerjoular2.pdf:
 * benchmark loop, timestamps of start / end). Energy per iteration is then
 * E_window / iters, computed by the analysis scripts from the PowerJoular CSV.
 *
 * Phases (each iteration):
 *   compress    compress the operand block(s)               (zfp, sz)
 *   decompress  decompress them into preallocated matrices  (zfp, sz)
 *   compute     build the test matrix from the (decompressed) block(s) and
 *               run the kernel: identical code for raw / zfp / sz
 *   pipeline    compress + decompress + compute (end-to-end check)
 *   quality     no loop: only the numerical metrics are printed
 *
 * Operands: blocks B1 (field --field) and, for matmul, B2 (field --field2),
 * centred n x n blocks of the CESM-ATM 1800 x 3600 fields. What is compressed
 * is the SCIENTIFIC DATA (the SDRBench block), never the derived matrix:
 *   matmul    C = B1 * B2
 *   gauss     A = B + diag(sum_j |b_ij|)   (--matrix shifted, default)
 *             A = B                        (--matrix raw: quality table only)
 *   cholesky  A = (B+B^T)/2 + diag(sum_j |s_ij| + max|s_ij|)   (SPD)
 * x* = ones, b = A x* is always computed from the ORIGINAL block; the solve
 * uses A~ built from the decompressed block. Numerical metrics compare with
 * x* (solvers) or with C computed from the original blocks (matmul).
 *
 * Synchronisation with PowerJoular (--wait): after the (unmeasured) setup and
 * one warm-up iteration, the program prints "READY <pid>" on stderr and waits
 * for a line on stdin; the script starts `powerjoular -p <pid>` and then
 * releases it. Timestamps of the window (epoch, CLOCK_REALTIME) are written in
 * the CSV so that only the samples inside the window are integrated. With
 * --hold S the process then stays alive (sleeping) S seconds: PowerJoular -p
 * stops when the PID disappears and would otherwise lose the last sample.
 *
 * Output: one CSV line on stdout (header with --header). comp_max_err is the
 * max over the operands; err_over_eb = max_k (max error_k / eb_k) <= 1 is the
 * bound check (each operand has its own bound eb_abs, eb_abs2).
 */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include "cholesky.h"
#include "codec.h"
#include "gauss.h"
#include "matrix.h"
#include "measurement.h"
#include "multiplication.h"
#include "sdrbench.h"
#include "validation.h"

typedef enum { ALGO_MATMUL, ALGO_GAUSS, ALGO_CHOLESKY, ALGO_MATMUL_IKJ, ALGO_MATMUL_TILED } algo_t;
typedef enum { PH_COMPRESS, PH_DECOMPRESS, PH_COMPUTE, PH_PIPELINE, PH_QUALITY } phase_t;

static const char *ALGO_NAMES[] = {"matmul", "gauss", "cholesky", "matmul_ikj", "matmul_tiled"};
#define N_ALGOS 5

/* matmul = textbook (i,j,k) product; matmul_ikj / matmul_tiled = optimised
   variants of the same product (same operands, same flops). */
static int is_matmul(algo_t a)
{
    return a == ALGO_MATMUL || a == ALGO_MATMUL_IKJ || a == ALGO_MATMUL_TILED;
}
static const char *PHASE_NAMES[] = {"compress", "decompress", "compute", "pipeline", "quality"};

typedef struct {
    algo_t algo;
    codec_method_t method;
    phase_t phase;
    size_t n;
    double eb_rel;
    double duration;
    int raw_matrix; /* gauss --matrix raw */
    int wait;
    double hold; /* idle seconds after the window, before exiting */
    int header;
    const char *field, *field2, *data_dir, *run_id;
} options_t;

typedef struct {
    size_t nops;          /* 1 (gauss, cholesky) or 2 (matmul) operands */
    matrix_t *B[2];       /* original blocks */
    matrix_t *Bt[2];      /* decompressed blocks */
    codec_t cd[2];
    double eb_abs[2];
    matrix_t *A;          /* original test matrix (solvers) */
    matrix_t *At;         /* test matrix built from Bt (solvers) */
    matrix_t *W;          /* solver workspace */
    double *b, *x, *w;    /* rhs (from original A), solution, gauss workspace */
    matrix_t *C, *Ct;     /* matmul: reference product, product from Bt */
    int last_rc;
} ctx_t;

static void usage(const char *p)
{
    fprintf(stderr,
            "usage: %s --algo matmul|matmul_ikj|matmul_tiled|gauss|cholesky --method raw|zfp|sz --n N\n"
            "          [--eb REL=1e-4] [--phase compress|decompress|compute|pipeline|quality]\n"
            "          [--duration S=10] [--field TS] [--field2 PSL]\n"
            "          [--data data/extracted/1800x3600] [--matrix shifted|raw] [--wait]\n"
            "          [--header] [--run-id ID] [--hold S]\n",
            p);
}

static int parse_index(const char *s, const char *const *names, int count)
{
    for (int i = 0; i < count; i++)
        if (!strcmp(s, names[i]))
            return i;
    return -1;
}

static int parse_args(int argc, char **argv, options_t *o)
{
    *o = (options_t){.algo = ALGO_MATMUL, .method = CODEC_RAW, .phase = PH_COMPUTE,
                     .eb_rel = 1e-4, .duration = 10.0, .hold = 0.0, .field = "TS",
                     .field2 = "PSL", .data_dir = "data/extracted/1800x3600", .run_id = "-"};
    int have_algo = 0, have_method = 0;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        const char *v = i + 1 < argc ? argv[i + 1] : NULL;
        int k;
        if (!strcmp(a, "--wait")) { o->wait = 1; continue; }
        if (!strcmp(a, "--header")) { o->header = 1; continue; }
        if (!v) { fprintf(stderr, "missing value for %s\n", a); return -1; }
        i++;
        if (!strcmp(a, "--algo")) {
            if ((k = parse_index(v, ALGO_NAMES, N_ALGOS)) < 0) return -1;
            o->algo = (algo_t)k; have_algo = 1;
        } else if (!strcmp(a, "--method")) {
            if (codec_parse(v, &o->method) != GC_OK) return -1;
            have_method = 1;
        } else if (!strcmp(a, "--phase")) {
            if ((k = parse_index(v, PHASE_NAMES, 5)) < 0) return -1;
            o->phase = (phase_t)k;
        } else if (!strcmp(a, "--n")) {
            o->n = (size_t)strtoul(v, NULL, 10);
        } else if (!strcmp(a, "--eb")) {
            o->eb_rel = strtod(v, NULL);
        } else if (!strcmp(a, "--hold")) {
            o->hold = strtod(v, NULL);
        } else if (!strcmp(a, "--duration")) {
            o->duration = strtod(v, NULL);
        } else if (!strcmp(a, "--field")) {
            o->field = v;
        } else if (!strcmp(a, "--field2")) {
            o->field2 = v;
        } else if (!strcmp(a, "--data")) {
            o->data_dir = v;
        } else if (!strcmp(a, "--run-id")) {
            o->run_id = v;
        } else if (!strcmp(a, "--matrix")) {
            if (!strcmp(v, "raw")) o->raw_matrix = 1;
            else if (!strcmp(v, "shifted")) o->raw_matrix = 0;
            else return -1;
        } else {
            fprintf(stderr, "unknown option %s\n", a);
            return -1;
        }
    }
    if (!have_algo || !have_method || o->n < 1 || o->n > SDR_CESM_NY) return -1;
    if (o->method != CODEC_RAW && !(o->eb_rel > 0.0)) return -1;
    if (o->raw_matrix && o->algo != ALGO_GAUSS) {
        fprintf(stderr, "--matrix raw only applies to gauss\n");
        return -1;
    }
    if (o->method == CODEC_RAW && (o->phase == PH_COMPRESS || o->phase == PH_DECOMPRESS)) {
        fprintf(stderr, "raw method has no compress/decompress phase\n");
        return -1;
    }
    return 0;
}

/* Builds the solver matrix from a block (shifted, raw copy or SPD). */
static int build_matrix(const options_t *o, const matrix_t *B, matrix_t *A)
{
    if (o->algo == ALGO_CHOLESKY)
        return build_spd(B, A);
    if (o->raw_matrix)
        return matrix_copy(A, B);
    return build_shifted(B, A);
}

/* ---- the measured operations ------------------------------------------- */

static int do_compress(ctx_t *c)
{
    for (size_t k = 0; k < c->nops; k++) {
        int rc = codec_compress(&c->cd[k], c->B[k]);
        if (rc != GC_OK)
            return rc;
    }
    return GC_OK;
}

static int do_decompress(ctx_t *c)
{
    for (size_t k = 0; k < c->nops; k++) {
        int rc = codec_decompress(&c->cd[k], c->Bt[k]);
        if (rc != GC_OK)
            return rc;
    }
    return GC_OK;
}

static int do_compute(const options_t *o, ctx_t *c)
{
    int rc;
    switch (o->algo) {
    case ALGO_MATMUL:
        return matmul_naive(c->Bt[0], c->Bt[1], c->Ct);
    case ALGO_MATMUL_IKJ:
        return matmul_ikj(c->Bt[0], c->Bt[1], c->Ct);
    case ALGO_MATMUL_TILED:
        return matmul_tiled(c->Bt[0], c->Bt[1], c->Ct);
    case ALGO_GAUSS:
        if ((rc = build_matrix(o, c->Bt[0], c->At)) != GC_OK)
            return rc;
        return gauss_solve_ws(c->At, c->b, c->x, c->W, c->w, NULL);
    case ALGO_CHOLESKY:
        if ((rc = build_matrix(o, c->Bt[0], c->At)) != GC_OK)
            return rc;
        return cholesky_solve_ws(c->At, c->b, c->x, c->W, NULL);
    }
    return GC_ERR_DIM;
}

static int do_phase(const options_t *o, ctx_t *c)
{
    int rc = GC_OK;
    switch (o->phase) {
    case PH_COMPRESS: return do_compress(c);
    case PH_DECOMPRESS: return do_decompress(c);
    case PH_COMPUTE: return do_compute(o, c);
    case PH_PIPELINE:
        if ((rc = do_compress(c)) != GC_OK || (rc = do_decompress(c)) != GC_OK)
            return rc;
        return do_compute(o, c);
    case PH_QUALITY: return GC_OK;
    }
    return GC_ERR_DIM;
}

/* ---- setup -------------------------------------------------------------- */

static int setup(const options_t *o, ctx_t *c)
{
    const size_t n = o->n;
    size_t i0, j0;
    char path[1024];
    c->nops = is_matmul(o->algo) ? 2 : 1;
    sdr_centre_block(SDR_CESM_NY, SDR_CESM_NX, n, &i0, &j0);
    for (size_t k = 0; k < c->nops; k++) {
        const char *f = k == 0 ? o->field : o->field2;
        snprintf(path, sizeof path, "%s/%s_1_1800_3600.f32", o->data_dir, f);
        c->B[k] = matrix_create(n, n);
        c->Bt[k] = matrix_create(n, n);
        if (!c->B[k] || !c->Bt[k])
            return GC_ERR_ALLOC;
        int rc = sdr_read_block(path, SDR_CESM_NY, SDR_CESM_NX, i0, j0, c->B[k]);
        if (rc != GC_OK) {
            fprintf(stderr, "cannot read %s: %s\n", path, gc_strerror(rc));
            return rc;
        }
        double mn, mx;
        matrix_range(c->B[k], &mn, &mx);
        c->eb_abs[k] = o->method == CODEC_RAW ? 0.0 : o->eb_rel * (mx - mn);
        if (o->method != CODEC_RAW && !(c->eb_abs[k] > 0.0)) {
            fprintf(stderr, "constant block: relative bound undefined\n");
            return GC_ERR_DIM;
        }
        if ((rc = codec_init(&c->cd[k], o->method, n, n, c->eb_abs[k])) != GC_OK)
            return rc;
    }
    if (is_matmul(o->algo)) {
        c->C = matrix_create(n, n);
        c->Ct = matrix_create(n, n);
        if (!c->C || !c->Ct)
            return GC_ERR_ALLOC;
        matmul_naive(c->B[0], c->B[1], c->C); /* reference from original data */
    } else {
        c->A = matrix_create(n, n);
        c->At = matrix_create(n, n);
        c->W = matrix_create(n, n);
        c->b = malloc(n * sizeof *c->b);
        c->x = malloc(n * sizeof *c->x);
        c->w = malloc(n * sizeof *c->w);
        double *ones = malloc(n * sizeof *ones);
        if (!c->A || !c->At || !c->W || !c->b || !c->x || !c->w || !ones) {
            free(ones);
            return GC_ERR_ALLOC;
        }
        for (size_t i = 0; i < n; i++)
            ones[i] = 1.0;
        int rc = build_matrix(o, c->B[0], c->A);
        if (rc == GC_OK)
            rc = matvec(c->A, ones, c->b); /* b = A x*, ORIGINAL matrix */
        free(ones);
        if (rc != GC_OK)
            return rc;
    }
    /* one compression + decompression so that every phase has valid inputs */
    int rc = do_compress(c);
    if (rc == GC_OK)
        rc = do_decompress(c);
    return rc;
}

static void teardown(ctx_t *c)
{
    for (size_t k = 0; k < 2; k++) {
        matrix_free(c->B[k]);
        matrix_free(c->Bt[k]);
        if (k < c->nops)
            codec_free(&c->cd[k]);
    }
    matrix_free(c->A);
    matrix_free(c->At);
    matrix_free(c->W);
    matrix_free(c->C);
    matrix_free(c->Ct);
    free(c->b);
    free(c->x);
    free(c->w);
}

static double epoch_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static double phase_flops(const options_t *o)
{
    if (o->phase != PH_COMPUTE && o->phase != PH_PIPELINE)
        return 0.0;
    switch (o->algo) {
    case ALGO_MATMUL:
    case ALGO_MATMUL_IKJ:
    case ALGO_MATMUL_TILED: return matmul_flops(o->n, o->n, o->n);
    case ALGO_GAUSS: return gauss_flops(o->n);
    case ALGO_CHOLESKY: return cholesky_flops(o->n);
    }
    return 0.0;
}

int main(int argc, char **argv)
{
    options_t o;
    if (parse_args(argc, argv, &o) != 0) {
        usage(argv[0]);
        return 2;
    }
    if (o.header)
        puts("run_id,algo,method,matrix,field,field2,n,eb_rel,eb_abs,phase,iters,"
             "t_start_epoch,t_end_epoch,elapsed_s,t_iter_s,flops_iter,orig_bytes,comp_bytes,"
             "ratio,bitrate,comp_max_err,comp_rmse,res_err_inf,res_rel_l2,backward_err,eb_abs2,"
             "err_over_eb,status");

    ctx_t c;
    memset(&c, 0, sizeof c);
    int rc = setup(&o, &c);
    if (rc != GC_OK) {
        fprintf(stderr, "setup failed: %s\n", gc_strerror(rc));
        teardown(&c);
        return 1;
    }

    /* ---- numerical quality (outside any measured window) ---- */
    double comp_max = 0, comp_rmse_sq = 0, err_over_eb = 0; /* max_k maxerr_k / eb_k */
    size_t orig_bytes = 0, comp_bytes = 0;
    for (size_t k = 0; k < c.nops; k++) {
        error_stats_t e = compare_matrices(c.B[k], c.Bt[k]);
        if (e.max_abs > comp_max || isnan(e.max_abs))
            comp_max = e.max_abs;
        comp_rmse_sq += e.rmse * e.rmse / (double)c.nops;
        if (c.eb_abs[k] > 0.0 && e.max_abs / c.eb_abs[k] > err_over_eb)
            err_over_eb = e.max_abs / c.eb_abs[k];
        orig_bytes += o.n * o.n * sizeof(double);
        comp_bytes += c.cd[k].size;
    }
    int qrc = do_compute(&o, &c);
    double res_inf = NAN, res_l2 = NAN, bwd = NAN;
    if (qrc == GC_OK) {
        if (is_matmul(o.algo)) {
            error_stats_t e = compare_matrices(c.C, c.Ct);
            res_inf = e.max_abs;
            res_l2 = e.rel_l2;
        } else {
            double *ones = malloc(o.n * sizeof *ones);
            for (size_t i = 0; i < o.n; i++)
                ones[i] = 1.0;
            error_stats_t e = compare_arrays(ones, c.x, o.n);
            res_inf = e.max_abs;
            res_l2 = e.rel_l2;
            bwd = relative_residual(c.At, c.x, c.b, NULL); /* stability on the solved system */
            free(ones);
        }
    }

    /* ---- measured window ---- */
    size_t iters = 0;
    double t0 = 0, t1 = 0, e0 = 0, e1 = 0;
    if (o.phase != PH_QUALITY && qrc == GC_OK) {
        rc = do_phase(&o, &c); /* warm-up, not measured */
        if (o.wait) {
            fprintf(stderr, "READY %ld\n", (long)getpid());
            fflush(stderr);
            char line[64];
            if (!fgets(line, sizeof line, stdin) && errno) {
                perror("stdin");
                teardown(&c);
                return 1;
            }
        }
        e0 = epoch_now();
        t0 = gc_now();
        do {
            rc = do_phase(&o, &c);
            iters++;
            t1 = gc_now();
        } while (rc == GC_OK && t1 - t0 < o.duration);
        e1 = epoch_now();
    }
    if (rc == GC_OK)
        rc = qrc;
    const double el = t1 - t0;
    printf("%s,%s,%s,%s,%s,%s,%zu,%.3g,%.9g,%s,%zu,%.3f,%.3f,%.6f,%.9g,%.9g,%zu,%zu,"
           "%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.9g,%.6g,%s\n",
           o.run_id, ALGO_NAMES[o.algo], codec_name(o.method),
           o.algo == ALGO_CHOLESKY ? "spd" : is_matmul(o.algo) ? "block"
                                             : (o.raw_matrix ? "raw" : "shifted"),
           o.field, is_matmul(o.algo) ? o.field2 : "", o.n,
           o.method == CODEC_RAW ? 0.0 : o.eb_rel, c.eb_abs[0], PHASE_NAMES[o.phase], iters,
           e0, e1, el, iters ? el / (double)iters : 0.0, phase_flops(&o), orig_bytes, comp_bytes,
           comp_bytes ? (double)orig_bytes / (double)comp_bytes : 0.0,
           8.0 * (double)comp_bytes / (double)(c.nops * o.n * o.n), comp_max,
           sqrt(comp_rmse_sq), res_inf, res_l2, bwd, c.eb_abs[1], err_over_eb,
           rc == GC_OK ? "ok" : rc == GC_ERR_SINGULAR ? "singular"
                              : rc == GC_ERR_NOT_SPD ? "not_spd" : "error");
    fflush(stdout);
    /* PowerJoular -p stops as soon as the monitored PID disappears, which loses
       the sample covering the end of the window: stay alive, idle, for --hold s. */
    if (o.hold > 0.0) {
        struct timespec ts = {(time_t)o.hold, (long)((o.hold - (double)(time_t)o.hold) * 1e9)};
        while (nanosleep(&ts, &ts) != 0 && errno == EINTR) {
        }
    }
    teardown(&c);
    return rc == GC_OK ? 0 : 3;
}
