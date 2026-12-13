/* test_common.h -- minimal assertion helpers + deterministic RNG for tests. */
#ifndef GC_TEST_COMMON_H
#define GC_TEST_COMMON_H

#include <math.h>
#include <stdint.h>
#include <stdio.h>

static int g_checks __attribute__((unused)) = 0;
static int g_failures __attribute__((unused)) = 0;

#define CHECK(cond, ...)                                                   \
    do {                                                                   \
        g_checks++;                                                        \
        if (!(cond)) {                                                     \
            g_failures++;                                                  \
            fprintf(stderr, "  FAIL %s:%d: ", __FILE__, __LINE__);         \
            fprintf(stderr, __VA_ARGS__);                                  \
            fputc('\n', stderr);                                           \
        }                                                                  \
    } while (0)

#define TEST_SUMMARY(name)                                                 \
    (printf("[%s] %d checks, %d failures -> %s\n", (name), g_checks,       \
            g_failures, g_failures ? "FAILED" : "PASSED"),                 \
     g_failures ? 1 : 0)

/* SplitMix64: small, deterministic, reproducible across platforms. */
static uint64_t g_rng = 0x9E3779B97F4A7C15ULL;
static inline uint64_t rng_next(void)
{
    uint64_t z = (g_rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
/* Uniform double in [-1, 1). */
static inline double rng_uniform(void)
{
    return (double)(rng_next() >> 11) * 0x1.0p-52 - 1.0;
}
/* Small integer in [-k, k] (exactly representable, exact products/sums). */
static inline double rng_int(int k)
{
    return (double)((int)(rng_next() % (uint64_t)(2 * k + 1)) - k);
}

#endif
