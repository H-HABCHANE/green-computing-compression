/*
 * measurement.h -- wall-clock timing.
 *
 * Uses CLOCK_MONOTONIC (not affected by NTP / date changes).
 * Energy is NOT measured here: it is measured externally by PowerJoular
 * on the process (see scripts/run_experiments.sh, step 13).
 */
#ifndef GC_MEASUREMENT_H
#define GC_MEASUREMENT_H

/* Seconds elapsed since an arbitrary fixed origin (monotonic clock). */
double gc_now(void);

/* Resolution of the monotonic clock, in seconds. */
double gc_clock_resolution(void);

#endif /* GC_MEASUREMENT_H */
