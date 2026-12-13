#!/usr/bin/env bash
# run_quality.sh -- numerical-quality sweep (no energy measurement, no sudo).
# Every (algo, method, n, error bound) plus the raw-block Gauss table decided on
# 2026-12-13. Deterministic: the same inputs always give the same numbers.
# Output: results/csv/quality_<date>.csv (never overwritten).
set -euo pipefail
cd "$(dirname "$0")/.."
make -s build/gcbench
OUT=results/csv/quality_$(date +%Y%m%d-%H%M%S).csv
B=build/gcbench
first=1
q() { # args...
    if [ $first -eq 1 ]; then "$B" "$@" --phase quality --header; first=0
    else "$B" "$@" --phase quality; fi
}
{
    for n in 64 128 256 512; do
        for a in matmul gauss cholesky; do
            q --algo "$a" --method raw --n "$n" --run-id quality
            for m in zfp sz; do for e in 1e-2 1e-4 1e-6; do
                q --algo "$a" --method "$m" --n "$n" --eb "$e" --run-id quality
            done; done
        done
        # complementary table: raw (ill-conditioned) blocks, Gauss only
        q --algo gauss --method raw --n "$n" --matrix raw --run-id quality_rawblock
        for m in zfp sz; do for e in 1e-2 1e-4 1e-6; do
            q --algo gauss --method "$m" --n "$n" --eb "$e" --matrix raw --run-id quality_rawblock || true
        done; done
    done
} > "$OUT"
echo "$OUT: $(($(wc -l < "$OUT") - 1)) configurations"
