#!/usr/bin/env bash
# run_experiments.sh -- energy campaign: PowerJoular on each gcbench process.
#
# usage: scripts/run_experiments.sh [-c config/campaign.conf] [--resume DIR]
#                                   [--no-energy] [--allow-battery]
#
#  -c FILE         configuration (default config/campaign.conf)
#  --resume DIR    continue an interrupted campaign with its saved config (DIR/config.conf);
#                  jobs listed in DIR/done.txt are skipped
#  --no-energy     do not start PowerJoular (timing only, no sudo): tests the chain
#  --allow-battery do not refuse to run on battery (results flagged in env.txt)
#
# Run it from a terminal: it asks for the sudo password once (PowerJoular reads
# RAPL, which is root-only) and keeps the credentials alive during the campaign.
#
# Output (never overwritten: one directory per campaign):
#   results/measurements/campaign_<date>/
#     env.txt          machine, compiler, governor, AC state, config
#     jobs.txt         ordered job list;  done.txt  completed jobs (resume)
#     runs.csv         one gcbench line per run (window timestamps, iterations, metrics)
#     idle_start.csv, idle_end.csv          PowerJoular idle baselines (whole CPU)
#     pj/<job>.csv, pj/<job>.csv-<pid>      PowerJoular traces (CPU, process)
#     log.txt          progress log
set -euo pipefail
cd "$(dirname "$0")/.."

CONF=config/campaign.conf
RESUME=""
ENERGY=1
ALLOW_BATTERY=0
while [ $# -gt 0 ]; do
    case "$1" in
        -c) CONF=$2; shift 2 ;;
        --resume) RESUME=$2; shift 2 ;;
        --no-energy) ENERGY=0; shift ;;
        --allow-battery) ALLOW_BATTERY=1; shift ;;
        *) echo "unknown option $1" >&2; exit 2 ;;
    esac
done
# a resumed campaign always uses ITS OWN saved configuration (same jobs, same windows)
[ -n "$RESUME" ] && CONF=$RESUME/config.conf
# shellcheck source=/dev/null
source "$CONF"
BIN=build/gcbench
make -s "$BIN"

ac_online() { cat /sys/class/power_supply/A*/online 2>/dev/null | head -1 || echo "?"; }
if [ "$(ac_online)" != "1" ] && [ $ALLOW_BATTERY -eq 0 ] && [ $ENERGY -eq 1 ]; then
    echo "On battery (AC offline): plug the laptop in, or pass --allow-battery." >&2
    exit 1
fi

if [ -n "$RESUME" ]; then
    DIR=$RESUME
    [ -f "$DIR/jobs.txt" ] || { echo "$DIR is not a campaign directory" >&2; exit 1; }
else
    DIR=results/measurements/campaign_$(date +%Y%m%d-%H%M%S)
    [ $ENERGY -eq 0 ] && DIR=${DIR}_noenergy
    mkdir -p "$DIR/pj"
    cp "$CONF" "$DIR/config.conf"
    touch "$DIR/done.txt"
fi
LOG=$DIR/log.txt
log() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }

# ---------- environment ----------
{
    echo "date=$(date -Iseconds) resume=${RESUME:-no} energy=$ENERGY"
    echo "cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //')"
    echo "kernel=$(uname -r) gcc=$(gcc -dumpfullversion)"
    echo "governor=$(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null)"
    echo "no_turbo=$(cat /sys/devices/system/cpu/intel_pstate/no_turbo 2>/dev/null)"
    echo "AC_online=$(ac_online)"
    echo "powerjoular=$(command -v powerjoular || echo absent)"
} >> "$DIR/env.txt"

# ---------- job list (deterministic order) ----------
# job line: run|algo|method|n|eb|phase
# optional settings (defaults = full campaign): METHODS measured in the compute
# phase, CODEC_PHASES=0 to skip the compress/decompress phases
METHODS=${METHODS:-raw zfp sz}
CODEC_PHASES=${CODEC_PHASES:-1}
if [ ! -f "$DIR/jobs.txt" ]; then
    {
        for r in $(seq 1 "$RUNS"); do
            for n in $SIZES; do
                for a in $ALGOS; do
                    for m in $METHODS; do
                        e=$EB_MAIN; [ $m = raw ] && e=0
                        echo "$r|$a|$m|$n|$e|compute"
                    done
                    # compress / decompress: operand sets of gauss (TS) and matmul (TS+PSL)
                    if [ "$CODEC_PHASES" = 1 ] && { [ "$a" = matmul ] || [ "$a" = gauss ]; }; then
                        for m in zfp sz; do for ph in compress decompress; do
                            echo "$r|$a|$m|$n|$EB_MAIN|$ph"
                        done; done
                    fi
                done
            done
        done
        [ "$CODEC_PHASES" = 1 ] && for r in $(seq 1 "$RUNS_EXTRA"); do
            for e in $EB_EXTRA; do for n in $SIZES; do for a in $ALGOS; do
                [ "$a" = matmul ] || [ "$a" = gauss ] || continue
                for m in zfp sz; do for ph in compress decompress; do
                    echo "$r|$a|$m|$n|$e|$ph"
                done; done
            done; done; done
        done
    } > "$DIR/jobs.txt"
fi
TOTAL=$(wc -l < "$DIR/jobs.txt")
log "campaign $DIR: $TOTAL jobs, $(wc -l < "$DIR/done.txt") already done"

# ---------- sudo / PowerJoular helpers ----------
KEEPALIVE=""
cleanup() {
    [ -n "$KEEPALIVE" ] && kill "$KEEPALIVE" 2>/dev/null || true
    [ -n "${TMPD:-}" ] && rm -rf "$TMPD"
}
trap cleanup EXIT
TMPD=$(mktemp -d)

if [ $ENERGY -eq 1 ]; then
    command -v powerjoular >/dev/null || { echo "powerjoular not found" >&2; exit 1; }
    sudo -v   # asks the password once, in this terminal
    ( while true; do sudo -n true 2>/dev/null; sleep 30; done ) &
    KEEPALIVE=$!
fi

# start PowerJoular in background; prints the PID of the sudo wrapper
pj_start() { # $1 = output csv, $2 = optional pid to monitor
    if [ -n "${2:-}" ]; then
        sudo -n powerjoular -c -p "$2" -f "$1" </dev/null >/dev/null 2>&1 &
    else
        sudo -n powerjoular -c -f "$1" </dev/null >/dev/null 2>&1 &
    fi
    echo $!
}
pj_stop() { # $1 = pid of the sudo wrapper (sudo relays SIGINT to powerjoular)
    sudo -n kill -INT "$1" 2>/dev/null || true
    for _ in $(seq 1 50); do kill -0 "$1" 2>/dev/null || return 0; sleep 0.1; done
    sudo -n kill -KILL "$1" 2>/dev/null || true
}

idle_baseline() { # $1 = name
    [ $ENERGY -eq 1 ] || return 0
    [ -f "$DIR/$1.csv" ] && return 0
    log "idle baseline $1 (${IDLE}s)"
    local p; p=$(pj_start "$DIR/$1.csv")
    sleep "$IDLE"
    pj_stop "$p"
}

# ---------- one job ----------
run_job() { # job line
    local job=$1 r a m n e ph key
    IFS='|' read -r r a m n e ph <<< "$job"
    key="${a}_${m}_n${n}_eb${e}_${ph}_r${r}"
    local fifo=$TMPD/in_$key out=$TMPD/out_$key err=$TMPD/err_$key
    mkfifo "$fifo"
    local args=(--algo "$a" --method "$m" --n "$n" --phase "$ph" --duration "$DURATION"
                --field "$FIELD" --field2 "$FIELD2" --data "$DATA_DIR" --run-id "$key" --wait --hold 2)
    [ "$m" != raw ] && args+=(--eb "$e")
    "$BIN" "${args[@]}" < "$fifo" > "$out" 2> "$err" &
    local gpid=$!
    exec 3> "$fifo"                # keeps the fifo open; gcbench blocks on its read
    local i=0
    until grep -q '^READY' "$err" 2>/dev/null; do
        kill -0 "$gpid" 2>/dev/null || break
        i=$((i + 1)); [ $i -gt 600 ] && break   # setup timeout: 60 s
        sleep 0.1
    done
    local pj=""
    if [ $ENERGY -eq 1 ]; then
        pj=$(pj_start "$DIR/pj/$key.csv" "$gpid")
        sleep 2                    # PowerJoular start-up + first samples before the window
    fi
    echo go >&3
    exec 3>&-
    local rc=0
    wait "$gpid" || rc=$?
    if [ -n "$pj" ]; then sleep 1; pj_stop "$pj"; fi
    if [ $rc -ne 0 ] || [ ! -s "$out" ]; then
        log "FAILED $key (rc=$rc): $(tr '\n' ' ' < "$err")"
        rm -f "$fifo"
        return 1
    fi
    if [ ! -s "$DIR/runs.csv" ]; then
        echo "$("$BIN" --algo gauss --method raw --n 1 --phase quality --header \
                --data "$DATA_DIR" | head -1),gcbench_pid" > "$DIR/runs.csv"
    fi
    echo "$(cat "$out"),$gpid" >> "$DIR/runs.csv"
    echo "$job" >> "$DIR/done.txt"
    rm -f "$fifo" "$out" "$err"
}

idle_baseline idle_start
k=0
while IFS= read -r -u 4 job; do
    k=$((k + 1))
    grep -qxF "$job" "$DIR/done.txt" && continue
    log "[$k/$TOTAL] $job"
    run_job "$job" || true
    sleep "$SLEEP"
done 4< "$DIR/jobs.txt"
idle_baseline idle_end
log "campaign finished: $(wc -l < "$DIR/done.txt")/$TOTAL jobs done"
