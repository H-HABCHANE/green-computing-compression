#!/usr/bin/env python3
"""analyze_energy.py -- energy of every run of a campaign from the PowerJoular traces.

usage: python3 scripts/analyze_energy.py results/measurements/campaign_<date>

Inputs (written by scripts/run_experiments.sh, never modified here):
  runs.csv                  one gcbench line per run (window epoch timestamps, iterations)
  pj/<run_id>.csv           PowerJoular, whole CPU:  Date, CPU Utilization, Total Power, CPU Power, GPU Power
  pj/<run_id>.csv-<pid>.csv PowerJoular, process:    Date, CPU Utilization, CPU Power
  idle_start.csv, idle_end.csv   idle baselines (whole CPU)
  env.txt                   'date=' line gives the UTC offset of the PowerJoular local timestamps

Method. PowerJoular writes one sample per second; sample k (time t_k) is the
average power over the interval (t_{k-1}, t_k] (RAPL energy difference / 1 s).
The energy in the gcbench window [t0, t1] is
        E = sum_k  P_k * | (t_{k-1}, t_k]  inter  [t0, t1] |
i.e. E = P x t (course 3) restricted exactly to the measured window. For the
first sample, t_{k-1} = t_k - 1 s.
  E_cpu      whole-package CPU energy in the window (RAPL)
  E_net      E_cpu - P_idle x (t1 - t0): energy above the idle baseline (Lab 1)
  E_proc     PowerJoular's process attribution (CPU power x process CPU share)
Per iteration: divided by the number of iterations of the window.

Perturbation check. The machine is not isolated: another process may run during
a window. foreign_util = (mean total CPU utilisation) - (mean utilisation of the
gcbench process) over the window. A run with foreign_util > FOREIGN_MAX is kept in
energy_runs.csv with perturbed=1 but left out of energy_summary.csv
(energy_summary_all.csv keeps every run, for comparison). Likewise an idle file
whose mean utilisation exceeds IDLE_UTIL_MAX is not used for the baseline.
A run whose time per iteration is more than SLOW_MAX away from the median of its
configuration ran in another processor state (frequency cap) and is flagged
slow=1. excluded = perturbed or slow; energy_summary.csv uses excluded == 0.

Outputs (in the campaign directory, recomputed each time, raw data untouched):
  energy_runs.csv     one line per run
  energy_summary.csv  mean, standard deviation, count per configuration
"""
import csv
import re
import statistics as st
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

DATE_RE = re.compile(r"(\d+)-(\d+)-(\d+) (\d+):(\d+):(\d+)(?:\.(\d+))?")


def campaign_tz(d: Path):
    """UTC offset of the machine during the campaign, from env.txt (date=...+01:00)."""
    for line in (d / "env.txt").read_text().splitlines():
        m = re.search(r"date=\S+([+-])(\d\d):(\d\d)", line)
        if m:
            sign = 1 if m.group(1) == "+" else -1
            return timezone(sign * timedelta(hours=int(m.group(2)), minutes=int(m.group(3))))
    raise SystemExit("no date= line with a UTC offset in env.txt")


def parse_ts(s, tz):
    m = DATE_RE.fullmatch(s.strip())
    if not m:
        raise ValueError(f"unexpected PowerJoular date {s!r}")
    y, mo, d, h, mi, se, frac = m.groups()
    us = int((frac or "0").ljust(6, "0")[:6])
    return datetime(int(y), int(mo), int(d), int(h), int(mi), int(se), us, tzinfo=tz).timestamp()


def to_power(s):
    """PowerJoular may write 'NaN************' (process share 0/0 when the CPU is idle)."""
    s = s.strip()
    return float("nan") if s.lower().startswith("nan") else float(s)


def read_trace(path, tz, col):
    """[(t, power)] sorted by time; col = name of the power column. NaN kept as NaN."""
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return sorted((parse_ts(r["Date"], tz), to_power(r[col])) for r in rows)


def integrate(trace, t0, t1):
    """Energy (J) of a piecewise-constant power trace over [t0, t1], and covered time."""
    e = cov = 0.0
    prev = None
    for t, p in trace:
        a = (t - 1.0) if prev is None else prev
        lo, hi = max(a, t0), min(t, t1)
        if hi > lo and p == p:  # a NaN sample is skipped: it lowers the coverage
            e += p * (hi - lo)
            cov += hi - lo
        prev = t
    return e, cov


FOREIGN_MAX = 0.05    # max CPU share used by other processes during a window
IDLE_UTIL_MAX = 0.10  # max mean CPU utilisation of an idle baseline file
SLOW_MAX = 0.25       # max relative deviation of t_iter from the configuration median


def mean_util(trace, t0, t1):
    """Mean of the utilisation samples whose interval ends inside (t0, t1]."""
    v = [u for t, u in trace if t0 < t <= t1 and u == u]
    return st.mean(v) if v else float("nan")


def idle_power(d, tz):
    vals = []
    for name in ("idle_start.csv", "idle_end.csv"):
        p = d / name
        if not p.exists():
            continue
        w = [x for _, x in read_trace(p, tz, "CPU Power") if x == x]
        u = [x for _, x in read_trace(p, tz, "CPU Utilization") if x == x]
        mu = st.mean(u) if u else float("nan")
        used = mu <= IDLE_UTIL_MAX
        print(f"idle {name}: {st.mean(w):.3f} W, mean utilisation {100 * mu:.1f}% "
              f"-> {'used' if used else 'NOT used (machine not idle)'}")
        if used:
            vals += w
    if not vals:
        raise SystemExit("no usable idle baseline in the campaign directory")
    return st.mean(vals), (st.stdev(vals) if len(vals) > 1 else 0.0), len(vals)


def summarise(rows, path):
    keys = ("algo", "method", "n", "eb_rel", "phase")
    groups = {}
    for o in rows:
        groups.setdefault(tuple(o[k] for k in keys), []).append(o)
    metrics = ("t_iter_s", "P_cpu_W", "E_cpu_iter_J", "E_net_iter_J", "E_proc_iter_J")
    summ = []
    for k, g in sorted(groups.items()):
        s = dict(zip(keys, k))
        s["runs"] = len(g)
        for m in metrics:
            v = [x[m] for x in g]
            s[m + "_mean"] = st.mean(v)
            s[m + "_std"] = st.stdev(v) if len(v) > 1 else 0.0
        summ.append(s)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0]))
        w.writeheader()
        w.writerows(summ)
    return summ


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    d = Path(sys.argv[1])
    tz = campaign_tz(d)
    p_idle, p_idle_sd, n_idle = idle_power(d, tz)
    print(f"idle baseline: {p_idle:.3f} +- {p_idle_sd:.3f} W ({n_idle} samples)")

    runs = list(csv.DictReader(open(d / "runs.csv")))
    out, problems = [], []
    for r in runs:
        rid, pid = r["run_id"], r["gcbench_pid"]
        t0, t1 = float(r["t_start_epoch"]), float(r["t_end_epoch"])
        dt, iters = t1 - t0, int(r["iters"])
        f_cpu, f_proc = d / "pj" / f"{rid}.csv", d / "pj" / f"{rid}.csv-{pid}.csv"
        if not f_cpu.exists() or not f_proc.exists():
            problems.append(f"{rid}: trace missing")
            continue
        cpu = read_trace(f_cpu, tz, "CPU Power")
        proc = read_trace(f_proc, tz, "CPU Power")
        e_cpu, cov = integrate(cpu, t0, t1)
        e_proc, cov_p = integrate(proc, t0, t1)
        coverage = cov / dt if dt > 0 else 0.0
        cov_proc = cov_p / dt if dt > 0 else 0.0
        if min(coverage, cov_proc) < 0.98:  # PowerJoular did not cover the whole window
            problems.append(f"{rid}: window covered at {100 * coverage:.1f}% (CPU), "
                            f"{100 * cov_proc:.1f}% (process) only")
        e_net = e_cpu - p_idle * dt
        foreign = (mean_util(read_trace(f_cpu, tz, "CPU Utilization"), t0, t1)
                   - mean_util(read_trace(f_proc, tz, "CPU Utilization"), t0, t1))
        flops = float(r["flops_iter"])
        out.append({
            "algo": r["algo"], "method": r["method"], "n": int(r["n"]), "eb_rel": r["eb_rel"],
            "phase": r["phase"], "run_id": rid, "iters": iters, "window_s": round(dt, 4),
            "coverage": round(coverage, 4), "coverage_proc": round(cov_proc, 4), "t_iter_s": float(r["t_iter_s"]),
            "P_cpu_W": e_cpu / dt, "E_cpu_J": e_cpu, "E_net_J": e_net, "E_proc_J": e_proc,
            "E_cpu_iter_J": e_cpu / iters, "E_net_iter_J": e_net / iters,
            "E_proc_iter_J": e_proc / iters,
            "E_net_per_flop_J": (e_net / iters / flops) if flops > 0 else "",
            "ratio": r["ratio"], "res_err_inf": r["res_err_inf"], "res_rel_l2": r["res_rel_l2"],
            "status": r["status"], "t_start_epoch": t0,
            "foreign_util": round(foreign, 4), "perturbed": int(not foreign <= FOREIGN_MAX),
        })
    if not out:
        raise SystemExit("no analysable run")

    by_cfg = {}
    for o in out:
        by_cfg.setdefault((o["algo"], o["method"], o["n"], o["eb_rel"], o["phase"]), []).append(o)
    for g in by_cfg.values():
        med = st.median(o["t_iter_s"] for o in g)
        for o in g:
            o["slow"] = int(abs(o["t_iter_s"] / med - 1) > SLOW_MAX)
            o["excluded"] = int(o["perturbed"] or o["slow"])
    with open(d / "energy_runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    n_pert = sum(o["perturbed"] for o in out)
    summ = summarise(out, d / "energy_summary_all.csv")
    summarise([o for o in out if not o["excluded"]], d / "energy_summary.csv")
    print(f"{len(out)} runs analysed, {len(summ)} configurations")
    print(f"  perturbed (foreign CPU > {100 * FOREIGN_MAX:.0f}%): {n_pert}")
    for o in out:
        if o["slow"]:
            print(f"  slow (t_iter > {100 * SLOW_MAX:.0f}% from median): {o['run_id']}")
    print(f"  excluded from energy_summary.csv: {sum(o['excluded'] for o in out)}")
    for p in problems:
        print("WARNING", p)


if __name__ == "__main__":
    main()
