#!/usr/bin/env python3
"""make_plots.py -- figures and LaTeX tables of an energy campaign.

usage: python3 scripts/make_plots.py results/measurements/campaign_<date> [quality.csv]

Reads energy_runs.csv / energy_summary.csv (scripts/analyze_energy.py) and the
latest results/csv/quality_*.csv. Writes PDF figures to report/figures/ and
LaTeX tables to report/tables/. Every plotted value is a measured value; the
only derived quantity is the total energy of a method (sum of its measured
phases), stated in the captions.

Energy used: E_net = RAPL package energy in the window minus the idle baseline,
per iteration (scripts/analyze_energy.py). Error bars: standard deviation over runs.

Total energy of one "use" of a kernel with a method:
  raw      : compute
  zfp / sz : compress + decompress + compute
The compress / decompress phases of gauss and cholesky are the same operation
(same TS block): cholesky uses the gauss measurements (operand set "gauss").
The compute phase is measured at EB_MAIN only: its code does not depend on the
error bound, so the totals at the other bounds reuse it (stated in the caption).
"""
import csv
import glob
import math
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "report/figures"
TAB = ROOT / "report/tables"

# Categorical slots 1-3 of the validated reference palette (all-pairs safe),
# + a distinct marker per method (identity never carried by colour alone).
METHODS = ["raw", "zfp", "sz"]
COLOR = {"raw": "#257de0", "zfp": "#f47230", "sz": "#00b894"}
MARKER = {"raw": "o", "zfp": "s", "sz": "^"}
LABEL = {"raw": "brut", "zfp": "zfp", "sz": "SZ3"}
ALGOS = ["matmul", "gauss", "cholesky"]
ALGO_LABEL = {"matmul": "Produit", "gauss": "Gauss", "cholesky": "Cholesky"}
# algorithms as entities (energy per flop): slots 6-8, adjacent-validated
ALGO_COLOR = {"matmul": "#008a17", "gauss": "#6a4ce2", "cholesky": "#ec4647"}
ALGO_MARKER = {"matmul": "D", "gauss": "o", "cholesky": "v"}
PHASE_COLOR = {"compress": "#9c9c9c", "decompress": "#c8c8c8"}  # neutral: phases are not series identities
TEXT, GRID = "#191919", "#e5e5e5"
EB_MAIN = "0.0001"
EBTEX = {"0.01": r"$10^{-2}$", "0.0001": r"$10^{-4}$", "1e-06": r"$10^{-6}$"}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.edgecolor": "#9c9c9c",
    "axes.labelcolor": TEXT, "xtick.color": "#666666", "ytick.color": "#666666",
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "lines.markersize": 5, "legend.frameon": False, "savefig.bbox": "tight",
    "pdf.fonttype": 42,
})


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def norm_eb(e):
    return str(float(e)) if float(e) not in (0.01, 0.0001, 1e-06) else {0.01: "0.01", 0.0001: "0.0001", 1e-06: "1e-06"}[float(e)]


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    camp = Path(sys.argv[1]).resolve()
    qpath = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(sorted(glob.glob(str(ROOT / "results/csv/quality_*.csv")))[-1])
    FIG.mkdir(parents=True, exist_ok=True)
    TAB.mkdir(parents=True, exist_ok=True)
    # runs excluded by analyze_energy.py (other process, frequency cap) are left out,
    # as in energy_summary.csv
    runs = [r for r in load(camp / "energy_runs.csv") if r.get("excluded", "0") == "0"]
    summ = load(camp / "energy_summary.csv")
    quality = load(qpath)

    # S[(algo, method, n, eb, phase)] = summary row ; R[...] = list of per-run E_net_iter
    S, R = {}, defaultdict(list)
    for s in summ:
        S[(s["algo"], s["method"], int(s["n"]), norm_eb(s["eb_rel"]), s["phase"])] = s
    for r in runs:
        R[(r["algo"], r["method"], int(r["n"]), norm_eb(r["eb_rel"]), r["phase"])].append(float(r["E_net_iter_J"]))
    sizes = sorted({k[2] for k in S})

    def ph(algo, method, n, eb, phase):
        """(mean, std, runs) of E_net per iteration, or None."""
        op = "matmul" if algo == "matmul" else "gauss"  # operand set of the codec phases
        a = algo if phase == "compute" else op
        s = S.get((a, method, n, "0" if method == "raw" else eb, phase))
        if s is None and method == "raw":
            s = S.get((a, method, n, "0.0", phase))
        if s is None:
            return None
        return float(s["E_net_iter_J_mean"]), float(s["E_net_iter_J_std"]), int(s["runs"])

    def total(algo, method, n, eb):
        """mean and std (independent phases: variances add) of one use; None if incomplete."""
        parts = ["compute"] if method == "raw" else ["compress", "decompress", "compute"]
        vals = []
        for p in parts:
            v = ph(algo, method, n, EB_MAIN if p == "compute" else eb, p)
            if v is None:
                return None
            vals.append(v)
        return sum(v[0] for v in vals), math.sqrt(sum(v[1] ** 2 for v in vals)), vals

    def axes_row(title_y):
        fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), constrained_layout=True)
        for ax, a in zip(axs, ALGOS):
            ax.set_title(ALGO_LABEL[a], color=TEXT)
            ax.set_xscale("log", base=2)
            ax.set_xticks(sizes, [str(n) for n in sizes])
            ax.set_xlabel("$n$")
        axs[0].set_ylabel(title_y)
        return fig, axs

    # ---- Fig 1: compute phase vs n ------------------------------------------------
    fig, axs = axes_row("énergie nette / calcul (J)")
    for ax, a in zip(axs, ALGOS):
        ax.set_yscale("log")
        for m in METHODS:
            pts = [(n, ph(a, m, n, EB_MAIN, "compute")) for n in sizes]
            pts = [(n, v) for n, v in pts if v]
            if pts:
                ax.errorbar([n for n, _ in pts], [v[0] for _, v in pts], yerr=[v[1] for _, v in pts],
                            color=COLOR[m], marker=MARKER[m], label=LABEL[m], capsize=2,
                            markeredgecolor="white", markeredgewidth=0.8)
    axs[0].legend(loc="upper left")
    fig.savefig(FIG / "energy_compute_vs_n.pdf")
    plt.close(fig)

    # ---- Fig 2: total energy of one use vs n (r = EB_MAIN) ---------------------------
    fig, axs = axes_row("énergie nette totale (J)")
    for ax, a in zip(axs, ALGOS):
        ax.set_yscale("log")
        for m in METHODS:
            pts = [(n, total(a, m, n, EB_MAIN)) for n in sizes]
            pts = [(n, v) for n, v in pts if v]
            if pts:
                ax.errorbar([n for n, _ in pts], [v[0] for _, v in pts], yerr=[v[1] for _, v in pts],
                            color=COLOR[m], marker=MARKER[m], label=LABEL[m], capsize=2,
                            markeredgecolor="white", markeredgewidth=0.8)
    axs[0].legend(loc="upper left")
    fig.savefig(FIG / "energy_total_vs_n.pdf")
    plt.close(fig)

    # ---- Fig 3: overhead of compression relative to raw, stacked by phase ------------
    fig, axs = axes_row("énergie / énergie brute")
    width = 0.36
    for ax, a in zip(axs, ALGOS):
        ax.set_xscale("linear")
        xs = list(range(len(sizes)))
        ax.set_xticks(xs, [str(n) for n in sizes])
        for j, m in enumerate(("zfp", "sz")):
            for i, n in enumerate(sizes):
                t, raw = total(a, m, n, EB_MAIN), total(a, "raw", n, EB_MAIN)
                if not t or not raw:
                    continue
                base = raw[0]
                comp, dec, cpt = (v[0] / base for v in t[2])
                x = i + (j - 0.5) * (width + 0.04)
                ax.bar(x, cpt, width, color=COLOR[m], edgecolor="white", linewidth=1)
                ax.bar(x, dec, width, bottom=cpt, color=PHASE_COLOR["decompress"], edgecolor="white", linewidth=1)
                ax.bar(x, comp, width, bottom=cpt + dec, color=PHASE_COLOR["compress"], edgecolor="white", linewidth=1)
        ax.axhline(1.0, color=COLOR["raw"], linewidth=1.2, linestyle="--")
        ax.grid(axis="x", visible=False)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig.legend(handles=[Patch(color=COLOR["zfp"], label="calcul (zfp, gauche)"),
                           Patch(color=COLOR["sz"], label="calcul (SZ3, droite)"),
                           Patch(color=PHASE_COLOR["decompress"], label="décompression"),
                           Patch(color=PHASE_COLOR["compress"], label="compression"),
                           Line2D([], [], color=COLOR["raw"], linestyle="--", label="brut = 1")],
               loc="outside upper center", ncol=5, fontsize=7)
    fig.savefig(FIG / "energy_breakdown_relative.pdf")
    plt.close(fig)

    # ---- Fig 4: energy per flop (compute phase, raw) ---------------------------------
    fig, ax = plt.subplots(figsize=(3.6, 2.6), constrained_layout=True)
    flops = {}
    for r in runs:
        if r["phase"] == "compute" and r["method"] == "raw" and r["E_net_per_flop_J"]:
            flops.setdefault((r["algo"], int(r["n"])), []).append(float(r["E_net_per_flop_J"]))
    for a in ALGOS:
        pts = sorted((n, v) for (aa, n), v in flops.items() if aa == a)
        if not pts:
            continue
        mean = [sum(v) / len(v) for _, v in pts]
        sd = [(sum((x - mu) ** 2 for x in v) / (len(v) - 1)) ** 0.5 if len(v) > 1 else 0 for (_, v), mu in zip(pts, mean)]
        ax.errorbar([n for n, _ in pts], [x * 1e9 for x in mean], yerr=[x * 1e9 for x in sd], color=ALGO_COLOR[a],
                    marker=ALGO_MARKER[a], label=ALGO_LABEL[a], capsize=2, markeredgecolor="white", markeredgewidth=0.8)
    ax.set_xscale("log", base=2)
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.set_xlabel("$n$")
    ax.set_ylabel("nJ par opération flottante")
    ax.set_ylim(bottom=0)
    ax.legend()
    fig.savefig(FIG / "energy_per_flop.pdf")
    plt.close(fig)

    # ---- Fig 5: distributions over runs (histograms), compute phase, largest n ------
    nmax = max(sizes)
    fig, axs = plt.subplots(3, 3, figsize=(7.2, 5.2), constrained_layout=True)
    for i, a in enumerate(ALGOS):
        for j, m in enumerate(METHODS):
            ax = axs[i][j]
            v = R.get((a, m, nmax, "0" if m == "raw" else EB_MAIN, "compute")) or \
                R.get((a, m, nmax, "0.0", "compute"), [])
            if v:
                ax.hist(v, bins=min(8, max(3, len(v) // 2)), color=COLOR[m], edgecolor="white", linewidth=1)
                mu = sum(v) / len(v)
                ax.axvline(mu, color=TEXT, linewidth=1)
                ax.set_title(f"{ALGO_LABEL[a]} -- {LABEL[m]} ({len(v)} runs)", color=TEXT)
            ax.grid(axis="x", visible=False)
            if i == 2:
                ax.set_xlabel("énergie nette / calcul (J)")
            if j == 0:
                ax.set_ylabel("runs")
    fig.savefig(FIG / ("energy_hist_n%d.pdf" % nmax))
    plt.close(fig)

    # ---- Fig 6: trade-off energy vs numerical error (largest n, all bounds) ----------
    Q = {(q["algo"], q["method"], int(q["n"]), norm_eb(q["eb_rel"]) if q["method"] != "raw" else "0"): q
         for q in quality if q["run_id"] == "quality"}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), constrained_layout=True)
    for ax, a in zip(axs, ALGOS):
        ax.set_title(ALGO_LABEL[a], color=TEXT)
        raw = total(a, "raw", nmax, EB_MAIN)
        for m in ("zfp", "sz"):
            xs, ys, labs = [], [], []
            for eb in ("0.01", "0.0001", "1e-06"):
                t, q = total(a, m, nmax, eb), Q.get((a, m, nmax, eb))
                if not t or not q or not raw:
                    continue
                err = float(q["res_rel_l2"] if a == "matmul" else q["res_err_inf"])
                xs.append(max(err, 1e-17))
                ys.append(t[0] / raw[0])
                labs.append(EBTEX[eb])
            ax.plot(xs, ys, color=COLOR[m], marker=MARKER[m], label=LABEL[m], markeredgecolor="white",
                    markeredgewidth=0.8)
            for x, y, l in zip(xs, ys, labs):
                ax.annotate(l, (x, y), textcoords="offset points", xytext=(4, 3), fontsize=7, color="#666666")
        ax.axhline(1.0, color=COLOR["raw"], linewidth=1.2, linestyle="--", label="brut")
        ax.set_xscale("log")
        ax.set_xlabel(r"$\|\widetilde{C}-C\|_F/\|C\|_F$" if a == "matmul" else r"$\|x-x^\star\|_\infty$")
    axs[0].set_ylabel("énergie / énergie brute")
    axs[0].legend(loc="center left")
    fig.savefig(FIG / ("tradeoff_n%d.pdf" % nmax))
    plt.close(fig)

    # ---- Fig 7: execution time and numerical error vs n (r = EB_MAIN) -----------------
    def time_total(algo, method, n):
        """mean and std (variances add) of the measured time of one use; None if incomplete."""
        op = "matmul" if algo == "matmul" else "gauss"
        mu, var = 0.0, 0.0
        for p in (["compute"] if method == "raw" else ["compress", "decompress", "compute"]):
            a = algo if p == "compute" else op
            s = S.get((a, method, n, "0" if method == "raw" else EB_MAIN, p)) or \
                S.get((a, method, n, "0.0", p))
            if s is None:
                return None
            mu += float(s["t_iter_s_mean"])
            var += float(s["t_iter_s_std"] or 0) ** 2
        return mu, math.sqrt(var)

    fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.8), constrained_layout=True)
    for j, a in enumerate(ALGOS):
        top, bot = axs[0][j], axs[1][j]
        top.set_title(ALGO_LABEL[a], color=TEXT)
        for m in METHODS:
            pts = [(n, time_total(a, m, n)) for n in sizes]
            pts = [(n, v) for n, v in pts if v]
            if pts:
                top.errorbar([n for n, _ in pts], [v[0] for _, v in pts], yerr=[v[1] for _, v in pts],
                             color=COLOR[m], marker=MARKER[m], label=LABEL[m], capsize=2,
                             markeredgecolor="white", markeredgewidth=0.8)
            # matmul raw is exact (error 0): no point on a log axis
            qs = [(n, Q.get((a, m, n, "0" if m == "raw" else EB_MAIN))) for n in sizes]
            qs = [(n, float(q["res_rel_l2"] if a == "matmul" else q["res_err_inf"])) for n, q in qs if q]
            qs = [(n, e) for n, e in qs if e > 0]
            if qs:
                bot.plot([n for n, _ in qs], [e for _, e in qs], color=COLOR[m], marker=MARKER[m],
                         label=LABEL[m], markeredgecolor="white", markeredgewidth=0.8)
        for ax in (top, bot):
            ax.set_xscale("log", base=2)
            ax.set_yscale("log")
            ax.set_xticks(sizes, [str(n) for n in sizes])
        bot.set_xlabel("$n$")
        bot.set_ylabel(r"$\|\widetilde{C}-C\|_F/\|C\|_F$" if a == "matmul" else r"$\|x-x^\star\|_\infty$")
    axs[0][0].set_ylabel("temps d'une utilisation (s)")
    axs[0][0].legend(loc="upper left")
    axs[1][1].legend(loc="center right")
    fig.savefig(FIG / "time_quality_vs_n.pdf")
    plt.close(fig)

    # ---- Table: mean +- std of energy and time per phase ----------------------------
    def fmt(m, s):
        return r"\num{%.3g} $\pm$ \num{%.2g}" % (m, s)

    L = [f"% generated by scripts/make_plots.py from {camp.relative_to(ROOT)} -- do not edit",
         r"\begin{tabular}{llrcccc}", r"\toprule",
         r"noyau & méthode & $n$ & compression (J) & décompression (J) & calcul (J) & temps total (s) \\",
         r"\midrule"]
    for a in ALGOS:
        for n in sizes:
            for m in METHODS:
                cells = []
                for p in ("compress", "decompress", "compute"):
                    v = None if (m == "raw" and p != "compute") else ph(a, m, n, EB_MAIN, p)
                    cells.append("--" if v is None else fmt(v[0], v[1]))
                tt = 0.0
                ok = True
                for p in (["compute"] if m == "raw" else ["compress", "decompress", "compute"]):
                    op = "matmul" if a == "matmul" else "gauss"
                    s = S.get((a if p == "compute" else op, m, n, "0" if m == "raw" else EB_MAIN, p)) or \
                        S.get((a if p == "compute" else op, m, n, "0.0", p))
                    if s is None:
                        ok = False
                        break
                    tt += float(s["t_iter_s_mean"])
                L.append(f"{ALGO_LABEL[a]} & {LABEL[m]} & {n} & " + " & ".join(cells)
                         + (r" & \num{%.3g} \\" % tt if ok else r" & -- \\"))
            L.append(r"\addlinespace")
    L[-1] = r"\bottomrule"
    L.append(r"\end{tabular}")
    (TAB / "energy_summary.tex").write_text("\n".join(L) + "\n")
    print("figures ->", FIG.relative_to(ROOT), "; table ->", (TAB / "energy_summary.tex").relative_to(ROOT))


if __name__ == "__main__":
    main()
