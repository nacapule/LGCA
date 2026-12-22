"""Generate publication-quality summary figures for Option A Tasks 1, 2, and 3."""
import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

STUDY = Path(__file__).resolve().parents[1]
DATA = STUDY / "data"
FIGS = STUDY / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 160,
})


def fig1_global_order():
    rows = []
    with (DATA / "global_order_late_summary.csv").open() as f:
        for r in csv.DictReader(f):
            rows.append({k: (float(v) if k not in ("regime",) else v) for k, v in r.items()})

    ts = json.loads((DATA / "global_order_timeseries.json").read_text())

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.2))

    # Panel A: Late Global P vs alpha across L
    ax = axes[0, 0]
    Ls = [60, 90, 120, 180, 240, 360, 480, 720]
    cmap = plt.cm.viridis(np.linspace(0.15, 0.92, len(Ls)))
    for c, L in zip(cmap, Ls):
        sub = sorted([r for r in rows if int(r["L"]) == L], key=lambda x: x["alpha"])
        if not sub:
            continue
        ax.plot([r["alpha"] for r in sub], [r["P_mean"] for r in sub],
                marker="o", ms=4.5, lw=1.7, color=c, label=f"L={L}")
    ax.set_xlabel(r"Normalization exponent $\alpha$")
    ax.set_ylabel("Late global polar order $P$")
    ax.set_title("A. Global polar order $P$ vs $\\alpha$ (last quarter of run)")
    ax.set_ylim(-0.02, 1.04)
    ax.legend(ncol=2, fontsize=8, frameon=False, loc="upper left")

    # Panel B: Late Global Q vs alpha across L (revealing antiparallel Q >> P peak!)
    ax = axes[0, 1]
    for c, L in zip(cmap, Ls):
        sub = sorted([r for r in rows if int(r["L"]) == L], key=lambda x: x["alpha"])
        if not sub:
            continue
        ax.plot([r["alpha"] for r in sub], [r["Q_mean"] for r in sub],
                marker="s", ms=4.2, lw=1.7, color=c, label=f"L={L}")
    ax.axhline(0.5, ls="--", lw=1.0, color="#888", label="2-ch bisector $Q=0.5$")
    ax.set_xlabel(r"Normalization exponent $\alpha$")
    ax.set_ylabel("Late global nematic order $Q$")
    ax.set_title("B. Global nematic $Q$ vs $\\alpha$ (antiparallel axis-lock at $\\alpha\\approx 0.85$–$0.88$)")
    ax.set_ylim(-0.02, 1.04)
    ax.legend(ncol=2, fontsize=8, frameon=False, loc="upper left")

    # Panel C: Phase diagram in (P, ln A - S) plane for individual late seeds
    ax = axes[1, 0]
    all_rows = []
    with (DATA / "global_order_all.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            all_rows.append(r)
    side_jobs = {r["job"] for r in all_rows if r["source"] == "side-a0.8"}
    by_job = defaultdict(list)
    for r in all_rows:
        if r["source"] == "size" and r["job"] in side_jobs:
            continue
        by_job[r["job"]].append(r)

    pts_a, pts_P, pts_Q, pts_E = [], [], [], []
    for job, tr in by_job.items():
        tr.sort(key=lambda x: int(x["t"]))
        T = int(tr[-1]["t"])
        late = [r for r in tr if int(r["t"]) > 0.75 * T]
        pts_a.append(float(tr[0]["alpha"]))
        pts_P.append(np.mean([float(r["P"]) for r in late]))
        pts_Q.append(np.mean([float(r["Q"]) for r in late]))
        pts_E.append(np.mean([float(r["lnA_minus_S"]) for r in late]))

    sc = ax.scatter(pts_P, pts_E, c=pts_a, cmap="plasma", s=20, alpha=0.82, edgecolors="none")
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label(r"$\alpha$")
    ax.axhline(0.2334, ls=":", lw=1.2, color="#2a78d6", label="Poisson(2.4): $\\ln A - S = 0.233$")
    ax.axvline(math.sqrt(3) / 2, ls="--", lw=1.0, color="#666", label="2-ch bisector $P = \\sqrt{3}/2$")
    ax.annotate("43 homogeneous\n1-channel flocks", xy=(0.95, 0.26), xytext=(0.58, 0.9),
                arrowprops=dict(arrowstyle="->", color="#2a78d6", lw=1.1),
                fontsize=8.5, color="#1b5ea8", fontweight="bold")
    ax.annotate("Antiparallel lanes\n($Q \\approx 0.9$–$1.0$, low $P$)", xy=(0.18, 6.2), xytext=(0.25, 7.6),
                arrowprops=dict(arrowstyle="->", color="#9a2b2b", lw=1.0),
                fontsize=8.5, color="#8a2020")
    ax.set_xlabel("Late global polar order $P$")
    ax.set_ylabel(r"Late spatial concentration $\ln A - S$")
    ax.set_title("C. All 481 runs in the $(P,\\; \\ln A - S)$ plane")
    ax.set_xlim(-0.02, 1.03)
    ax.legend(fontsize=8, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="lower left", bbox_to_anchor=(0.01, 0.06))

    # Panel D: The angle-snap -> dissolution transition at alpha=1.0, L=90 (all 5 seeds)
    ax = axes[1, 1]
    e_a1_90 = next(e for e in ts if abs(e["alpha"] - 1.0) < 1e-9 and e["L"] == 90)
    steps = np.array(e_a1_90["steps"])
    mask = steps >= 1000
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
    for si, seed in enumerate(e_a1_90["seeds"]):
        ax.plot(steps[mask] / 1e3, np.array(e_a1_90["P_seeds"][si])[mask],
                color=colors[si], lw=1.5, label=f"seed {seed} ($P$)")
        ax.plot(steps[mask] / 1e3, np.array(e_a1_90["lnA_S_seeds"][si])[mask],
                color=colors[si], lw=1.2, ls="--", alpha=0.8)
    ax.axhline(0.2334, ls=":", lw=1.0, color="#444")
    ax.set_xscale("log")
    ax.set_xlabel("Time step $t$ (thousands)")
    ax.set_ylabel("Solid: global $P$   |   Dashed: $\\ln A - S$")
    ax.set_title("D. $\\alpha = 1,\\; L = 90$: bisector ($P\\approx 0.81$) $\\to$ 1-ch flock ($P\\approx 0.94$)")
    ax.set_ylim(0.1, 1.45)
    ax.legend(fontsize=7.5, frameon=False, ncol=2, loc="upper right")

    fig.tight_layout()
    out = FIGS / "fig1_global_order_PQ.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def fig2_occupancy_detachment():
    slices_raw = []
    with gzip.open(DATA / "occupancy_slices.jsonl.gz", "rt") as f:
        for line in f:
            slices_raw.append(json.loads(line))
    side_jobs = {s["job"] for s in slices_raw if s["source"] == "side-a0.8"}
    slices = [s for s in slices_raw if not (s["source"] == "size" and s["job"] in side_jobs)]
    by_set = defaultdict(list)
    for s in slices:
        by_set[(float(s["alpha"]), int(s["L"]), int(s["t"]))].append(s)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.2))

    # Helper to compute log-binned site P(n) and mass-weighted M(n)
    def pooled_curves(a, L, t):
        grp = by_set.get((a, L, t), [])
        if not grp:
            return None
        A_tot = L * L * len(grp)
        N_tot = sum(s["N"] for s in grp)
        hist = defaultdict(int)
        for s in grp:
            for n, cnt in s["hist"]:
                hist[n] += cnt
        # Exact for n = 0..15, then geometric bins above 15
        xs, ps, ms = [], [], []
        for n in range(16):
            xs.append(n)
            ps.append(hist.get(n, 0) / A_tot)
            ms.append(n * hist.get(n, 0) / N_tot)
        # Geometric bins from 16 upward
        lo = 16
        while lo <= max(hist):
            hi = max(lo + 1, int(round(lo * 1.35)))
            cnt = sum(c for n, c in hist.items() if lo <= n < hi)
            mass = sum(n * c for n, c in hist.items() if lo <= n < hi)
            width = hi - lo
            if cnt > 0:
                xs.append(math.sqrt(lo * (hi - 1)))
                ps.append((cnt / A_tot) / width)
                ms.append((mass / N_tot) / math.log(hi / lo))  # density per ln(n)
            lo = hi
        return np.array(xs), np.array(ps), np.array(ms), hist, A_tot, N_tot

    # Reference Poisson(2.4) / Binomial(N, 1/A)
    n_ref = np.arange(0, 16)
    p_pois = np.array([2.4 ** n * math.exp(-2.4) / math.factorial(n) for n in n_ref])

    # Panel A: Dissolving to Poisson(2.4) at alpha=1.0, L=90 (site P(n,t) linear/log)
    ax = axes[0, 0]
    times_a = [0, 1000, 80000, 320000, 1280000]
    cols_a = ["#999999", "#e66101", "#fdb863", "#5e3c99", "#1b7837"]
    for t, col in zip(times_a, cols_a):
        res = pooled_curves(1.0, 90, t)
        if not res: continue
        _, _, _, hist, A_tot, _ = res
        ns = np.arange(0, 22)
        ys = np.array([hist.get(int(n), 0) / A_tot for n in ns])
        m = ys > 0
        lbl = f"t={t//1000}k" if t >= 1000 else "t=0 (Binom(6,0.4))"
        ax.plot(ns[m], ys[m], marker="o", ms=3.5, lw=1.5, color=col, label=lbl)
    ax.plot(n_ref, p_pois, "k--", lw=1.8, label="Poisson(2.4) / Binom$(N,1/L^2)$")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 1.0)
    ax.set_xlim(-0.3, 21)
    ax.set_xlabel("Site occupancy $n$")
    ax.set_ylabel("Site probability $P(n, t)$")
    ax.set_title("A. $\\alpha = 1,\\; L = 90$: early clustering relaxes onto Poisson(2.4)")
    ax.legend(fontsize=8, frameon=False)

    # Panel B: Escaping condensate peak in P(n,t) (log-log site PDF) at alpha=0.88, L=480
    ax = axes[0, 1]
    times_b = [1000, 10000, 80000, 320000, 1280000]
    cols_b = plt.cm.plasma(np.linspace(0.15, 0.85, len(times_b)))
    for t, col in zip(times_b, cols_b):
        res = pooled_curves(0.88, 480, t)
        if not res: continue
        xs, ps, _, _, _, _ = res
        m = (xs >= 1) & (ps > 0)
        ax.plot(xs[m], ps[m], marker=".", ms=3.5, lw=1.5, color=col, label=f"t={t//1000}k")
    ax.plot(n_ref[1:], p_pois[1:], "k--", lw=1.5, label="Poisson(2.4)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-10, 0.5)
    ax.set_xlabel("Site occupancy $n$ (log scale)")
    ax.set_ylabel("Site PDF $P(n, t)$ (log scale)")
    ax.set_title("B. $\\alpha = 0.88,\\; L = 480$: condensate tail detaches & escapes past $5\\times 10^4$")
    ax.legend(fontsize=8, frameon=False)

    # Panel C: Mass-weighted occupancy density dM/d(ln n) showing the escaping peak clearly!
    ax = axes[1, 0]
    for (a, L, t_list, style_lbl) in [
        (0.88, 480, [1000, 10000, 80000, 320000, 1280000], r"$\alpha=0.88, L=480$"),
    ]:
        log_edges = np.geomspace(1, 100000, 36)
        centers = np.sqrt(log_edges[:-1] * log_edges[1:])
        dln = np.log(log_edges[1:] / log_edges[:-1])
        for t, col in zip(t_list, cols_b):
            grp = by_set.get((a, L, t), [])
            if not grp: continue
            N_tot = sum(s["N"] for s in grp)
            mass_b = np.zeros(len(centers))
            for s in grp:
                for n, cnt in s["hist"]:
                    if n >= 1:
                        idx = np.searchsorted(log_edges, n, side="right") - 1
                        if 0 <= idx < len(centers):
                            mass_b[idx] += n * cnt
            y = (mass_b / N_tot) / dln
            ax.plot(centers, y, lw=1.9, color=col, label=f"t={t//1000}k")
    # Also overlay Poisson(2.4) mass-weighted curve
    n_p = np.arange(1, 20)
    m_p = np.array([(n * (2.4 ** n * math.exp(-2.4) / math.factorial(n)) / 2.4) for n in n_p])
    ax.plot(n_p, m_p * n_p, "k--", lw=1.4, label="Poisson(2.4) $n^2 P(n)/\\rho$")
    ax.set_xscale("log")
    ax.set_xlabel("Site occupancy $n$ (log scale)")
    ax.set_ylabel("Particle mass density per $\\ln n$")
    ax.set_title("C. Mass-weighted $n$ ($\\alpha=0.88, L=480$): bimodal escape")
    ax.legend(fontsize=8, frameon=True, facecolor="white", framealpha=0.9, edgecolor="none", loc="upper center")

    # Panel D: Companion check — Mass-weighted median n AND top island mass fraction across alpha (L=90)
    ax = axes[1, 1]
    t_grid = [1000, 2000, 5000, 10000, 20000, 40000, 80000, 160000, 320000, 640000, 1000000, 1280000, 2560000]
    cases_d = [
        (0.5, 90, "#7f7f7f", "--", r"$\alpha=0.5, L=90$ (frozen)"),
        (0.8, 90, "#1f77b4", "-", r"$\alpha=0.8, L=90$ (escaping to 2.56M)"),
        (0.85, 90, "#d62728", "-", r"$\alpha=0.85, L=90$ (escaping)"),
        (0.88, 480, "#9467bd", "-", r"$\alpha=0.88, L=480$ (giant escape)"),
        (0.94, 240, "#ff7f0e", "-.", r"$\alpha=0.94, L=240$ (stationary broad)"),
        (1.0, 90, "#2ca02c", ":", r"$\alpha=1.0, L=90$ (dissolves to Poisson)"),
    ]
    for a, L, col, ls, lbl in cases_d:
        ts_ok, meds = [], []
        for t in t_grid:
            grp = by_set.get((a, L, t))
            if not grp: continue
            pooled = defaultdict(int)
            N_tot = 0
            for s in grp:
                N_tot += s["N"]
                for n, cnt in s["hist"]:
                    if n > 0: pooled[n] += cnt
            cum = 0
            med = 1
            for n in sorted(pooled):
                cum += n * pooled[n]
                if cum >= N_tot / 2:
                    med = n
                    break
            ts_ok.append(t / 1e3)
            meds.append(med)
        ax.plot(ts_ok, meds, color=col, ls=ls, lw=1.9, marker="o", ms=3.5, label=lbl)
    ax.axhline(3.0, color="#333", ls=":", lw=1.0, alpha=0.6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Time step $t$ (thousands)")
    ax.set_ylabel("Mass-weighted median occupancy $n_{\\mathrm{med}}(t)$")
    ax.set_title("D. Four occupancy fates: frozen, escaping, broad, dissolving")
    ax.legend(fontsize=7.8, frameon=False, loc="upper left")

    fig.tight_layout()
    out = FIGS / "fig2_occupancy_detachment.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def fig3_targeted_gnf():
    d = json.loads((DATA / "gnf_results.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.2))

    # Panel A: Delta N_corr(l) vs <N_l> on homogeneous flocks + controls
    ax = axes[0, 0]
    picks = [
        (1.0, 90, "#1f77b4", "o", r"$\alpha=1.0, L=90$ (homog flock, 5 seeds)"),
        (0.96, 90, "#2ca02c", "s", r"$\alpha=0.96, L=90$ (homog flock, 4 seeds)"),
        (0.88, 60, "#ff7f0e", "^", r"$\alpha=0.88, L=60$ (homog flock, 5 seeds)"),
        (0.85, 60, "#d62728", "D", r"$\alpha=0.85, L=60$ (homog flock, 2 seeds)"),
    ]
    for a, L, col, mk, lbl in picks:
        s = next(x for x in d["settings"] if abs(x["alpha"] - a) < 1e-9 and x["L"] == L)
        ls = np.array(s["l"])
        m = ls <= L // 3
        ax.plot(np.array(s["N_l"])[m], np.array(s["dN_corr"])[m],
                color=col, marker=mk, ms=3.5, lw=1.6, label=f"{lbl}: $a={s['a_corr_L4_mean']:.3f}$")
    # Clustered negative control (clearly labeled dashed)
    ctrl_cl = next(c for c in d["controls"] if c["id"] == "clustered_a1_L240")
    ls = np.array(ctrl_cl["l"])
    m = ls <= 60
    ax.plot(np.array(ctrl_cl["N_l"])[m], np.array(ctrl_cl["dN_corr"])[m],
            color="#888888", ls="--", lw=1.4, label=f"Clustered control ($\\alpha=1, L=240$): $a={ctrl_cl['a_corr_L4']:.2f}$")
    # Reference slope 0.5 and 1.0 lines
    nx = np.geomspace(2.4, 2000, 50)
    ax.plot(nx, np.sqrt(nx), "k:", lw=1.3, label="Poisson slope $a = 0.50$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Mean subbox particle count $\langle N_\ell \rangle = \rho \ell^2$")
    ax.set_ylabel(r"Conservation-corrected $\Delta N_{\mathrm{corr}}(\ell)$")
    ax.set_title("A. Targeted GNF on screened homogeneous flocks (vs clustered control)")
    ax.legend(fontsize=7.6, frameon=False, loc="upper left")

    # Panel B: Scaled variance Fano_corr(l) = Var_corr(N_l) / <N_l> — exposes plateau vs divergence!
    ax = axes[0, 1]
    for a, L, col, mk, lbl in picks:
        s = next(x for x in d["settings"] if abs(x["alpha"] - a) < 1e-9 and x["L"] == L)
        ls = np.array(s["l"])
        m = ls <= L // 3
        Nl = np.array(s["N_l"])[m]
        fano_l = (np.array(s["dN_corr"])[m] ** 2) / Nl
        ax.plot(ls[m], fano_l, color=col, marker=mk, ms=3.5, lw=1.6, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label="Independent Poisson (1.0)")
    ax.set_ylim(0.85, 4.75)
    ax.set_xlabel(r"Subbox side $\ell$ (lattice spacings)")
    ax.set_ylabel(r"Corrected Fano factor $\mathrm{Var}_{\mathrm{corr}}(N_\ell) / \langle N_\ell \rangle$")
    ax.set_title("B. Scaled variance plateaus for $\\alpha \\geq 0.92$, grows near $0.85$")
    ax.legend(fontsize=7.8, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="upper left")

    # Panel C: Static structure factor S(q) vs q (isotropic, parallel, perpendicular)
    ax = axes[1, 0]
    for a, L, col, mk, lbl in picks:
        s = next(x for x in d["settings"] if abs(x["alpha"] - a) < 1e-9 and x["L"] == L)
        qs = [r["q"] for r in s["S_q"][:15]]
        siso = [r["S_iso"] for r in s["S_q"][:15]]
        ax.plot(qs, siso, color=col, marker=mk, ms=4, lw=1.6, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label="Poisson $S(q)=1$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(0.9, 5.4)
    ax.set_xlabel(r"Wavenumber $q$ (rad / lattice spacing)")
    ax.set_ylabel(r"Static structure factor $S(q)$")
    ax.set_title("C. Low-$q$ structure factor: flat at $\\alpha=1$, rising as $\\alpha \\to 0.85$")
    ax.legend(fontsize=7.8, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", loc="upper right")

    # Panel D: Asymptotic exponent a_corr(l >= 5) vs alpha across all 43 homogeneous runs
    ax = axes[1, 1]
    for L, mk, col in [(60, "o", "#2a78d6"), (90, "s", "#d6452a")]:
        sub = sorted([x for x in d["settings"] if x["L"] == L], key=lambda x: x["alpha"])
        al = [x["alpha"] for x in sub]
        a2 = [x["a_corr_L4_mean"] for x in sub]
        e2 = [x["a_corr_L4_std"] for x in sub]
        # Compute l >= 5 asymptotic slope
        a5 = []
        for x in sub:
            ls = np.array(x["l"])
            m = (ls >= 5) & (ls <= L // 4)
            a5.append(float(np.polyfit(np.log(np.array(x["N_l"])[m]), np.log(np.array(x["dN_corr"])[m]), 1)[0]))
        ax.errorbar(al, a2, yerr=e2, fmt=mk + "-", color=col, lw=1.6, ms=5, capsize=3,
                    label=f"L={L} ($\\ell \\in [2, L/4]$)")
        ax.plot(al, a5, marker=mk, ls="--", color=col, lw=1.3, ms=4.5, alpha=0.8,
                label=f"L={L} asymptotic ($\\ell \\in [5, L/4]$)")
    ax.axhline(0.5, color="k", ls=":", lw=1.3, label="Normal fluctuations ($a = 0.50$)")
    ax.set_xlabel(r"Normalization exponent $\alpha$")
    ax.set_ylabel("Effective fluctuation exponent $a$")
    ax.set_title("D. Homogeneous-flock exponent $a$ vs $\\alpha$")
    ax.set_ylim(0.48, 0.62)
    ax.legend(fontsize=7.8, frameon=False, loc="upper right")

    fig.tight_layout()
    out = FIGS / "fig3_targeted_gnf.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def main():
    fig1_global_order()
    fig2_occupancy_detachment()
    fig3_targeted_gnf()


if __name__ == "__main__":
    main()
