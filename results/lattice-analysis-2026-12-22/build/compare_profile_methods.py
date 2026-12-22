"""Deep inspection of actual 2D island shapes (linear & log) and head-to-head comparison
of profile representations across all regimes:
  1. 1D centerline parallel & perpendicular cuts (w = 0.5)
  2. Strip-averaged longitudinal & transverse cuts (mean over |s_perp| <= w, and transverse-integrated linear density)
  3. Radial profile n(r) with per-ring spread band (median, mean, IQR, p10-p90, min-max)
  4. Mirrored radial profile (front +r vs back -r hemisphere, with per-half-ring spread band)

Generates:
  - results/lattice-analysis-2026-12-22/figures/fig4_island_morphology_profiles.png
  - results/lattice-analysis-2026-12-22/data/profile_method_comparison.json
"""
from __future__ import annotations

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

from analyze_island_shapes import (
    CX, CY, H, connected_components_top, load_lattice, min_image_axial,
)

STUDY = Path(__file__).resolve().parents[1]
DATA = STUDY / "data"
FIGS = STUDY / "figures"
FIGS.mkdir(parents=True, exist_ok=True)


def inspect_specimen(occ: np.ndarray, comp: dict, R_view: int) -> dict:
    L = occ.shape[0]
    n_grid = occ.sum(axis=2)
    pi, pj = comp["peak_i"], comp["peak_j"]

    jj, ii = np.indices((L, L), dtype=np.int32)
    di, dj, r_all = min_image_axial(ii - pi, jj - pj, L)
    dx = di.astype(np.float64) + 0.5 * dj.astype(np.float64)
    dy = -H * dj.astype(np.float64)

    # Island or local velocity direction
    si = np.array([s[0] for s in comp["sites"]], dtype=np.int32)
    sj = np.array([s[1] for s in comp["sites"]], dtype=np.int32)
    if not comp["wraps"]:
        ch = occ[sj, si, :].sum(axis=0).astype(np.float64)
    else:
        lm = (r_all <= min(12.0, L * 0.25)) & (n_grid > 0)
        ch = occ[lm].sum(axis=0).astype(np.float64)
    jx, jy = float(np.dot(ch, CX)), float(np.dot(ch, CY))
    theta = math.atan2(jy, jx) if math.hypot(jx, jy) > 1e-12 else 0.0
    ct, st = math.cos(theta), math.sin(theta)
    s_par = dx * ct + dy * st
    s_perp = -dx * st + dy * ct

    # Evaluate both LINEAR n and LOG10(1+n) reconstruction / asymmetry / variance metrics
    # inside the viewing disk r <= R_view
    # 1. Full radial n(r)
    r_bin = np.rint(r_all).astype(np.int32)
    rad = []
    mir_s, mir_mean, mir_q25, mir_q75, mir_p10, mir_p90, mir_max = [], [], [], [], [], [], []
    # Also compute R^2 of explaining 2D field n(x,y) within 1 <= r <= R_eval by:
    #   (A) Radial mean n(r)
    #   (B) Mirrored radial mean n_mir(sign(s_par)*r)
    #   (C) Separable / orthogonal par + perp structure (or strip profile)
    # And compare log-space front/back & par/perp contrast!
    for k in range(0, R_view + 1):
        m = r_bin == k
        v = n_grid[m].astype(np.float64)
        rad.append({
            "r": k,
            "mean": float(v.mean()),
            "median": float(np.median(v)),
            "q25": float(np.percentile(v, 25)),
            "q75": float(np.percentile(v, 75)),
            "p10": float(np.percentile(v, 10)),
            "p90": float(np.percentile(v, 90)),
            "min": float(v.min()),
            "max": float(v.max()),
        })

    # Mirrored radial: s = -R_view .. +R_view (negative = back hemisphere s_par < 0, positive = front s_par > 0, 0 = peak)
    for s in range(-R_view, R_view + 1):
        if s == 0:
            v = np.array([float(n_grid[pj, pi])])
        elif s > 0:
            m = (r_bin == s) & (s_par >= 0.0)
            v = n_grid[m].astype(np.float64)
        else:
            m = (r_bin == -s) & (s_par <= 0.0)
            v = n_grid[m].astype(np.float64)
        mir_s.append(s)
        mir_mean.append(float(v.mean()) if v.size else 0.0)
        mir_q25.append(float(np.percentile(v, 25)) if v.size else 0.0)
        mir_q75.append(float(np.percentile(v, 75)) if v.size else 0.0)
        mir_p10.append(float(np.percentile(v, 10)) if v.size else 0.0)
        mir_p90.append(float(np.percentile(v, 90)) if v.size else 0.0)
        mir_max.append(float(v.max()) if v.size else 0.0)

    def strip_cut(coord, ortho, half_w):
        sel = (np.abs(ortho) <= half_w + 1e-9) & (np.abs(coord) <= R_view + 0.5)
        cs = np.rint(coord[sel]).astype(np.int32)
        ns = n_grid[sel].astype(np.float64)
        s_arr, mu, q25, q75, mx, sm, cnt = [], [], [], [], [], [], []
        for s in range(-R_view, R_view + 1):
            v = ns[cs == s]
            s_arr.append(s)
            cnt.append(int(v.size))
            if v.size == 0:
                mu.append(np.nan); q25.append(np.nan); q75.append(np.nan); mx.append(np.nan); sm.append(0.0)
            else:
                mu.append(float(v.mean()))
                q25.append(float(np.percentile(v, 25)))
                q75.append(float(np.percentile(v, 75)))
                mx.append(float(v.max()))
                sm.append(float(v.sum()))
        return {"s": s_arr, "mean": mu, "q25": q25, "q75": q75, "max": mx, "sum": sm, "count": cnt}

    # Check wake/halo extent in log10(1+n)
    # Find front/back and left/right extent where n >= 1 inside this connected island
    if not comp["wraps"]:
        # Use minimum image for consistency (or BFS)
        pk_u = next((s[2], s[3]) for s in comp["sites"] if s[0] == pi and s[1] == pj)
        bdi = np.array([s[2] - pk_u[0] for s in comp["sites"]], dtype=np.float64)
        bdj = np.array([s[3] - pk_u[1] for s in comp["sites"]], dtype=np.float64)
        bdx = bdi + 0.5 * bdj
        bdy = -H * bdj
        b_par = bdx * ct + bdy * st
        b_perp = -bdx * st + bdy * ct
        ext = {
            "front_max": float(b_par.max()),
            "back_min": float(b_par.min()),
            "left_max": float(b_perp.max()),
            "right_min": float(b_perp.min()),
        }
    else:
        ext = {"front_max": float(R_view), "back_min": float(-R_view), "left_max": float(R_view), "right_min": float(-R_view)}

    # Compute local 2D scatter points within r <= R_view for plotting
    vm = r_all <= R_view + 0.5
    pts = {
        "s_par": s_par[vm],
        "s_perp": s_perp[vm],
        "n": n_grid[vm].astype(np.float64),
        "r": r_all[vm],
    }

    # Quantify dilution & structural loss on BOTH linear and log10(1+n) scales:
    # Look at peak-to-flank ratio and front-vs-back asymmetry in:
    #   (a) mirrored radial
    #   (b) par centerline (w=0.5)
    #   (c) par strip (w=1.5) & (w=2.5)
    #   (d) perp centerline (w=0.5) & perp strip (w=1.5)
    cut_par_05 = strip_cut(s_par, s_perp, 0.5)
    cut_par_15 = strip_cut(s_par, s_perp, 1.5)
    cut_par_25 = strip_cut(s_par, s_perp, 2.5)
    cut_perp_05 = strip_cut(s_perp, s_par, 0.5)
    cut_perp_15 = strip_cut(s_perp, s_par, 1.5)

    # Specifically check: does mirrored radial hide a second off-center peak or wake ridge,
    # and how much is the centerline ridge diluted in mirrored radial (factor ~ 1 / (pi * r))?
    # Compute ridge-to-mirrored ratio at shells r = 1..min(10, R_view) where max_shell > 0:
    ridge_ratios_mir = []
    ridge_ratios_par05 = []
    ridge_ratios_par15 = []
    for k in range(1, min(12, R_view + 1)):
        m = r_bin == k
        v = n_grid[m].astype(np.float64)
        mx = float(v.max())
        if mx < max(3.0, 0.005 * comp["nmax"]):
            continue
        # Compare front/back max in mirrored radial vs actual max in that ring
        mir_best = max(mir_mean[R_view + k], mir_mean[R_view - k])
        p05_best = max(cut_par_05["mean"][R_view + k] or 0.0, cut_par_05["mean"][R_view - k] or 0.0,
                       cut_perp_05["mean"][R_view + k] or 0.0, cut_perp_05["mean"][R_view - k] or 0.0)
        p15_best = max(cut_par_15["mean"][R_view + k] or 0.0, cut_par_15["mean"][R_view - k] or 0.0,
                       cut_perp_15["mean"][R_view + k] or 0.0, cut_perp_15["mean"][R_view - k] or 0.0)
        ridge_ratios_mir.append(mir_best / mx)
        ridge_ratios_par05.append(p05_best / mx)
        ridge_ratios_par15.append(p15_best / mx)

    # Check how often the island's secondary ridges/tails lie off the centerline (|s_perp| > 1.5)
    # i.e. fraction of island mass with r >= 1.5 that lies outside |s_perp| <= 0.5 vs <= 1.5 vs <= 2.5
    if not comp["wraps"]:
        b_n = np.array([s[4] for s in comp["sites"]], dtype=np.float64)
        b_r = np.hypot(b_par, b_perp)
        outer = b_r >= 1.5
        m_out = float(b_n[outer].sum())
        if m_out > 0:
            cov_05 = float(b_n[outer & (np.abs(b_perp) <= 0.5)].sum()) / m_out
            cov_15 = float(b_n[outer & (np.abs(b_perp) <= 1.5)].sum()) / m_out
            cov_25 = float(b_n[outer & (np.abs(b_perp) <= 2.5)].sum()) / m_out
            cov_both_05 = float(b_n[outer & ((np.abs(b_perp) <= 0.5) | (np.abs(b_par) <= 0.5))].sum()) / m_out
            cov_both_15 = float(b_n[outer & ((np.abs(b_perp) <= 1.5) | (np.abs(b_par) <= 1.5))].sum()) / m_out
        else:
            cov_05 = cov_15 = cov_25 = cov_both_05 = cov_both_15 = 1.0
    else:
        cov_05 = cov_15 = cov_25 = cov_both_05 = cov_both_15 = float("nan")

    return {
        "theta_deg": math.degrees(theta),
        "R_view": R_view,
        "extent": ext,
        "rad": rad,
        "mir": {"s": mir_s, "mean": mir_mean, "q25": mir_q25, "q75": mir_q75, "p10": mir_p10, "p90": mir_p90, "max": mir_max},
        "cut_par_05": cut_par_05,
        "cut_par_15": cut_par_15,
        "cut_par_25": cut_par_25,
        "cut_perp_05": cut_perp_05,
        "cut_perp_15": cut_perp_15,
        "pts": pts,
        "ridge_recovery_mir": float(np.mean(ridge_ratios_mir)) if ridge_ratios_mir else float("nan"),
        "ridge_recovery_par_perp_05": float(np.mean(ridge_ratios_par05)) if ridge_ratios_par05 else float("nan"),
        "ridge_recovery_par_perp_15": float(np.mean(ridge_ratios_par15)) if ridge_ratios_par15 else float("nan"),
        "outer_mass_in_par_05": cov_05,
        "outer_mass_in_par_15": cov_15,
        "outer_mass_in_par_25": cov_25,
        "outer_mass_in_cross_05": cov_both_05,
        "outer_mass_in_cross_15": cov_both_15,
    }


def main():
    path_map = {}
    with (DATA / "manifest.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            path_map[(r["source"], r["job"], int(r["t"]))] = Path(r["path"])

    specs = [
        ("Frozen tower\nα=0, L=90, t=320k", "size", "both-L90-a0-d0.4-seed12345", 320000, 90, 8),
        ("Frozen multi-pile\nα=0.7, L=120, t=1M", "size", "both-L120-a0.7-d0.4-seed12345", 1000000, 120, 10),
        ("Antiparallel lane\nα=0.85, L=180, t=1.28M", "size", "both-L180-a0.85-d0.4-seed12345", 1280000, 180, 10),
        ("Escaping super-pile\nα=0.88, L=480, t=1.28M", "size", "both-L480-a0.88-d0.4-seed12345", 1280000, 480, 22),
        ("Transitional comet\nα=0.88, L=120, t=1.28M", "size", "both-L120-a0.88-d0.4-seed12345", 1280000, 120, 26),
        ("Bisector cloud\nα=0.94, L=240, t=1.28M", "size", "both-L240-a0.94-d0.4-seed12345", 1280000, 240, 32),
    ]

    fig, axes = plt.subplots(len(specs), 4, figsize=(16.5, 3.1 * len(specs)), constrained_layout=True)
    report = []

    for row_i, (label, src, job, t, L, R_view) in enumerate(specs):
        occ = load_lattice(path_map[(src, job, t)], L)
        comps = connected_components_top(occ.sum(axis=2), top_k=3)
        c0 = comps[0]
        res = inspect_specimen(occ, c0, R_view)
        ext = res["extent"]
        print(
            f"{label.replace(chr(10), ' '):40s} | nmax={c0['nmax']:6d} A={c0['area']:5d} | "
            f"ext par=[{ext['back_min']:+5.1f},{ext['front_max']:+5.1f}] perp=[{ext['right_min']:+5.1f},{ext['left_max']:+5.1f}] | "
            f"ridge(mir/0.5/1.5)={res['ridge_recovery_mir']:.2f}/{res['ridge_recovery_par_perp_05']:.2f}/{res['ridge_recovery_par_perp_15']:.2f} | "
            f"outerMass(w0.5/1.5/2.5/cross1.5)={res['outer_mass_in_par_05']:.2f}/{res['outer_mass_in_par_15']:.2f}/{res['outer_mass_in_par_25']:.2f}/{res['outer_mass_in_cross_15']:.2f}"
        )
        report.append({
            "label": label.replace("\n", " "),
            "job": job, "t": t, "L": L,
            "nmax": c0["nmax"], "area": c0["area"], "mass": c0["mass"],
            "theta_deg": res["theta_deg"],
            "extent": ext,
            "ridge_recovery_mir": res["ridge_recovery_mir"],
            "ridge_recovery_par_perp_05": res["ridge_recovery_par_perp_05"],
            "ridge_recovery_par_perp_15": res["ridge_recovery_par_perp_15"],
            "outer_mass_in_par_05": res["outer_mass_in_par_05"],
            "outer_mass_in_par_15": res["outer_mass_in_par_15"],
            "outer_mass_in_par_25": res["outer_mass_in_par_25"],
            "outer_mass_in_cross_15": res["outer_mass_in_cross_15"],
        })

        # Col 0: 2D log10(1+n) physical map in co-moving frame (s_par horizontal -> right = front, s_perp vertical)
        ax = axes[row_i, 0]
        pts = res["pts"]
        nz = pts["n"] > 0
        ax.scatter(pts["s_par"][~nz], pts["s_perp"][~nz], c="#eef1f4", s=max(4, (140 / R_view) ** 1.3), marker="h", linewidths=0)
        sc = ax.scatter(
            pts["s_par"][nz], pts["s_perp"][nz],
            c=np.log10(1.0 + pts["n"][nz]), cmap="viridis",
            s=max(8, (180 / R_view) ** 1.35), marker="h", linewidths=0,
        )
        ax.axhline(0, color="#d03b3b", lw=0.8, ls="--", alpha=0.8)
        ax.axvline(0, color="#2a78d6", lw=0.8, ls="--", alpha=0.8)
        ax.axhspan(-1.5, 1.5, color="#d03b3b", alpha=0.07)
        ax.annotate("", xy=(R_view * 0.78, R_view * 0.78), xytext=(R_view * 0.42, R_view * 0.78),
                    arrowprops=dict(arrowstyle="->", color="#d03b3b", lw=1.6))
        ax.text(R_view * 0.60, R_view * 0.84, "v̂", color="#d03b3b", fontsize=9, ha="center", fontweight="bold")
        ax.set_xlim(-R_view, R_view)
        ax.set_ylim(-R_view, R_view)
        ax.set_aspect("equal")
        ax.set_ylabel(label, fontsize=9, fontweight="bold")
        if row_i == 0:
            ax.set_title("2D hex map: log10(1+n) in v̂ frame\n(red dashed = ∥ cut, blue = ⊥ cut)")
        if row_i == len(specs) - 1:
            ax.set_xlabel("s∥ (back < 0 < front)")

        # Col 1: Parallel cut (centerline w=0.5 vs strip w=1.5 vs strip w=2.5) + perp cut w=0.5 (log scale)
        ax = axes[row_i, 1]
        c05 = res["cut_par_05"]
        c15 = res["cut_par_15"]
        c25 = res["cut_par_25"]
        cp05 = res["cut_perp_05"]
        s_arr = np.array(c05["s"])
        y_map = lambda arr: np.log10(1.0 + np.nan_to_num(arr, nan=0.0))
        ax.plot(s_arr, y_map(c05["mean"]), color="#c62828", lw=1.8, label="∥ line (w=0.5)")
        ax.plot(s_arr, y_map(c15["mean"]), color="#ef6c00", lw=1.5, ls="--", label="∥ strip (w=1.5)")
        ax.plot(s_arr, y_map(c25["mean"]), color="#6d4c41", lw=1.2, ls=":", label="∥ strip (w=2.5)")
        ax.plot(s_arr, y_map(cp05["mean"]), color="#1565c0", lw=1.5, alpha=0.85, label="⊥ line (w=0.5)")
        ax.axvline(0, color="#999", lw=0.7, ls=":")
        ax.grid(True, alpha=0.25)
        if row_i == 0:
            ax.set_title("1D cuts: centerline vs strip-avg\nlog10(1 + n)")
            ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        if row_i == len(specs) - 1:
            ax.set_xlabel("s (sites from peak)")

        # Col 2: Mirrored radial profile (-r back hemisphere vs +r front hemisphere) with spread band
        ax = axes[row_i, 2]
        mir = res["mir"]
        ms = np.array(mir["s"])
        ax.fill_between(ms, np.log10(1.0 + np.array(mir["p10"])), np.log10(1.0 + np.array(mir["p90"])),
                        color="#2a78d6", alpha=0.14, label="p10–p90")
        ax.fill_between(ms, np.log10(1.0 + np.array(mir["q25"])), np.log10(1.0 + np.array(mir["q75"])),
                        color="#2a78d6", alpha=0.28, label="IQR")
        ax.plot(ms, np.log10(1.0 + np.array(mir["mean"])), color="#1565c0", lw=1.8, label="half-ring mean")
        ax.plot(ms, np.log10(1.0 + np.array(mir["max"])), color="#1565c0", lw=1.0, ls=":", alpha=0.75, label="half-ring max")
        ax.axvline(0, color="#999", lw=0.7, ls=":")
        ax.grid(True, alpha=0.25)
        if row_i == 0:
            ax.set_title("Mirrored radial (−r back / +r front)\nlog10(1 + n)")
            ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        if row_i == len(specs) - 1:
            ax.set_xlabel("signed radius (back < 0 < front)")

        # Col 3: Standard radial profile n(r) with ghosted spread band (mean, median, IQR, p10-p90, min-max)
        ax = axes[row_i, 3]
        rad = res["rad"]
        rs = np.array([x["r"] for x in rad])
        ax.fill_between(rs, np.log10(1.0 + np.array([x["min"] for x in rad])),
                        np.log10(1.0 + np.array([x["max"] for x in rad])),
                        color="#03a0ac", alpha=0.12, label="min–max")
        ax.fill_between(rs, np.log10(1.0 + np.array([x["p10"] for x in rad])),
                        np.log10(1.0 + np.array([x["p90"] for x in rad])),
                        color="#03a0ac", alpha=0.20, label="p10–p90")
        ax.fill_between(rs, np.log10(1.0 + np.array([x["q25"] for x in rad])),
                        np.log10(1.0 + np.array([x["q75"] for x in rad])),
                        color="#03a0ac", alpha=0.34, label="IQR")
        ax.plot(rs, np.log10(1.0 + np.array([x["mean"] for x in rad])), color="#01579b", lw=1.8, label="ring mean")
        ax.plot(rs, np.log10(1.0 + np.array([x["median"] for x in rad])), color="#004d40", lw=1.3, ls="--", label="ring median")
        ax.grid(True, alpha=0.25)
        if row_i == 0:
            ax.set_title("Radial profile n(r) + ring spread\nlog10(1 + n)")
            ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        if row_i == len(specs) - 1:
            ax.set_xlabel("radius r (lattice spacings)")

    out_png = FIGS / "fig4_island_morphology_profiles.png"
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    (DATA / "profile_method_comparison.json").write_text(json.dumps(report, indent=2))
    print(f"\nSaved {out_png}")


if __name__ == "__main__":
    main()
