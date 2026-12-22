"""Task 4 Step 1: Empirical island-shape, anisotropy, asymmetry, and profile-method comparison
across all macroscopic regimes in runs/islands-night-2026-10-13/out/.

Physical hex coordinates matching channel velocities c_k:
    x = i + j / 2,   y = -(sqrt(3) / 2) * j
with exact Voronoi minimum-image periodic unwrap around each island's peak.

Outputs:
  - results/lattice-analysis-2026-12-22/data/island_morphology_summary.csv
  - results/lattice-analysis-2026-12-22/data/island_morphology_specimens.json
  - prints full quantitative comparison of:
      (1) radial n(r) with per-ring spread band
      (2) mirrored radial profile (front hemisphere +r vs back hemisphere -r, and +/-45 deg cones)
      (3) 1D centerline cuts (parallel & perpendicular, w=0.5)
      (4) strip-averaged longitudinal & transverse cuts (w=1.5, 2.5, 4.0, and transverse-integrated 1D density)
"""
from __future__ import annotations

import csv
import gzip
import json
import math
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
STUDY = Path(__file__).resolve().parents[1]
DATA = STUDY / "data"

H = math.sqrt(3.0) / 2.0
CX = np.array([1.0, 0.5, -0.5, -1.0, -0.5, 0.5], dtype=np.float64)
CY = np.array([0.0, H, H, 0.0, -H, -H], dtype=np.float64)
NB = ((1, 0), (0, 1), (-1, 0), (0, -1), (1, -1), (-1, 1))
SHIFTS_9 = [(m1, m2) for m1 in (-1, 0, 1) for m2 in (-1, 0, 1)]


def load_lattice(path: Path, L: int) -> np.ndarray:
    with gzip.open(path, "rb") as f:
        raw = f.read()
    arr = np.frombuffer(raw, dtype="<i4")
    if arr.size != L * L * 6:
        raise ValueError(f"{path}: got {arr.size} int32s, expected {L*L*6}")
    return arr.reshape(L, L, 6)  # indexed [j, i, k]


def min_image_axial(di: np.ndarray, dj: np.ndarray, L: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact Euclidean minimum-image (Voronoi/Wigner-Seitz) periodic unwrap on rhombic hex torus."""
    # First fold to [-L/2, L/2)
    half = L // 2
    di0 = ((di + half) % L) - half
    dj0 = ((dj + half) % L) - half
    best_r2 = di0 * di0 + di0 * dj0 + dj0 * dj0
    best_di = di0.copy()
    best_dj = dj0.copy()
    for m1, m2 in SHIFTS_9:
        if m1 == 0 and m2 == 0:
            continue
        ti = di0 + m1 * L
        tj = dj0 + m2 * L
        r2 = ti * ti + ti * tj + tj * tj
        better = r2 < best_r2
        if np.any(better):
            best_r2 = np.where(better, r2, best_r2)
            best_di = np.where(better, ti, best_di)
            best_dj = np.where(better, tj, best_dj)
    return best_di, best_dj, np.sqrt(best_r2.astype(np.float64))


def connected_components_top(n_grid: np.ndarray, top_k: int = 5) -> list[dict[str, Any]]:
    """Find all 6-connected occupied components, sorted by (mass, nmax) descending."""
    L = n_grid.shape[0]
    seen = np.zeros((L, L), dtype=np.uint8)
    nz_j, nz_i = np.nonzero(n_grid)
    comps = []
    for start_j, start_i in zip(nz_j.tolist(), nz_i.tolist()):
        if seen[start_j, start_i]:
            continue
        seen[start_j, start_i] = 1
        q = deque([(start_i, start_j, 0, 0)])
        u_map = {(start_i, start_j): (0, 0)}
        sites = []
        mass = 0
        nmax = -1
        peak = (start_i, start_j)
        wraps = False
        while q:
            ci, cj, ui, uj = q.popleft()
            val = int(n_grid[cj, ci])
            sites.append((ci, cj, ui, uj, val))
            mass += val
            if val > nmax:
                nmax = val
                peak = (ci, cj)
            for ddi, ddj in NB:
                ni = ci + ddi
                if ni < 0:
                    ni += L
                elif ni >= L:
                    ni -= L
                nj = cj + ddj
                if nj < 0:
                    nj += L
                elif nj >= L:
                    nj -= L
                if n_grid[nj, ni] == 0:
                    continue
                nui, nuj = ui + ddi, uj + ddj
                if not seen[nj, ni]:
                    seen[nj, ni] = 1
                    u_map[(ni, nj)] = (nui, nuj)
                    q.append((ni, nj, nui, nuj))
                else:
                    prev = u_map.get((ni, nj))
                    if prev is not None and (prev[0] != nui or prev[1] != nuj):
                        wraps = True
        comps.append({
            "mass": mass,
            "area": len(sites),
            "nmax": nmax,
            "peak_i": peak[0],
            "peak_j": peak[1],
            "wraps": wraps,
            "sites": sites,
        })
    comps.sort(key=lambda c: (c["mass"], c["nmax"]), reverse=True)
    return comps[:top_k]


def analyze_peak(occ: np.ndarray, comp: dict[str, Any], max_r: float | None = None) -> dict[str, Any]:
    """Analyze geometry, asymmetry, angular harmonics, and profile methods around peak."""
    L = occ.shape[0]
    n_grid = occ.sum(axis=2)  # [j, i]
    pi, pj = comp["peak_i"], comp["peak_j"]

    # Island momentum & polar order
    si_arr = np.array([s[0] for s in comp["sites"]], dtype=np.int32)
    sj_arr = np.array([s[1] for s in comp["sites"]], dtype=np.int32)
    ch_isl = occ[sj_arr, si_arr, :].sum(axis=0).astype(np.float64)
    jx_isl = float(np.dot(ch_isl, CX))
    jy_isl = float(np.dot(ch_isl, CY))
    m_isl = float(ch_isl.sum())
    p_isl = math.hypot(jx_isl, jy_isl) / m_isl if m_isl > 0 else 0.0
    theta_isl = math.atan2(jy_isl, jx_isl) if p_isl > 1e-12 else 0.0

    # Peak-site velocity
    ch_pk = occ[pj, pi, :].astype(np.float64)
    jx_pk = float(np.dot(ch_pk, CX))
    jy_pk = float(np.dot(ch_pk, CY))
    n_pk = float(ch_pk.sum())
    p_pk = math.hypot(jx_pk, jy_pk) / n_pk if n_pk > 0 else 0.0
    theta_pk = math.atan2(jy_pk, jx_pk) if p_pk > 1e-12 else theta_isl

    # Local velocity within r <= 8 around peak (critical if island wraps/percolates)
    jj_all, ii_all = np.indices((L, L), dtype=np.int32)
    di_all, dj_all, r_all = min_image_axial(ii_all - pi, jj_all - pj, L)
    dx_all = di_all.astype(np.float64) + 0.5 * dj_all.astype(np.float64)
    dy_all = -H * dj_all.astype(np.float64)

    loc_mask = (r_all <= min(10.0, L * 0.25)) & (n_grid > 0)
    ch_loc = occ[loc_mask].sum(axis=0).astype(np.float64)
    jx_loc = float(np.dot(ch_loc, CX))
    jy_loc = float(np.dot(ch_loc, CY))
    m_loc = float(ch_loc.sum())
    p_loc = math.hypot(jx_loc, jy_loc) / m_loc if m_loc > 0 else 0.0
    theta_loc = math.atan2(jy_loc, jx_loc) if p_loc > 1e-12 else theta_isl

    # Use island velocity if non-wrapping or high P_isl, else local velocity
    theta = theta_isl if (not comp["wraps"] and p_isl > 0.1) else theta_loc
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    s_par_all = dx_all * cos_t + dy_all * sin_t
    s_perp_all = -dx_all * sin_t + dy_all * cos_t
    phi_all = np.arctan2(s_perp_all, s_par_all)

    # Island-only arrays (for non-wrapping components, also check min-image vs BFS agreement)
    if not comp["wraps"]:
        # Check if min-image matches BFS unwrap
        pk_u = next((s[2], s[3]) for s in comp["sites"] if s[0] == pi and s[1] == pj)
        bfs_di = np.array([s[2] - pk_u[0] for s in comp["sites"]], dtype=np.int32)
        bfs_dj = np.array([s[3] - pk_u[1] for s in comp["sites"]], dtype=np.int32)
        mi_di = di_all[sj_arr, si_arr]
        mi_dj = dj_all[sj_arr, si_arr]
        mi_matches_bfs = bool(np.array_equal(bfs_di, mi_di) and np.array_equal(bfs_dj, mi_dj))
        isl_dx = bfs_di.astype(np.float64) + 0.5 * bfs_dj.astype(np.float64)
        isl_dy = -H * bfs_dj.astype(np.float64)
        isl_n = np.array([s[4] for s in comp["sites"]], dtype=np.float64)
    else:
        mi_matches_bfs = False
        # For wrapping island, restrict to Voronoi window around peak within r <= L/2
        wmask = (r_all <= L * 0.45) & (n_grid > 0)
        isl_dx = dx_all[wmask]
        isl_dy = dy_all[wmask]
        isl_n = n_grid[wmask].astype(np.float64)

    isl_spar = isl_dx * cos_t + isl_dy * sin_t
    isl_sperp = -isl_dx * sin_t + isl_dy * cos_t
    isl_r = np.hypot(isl_dx, isl_dy)

    w_sum = float(isl_n.sum())
    mean_par = float(np.dot(isl_n, isl_spar) / w_sum)
    mean_perp = float(np.dot(isl_n, isl_sperp) / w_sum)
    dp = isl_spar - mean_par
    dq = isl_sperp - mean_perp
    c_pp = float(np.dot(isl_n, dp * dp) / w_sum)
    c_qq = float(np.dot(isl_n, dq * dq) / w_sum)
    c_pq = float(np.dot(isl_n, dp * dq) / w_sum)
    tr = c_pp + c_qq
    det_term = math.sqrt(max(0.0, (c_pp - c_qq) ** 2 + 4.0 * c_pq * c_pq))
    lam1 = 0.5 * (tr + det_term)
    lam2 = max(0.0, 0.5 * (tr - det_term))
    aspect_inertia = math.sqrt(lam1 / lam2) if lam2 > 1e-9 else (math.sqrt(lam1) if lam1 > 0 else 1.0)
    # Angle of major axis relative to velocity vector (in [0, 90] deg)
    major_angle_rad = 0.5 * math.atan2(2.0 * c_pq, c_pp - c_qq)
    major_vs_v_deg = abs(math.degrees(major_angle_rad))
    if major_vs_v_deg > 90.0:
        major_vs_v_deg = 180.0 - major_vs_v_deg

    sig_par = math.sqrt(max(c_pp, 1e-12))
    sig_perp = math.sqrt(max(c_qq, 1e-12))
    par_perp_ratio = sig_par / sig_perp if sig_perp > 1e-6 else 1.0

    # Front-back & left-right asymmetry (excluding peak site r=0)
    eps = 1e-6
    m_front = float(isl_n[isl_spar > eps].sum())
    m_back = float(isl_n[isl_spar < -eps].sum())
    f_front = m_front / (m_front + m_back) if (m_front + m_back) > 0 else 0.5
    m_left = float(isl_n[isl_sperp > eps].sum())
    m_right = float(isl_n[isl_sperp < -eps].sum())
    f_left = m_left / (m_left + m_right) if (m_left + m_right) > 0 else 0.5

    # Skewness along par relative to COM
    skew_par = float(np.dot(isl_n, dp ** 3) / (w_sum * sig_par ** 3)) if sig_par > 1e-6 else 0.0
    skew_perp = float(np.dot(isl_n, dq ** 3) / (w_sum * sig_perp ** 3)) if sig_perp > 1e-6 else 0.0

    # Radius of 90% island mass (for sizing analysis window)
    order_r = np.argsort(isl_r)
    cum_m = np.cumsum(isl_n[order_r]) / w_sum
    r90 = float(isl_r[order_r[min(np.searchsorted(cum_m, 0.90), len(order_r) - 1)]])
    r50 = float(isl_r[order_r[min(np.searchsorted(cum_m, 0.50), len(order_r) - 1)]])
    rmax_isl = float(isl_r.max()) if isl_r.size else 0.0

    # Analysis radius on full periodic lattice (includes empty sites = true density field!)
    R_cap = min(float(L) * 0.45, max(12.0, min(48.0, math.ceil(r90 * 1.8) + 4.0)))
    if max_r is not None:
        R_cap = min(R_cap, max_r)
    R_int = int(math.floor(R_cap))

    # --- Azimuthal decomposition per integer ring r = 1..R_int on FULL lattice (including zeros) ---
    # Decompose ring variance into:
    #   V_total = sum (n - mean)^2
    #   V_m1_cos (front-back dipole cos(phi))
    #   V_m1_sin (left-right dipole sin(phi))
    #   V_m2 (quadrupole cos(2phi), sin(2phi) -> parallel vs perp elongation!)
    #   V_rest (higher harmonics / narrow filaments / 6-fold arms)
    # AND compare half-ring variance (mirrored radial: front s_par>=0 vs back s_par<0)
    # vs full-ring variance, to measure how much variance mirrored radial STILL hides!
    sum_var_total = 0.0
    sum_var_after_mirror = 0.0
    sum_var_m1_fb = 0.0
    sum_var_m1_lr = 0.0
    sum_var_m2 = 0.0
    sum_var_m2_axis = 0.0  # cos(2phi): specifically par vs perp elongation
    mirror_fb_contrast_num = 0.0
    mirror_fb_contrast_den = 0.0
    ring_stats = []

    # Use r bins [k - 0.5, k + 0.5) for k = 0..R_int
    r_bin = np.rint(r_all).astype(np.int32)
    for k in range(0, R_int + 1):
        mask = r_bin == k
        vals = n_grid[mask].astype(np.float64)
        if vals.size == 0:
            continue
        phis = phi_all[mask]
        sp = s_par_all[mask]
        mean_v = float(vals.mean())
        med_v = float(np.median(vals))
        q25, q75 = np.percentile(vals, [25, 75])
        q10, q90 = np.percentile(vals, [10, 90])
        vmin, vmax = float(vals.min()), float(vals.max())

        # Front / back hemisphere (mirrored radial)
        f_mask = sp > eps
        b_mask = sp < -eps
        f_vals = vals[f_mask]
        b_vals = vals[b_mask]
        f_mean = float(f_vals.mean()) if f_vals.size else mean_v
        b_mean = float(b_vals.mean()) if b_vals.size else mean_v

        # Narrow forward/backward cones (|phi| <= pi/4 vs >= 3pi/4) and side cones
        fc_mask = np.abs(phis) <= math.pi / 4.0 + 1e-6
        bc_mask = np.abs(phis) >= 3.0 * math.pi / 4.0 - 1e-6
        side_mask = (~fc_mask) & (~bc_mask)
        fc_mean = float(vals[fc_mask].mean()) if np.any(fc_mask) else 0.0
        bc_mean = float(vals[bc_mask].mean()) if np.any(bc_mask) else 0.0
        side_mean = float(vals[side_mask].mean()) if np.any(side_mask) else 0.0

        ring_stats.append({
            "r": k,
            "count": int(vals.size),
            "mean": mean_v,
            "median": med_v,
            "q25": float(q25),
            "q75": float(q75),
            "q10": float(q10),
            "q90": float(q90),
            "min": vmin,
            "max": vmax,
            "front_mean": f_mean,
            "back_mean": b_mean,
            "front_cone": fc_mean,
            "back_cone": bc_mean,
            "side_cone": side_mean,
        })

        # Accumulate azimuthal variance decomposition for active shells 1 <= k <= max(3, ceil(r90))
        if 1 <= k <= max(3, int(math.ceil(r90))):
            centered = vals - mean_v
            ss_tot = float(np.dot(centered, centered))
            if ss_tot <= 0:
                continue
            sum_var_total += ss_tot

            # Residual SS after splitting into front hemisphere (sp>=0) and back hemisphere (sp<0)
            fm2 = sp >= 0.0
            bm2 = ~fm2
            ss_mir = 0.0
            if np.any(fm2):
                fv = vals[fm2]
                ss_mir += float(np.sum((fv - fv.mean()) ** 2))
            if np.any(bm2):
                bv = vals[bm2]
                ss_mir += float(np.sum((bv - bv.mean()) ** 2))
            sum_var_after_mirror += ss_mir

            # Linear least-squares projection onto {1, cos(phi), sin(phi), cos(2phi), sin(2phi)}
            c1 = np.cos(phis)
            s1 = np.sin(phis)
            c2 = np.cos(2.0 * phis)
            s2 = np.sin(2.0 * phis)
            # Project each basis sequentially via QR / lstsq (handles discrete hex sampling accurately)
            def r2_ss(cols: list[np.ndarray]) -> float:
                X = np.column_stack([np.ones_like(vals)] + cols)
                coef, *_ = np.linalg.lstsq(X, vals, rcond=None)
                pred = X @ coef
                return float(np.sum((pred - mean_v) ** 2))

            ss_m1_fb = r2_ss([c1])
            ss_m1_lr = r2_ss([s1])
            ss_m2_ax = r2_ss([c2])
            ss_m2_all = r2_ss([c2, s2])
            sum_var_m1_fb += ss_m1_fb
            sum_var_m1_lr += ss_m1_lr
            sum_var_m2_axis += ss_m2_ax
            sum_var_m2 += ss_m2_all

            mirror_fb_contrast_num += abs(f_mean - b_mean) * vals.size
            mirror_fb_contrast_den += (f_mean + b_mean) * vals.size

    # --- Compare 1D cuts along parallel and perpendicular axes ---
    # For bin s in [-R_int, R_int], bin sites with |s_coord - s| < 0.5 and |ortho| <= half_width
    def compute_cut(coord: np.ndarray, ortho: np.ndarray, half_w: float, R: int) -> dict[str, Any]:
        in_strip = (np.abs(ortho) <= half_w + 1e-9) & (np.abs(coord) <= R + 0.5)
        c_sel = coord[in_strip]
        n_sel = n_grid[in_strip].astype(np.float64)
        bins = np.rint(c_sel).astype(np.int32)
        s_vals = list(range(-R, R + 1))
        means = []
        maxs = []
        sums = []
        counts = []
        within_ss = 0.0
        between_ss = 0.0
        for s in s_vals:
            m = bins == s
            cnt = int(np.count_nonzero(m))
            counts.append(cnt)
            if cnt == 0:
                means.append(None)
                maxs.append(None)
                sums.append(0.0)
            else:
                v = n_sel[m]
                mu = float(v.mean())
                means.append(mu)
                maxs.append(float(v.max()))
                sums.append(float(v.sum()))
                within_ss += float(np.sum((v - mu) ** 2))
        valid_means = [x for x in means if x is not None]
        # Asymmetry contrast in cut: sum |mean(+s) - mean(-s)| / sum (mean(+s) + mean(-s)) for 1..r90
        r_lim = min(R, max(3, int(math.ceil(r90))))
        num, den = 0.0, 0.0
        empty_bins = 0
        for s in range(1, r_lim + 1):
            mp = means[R + s]
            mm = means[R - s]
            if mp is None or mm is None:
                empty_bins += 1
                continue
            num += abs(mp - mm)
            den += mp + mm
        # Also check empty bins in [-r_lim, +r_lim]
        empty_any = sum(1 for s in range(-r_lim, r_lim + 1) if counts[R + s] == 0)
        total_bins = 2 * r_lim + 1
        # Peak preservation: ratio of cut value at s=0 to true nmax
        peak_val = means[R] if means[R] is not None else 0.0
        peak_pres = peak_val / n_pk if n_pk > 0 else 0.0
        # Front-to-back integrated ratio in cut
        pos_sum = sum(means[R + s] for s in range(1, r_lim + 1) if means[R + s] is not None)
        neg_sum = sum(means[R - s] for s in range(1, r_lim + 1) if means[R - s] is not None)
        fb_asym = num / den if den > 0 else 0.0
        return {
            "half_w": half_w,
            "s": s_vals,
            "mean": means,
            "max": maxs,
            "sum": sums,
            "count": counts,
            "empty_bin_frac": empty_any / total_bins,
            "peak_preservation": peak_pres,
            "fb_contrast": fb_asym,
            "pos_to_tot": pos_sum / (pos_sum + neg_sum) if (pos_sum + neg_sum) > 0 else 0.5,
        }

    cuts_par = {
        "w0.5": compute_cut(s_par_all, s_perp_all, 0.5, R_int),
        "w1.5": compute_cut(s_par_all, s_perp_all, 1.5, R_int),
        "w2.5": compute_cut(s_par_all, s_perp_all, 2.5, R_int),
        "w4.0": compute_cut(s_par_all, s_perp_all, 4.0, R_int),
    }
    cuts_perp = {
        "w0.5": compute_cut(s_perp_all, s_par_all, 0.5, R_int),
        "w1.5": compute_cut(s_perp_all, s_par_all, 1.5, R_int),
        "w2.5": compute_cut(s_perp_all, s_par_all, 2.5, R_int),
    }

    # Check how well mirrored radial explains ring variance vs m2 (elongation)
    frac_var_mirror = (sum_var_total - sum_var_after_mirror) / sum_var_total if sum_var_total > 0 else 0.0
    frac_var_m1_fb = sum_var_m1_fb / sum_var_total if sum_var_total > 0 else 0.0
    frac_var_m1_lr = sum_var_m1_lr / sum_var_total if sum_var_total > 0 else 0.0
    frac_var_m2 = sum_var_m2 / sum_var_total if sum_var_total > 0 else 0.0
    frac_var_m2_ax = sum_var_m2_axis / sum_var_total if sum_var_total > 0 else 0.0
    mirror_fb_contrast = mirror_fb_contrast_num / mirror_fb_contrast_den if mirror_fb_contrast_den > 0 else 0.0

    # Parallel vs perpendicular cone contrast (what mirrored radial COMPLETELY hides!)
    cone_par_num = 0.0
    cone_perp_num = 0.0
    for rs in ring_stats:
        if 1 <= rs["r"] <= max(3, int(math.ceil(r90))):
            cone_par_num += 0.5 * (rs["front_cone"] + rs["back_cone"])
            cone_perp_num += rs["side_cone"]
    cone_aniso_ratio = cone_par_num / cone_perp_num if cone_perp_num > 1e-9 else (10.0 if cone_par_num > 0 else 1.0)

    # Also compute angle mod 60 deg (0 deg = on-axis lattice channel, 30 deg = bisector!)
    theta_deg = math.degrees(theta)
    theta_mod60 = theta_deg % 60.0
    dist_to_axis = min(theta_mod60, 60.0 - theta_mod60)  # 0 = channel axis, 30 = bisector

    return {
        "mass": comp["mass"],
        "area": comp["area"],
        "nmax": comp["nmax"],
        "wraps": comp["wraps"],
        "mi_matches_bfs": mi_matches_bfs,
        "peak_i": pi,
        "peak_j": pj,
        "p_isl": p_isl,
        "p_pk": p_pk,
        "theta_deg": theta_deg,
        "dist_to_axis_deg": dist_to_axis,
        "r50": r50,
        "r90": r90,
        "rmax_isl": rmax_isl,
        "sig_par": sig_par,
        "sig_perp": sig_perp,
        "par_perp_ratio": par_perp_ratio,
        "aspect_inertia": aspect_inertia,
        "major_vs_v_deg": major_vs_v_deg,
        "mean_par": mean_par,
        "mean_perp": mean_perp,
        "mean_par_norm": mean_par / sig_par if sig_par > 1e-6 else 0.0,
        "mean_perp_norm": mean_perp / sig_perp if sig_perp > 1e-6 else 0.0,
        "f_front": f_front,
        "f_left": f_left,
        "skew_par": skew_par,
        "skew_perp": skew_perp,
        "frac_var_mirror": frac_var_mirror,
        "frac_var_m1_fb": frac_var_m1_fb,
        "frac_var_m1_lr": frac_var_m1_lr,
        "frac_var_m2": frac_var_m2,
        "frac_var_m2_ax": frac_var_m2_ax,
        "mirror_fb_contrast": mirror_fb_contrast,
        "cone_par_over_perp": cone_aniso_ratio,
        "cut_w0.5_empty": cuts_par["w0.5"]["empty_bin_frac"],
        "cut_w1.5_empty": cuts_par["w1.5"]["empty_bin_frac"],
        "cut_w0.5_fb_contrast": cuts_par["w0.5"]["fb_contrast"],
        "cut_w1.5_fb_contrast": cuts_par["w1.5"]["fb_contrast"],
        "cut_w2.5_fb_contrast": cuts_par["w2.5"]["fb_contrast"],
        "cut_w0.5_peak_pres": cuts_par["w0.5"]["peak_preservation"],
        "cut_w1.5_peak_pres": cuts_par["w1.5"]["peak_preservation"],
        "cut_w2.5_peak_pres": cuts_par["w2.5"]["peak_preservation"],
        "cut_perp_w0.5_empty": cuts_perp["w0.5"]["empty_bin_frac"],
        "cut_perp_w1.5_empty": cuts_perp["w1.5"]["empty_bin_frac"],
        "ring_stats": ring_stats,
        "cuts_par": cuts_par,
        "cuts_perp": cuts_perp,
    }


def classify_regime(alpha: float, L: int, P: float, Q: float, lnA_S: float, th_mod60: float) -> str:
    if lnA_S < 0.35 and P > 0.90:
        return "homogeneous_1ch_flock"
    if alpha <= 0.75:
        return "frozen_multi_pile"
    if 0.78 <= alpha <= 0.88 and Q >= 0.75 and lnA_S >= 4.0:
        if P < 0.75:
            return "antiparallel_lanes"
        return "escaping_super_pile"
    if 0.78 <= alpha <= 0.88 and lnA_S >= 4.0:
        return "escaping_multi_pile"
    if alpha >= 0.90 and L >= 120:
        return "bisector_clustered_flock"
    return "transitional_mixed"


def main():
    # Load manifest and late-time metadata from global_order_all.tsv
    path_map = {}
    with (DATA / "manifest.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            path_map[(r["source"], r["job"], int(r["t"]))] = Path(r["path"])

    by_job = defaultdict(list)
    with (DATA / "global_order_all.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            by_job[(r["source"], r["job"])].append(r)

    # Deduplicate side-a0.8 vs size (prefer side-a0.8 for extended runs)
    side_jobs = {job for (src, job) in by_job if src == "side-a0.8"}

    # Select a broad, representative sample across EVERY (alpha, L) combination (all seeds for L <= 240, 2 seeds for L=360/480)
    selected_runs = []
    grouped = defaultdict(list)
    for (src, job), rows in by_job.items():
        if src == "size" and job in side_jobs:
            continue
        rows.sort(key=lambda x: int(x["t"]))
        last = rows[-1]
        a = float(last["alpha"])
        L = int(last["L"])
        grouped[(a, L)].append((src, job, last))

    for (a, L), items in sorted(grouped.items()):
        if L > 480:
            continue  # 720 is large for bulk scan; we can sample specific 720s if needed
        items.sort(key=lambda x: x[1])
        limit = 3 if L <= 240 else 2
        for src, job, last in items[:limit]:
            selected_runs.append((src, job, last))

    print(f"Analyzing heaviest island across {len(selected_runs)} late-time runs covering all (alpha, L <= 480)...", flush=True)

    summary_rows = []
    by_regime = defaultdict(list)

    for idx, (src, job, last) in enumerate(selected_runs):
        a = float(last["alpha"])
        L = int(last["L"])
        t = int(last["t"])
        P = float(last["P"])
        Q = float(last["Q"])
        lnA_S = float(last["lnA_minus_S"])
        th_mod60 = math.degrees(float(last["theta_P"])) % 60.0
        regime = classify_regime(a, L, P, Q, lnA_S, th_mod60)
        p = path_map[(src, job, t)]
        occ = load_lattice(p, L)
        n_grid = occ.sum(axis=2)
        comps = connected_components_top(n_grid, top_k=2)
        if not comps:
            continue
        # Analyze top-1 island (heaviest); for antiparallel lanes also analyze #2 if substantial
        res = analyze_peak(occ, comps[0])
        row = {
            "source": src,
            "job": job,
            "regime": regime,
            "alpha": a,
            "L": L,
            "t": t,
            "P_global": P,
            "Q_global": Q,
            "lnA_S": lnA_S,
        }
        for k, v in res.items():
            if k not in ("ring_stats", "cuts_par", "cuts_perp"):
                row[k] = v
        summary_rows.append(row)
        by_regime[regime].append(row)
        if (idx + 1) % 50 == 0:
            print(f"  processed {idx+1}/{len(selected_runs)}", flush=True)

    # Write CSV summary
    csv_path = DATA / "island_morphology_summary.csv"
    fieldnames = list(summary_rows[0].keys())
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(summary_rows)
    print(f"\nWrote {len(summary_rows)} rows to {csv_path}\n")

    # Print regime-by-regime summary table
    regimes_order = [
        "frozen_multi_pile",
        "escaping_multi_pile",
        "antiparallel_lanes",
        "escaping_super_pile",
        "transitional_mixed",
        "bisector_clustered_flock",
        "homogeneous_1ch_flock",
    ]
    print("=== REGIME MORPHOLOGY & ASYMMETRY SUMMARY (medians across sampled runs) ===")
    hdr = (
        f"{'Regime':25} {'N':>3} {'area':>5} {'r90':>5} {'sig||/⊥':>7} {'asp':>5} {'maj∠v':>6} "
        f"{'f_frt':>6} {'s̄||/σ':>7} {'|f_L-.5|':>8} {'V_mir':>6} {'V_m1fb':>6} {'V_m2':>6} "
        f"{'C_mir':>6} {'C_w.5':>6} {'C_w1.5':>6} {'e_w.5':>6} {'e_w1.5':>6} {'pk1.5':>6} {'par/⊥C':>7}"
    )
    print(hdr)
    print("-" * len(hdr))
    for reg in regimes_order:
        rs = by_regime.get(reg, [])
        if not rs:
            continue
        med = lambda k: float(np.median([r[k] for r in rs]))
        med_abs_lr = float(np.median([abs(r["f_left"] - 0.5) for r in rs]))
        print(
            f"{reg:25} {len(rs):3d} {med('area'):5.0f} {med('r90'):5.1f} "
            f"{med('par_perp_ratio'):7.2f} {med('aspect_inertia'):5.2f} {med('major_vs_v_deg'):6.1f} "
            f"{med('f_front'):6.3f} {med('mean_par_norm'):7.2f} {med_abs_lr:8.3f} "
            f"{med('frac_var_mirror'):6.3f} {med('frac_var_m1_fb'):6.3f} {med('frac_var_m2'):6.3f} "
            f"{med('mirror_fb_contrast'):6.3f} {med('cut_w0.5_fb_contrast'):6.3f} {med('cut_w1.5_fb_contrast'):6.3f} "
            f"{med('cut_w0.5_empty'):6.3f} {med('cut_w1.5_empty'):6.3f} {med('cut_w1.5_peak_pres'):6.3f} "
            f"{med('cone_par_over_perp'):7.2f}"
        )

    # Also inspect on-axis (dist_to_axis < 5 deg) vs bisector (dist_to_axis > 20 deg) empty bin rates!
    print("\n=== LATTICE SAMPLING EFFECT: ON-AXIS (<5 deg) vs BISECTOR (>20 deg) ===")
    for label, cond in [
        ("On-axis (|θ mod 60°| < 5°)", lambda r: r["dist_to_axis_deg"] < 5.0 and r["regime"] != "homogeneous_1ch_flock"),
        ("Off-axis / Bisector (> 20°)", lambda r: r["dist_to_axis_deg"] > 20.0 and r["regime"] != "homogeneous_1ch_flock"),
    ]:
        rs = [r for r in summary_rows if cond(r)]
        if not rs:
            continue
        print(
            f"  {label:30s} n={len(rs):3d}: "
            f"empty(par w=0.5)={np.mean([r['cut_w0.5_empty'] for r in rs]):.3f}, "
            f"empty(par w=1.5)={np.mean([r['cut_w1.5_empty'] for r in rs]):.3f}, "
            f"empty(perp w=0.5)={np.mean([r['cut_perp_w0.5_empty'] for r in rs]):.3f}, "
            f"empty(perp w=1.5)={np.mean([r['cut_perp_w1.5_empty'] for r in rs]):.3f}"
        )

    # Check minimum-image vs BFS match rate for non-wrapping islands
    non_wrap = [r for r in summary_rows if not r["wraps"]]
    mi_ok = sum(1 for r in non_wrap if r["mi_matches_bfs"])
    print(f"\nNon-wrapping islands: {mi_ok}/{len(non_wrap)} match BFS unwrap identically under Voronoi min-image.")

    # Save detailed specimen profiles for 8 canonical islands across all regimes for deep inspection + Fig 4
    specimen_specs = [
        ("frozen_L90_a0", "size", "both-L90-a0-d0.4-seed12345", 320000),
        ("frozen_L120_a0.7", "size", "both-L120-a0.7-d0.4-seed12345", 1000000),
        ("escaping_L90_a0.8_2.56M", "side-a0.8", "both-L90-a0.8-d0.4-seed12345", 2560000),
        ("antiparallel_L180_a0.85", "size", "both-L180-a0.85-d0.4-seed12345", 1280000),
        ("superpile_L480_a0.88", "size", "both-L480-a0.88-d0.4-seed12345", 1280000),
        ("transitional_L120_a0.88", "size", "both-L120-a0.88-d0.4-seed12345", 1280000),
        ("bisector_L240_a0.94", "size", "both-L240-a0.94-d0.4-seed12345", 1280000),
        ("bisector_L240_a1.0", "size", "both-L240-a1-d0.4-seed12345", 1280000),
        ("homog_L90_a1.0", "size", "both-L90-a1-d0.4-seed12345", 1280000),
    ]
    specimens_out = []
    for tag, src, job, t in specimen_specs:
        meta = next(r for r in by_job[(src, job)] if int(r["t"]) == t)
        L = int(meta["L"])
        occ = load_lattice(path_map[(src, job, t)], L)
        comps = connected_components_top(occ.sum(axis=2), top_k=3)
        res = analyze_peak(occ, comps[0])
        res["tag"] = tag
        res["source"] = src
        res["job"] = job
        res["alpha"] = float(meta["alpha"])
        res["L"] = L
        res["t"] = t
        res["P_global"] = float(meta["P"])
        res["Q_global"] = float(meta["Q"])
        res["lnA_S"] = float(meta["lnA_minus_S"])
        res["top_islands"] = [
            {"mass": c["mass"], "area": c["area"], "nmax": c["nmax"], "wraps": c["wraps"]}
            for c in comps
        ]
        specimens_out.append(res)
        print(
            f"  Specimen {tag:25s}: nmax={res['nmax']:6d}, area={res['area']:5d}, r90={res['r90']:5.1f}, "
            f"sig||/⊥={res['par_perp_ratio']:4.2f}, maj∠v={res['major_vs_v_deg']:4.1f}°, "
            f"f_front={res['f_front']:.3f}, s̄||/σ={res['mean_par_norm']:+.2f}, "
            f"V_mir={res['frac_var_mirror']:.3f}, V_m2={res['frac_var_m2']:.3f}, "
            f"C_mir={res['mirror_fb_contrast']:.3f}, C_w0.5={res['cut_w0.5_fb_contrast']:.3f}, "
            f"C_w1.5={res['cut_w1.5_fb_contrast']:.3f}, par/⊥C={res['cone_par_over_perp']:.2f}"
        )

    spec_path = DATA / "island_morphology_specimens.json"
    spec_path.write_text(json.dumps(specimens_out, indent=2))
    print(f"\nWrote {spec_path}")


if __name__ == "__main__":
    main()
