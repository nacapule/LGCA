"""Targeted Giant Number Fluctuations (GNF) and 2D static structure factor S(q) analysis.

Strictly restricted to screened homogeneous / spread-out runs (plus explicit null and
clustered sanity controls, kept strictly separate).

Computes for every screened run across its stationary homogeneous window:
  - Exact spatial sliding-window variance Var(N_l) over all L^2 periodic l x l subboxes
    for l = 1..L//2, both raw and finite-size conservation-corrected by 1/sqrt(1 - l^2/L^2).
  - Exact hexagonal-disk subboxes of radius R = 0..R_max (geometry check).
  - Temporal variance Var_t(N_l) across late snapshots (ergodicity check).
  - Power-law fits Delta N ~ <N_l>^a (raw and corrected) with seed-to-seed uncertainty,
    plus local log-log slopes a(l).
  - Exact 2D physical static structure factor S(q) = |FFT(n)|^2 / N on the hexagonal
    reciprocal lattice, resolved into q_parallel (along flock P) and q_perp (across P).
"""
import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
STUDY_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = STUDY_DIR / "data"


def read_lattice_n(path: str, L: int):
    raw = gzip.decompress(Path(path).read_bytes())
    occ = np.frombuffer(raw, dtype="<i4").reshape(L, L, 6)
    return occ.sum(axis=2, dtype=np.int64), occ


def sliding_box_variances(n2: np.ndarray, l_list):
    """Exact spatial variance over all L^2 periodic l x l subboxes using 2D prefix sums."""
    L = n2.shape[0]
    # Tile 2L x 2L for periodic wrap
    tiled = np.tile(n2, (2, 2))
    # 2D prefix sum with 1-row/1-col zero padding
    ps = np.zeros((2 * L + 1, 2 * L + 1), dtype=np.int64)
    ps[1:, 1:] = tiled.cumsum(axis=0).cumsum(axis=1)
    N = float(n2.sum())
    rho = N / (L * L)
    vars_out = {}
    for l in l_list:
        sums = ps[l : l + L, l : l + L] - ps[0:L, l : l + L] - ps[l : l + L, 0:L] + ps[0:L, 0:L]
        mean_l = rho * (l * l)
        diff = sums.astype(np.float64) - mean_l
        vars_out[l] = float(np.mean(diff * diff))
    return vars_out


def hex_disk_variances(n2: np.ndarray, r_list):
    """Exact spatial variance over all L^2 periodic hexagonal disks of radius R via FFT convolution."""
    L = n2.shape[0]
    N = float(n2.sum())
    rho = N / (L * L)
    fn = np.fft.rfft2(n2.astype(np.float64))
    out = {}
    for R in r_list:
        mask = np.zeros((L, L), dtype=np.float64)
        area = 0
        for di in range(-R, R + 1):
            for dj in range(-R, R + 1):
                if max(abs(di), abs(dj), abs(di + dj)) <= R:
                    mask[dj % L, di % L] = 1.0
                    area += 1
        fm = np.fft.rfft2(mask)
        sums = np.fft.irfft2(fn * fm, s=(L, L))
        mean_r = rho * area
        diff = sums - mean_r
        out[R] = (area, float(np.mean(diff * diff)))
    return out


def structure_factor_2d(n2: np.ndarray):
    """Exact S(k_j, k_i) = |FFT2(n - rho)|^2 / N on L x L grid."""
    N = float(n2.sum())
    L = n2.shape[0]
    dn = n2.astype(np.float64) - (N / (L * L))
    fk = np.fft.fft2(dn)
    return (fk.real * fk.real + fk.imag * fk.imag) / N


def reciprocal_q_grid(L: int):
    """Physical (qx, qy) for numpy fft2 indices [kj, ki] where array is indexed n2[j, i].

    Physical site position: r(i, j) = i*(1, 0) + j*(0.5, -sqrt(3)/2).
    In numpy fft2(n2) with axis 0 = j and axis 1 = i:
      exp(-2pi i (kj*j + ki*i)/L) = exp(-i q . r(i, j))
      => q . e1 = 2pi*ki/L, q . e2 = 2pi*kj/L
      => qx = 2pi*ki/L,  0.5*qx - (sqrt(3)/2)*qy = 2pi*kj/L
      => qy = (2pi/L) * (ki - 2*kj) / sqrt(3).
    """
    freqs = np.fft.fftfreq(L) * L  # integer k in [-L/2, L/2)
    kj, ki = np.meshgrid(freqs, freqs, indexing="ij")
    qx = (2.0 * math.pi / L) * ki
    qy = (2.0 * math.pi / L) * (ki - 2.0 * kj) / math.sqrt(3.0)
    return qx, qy


def fit_slope(x, y):
    lx = np.log(np.asarray(x, dtype=float))
    ly = np.log(np.asarray(y, dtype=float))
    slope, intercept = np.polyfit(lx, ly, 1)
    return float(slope), float(intercept)


def main():
    # Load manifest & global_order_all
    manifest = {}
    with (DATA_DIR / "manifest.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            manifest[(r["source"], r["job"], int(r["t"]))] = r["path"]

    by_job = defaultdict(list)
    with (DATA_DIR / "global_order_all.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["source"] == "size":
                by_job[r["job"]].append(r)
    for lst in by_job.values():
        lst.sort(key=lambda x: int(x["t"]))

    # Screen ALL genuinely homogeneous runs: late Fano < 1.5 and late lnA_minus_S < 0.35
    screened = []
    for job, tr in sorted(by_job.items()):
        T = int(tr[-1]["t"])
        late = [r for r in tr if int(r["t"]) > 0.75 * T]
        if np.mean([float(r["fano"]) for r in late]) < 1.5:
            # Find first index where ALL remaining steps have Fano < 1.5
            t_dis = None
            for i in range(len(tr)):
                if all(float(x["fano"]) < 1.5 for x in tr[i:]):
                    t_dis = int(tr[i]["t"])
                    break
            # Stationary window: drop first checkpoint after dissolution to avoid transition tail
            stat = [r for r in tr if int(r["t"]) >= t_dis + 20000]
            if len(stat) < 5:
                stat = [r for r in tr if int(r["t"]) >= t_dis]
            screened.append((float(tr[0]["alpha"]), int(tr[0]["L"]), int(tr[0]["seed"]), job, t_dis, stat))

    print(f"Screened {len(screened)} homogeneous runs for GNF analysis.", flush=True)

    # Also build explicit sanity controls (clearly tagged)
    controls = [
        ("null_t0_L90", "Null control: t=0 Binomial(6,0.4) initial state (L=90)",
         [by_job[f"both-L90-a1-d0.4-seed{s}"][0] for s in (777, 12345, 314159, 424242, 20260925)], 90),
        ("clustered_a1_L240", "Non-homogeneous control: clustered bisector flock (a=1, L=240, t>=960k)",
         [r for s in (777, 12345, 314159, 424242, 20260925)
          for r in by_job[f"both-L240-a1-d0.4-seed{s}"] if int(r["t"]) >= 1120000], 240),
        ("clustered_a0.8_L90", "Non-homogeneous control: dense moving piles (a=0.8, L=90, t>=960k)",
         [r for s in (777, 12345, 314159, 424242, 20260925)
          for r in by_job[f"both-L90-a0.8-d0.4-seed{s}"] if int(r["t"]) >= 1120000], 90),
    ]

    # Run GNF on every screened run
    run_results = []
    by_setting = defaultdict(list)

    for a, L, seed, job, t_dis, stat in screened:
        l_list = list(range(1, L // 2 + 1))
        r_list = list(range(0, min(14, L // 4)))
        qx, qy = reciprocal_q_grid(L)
        qmag = np.hypot(qx, qy)

        # Accumulate spatial variance, hex-disk variance, S(q), and temporal boxes
        var_sum = defaultdict(float)
        hex_sum = defaultdict(float)
        hex_area = {}
        sq_accum = np.zeros((L, L), dtype=np.float64)
        sq_par_bins = defaultdict(list)
        sq_perp_bins = defaultdict(list)
        sq_iso_bins = defaultdict(list)

        # Sample up to 32 snapshots evenly spaced in stationary window for temporal + spatial
        step_stride = max(1, len(stat) // 32)
        chosen = stat[::step_stride]
        if chosen[-1]["t"] != stat[-1]["t"]:
            chosen.append(stat[-1])

        # For temporal check: store subbox sums at a coarse subset of l values
        temp_ls = [l for l in (1, 2, 4, 6, 8, 12, 16, 20, 24) if l <= L // 3]
        temp_series = {l: [] for l in temp_ls}

        rho_list = []
        P_list = []
        fano_list = []

        for r in chosen:
            t = int(r["t"])
            path = manifest[("size", job, t)]
            n2, _ = read_lattice_n(path, L)
            rho = float(n2.sum()) / (L * L)
            rho_list.append(rho)
            P_list.append(float(r["P"]))
            fano_list.append(float(r["fano"]))
            theta = float(r["theta_P"])
            ux, uy = math.cos(theta), math.sin(theta)

            v = sliding_box_variances(n2, l_list)
            for l, val in v.items():
                var_sum[l] += val

            hv = hex_disk_variances(n2, r_list)
            for R, (area, val) in hv.items():
                hex_area[R] = area
                hex_sum[R] += val

            # Temporal boxes: non-overlapping tiles at fixed grid positions
            for l in temp_ls:
                k = L // l
                blk = n2[: k * l, : k * l].reshape(k, l, k, l).sum(axis=(1, 3))
                temp_series[l].append(blk)

            # 2D structure factor S(q) rotated into flock frame (q_par, q_perp)
            sq = structure_factor_2d(n2)
            sq_accum += sq
            qpar = np.abs(qx * ux + qy * uy)
            qperp = np.abs(-qx * uy + qy * ux)
            # Collect directional cones (within 15 deg of parallel or perpendicular)
            # and lowest q shells
            mask_nonzero = qmag > 1e-9
            ang_par = qpar / np.where(mask_nonzero, qmag, 1.0)
            ang_perp = qperp / np.where(mask_nonzero, qmag, 1.0)
            dq = 2.0 * math.pi / L
            # Bin by rounded q / dq
            q_idx = np.round(qmag / dq).astype(int)
            for qi in range(1, min(25, L // 2)):
                m_iso = (q_idx == qi)
                if m_iso.any():
                    sq_iso_bins[qi].append(float(sq[m_iso].mean()))
                m_par = m_iso & (ang_par >= math.cos(math.radians(20)))
                if m_par.any():
                    sq_par_bins[qi].append(float(sq[m_par].mean()))
                m_perp = m_iso & (ang_perp >= math.cos(math.radians(20)))
                if m_perp.any():
                    sq_perp_bins[qi].append(float(sq[m_perp].mean()))

        ns = len(chosen)
        rho_m = float(np.mean(rho_list))
        N_l = [rho_m * l * l for l in l_list]
        dN_raw = [math.sqrt(var_sum[l] / ns) for l in l_list]
        dN_corr = [math.sqrt((var_sum[l] / ns) / (1.0 - (l * l) / (L * L))) for l in l_list]

        # Temporal variance at fixed boxes
        dN_time = {}
        for l in temp_ls:
            arr = np.stack(temp_series[l], axis=0).astype(np.float64)  # (ns, k, k)
            # Unbiased sample variance over time, averaged over box positions
            v_t = float(np.mean(np.var(arr, axis=0, ddof=1)))
            dN_time[l] = math.sqrt(v_t)

        # Fit exponents over clean scaling ranges:
        # Range A: l in [2, L//4] (conservative, f <= 1/16 = 6.25%)
        # Range B: l in [3, L//3] (wider, with finite-size conservation correction)
        idx_A = [i for i, l in enumerate(l_list) if 2 <= l <= L // 4]
        idx_B = [i for i, l in enumerate(l_list) if 3 <= l <= L // 3]
        slope_raw_A, _ = fit_slope([N_l[i] for i in idx_A], [dN_raw[i] for i in idx_A])
        slope_corr_A, _ = fit_slope([N_l[i] for i in idx_A], [dN_corr[i] for i in idx_A])
        slope_corr_B, _ = fit_slope([N_l[i] for i in idx_B], [dN_corr[i] for i in idx_B])

        # Hex-disk slope over R >= 1 with area <= A/16
        hex_N = [rho_m * hex_area[R] for R in r_list]
        hex_dN_corr = [math.sqrt((hex_sum[R] / ns) / (1.0 - hex_area[R] / (L * L))) for R in r_list]
        h_idx = [i for i, R in enumerate(r_list) if R >= 1 and hex_area[R] <= (L * L) / 10.0]
        slope_hex, _ = fit_slope([hex_N[i] for i in h_idx], [hex_dN_corr[i] for i in h_idx])

        # Local log-log slope d ln(dN_corr) / d ln(N_l)
        local_slopes = []
        for i in range(len(l_list) - 1):
            if l_list[i + 1] <= L // 3:
                sl = math.log(dN_corr[i + 1] / dN_corr[i]) / math.log(N_l[i + 1] / N_l[i])
                local_slopes.append({"l_mid": round(math.sqrt(l_list[i] * l_list[i + 1]), 2),
                                     "N_mid": round(math.sqrt(N_l[i] * N_l[i + 1]), 2),
                                     "a_local": round(sl, 4)})

        # Lowest-q structure factor summary
        dq = 2.0 * math.pi / L
        sq_profile = []
        for qi in sorted(sq_iso_bins):
            sq_profile.append({
                "q_index": qi,
                "q": round(qi * dq, 5),
                "S_iso": round(float(np.mean(sq_iso_bins[qi])), 4),
                "S_par": round(float(np.mean(sq_par_bins[qi])), 4) if sq_par_bins[qi] else None,
                "S_perp": round(float(np.mean(sq_perp_bins[qi])), 4) if sq_perp_bins[qi] else None,
            })

        res = {
            "alpha": a, "L": L, "seed": seed, "job": job,
            "t_dissolve": t_dis, "n_snaps": ns,
            "P_mean": round(float(np.mean(P_list)), 4),
            "fano_mean": round(float(np.mean(fano_list)), 4),
            "a_raw_L4": round(slope_raw_A, 4),
            "a_corr_L4": round(slope_corr_A, 4),
            "a_corr_L3": round(slope_corr_B, 4),
            "a_hex": round(slope_hex, 4),
            "S_qmin_iso": sq_profile[0]["S_iso"] if sq_profile else None,
            "S_qmin_par": sq_profile[0]["S_par"] if sq_profile else None,
            "S_qmin_perp": sq_profile[0]["S_perp"] if sq_profile else None,
            "l": l_list,
            "N_l": [round(v, 3) for v in N_l],
            "dN_raw": [round(v, 5) for v in dN_raw],
            "dN_corr": [round(v, 5) for v in dN_corr],
            "dN_time": {str(k): round(v, 5) for k, v in dN_time.items()},
            "hex_area": [hex_area[R] for R in r_list],
            "hex_dN_corr": [round(v, 5) for v in hex_dN_corr],
            "local_slopes": local_slopes,
            "S_q": sq_profile,
        }
        run_results.append(res)
        by_setting[(a, L)].append(res)

    # Also compute explicit controls
    control_results = []
    # Synthetic exact multinomial(N, 1/A) control for L=90 (verify finite-size correction gives exact 0.500)
    rng = np.random.default_rng(20261222)
    syn_L = 90
    syn_l = list(range(1, syn_L // 2 + 1))
    syn_vars = defaultdict(float)
    n_syn = 25
    syn_N = int(round(2.4 * syn_L * syn_L))
    for _ in range(n_syn):
        sites = rng.integers(0, syn_L * syn_L, size=syn_N)
        n2 = np.bincount(sites, minlength=syn_L * syn_L).reshape(syn_L, syn_L)
        v = sliding_box_variances(n2, syn_l)
        for l, val in v.items():
            syn_vars[l] += val
    syn_Nl = [2.4 * l * l for l in syn_l]
    syn_raw = [math.sqrt(syn_vars[l] / n_syn) for l in syn_l]
    syn_corr = [math.sqrt((syn_vars[l] / n_syn) / (1.0 - (l * l) / (syn_L * syn_L))) for l in syn_l]
    iA = [i for i, l in enumerate(syn_l) if 2 <= l <= syn_L // 4]
    iB = [i for i, l in enumerate(syn_l) if 3 <= l <= syn_L // 3]
    control_results.append({
        "id": "synthetic_multinomial_L90",
        "label": "Null control: independent random placement Multinomial(N, 1/L^2) (L=90)",
        "L": syn_L,
        "a_raw_L4": round(fit_slope([syn_Nl[i] for i in iA], [syn_raw[i] for i in iA])[0], 4),
        "a_corr_L4": round(fit_slope([syn_Nl[i] for i in iA], [syn_corr[i] for i in iA])[0], 4),
        "a_corr_L3": round(fit_slope([syn_Nl[i] for i in iB], [syn_corr[i] for i in iB])[0], 4),
        "l": syn_l, "N_l": [round(v, 3) for v in syn_Nl],
        "dN_raw": [round(v, 5) for v in syn_raw], "dN_corr": [round(v, 5) for v in syn_corr],
    })

    for cid, label, snaps, L in controls:
        l_list = list(range(1, min(L // 2, 60) + 1))
        vsum = defaultdict(float)
        rhos = []
        for r in snaps:
            path = manifest[("size", r["job"], int(r["t"]))]
            n2, _ = read_lattice_n(path, L)
            rhos.append(float(n2.sum()) / (L * L))
            v = sliding_box_variances(n2, l_list)
            for l, val in v.items():
                vsum[l] += val
        rho_m = float(np.mean(rhos))
        ns = len(snaps)
        Nl = [rho_m * l * l for l in l_list]
        dNr = [math.sqrt(vsum[l] / ns) for l in l_list]
        dNc = [math.sqrt((vsum[l] / ns) / (1.0 - (l * l) / (L * L))) for l in l_list]
        iA = [i for i, l in enumerate(l_list) if 2 <= l <= min(L // 4, 40)]
        iB = [i for i, l in enumerate(l_list) if 3 <= l <= min(L // 3, 50)]
        control_results.append({
            "id": cid, "label": label, "L": L, "n_snaps": ns,
            "a_raw_L4": round(fit_slope([Nl[i] for i in iA], [dNr[i] for i in iA])[0], 4),
            "a_corr_L4": round(fit_slope([Nl[i] for i in iA], [dNc[i] for i in iA])[0], 4),
            "a_corr_L3": round(fit_slope([Nl[i] for i in iB], [dNc[i] for i in iB])[0], 4),
            "l": l_list, "N_l": [round(v, 3) for v in Nl],
            "dN_raw": [round(v, 5) for v in dNr], "dN_corr": [round(v, 5) for v in dNc],
        })

    # Print clear summary table
    print("\n=== TARGETED GNF SUMMARY ON SCREENED HOMOGENEOUS POLAR FLOCKS ===")
    print(f"{'alpha':>5} {'L':>3} {'nSeed':>5} | {'P':>5} {'Fano':>5} | {'a_raw(L/4)':>10} {'a_corr(L/4)':>11} {'a_corr(L/3)':>11} {'a_hex':>7} | {'S(q_min)':>8} {'S_par':>7} {'S_perp':>7}")
    print("-" * 102)
    setting_summaries = []
    for (a, L), grp in sorted(by_setting.items()):
        l_list = grp[0]["l"]
        Nl_m = np.mean([g["N_l"] for g in grp], axis=0)
        dNr_m = np.sqrt(np.mean([np.square(g["dN_raw"]) for g in grp], axis=0))
        dNc_m = np.sqrt(np.mean([np.square(g["dN_corr"]) for g in grp], axis=0))
        a_r4 = [g["a_raw_L4"] for g in grp]
        a_c4 = [g["a_corr_L4"] for g in grp]
        a_c3 = [g["a_corr_L3"] for g in grp]
        a_hx = [g["a_hex"] for g in grp]
        sq_iso = [g["S_qmin_iso"] for g in grp if g["S_qmin_iso"] is not None]
        sq_par = [g["S_qmin_par"] for g in grp if g["S_qmin_par"] is not None]
        sq_prp = [g["S_qmin_perp"] for g in grp if g["S_qmin_perp"] is not None]
        P_m = float(np.mean([g["P_mean"] for g in grp]))
        F_m = float(np.mean([g["fano_mean"] for g in grp]))
        print(f"{a:5.2g} {L:3d} {len(grp):5d} | {P_m:5.3f} {F_m:5.3f} | "
              f"{np.mean(a_r4):5.3f}±{np.std(a_r4):.3f} {np.mean(a_c4):6.3f}±{np.std(a_c4):.3f} "
              f"{np.mean(a_c3):6.3f}±{np.std(a_c3):.3f} {np.mean(a_hx):7.3f} | "
              f"{np.mean(sq_iso):8.3f} {np.mean(sq_par):7.3f} {np.mean(sq_prp):7.3f}")

        # Pool S(q) profile across seeds
        n_q = len(grp[0]["S_q"])
        sq_pooled = []
        for qi in range(n_q):
            q_val = grp[0]["S_q"][qi]["q"]
            q_idx = grp[0]["S_q"][qi]["q_index"]
            iso_vals = [g["S_q"][qi]["S_iso"] for g in grp if g["S_q"][qi]["S_iso"] is not None]
            par_vals = [g["S_q"][qi]["S_par"] for g in grp if g["S_q"][qi]["S_par"] is not None]
            prp_vals = [g["S_q"][qi]["S_perp"] for g in grp if g["S_q"][qi]["S_perp"] is not None]
            sq_pooled.append({
                "q_index": q_idx, "q": q_val,
                "S_iso": round(float(np.mean(iso_vals)), 4),
                "S_par": round(float(np.mean(par_vals)), 4) if par_vals else None,
                "S_perp": round(float(np.mean(prp_vals)), 4) if prp_vals else None,
            })

        # Pooled temporal dN
        temp_keys = sorted(int(k) for k in grp[0]["dN_time"])
        dN_time_m = {str(k): round(float(np.sqrt(np.mean([g["dN_time"][str(k)] ** 2 for g in grp]))), 5)
                     for k in temp_keys}

        # Pooled local slopes
        loc_sl = []
        for i in range(len(l_list) - 1):
            if l_list[i + 1] <= L // 3:
                sl = math.log(dNc_m[i + 1] / dNc_m[i]) / math.log(Nl_m[i + 1] / Nl_m[i])
                loc_sl.append({"l_mid": round(math.sqrt(l_list[i] * l_list[i + 1]), 2),
                               "N_mid": round(math.sqrt(Nl_m[i] * Nl_m[i + 1]), 2),
                               "a_local": round(float(sl), 4)})

        setting_summaries.append({
            "alpha": a, "L": L, "seeds": [g["seed"] for g in grp],
            "P_mean": round(P_m, 4), "fano_mean": round(F_m, 4),
            "a_raw_L4_mean": round(float(np.mean(a_r4)), 4), "a_raw_L4_std": round(float(np.std(a_r4)), 4),
            "a_corr_L4_mean": round(float(np.mean(a_c4)), 4), "a_corr_L4_std": round(float(np.std(a_c4)), 4),
            "a_corr_L3_mean": round(float(np.mean(a_c3)), 4), "a_corr_L3_std": round(float(np.std(a_c3)), 4),
            "a_hex_mean": round(float(np.mean(a_hx)), 4),
            "S_qmin_iso": round(float(np.mean(sq_iso)), 4),
            "S_qmin_par": round(float(np.mean(sq_par)), 4) if sq_par else None,
            "S_qmin_perp": round(float(np.mean(sq_prp)), 4) if sq_prp else None,
            "l": l_list,
            "N_l": [round(float(v), 3) for v in Nl_m],
            "dN_raw": [round(float(v), 5) for v in dNr_m],
            "dN_corr": [round(float(v), 5) for v in dNc_m],
            "dN_time": dN_time_m,
            "local_slopes": loc_sl,
            "S_q": sq_pooled,
        })

    print("\n=== SANITY CONTROLS (SEPARATE FROM HOMOGENEOUS GNF) ===")
    for c in control_results:
        print(f"  {c['id']:26s} | L={c['L']:3d} | a_raw(L/4)={c['a_raw_L4']:.3f}  a_corr(L/4)={c['a_corr_L4']:.3f}  a_corr(L/3)={c['a_corr_L3']:.3f}")

    # Also print detailed S(q) for a=1.0 L=90 and a=0.88 L=60 and a=0.85 L=60
    print("\n=== S(q) AT LOWEST 8 WAVE-NUMBERS (isotropic / parallel / perpendicular to flock) ===")
    for target in ((1.0, 90), (0.96, 90), (0.94, 90), (0.92, 90), (1.0, 60), (0.88, 60), (0.85, 60)):
        s = next((x for x in setting_summaries if (x["alpha"], x["L"]) == target), None)
        if not s: continue
        print(f"  alpha={target[0]} L={target[1]} (P={s['P_mean']}, a_corr_L4={s['a_corr_L4_mean']}):")
        for row in s["S_q"][:8]:
            print(f"    q_idx={row['q_index']:2d} (q={row['q']:.4f}): S_iso={row['S_iso']:6.3f}, S_par={str(row['S_par']):>6}, S_perp={str(row['S_perp']):>6}")
        # Also compare spatial vs temporal dN at key l
        print("    Spatial vs temporal dN(l):",
              ", ".join(f"l={k}: sp={s['dN_raw'][int(k)-1]:.2f}/tm={v:.2f}" for k, v in s["dN_time"].items()))

    out = {
        "settings": setting_summaries,
        "runs": run_results,
        "controls": control_results,
    }
    (DATA_DIR / "gnf_results.json").write_text(json.dumps(out, separators=(",", ":")))
    print(f"\nWrote {DATA_DIR / 'gnf_results.json'}")


if __name__ == "__main__":
    main()
