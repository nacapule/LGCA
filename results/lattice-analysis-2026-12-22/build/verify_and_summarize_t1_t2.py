"""Verify scan_lattices outputs and compute global order (P, Q, band) and occupancy (P(n,t), P(m,t)) summaries."""
import csv
import gzip
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
STUDY_DIR = Path(__file__).resolve().parents[1]
BUILD_DIR = STUDY_DIR / "build"
DATA_DIR = STUDY_DIR / "data"


def verify_against_oracle_and_entropy(rows):
    print("=== VERIFICATION ===", flush=True)
    # 1. Verify side-a0.8 matches size identically on t <= 1,280,000
    by_key = {}
    for r in rows:
        by_key[(r["source"], r["job"], r["t"])] = r
    overlap_checked = 0
    for r in rows:
        if r["source"] == "side-a0.8" and r["t"] <= 1280000:
            base = by_key.get(("size", r["job"], r["t"]))
            assert base is not None, f"Missing base row for {r['job']} t={r['t']}"
            for col in ("N", "nmax", "kmax", "occupied", "P", "Q", "S", "band", "fano", "tvd_binom"):
                assert abs(r[col] - base[col]) < 1e-12, f"Mismatch {col} on {r['job']} t={r['t']}: {r[col]} vs {base[col]}"
            overlap_checked += 1
    print(f"[PASS] side-a0.8 vs size overlap: {overlap_checked} checkpoints match to <1e-12", flush=True)

    # 2. Cross-check against verify_oracle (verbatim native Lgca::measure + Lgca::band + Measurer::measure)
    manifest = {}
    with (DATA_DIR / "manifest.tsv").open() as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for m in rdr:
            manifest[(m["source"], m["job"], int(m["t"]))] = m["path"]

    test_cases = [
        ("size", "both-L60-a0.8-d0.4-seed12345", 0),
        ("size", "both-L60-a0.8-d0.4-seed12345", 1280000),
        ("size", "both-L90-a1-d0.4-seed12345", 1280000),
        ("size", "both-L90-a0.5-d0.4-seed12345", 1280000),
        ("size", "both-L240-a0.94-d0.4-seed12345", 1280000),
        ("size", "both-L480-a0.88-d0.4-seed12345", 1280000),
        ("side-a0.8", "both-L90-a0.8-d0.4-seed12345", 2560000),
    ]
    oracle_bin = str(BUILD_DIR / "verify_oracle")
    max_err = defaultdict(float)
    for key in test_cases:
        r = by_key[key]
        path = manifest[key]
        out = subprocess.check_output([oracle_bin, str(r["L"]), path], text=True).strip()
        kv = dict(tok.split("=") for tok in out.split())
        checks = {
            "P": (r["P"], float(kv["P_ref"])),
            "P_meas": (r["P"], float(kv["P_meas"])),
            "Q": (r["Q"], float(kv["Q_ref"])),
            "S": (r["S"], float(kv["S_ref"])),
            "band": (r["band"], float(kv["band_ref"])),
            "localPolar": (r["localPolar"], float(kv["localPolar"])),
            "weightedLocalPolar": (r["weightedLocalPolar"], float(kv["weightedLocalPolar"])),
            "effArea": (r["effArea"], float(kv["effArea"])),
        }
        for name, (got, ref) in checks.items():
            err = abs(got - ref)
            scale = max(1.0, abs(ref))
            assert err / scale < 1e-8, f"Oracle mismatch on {key} {name}: got={got} ref={ref}"
            max_err[name] = max(max_err[name], err / scale)
    print("[PASS] Native oracle cross-check on 7 diverse lattices (max rel err):",
          {k: f"{v:.2e}" for k, v in max_err.items()}, flush=True)

    # 3. Cross-check spatial entropy S against published island-study entropy-page.json
    ep_path = ROOT / "results" / "islands-2026-11-17" / "entropy-page.json"
    if not ep_path.exists():
        ep_path = ROOT / "results" / "islands-2026-11-14" / "entropy-page.json"
    if ep_path.exists():
        ep = json.loads(ep_path.read_text())["entries"]
        # Canonical map: prefer side-a0.8 for extended runs
        canon = {}
        for r in rows:
            if r["source"] == "size":
                canon[(r["alpha"], r["L"], r["seed"], r["t"])] = r
        for r in rows:
            if r["source"] == "side-a0.8":
                canon[(r["alpha"], r["L"], r["seed"], r["t"])] = r
        checked_ent = 0
        max_s_diff = 0.0
        for e in ep:
            a, L = float(e["alpha"]), int(e["L"])
            for si, seed in enumerate(e["seeds"]):
                for ti, t in enumerate(e["steps"]):
                    r = canon.get((a, L, int(seed), int(t)))
                    if r is not None:
                        diff = abs(r["S"] - e["S"][si][ti])
                        max_s_diff = max(max_s_diff, diff)
                        assert diff < 2e-5, f"Entropy diff {diff} at a={a} L={L} seed={seed} t={t}"
                        checked_ent += 1
        print(f"[PASS] Spatial entropy S vs published entropy-page.json: {checked_ent} points, max |diff|={max_s_diff:.2e}", flush=True)


def load_rows():
    rows = []
    int_cols = {"L", "seed", "t", "N", "nmax", "kmax", "occupied", "islandMass", "islandArea",
                "wraps", "first_zero_n", "gap_lo", "gap_hi", "detached_sites",
                "top1", "top2", "top3", "top4", "top5"}
    float_cols = {"alpha", "P", "theta_P", "Q", "localPolar", "weightedLocalPolar",
                  "S", "lnA_minus_S", "band", "effArea", "islandPolar",
                  "fano", "skew", "ex_kurt", "tvd_binom", "tvd_poisson",
                  "kl_binom", "kl_poisson", "p0", "p1", "detached_mass_frac"}
    with (DATA_DIR / "global_order_all.tsv").open() as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for raw in rdr:
            r = {"source": raw["source"], "job": raw["job"]}
            for c in int_cols:
                r[c] = int(raw[c]) if raw[c] != "" else 0
            for c in float_cols:
                r[c] = float(raw[c]) if raw[c] != "" else float("nan")
            rows.append(r)
    return rows


def canonical_runs(rows):
    """Return 481 canonical runs (using side-a0.8 for a=0.8 L=60,90 to 2.56M) grouped by job."""
    by_job_src = defaultdict(list)
    for r in rows:
        by_job_src[(r["source"], r["job"])].append(r)
    side_jobs = {job for src, job in by_job_src if src == "side-a0.8"}
    runs = {}
    for (src, job), lst in by_job_src.items():
        if src == "size" and job in side_jobs:
            continue
        lst.sort(key=lambda x: x["t"])
        runs[job] = lst
    return runs


def summarize_task1(runs):
    """Aggregate global P, Q, localPolar, weightedLocalPolar, islandPolar, lnA-S, band by (alpha, L)."""
    groups = defaultdict(list)
    for job, traj in runs.items():
        r0 = traj[0]
        groups[(r0["alpha"], r0["L"])].append(traj)

    late_rows = []
    time_series = []

    print("\n=== TASK 1: LATE GLOBAL ORDER BY (alpha, L) [last quarter 0.75T < t <= T] ===")
    print(f"{'alpha':>5} {'L':>4} {'T':>6} {'nS':>2} | {'P':>6} {'±':>5} | {'Q':>6} | {'wLocP':>6} | {'islP':>6} | {'lnA-S':>6} | {'occ%':>5} | {'band':>5} | {'Fano':>8} | {'TVDb':>5} | regime")
    print("-" * 116)

    for (a, L), trajs in sorted(groups.items()):
        trajs.sort(key=lambda tr: tr[0]["seed"])
        T = trajs[0][-1]["t"]
        assert all(tr[-1]["t"] == T for tr in trajs), f"Mixed T for a={a} L={L}"
        steps = [r["t"] for r in trajs[0]]
        assert all([r["t"] for r in tr] == steps for tr in trajs), f"Mixed steps for a={a} L={L}"

        # Per-step seed summaries
        metrics = ("P", "Q", "weightedLocalPolar", "islandPolar", "lnA_minus_S", "band", "fano", "tvd_binom", "p0", "detached_mass_frac")
        ts_entry = {"alpha": a, "L": L, "T": T, "seeds": [tr[0]["seed"] for tr in trajs], "steps": steps}
        for m in metrics:
            arr = np.array([[r[m] for r in tr] for tr in trajs], dtype=float)
            ts_entry[m] = {
                "mean": [round(float(v), 5) for v in np.nanmean(arr, axis=0)],
                "min": [round(float(v), 5) for v in np.nanmin(arr, axis=0)],
                "max": [round(float(v), 5) for v in np.nanmax(arr, axis=0)],
            }
        # Also per-seed P and lnA-S so we can see seed splits
        ts_entry["P_seeds"] = [[round(float(r["P"]), 4) for r in tr] for tr in trajs]
        ts_entry["Q_seeds"] = [[round(float(r["Q"]), 4) for r in tr] for tr in trajs]
        ts_entry["lnA_S_seeds"] = [[round(float(r["lnA_minus_S"]), 4) for r in tr] for tr in trajs]
        time_series.append(ts_entry)

        # Late window (0.75 T < t <= T)
        seed_means = defaultdict(list)
        for tr in trajs:
            late = [r for r in tr if r["t"] > 0.75 * T]
            for m in ("P", "Q", "localPolar", "weightedLocalPolar", "islandPolar", "lnA_minus_S",
                      "band", "fano", "tvd_binom", "tvd_poisson", "kl_binom", "p0", "detached_mass_frac"):
                seed_means[m].append(float(np.nanmean([r[m] for r in late])))
            seed_means["occ_frac"].append(float(np.mean([r["occupied"] / (L * L) for r in late])))
            seed_means["nmax"].append(float(np.mean([r["nmax"] for r in late])))
            seed_means["nmax_frac"].append(float(np.mean([r["nmax"] / r["N"] for r in late])))

        Pm, Ps = float(np.mean(seed_means["P"])), float(np.std(seed_means["P"]))
        Qm = float(np.mean(seed_means["Q"]))
        wLm = float(np.mean(seed_means["weightedLocalPolar"]))
        iPm = float(np.mean(seed_means["islandPolar"]))
        entm = float(np.mean(seed_means["lnA_minus_S"]))
        occm = float(np.mean(seed_means["occ_frac"]))
        bandm = float(np.mean(seed_means["band"]))
        fanom = float(np.mean(seed_means["fano"]))
        tvdm = float(np.mean(seed_means["tvd_binom"]))

        # Diagnostic regime label calibrated to Poisson(2.4) baseline (lnA-S = 0.2334, Fano = 1.0)
        if Pm > 0.85 and Qm > 0.75 and entm < 0.35 and fanom < 1.5:
            regime = "HOMOG-FLOCK"
        elif entm < 0.35 and Pm <= 0.2:
            regime = "DISORDERED-GAS"
        elif Pm > 0.75 and Qm < 0.70 and entm >= 0.5:
            regime = "BISECTOR-CLUSTER"
        elif Pm > 0.70 and entm >= 0.35:
            regime = "POLAR-CLUSTER"
        elif Qm - Pm > 0.25:
            regime = "ANTIPARALLEL/NEM"
        elif wLm > 0.7 and Pm < 0.5:
            regime = "MULTI-PILE-UNALIGNED"
        else:
            regime = "MIXED/TRANSITIONAL"

        row_dict = {
            "alpha": a, "L": L, "T": T, "seeds": len(trajs),
            "P_mean": round(Pm, 5), "P_std": round(Ps, 5),
            "P_min": round(min(seed_means["P"]), 5), "P_max": round(max(seed_means["P"]), 5),
            "Q_mean": round(Qm, 5), "Q_std": round(float(np.std(seed_means["Q"])), 5),
            "localPolar_mean": round(float(np.mean(seed_means["localPolar"])), 5),
            "weightedLocalPolar_mean": round(wLm, 5),
            "islandPolar_mean": round(iPm, 5),
            "lnA_minus_S_mean": round(entm, 5),
            "lnA_minus_S_min": round(min(seed_means["lnA_minus_S"]), 5),
            "lnA_minus_S_max": round(max(seed_means["lnA_minus_S"]), 5),
            "occ_frac_mean": round(occm, 5),
            "band_mean": round(bandm, 5),
            "fano_mean": round(fanom, 4),
            "tvd_binom_mean": round(tvdm, 5),
            "kl_binom_mean": round(float(np.mean(seed_means["kl_binom"])), 5),
            "p0_mean": round(float(np.mean(seed_means["p0"])), 5),
            "nmax_mean": round(float(np.mean(seed_means["nmax"])), 2),
            "nmax_frac_mean": round(float(np.mean(seed_means["nmax_frac"])), 5),
            "detached_mass_frac_mean": round(float(np.mean(seed_means["detached_mass_frac"])), 5),
            "regime": regime,
        }
        late_rows.append(row_dict)

        if L in (60, 90, 240, 480, 720):
            print(f"{a:5.2g} {L:4d} {T//1000:5d}k {len(trajs):2d} | {Pm:6.3f} {Ps:5.3f} | {Qm:6.3f} | {wLm:6.3f} | {iPm:6.3f} | {entm:6.3f} | {100*occm:5.1f} | {bandm:5.3f} | {fanom:8.2f} | {tvdm:5.3f} | {regime}")

    # Write CSV + JSON
    with (DATA_DIR / "global_order_late_summary.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(late_rows[0].keys()))
        w.writeheader()
        w.writerows(late_rows)
    (DATA_DIR / "global_order_timeseries.json").write_text(json.dumps(time_series, separators=(",", ":")))

    # Also print individual seed breakdown for alpha >= 0.90 to spot spread-out / transitional seeds!
    print("\n=== INDIVIDUAL SEED LATE STATES FOR alpha >= 0.90 (and alpha = 0.88) ===")
    for (a, L), trajs in sorted(groups.items()):
        if a < 0.88:
            continue
        T = trajs[0][-1]["t"]
        parts = []
        for tr in sorted(trajs, key=lambda x: x[0]["seed"]):
            late = [r for r in tr if r["t"] > 0.75 * T]
            P_s = np.mean([r["P"] for r in late])
            Q_s = np.mean([r["Q"] for r in late])
            E_s = np.mean([r["lnA_minus_S"] for r in late])
            F_s = np.mean([r["fano"] for r in late])
            parts.append(f"s{tr[0]['seed']}:(P={P_s:.2f},Q={Q_s:.2f},E={E_s:.3f},F={F_s:.2f})")
        print(f"  a={a:g} L={L:3d} T={T//1000}k | " + "  ".join(parts))

    return late_rows, time_series


def summarize_task2():
    """Analyze P(n, t) vs Binomial/Poisson and island-mass P(m, t) from occupancy_slices.jsonl.gz."""
    print("\n=== TASK 2: OCCUPANCY P(n, t) & ISLAND-MASS P(m, t) ===", flush=True)
    # Load slices (deduplicate side-a0.8 vs size)
    slices_raw = []
    with gzip.open(DATA_DIR / "occupancy_slices.jsonl.gz", "rt") as f:
        for line in f:
            slices_raw.append(json.loads(line))

    side_jobs = {s["job"] for s in slices_raw if s["source"] == "side-a0.8"}
    slices = [s for s in slices_raw if not (s["source"] == "size" and s["job"] in side_jobs)]
    print(f"Loaded {len(slices)} canonical slice records across {len({s['job'] for s in slices})} runs.", flush=True)

    # Check exact Binomial vs Poisson difference and time evolution for representative settings
    by_setting_t = defaultdict(list)
    for s in slices:
        by_setting_t[(float(s["alpha"]), int(s["L"]), int(s["t"]))].append(s)

    # Print diagnostic summary for L=90 and L=240 across key alphas and times
    print("\n--- L=90 site-occupancy & island-mass detachment check across time ---")
    print(f"{'a':>4} {'t':>7} | {'P0':>6} {'Fano':>8} {'TVDb':>6} | {'n_max':>6} {'gap':>11} {'detM%':>6} | {'nIsl':>5} {'wraps':>5} {'m_top1':>7} {'m_top2':>7} {'a_top1':>6}")
    for a in (0.0, 0.5, 0.7, 0.78, 0.8, 0.85, 0.88, 0.9, 0.94, 0.96, 1.0):
        for t in (1000, 10000, 80000, 320000, 1000000, 1280000, 2560000):
            grp = by_setting_t.get((a, 90, t))
            if not grp:
                continue
            L = 90
            A = L * L
            p0s, fanos, tvds, nmaxs, detms, nisls, wraps, m1s, m2s, a1s = [], [], [], [], [], [], [], [], [], []
            gap_strs = []
            for s in grp:
                hist = dict(s["hist"])
                N = s["N"]
                rho = N / A
                p0s.append(hist.get(0, 0) / A)
                # Variance / Fano
                m2 = sum((cnt / A) * (n - rho) ** 2 for n, cnt in hist.items())
                fanos.append(m2 / rho)
                # TVD vs Binomial(N, 1/A)
                tvd = 0.0
                p = 1.0 / A
                ref_sum = 0.0
                for n in range(65):
                    pb = math.exp(math.lgamma(N + 1) - math.lgamma(n + 1) - math.lgamma(N - n + 1)
                                  + n * math.log(p) + (N - n) * math.log1p(-p)) if n <= N else 0.0
                    ref_sum += pb
                    tvd += abs(hist.get(n, 0) / A - pb)
                for n, cnt in hist.items():
                    if n >= 65:
                        tvd += cnt / A
                tvd = 0.5 * (tvd + max(0.0, 1.0 - ref_sum))
                tvds.append(tvd)
                nmaxs.append(s["nmax"])
                # Gap detection (largest log-ratio gap among occupied n >= 1)
                vals = sorted(n for n in hist if n >= 1)
                best_lr, glo, ghi = 0.0, 0, 0
                for i in range(len(vals) - 1):
                    if vals[i + 1] - vals[i] >= 2:
                        lr = math.log(vals[i + 1] / vals[i])
                        if lr > best_lr:
                            best_lr, glo, ghi = lr, vals[i], vals[i + 1]
                det_m = sum(n * cnt for n, cnt in hist.items() if ghi > 0 and n >= ghi) / N
                detms.append(det_m)
                gap_strs.append(f"{glo}-{ghi}" if ghi > 0 else "none")
                nisls.append(s["components"])
                # Top islands (combining single-site and multi-site)
                all_isl = [(m, 1, 0) for m, cnt in s["islands1"] for _ in range(min(cnt, 3))]
                all_isl.extend((m, ar, w) for m, ar, w in s["islandsM"])
                all_isl.sort(key=lambda x: (-x[0], -x[1]))
                wraps.append(1 if any(w for _, _, w in s["islandsM"]) else 0)
                m1s.append(all_isl[0][0] if all_isl else 0)
                a1s.append(all_isl[0][1] if all_isl else 0)
                m2s.append(all_isl[1][0] if len(all_isl) > 1 else 0)
            print(f"{a:4.2g} {t:7d} | {np.mean(p0s):6.3f} {np.mean(fanos):8.1f} {np.mean(tvds):6.3f} | "
                  f"{np.mean(nmaxs):6.0f} {gap_strs[0]:>11} {100*np.mean(detms):5.1f}% | "
                  f"{np.mean(nisls):5.1f} {sum(wraps):2d}/{len(wraps):<2d} {np.mean(m1s):7.0f} {np.mean(m2s):7.0f} {np.mean(a1s):6.1f}")

    # Also check L=240 & L=480 for alpha = 0.8, 0.88, 0.94, 0.96, 1.0
    print("\n--- L=240 and L=480 key slices (a = 0.8, 0.88, 0.94, 0.96, 1.0) ---")
    for L in (240, 480):
        A = L * L
        for a in (0.8, 0.88, 0.94, 0.96, 1.0):
            for t in (1000, 10000, 80000, 320000, 1280000):
                grp = by_setting_t.get((a, L, t))
                if not grp:
                    continue
                fanos, p0s, nmaxs, wraps, m1fracs = [], [], [], [], []
                for s in grp:
                    hist = dict(s["hist"])
                    N = s["N"]
                    rho = N / A
                    p0s.append(hist.get(0, 0) / A)
                    m2 = sum((cnt / A) * (n - rho) ** 2 for n, cnt in hist.items())
                    fanos.append(m2 / rho)
                    nmaxs.append(s["nmax"])
                    wraps.append(1 if any(w for _, _, w in s["islandsM"]) else 0)
                    m1 = max([m for m, _, _ in s["islandsM"]] + [m for m, _ in s["islands1"]], default=0)
                    m1fracs.append(m1 / N)
                print(f"  L={L:3d} a={a:4.2g} t={t:7d} | P0={np.mean(p0s):.3f} Fano={np.mean(fanos):9.2f} "
                      f"nmax={np.mean(nmaxs):7.0f} wraps={sum(wraps)}/{len(wraps)} topIsl/N={100*np.mean(m1fracs):5.1f}%")


def main():
    rows = load_rows()
    print(f"Loaded {len(rows)} rows from global_order_all.tsv", flush=True)
    verify_against_oracle_and_entropy(rows)
    runs = canonical_runs(rows)
    print(f"Canonical trajectories: {len(runs)} runs.", flush=True)
    summarize_task1(runs)
    summarize_task2()


if __name__ == "__main__":
    main()
