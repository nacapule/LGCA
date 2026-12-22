"""Package the 12 curated representative LGCA lattices (exact raw state-t*.bin.gz bytes,
SHA-256 verified against manifest.tsv) into curated_edificios.json for embedding in
results/lattice-analysis-2026-12-22/edificios-viewer.html.
"""
from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from analyze_island_shapes import analyze_peak, connected_components_top, load_lattice

STUDY = Path(__file__).resolve().parents[1]
DATA = STUDY / "data"

CURATED = [
    {
        "id": "frozen-a0-L90",
        "title": "Frozen towers",
        "regime": "Frozen multi-pile",
        "short": "α=0 · L=90",
        "source": "size",
        "job": "both-L90-a0-d0.4-seed12345",
        "t": 320000,
        "defaultScope": "peak",
        "defaultRadius": 12,
        "defaultCutW": 0.5,
        "note": "Many sharp, frozen multi-site towers pointing along all six directions (high local alignment, low global P and Q).",
    },
    {
        "id": "frozen-a0.7-L120",
        "title": "Oblique frozen piles",
        "regime": "Frozen multi-pile",
        "short": "α=0.7 · L=120",
        "source": "size",
        "job": "both-L120-a0.7-d0.4-seed12345",
        "t": 1000000,
        "defaultScope": "peak",
        "defaultRadius": 14,
        "defaultCutW": 0.5,
        "note": "Strong oblique quadrupole elongation (m=2 variance 70%): orthogonal ∥ and ⊥ cuts expose width anisotropy that radial averaging merges.",
    },
    {
        "id": "escape-a0.8-L90",
        "title": "Escaping twin towers (2.56M)",
        "regime": "Escaping / Antiparallel",
        "short": "α=0.8 · L=90",
        "source": "side-a0.8",
        "job": "both-L90-a0.8-d0.4-seed12345",
        "t": 2560000,
        "defaultScope": "peak",
        "defaultRadius": 14,
        "defaultCutW": 0.5,
        "note": "Extended 2.56M run collapsed onto one hexagonal axis (Q=1.000, P=0.080) with opposite-moving compact condensates.",
    },
    {
        "id": "antipar-a0.85-L180",
        "title": "Antiparallel super-piles",
        "regime": "Escaping / Antiparallel",
        "short": "α=0.85 · L=180",
        "source": "size",
        "job": "both-L180-a0.85-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 14,
        "defaultCutW": 0.5,
        "note": "Textbook antiparallel lanes (Q=0.999, P=0.034): 99.9% of mass sits in two opposing bullet-piles (0° and 180°). Switch Peak #1/#2 or view Full lattice.",
    },
    {
        "id": "uni-a0.85-L90",
        "title": "Single polar super-pile",
        "regime": "Escaping / Antiparallel",
        "short": "α=0.85 · L=90",
        "source": "size",
        "job": "both-L90-a0.85-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 16,
        "defaultCutW": 0.5,
        "note": "Unidirectional condensate (P=0.993, Q=0.993) holding 99% of the lattice mass in one compact moving tower.",
    },
    {
        "id": "comet-a0.88-L120",
        "title": "Asymmetric comet jet",
        "regime": "Transitional comet",
        "short": "α=0.88 · L=120",
        "source": "size",
        "job": "both-L120-a0.88-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 28,
        "defaultCutW": 1.5,
        "note": "Classic parabolic bow cliff ahead (+4 sites) and long conical trailing wake (-30 sites); toggle Linear vs Log height to reveal the fan wake.",
    },
    {
        "id": "super-a0.88-L480",
        "title": "Bimodal super-pile",
        "regime": "Escaping / Antiparallel",
        "short": "α=0.88 · L=480",
        "source": "size",
        "job": "both-L480-a0.88-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 24,
        "defaultCutW": 1.5,
        "note": "Strongest bimodal escape (nmax=52,502): needle-sharp skyscraper in linear height, 759-site comet wake + neighbor lobe in log height.",
    },
    {
        "id": "anti480-a0.88-L480",
        "title": "Antiparallel giants (L=480)",
        "regime": "Escaping / Antiparallel",
        "short": "α=0.88 · L=480 (s777)",
        "source": "size",
        "job": "both-L480-a0.88-d0.4-seed777",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 22,
        "defaultCutW": 1.5,
        "note": "Two giant counter-propagating super-piles (nmax=69,170 at 180° and 43,323 at 0°; Q=0.958, P=0.185) coexisting with low-n vapor.",
    },
    {
        "id": "bisect-a0.94-L240",
        "title": "Bisector chevron clouds",
        "regime": "Bisector clustered",
        "short": "α=0.94 · L=240",
        "source": "size",
        "job": "both-L240-a0.94-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 32,
        "defaultCutW": 1.5,
        "note": "Two-channel bisector flock (θ≈27° mod 60°, P=0.841, Q=0.469) forming sharp-fronted V-wedge clouds separated by empty channels.",
    },
    {
        "id": "bisect-a1-L240",
        "title": "Bisector diffuse flock",
        "regime": "Bisector clustered",
        "short": "α=1 · L=240",
        "source": "size",
        "job": "both-L240-a1-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 36,
        "defaultCutW": 1.5,
        "note": "Stationary α=1 bisector clustered flock (P=0.813, Q=0.417, ln A−S=1.42): broad low-contrast clouds without condensate escape.",
    },
    {
        "id": "presnap-a1-L90",
        "title": "Pre-snap bisector cloud",
        "regime": "Angle-snap pair (L=90)",
        "short": "α=1 · L=90 · 320k",
        "source": "size",
        "job": "both-L90-a1-d0.4-seed12345",
        "t": 320000,
        "defaultScope": "full",
        "defaultRadius": 28,
        "defaultCutW": 1.5,
        "note": "Same seed before its angle-snap: bisector-locked (20.5° mod 60°), spatially clustered (ln A−S=1.01, nmax=23). Compare directly with Post-snap.",
    },
    {
        "id": "homog-a1-L90",
        "title": "Post-snap homogeneous flock",
        "regime": "Angle-snap pair (L=90)",
        "short": "α=1 · L=90 · 1.28M",
        "source": "size",
        "job": "both-L90-a1-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "full",
        "defaultRadius": 28,
        "defaultCutW": 1.5,
        "note": "Same seed after snapping onto one lattice channel (59.9° mod 60°): P jumps to 0.939, Q to 0.820, and clusters dissolve into a near-Poisson(2.4) sheet.",
    },
]


def main():
    man = {}
    with (DATA / "manifest.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            man[(r["source"], r["job"], int(r["t"]))] = r

    gmeta = {}
    with (DATA / "global_order_all.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gmeta[(r["source"], r["job"], int(r["t"]))] = r

    out = []
    total_b64 = 0
    for spec in CURATED:
        key = (spec["source"], spec["job"], spec["t"])
        mr = man[key]
        gr = gmeta[key]
        p = Path(mr["path"])
        gz_bytes = p.read_bytes()
        raw_bytes = gzip.decompress(gz_bytes)
        sha = hashlib.sha256(raw_bytes).hexdigest()
        if sha != mr["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {spec['id']}: {sha} != {mr['sha256']}")
        L = int(mr["L"])
        occ = load_lattice(p, L)
        comps = connected_components_top(occ.sum(axis=2), top_k=5)
        res0 = analyze_peak(occ, comps[0])
        b64 = base64.b64encode(gz_bytes).decode("ascii")
        total_b64 += len(b64)
        out.append({
            **spec,
            "alpha": float(gr["alpha"]),
            "L": L,
            "seed": int(gr["seed"]),
            "filename": p.name,
            "sha256": sha,
            "N": int(gr["N"]),
            "occupied": int(gr["occupied"]),
            "nmax": int(gr["nmax"]),
            "P": round(float(gr["P"]), 4),
            "Q": round(float(gr["Q"]), 4),
            "thetaPDeg": round(math.degrees(float(gr["theta_P"])), 2),
            "lnAS": round(float(gr["lnA_minus_S"]), 3),
            "fano": round(float(gr["fano"]), 2),
            "top1Summary": {
                "mass": res0["mass"],
                "area": res0["area"],
                "nmax": res0["nmax"],
                "r90": round(res0["r90"], 2),
                "fFront": round(res0["f_front"], 3),
                "parPerpRatio": round(res0["par_perp_ratio"], 2),
            },
            "binGzB64": b64,
        })

    dest = DATA / "curated_edificios.json"
    dest.write_text(json.dumps({"version": 1, "states": out}, separators=(",", ":")))
    print(f"Wrote {len(out)} verified curated states to {dest} ({dest.stat().st_size / 1024:.1f} KB; base64={total_b64 / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
