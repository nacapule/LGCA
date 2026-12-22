"""Package the 12 curated representative LGCA lattices (exact raw state-t*.bin.gz bytes,
SHA-256 verified against manifest.tsv) into curated_states.json for embedding in
results/lattice-analysis-2026-12-22/lattice-occupancy-viewer.html.
"""
from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

from analyze_island_shapes import analyze_peak, connected_components_top, load_lattice

STUDY = Path(__file__).resolve().parents[1]
DATA = STUDY / "data"

FROZEN = "Frozen multi-pile · α = 0–0.7"
MOVING = "Moving condensates · α = 0.80–0.88"
BISECTOR = "Two-channel bisector flocks · α = 0.94–1"
SNAP = "Channel snap to homogeneous flock · α = 1, L = 90"

# Menu and stepper order. Keep the two checkpoints of the same run together.
CURATED = [
    {
        "id": "frozen-a0-L90",
        "title": "frozen multi-pile",
        "group": FROZEN,
        "regime": "Frozen multi-pile",
        "short": "α = 0 · L = 90",
        "source": "size",
        "job": "both-L90-a0-d0.4-seed12345",
        "t": 320000,
        "defaultScope": "peak",
        "defaultRadius": 12,
        "defaultCutW": 0.5,
        "note": "Particles align within each frozen pile, but the piles point in different directions.",
    },
    {
        "id": "frozen-a0.7-L120",
        "title": "oblique elongated pile",
        "group": FROZEN,
        "regime": "Frozen multi-pile",
        "short": "α = 0.7 · L = 120",
        "source": "size",
        "job": "both-L120-a0.7-d0.4-seed12345",
        "t": 1000000,
        "defaultScope": "peak",
        "defaultRadius": 14,
        "defaultCutW": 0.5,
        "note": "The ‖ and ⊥ cuts show how the oblique pile’s width varies with direction.",
    },
    {
        "id": "escape-a0.8-L90",
        "title": "counterpropagating pair",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "short": "α = 0.8 · L = 90 (2.56M)",
        "source": "side-a0.8",
        "job": "both-L90-a0.8-d0.4-seed12345",
        "t": 2560000,
        "defaultScope": "peak",
        "defaultRadius": 14,
        "defaultCutW": 0.5,
        "note": "The two largest islands travel in opposite directions along the same lattice axis.",
    },
    {
        "id": "uni-a0.85-L90",
        "title": "single polar condensate",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "short": "α = 0.85 · L = 90",
        "source": "size",
        "job": "both-L90-a0.85-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 16,
        "defaultCutW": 0.5,
        "note": "One moving island holds over 99% of the particles. Its core spans only a few sites.",
    },
    {
        "id": "antipar-a0.85-L180",
        "title": "antiparallel lanes",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "short": "α = 0.85 · L = 180",
        "source": "size",
        "job": "both-L180-a0.85-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 14,
        "defaultCutW": 0.5,
        "note": "Two islands hold 99.9% of the mass. Switch Island #1/#2 to compare their opposite headings.",
    },
    {
        "id": "comet-a0.88-L120",
        "title": "asymmetric comet jet",
        "group": MOVING,
        "regime": "Transitional comet",
        "short": "α = 0.88 · L = 120",
        "source": "size",
        "job": "both-L120-a0.88-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 28,
        "defaultCutW": 1.5,
        "note": "The comet ends 4 sites ahead of the peak. Log height reveals a wake about 30 sites long.",
    },
    {
        "id": "super-a0.88-L480",
        "title": "bimodal condensate",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "short": "α = 0.88 · L = 480 (s12345)",
        "source": "size",
        "job": "both-L480-a0.88-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 24,
        "defaultCutW": 1.5,
        "note": "The peak holds 52,502 particles. Log height reveals a faint comet wake around the dense core.",
    },
    {
        "id": "anti480-a0.88-L480",
        "title": "antiparallel pair",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "short": "α = 0.88 · L = 480 (s777)",
        "source": "size",
        "job": "both-L480-a0.88-d0.4-seed777",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 22,
        "defaultCutW": 1.5,
        "note": "Two islands move in opposite directions, with peak occupancies of 69,170 and 43,323.",
    },
    {
        "id": "bisect-a0.94-L240",
        "title": "chevron clouds",
        "group": BISECTOR,
        "regime": "Bisector clustered",
        "short": "α = 0.94 · L = 240",
        "source": "size",
        "job": "both-L240-a0.94-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 32,
        "defaultCutW": 1.5,
        "note": "Empty channels separate the chevron clouds. The flock heads between two lattice directions.",
    },
    {
        "id": "bisect-a1-L240",
        "title": "diffuse clouds",
        "group": BISECTOR,
        "regime": "Bisector clustered",
        "short": "α = 1 · L = 240",
        "source": "size",
        "job": "both-L240-a1-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "peak",
        "defaultRadius": 36,
        "defaultCutW": 1.5,
        "note": "Broad clouds persist as the flock moves near the bisector of two adjacent channels.",
    },
    {
        "id": "presnap-a1-L90",
        "title": "pre-snap bisector cloud",
        "group": SNAP,
        "regime": "Channel snap pair (L=90)",
        "short": "α = 1 · L = 90 · 320k",
        "source": "size",
        "job": "both-L90-a1-d0.4-seed12345",
        "t": 320000,
        "defaultScope": "full",
        "defaultRadius": 28,
        "defaultCutW": 1.5,
        "note": "Before the channel snap, particles cluster in clouds. Step forward to see the same run at 1.28M.",
    },
    {
        "id": "homog-a1-L90",
        "title": "post-snap homogeneous flock",
        "group": SNAP,
        "regime": "Channel snap pair (L=90)",
        "short": "α = 1 · L = 90 · 1.28M",
        "source": "size",
        "job": "both-L90-a1-d0.4-seed12345",
        "t": 1280000,
        "defaultScope": "full",
        "defaultRadius": 28,
        "defaultCutW": 1.5,
        "note": "After the channel snap, the clouds dissolve and site occupancy approaches a Poisson distribution.",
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

    dest = DATA / "curated_states.json"
    dest.write_text(json.dumps({"version": 1, "states": out}, separators=(",", ":")))
    print(f"Wrote {len(out)} verified curated states to {dest} ({dest.stat().st_size / 1024:.1f} KB; base64={total_b64 / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
