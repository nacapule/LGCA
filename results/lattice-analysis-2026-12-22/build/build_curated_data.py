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
import re
from pathlib import Path

from analyze_island_shapes import analyze_peak, connected_components_top, load_lattice

STUDY = Path(__file__).resolve().parents[1]
DATA = STUDY / "data"

PILES = "Multi-pile states"
MOVING = "Moving condensates"
BISECTOR = "Two-channel bisector flocks"
SNAP = "Channel snap to homogeneous flock"

# Menu and stepper order. Keep the two checkpoints of the same run together.
CURATED = [
    {
        "id": "frozen-a0-L90",
        "title": "multiple piles",
        "group": PILES,
        "regime": "Arrested multi-pile",
        "run": {"source": "size", "job": "both-L90-a0-d0.4-seed12345"},
        "t": 320000,
        "status": {
            "kind": "arrested", "window": "80k–320k",
            "basis": "Every measure identical from 80k to 320k (piles translate without changing occupancy distribution).",
        },
        "view": {"scope": "peak", "radius": 12, "cutW": 0.5},
        "note": "Particles align within each pile, but the piles point in different directions.",
    },
    {
        "id": "frozen-a0.7-L120",
        "title": "oblique elongated pile",
        "group": PILES,
        "regime": "Arrested multi-pile",
        "run": {"source": "size", "job": "both-L120-a0.7-d0.4-seed12345"},
        "t": 1000000,
        "status": {
            "kind": "arrested", "window": "20k–1M",
            "basis": "Peak stays 1,489 from 20k to 1M; occupied sites tighten slowly (368 → 329).",
        },
        "view": {"scope": "peak", "radius": 14, "cutW": 0.5},
        "note": "The ‖ and ⊥ cuts show how the oblique pile’s width varies with direction.",
    },
    {
        "id": "escape-a0.8-L90",
        "title": "counterpropagating pair",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "run": {"source": "side-a0.8", "job": "both-L90-a0.8-d0.4-seed12345"},
        "t": 2560000,
        "status": {
            "kind": "evolving", "window": "1.28M–2.56M",
            "basis": "Peak grows 1,398 (1.28M) → 1,594 (2.56M).",
        },
        "view": {"scope": "peak", "radius": 14, "cutW": 0.5},
        "note": "The two largest islands travel in opposite directions along the same lattice axis.",
    },
    {
        "id": "uni-a0.85-L90",
        "title": "single polar condensate",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "run": {"source": "size", "job": "both-L90-a0.85-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "steady", "window": "1.16M–1.28M",
            "basis": "P ≈ 0.993 since 540k; peak fluctuates 2,885–2,937 over the last 120k (+2% since 1M).",
        },
        "view": {"scope": "peak", "radius": 16, "cutW": 0.5},
        "note": "One moving island holds over 99% of the particles. Its core spans only a few sites.",
    },
    {
        "id": "antipar-a0.85-L180",
        "title": "antiparallel lanes",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "run": {"source": "size", "job": "both-L180-a0.85-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "evolving", "window": "1M–1.28M",
            "basis": "Peak grows 11,823 → 12,826 over the last 280k while P drifts down.",
        },
        "view": {"scope": "peak", "radius": 14, "cutW": 0.5},
        "note": "Two islands hold 99.9% of the mass. Switch Island #1/#2 to compare their opposite headings.",
    },
    {
        "id": "comet-a0.88-L120",
        "title": "asymmetric comet jet",
        "group": MOVING,
        "regime": "Transitional comet",
        "run": {"source": "size", "job": "both-L120-a0.88-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "evolving", "window": "300k–1.28M",
            "basis": "Intermittent: four switches since 300k between low-P condensate (peak ~1.1k–4k) and high-P comet (~140–1k); snapshot is in the comet phase.",
        },
        "view": {"scope": "peak", "radius": 28, "cutW": 1.5},
        "note": "The comet ends 4 sites ahead of the peak. Log height reveals a wake about 30 sites long.",
    },
    {
        "id": "super-a0.88-L480",
        "title": "bimodal condensate",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "run": {"source": "size", "job": "both-L480-a0.88-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "evolving", "window": "640k–1.28M",
            "basis": "P rises 0.24 → 0.89 over the last 640k.",
        },
        "view": {"scope": "peak", "radius": 24, "cutW": 1.5},
        "note": "The peak holds 52,502 particles. Log height reveals a faint comet wake around the dense core.",
    },
    {
        "id": "anti480-a0.88-L480",
        "title": "antiparallel pair",
        "group": MOVING,
        "regime": "Escaping / Antiparallel",
        "run": {"source": "size", "job": "both-L480-a0.88-d0.4-seed777"},
        "t": 1280000,
        "status": {
            "kind": "evolving", "window": "1M–1.28M",
            "basis": "Peak grows 48,647 → 69,170 over the last 280k.",
        },
        "view": {"scope": "peak", "radius": 22, "cutW": 1.5},
        "note": "Two islands move in opposite directions, with peak occupancies of 69,170 and 43,323.",
    },
    {
        "id": "bisect-a0.94-L240",
        "title": "chevron clouds",
        "group": BISECTOR,
        "regime": "Bisector clustered",
        "run": {"source": "size", "job": "both-L240-a0.94-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "steady", "window": "20k–1.28M",
            "basis": "Stationary bisector fluctuations since 20k.",
        },
        "view": {"scope": "peak", "radius": 32, "cutW": 1.5},
        "note": "Empty channels separate the chevron clouds. The flock heads between two lattice directions.",
    },
    {
        "id": "bisect-a1-L240",
        "title": "diffuse clouds",
        "group": BISECTOR,
        "regime": "Bisector clustered",
        "run": {"source": "size", "job": "both-L240-a1-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "steady", "window": "80k–1.28M",
            "basis": "Stationary diffuse bisector fluctuations since 80k.",
        },
        "view": {"scope": "peak", "radius": 36, "cutW": 1.5},
        "note": "Broad clouds persist as the flock moves near the bisector of two adjacent channels.",
    },
    {
        "id": "presnap-a1-L90",
        "title": "pre-snap bisector cloud",
        "group": SNAP,
        "regime": "Channel snap pair (L=90)",
        "run": {"source": "size", "job": "both-L90-a1-d0.4-seed12345"},
        "t": 320000,
        "status": {
            "kind": "transition", "window": "320k (snaps 440k–460k)",
            "basis": "Pre-snap metastable cloud; this run snaps onto one channel between 440k and 460k.",
        },
        "view": {"scope": "full", "radius": 28, "cutW": 1.5},
        "note": "Before the channel snap, particles cluster in clouds. Step forward to see the same run at 1.28M.",
    },
    {
        "id": "homog-a1-L90",
        "title": "post-snap homogeneous flock",
        "group": SNAP,
        "regime": "Channel snap pair (L=90)",
        "run": {"source": "size", "job": "both-L90-a1-d0.4-seed12345"},
        "t": 1280000,
        "status": {
            "kind": "steady", "window": "460k–1.28M",
            "basis": "Post-snap homogeneous flock, unchanged from 460k to 1.28M.",
        },
        "view": {"scope": "full", "radius": 28, "cutW": 1.5},
        "note": "After the channel snap, the clouds dissolve and site occupancy approaches a Poisson distribution.",
    },
]


def read_params(path, spec, row):
    # The job precedes the large time series. Decode just that header object.
    with path.open(encoding="utf-8") as trace:
        header = trace.read(8192)
    match = re.search(r'"job"\s*:\s*', header)
    if not match:
        raise ValueError(f"Missing job header in {path}")
    job, _ = json.JSONDecoder().raw_decode(header, match.end())
    if (job["id"], job["size"], job["alpha"], job["seed"]) != (
        spec["run"]["job"], int(row["L"]), float(row["alpha"]), int(row["seed"])
    ):
        raise ValueError(f"Trace does not match the selected run for {spec['id']}")
    radius = job.get("interactionRange")
    if radius is None:
        radius = {"site": 0, "both": 1}[job["field"]]
    return {
        "model": "boson", "align": "polar", "geometry": "hex torus",
        "beta": job["sens"], "dens": job["dens"], "rho": round(6 * job["dens"], 6),
        "R": radius, "alpha": job["alpha"], "L": job["size"], "seed": job["seed"],
    }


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
        key = (spec["run"]["source"], spec["run"]["job"], spec["t"])
        mr = man[key]
        gr = gmeta[key]
        p = Path(mr["path"])
        gz_bytes = p.read_bytes()
        raw_bytes = gzip.decompress(gz_bytes)
        sha = hashlib.sha256(raw_bytes).hexdigest()
        if sha != mr["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {spec['id']}: {sha} != {mr['sha256']}")
        params = read_params(p.parent / "trace.json", spec, mr)
        L = params["L"]
        occ = load_lattice(p, L)
        comps = connected_components_top(occ.sum(axis=2), top_k=5)
        res0 = analyze_peak(occ, comps[0])
        b64 = base64.b64encode(gz_bytes).decode("ascii")
        total_b64 += len(b64)
        out.append({
            **spec,
            "params": params,
            "file": {"name": p.name, "sha256": sha, "binGzB64": b64},
            "measured": {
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
            },
        })

    dest = DATA / "curated_states.json"
    dest.write_text(json.dumps({"version": 2, "states": out}, separators=(",", ":"), allow_nan=False))
    print(f"Wrote {len(out)} verified curated states to {dest} ({dest.stat().st_size / 1024:.1f} KB; base64={total_b64 / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
