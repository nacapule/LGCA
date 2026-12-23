"""Package the 13 curated LGCA lattices into curated_states.json for embedding in
lgca-viz/lattice-occupancy-viewer.html.

Twelve are saved checkpoints: the exact raw state-t*.bin.gz bytes, SHA-256 verified against
manifest.tsv, with the generator state their trace.json saved at that step. The last is the
random initial fill of a run in which two piles meet; the engine generates it here, and the
script checks that running it on gives that encounter. Every state carries the 33 generator
words and the settings needed to continue it.

Requires numpy and Node.js. The engine is the one build_viewer.py puts in the page.
"""
from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np

from analyze_island_shapes import CX, CY, analyze_peak, connected_components_top, load_lattice
from build_viewer import read_engine

STUDY = Path(__file__).resolve().parents[1]
ROOT = STUDY.parents[1]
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


# The last state: a run from its random initial fill.
ENCOUNTER = {
    "id": "encounter-a0.8-L90",
    "title": "random start",
    "group": "Run from the start",
    "regime": "Initial condition",
    "run": {"source": "synthetic-init", "job": "both-L90-a0.8-d0.4-seed424242"},
    "t": 0,
    "status": {
        "kind": "evolving", "window": "t = 0",
        "basis": "Random initial fill; no step has run yet.",
    },
    "view": {"scope": "full", "radius": 14, "cutW": 0.5},
    "note": "Press Play to watch piles form. Two opposite piles join into one island at step 425 and separate at step 430.",
    "params": {
        "model": "boson", "align": "polar", "geometry": "hex torus",
        "beta": 6, "dens": 0.4, "rho": 2.4, "R": 1, "alpha": 0.8, "L": 90, "seed": 424242,
        "kernel": "power", "field": "both",
    },
}
ENCOUNTER_RNG_START = [4205036377, 3278065110, 2487535163, 1339871757, 3059537940]
ENCOUNTER_RNG_INDEX = 8
# Islands of the two piles as (mass, nmax, peak i, peak j), by mass rank. From step 425 to
# step 429 they are one island.
ENCOUNTER_APART = {
    424: {1: (4761, 946, 49, 19), 3: (1948, 254, 54, 23)},
    430: {1: (4762, 946, 55, 19), 3: (1948, 254, 48, 23)},
}
ENCOUNTER_JOINED = range(425, 430)
ENCOUNTER_JOINED_MASS = (6709, 6710)

# Run the WebAssembly engine from a seed and print its state at the steps asked for.
RUN_ENGINE = """
(async () => {
  const {engine, params: p, steps} = JSON.parse(require("fs").readFileSync(0, "utf8"));
  const M = await new Function(engine + "\\nreturn createLgcaWasm;")()();
  const code = (value, names) => {
    if (!names.includes(value)) throw new Error("unknown setting " + value);
    return names.indexOf(value);
  };
  if (!M._lgca_create(p.L, p.L, code(p.model, ["fermion", "boson"]), p.dens, p.seed,
                      code(p.kernel, ["sum", "avg", "power"]), p.alpha,
                      code(p.field, ["site", "neigh", "both"]), code(p.align, ["nematic", "polar"])))
    throw new Error(M.UTF8ToString(M._lgca_error()));
  if (!M._lgca_set_interaction_range(p.R)) throw new Error("interaction range " + p.R + " was refused");
  const rng = M._malloc(33 * 4);
  const states = steps.map(t => {
    M._lgca_step(t - M._lgca_t(), p.beta);
    M._lgca_get_rng(rng);
    return {t: M._lgca_t(), rng: Array.from(new Uint32Array(M.HEAPU32.buffer, rng, 33)),
            occ: Buffer.from(M.HEAPU8.buffer, M._lgca_occ_ptr(), 24 * p.L * p.L).toString("base64")};
  });
  process.stdout.write(JSON.stringify(states));
})();
"""


def check_rng(rng, what):
    if (not isinstance(rng, list) or len(rng) != 33
            or not all(type(x) is int and 0 <= x < 2**32 for x in rng) or rng[32] >= 32):
        raise ValueError(f"Invalid generator state for {what}")
    return rng


def read_trace(path, spec, row, name, sha):
    """The settings of the run and the generator state it saved with this lattice."""
    trace = json.loads(path.read_text(encoding="utf-8"))
    job = trace["job"]
    if (job["id"], job["size"], job["alpha"], job["seed"]) != (
        spec["run"]["job"], int(row["L"]), float(row["alpha"]), int(row["seed"])
    ):
        raise ValueError(f"Trace does not match the selected run for {spec['id']}")
    if job["field"] != "both":
        raise ValueError(f"Unexpected field {job['field']} for {spec['id']}")
    radius = job.get("interactionRange")
    params = {
        "model": "boson", "align": "polar", "geometry": "hex torus",
        "beta": job["sens"], "dens": job["dens"], "rho": round(6 * job["dens"], 6),
        "R": 1 if radius is None else radius, "alpha": job["alpha"], "L": job["size"], "seed": job["seed"],
        "kernel": "power", "field": job["field"],
    }
    snaps = [snap for snap in trace["snaps"] if snap["t"] == spec["t"]]
    if len(snaps) != 1 or Path(snaps[0]["file"]).name != name or snaps[0]["sha256"] != sha:
        raise ValueError(f"No matching checkpoint in the trace for {spec['id']}")
    return params, check_rng(snaps[0]["rng"], spec["id"])


def global_order(occ):
    """The whole-lattice measures of scan_lattices.cpp."""
    A = occ.shape[0] * occ.shape[1]
    n = occ.sum(axis=2, dtype=np.int64)
    N = int(n.sum())
    channels = occ.sum(axis=(0, 1), dtype=np.int64).astype(np.float64)
    x1, y1 = float(np.dot(channels, CX)), float(np.dot(channels, CY))
    x2, y2 = float(np.dot(channels, 2 * CX * CX - 1)), float(np.dot(channels, 2 * CX * CY))
    rho = N / A
    S = variance = 0.0
    for v, count in zip(*(a.tolist() for a in np.unique(n, return_counts=True))):
        variance += count / A * (v - rho) ** 2
        if v:
            S -= count * (v / N) * math.log(v / N)
    return {
        "N": N, "occupied": int(np.count_nonzero(n)), "nmax": int(n.max()),
        "P": math.sqrt(x1 * x1 + y1 * y1) / N, "theta_P": math.atan2(y1, x1),
        "Q": math.sqrt(x2 * x2 + y2 * y2) / N,
        "lnA_minus_S": math.log(A) - S, "fano": variance / rho,
    }


def measure(occ, order):
    """The values stored with a state, from its whole-lattice measures and its heaviest island."""
    top = analyze_peak(occ, connected_components_top(occ.sum(axis=2), top_k=5)[0])
    return {
        "N": int(order["N"]),
        "occupied": int(order["occupied"]),
        "nmax": int(order["nmax"]),
        "P": round(float(order["P"]), 4),
        "Q": round(float(order["Q"]), 4),
        "thetaPDeg": round(math.degrees(float(order["theta_P"])), 2),
        "lnAS": round(float(order["lnA_minus_S"]), 3),
        "fano": round(float(order["fano"]), 2),
        "top1Summary": {
            "mass": top["mass"],
            "area": top["area"],
            "nmax": top["nmax"],
            "r90": round(top["r90"], 2),
            "fFront": round(top["f_front"], 3),
            "parPerpRatio": round(top["par_perp_ratio"], 2),
        },
    }


def pack(name, raw, gz_bytes):
    return {
        "name": name,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "binGzB64": base64.b64encode(gz_bytes).decode("ascii"),
    }


def build_encounter():
    params = ENCOUNTER["params"]
    L = params["L"]
    steps = [0, 424, *ENCOUNTER_JOINED, 430]
    done = subprocess.run(
        ["node", "-e", RUN_ENGINE], input=json.dumps({"engine": read_engine()[0], "params": params, "steps": steps}),
        capture_output=True, text=True, check=False,
    )
    if done.returncode:
        raise RuntimeError(f"The engine run failed:\n{done.stderr}")
    states = {}
    for state in json.loads(done.stdout):
        raw = base64.b64decode(state["occ"])
        occ = np.frombuffer(raw, dtype="<i4").reshape(L, L, 6)
        states[state["t"]] = raw, occ, check_rng(state["rng"], f"{ENCOUNTER['id']} at t={state['t']}")

    for t in steps[1:]:
        islands = connected_components_top(states[t][1].sum(axis=2), top_k=5)
        found = {rank: (c["mass"], c["nmax"], c["peak_i"], c["peak_j"]) for rank, c in enumerate(islands, 1)}
        if t in ENCOUNTER_APART:
            good = all(found[rank] == island for rank, island in ENCOUNTER_APART[t].items())
        else:
            good = found[1][0] in ENCOUNTER_JOINED_MASS and found[1][1] == 946
        if not good:
            raise RuntimeError(f"The encounter differs at t={t}: {found}")
        print(f"  encounter t={t}: " + ", ".join(f"#{r} m={m} nmax={x} @({i},{j})" for r, (m, x, i, j) in found.items() if r <= 3))

    raw, occ, rng = states[0]
    order = global_order(occ)
    if (rng[:5], rng[32], order["N"], order["nmax"]) != (ENCOUNTER_RNG_START, ENCOUNTER_RNG_INDEX, 19459, 6):
        raise RuntimeError("The initial fill of the encounter differs")
    return {
        **ENCOUNTER,
        "file": pack("state-t0.bin.gz", raw, gzip.compress(raw, mtime=0)),
        "measured": measure(occ, order),
        "rng": rng,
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
    for spec in CURATED:
        key = (spec["run"]["source"], spec["run"]["job"], spec["t"])
        mr = man[key]
        gr = gmeta[key]
        p = Path(mr["path"])
        gz_bytes = p.read_bytes()
        file = pack(p.name, gzip.decompress(gz_bytes), gz_bytes)
        if file["sha256"] != mr["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {spec['id']}: {file['sha256']} != {mr['sha256']}")
        params, rng = read_trace(p.parent / "trace.json", spec, mr, p.name, file["sha256"])
        occ = load_lattice(p, params["L"])
        # global_order() must agree with the study's table, which has 10 significant digits.
        for name, value in global_order(occ).items():
            if not math.isclose(value, float(gr[name]), rel_tol=1e-8, abs_tol=1e-9):
                raise RuntimeError(f"{name} of {spec['id']}: {value} != {gr[name]}")
        out.append({**spec, "params": params, "file": file, "measured": measure(occ, gr), "rng": rng})
    out.append(build_encounter())

    total_b64 = sum(len(state["file"]["binGzB64"]) for state in out)
    dest = DATA / "curated_states.json"
    dest.write_text(json.dumps({"version": 2, "states": out}, separators=(",", ":"), allow_nan=False))
    print(f"Wrote {len(out)} verified curated states to {dest.relative_to(ROOT)} ({dest.stat().st_size / 1024:.1f} KB; base64={total_b64 / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
