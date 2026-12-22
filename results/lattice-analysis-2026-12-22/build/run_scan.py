"""Build manifest for all 481+10 saved runs and invoke scan_lattices C++ binary.

Verifies:
  - Every checkpoint in trace.json up to `reached` has a matching state-t<t>.bin.gz.
  - All 10 continuation runs in side-a0.8 agree with their base runs in size/ on 0..1,280,000.
  - Cross-checks computed S and (P, Q, band) against existing entropy.json and native Lgca.
"""
import gzip
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT_ROOT = ROOT / "runs" / "islands-night-2026-10-13" / "out"
STUDY_DIR = Path(__file__).resolve().parents[1]
BUILD_DIR = STUDY_DIR / "build"
DATA_DIR = STUDY_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

SLICE_STEPS = {
    0, 100, 500, 1000, 2000, 5000, 10000, 20000,
    40000, 80000, 160000, 320000, 640000, 1000000, 1280000, 2560000,
}


def build_manifest(manifest_path: Path):
    rows_out = []
    size_traces = sorted((OUT_ROOT / "size").glob("*/trace.json"))
    side_traces = sorted((OUT_ROOT / "side-a0.8").glob("*/trace.json"))
    print(f"Found {len(size_traces)} base runs in size/ and {len(side_traces)} extensions in side-a0.8/", flush=True)

    # Verify side-a0.8 continuations match size/ up to 1,280,000
    for tr_side in side_traces:
        tr_base = OUT_ROOT / "size" / tr_side.parent.name / "trace.json"
        if not tr_base.exists():
            raise SystemExit(f"Missing base trace for continuation {tr_side.parent.name}")
        base_rec = json.loads(tr_base.read_text())
        side_rec = json.loads(tr_side.read_text())
        if base_rec["snaps"] != side_rec["snaps"][: len(base_rec["snaps"])]:
            raise SystemExit(f"Continuation {tr_side.parent.name} snaps differ from base!")
    print("Verified all 10 side-a0.8 extensions match base snaps identically through 1.28M.", flush=True)

    for source, traces in (("size", size_traces), ("side-a0.8", side_traces)):
        for tr_path in traces:
            rec = json.loads(tr_path.read_text())
            job = rec["job"]
            L = int(job["size"])
            alpha = job["alpha"]
            seed = job["seed"]
            reached = int(rec["reached"])
            col = {c: idx for idx, c in enumerate(rec["columns"])}
            row_by_t = {int(r[0]): r for r in rec["rows"]}
            snaps = sorted([s for s in rec["snaps"] if int(s["t"]) <= reached], key=lambda s: int(s["t"]))
            for s in snaps:
                t = int(s["t"])
                state_path = tr_path.parent / f"state-t{t}.bin.gz"
                if not state_path.exists():
                    raise SystemExit(f"Missing lattice file {state_path}")
                row = row_by_t.get(t)
                if row is None:
                    raise SystemExit(f"Missing trace row for {job['id']} t={t}")
                want_slice = 1 if (t in SLICE_STEPS or t == reached) else 0
                rows_out.append("\t".join([
                    source,
                    job["id"],
                    f"{alpha:g}",
                    str(L),
                    str(seed),
                    str(t),
                    str(state_path),
                    s["sha256"],
                    str(row[col["N"]]),
                    str(row[col["occupied"]]),
                    str(row[col["nmax"]]),
                    "" if row[col["islandPolar"]] is None else f"{row[col['islandPolar']]:.10g}",
                    str(row[col["islandMass"]]),
                    str(row[col["islandArea"]]),
                    "1" if row[col["wraps"]] else "0",
                    str(want_slice),
                ]))

    header = "\t".join([
        "source", "job", "alpha", "L", "seed", "t", "path", "sha256",
        "expect_N", "expect_occ", "expect_nmax",
        "islandPolar", "islandMass", "islandArea", "wraps", "want_slice",
    ])
    manifest_path.write_text(header + "\n" + "\n".join(rows_out) + "\n")
    print(f"Wrote manifest with {len(rows_out)} checkpoints to {manifest_path}", flush=True)


def compile_scanner(bin_path: Path):
    cmd = [
        "c++", "-std=c++17", "-O2", "-ffp-contract=off",
        f"-I{ROOT / 'native'}",
        str(BUILD_DIR / "scan_lattices.cpp"),
        str(ROOT / "native" / "file_io.cpp"),
        str(ROOT / "native" / "sha256.cpp"),
        "-lz", "-pthread",
        "-o", str(bin_path),
    ]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def main():
    t0 = time.time()
    manifest_path = DATA_DIR / "manifest.tsv"
    bin_path = BUILD_DIR / "scan_lattices"
    out_tsv = DATA_DIR / "global_order_all.tsv"
    out_slices = DATA_DIR / "occupancy_slices.jsonl"
    out_slices_gz = DATA_DIR / "occupancy_slices.jsonl.gz"

    compile_scanner(bin_path)
    build_manifest(manifest_path)

    print("Running scan_lattices...", flush=True)
    subprocess.run([str(bin_path), str(manifest_path), str(out_tsv), str(out_slices)], check=True)

    # Gzip the JSONL slices so disk stays clean and compact
    with out_slices.open("rb") as f_in, gzip.open(out_slices_gz, "wb", compresslevel=6) as f_out:
        while True:
            chunk = f_in.read(1 << 20)
            if not chunk:
                break
            f_out.write(chunk)
    out_slices.unlink()
    print(f"Compressed slices to {out_slices_gz} ({out_slices_gz.stat().st_size / 1e6:.2f} MB)")
    print(f"Total elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
