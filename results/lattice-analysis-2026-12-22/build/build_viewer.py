"""Assemble and check the offline Lattice Occupancy Viewer. Requires Python 3 and Node.js."""
import json
import re
import subprocess
from html.parser import HTMLParser
from pathlib import Path

BUILD = Path(__file__).resolve().parent
STUDY = BUILD.parent
TOKEN = "<!--CURATED_DATA_JSON-->"


class Inspector(HTMLParser):
    def __init__(self):
        super().__init__()
        self.scripts = []
        self.js = False

    def handle_starttag(self, tag, attrs):
        attributes = dict(attrs)
        for key, value in attrs:
            if key in ("src", "href", "srcset", "poster", "xlink:href") and value:
                if re.search(r"(?:https?:)?//", value, re.I):
                    raise ValueError(f"External resource in {tag} {key}")
        if tag == "script" and attributes.get("type") != "application/json":
            self.js = True
            self.scripts.append("")

    def handle_endtag(self, tag):
        if tag == "script":
            self.js = False

    def handle_data(self, data):
        if self.js:
            self.scripts[-1] += data


def validate_curated(curated):
    states = curated.get("states", [])
    if curated.get("version") != 2 or "defaults" in curated or not states:
        raise ValueError("Expected resolved v2 curated states")
    fields = {
        "run": ("source", "job"),
        "params": ("model", "align", "beta", "dens", "rho", "R", "geometry", "alpha", "L", "seed"),
        "view": ("scope", "radius", "cutW"),
        "measured": ("N", "occupied", "nmax", "P", "Q", "thetaPDeg", "lnAS", "fano", "top1Summary"),
        "file": ("name", "sha256", "binGzB64"),
    }
    for state in states:
        if "short" in state or not {"id", "title", "group", "regime", "note", "t"} <= state.keys():
            raise ValueError("Invalid v2 state metadata")
        for section, keys in fields.items():
            if any(state.get(section, {}).get(key) is None for key in keys):
                raise ValueError(f"Incomplete {section} for {state['id']}")
        status = state.get("status") or {}
        if (status.get("kind") not in ("arrested", "evolving", "steady", "transition")
                or not all(str(status.get(k) or "").strip() for k in ("basis", "window"))):
            raise ValueError(f"Missing or invalid evolution status for {state['id']}")


def main():
    template = (BUILD / "viewer_template.html").read_text(encoding="utf-8")
    curated_path = STUDY / "curated_states.json"
    if not curated_path.exists():
        curated_path = STUDY / "data/curated_states.json"
    curated = json.loads(curated_path.read_text(encoding="utf-8"))
    validate_curated(curated)
    if template.count(TOKEN) != 1:
        raise ValueError("Expected one data placeholder")
    data = json.dumps(curated, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    html = template.replace(TOKEN, data.replace("<", r"\u003c"))
    check = Inspector()
    check.feed(html)
    check.close()
    # The template uses no URL literals, including CSS url(), @import and JS imports.
    if re.search(r"https?://|(?:url\s*\(|@?import\b|from\b|fetch\s*\()\s*['\"]?\s*//", html, re.I):
        raise ValueError("External URL found in the assembled viewer")
    if not check.scripts:
        raise ValueError("No executable scripts found")
    for script in check.scripts:
        subprocess.run(["node", "--check", "-"], input=script, text=True, check=True)
    target = STUDY / "lattice-occupancy-viewer.html"
    target.write_text(html, encoding="utf-8")
    print(f"{target.name} ({target.stat().st_size:,} bytes), {len(curated['states'])} states")
    print(f"0 external URLs. node --check passed for {len(check.scripts)} script(s).")


if __name__ == "__main__":
    main()
