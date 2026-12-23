"""Assemble and check the offline Lattice Occupancy Viewer. Requires Python 3 and Node.js.

Puts three things into viewer_template.html: the curated states (curated_states.json), the
simulation engine (the WebAssembly loader, as text) and the code that runs it for playback
(live_worker.js, as text). Writes the one self-contained page to
lgca-viz/lattice-occupancy-viewer.html, and at its former address, in this study's folder,
a small page that leads there.
"""
import base64
import gzip
import hashlib
import json
import re
import subprocess
from html.parser import HTMLParser
from pathlib import Path

BUILD = Path(__file__).resolve().parent
STUDY = BUILD.parent
ROOT = STUDY.parents[1]
PAGE = "lattice-occupancy-viewer.html"
TARGET = ROOT / "lgca-viz" / PAGE
REDIRECT = STUDY / PAGE

DATA_TOKEN = "<!--CURATED_DATA_JSON-->"
ENGINE_TOKEN = "<!--WASM_ENGINE_JS-->"
WORKER_TOKEN = "<!--LIVE_WORKER_JS-->"
TEXT_BLOCKS = ("wasmEngine", "liveWorkerSrc")   # <script type="text/plain"> elements by id

REDIRECT_HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Lattice Occupancy Viewer</title>
<noscript><meta http-equiv="refresh" content="0; url=@URL@"></noscript>
<style>
:root { color-scheme: light dark; }
body { margin: 3rem 1.5rem; font: 16px/1.5 system-ui, sans-serif; }
</style>
</head>
<body>
<p>The viewer has moved: <a id="redirectLink" href="@URL@">open the Lattice Occupancy Viewer</a>.</p>
<script>
(function () {
  var target = '@URL@' + (location.search || '') + (location.hash || '');
  document.getElementById('redirectLink').href = target;
  location.replace(target);
})();
</script>
</body>
</html>
""".replace("@URL@", f"../../lgca-viz/{PAGE}")


class Inspector(HTMLParser):
    """Collects the script elements as [type, id, text] and refuses external resources."""

    def __init__(self):
        super().__init__()
        self.scripts = []
        self.inside = False

    def handle_starttag(self, tag, attrs):
        attributes = dict(attrs)
        for key, value in attrs:
            if key in ("src", "href", "srcset", "poster", "xlink:href") and value:
                if re.search(r"(?:https?:)?//", value, re.I):
                    raise ValueError(f"External resource in {tag} {key}")
        if tag == "script":
            self.inside = True
            self.scripts.append([attributes.get("type"), attributes.get("id"), ""])

    def handle_endtag(self, tag):
        if tag == "script":
            self.inside = False

    def handle_data(self, data):
        if self.inside:
            self.scripts[-1][2] += data


def read_scripts(html):
    inspector = Inspector()
    inspector.feed(html)
    inspector.close()
    return inspector.scripts


def usable_engine(text):
    # An older build has no adjustable interaction range.
    return bool(text) and "createLgcaWasm" in text and "_lgca_set_interaction_range" in text


def read_engine():
    """The engine's loader: the current build, or the copy inside the Lab.

    A build left over from an earlier engine is not used. If the two differ, the Lab's copy
    is taken, so that the Lab and the Viewer run the same engine."""
    built = ROOT / "native" / "build" / "lgca_wasm.js"
    lab = ROOT / "lgca-viz" / "lgca-lab.html"
    build_text = built.read_text(encoding="utf-8").strip("\n") if built.exists() else ""
    lab_text = ""
    if lab.exists():
        found = re.search(r'<script id="wasmEngine" type="text/plain">(.*?)</script>',
                          lab.read_text(encoding="utf-8"), re.S)
        lab_text = found[1].strip("\n") if found else ""
    if usable_engine(build_text) and (build_text == lab_text or not usable_engine(lab_text)):
        return build_text, "native/build/lgca_wasm.js"
    if usable_engine(lab_text):
        return lab_text, "lgca-viz/lgca-lab.html"
    raise ValueError("No current WebAssembly engine: neither native/build/lgca_wasm.js nor the "
                     "wasmEngine block of lgca-viz/lgca-lab.html has an adjustable interaction range")


def validate_curated(curated):
    states = curated.get("states", [])
    if curated.get("version") != 2 or "defaults" in curated or not states:
        raise ValueError("Expected resolved v2 curated states")
    fields = {
        "run": ("source", "job"),
        "params": ("model", "align", "beta", "dens", "rho", "R", "geometry", "alpha", "L", "seed",
                   "kernel", "field"),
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
        rng = state.get("rng")
        if (not isinstance(rng, list) or len(rng) != 33
                or not all(type(x) is int and 0 <= x < 2**32 for x in rng) or rng[32] >= 32):
            raise ValueError(f"Missing or invalid generator state for {state['id']}")
        raw = gzip.decompress(base64.b64decode(state["file"]["binGzB64"], validate=True))
        if len(raw) != 24 * state["params"]["L"] ** 2 or hashlib.sha256(raw).hexdigest() != state["file"]["sha256"]:
            raise ValueError(f"The lattice of {state['id']} does not match its size and SHA-256")


def assemble(template, curated, engine, worker):
    data = json.dumps(curated, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    # Inside a script element the HTML parser reacts to these; the text must not have them.
    for name, text in (("the engine", engine), ("live_worker.js", worker)):
        if re.search(r"</script|<script|<!--", text, re.I):
            raise ValueError(f"{name} contains text that cannot sit inside a script element")
    html = template
    for token, text in ((DATA_TOKEN, data.replace("<", r"\u003c")), (ENGINE_TOKEN, engine), (WORKER_TOKEN, worker)):
        if html.count(token) != 1:
            raise ValueError(f"Expected one {token} placeholder")
        html = html.replace(token, text)
    return html


def check_page(html, texts=None):
    """Refuse external URLs and invalid JavaScript. `texts` are the text/plain blocks
    expected in the page, by id. Returns how many scripts were checked."""
    scripts = read_scripts(html)
    # The pages use no URL literals, including CSS url(), @import and JS imports.
    if re.search(r"https?://|(?:url\s*\(|@?import\b|from\b|fetch\s*\()\s*['\"]?\s*//", html, re.I):
        raise ValueError("External URL found in the assembled page")
    blocks = {name: text for kind, name, text in scripts if kind == "text/plain"}
    texts = texts or {}
    if blocks.keys() != texts.keys() or sum(kind == "text/plain" for kind, _, _ in scripts) != len(texts):
        raise ValueError(f"Expected the text blocks {sorted(texts)}, found {sorted(map(str, blocks))}")
    for name, text in texts.items():
        if blocks[name].strip() != text.strip():
            raise ValueError(f"The {name} block differs from its source")
    code = [text for kind, _, text in scripts if kind not in ("application/json", "text/plain")]
    if not code:
        raise ValueError("No executable scripts found")
    for text in [*code, *blocks.values()]:
        subprocess.run(["node", "--check", "-"], input=text, text=True, check=True)
    return len(code) + len(blocks)


def main():
    template = (BUILD / "viewer_template.html").read_text(encoding="utf-8")
    curated_path = STUDY / "curated_states.json"
    if not curated_path.exists():
        curated_path = STUDY / "data/curated_states.json"
    curated = json.loads(curated_path.read_text(encoding="utf-8"))
    validate_curated(curated)
    engine, source = read_engine()
    worker = (BUILD / "live_worker.js").read_text(encoding="utf-8").strip("\n")
    html = assemble(template, curated, engine, worker)
    checked = check_page(html, dict(zip(TEXT_BLOCKS, (engine, worker))))
    check_page(REDIRECT_HTML)
    TARGET.write_text(html, encoding="utf-8")
    REDIRECT.write_text(REDIRECT_HTML, encoding="utf-8")
    print(f"{TARGET.relative_to(ROOT)} ({TARGET.stat().st_size:,} bytes), {len(curated['states'])} states, engine from {source}")
    print(f"{REDIRECT.relative_to(ROOT)} leads there")
    print(f"0 external URLs. node --check passed for {checked} script(s).")


if __name__ == "__main__":
    main()
