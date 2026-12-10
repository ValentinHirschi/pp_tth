"""Paths, pinned inputs and the graph list of the package (standard library only).

Runtime inputs are files of this public repository, pinned by the sha256 of their bytes (gzip files also by the
sha256 of the decoded payload), plus the package-local fixtures pinned in manifest.json.  The repository root is
found by walking up from this file to the first directory that contains the pinned event fixture, so the package
runs unchanged from benchmarks/massless-host-bubble-insertions/ or from any copy placed inside a checkout.
It also holds the stated per-value uncertainty (UNC_REL, add_uncertainty), which analyse.py writes into results.json.
"""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
_MARK = "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json"


def _find_root():
    for p in [HERE] + list(HERE.parents):
        if (p / _MARK).is_file():
            return p
    raise SystemExit("repository root not found: no ancestor of %s contains %s" % (HERE.name, _MARK))


ROOT = _find_root()

PINS = {
    "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json": {
        "bytes": "f249cecbe396fc8ea5c21a370212d905454248e3c20ebdad923048280001ff1b"},
    "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json": {
        "bytes": "12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7"},
    "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz": {
        "bytes": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c"},
    "benchmarks/qqbar-light-gluon-polarization14/results.json": {"bytes": None},
    "benchmarks/qqbar-incoming-nonabelian/results.json": {"bytes": None},
    "benchmarks/two-loop-gg-short-light-union.json.gz": {"bytes": None},
}
PINS_FILE = HERE / "fixtures" / "public-pins.json"
if PINS_FILE.is_file():
    for k, v in json.loads(PINS_FILE.read_text()).items():
        PINS[k] = v

EVENTS = {"archived": ROOT / "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json",
          "authors1tev": ROOT / "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json"}
GG_ROUTES = ROOT / "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz"
QQ_ROUTES = HERE / "fixtures" / "qqbar-routes.json"
GRAPHS = HERE / "fixtures" / "graphs.json"
POL14 = ROOT / "benchmarks/qqbar-light-gluon-polarization14/results.json"
INA = ROOT / "benchmarks/qqbar-incoming-nonabelian/results.json"
GG_SHORT = ROOT / "benchmarks/two-loop-gg-short-light-union.json.gz"

CHARTS = [(ev, sc, ms) for ev in ("archived", "authors1tev") for sc in ("mu=mt", "mu2=1") for ms in ("raw", "exp")]
ORDERS = [-3, -2, -1, 0, 1]


def chart_key(ev, sc, ms):
    return "%s|%s|%s" % (ev, sc, ms)


def sha_bytes(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sha_decoded(path):
    return hashlib.sha256(gzip.open(path, "rb").read()).hexdigest()


def check_pins():
    bad = []
    for rel, pin in PINS.items():
        p = ROOT / rel
        if not p.is_file():
            bad.append((rel, "missing"))
            continue
        if pin.get("bytes") and sha_bytes(p) != pin["bytes"]:
            bad.append((rel, "sha256 mismatch"))
        if pin.get("decoded") and sha_decoded(p) != pin["decoded"]:
            bad.append((rel, "decoded sha256 mismatch"))
    return bad


def load_routes():
    """route records by id: gg from the public native-five fixture, q qbar from the package fixture"""
    gg = {r["id"]: r for r in json.load(gzip.open(GG_ROUTES))["routes"]}
    qq = {r["id"]: r for r in json.loads(QQ_ROUTES.read_text())["routes"]}
    out = {}
    for g in json.loads(GRAPHS.read_text())["graphs"]:
        src = gg if g["channel"] == "gg" else qq
        out[g["id"]] = src[g["id"]]
    return out


def load_graphs():
    return json.loads(GRAPHS.read_text())["graphs"]


# ---- stated uncertainty (release condition C1 of the independent review; added at release, values unchanged)
UNC_REL = 2e-14
UNC_FIELD = "abs_uncertainty"
VALUE_PARTS = ("graph", "metric", "longitudinal")
UNCERTAINTY = {
    "statement": ("each coefficient (2Re and 2Im, every order eps^-3..eps^1) of every graph/metric/longitudinal entry is accurate "
                  "to 2e-14 of the largest |coefficient| of the same graph, chart and part"),
    "relative_to_largest_coefficient": UNC_REL,
    "field": ("graphs[id].values[chart][part].abs_uncertainty, GeV^-2, = 2e-14 x max over orders and over (two_re, two_im) of "
              "|coefficient| of that entry; part in graph, metric, longitudinal"),
    "basis": ("independent review: every stored coefficient of the 70 graphs (54 graphs + 16 n_l^1 partners), 8 charts and all "
              "parts compared with exact values (1328 series): worst 1.23e-14 of the largest coefficient of the same graph, chart "
              "and part, none above 1e-12"),
    "not_covered": ("colour_fragments and the pair sums under pairs carry no stated uncertainty (not compared independently); "
                    "the 2Im entries at the leading pole orders that are exactly zero are stored as numerical residues of at most "
                    "1.5e-19 of the graph scale and are not edited"),
}


def entry_uncertainty(entry):
    """2e-14 x the largest |coefficient| (2Re or 2Im, any order) of one graph/metric/longitudinal entry"""
    return UNC_REL * max([abs(x) for x in entry["two_re"]] + [abs(x) for x in entry["two_im"]] + [0.0])


def add_uncertainty(results):
    """add the stated uncertainty in place: a top-level statement and one field per value entry (no value is touched)"""
    results["uncertainty"] = dict(UNCERTAINTY)
    for g in results["graphs"].values():
        for v in g["values"].values():
            for part in VALUE_PARTS:
                if part in v:
                    v[part][UNC_FIELD] = entry_uncertainty(v[part])
    return results


def strip_uncertainty(results):
    """inverse of add_uncertainty (for the proof that every value entry is unchanged)"""
    results.pop("uncertainty", None)
    for g in results["graphs"].values():
        for v in g["values"].values():
            for part in VALUE_PARTS:
                if part in v:
                    v[part].pop(UNC_FIELD, None)
    return results


def dump(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, sort_keys=False) + "\n")
