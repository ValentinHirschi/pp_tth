"""Paths and pinned public inputs of the package (standard library only).

Every input lives in this public repository.  Gzip fixtures are pinned twice: the sha256 of the
compressed bytes as committed in git, and the sha256 of the decoded JSON payload.  (The producer's
private manifest listed only the decoded payload hashes, under the .gz file names.)
"""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BP = ROOT / "benchmarks/qqbar-bridge-partners"
ONE = BP / "fixtures/qqbar-native-one.json.gz"
FIVE = BP / "fixtures/qqbar-native-five.json.gz"
EVENTS = {"archived": BP / "fixtures/archived-point.json", "authors1tev": BP / "fixtures/authors1tev-point.json"}
ANALYTIC = BP / "analytic.py"            # events + Born overlaps (binary64 Dirac traces) only
CENSUS_PARTNERS = BP / "census_partners.py"  # 'coupled' flag and flavour-blind structural key only
RELEASED_12 = BP / "results.json"         # released 12-partner values: calibration graphs D030/D035/D094/D102
HISTORIC_D098_D106 = ROOT / "benchmarks/two-loop-incoming-quark-vertex.json"   # external control
CURRENT_GRAPHS = ROOT / "benchmarks/two-loop-current-graphs.json"               # native labels D091..D106

# path relative to repository root -> {"bytes": sha256 of file bytes, "decoded": sha256 of gunzipped payload}
PINS = {
    "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz": {
        "bytes": "430f08aa980814de5bbe59a18e61e74de254bb5d3122aa52cf3b820e69918aa9",
        "decoded": "26784d9de8e778976fd0118b10dc317432a3fd6ed23a75306aff8a171f6c4490"},
    "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz": {
        "bytes": "cc463b2921e846b3d2723a3739f3341add6abe2435a638ee53398230d7076832",
        "decoded": "273cae229f344a1735e01aecf0c5acf13cc44d345485af4831192b4db780405c"},
    "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json": {
        "bytes": "f249cecbe396fc8ea5c21a370212d905454248e3c20ebdad923048280001ff1b"},
    "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json": {
        "bytes": "12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7"},
    "benchmarks/qqbar-bridge-partners/analytic.py": {
        "bytes": "2acff8dcd2c7d02496c886f255b57b400a4f77b4ddb52dd33be2d9129627ab91"},
    "benchmarks/qqbar-bridge-partners/census_partners.py": {
        "bytes": "bb99503814a76476cf6d0a9c5186c0dee6446e599eb66001ecfaf2482d75a14a"},
    "benchmarks/qqbar-bridge-partners/results.json": {
        "bytes": "005f5985f2b8073f7ec10b009daa25af897063ebfea3f675c74f2249d78f3f06"},
    "benchmarks/two-loop-incoming-quark-vertex.json": {
        "bytes": "c5dcb9e624078f33c9147ec9db9c98aae85385d1b1cc4832a23bf1534f18cb9f"},
    "benchmarks/two-loop-current-graphs.json": {
        "bytes": "9fe54ade9ba7e2952ac8f56ed1f6bae0b792303cfa1b35451a5d18a37f4621dd"},
}


def sha_bytes(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sha_decoded(path):
    return hashlib.sha256(gzip.open(path, "rb").read()).hexdigest()


def check_pins():
    """Returns list of (relpath, kind, ok, expected, found)."""
    out = []
    for rel, h in PINS.items():
        p = ROOT / rel
        if not p.exists():
            out.append((rel, "bytes", False, h["bytes"], None))
            continue
        f = sha_bytes(p)
        out.append((rel, "bytes", f == h["bytes"], h["bytes"], f))
        if "decoded" in h:
            f = sha_decoded(p)
            out.append((rel, "decoded", f == h["decoded"], h["decoded"], f))
    return out


def require_pins():
    bad = [r for r in check_pins() if not r[2]]
    if bad:
        raise SystemExit("pinned public input changed: %s" % bad)


def load_one():
    return json.loads(gzip.open(ONE).read())


def load_five():
    return json.loads(gzip.open(FIVE).read())


def routes_by_name(inv):
    return {r["name"]: r for r in inv["routes"]}


def file_sha(path):
    return sha_bytes(path)


def write_json(path, data, timings=None):
    """deterministic data file + optional '<path>.timings.json' sidecar (timings never enter data files)"""
    with open(path, "w") as fh:
        fh.write(json.dumps(data, indent=1) + "\n")
    if timings is not None:
        with open(str(path) + ".timings.json", "w") as fh:
            fh.write(json.dumps(timings, indent=1) + "\n")
