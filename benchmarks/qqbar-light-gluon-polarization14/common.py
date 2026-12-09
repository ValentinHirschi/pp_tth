"""Paths and pinned inputs of the package (standard library only).

All runtime inputs are files of this public repository, pinned by sha256 of their bytes (gzip fixtures also by
the sha256 of the decoded payload).  Package-local fixtures are pinned in manifest.json.  Paths are relative
to this file; nothing depends on the machine, a Nix store or environment variables.
"""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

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
    "benchmarks/qqbar-bridge-partners/census_partners.py": {
        "bytes": "bb99503814a76476cf6d0a9c5186c0dee6446e599eb66001ecfaf2482d75a14a"},
    "benchmarks/qqbar-bridge-partners/fixtures/census-partners.json": {
        "bytes": "57697981b6de01cfea85bb7e454f009ad171cc010323824cce66e6561401129d"},
    "benchmarks/qqbar-incoming-nonabelian/census.json": {
        "bytes": "6e6ef701bb33e33c3ee2b342bfaf8e7eb416cf6751adbd0ef1b673ed6fd692c1"},
    "benchmarks/two-loop-current-graphs.json": {
        "bytes": "9fe54ade9ba7e2952ac8f56ed1f6bae0b792303cfa1b35451a5d18a37f4621dd"},
    "benchmarks/qqbar-topline-nl.json": {
        "bytes": "bfc8c596124ebfb7c0b1927518f3405cc91775d674bbb38d7bb874f4f8b1b87c"},
    "benchmarks/two-loop-abelian-vector-current.json": {
        "bytes": "d0ee54668e7338b751868788911ac045aeda539160ab13f4da3cc689873bd75b"},
    "reduction/fixtures/two-loop-abelian-current.json": {
        "bytes": "077b2bce60e3e1d746bb06d3450df1d8fa908d992fb2e01bf97dd38996f3c72e"},
}

ONE = ROOT / "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz"
FIVE = ROOT / "benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz"
EVENTS = {"archived": ROOT / "benchmarks/qqbar-bridge-partners/fixtures/archived-point.json",
          "authors1tev": ROOT / "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json"}
CENSUS_PARTNERS_PY = ROOT / "benchmarks/qqbar-bridge-partners"
ABELIAN_CURRENT = ROOT / "benchmarks/two-loop-abelian-vector-current.json"
NATIVE_ROWS = ROOT / "reduction/fixtures/two-loop-abelian-current.json"


def sha_bytes(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sha_decoded(path):
    return hashlib.sha256(gzip.open(path, "rb").read()).hexdigest()


def check_pins():
    out = []
    for rel, h in PINS.items():
        p = ROOT / rel
        if not p.exists():
            out.append({"path": rel, "kind": "bytes", "ok": False, "expected": h["bytes"], "found": None})
            continue
        f = sha_bytes(p)
        out.append({"path": rel, "kind": "bytes", "ok": f == h["bytes"], "expected": h["bytes"], "found": f})
        if "decoded" in h:
            f = sha_decoded(p)
            out.append({"path": rel, "kind": "decoded", "ok": f == h["decoded"], "expected": h["decoded"], "found": f})
    return out


def require_pins():
    bad = [r for r in check_pins() if not r["ok"]]
    if bad:
        raise SystemExit("pinned public input changed or missing: %s" % bad)


def load_json(path):
    path = Path(path)
    if path.suffix == ".gz":
        return json.loads(gzip.open(path).read())
    return json.loads(path.read_text())


def dumps(data):
    return json.dumps(data, indent=1, sort_keys=False) + "\n"


def write_json(path, data):
    """deterministic data file (never contains timings)"""
    Path(path).write_text(dumps(data))


NONZERO = ["D014", "D017", "D031", "D033", "D036", "D038", "D091", "D092", "D093", "D099", "D100", "D101"]
SCALELESS = ["D086", "D087"]
ALL14 = sorted(NONZERO + SCALELESS)
