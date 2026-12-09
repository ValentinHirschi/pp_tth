"""Compare a fresh out-of-tree replay with the bundled frozen evidence (standard library only).

usage: python -B compare_replay.py OUTDIR [--record FILE]

OUTDIR is the directory written by replay.sh.  Every bundled artifact must be reproduced
exactly once volatile fields (wall-clock stamps, timings, environment strings, and the
self-referential sha256 of a regenerated frozen file) are removed.  frozen_intermediates.json
has no volatile field and must be byte-identical.
"""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent

# (bundled path, fresh relative path, volatile keys removed at any depth)
ARTIFACTS = [
    ("reviewer/out/frozen_blind_predictions.json.gz", "reviewer/frozen_blind_predictions.json",
     {"created_utc_start", "created_utc_end", "wall_seconds", "timings_seconds", "environment"}),
    ("reviewer/out/frozen_intermediates.json.gz", "reviewer/frozen_intermediates.json", set()),
    ("reviewer/out/unblind_compare_core.json.gz", "reviewer/unblind_compare_core.json", {"created_utc", "frozen_sha256"}),
    ("reviewer/out/v3_isolation_audit.json.gz", "reviewer/v3_isolation_audit.json", {"elapsed_seconds", "seconds"}),
    ("check/out/chart_audit.json.gz", "check/chart_audit.json.gz", {"created_utc", "timings_seconds", "environment"}),
    ("check/out/class_a_anchor.json.gz", "check/class_a_anchor.json.gz", {"created_utc", "timings_seconds"}),
]


def load(p):
    b = p.read_bytes()
    if p.suffix == ".gz":
        b = gzip.decompress(b)
    return b


def strip(d, keys):
    if isinstance(d, dict):
        return {k: strip(v, keys) for k, v in d.items() if k not in keys}
    if isinstance(d, list):
        return [strip(x, keys) for x in d]
    return d


def first_diff(a, b, path=""):
    if type(a) is not type(b):
        return path or "/"
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                return f"{path}/{k}"
            r = first_diff(a[k], b[k], f"{path}/{k}")
            if r:
                return r
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return path + "[len]"
        for i, (x, y) in enumerate(zip(a, b)):
            r = first_diff(x, y, f"{path}[{i}]")
            if r:
                return r
        return None
    return None if a == b else path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--record")
    a = ap.parse_args()
    out = Path(a.outdir)
    rows, ok = [], True
    for bundled, fresh, keys in ARTIFACTS:
        bb, fb = load(PKG / bundled), load(out / fresh)
        bj, fj = json.loads(bb), json.loads(fb)
        same = strip(bj, keys) == strip(fj, keys)
        row = {"artifact": bundled, "identical_after_removing": sorted(keys), "identical": same,
               "bundled_sha256": hashlib.sha256(bb).hexdigest(), "fresh_sha256": hashlib.sha256(fb).hexdigest(),
               "byte_identical": bb == fb}
        if not same:
            row["first_difference"] = first_diff(strip(bj, keys), strip(fj, keys))
        ok &= same
        rows.append(row)
        print(f"{'OK ' if same else 'BAD'} {bundled}  byte_identical={bb == fb}")
    times = {}
    tf = out / "times.tsv"
    if tf.exists():
        for line in tf.read_text().splitlines():
            name, wall, rss = line.split("\t")
            times[name] = {"wall_seconds": float(wall), "max_rss_kib": int(rss)}
    rec = {"schema": "c32-v2v3-check/cold-replay/1", "all_identical": ok, "artifacts": rows, "steps": times}
    if a.record:
        Path(a.record).write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
    print("COLD REPLAY " + ("REPRODUCED" if ok else "FAILED"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
