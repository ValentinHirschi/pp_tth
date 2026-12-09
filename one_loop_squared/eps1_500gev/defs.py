"""Value-free master definitions at the archived 500 GeV binary64 chart, canonical keys and channel routing.

Reads only masses/intervals/point of the released transport fixture at 806e96a (no master values).
  python -B src/defs.py   -> results/definitions.json
"""
import gzip
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
CAMP = paths.workdir()
SNAP = paths.ROOT
TRANSPORT = SNAP / "one_loop_squared/fixtures/squared_transport_500gev.json.gz"
MASS = {"zero": Fraction(0), "top": Fraction(1)}


def load_transport():
    return json.loads(gzip.decompress(TRANSPORT.read_bytes()))


def chart(point):
    return [Fraction(1), Fraction(point["h"])] + [Fraction(c) for c in point["coordinates"]]


def geometry(master, point):
    """(m2 list, {(i,j): p_ij^2}) as exact Fractions."""
    inv = chart(point)
    m2 = [MASS[m] for m in master["masses"]]
    n = len(m2)
    it = iter(master["intervals"])
    pairs = {}
    for i in range(n):
        for j in range(i + 1, n):
            pairs[(i, j)] = sum(Fraction(c) * x for c, x in zip(next(it), inv))
    return m2, pairs


def canonical(m2, pairs):
    """Permutation-invariant exact key of a one-loop scalar integral (masses + pair invariants)."""
    n = len(m2)
    best = None
    for perm in itertools.permutations(range(n)):
        key = (tuple(m2[p] for p in perm),
               tuple(pairs[tuple(sorted((perm[a], perm[b])))] for a in range(n) for b in range(a + 1, n)))
        if best is None or key < best:
            best = key
    return best


def key_hash(key):
    txt = json.dumps([[str(x) for x in key[0]], [str(x) for x in key[1]]])
    return hashlib.sha256(txt.encode()).hexdigest()[:16]


def build():
    t = load_transport()
    out = {"source": "snapshot-806e96a/" + str(TRANSPORT.relative_to(SNAP)), "channels": {}, "unique": {}}
    for ch in ("gg", "qqbar"):
        sol = t["channels"][ch]["solution"]
        point = sol["point"]
        cols = []
        for j, m in enumerate(sol["masters"]):
            m2, pairs = geometry(m, point)
            k = key_hash(canonical(m2, pairs))
            cols.append({"column": j, "lines": len(m2), "key": k, "masses": m["masses"], "intervals": m["intervals"]})
            if len(m2) >= 3:
                u = out["unique"].setdefault(k, {"lines": len(m2), "masses": m["masses"], "intervals": m["intervals"],
                                                 "columns": {}})
                u["columns"].setdefault(ch, []).append(j)
        out["channels"][ch] = {"point": point, "columns": cols}
    assert out["channels"]["gg"]["point"] == out["channels"]["qqbar"]["point"]
    out["point"] = out["channels"]["gg"]["point"]
    return out


if __name__ == "__main__":
    d = build()
    (CAMP / "results").mkdir(exist_ok=True)
    (CAMP / "results/definitions.json").write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")
    from collections import Counter
    print("unique 3-5-line masters:", len(d["unique"]), Counter(u["lines"] for u in d["unique"].values()))
    print("qqbar-only:", sum(1 for u in d["unique"].values() if "gg" not in u["columns"]))
    print("duplicates within a channel:", [(k, u["columns"]) for k, u in d["unique"].items()
                                           if any(len(v) > 1 for v in u["columns"].values())])
