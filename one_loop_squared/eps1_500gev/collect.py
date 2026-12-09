"""Combine the raw integrations into per-master Laurent series eps^-2..eps^3 with two representations each.

  triangles : primary  direct (lambda = 2)            secondary direct (lambda = 4)
  boxes     : primary  direct 3D (lambda = 2)         secondary dimension recurrence: triangle pinches
                                                      (direct, lambda = 2) + D = 6 - 2 eps box (lambda = 2)
  pentagons : primary  recurrence: box pinches (direct) + D6 pentagon (lambda = 2, tag c)
              secondary recurrence: box pinches from the *box recurrence* + D6 pentagon (lambda = 4, tag d)
I_N^D = -1/2 sum_i b_i I_{N-1,i}^D + 1/2 ((N - 5) + 2 eps) B I_N^{D+2} with exact b = S^-1 (1..1).
Uncertainty per coefficient: SAFETY x |primary - secondary| (complex modulus), floor 1e-13 max(1,|I|).
Calibration against independent lower-order references: OneLOop binary128 (eps^-2..0) and the released
transport (eps^1, eps^2; its own error added) -> ratio |primary - ref| / (sigma + ref error).

  python -B src/collect.py [--safety 2] -> results/masters_eps3.json
"""
import argparse
import csv
import glob
import gzip
import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
CAMP = paths.workdir()
sys.path.insert(0, str(paths.SECDEC_DIR))
import defs  # noqa: E402
import secdec1l as sd  # noqa: E402

POWERS = range(-2, 4)
RAW = CAMP / "results/raw"


def ser(r):
    return {int(p): complex(float(a), float(b)) for p, (a, b) in r["laurent"].items()}


def load(label):
    p = RAW / f"{label}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text())


class Store:
    def __init__(self):
        self.d = json.loads((CAMP / "results/definitions.json").read_text())
        self.used = {}

    def rec(self, label):
        r = load(label)
        if r is not None:
            self.used[label] = hashlib.sha256((RAW / f"{label}.json").read_bytes()).hexdigest()
        return r

    def geom(self, key):
        u = self.d["unique"][key]
        return sd.OneLoop(*defs.geometry(u, self.d["point"]), key, 4)

    def direct(self, ck, tag="a"):
        r = self.rec(f"{ck}-direct-{tag}")
        return None if r is None else (ser(r), r)

    def recurrence(self, I, pinch_value, d6):
        b, B = I.recurrence_b()
        N = I.N
        vals = []
        for i in range(N):
            if b[i] == 0:
                vals.append({p: 0j for p in POWERS})
                continue
            P = I.pinch(i)
            ck = defs.key_hash(defs.canonical(P.m2, P.pairs))
            v = pinch_value(ck)
            if v is None:
                return None
            vals.append(v)
        out = {}
        for p in POWERS:
            a = -0.5 * sum(float(bi) * v[p] for bi, v in zip(b, vals))
            s = (N - 5) * d6[p] + (2 * d6[p - 1] if p - 1 >= -2 else 0)
            out[p] = a + 0.5 * float(B) * s
        return out

    def series(self, key, which):
        u = self.d["unique"][key]
        N = u["lines"]
        if N == 3:
            r = self.direct(key, "a" if which == "primary" else "b")
            return None if r is None else r[0]
        I = self.geom(key)
        if N == 4:
            if which == "primary":
                r = self.direct(key, "a")
                return None if r is None else r[0]
            d6 = self.rec(f"{key}-d6-a")
            if d6 is None:
                return None
            return self.recurrence(I, lambda ck: (self.direct(ck, "a") or (None,))[0], ser(d6))
        # pentagons
        if which == "primary":
            d6 = self.rec(f"{key}-d6-c")
            if d6 is None:
                return None
            return self.recurrence(I, lambda ck: (self.direct(ck, "a") or (None,))[0], ser(d6))
        d6 = self.rec(f"{key}-d6-d")
        if d6 is None:
            return None

        def box_rec(ck):
            if ck in self.d["unique"]:
                return self.series(ck, "secondary")
            # non-bank pinch: no bank recurrence; use its direct value at the other deformation (lambda 4)
            r = self.direct(ck, "b")
            return None if r is None else r[0]
        return self.recurrence(I, box_rec, ser(d6))


def references(ch):
    snap = paths.ROOT
    bank = {int(r["column"]): r for r in csv.DictReader(open(snap / "benchmarks/oracle/ordered_scalar_bank.csv"))
            if r["point"] == "archived" and r["channel"] == ch}
    t = json.loads(gzip.decompress((snap / "one_loop_squared/fixtures/squared_transport_500gev.json.gz").read_bytes()))
    sol = t["channels"][ch]["solution"]
    out = {}
    for j in bank:
        ref = {}
        for p, tag in ((-2, "m2"), (-1, "m1"), (0, "0")):
            ref[p] = (complex(float(bank[j][f"raw_{tag}_re"]), float(bank[j][f"raw_{tag}_im"])), 1e-28)
        for p in (1, 2):
            re, im, tot, _ = sol["values"][p + 2][j]
            ref[p] = (complex(float(re), float(im)), float(tot))
        out[j] = ref
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--safety", type=float, default=2.0)
    ap.add_argument("--out", default=str(CAMP / "results/masters_eps3.json"))
    a = ap.parse_args(argv)
    st = Store()
    per_key = {}
    missing = []
    for key, u in st.d["unique"].items():
        p, s = st.series(key, "primary"), st.series(key, "secondary")
        if p is None or s is None:
            missing.append({"key": key, "lines": u["lines"], "columns": u["columns"],
                            "primary": p is not None, "secondary": s is not None})
            continue
        sig = {q: a.safety * abs(p[q] - s[q]) + 1e-13 * max(1, abs(p[q])) for q in POWERS}
        per_key[key] = {"lines": u["lines"], "columns": u["columns"], "primary": p, "secondary": s, "sigma": sig}
    doc = {"schema": "private.one-loop-square-500-positive.masters-eps3/1", "safety": a.safety,
           "missing": missing, "channels": {}, "calibration": {}, "records_sha256": st.used}
    calib = {q: [] for q in POWERS if q <= 2}
    for ch in ("gg", "qqbar"):
        refs = references(ch)
        rows = {}
        for key, v in per_key.items():
            for j in v["columns"].get(ch, []):
                rows[str(j)] = {
                    "key": key, "lines": v["lines"],
                    "primary": {"value": [v["primary"][3].real, v["primary"][3].imag], "abs_error": v["sigma"][3]},
                    "secondary": {"value": [v["secondary"][3].real, v["secondary"][3].imag], "abs_error": v["sigma"][3]},
                    "all_orders_primary": {str(q): [v["primary"][q].real, v["primary"][q].imag] for q in POWERS},
                    "all_orders_secondary": {str(q): [v["secondary"][q].real, v["secondary"][q].imag] for q in POWERS},
                    "sigma": {str(q): v["sigma"][q] for q in POWERS}}
                if ch == "gg":
                    for q in calib:
                        z, e = refs[j][q]
                        dlt = abs(v["primary"][q] - z)
                        calib[q].append({"column": j, "lines": v["lines"], "abs_diff": dlt, "sigma": v["sigma"][q],
                                         "ref_error": e, "ratio": dlt / (v["sigma"][q] + e)})
        doc["channels"][ch] = rows
    doc["calibration"] = {str(q): {"n": len(c), "max_ratio": max((x["ratio"] for x in c), default=None),
                                   "max_abs_diff": max((x["abs_diff"] for x in c), default=None),
                                   "worst": sorted(c, key=lambda x: -x["ratio"])[:5]} for q, c in calib.items()}
    Path(a.out).write_text(json.dumps(doc, indent=1) + "\n")
    print("complete:", len(per_key), "missing:", len(missing))
    for q, c in doc["calibration"].items():
        print(q, c["n"], c["max_ratio"], c["max_abs_diff"], [(w["column"], round(w["ratio"], 2)) for w in c["worst"][:3]])
    s3 = sorted(((v["sigma"][3], v["columns"].get("gg")) for v in per_key.values()), reverse=True)[:8]
    print("largest sigma(eps^3):", s3)
    return doc


if __name__ == "__main__":
    main()
