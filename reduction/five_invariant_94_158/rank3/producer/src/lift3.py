"""Lift per-prime lower-set residues of one word to an exact object over Q, then check it on
held-out primes against fresh probes at random points (independent of every grid).

Object (JSON, gzip):  for each T1 row r of the word
    b_{w,r} = N_r(z) / D_r ,  z = (eps, a1, a2, a3, s, t13, t23)  (adapted coordinates)
    a1 = 1 - t14, a2 = 1 - t24, a3 = h + 2 - s - t13 - t14 - t23 - t24
  N_r = (1/scale_r) * sum_k c_k z^k with integer c_k;  D_r = prod_f f^{e_f} (certified cert-158
  exponents, kinematic factors in s, t13, t23 only, eps factors a + b eps).

usage: python -B lift3.py WID RESDIR OUT.json.gz [--hold P1,P2] [--holdpoints N] [--workers W]
"""

import argparse
import gzip
import json
import random
import sys
import time
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sparse3 as S  # noqa: E402
from ff import crt, ratnum  # noqa: E402  (old campaign src, via sparse3's sys.path)


def load_res(resdir, w):
    out = {}
    for f in sorted(Path(resdir).glob(f"{w}-*.json")):
        meta = json.loads(f.read_text())
        if meta.get("drop_control"):
            continue
        if meta["outside_entry_set_nonzero"] or meta["holdout_mismatches"] or meta["degrees_not_attained"]:
            raise SystemExit(f"{f}: failed checks; not used")
        z = np.load(f.with_suffix(".npz"), allow_pickle=True)
        d = {}
        for e, k, r in zip(z["ent"], z["exp"], z["res"]):
            d[(int(e), tuple(int(x) for x in k))] = int(r)
        out[meta["prime"]] = (meta, d)
    return out


def lift(per):
    primes = sorted(per)
    keys = set(per[primes[0]][1])
    for p in primes[1:]:
        if set(per[p][1]) != keys:
            raise SystemExit(f"support differs between primes {primes[0]} and {p}")
    res = {}
    used = None
    for n in range(1, len(primes)):
        ps = primes[:n]
        mod = 1
        for p in ps:
            mod *= p
        ok = True
        cand = {}
        for key in keys:
            x, m = crt([per[p][1][key] for p in ps], ps)
            q = ratnum(x, m)
            if q is None:
                ok = False
                break
            # verify on the next prime
            pn = primes[n]
            if (q.numerator - q.denominator * per[pn][1][key]) % pn:
                ok = False
                break
            cand[key] = q
        if ok:
            res, used = cand, ps
            break
    if used is None:
        raise SystemExit("not enough primes for a stable lift")
    return res, used, primes[len(used)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("wid")
    ap.add_argument("resdir")
    ap.add_argument("out")
    ap.add_argument("--hold", default="2147482819,2147482817")
    ap.add_argument("--holdpoints", type=int, default=60)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    t0 = time.perf_counter()
    word = S.word_of(a.wid)
    names, ents = S.load_entries(word)
    per = load_res(a.resdir, a.wid)
    coeffs, used, verify_p = lift(per)
    tl = time.perf_counter() - t0
    rows = []
    maxbits = 0
    for i, e in enumerate(ents):
        terms = sorted((k, c) for (ii, k), c in coeffs.items() if ii == i)
        sc = lcm(1, *(c.denominator for _, c in terms))
        ints = [(list(k), int(c * sc)) for k, c in terms]
        g = gcd(sc, *(v for _, v in ints)) if ints else 1
        ints = [(k, v // g) for k, v in ints]
        sc //= g
        maxbits = max([maxbits, sc.bit_length()] + [abs(v).bit_length() for _, v in ints])
        rows.append({"row": e[1], "den_exponents": {nm: e[2][nm] for nm in names if e[2][nm]},
                     "scale": str(sc), "terms": [[k, str(v)] for k, v in ints]})
    doc = {"schema": f"ttH-rank3-{S.M}-word-object-v1", "mask": S.M, "word": list(word), "wid": a.wid,
           "coordinates": list(S.AX),
           "coordinate_map": S.COORD_MAP[S.M],
           "meaning": "word = sum_r b_r T1[r]/root_r with b_r = N_r/(scale_r*D_r)",
           "kinematic_factor_polynomials": {nm: [[list(k), v] for k, v in S.FA.KIN[S.M][nm][0].items()]
                                            for nm in names if not nm.startswith("eps:")},
           "fit_primes": used, "lift_verified_on_prime": verify_p, "terms": sum(len(r["terms"]) for r in rows),
           "max_integer_bits": maxbits, "rows": rows}
    # held-out primes: evaluate the lifted object mod p at random points vs fresh probes
    hold = {}
    th = time.perf_counter()
    for P in [int(x) for x in a.hold.split(",") if x]:
        rng = random.Random(P + 17)
        Z = np.array([[rng.randrange(2, P - 1) for _ in range(7)] for _ in range(a.holdpoints)], dtype=np.int64)
        N, good, _ = S.sample_N(word, names, ents, Z, P, a.workers, 1000)
        bad = 0
        for i, r in enumerate(rows):
            sc = int(r["scale"])
            for q in range(len(Z)):
                if not good[q]:
                    continue
                v = 0
                for k, c in r["terms"]:
                    t = int(c) % P
                    for j, kk in enumerate(k):
                        if kk:
                            t = t * pow(int(Z[q, j]), kk, P) % P
                    v = (v + t) % P
                if v != int(N[i, q]) * sc % P:
                    bad += 1
        hold[str(P)] = {"points": int(good.sum()), "mismatches": bad}
    doc["holdout_primes"] = hold
    doc["seconds"] = {"lift": tl, "holdout_primes": time.perf_counter() - th}
    raw = json.dumps(doc, separators=(",", ":")).encode()
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_bytes(gzip.compress(raw, mtime=0))
    print(json.dumps({k: v for k, v in doc.items() if k not in ("rows", "kinematic_factor_polynomials")}))
    if any(h["mismatches"] for h in hold.values()):
        sys.exit("holdout prime mismatch")


if __name__ == "__main__":
    main()
