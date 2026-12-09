"""Third, method-independent evaluation of the Euclidean V3 (and V2) vertex moments (mpmath 2-D tanh-sinh, no sector
decomposition, no producer or reviewer code).

  I1[i,j](eps) = int dX x_t^i x_B^j Delta^{-1-eps},  I0(eps) = int dX Delta^{-eps},   (mu = 1, GeV units)
  Delta = m^2 x_t^2 + a x_t x_A + b x_t x_B + c x_A x_B,  x_t = u, x_A = (1-u) y, x_B = (1-u)(1-y), dX = (1-u) du dy.

Every V3 configuration has a = 0 or b = 0 and Delta > 0 inside the simplex, so the integrands are real and only
integrable corner singularities remain; the eps expansion is order by order in log Delta.  Orders 0..2 of I1 and 1..2 of
I0 (order 0 of I0 is 1/2 exactly) are compared with the producer's frozen fine-level moments.

Usage: python -B v3_moments_check.py --ints FILE [--ints FILE ...] --out FILE [--kinds V3,V2] [--dps 25]
"""
import argparse
import json
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp

MONOS = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]


def q(x):
    f = Fraction(x)
    return mp.mpf(f.numerator) / f.denominator


def moments(m2, a, b, c, kmax=2):
    def integrand(key, k):
        def f(u, y):
            xt, xA, xB = u, (1 - u) * y, (1 - u) * (1 - y)
            D = m2 * xt ** 2 + a * xt * xA + b * xt * xB + c * xA * xB
            L = -mp.log(D)
            w = (1 - u) * L ** k / mp.factorial(k)
            if key == "I0":
                return w
            return w * xt ** key[0] * xB ** key[1] / D
        return f
    out = {}
    for key in MONOS + ["I0"]:
        out[key] = {}
        for k in range(0, kmax + 1):
            if key == "I0" and k == 0:
                out[key][k] = mp.mpf(1) / 2
                continue
            out[key][k] = mp.quad(integrand(key, k), [0, 1], [0, mp.mpf(1) / 2, 1], method="tanh-sinh")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ints", action="append", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--kinds", default="V3")
    ap.add_argument("--dps", type=int, default=25)
    a = ap.parse_args()
    mp.mp.dps = a.dps
    kinds = a.kinds.split(",")
    res = {"method": "mpmath 2-D tanh-sinh on (u, y), y split at 1/2, dps = %d" % a.dps, "configs": []}
    for f in a.ints:
        d = json.loads(Path(f).read_text())
        m2 = q(d["mt"]) ** 2
        for key, rec in d["configs"].items():
            if rec["type"] not in kinds:
                continue
            t0 = time.perf_counter()
            A, B, C = q(rec["a"]), q(rec["b"]), q(rec["c"])
            mine = moments(m2, A, B, C)
            worst = 0
            rows = {}
            for kk, ser in mine.items():
                pk = "I0" if kk == "I0" else str(kk)
                for o, v in ser.items():
                    pv = mp.mpf(rec["moments_mu1"][pk][str(o)][0])
                    rel = abs(v - pv) / abs(v)
                    worst = max(worst, rel)
                    rows[f"{pk}|{o}"] = {"third": mp.nstr(v, 22), "producer": mp.nstr(pv, 22), "rel": float(rel)}
            res["configs"].append({"point": d["point"], "config": key, "type": rec["type"], "max_rel": float(worst),
                                   "seconds": time.perf_counter() - t0, "rows": rows})
            print(d["point"], rec["type"], key[:50], "max_rel %.2e" % worst, "%.0fs" % (time.perf_counter() - t0), flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
