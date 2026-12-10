"""Laurent series of the light-side one-loop scalar factors (needs mpmath).

The closed forms `laurent` and `factors` are copied verbatim from the producer's src/chains.py
(sha256 30fe62508f8a653202782ebd61d1c1388ac480be3716f11b1d5e1acdc382c4f0); products.py uses the same
functions.  This script writes ../fixtures/factor-series.json: for both events, both scales and
both arguments (s, K^2) the coefficients eps^-2 .. eps^5 of
  q (one light quark bubble), Bg (gluon bubble), Bgh (ghost bubble),
  Vq1-A (Abelian incoming vertex), Vq1-NA (incoming vertex with g g g),
raw measure, bare, HV, including colour (C_F = 4/3, C_A = 3, T_F = 1/2), per loop 1/(16 pi^2).
verify.py re-derives every coefficient independently with the standard library (zeta-value expansion).

  python3 -B producer/factor_series.py      (from the package directory; one second)
"""
import json
from pathlib import Path

import mpmath as mp

CF, CA, TF = mp.mpf(4) / 3, mp.mpf(3), mp.mpf(1) / 2


def laurent(f, lo, hi, rho=mp.mpf("0.2"), M=128):
    pts = [rho * mp.expj(2 * mp.pi * (j + mp.mpf(1) / 2) / M) for j in range(M)]
    vals = [f(z) for z in pts]
    return {k: sum(v * pts[j] ** (-k) for j, v in enumerate(vals)) / M for k in range(lo, hi + 1)}


def factors(s, mu2):
    def rG(e):
        return mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e)

    def ms(e):
        return mp.power(s, -e) * mp.expj(mp.pi * e) * mp.power(mu2, e) / (16 * mp.pi ** 2)

    def B0(e):
        return rG(e) / (e * (1 - 2 * e)) * ms(e)

    def sC0(e):
        return rG(e) / e ** 2 * ms(e)
    return {"q": lambda e: -TF * 2 * (2 - 2 * e) / (3 - 2 * e) * B0(e),
            "Bg": lambda e: CA * (6 * (4 - 2 * e) - 5) / (4 * (3 - 2 * e)) * B0(e),
            "Bgh": lambda e: CA / (4 * (3 - 2 * e)) * B0(e),
            "Vq1-A": lambda e: (CF - CA / 2) * (-2 * sC0(e) - (3 + 2 * e) * B0(e)),
            "Vq1-NA": lambda e: -(CA / 2) * B0(e)}


def main():
    mp.mp.dps = 40
    here = Path(__file__).resolve().parents[1]
    ev = json.loads((here / "fixtures" / "events.json").read_text())["events"]
    out = {"schema": "qqbar-nl0-one-loop-products38/factor-series/1", "orders": [-2, 5],
           "note": "coefficient k of the Laurent series in eps, [re, im], raw measure; key event|scale|factor|argument", "series": {}}
    for e, v in ev.items():
        for sc, mu2 in (("mu_mt", mp.mpf(v["mt_GeV"]) ** 2), ("mu2_1", mp.mpf(1))):
            for arg in ("s", "K2"):
                F = factors(mp.mpf(v[arg + "_GeV2"]), mu2)
                for k, f in F.items():
                    ser = laurent(f, -2, 5)
                    out["series"][f"{e}|{sc}|{k}|{arg}"] = {str(o): [float(mp.re(c)), float(mp.im(c))] for o, c in ser.items()}
    (here / "fixtures" / "factor-series.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
