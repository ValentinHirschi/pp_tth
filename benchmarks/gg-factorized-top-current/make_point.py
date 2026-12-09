"""Build a physical g g -> t tbar H point from rational masses and five rational invariants.

Invariants: s = (p1+p2)^2, y13 = 2 p1.p3, y23 = 2 p2.p3, y14 = 2 p1.p4, y24 = 2 p2.p4 (p1, p2
incoming along +z/-z in the CM frame, p3 top, p4 antitop, p5 Higgs).  mH fixes the azimuth.
Usage: python -B make_point.py NAME MT MH S Y13 Y23 Y14 Y24 > point.json  (rationals as a/b)
"""
import json
import sys
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 50


def build(name, mt, mh, s, y13, y23, y14, y24):
    F = [Fraction(x) for x in (mt, mh, s, y13, y23, y14, y24)]
    mt, mh, s, y13, y23, y14, y24 = [mp.mpf(x.numerator) / x.denominator for x in F]
    rs = mp.sqrt(s)
    E3, z3 = (y13 + y23) / (2 * rs), (y23 - y13) / (2 * rs)
    E4, z4 = (y14 + y24) / (2 * rs), (y24 - y14) / (2 * rs)
    t3, t4 = mp.sqrt(y13 * y23 / s - mt**2), mp.sqrt(y14 * y24 / s - mt**2)
    p34 = (mh**2 - s + (y13 + y23 + y14 + y24) - 2 * mt**2) / 2
    cphi = (E3 * E4 - z3 * z4 - p34) / (t3 * t4)
    assert -1 < cphi < 1, "unphysical invariants"
    sphi = mp.sqrt(1 - cphi**2)
    p1 = [rs / 2, 0, 0, rs / 2]
    p2 = [rs / 2, 0, 0, -rs / 2]
    p3 = [E3, t3, 0, z3]
    p4 = [E4, t4 * cphi, t4 * sphi, z4]
    p5 = [a + b - c - d for a, b, c, d in zip(p1, p2, p3, p4)]
    m5 = p5[0] ** 2 - p5[1] ** 2 - p5[2] ** 2 - p5[3] ** 2
    assert abs(m5 - mh**2) < mp.mpf(10) ** -30 and p5[0] > mh
    return {"name": name, "mt_GeV": float(mt), "mh_GeV": float(mh),
            "rational_inputs": {k: str(v) for k, v in zip(("mt", "mh", "s", "y13", "y23", "y14", "y24"), F)},
            "momenta_GeV": [[float(c) for c in p] for p in (p1, p2, p3, p4, p5)]}


if __name__ == "__main__":
    print(json.dumps(build(*sys.argv[1:]), indent=1))
