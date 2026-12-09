"""Portable independent scalar anchor for the four-line T1 masters 18, 19 (native 212) and 25, 26 (native 228).

Method credit: the independent review of this release (review.json, 'parametric_anchor'; its anchor.py). This is a
self-contained re-implementation that needs only the repository file benchmarks/oracle/native_planar/events.json and
mpmath; it uses no IBP, no differential equation and no transported value.

Native sector 212 = D3 D5 D7 D8 and 228 = D3 D6 D7 D8 are a massless one-loop bubble (D3 with D5, resp. D6)
inserted into a one-loop triangle with the two mass-m_t lines D7, D8.  With raw measure d^Dk/(i pi^{D/2}) per loop,
propagators 1/(q^2 - m^2 + i0) and m_t = 1:

  bubble:   int 1/[(-(k-a)^2)^A (-(k-b)^2)^B] = G(A, B) (-(a-b)^2 - i0)^(D/2-A-B)
  triangle: Feynman parameters, Cheng-Wu on x7 + x8 = 1, the x0 integral in closed form
            int_0^inf x^(lam-1) (1+x)^(nu-D) (C + B x - i0)^(D/2-nu)
              = C^(D/2-nu) Gamma(lam) Gamma(D/2-lam) / Gamma(D/2) 2F1(nu-D/2, lam; D/2; 1 - B/C + i0)
            with lam = A + B - D/2, nu = lam + n7 + n8, B = x7 (1 - S7) + x8 (1 - S8), C = 1 - x7 x8 S78,
            and the remaining x7 integral by mpmath quadrature (split where B = 0).

S7 = (q0-q7)^2, S8 = (q0-q8)^2, S78 = (q7-q8)^2 are built from the literal native momenta (p1, p2 incoming gluons,
t, b outgoing; D5 = (k-p1)^2, D6 = k^2, D7 = (l-p1-p2+b)^2 - 1, D8 = (l-t)^2 - 1; D3 = (k-l)^2).  The raw directions

  X = D3-dotted unit,   Y = (1 - 2 eps)(D7dot + D8dot) - eps D3dot

are evaluated on a circle |eps| = r and the Taylor coefficients of eps^3 X and eps^2 Y (weights 0..4) extracted by a
discrete Cauchy transform.  T1[18] = eps^3 sqrtG5 X(212), T1[19] = eps^2 sqrtC1 Y(212), T1[25] = eps^3 sqrtG2 X(228),
T1[26] = eps^2 sqrtC1 Y(228); release.py multiplies by the principal roots and compares with the transported masters.

    python -B -I reduction/sector247_common_four_line/anchor.py [--events archived,fresh,paper1] [--output FILE]
"""
import argparse
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EVENTS = "benchmarks/oracle/native_planar/events.json"
DPS, RADIUS, POINTS = 30, "0.03", 32
SECTORS = (212, 228)


def ext_products(native):
    """External scalar products from the native chart (h, s, t13, t14, t23, t24), m_t = 1."""
    h, s, t13, t14, t23, t24 = map(F, native)
    g = {("p1", "p1"): F(0), ("p2", "p2"): F(0), ("t", "t"): F(1), ("b", "b"): F(1),
         ("p1", "p2"): s / 2, ("p1", "t"): (1 - t13) / 2, ("p1", "b"): (1 - t14) / 2,
         ("p2", "t"): (1 - t23) / 2, ("p2", "b"): (1 - t24) / 2}
    pt = g["p1", "t"] + g["p2", "t"] + g["p1", "b"] + g["p2", "b"]
    g["t", "b"] = (h - s + 2 * pt - 2) / 2          # h = (p1 + p2 - t - b)^2
    for (a, c), v in list(g.items()):
        g[c, a] = v
    return g


def invariants(native, sector):
    g = ext_products(native)

    def sq(u):
        return sum(x * y * g[a, b] for a, x in u.items() for b, y in u.items())

    def diff(u, w):
        out = dict(u)
        for k, v in w.items():
            out[k] = out.get(k, 0) - v
        return {k: v for k, v in out.items() if v}
    q0 = {"p1": F(-1)} if sector == 212 else {}      # bubble momentum l - p1 (D3 D5) or l (D3 D6)
    q7 = {"p1": F(-1), "p2": F(-1), "b": F(1)}       # D7 = (l - p1 - p2 + b)^2 - 1
    q8 = {"t": F(-1)}                                # D8 = (l - t)^2 - 1
    return sq(diff(q0, q7)), sq(diff(q0, q8)), sq(diff(q7, q8))


def G(a, b, D):
    return mp.gamma(a + b - D / 2) * mp.gamma(D / 2 - a) * mp.gamma(D / 2 - b) / (mp.gamma(a) * mp.gamma(b) * mp.gamma(D - a - b))


def triangle_bubble(a, b, n7, n8, S7, S8, S78, eps):
    D = 4 - 2 * eps
    lam = a + b - D / 2
    nu = lam + n7 + n8
    beta = nu - D / 2
    pref = (-1) ** (a + b + n7 + n8) * G(a, b, D) * mp.gamma(beta) * mp.gamma(D / 2 - lam) / (
        mp.gamma(D / 2) * mp.gamma(n7) * mp.gamma(n8))
    tiny = mp.mpf(10) ** (-(mp.mp.dps + 5))

    def f(x7):
        x8 = 1 - x7
        B = x7 * (1 - S7) + x8 * (1 - S8)
        C = 1 - x7 * x8 * S78
        w = 1 - B / C
        if w >= 1:
            w = mp.mpc(w, tiny)
        return x7 ** (n7 - 1) * x8 ** (n8 - 1) * C ** (-beta) * mp.hyp2f1(beta, lam, D / 2, w)
    pts = [0, 1]
    if (1 - S7) * (1 - S8) < 0:
        pts = [0, (1 - S8) / ((1 - S8) - (1 - S7)), 1]
    return pref * mp.quad(f, pts)


def directions(S7, S8, S78, eps):
    i2111 = triangle_bubble(2, 1, 1, 1, S7, S8, S78, eps)
    i1121 = triangle_bubble(1, 1, 2, 1, S7, S8, S78, eps)
    i1112 = triangle_bubble(1, 1, 1, 2, S7, S8, S78, eps)
    return i2111, (1 - 2 * eps) * (i1121 + i1112) - eps * i2111


def taylor(values, r, n):
    out = []
    for k in range(5):
        s = sum(v * mp.expjpi(-2 * mp.mpf(j * k) / n) for j, v in enumerate(values)) / n
        out.append(s / r ** k)
    return out


def evaluate(native, sector, radius=RADIUS, points=POINTS, dps=DPS):
    with mp.workdps(dps):
        S7, S8, S78 = invariants(native, sector)
        s = [mp.mpf(x.numerator) / x.denominator for x in (S7, S8, S78)]
        r = mp.mpf(radius)
        xs, ys = [], []
        for j in range(points):
            z = r * mp.expjpi(2 * mp.mpf(j) / points)
            x, y = directions(*s, z)
            xs.append(z ** 3 * x)
            ys.append(z ** 2 * y)
        cx, cy = taylor(xs, r, points), taylor(ys, r, points)
        enc = lambda c: [mp.nstr(c.real, 22), mp.nstr(c.imag, 22)]  # noqa: E731
        return {"invariants_S7_S8_S78": [str(S7), str(S8), str(S78)], "eps3_X": [enc(c) for c in cx],
                "eps2_Y": [enc(c) for c in cy], "circle_radius": radius, "circle_points": points, "dps": dps}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--events", default="archived,fresh,paper1")
    ap.add_argument("--sectors", default="212,228")
    ap.add_argument("--output", type=Path, default=HERE / "anchor.json")
    a = ap.parse_args(argv)
    ev = json.loads((ROOT / EVENTS).read_text())
    doc = {"schema": "ttH-common247-four-line-parametric-anchor-v1", "method": __doc__.split("    python")[0].strip(),
           "events_file": EVENTS, "events": {}, "seconds": {}}
    for e in a.events.split(","):
        for sec in (int(x) for x in a.sectors.split(",")):
            t0 = time.perf_counter()
            doc["events"].setdefault(e, {})[str(sec)] = evaluate(ev[e]["native"], sec)
            doc["seconds"][f"{e}|{sec}"] = round(time.perf_counter() - t0, 1)
            print(e, sec, doc["seconds"][f"{e}|{sec}"], file=sys.stderr, flush=True)
    timing = doc.pop("seconds")
    a.output.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"output": str(a.output), "seconds": timing}, indent=1))


if __name__ == "__main__":
    main()
