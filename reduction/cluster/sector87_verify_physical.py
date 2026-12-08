"""Independent Feynman/Schwinger-parameter evaluation of all six sector-87 masters.

No IBP table, T1 row or transport enters the direct side.  With unit integer
powers and Ft^(nu), nu=f+eps, D=4-2eps,

    J = (-1)^(#integer lines) Gamma(a-D/2)/Gamma(nu) int x_F^(nu-1) U^(a-D) F^(D/2-a),
    F = sum_{i<j} x_i x_j (-(r_i-r_j)^2) + U x_B m^2 - i0,

and the invariants are taken from the exact Gram matrix of the 500 GeV event:
S=(r_N-r_A)^2=s, Q2=(r_N-r_B)^2=(pt+pH)^2>1, T=(r_B-r_F)^2=t24<0,
(r_A-r_B)^2=1 and the light-like pairs vanish.

  bubble {B,F}:     closed form -Gamma(nu+eps-1)/Gamma(nu) B(nu,2-eps-nu) 2F1(nu+eps-1,nu;2-eps;T)
  triangle {A,N,F}: closed form Gamma(nu+eps)Gamma(1-eps-nu)^2/Gamma(2-2eps-nu) (-s-i0)^(-eps-nu)
  triangle {N,B,F}: Cheng-Wu x_N in (0,inf), the x_N integral done as a 2F1 on
                    the physical (+i0) side of its cut, then 1-D quadrature
  box {A,N,B,F} f=0: Cheng-Wu x_A in (0,inf), the x_A integral as a 2F1 (both
                    signs of G handled with their -i0 phases), then 2-D
                    quadrature with the interior zero line of G (and its exit
                    point x_F0) as breakpoints.
  The box with f=1 is NOT checked here: after the x_A integration its real
  parameter integrand behaves like |G|^(-1-2eps) across the interior zero
  line, which is not integrable on the undeformed contour.

The T1 route gives G0 J_m = sum_r Rinv_{m,r}(eps) T1_r(eps)/root_r with T1_r
truncated after weight four.  The difference must vanish like a fixed power of
eps (pure truncation); a wrong row normalization, sign or root sheet leaves an
O(1) mismatch.  The negative control repeats the box comparison with sqrtG3 on
the other sheet.
"""

import argparse
import gzip
import json
import time
from multiprocessing import get_context
from pathlib import Path

import mpmath as mp

from sector87_evaluate import Reduction, load_bank, row_roots
from sector87_family import PROPS, Kinematics
from sector87_masters import ORDER
from sector87_scalars import BANKS
from sector87_tables import MASTERS

EPS = ("1/50", "1/100", "1/200")
CHECKED = MASTERS[:5]  # all but the f=1 box (see docstring)
DPS = 22


def invariants(chart):
    kin = Kinematics(chart)
    r = {n: PROPS[i][1] for i, n in enumerate("ANBCF")}
    sq = lambda a, b: kin.sp(tuple(x - y for x, y in zip(r[a], r[b])), tuple(x - y for x, y in zip(r[a], r[b])))  # noqa: E731
    if (sq("A", "B"), sq("N", "F"), sq("A", "F")) != (1, 0, 0):
        raise ValueError("unexpected on-shell pairs")
    return {"S": sq("N", "A"), "Q2": sq("N", "B"), "T": sq("B", "F")}


def num(x):
    return mp.mpf(x.numerator) / x.denominator


def h2f1_above(a, b, c, w):
    """2F1 at real w, on the +i0 side of the cut for w>1."""
    if w > 1:
        return mp.hyp2f1(a, b, c, mp.mpc(w, w * mp.mpf(10) ** (-mp.mp.dps + 4)))
    return mp.hyp2f1(a, b, c, w)


def direct(master, inv, eps):
    mp.mp.dps = DPS
    eps = mp.mpf(eps)
    S, Q2, T = (num(inv[k]) for k in ("S", "Q2", "T"))
    aA, aN, aB, aC, f = master
    nu = f + eps
    if (aA, aN, aB) == (0, 0, 1):
        # a=1+nu, F=xB(1-T xF) on the simplex, exponent D/2-a=1-eps-nu (Euclidean, T<0)
        return -mp.gamma(nu + eps - 1) / mp.gamma(nu) * mp.beta(nu, 2 - eps - nu) * mp.hyp2f1(nu + eps - 1, nu, 2 - eps, T)
    if (aA, aN, aB) == (1, 1, 0):
        return mp.gamma(nu + eps) * mp.gamma(1 - eps - nu) ** 2 / mp.gamma(2 - 2 * eps - nu) * (S ** (-eps - nu)) * mp.expj(mp.pi * (eps + nu))
    if (aA, aN, aB) == (0, 1, 1):
        # J = Gamma(nu+eps)/Gamma(nu) int xF^(nu-1) G^beta 2F1(-beta,1;2-eps;1-H/G+i0)/(1-eps)
        beta = -eps - nu

        def g(t):
            xF = t ** (1 / nu)
            xB = 1 - xF
            G = xB * (1 - T * xF)
            w = 1 + (Q2 - 1) / (1 - T * xF)
            return G**beta * h2f1_above(-beta, 1, 2 - eps, w)

        return mp.gamma(nu + eps) / mp.gamma(nu + 1) / (1 - eps) * mp.quad(g, [0, 1])
    if (aA, aN, aB) == (1, 1, 1):
        beta = -1 - eps - nu
        c = 2 - eps

        def inner(xF, xN):
            xB = 1 - xN - xF
            G = xB * (1 - Q2 * xN - T * xF)
            if G == 0:
                return mp.mpf(0)  # measure-zero line of an integrable singularity
            if G > 0:
                return G**beta * h2f1_above(-beta, 1, c, 1 + S * xN / G)
            return (-G) ** beta * mp.expj(-mp.pi * beta) * mp.hyp2f1(-beta, 1, c, 1 - S * xN / (-G))

        def outer(t):
            xF = t ** (1 / nu) if f == 0 else t
            top = 1 - xF
            pts = [0, top]
            star = (1 - T * xF) / Q2
            if 0 < star < top:
                pts = [0, star, top]
            val = mp.quad(lambda xN: inner(xF, xN), pts)
            return val if f == 0 else val * xF ** (nu - 1)

        pref = mp.gamma(nu + 1 + eps) / (mp.gamma(nu + 1) if f == 0 else mp.gamma(nu)) / (1 - eps)
        # The interior zero line of G leaves the simplex at xF0=(Q2-1)/(Q2-T): outer breakpoint.
        xF0 = (Q2 - 1) / (Q2 - T)
        return -pref * mp.quad(outer, [0, xF0**nu if f == 0 else xF0, 1])
    raise ValueError(master)


def _job(args):
    master, inv, eps = args
    t0 = time.perf_counter()
    v = direct(master, inv, mp.mpf(mp.fraction(*map(int, eps.split("/")))))
    return master, eps, v, time.perf_counter() - t0


def t1_route(red, bank_rows, rv, eps):
    Rinv = red.numeric_inverse(mp.mpf(eps))
    G0 = mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)
    out = {}
    for mi, m in enumerate(MASTERS):
        z = mp.mpc(0)
        for ri, r in enumerate(ORDER):
            val = mp.fsum(c * mp.mpf(eps) ** k for k, c in enumerate(bank_rows[ri][0]))
            z += Rinv[mi][ri] * val / rv[r]
        out[m] = z / G0
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tables", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--workers", type=int, default=18)
    args = ap.parse_args()
    t0 = time.perf_counter()
    doc = json.loads(gzip.decompress(args.tables.read_bytes()))
    chart = doc["chart"]
    inv = invariants(chart)
    jobs = [(m, inv, e) for e in EPS for m in CHECKED]
    with get_context("fork").Pool(args.workers) as pool:
        res = pool.map(_job, jobs)
    t1 = time.perf_counter()
    mp.mp.dps = 40
    red = Reduction(chart, doc)
    banks, _ = load_bank(BANKS["500_GeV"], chart)
    rv, radicands = row_roots(chart)
    report = {"invariants": {k: str(v) for k, v in inv.items()}, "radicands": radicands, "direct_seconds_per_job": {}, "regulators": {}}
    rel = {}
    for master, e, v, secs in res:
        report["direct_seconds_per_job"][f"{list(master)} eps={e}"] = round(secs, 2)
    direct_vals = {(m, e): v for m, e, v, _ in res}
    for e in EPS:
        eps = mp.mpf(mp.fraction(*map(int, e.split("/"))))
        entry = {}
        for b in ("s4", "s0"):
            route = t1_route(red, banks[b], rv, eps)
            entry[b] = {}
            for m in CHECKED:
                d = mp.mpc(direct_vals[m, e])
                r = route[m]
                x = abs(r - d) / abs(d)
                rel.setdefault(m, {}).setdefault(e, mp.mpf(0))
                rel[m][e] = max(rel[m][e], x)
                entry[b][str(list(m))] = {
                    "direct": [mp.nstr(d.real, 18), mp.nstr(d.imag, 18)],
                    "T1_route": [mp.nstr(r.real, 18), mp.nstr(r.imag, 18)],
                    "relative_difference": mp.nstr(x, 6),
                }
        # Negative control: sqrtG3 on the other sheet.
        bad = dict(rv)
        bad[41] = -bad[41]
        route = t1_route(red, banks["s4"], bad, eps)
        entry["negative_control_sqrtG3_other_sheet_box_relative_difference"] = {
            str(list(m)): mp.nstr(abs(route[m] - direct_vals[m, e]) / abs(direct_vals[m, e]), 6) for m in CHECKED[4:]
        }
        report["regulators"][e] = entry
    scaling = {}
    for m in CHECKED:
        r = [rel[m][e] for e in EPS]
        scaling[str(list(m))] = {
            "max_relative_difference": [mp.nstr(x, 4) for x in r],
            "exponents_between_successive_halvings": [mp.nstr(mp.log(r[i] / r[i + 1]) / mp.log(2), 4) for i in range(len(r) - 1)],
        }
    report["scaling"] = scaling
    worst_last = max(rel[m][EPS[-1]] for m in CHECKED)
    neg = min(
        mp.mpf(v)
        for e in EPS
        for v in report["regulators"][e]["negative_control_sqrtG3_other_sheet_box_relative_difference"].values()
    )
    report["max_relative_difference_at_smallest_eps"] = mp.nstr(worst_last, 6)
    report["negative_control_min_relative_difference"] = mp.nstr(neg, 6)
    report["seconds"] = {"direct_parallel_wall": t1 - t0, "total": time.perf_counter() - t0}
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ("scaling", "max_relative_difference_at_smallest_eps", "negative_control_min_relative_difference", "seconds")}, indent=1))
    if worst_last > 1e-4 or any(mp.mpf(x) < 1.5 for s in scaling.values() for x in s["exponents_between_successive_halvings"]):
        raise ValueError("direct parameter integrals disagree with the T1 route")
    if neg < 1e-2:
        raise ValueError("negative control not detected")


if __name__ == "__main__":
    main()
