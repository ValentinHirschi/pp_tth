"""Independent Feynman/Schwinger-parameter evaluation of the sector-151 masters.

No IBP table, T1 row or transport enters the direct side.  With unit integer
powers and Ft^(nu), nu=f+eps, D=4-2eps,

    J = (-1)^(#integer lines) Gamma(a-D/2)/Gamma(nu) int x_F^(nu-1) U^(a-D) F^(D/2-a),
    F = sum_{i<j} x_i x_j (-(r_i-r_j)^2) + U x_C m^2 - i0,

and the invariants are taken from the exact Gram matrix of the 500 GeV event:
S=(r_N-r_A)^2=s, Q2=(r_A-r_C)^2=(pH+ptbar)^2>1, T=(r_C-r_F)^2=t13<0,
(r_N-r_C)^2=1 and the light-like pairs (N,F), (A,F) vanish.  Every sector-151
master is the sector-87 master under the exact relabelling
A87->N, N87->A, B->C (on-shell pair A87B -> NC, S, Q2, T as above), so the
parameter integrals of sector87-MjRYgLJZ are reused with these invariants:

  bubble {C,F}:     closed form -Gamma(nu+eps-1)/Gamma(nu) B(nu,2-eps-nu) 2F1(nu+eps-1,nu;2-eps;T)
  triangle {A,N,F}: closed form Gamma(nu+eps)Gamma(1-eps-nu)^2/Gamma(2-2eps-nu) (-s-i0)^(-eps-nu)
  triangle {A,C,F}: Cheng-Wu x_A in (0,inf), the x_A integral done as a 2F1 on
                    the physical (+i0) side of its cut, then 1-D quadrature
  box {A,N,C,F} f=0: Cheng-Wu x_N in (0,inf), the x_N integral as a 2F1 (both
                    signs of G handled with their -i0 phases), then 2-D
                    quadrature with the interior zero line of G (and its exit
                    point x_F0) as breakpoints.
  box {A,N,C,F} f=1 (row 44): NOT at eps>0 (an |G|^(-1-2eps) singularity
                    across the interior zero line of G is not integrable on
                    the undeformed real contour).  At eps<0 it is integrable,
                    and ``box_negative_eps`` evaluates the same Cheng-Wu x_N
                    form there (see below).

Row 44 at negative eps (``--row44``).  For -1/2 < eps < 0 the f=1 box is an
ordinary convergent parameter integral with the Feynman -i0 carried by the
explicit phases of G<0 and by the +i0 side of the 2F1 cut.  Every integrable
singularity is an endpoint of a subinterval: x_N = 0 (2F1 at z -> 1, power
-1-3eps), the zero line x_N = (1-T x_F)/Q2 and x_N = 1-x_F (power -1-2eps), and
in x_F the exit point x_F0 = (Q2-1)/(Q2-T), x_F = 0 and 1.  Each subinterval is
mapped by u -> u^k/(u^k+(1-u)^k) and integrated by Gauss-Legendre, with the
distances to both ends carried separately (no cancellation), and near z = 1 the
2F1 is evaluated through its exact 1-z connection formula (the +i0 side as
(1-z) - i0), because 1 + S x_N/G is not representable there.  The T1 route of
the f=1 box involves row 44 alone (its master-matrix row is diagonal), so the
comparison tests the full analytic function row 44(eps) = sum_{k<=4} w_k eps^k
+ O(eps^5) at finite eps, both charts and both boundaries; it is not an
order-by-order test.  Fitting (D/T - 1) row44_trunc / eps^4 = dw4 + w5 eps +
w6 eps^2 over three eps gives the weight-4 mismatch dw4.  Quadrature scope:
two maps/node counts (k=20, n=128 vs k=12, n=96).  Controls that must fail:
conjugated row 44 (anti-causal), row 44 without weight 4, row 44 with the
opposite sign, and the direct value with +i0 (complex conjugate).

The T1 route gives G0 J_m = sum_r Rinv_{m,r}(eps) T1_r(eps)/root_r with T1_r
truncated after weight four.  The difference must vanish like a fixed power of
eps (pure truncation); a wrong row normalization, sign or root sheet leaves an
O(1) mismatch.  The negative control repeats the box comparison with sqrtG4 on
the other sheet.
"""

import argparse
import gzip
import json
import time
from multiprocessing import get_context
from pathlib import Path

import mpmath as mp

from sector151_evaluate import Reduction, load_bank, row_roots
from sector151_family import PROPS, Kinematics
from sector151_masters import BOX_ROW, ORDER
from sector151_scalars import BANKS
from sector151_tables import MASTERS

ROW44_EPS = ("-1/10", "-3/40", "-1/20")
ROW44_MAIN = {"dps": 20, "n": 128, "k": 20}
ROW44_VARIANT = {"dps": 20, "n": 96, "k": 12}
ROW44_TOL = {"relative_at_-1/20": 1e-3, "dw4_over_w4": 1e-2, "control_dw4_over_w4_at_least": 1e-1}

EPS = ("1/50", "1/100", "1/200")
CHECKED = MASTERS[:5]  # all but the f=1 box (see docstring)
DPS = 22


def invariants(chart):
    kin = Kinematics(chart)
    r = {n: PROPS[i][1] for i, n in enumerate("ANBCF")}
    sq = lambda a, b: kin.sp(tuple(x - y for x, y in zip(r[a], r[b])), tuple(x - y for x, y in zip(r[a], r[b])))  # noqa: E731
    if (sq("N", "C"), sq("N", "F"), sq("A", "F")) != (1, 0, 0):
        raise ValueError("unexpected on-shell pairs")
    return {"S": sq("N", "A"), "Q2": sq("A", "C"), "T": sq("C", "F")}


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
    if aB:
        raise ValueError(master)
    # Exact relabelling onto the sector-87 parameter integrals (A87<-N, N87<-A, B87<-C).
    aA, aN, aB = aN, aA, aC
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


def _gl(n):
    import numpy as np

    x, w = np.polynomial.legendre.leggauss(n)
    return [mp.mpf(float((xi + 1) / 2)) for xi in x], [mp.mpf(float(wi / 2)) for wi in w]


def sig_nodes(L, n, k):
    """GL on [0, L] mapped by u -> u^k/(u^k+(1-u)^k): (distance from left, from right, weight)."""
    us, ws = _gl(n)
    out = []
    for u, w in zip(us, ws):
        p, q = u**k, (1 - u) ** k
        s = p + q
        out.append((L * p / s, L * q / s, w * L * k * (u ** (k - 1) * q + p * (1 - u) ** (k - 1)) / s**2))
    return out


def box_negative_eps(f, eps, inv, n, k, dps):
    """Direct box {A,N,C,Ft} with Ft^(f+eps) (Cheng-Wu x_N form) for f=1, -1/2 < eps < 0."""
    mp.mp.dps = dps
    eps = mp.mpf(eps)
    if not (f == 1 and -mp.mpf(1) / 2 < eps < 0):
        raise ValueError("box_negative_eps needs f=1 and -1/2 < eps < 0")
    S, Q2, T = (num(inv[x]) for x in ("S", "Q2", "T"))
    if not (S > 0 and Q2 > 1 and T < 0):
        raise ValueError("unexpected sign structure of the box invariants")
    nu = f + eps
    beta = -1 - eps - nu
    c = 2 - eps
    a = -beta
    pw = c - a - 1
    A = mp.gamma(c) * mp.gamma(pw) / (mp.gamma(c - a) * mp.gamma(c - 1))
    B = mp.gamma(c) * mp.gamma(-pw) / mp.gamma(a)
    tiny = mp.mpf(10) ** (-mp.mp.dps + 4)

    def hyp(w):
        """2F1(a,1;c;1-w), real w; for w<0 (z>1) on the +i0 side, i.e. w - i0."""
        if abs(w) <= mp.mpf(1) / 2:
            wp = w**pw if w > 0 else (-w) ** pw * mp.expj(-mp.pi * pw)
            return A * mp.hyp2f1(a, 1, 1 - pw, w) + B * wp * mp.hyp2f1(c - a, c - 1, pw + 1, w)
        z = 1 - w
        return mp.hyp2f1(a, 1, c, mp.mpc(z, z * tiny)) if z > 1 else mp.hyp2f1(a, 1, c, z)

    def inner(xN, xB, gap):  # G = xB (1 - Q2 xN - T xF) = xB Q2 gap
        G = xB * Q2 * gap
        w = -S * xN / G
        return G**beta * hyp(w) if G > 0 else (-G) ** beta * mp.expj(-mp.pi * beta) * hyp(w)

    def in_int(xF, d0, top):  # d0 = xF0 - xF, top = 1 - xF, both accurate
        star = (1 - T * xF) / Q2
        ts = (Q2 - T) / Q2 * d0  # top - star
        tot = mp.mpc(0)
        if ts > 0:
            for da, db, w in sig_nodes(star, n, k):
                tot += w * inner(da, ts + db, db)
            for da, db, w in sig_nodes(ts, n, k):
                tot += w * inner(star + da, db, -da)
        else:
            for da, db, w in sig_nodes(top, n, k):
                tot += w * inner(da, db, db - ts)
        return tot

    xF0 = (Q2 - 1) / (Q2 - T)
    tot = mp.mpc(0)
    for da, db, w in sig_nodes(xF0, n, k):
        tot += w * da ** (nu - 1) * in_int(da, db, 1 - da)
    for da, db, w in sig_nodes(1 - xF0, n, k):
        tot += w * (xF0 + da) ** (nu - 1) * in_int(xF0 + da, -da, db)
    return -mp.gamma(nu + 1 + eps) / mp.gamma(nu) / (1 - eps) * tot


def _job44(args):
    point, inv, e, opts = args
    t0 = time.perf_counter()
    v = box_negative_eps(1, mp.mpf(mp.fraction(*map(int, e.split("/")))), inv, opts["n"], opts["k"], opts["dps"])
    return point, e, opts["n"], (str(v.real), str(v.imag)), time.perf_counter() - t0


def row44_report(charts, workers):
    """Direct f=1 box at negative eps vs the T1 route (row 44) at every chart given."""
    jobs = [(p, c["inv"], e, o) for p, c in charts.items() for e in ROW44_EPS for o in (ROW44_MAIN, ROW44_VARIANT)]
    t0 = time.perf_counter()
    with get_context("fork").Pool(min(workers, len(jobs))) as pool:
        res = pool.map(_job44, jobs, chunksize=1)
    wall = time.perf_counter() - t0
    mp.mp.dps = 40
    vals = {(p, e, n): mp.mpc(*v) for p, e, n, v, _ in res}
    out = {"eps": list(ROW44_EPS), "quadrature": {"main": ROW44_MAIN, "variant": ROW44_VARIANT},
           "tolerances": ROW44_TOL, "seconds_per_job": {f"{p} eps={e} n={n}": round(s, 1) for p, e, n, _, s in res},
           "parallel_wall_seconds": round(wall, 1), "charts": {}}
    worst = {"relative_at_-1/20": 0, "dw4_over_w4": 0}
    controls_min = mp.inf
    i44 = ORDER.index(44)
    variants = ("T1_route", "row44_conjugated_anticausal", "row44_without_weight_4", "row44_opposite_sign",
                "direct_with_plus_i0_conjugated")

    def fit(points):
        """(eps, y) x3 -> y = a + b eps + c eps^2 (Newton divided differences)."""
        (e1, y1), (e2, y2), (e3, y3) = points
        f12, f23 = (y2 - y1) / (e2 - e1), (y3 - y2) / (e3 - e2)
        cc = (f23 - f12) / (e3 - e1)
        bb = f12 - cc * (e1 + e2)
        return y1 - bb * e1 - cc * e1**2, bb

    for p, c in charts.items():
        red, banks, rv = c["red"], c["banks"], c["rv"]
        entry = {"invariants": {k: str(v) for k, v in c["inv"].items()}, "boundaries": {}}
        for b in ("s4", "s0"):
            w44 = banks[b][i44][0]
            pts = {v: [] for v in variants}
            per = {}
            for e in ROW44_EPS:
                eps = mp.mpf(mp.fraction(*map(int, e.split("/"))))
                Rinv = red.numeric_inverse(eps)
                if any(Rinv[5][j] != 0 for j in range(6) if j != i44):
                    raise ValueError("box f=1 is not diagonal in row 44")
                G0 = mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)
                scale = Rinv[5][i44] / rv[44] / G0  # box f=1 = scale * row44(eps)
                D, Dv = vals[p, e, ROW44_MAIN["n"]], vals[p, e, ROW44_VARIANT["n"]]
                routes = {  # (truncated row-44 value, direct value it is compared with)
                    "T1_route": (mp.fsum(cf * eps**kk for kk, cf in enumerate(w44)), D),
                    "row44_conjugated_anticausal": (mp.fsum(mp.conj(cf) * eps**kk for kk, cf in enumerate(w44)), D),
                    "row44_without_weight_4": (mp.fsum(cf * eps**kk for kk, cf in enumerate(w44[:4])), D),
                    "row44_opposite_sign": (-mp.fsum(cf * eps**kk for kk, cf in enumerate(w44)), D),
                    "direct_with_plus_i0_conjugated": (mp.fsum(cf * eps**kk for kk, cf in enumerate(w44)), mp.conj(D)),
                }
                for v, (tr, dd) in routes.items():
                    pts[v].append((eps, (dd / (scale * tr) - 1) * tr / eps**4))
                trunc = routes["T1_route"][0]
                T = scale * trunc
                rel = abs(D - T) / abs(T)
                per[e] = {"direct": [mp.nstr(D.real, 15), mp.nstr(D.imag, 15)], "T1_route": [mp.nstr(T.real, 15), mp.nstr(T.imag, 15)],
                          "relative_difference": mp.nstr(rel, 4),
                          "quadrature_scope_relative_main_vs_variant": mp.nstr(abs(D - Dv) / abs(D), 3),
                          "weight4_term_over_row44": mp.nstr(abs(w44[4] * eps**4) / abs(trunc), 3),
                          "controls_relative_difference": {v: mp.nstr(abs(scale * tr - dd) / abs(dd), 3)
                                                           for v, (tr, dd) in routes.items() if v != "T1_route"}}
                if e == "-1/20":
                    worst["relative_at_-1/20"] = max(worst["relative_at_-1/20"], rel)
            fits = {v: fit(pts[v]) for v in variants}
            dw4 = {v: abs(a) / abs(w44[4]) for v, (a, _) in fits.items()}
            worst["dw4_over_w4"] = max(worst["dw4_over_w4"], dw4["T1_route"])
            for v in variants[1:]:
                controls_min = min(controls_min, dw4[v] / ROW44_TOL["control_dw4_over_w4_at_least"])
            entry["boundaries"][b] = {"by_eps": per, "fit_dw4_over_w4": mp.nstr(dw4["T1_route"], 3),
                                      "fit_w5": [mp.nstr(fits["T1_route"][1].real, 4), mp.nstr(fits["T1_route"][1].imag, 4)],
                                      "controls_fit_dw4_over_w4": {v: mp.nstr(dw4[v], 3) for v in variants[1:]},
                                      "row44_weights_0_4": [[mp.nstr(x.real, 12), mp.nstr(x.imag, 12)] for x in w44]}
        out["charts"][p] = entry
    out["worst"] = {k: mp.nstr(v, 3) for k, v in worst.items()}
    out["controls_min_dw4_over_required"] = mp.nstr(controls_min, 3)
    out["failures"] = []
    if worst["relative_at_-1/20"] > ROW44_TOL["relative_at_-1/20"] or worst["dw4_over_w4"] > ROW44_TOL["dw4_over_w4"]:
        out["failures"].append(f"row 44 disagrees with the direct f=1 box: {out['worst']}")
    if controls_min < 1:
        out["failures"].append("a row-44 control was not rejected")
    return out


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
    ap.add_argument("--tables-paper1", type=Path, help="fixed_mass_paper1 tables: adds paper1 to the row-44 test")
    ap.add_argument("--skip-eps-positive", action="store_true", help="row-44 test only (cost measurements)")
    args = ap.parse_args()
    t0 = time.perf_counter()
    doc = json.loads(gzip.decompress(args.tables.read_bytes()))
    chart = doc["chart"]
    inv = invariants(chart)
    mp.mp.dps = 40
    red = Reduction(chart, doc)
    banks, _ = load_bank(BANKS["500_GeV"], chart)
    rv, radicands = row_roots(chart)
    charts = {"500_GeV": {"inv": inv, "red": red, "banks": banks, "rv": rv}}
    if args.tables_paper1:
        d1 = json.loads(gzip.decompress(args.tables_paper1.read_bytes()))
        if d1.get("point") != "fixed_mass_paper1":
            raise ValueError("--tables-paper1 are not paper1 tables")
        b1, _ = load_bank(BANKS["fixed_mass_paper1"], d1["chart"])
        charts["fixed_mass_paper1"] = {"inv": invariants(d1["chart"]), "red": Reduction(d1["chart"], d1), "banks": b1,
                                       "rv": row_roots(d1["chart"])[0]}
    t44 = time.perf_counter()
    row44 = row44_report(charts, args.workers)
    t44 = time.perf_counter() - t44
    print("row 44:", json.dumps(row44["worst"]), "controls", row44["controls_min_dw4_over_required"], f"{t44:.1f}s", flush=True)
    if args.skip_eps_positive or row44["failures"]:
        args.output.write_text(json.dumps({"row44_box_f1_negative_eps": row44}, indent=2) + "\n")
        if row44["failures"]:
            raise ValueError(row44["failures"])
        return
    t0 = time.perf_counter()
    jobs = [(m, inv, e) for e in EPS for m in CHECKED]
    with get_context("fork").Pool(args.workers) as pool:
        res = pool.map(_job, jobs)
    t1 = time.perf_counter()
    mp.mp.dps = 40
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
        # Negative control: sqrtG4 on the other sheet.
        bad = dict(rv)
        bad[BOX_ROW] = -bad[BOX_ROW]
        route = t1_route(red, banks["s4"], bad, eps)
        entry["negative_control_sqrtG4_other_sheet_box_relative_difference"] = {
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
        for v in report["regulators"][e]["negative_control_sqrtG4_other_sheet_box_relative_difference"].values()
    )
    report["max_relative_difference_at_smallest_eps"] = mp.nstr(worst_last, 6)
    report["negative_control_min_relative_difference"] = mp.nstr(neg, 6)
    report["row44_box_f1_negative_eps"] = row44
    report["seconds"] = {"direct_parallel_wall": t1 - t0, "row44_wall": t44, "total": time.perf_counter() - t0 + t44}
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ("scaling", "max_relative_difference_at_smallest_eps", "negative_control_min_relative_difference", "seconds")}, indent=1))
    if worst_last > 1e-4 or any(mp.mpf(x) < 1.5 for s in scaling.values() for x in s["exponents_between_successive_halvings"]):
        raise ValueError("direct parameter integrals disagree with the T1 route")
    if neg < 1e-2:
        raise ValueError("negative control not detected")


if __name__ == "__main__":
    main()
