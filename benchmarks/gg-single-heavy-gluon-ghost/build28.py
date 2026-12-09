"""Symbolic build of the 28 single-heavy open-H s-channel x gluon/ghost-loop graphs, exact in D.

Per graph and colour branch: colour coordinates in (T^aT^b, T^bT^a, delta), exact constant and a Lorentz
expression whose coefficients are exact rational functions of (D, s, M=m_t^2).  Each term carries the
closed-top atom ~G (numerical massive Feynman-parameter integral, see engine_h.massive_atom) and, when the
gauge loop has a scale, one factor I2(s) from the massless loop (implicit, as in k7q2).

Usage: python -B build28.py [--massless] [--ghost-sign -1] [--only NAME ...] [--out FILE]
  --massless : control; closed top -> massless quark (no mass terms, massless integration), result x I2^2.
"""
import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from census import select, load_full
from colour import coordinates
from graphs_h import build_graph  # noqa: E402
from kin import TT_AB, TT_BA  # noqa: E402
from engine_h import DF, SF, MF  # noqa: E402

DELTA = np.einsum("ab,ij->abij", np.eye(8), np.eye(3))
BASIS = [TT_AB, TT_BA, DELTA]


def frac(x, tol=1e-12):
    f = Fraction(x).limit_denominator(10**6)
    if abs(float(f) - x) > tol:
        raise ValueError(f"not a simple rational: {x}")
    return f


def cfrac(z):
    return [str(frac(z.real)), str(frac(z.imag))]


def colour_coordinates(c):
    A = np.stack([b.reshape(-1) for b in BASIS], axis=1)
    sol, *_ = np.linalg.lstsq(A, c.reshape(-1), rcond=None)
    resid = np.linalg.norm(A @ sol - c.reshape(-1)) / max(np.linalg.norm(c), 1e-300)
    if resid > 1e-13:
        raise ValueError(f"colour tensor outside the ordered basis: {resid}")
    return [cfrac(complex(z)) for z in sol], float(resid)


def poly_terms(p):
    # field generators are (D, s, M)
    return [[m[0], m[1], m[2], str(Fraction(int(c.numerator), int(c.denominator)))] for m, c in p.terms()]


def serialise_expr(e):
    return [[[list(p) for p in key], {"num": poly_terms(c.numer), "den": poly_terms(c.denom)}]
            for key, c in sorted(e.terms.items())]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--massless", action="store_true")
    ap.add_argument("--ghost-sign", type=int, default=-1)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    sel = select()
    labelled = load_full()
    routes = {r["id"]: r for r in labelled["routes"]}
    gram = [[complex(np.sum(np.conj(a) * b)) for b in BASIS] for a in BASIS]
    out = {"conventions": {
        "amplitude": "i M = sum of Feynman diagrams; per loop (i/(16 pi^2)) mu^{2 eps} d^Dk/(i pi^{D/2}) [raw]",
        "expression": "i M_graph / (i/(16 pi^2))^2 = sum_branches colour*const*expr; expr terms x ~G atom (massive loop, "
                      "includes Gamma(eps)) x I2(s) (massless loop); mu^{2eps} per loop at evaluation",
        "massless_control": args.massless, "ghost_sign": args.ghost_sign,
        "gauge": "Feynman gauge xi=1, FP ghosts; closed ghost and fermion loops -1 each",
        "spin": "D-dim loop algebra, Tr 1 = 4, HV external states"},
        "colour_basis": ["(T^a T^b)_ij", "(T^b T^a)_ij", "delta^ab delta_ij"],
        "colour_gram": [[cfrac(z) for z in row] for row in gram], "graphs": []}
    t00 = time.perf_counter()
    for g in sel["graphs"]:
        if args.only and g["name"] not in args.only:
            continue
        t0 = time.perf_counter()
        r = routes[g["id"]]
        b = build_graph(r, ghost_sign=args.ghost_sign, closed_mass=not args.massless)
        dt = time.perf_counter() - t0
        aut = int(r["weight"].split("AutG(")[1].split(")")[0])
        if aut != b["symmetry_factor"]:
            raise SystemExit(f"{g['name']}: symmetry {b['symmetry_factor']} vs AutG {aut}")
        inv_sign = -1 if "InternalFermionLoopSign(-1)" in r["weight"] else 1
        if args.ghost_sign == -1 and inv_sign != b["loop_sign"]:
            raise SystemExit(f"{g['name']}: loop sign {b['loop_sign']} vs route {inv_sign}")
        branches = []
        for br in b["branches"]:
            coords, resid = colour_coordinates(br["colour"])
            if coords != coordinates(br["colour_factors"]):
                raise ValueError(f"{g['name']}: exact SU(3) colour-coordinate check")
            branches.append({"colour": coords, "colour_residual": resid, "const": cfrac(br["const"]),
                             "expr": serialise_expr(br["expr"])})
        out["graphs"].append({
            "name": g["name"], "id": g["id"], "subset": g["subset"], "closed_top": g["closed_top"],
            "route_weight": r["weight"], "loop_lines": b["loop_lines"], "massive_loops": b["massive_loops"],
            "gluon_at_top_vertex": b["gluon_at_top_vertex"], "loop_sign": b["loop_sign"],
            "symmetry_factor": b["symmetry_factor"], "scaleless": b["scaleless"],
            "proven_scaleless_in_inventory": g["proven_scaleless_in_inventory"],
            "tree_gluon_propagators": b["tree_gluon_propagators"],
            "branches": branches, "build_seconds": dt})
        nterms = sum(len(x["expr"]) for x in branches)
        print(f"{g['name']} {g['subset']} {g['closed_top']} scaleless={b['scaleless']} terms={nterms} {dt:.2f}s", flush=True)
    out["build_seconds_total"] = time.perf_counter() - t00
    Path(args.out).write_text(json.dumps(out))


if __name__ == "__main__":
    main()
