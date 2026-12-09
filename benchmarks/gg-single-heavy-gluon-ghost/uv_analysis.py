"""Reduce uv_rows*.json (exact UV residues per one-loop subgraph of the 28 heavy routes) to ghost-sign
sensitive statements:
  SE  : sum of YM self-energies (gluon + ghost bubbles; 8 + 8 graphs carry one each) is transverse
        [coef(e1.e1) + s coef((e1.p2)^2) = 0] and equals -15/2 x the closed-top bubble (16 graphs carry one each),
        i.e. (5/3 C_A)/(-4/3 T_F) with C_A = 3, T_F = 1/2.
  V   : the complete YM (g1, g2, G*) vertex at fixed H position (gluon triangle, both ghost orientations, s- and
        t/u-type four-gluon bubbles) equals -3 x the f-part of the closed-top triangles (both orientations;
        4 graphs per H position carry 2 copies), i.e. (2/3 C_A)/(-4/3 T_F).
Usage: python -B uv_analysis.py ROWS.json
"""
import json
import sys
from collections import defaultdict

import sympy as sp
from fractions import Fraction

S = sp.Symbol("s")


def load(path):
    rows = json.load(open(path))["rows"]
    acc = defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
    graphs = defaultdict(set)
    seen = set()
    for r in rows:
        if r["role"].startswith("TOP"):
            # the closed-top loop is identical in every four-gluon colour branch: count it once per graph
            tag = (r["graph"], r["role"], r["test"], r["key"])
            if tag in seen:
                continue
            seen.add(tag)
        fr = [Fraction(x).limit_denominator(10**6) for x in r["scale"]]
        sc = sp.Rational(fr[0].numerator, fr[0].denominator) + sp.I * sp.Rational(fr[1].numerator, fr[1].denominator)
        v = sp.sympify(r["value_D4"], locals={"s": S}, rational=True)
        key = (r["role"], r["H_position_gluon_at_top_vertex"] if r["role"].endswith("_V") else None, r["test"])
        acc[key][r["key"]] += sc * v
        graphs[key].add(r["graph"])
    return acc, graphs


def main():
    acc, graphs = load(sys.argv[1])
    out = {"graph_counts": {str(k): len(v) for k, v in graphs.items()}}
    # self energies
    ym, top = acc[("YM_SE", None, "e1e1")], acc[("TOP_SE", None, "e1e1")]
    kg = json.dumps([["e1", "e1"]])
    kq = json.dumps([["e1", "p2"], ["e1", "p2"]])
    nym = len(graphs[("YM_SE", None, "e1e1")]) / 2  # gluon+ghost pairs
    ntop = len(graphs[("TOP_SE", None, "e1e1")])
    ym_g, ym_q = sp.simplify(ym[kg] / nym), sp.simplify(ym[kq] / nym)
    tp_g, tp_q = sp.simplify(top[kg] / ntop), sp.simplify(top[kq] / ntop)
    out["SE"] = {"YM_transverse_residual": str(sp.simplify(ym_g + S * ym_q)),
                 "TOP_transverse_residual": str(sp.simplify(tp_g + S * tp_q)),
                 "YM_over_TOP_g": str(sp.simplify(ym_g / tp_g)), "YM_over_TOP_qq": str(sp.simplify(ym_q / tp_q)),
                 "expected_ratio": "-15/2"}
    # vertex
    out["V"] = {}
    for h in (True, False):
        for test in ("p1", "e1"):
            ymv, tpv = acc[("YM_V", h, test)], acc[("TOP_V", h, test)]
            keys = sorted(set(ymv) | set(tpv))
            ratios = {}
            for k in keys:
                a, b = sp.simplify(ymv[k]), sp.simplify(tpv[k] / 2)
                ratios[k] = str(sp.simplify(a / b)) if b != 0 else ("both zero" if a == 0 else f"TOP zero, YM {a}")
            out["V"][f"H_at_top_vertex={h}|test={test}"] = {"YM_graphs": sorted(graphs[("YM_V", h, test)]),
                                                            "TOP_graphs": sorted(graphs[("TOP_V", h, test)]),
                                                            "YM_over_TOP_f_by_key": ratios}
    out["V_expected_ratio"] = "-3"
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
