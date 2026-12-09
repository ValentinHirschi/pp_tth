"""Ghost-sign sensitive symbolic checks on the 28 heavy routes themselves (exact UV residues).

Each graph is rebuilt with the k7q2 exact UV-residue integrator for both loops (top trace taken massless:
UV residues are mass independent once the transverse combination is formed).  Per one-loop subgraph:
  * s-channel self-energies (2 open tree-gluon indices, both contracted with e1):
        Pi_UV = c_g s g + c_qq q q  ->  keys (e1,e1) [= c_g s] and (e1,p2)^2 [= c_qq]
    YM (gluon+ghost bubble) must be transverse and equal (5/3 C_A)/(-4/3 T_F) = -15/2 times the closed-top
    bubble (same graphs' other loop).
  * three-point vertex at (g1, g2, G*) (1 open index contracted with Y = p1 and with Y = e1):
    the complete YM vertex (gluon triangle + both ghost orientations + all four-gluon bubbles, scaleless ones
    included for their UV part) must equal (2/3 C_A)/(-4/3 T_F) = -3 times the f-part of the closed-top triangle
    (both orientations summed).
Colour is reduced to delta^{ab} (self-energy) or f^{ABX} (vertex).  Run with --ghost-sign 1 for the control.
"""
import argparse
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from census import select, load_full
from engine_h import Expr, dot, uv_residue  # noqa: E402
from graphs_h import build_graph, loop_colour  # noqa: E402
from kin import F_ABC  # noqa: E402


def open_colours(factors):
    cnt = defaultdict(int)
    for f in factors:
        for lab in f[2]:
            cnt[lab] += 1
    return sorted(l for l, c in cnt.items() if c == 1)


def contract(expr, idx, vecs):
    e = expr
    for i, v in zip(sorted(idx), vecs):
        e = e * dot(v, i)
    return e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ghost-sign", type=int, default=-1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sel = select()
    routes = {r["id"]: r for r in load_full()["routes"]}
    rows = []
    for g in sel["graphs"]:
        b = build_graph(routes[g["id"]], ghost_sign=a.ghost_sign, integrator=uv_residue, closed_mass=False)
        hpos = b["gluon_at_top_vertex"]
        top = b["massive_loops"][0]
        gauge = "k2" if top == "k1" else "k1"
        for br in b["branches"]:
            for name, role_base in ((gauge, "YM"), (top, "TOP")):
                L = br["loops"][name]
                idx = L["expr"].open_indices()
                cols = open_colours(L["colour_factors"])
                ext = [c for c in cols if c in ("A", "B")]
                internal = [c for c in cols if c not in ("A", "B")]
                if len(idx) == 2 and not ext:
                    role = role_base + "_SE"
                    if role == "TOP_SE" and g["closed_top"] != "bubble":
                        continue
                    ct = loop_colour(L["colour_factors"], internal)
                    cf = np.trace(ct) / 8  # delta^{ab} coefficient
                    tests = {"e1e1": ["e1", "e1"]}
                elif len(idx) == 1 and set(ext) == {"A", "B"}:
                    role = role_base + "_V"
                    ct = loop_colour(L["colour_factors"], ["A", "B"] + internal)
                    cf = np.sum(ct * F_ABC) / np.sum(F_ABC * F_ABC)  # f^{ABX} coefficient (drops d^{ABX})
                    tests = {"p1": ["p1"], "e1": ["e1"]}
                else:
                    continue
                if role.startswith("TOP_V") and g["closed_top"] != "triangle":
                    continue
                scale = complex(L["const"]) * complex(cf)
                for tname, vecs in tests.items():
                    e = contract(L["expr"], idx, vecs)
                    for k, v in e.terms.items():
                        rows.append({"graph": g["name"], "subset": g["subset"], "closed_top": g["closed_top"],
                                     "role": role, "H_position_gluon_at_top_vertex": hpos, "test": tname,
                                     "key": json.dumps(k), "scale": [scale.real, scale.imag], "value_D4": str(v)})
    res = {"ghost_sign": a.ghost_sign, "rows": rows}
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
