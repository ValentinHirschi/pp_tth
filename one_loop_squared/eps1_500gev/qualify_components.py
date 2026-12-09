"""Component-error qualification of the shared gg boxes 49..69 at eps^3 from the independent refinement.

  EPS1_WORKDIR=W python -B qualify_components.py FIXTURES/refinement_boxes.json  -> W/results/qualified_components.json

The refinement (fixtures/refinement_milestone.json, SHA-256 0bb44312...) integrated the 21 shared boxes gg 49..69
with independent code (no secdec1l) and pre-froze the values before comparing. This step compares those values with
the frozen campaign primaries (results/masters_eps3.json) at eps^3:

* residual / sigma5 for every box. sigma5 = 5 |primary - secondary| is the published cell error.
* Boxes whose residual exceeds sigma5 get the post-unblinding ultrafine independent value. Their qualified cell error
  is  |primary - ultrafine| + radius,  with radius = |ultrafine - prefrozen| + triangle-pinch self difference +
  |C - B| of the D6 part (the three internal precision measures of the ultrafine re-verification).
* The S[1] errors (total and flavour pieces, both schemes) are re-propagated with only those cells' eps^3 errors
  replaced by max(sigma5, qualified), and the signed S[1] shift from substituting only those three cells is given.
  Values are not changed: the published error remains the native campaign error,
  and this file states how much the qualification adds.
"""
import copy
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import helicity as H  # noqa: E402

CAMP = H.CAMP


def main(argv=None):
    argv = argv or sys.argv[1:]
    ref = json.loads(Path(argv[0]).read_text())
    m3 = json.loads((CAMP / "results/masters_eps3.json").read_text())["channels"]["gg"]
    m = H.masters_independent("gg")
    boxes, exceed = {}, []
    for c, x in sorted(ref["gg"].items(), key=lambda t: int(t[0])):
        rec = m3[c]
        if rec["key"] != x["key"]:
            raise SystemExit(f"refused: refinement box gg {c} is {x['key']}, campaign master is {rec['key']}")
        p = complex(*rec["primary"]["value"])
        s5 = rec["primary"]["abs_error"]
        if abs(m[int(c)][3][1] - s5) > 1e-30 or m[int(c)][3][0] != p:
            raise SystemExit(f"refused: gg {c} eps^3 cell is not the frozen primary")
        r = abs(p - complex(*x["eps3_independent"]))
        boxes[c] = {"key": x["key"], "sigma5": s5, "residual_prefrozen": r, "residual_over_sigma5": r / s5,
                    "sigma_independent_prefrozen": x["eps3_sigma_independent"],
                    "residual_over_sigma5_plus_sigma_independent": r / (s5 + x["eps3_sigma_independent"])}
        if r > s5:
            exceed.append(c)
    uf = ref["ultrafine_post_unblinding"]
    if sorted(exceed, key=int) != sorted(uf, key=int):
        raise SystemExit(f"refused: sigma5 exceedances {exceed} differ from the ultrafine re-verified set {sorted(uf)}")
    q = copy.deepcopy(m)
    for c, u in uf.items():
        p = complex(*m3[c]["primary"]["value"])
        res = abs(p - complex(*u["ultrafine_eps3"]))
        radius = u["abs_ultrafine_minus_prefrozen"] + u["tri_pinch_self_diff_ultrafine"] + u["d6_C_minus_B_at_eps3"]
        qe = res + radius
        boxes[c].update({"residual_ultrafine": res, "radius_ultrafine": radius, "qualified_error": qe,
                         "qualified_over_sigma5": qe / boxes[c]["sigma5"],
                         "residual_ultrafine_over_sigma5": res / boxes[c]["sigma5"]})
        v, e = q[int(c)][3]
        q[int(c)][3] = (v, max(e, qe))
    sub = copy.deepcopy(m)   # signed shift of S[1] when only these three cells take the ultrafine values
    for c, u in uf.items():
        sub[int(c)][3] = (complex(*u["ultrafine_eps3"]), sub[int(c)][3][1])
    _, _, _, M0 = H.amplitudes("gg", m)
    _, _, _, M1 = H.amplitudes("gg", sub)
    shifts = {f"gg/{s}": float(H.per_hel("gg", M1[s]).sum() - H.per_hel("gg", M0[s]).sum()) for s in M0}
    base = H.flavour_errors("gg", m)
    qual = H.flavour_errors("gg", q)
    out = {"schema": "one_loop_squared.eps1_500gev.qualified_components/1",
           "refinement_milestone_sha256": ref["refinement_milestone_sha256"],
           "boxes_eps3": boxes, "sigma5_exceedances": sorted(exceed, key=int),
           "S1_shift_from_substituting_the_exceeding_cells": shifts,
           "errors": {f"gg/{s}": {k: {"published": base[s][k], "qualified": qual[s][k],
                                      "added": qual[s][k] - base[s][k]} for k in base[s]} for s in base}}
    (CAMP / "results/qualified_components.json").write_text(json.dumps(out, indent=1) + "\n")
    for c in out["sigma5_exceedances"]:
        b = boxes[c]
        print(f"gg {c}: residual {b['residual_ultrafine']:.3e} = {b['residual_ultrafine_over_sigma5']:.3f} sigma5,"
              f" radius {b['radius_ultrafine']:.1e}, qualified {b['qualified_error']:.3e}")
    for k, v in out["errors"].items():
        print(k, f"total error {v['total']['published']:.4e} -> {v['total']['qualified']:.4e}"
              f" (+{v['total']['added']:.2e}); S[1] shift on substitution {shifts[k]:+.2e}")


if __name__ == "__main__":
    main()
