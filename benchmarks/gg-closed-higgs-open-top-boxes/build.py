"""Assemble results.json and comparisons.json from the shipped fixtures only (standard library; verify.py rebuilds
both and requires bitwise equality).  Maintainers: python -B build.py --write
"""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import analysis as A
import compare as K

HERE = Path(__file__).resolve().parent
SCHEMA = "pp_tth-gg-closed-higgs-open-top-boxes-24-v1"


def constants():
    """binary64 constants (stored in results.json; verify.py recomputes them and allows 4 ulp of libm difference)."""
    mt = {"archived": Fraction(1733, 10), "authors1TeV": Fraction(175)}
    return {"two_gamma_E": 2 * 0.57721566490153286061,
            "two_ln_mu2_over_mt2": {p: 2 * math.log(1.0 / float(m * m)) for p, m in mt.items()},
            "mt_GeV": {p: float(m) for p, m in mt.items()}, "aux_mu2_GeV2": 1.0,
            "note": "a = 2 ln(mu^2/m_t^2) with mu^2 = 1 GeV^2 and m_t^2 exact (173.3^2, 175^2) rounded once; b = 2 gamma_E"}


def checks_summary(point, store=None):
    """Endpoint checks (calibrated) next to the same checks with the original 1 GeV probe and the producer's files."""
    run = lambda n: A.run(n, store)  # noqa: E731
    leg = lambda n: A.gz(A.FIX / "legacy" / f"producer-checks-{n}.json.gz")  # noqa: E731
    out = {}
    nd, nd1, ndl = run(f"ndeg-{point}-mt"), run(f"ndeg-{point}-step1"), leg(f"ndeg-{point}")
    out["ndeg_n8"] = {"calibrated_worst": nd["worst"], "original_probe_worst": nd1["worst"], "producer_file_worst": ndl["worst"],
                      "D3344": {"calibrated": {k: v["n8_rel_resid"] for k, v in nd["graphs"]["D3344"]["structures"].items()},
                                "original_probe": {k: v["n8_rel_resid"] for k, v in nd1["graphs"]["D3344"]["structures"].items()}},
                      "per_graph_calibrated": {k: v["worst_n8_rel_resid"] for k, v in nd["graphs"].items()},
                      "original_probe_reproduces_producer_file": all(
                          nd1["graphs"][k]["structures"] == ndl["graphs"][k]["structures"] for k in ndl["graphs"])}
    po, po1, pol = run(f"poles-{point}-mt"), run(f"poles-{point}-step1"), leg(f"poles-{point}")
    keys = ("eps-2_rel_to_eps-2", "eps-1_rel_diff", "eps-1_rel_diff_wrong_sheet", "eps-1_rel_diff_sign_flip",
            "eikonal_remainder_vs_kin_tree_rel", "eps-2_max_abs_diff")
    out["poles"] = {"calibrated": {g: {k: v.get(k) for k in keys} for g, v in po["graphs"].items()},
                    "original_probe": {g: {k: v.get(k) for k in keys} for g, v in po1["graphs"].items()},
                    "original_probe_reproduces_producer_file": all(
                        {k: v for k, v in po1["graphs"][g].items()} == {k: v for k, v in pol["graphs"][g].items()} for g in pol["graphs"]),
                    "worst_soft_collinear_eps-2_rel": {
                        "calibrated": max(v["eps-2_rel_to_eps-2"] for v in po["graphs"].values() if v["eps-2_rel_to_eps-2"] is not None),
                        "original_probe": max(v["eps-2_rel_to_eps-2"] for v in po1["graphs"].values() if v["eps-2_rel_to_eps-2"] is not None)},
                    "worst_soft_massive_eps-1_rel": {
                        "calibrated": max(v.get("eps-1_rel_diff") or 0 for v in po["graphs"].values()),
                        "original_probe": max(v.get("eps-1_rel_diff") or 0 for v in po1["graphs"].values())},
                    "min_wrong_sheet_control": min(v["eps-1_rel_diff_wrong_sheet"] for v in po["graphs"].values() if "eps-1_rel_diff_wrong_sheet" in v),
                    "min_sign_flip_control": min(v["eps-1_rel_diff_sign_flip"] for v in po["graphs"].values() if "eps-1_rel_diff_sign_flip" in v),
                    "D1497": {"calibrated": po["graphs"]["D1497"]["eps-2_rel_to_eps-2"], "original_probe": po1["graphs"]["D1497"]["eps-2_rel_to_eps-2"]}}
    di, dil = run(f"direct-{point}-mt"), leg(f"direct-{point}")
    out["direct"] = {"calibrated": {k: {x: v.get(x) for x in ("rel_diff", "max_abs_diff", "control_anticausal_rel_diff",
                                                                 "control_sign_flip_rel_diff", "control_drop_pi2_norm_rel_diff",
                                                                 "lambda_half_rel_change", "nq_plus16_rel_change")}
                                    for k, v in di["graphs"].items()},
                     "producer_file": {k: v.get("rel_diff") for k, v in dil["graphs"].items()},
                     "worst_deformed": max(v["rel_diff"] for k, v in di["graphs"].items() if k.endswith("deformed")),
                     "worst_physical": max(v["rel_diff"] for k, v in di["graphs"].items() if k.endswith("physical"))}
    # COLLIER vs PV and COLI vs DD (relative to the modulus of each complex coefficient)
    pv, co, dd = run(f"production-{point}-mt"), run(f"production-{point}-mt-coli"), run(f"production-{point}-mt-dd")
    w = {"pv_vs_coli": 0.0, "pv_vs_dd": 0.0, "coli_vs_dd": 0.0}
    for nm, g in pv["graphs"].items():
        zm = A.zero_mask(A.family(g))
        for i, o in enumerate(A.ORD):
            c = complex(*g["raw"][o])
            if abs(c) == 0 or (zm["2Re"][i] and zm["2Im"][i]):
                continue
            x, y = complex(*co["graphs"][nm]["raw"][o]), complex(*dd["graphs"][nm]["raw"][o])
            w["pv_vs_coli"] = max(w["pv_vs_coli"], abs(c - x) / abs(c))
            w["pv_vs_dd"] = max(w["pv_vs_dd"], abs(c - y) / abs(c))
            w["coli_vs_dd"] = max(w["coli_vs_dd"], abs(x - y) / abs(c))
    out["collier_worst_rel_modulus"] = w
    # the original 1 GeV probe runs regenerate the producer's own runs bit for bit
    rep = {}
    for tag, ltag in (("mt-step1", "mt"), ("mu1-step1", "mu1"), ("mt-shiftp3-step1", "mt-shiftp3"), ("mt-n56-step1", "mt-n56")):
        a = run(f"production-{point}-{tag}")
        b = A.gz(A.FIX / "legacy" / f"producer-production-{point}-{ltag}.json.gz")
        rep[ltag] = all(a["graphs"][nm][t] == b["graphs"][nm][t] and a["graphs"][nm]["helicity_" + t] == b["graphs"][nm]["helicity_" + t]
                        for nm in b["graphs"] for t in ("raw", "exp")) and a["subsets"] == b["subsets"]
    out["original_probe_runs_reproduce_producer_runs_bitwise"] = rep
    return out


def build(store=None, consts=None):
    consts = consts or constants()
    res = {"schema": SCHEMA, "conventions": {
        "observable": "bare HV gg -> t tbar H two-loop Born interference, n_h^1 n_l^0, Higgs on the closed top, class D "
                      "(closed top triangle {H, g_i, q} x tree gluon q = p_i - p_H x complete open-line one-loop box)",
        "pair": "[2Re, 2Im] := [Re, Im] of 2<B|M2>, <B|M2> = sum_h sum_xy conj(B_hx) G_xy M2_hy over 16 helicities "
                "(2 x 2 x 2 x 2), colour basis (TaTb, TbTa, delta) with Gram metric G, unaveraged; GeV^-2; g_s = y_t = 1; "
                "2<B|M2> is exactly twice <B|M2> (checked bitwise in every run); at the archived point sum_h B^+ G B equals the "
                "public benchmark 'born' (two-loop-complete-mixed-gg.json)",
        "measures": "raw: mu^{2 eps} d^Dk/(i pi^{D/2}) per loop, (16 pi^2)^-2 included; exp: e^{2 gamma_E eps} raw",
        "scheme": "HV: externals 4-dimensional, internal Dirac and Lorentz algebra in D = 4 - 2 eps (n = -2 eps continuation of exact "
                  "integer-n Clifford algebra), bare (no renormalisation, no IR subtraction)",
        "gauge": "Feynman gauge; external gluon polarisations with the opposite-beam reference (primary). The top-momentum "
                 "reference is given separately ('ref_top') as an explicit reference diagnostic, never combined",
        "orders": "eps^-2, eps^-1, eps^0 (eps^1 not claimed)",
        "constants": consts}}
    comps = {}
    res["events"], res["checks"] = {}, {}
    for p in A.POINTS:
        ev, R = A.event(p, consts, store)
        res["events"][p] = ev
        ch = A.check_event(p, ev, R, consts, store)
        ch.update(checks_summary(p, store))
        res["checks"][p] = ch
        lg = K.legacy(p, consts, ev, store)
        rv = K.review(p, ev, store)
        res.setdefault("legacy_diagnostics", {})[p] = {k: v for k, v in lg.items() if k != "per_graph"}
        res["legacy_diagnostics"][p]["D2884"] = lg["per_graph"]["D2884"]
        res["legacy_diagnostics"][p]["D2888"] = lg["per_graph"]["D2888"]
        res.setdefault("review_comparison", {})[p] = {k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in rv.items()}
        comps[p] = {"legacy_per_graph": lg["per_graph"], "review_rows": {k: v["rows"] for k, v in rv.items()}}
    return res, comps


def dumps(x):
    return json.dumps(x, indent=1, sort_keys=False) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    res, comps = build()
    if a.write:
        (HERE / "results.json").write_text(dumps(res))
        (HERE / "comparisons.json").write_text(dumps(comps))
    print(json.dumps({p: {k: v for k, v in res["checks"][p].items() if k.startswith(("fresh", "worst", "furry"))} for p in A.POINTS}, indent=1))


if __name__ == "__main__":
    main()
