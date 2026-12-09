"""Legacy diagnostics (producer's original runs) and the independent-review comparison, standard library only.

Legacy: the producer's per-graph radius was max(|mt - reroute|, |mt - n56|) as a complex modulus at raw mu = m_t,
not transported.  At mu^2 = 1 its own fresh run differs from the exact transport of its mt run by more than that
radius; the exactly transported radius r0 + |a| r_-1 + a^2/2 r_-2 covers it.  The original 1 GeV numerator probe
also moved values by more than the radius (|original - calibrated| / radius).

Review: two raw tables are compared, never the review's summary sentences.
  blind      blind/frozen_predictions.json: every directed ID, both gauges, both events, raw mu = m_t, with the
             reviewer's per-graph 'dual_contour_abs_err'; written with a 1 GeV probe in the reviewer's own numerator.
             Furry partners carry copies of one evaluation (pair expansion, checked bitwise below).
  scaled     results/full_audit.json independent_scaled_vs_producer.per_pair: one representative per Furry pair (12),
             opposite-beam reference only, raw mu = m_t, reviewer probe m_t, with 'ind_quad_err'.  Computed after
             unblinding (not a holdout).
Residuals are reported per component (2Re, 2Im) and as a complex modulus, absolute and relative to the modulus of our
complex coefficient; analytic-zero cells are compared absolutely; 'resolved' means |residual| <= reviewer error,
'combined' means |residual| <= reviewer error + our allowance (both components).
"""
import analysis as A

FAM = {"1t3g": "1t3g", "2t2g_div": "2t2g_div", "2t2g_fin": "2t2g_fin", "3t1g": "3t1g"}


def modulus(re, im):
    return (re * re + im * im) ** 0.5


# ------------------------------------------------------------------------------------------------ legacy
def legacy_runs(point):
    t = {"mt": "mt", "mu1": "mu1", "shiftp3": "mt-shiftp3", "n56": "mt-n56"}
    return {k: A.gz(A.FIX / "legacy" / f"producer-production-{point}-{v}.json.gz") for k, v in t.items()}


def legacy(point, consts, ev, store=None):
    L = legacy_runs(point)
    a = consts["two_ln_mu2_over_mt2"][point]
    out = {"per_graph": {}, "undercoverage": []}
    for nm, g in L["mt"]["graphs"].items():
        c = {o: complex(*g["raw"][o]) for o in A.ORD}
        rad = {o: max(abs(c[o] - complex(*L["shiftp3"]["graphs"][nm]["raw"][o])),
                      abs(c[o] - complex(*L["n56"]["graphs"][nm]["raw"][o]))) for o in A.ORD}
        tr0 = c["0"] + a * c["-1"] + a * a / 2 * c["-2"]
        fresh0 = complex(*L["mu1"]["graphs"][nm]["raw"]["0"])
        delta = abs(fresh0 - tr0)
        R0 = rad["0"] + abs(a) * rad["-1"] + a * a / 2 * rad["-2"]
        new = ev["graphs"][nm]["values"]["raw_mu_mt"]
        shift = {o: abs(c[o] - complex(new["2Re"][i], new["2Im"][i])) for i, o in enumerate(A.ORD)}
        out["per_graph"][nm] = {"radius_untransported_raw_mt": rad, "fresh_mu1_minus_transport_eps0": delta,
                                "radius_transported_eps0": R0,
                                "ratio_untransported": delta / rad["0"] if rad["0"] else None,
                                "ratio_transported": delta / R0 if R0 else None,
                                "shift_original_minus_calibrated": shift}
        for o in A.ORD:
            if rad[o] > 0 and shift[o] > rad[o]:
                out["undercoverage"].append([nm, o, shift[o] / rad[o], shift[o], rad[o]])
    pg = out["per_graph"]
    out["worst_ratio_untransported"] = max(([v["ratio_untransported"], k] for k, v in pg.items() if v["ratio_untransported"] is not None))
    out["worst_ratio_transported"] = max(([v["ratio_transported"], k] for k, v in pg.items() if v["ratio_transported"] is not None))
    out["undercoverage"].sort(key=lambda x: -x[2])
    return out


# ------------------------------------------------------------------------------------------------ review
def review_tables():
    blind = A.gz(A.FIX / "review" / "blind-frozen_predictions.json.gz")
    audit = A.gz(A.FIX / "review" / "results-full_audit.json.gz")
    return blind, audit


EVKEY = {"archived": "archived-500GeV", "authors1TeV": "authors-1TeV"}


def _cell_rows(ours, ours_alw, theirs_re, theirs_im, theirs_err, zero):
    rows = []
    for i, o in enumerate(A.ORD):
        ore, oim = ours["2Re"][i], ours["2Im"][i]
        tre, tim = theirs_re[i], theirs_im[i]
        dre, dim = ore - tre, oim - tim
        mod = modulus(ore, oim)
        dm = modulus(dre, dim)
        both_zero = zero["2Re"][i] and zero["2Im"][i]
        err = theirs_err[i] if theirs_err is not None else None
        al = ours_alw["2Re"][i] + ours_alw["2Im"][i]
        rows.append({"order": o, "ours": [ore, oim], "theirs": [tre, tim], "residual": [dre, dim], "residual_modulus": dm,
                     "rel_residual_modulus": dm / mod if mod and not both_zero else None,
                     "rel_residual_2Re": abs(dre) / abs(ore) if ore and not zero["2Re"][i] else None,
                     "rel_residual_2Im": abs(dim) / abs(oim) if oim and not zero["2Im"][i] else None,
                     "component_over_modulus": [abs(ore) / mod if mod else None, abs(oim) / mod if mod else None],
                     "reviewer_error": err, "our_allowance_2Re_2Im": [ours_alw["2Re"][i], ours_alw["2Im"][i]],
                     "over_reviewer_error": (dm / err if err else (0.0 if dm == 0 else float("inf"))),
                     "over_combined": dm / (err + al) if (err or 0) + al > 0 else None,
                     "analytic_zero": [zero["2Re"][i], zero["2Im"][i]]})
    return rows


def review(point, ev, store=None):
    blind, audit = review_tables()
    step1 = A.run(f"production-{point}-mt-step1", store)
    out = {}
    # blind freeze, both gauges, all 24 directed IDs
    E = blind["events"][EVKEY[point]]["gauges"]
    for gauge, ours_key in (("opposite_beam", None), ("ref_top_p3", "ref_top")):
        rows = {}
        pg = E[gauge]["per_graph_mt_raw"]
        for nm, t in pg.items():
            g = ev["graphs"][nm]
            src = g if ours_key is None else g["ref_top"]
            rows[nm] = {"family": g["family"], "partner": t.get("partner"),
                        "cells": _cell_rows(src["values"]["raw_mu_mt"], src["allowance"]["raw_mu_mt"], t["raw_mt_2Re"],
                                            t["raw_mt_2Im"], t.get("dual_contour_abs_err"), g["exact_zero"]["raw_mu_mt"])}
        # the blind freeze used the original 1 GeV probe: the same cells against our original-probe run isolate the
        # reviewer's own error from the probe bias (only for the primary gauge, where that run exists)
        if ours_key is None:
            for nm, t in pg.items():
                g = ev["graphs"][nm]
                s1 = A.cvec(step1["graphs"][nm])
                rows[nm]["cells_vs_original_probe"] = _cell_rows(s1, g["allowance"]["raw_mu_mt"], t["raw_mt_2Re"],
                                                                  t["raw_mt_2Im"], t.get("dual_contour_abs_err"),
                                                                  g["exact_zero"]["raw_mu_mt"])
        copies = all(pg[nm]["raw_mt_2Re"] == pg[t["partner"]]["raw_mt_2Re"] and pg[nm]["raw_mt_2Im"] == pg[t["partner"]]["raw_mt_2Im"]
                     for nm, t in pg.items() if t.get("partner"))
        out[f"blind_{gauge}"] = {"rows": rows, "partners_are_bitwise_copies": copies, "summary": summarize(rows, ev)}
        if ours_key is None:
            out[f"blind_{gauge}"]["summary_vs_original_probe"] = summarize(
                {nm: {"family": r["family"], "cells": r["cells_vs_original_probe"]} for nm, r in rows.items()}, ev)
    # post-freeze scaled per pair (opposite beam only)
    rows = {}
    for rep, t in audit["independent_scaled_vs_producer"][point]["per_pair"].items():
        g = ev["graphs"][rep]
        rows[rep] = {"family": g["family"], "pair": t["ids"],
                     "cells": _cell_rows(g["values"]["raw_mu_mt"], g["allowance"]["raw_mu_mt"], t["ind_raw_mt_2Re"],
                                         t["ind_raw_mt_2Im"], t["ind_quad_err"], g["exact_zero"]["raw_mu_mt"])}
    out["scaled_per_pair"] = {"rows": rows, "summary": summarize(rows, ev),
                              "cells_beyond_combined": [[nm, c["order"], c["over_combined"], c["rel_residual_modulus"]]
                                                        for nm, r in rows.items() for c in r["cells"]
                                                        if c["over_combined"] is not None and c["over_combined"] > 1]}
    return out


def summarize(rows, ev):
    """Per family and order: worst residuals (absolute per component and modulus, relative to the modulus), counts of
    cells not resolved by the reviewer's own error and beyond the combined allowance."""
    S = {}
    for nm, r in rows.items():
        fam = r["family"]
        for c in r["cells"]:
            k = S.setdefault(fam, {}).setdefault(c["order"], {
                "cells": 0, "worst_abs_2Re": [0.0, None], "worst_abs_2Im": [0.0, None], "worst_abs_modulus": [0.0, None],
                "worst_rel_modulus": [0.0, None], "worst_over_reviewer_error": [0.0, None], "worst_over_combined": [0.0, None],
                "unresolved_by_reviewer_error": 0, "beyond_combined": 0, "reviewer_error_missing": 0,
                "reviewer_error_zero_with_residual": 0})
            k["cells"] += 1
            for key, val in (("worst_abs_2Re", abs(c["residual"][0])), ("worst_abs_2Im", abs(c["residual"][1])),
                             ("worst_abs_modulus", c["residual_modulus"]), ("worst_rel_modulus", c["rel_residual_modulus"] or 0.0),
                             ("worst_over_reviewer_error", c["over_reviewer_error"] if c["over_reviewer_error"] not in (None, float("inf")) else 0.0),
                             ("worst_over_combined", c["over_combined"] or 0.0)):
                if val > k[key][0]:
                    k[key] = [val, nm]
            if c["reviewer_error"] is None:
                k["reviewer_error_missing"] += 1
            elif c["over_reviewer_error"] == float("inf"):
                k["reviewer_error_zero_with_residual"] += 1
                k["unresolved_by_reviewer_error"] += 1
            elif c["over_reviewer_error"] is not None and c["over_reviewer_error"] > 1:
                k["unresolved_by_reviewer_error"] += 1
            if c["over_combined"] is not None and c["over_combined"] > 1:
                k["beyond_combined"] += 1
    return S
