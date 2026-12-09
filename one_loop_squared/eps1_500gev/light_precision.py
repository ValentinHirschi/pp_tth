"""Light-loop (n_l^2) precision of S[1]: the exact analytic route, its numerical allowance, the historical subset route,
and the comparison with the independent 80-digit study (fixtures/light_precision_digest.json, SHA-256 of the study
5e170dee...). New in the light precision update; it does not change any total, pair or helicity value of S[1].

  EPS1_WORKDIR=W python -B light_precision.py   -> W/results/light_precision.json  (needs helicity.json and
                                                    light_reference.json; failures are listed, exit code 0)

Convention (mode A): the full amplitude M1 from the full native weights is held fixed; the light loop L is the exact
analytic projection (assemble_square.light_series, route "exact") and A = M1 - 5 L, so total = nl0 + 5 nl1 + 25 nl2
holds identically and the totals keep their published values and errors. Mode B (A from the historical subset route
held fixed, total recomputed) is reported as a control.

Allowance of the analytic route (binary64 evaluation and storage): 16 ulp (u = 2^-53) of every entry of L_p (the
release's light model), propagated linearly: nl2 2|L|^T|G| dL; nl1 2|A|^T|G| dL + 10|L|^T|G| dL; nl0 10|A|^T|G| dL.
"""
import contextlib
import io
from decimal import Decimal, getcontext
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
CAMP = paths.workdir()
import square as S  # noqa: E402
import assemble_square as A  # noqa: E402
import helicity as H  # noqa: E402
import summarize as Z  # noqa: E402
import replay_squared as rs  # noqa: E402

N_L = 5
U = 2.0 ** -53
ULP_ALLOWANCE = 16
KEYS = [f"{ch}/{s}" for ch in ("qqbar", "gg") for s in ("bare", "renormalized")]
SCH = {"bare": "bare", "renormalized": "ren"}


def sq(ch, X, Y, n=1, each=False):
    G = rs.gram(ch)
    v = sum(np.einsum("hc,cd,hd->h", np.conj(X[i]), G, Y[n - i]) for i in X if n - i in Y)
    return v.real if each else float(np.sum(v).real)


def abs_ip(ch, X, dY, n=1):
    Ga = np.abs(rs.gram(ch))
    return 2 * float(np.sum(sum(np.einsum("hc,cd,hd->h", np.abs(X[i]), Ga, dY[n - i]) for i in X if n - i in dY)))


def pieces(ch, M, L):
    Lx = {p: L.get(p, np.zeros_like(M[-2])) for p in M}
    Ax = {p: M[p] - N_L * Lx[p] for p in M}
    return {"total": sq(ch, M, M), "nl0": sq(ch, Ax, Ax), "nl1": 2 * sq(ch, Ax, Lx), "nl2": sq(ch, Lx, Lx)}, Ax, Lx


def run_assemble(extra, name):
    out = CAMP / f"results/control_runs/{name}.json"
    with contextlib.redirect_stdout(io.StringIO()):
        A.main(["--light-dir", str(CAMP / "results/weights-light"), "--out", str(out), *extra])
    return json.loads(out.read_text())


def subset_light(ch, m, mt):
    _, WL, _, _, _ = S.load_weights(ch, CAMP / "results/weights-light/weights_gg_L5_subset.json")
    Lall = S.bare_amplitude(WL, m, mt, 1.0, last=3, missing="skip")
    return {p: v / N_L for p, v in Lall.items() if p >= -1}, WL


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def dminus(a, b):
    """a - b at unrounded magnitude: a binary64 value minus an 80-digit decimal string (or two binary64 values)."""
    getcontext().prec = 90
    return float(Decimal(float(a)) - (Decimal(b) if isinstance(b, str) else Decimal(float(b))))


def ulp(x):
    return math.ulp(abs(x))


def main():
    dig = json.loads((HERE / "fixtures/light_precision_digest.json").read_text())
    ref = json.loads((CAMP / "results/light_reference.json").read_text())
    hel = json.loads((CAMP / "results/helicity.json").read_text())
    lsd = {(r["channel"], r["scheme"]): r["one_loop_squared_hv"] for r in json.loads(
        (paths.ROOT / "light_squared_double_virtual/fixtures/summary.json").read_text())["rows"]
        if r["event"] == "archived_500gev"}
    exp = json.loads((paths.ROOT / "one_loop_squared/fixtures/squared_expected_500gev_positive.json").read_text())
    fails = []
    out = {"schema": "one_loop_squared.eps1_500gev.light_precision/1",
           "convention": "mode A: M1 (full native weights) fixed, L exact analytic, A = M1 - 5 L; totals unchanged",
           "allowance": f"{ULP_ALLOWANCE} ulp (u = 2^-53) of every entry of L_p, propagated linearly",
           "keys": {}, "subset_row_audit": {}, "controls": {}, "checks": {}}
    # the published route and the historical route through the normal entry point (central and hybrid)
    runs = {("independent", "exact"): json.loads((CAMP / "results/control_runs/independent.json").read_text()),
            ("hybrid", "exact"): json.loads((CAMP / "results/control_runs/hybrid.json").read_text()),
            ("independent", "subset"): run_assemble(["--independent-positive", "--light-route", "subset"],
                                                    "independent_light_subset"),
            ("hybrid", "subset"): run_assemble(["--light-route", "subset"], "hybrid_light_subset")}
    for ch in ("qqbar", "gg"):
        d, W, born, mins, hels = S.load_weights(ch)
        mt = d["top_mass"]
        fx = S.fixture(ch)
        names = ["".join("+" if x > 0 else "-" for x in h) for h in hels]
        m = H.masters_independent(ch)
        amps, _ = Z.amps(ch, True)
        Lb, Lr = A.light_series(ch, fx, born, mt)                       # published (exact) route
        Lb_w, Lr_w = A.light_series(ch, fx, born, mt, wrong_sheet=True)  # +i0 bubble sheet
        Lb_u, Lr_u = A.light_series(ch, fx, born, mt, ct_sign=-1.0)       # light UV counterterm sign flipped
        if ch == "gg":
            Ls, WL = subset_light(ch, m, mt)
            Lb_s, Lr_s = A.light_series(ch, fx, born, mt, Ls, route="subset")
            # profile against the released light amplitudes (all released orders, every entry)
            prof = {str(p): float(np.max(np.abs(Lb[p] - fx["light_bare"][p]))) / float(np.max(np.abs(fx["light_bare"][p])))
                    for p in (0, 1, 2)}
            prof["-1"] = float(np.max(np.abs(Lb[-1] - fx["light_bare"][-1])))
            out["checks"]["gg_profile_vs_released_light_max_rel"] = prof
            if max(v for k, v in prof.items() if k != "-1") > 1e-14 or prof["-1"] > 1e-140:
                fails.append(f"gg exact light loop does not reproduce the released light amplitudes ({prof})")
            # subset rows: spurious, Furry, singlet, opposite-helicity leakage and cancellation (historical)
            dl = json.loads((CAMP / "results/weights-light/weights_gg_L5_subset.json").read_text())
            absT = {(r["power"], r["column"]): np.array(r["abs_term_sum"])[:, :3] for r in dl["rows"]}
            cgg = {-1: 0.0, 0: 0.0, 1: -2 / 3, 2: -10 / 9, 3: -38 / 27, 4: -130 / 81, 5: -422 / 243}
            w1 = WL[(1, 1)]
            active = np.array([n[:2] in ("--", "++") for n in names])
            for (p, j), w in sorted(WL.items()):
                a = absT[(p, j)]
                exact_w = cgg[p] / cgg[1] * w1
                row = {"column": j, "analytic_C_gg_coefficient": cgg[p],
                       "max_abs_value": float(np.max(np.abs(w))), "max_abs_term_sum": float(np.max(a)),
                       "cancellation_factor": float(np.max(a) / np.max(np.abs(w))),
                       "u_times_max_abs_term_sum": float(U * np.max(a)),
                       "max_furry_violation_w0_plus_w1": float(np.max(np.abs(w[:, 0] + w[:, 1]))),
                       "max_singlet_component": float(np.max(np.abs(w[:, 2]))),
                       "max_abs_inactive_helicities": float(np.max(np.abs(w[~active]))),
                       "max_abs_minus_analytic_ratio_times_p1_row": float(np.max(np.abs(w - exact_w)))}
                out["subset_row_audit"][str(p)] = row
                dr = dig["gg_subset_row_audit"][str(p)]
                for mine, theirs in (("max_abs_value", "max_abs_value"), ("max_abs_term_sum", "max_abs_term_sum"),
                                     ("max_furry_violation_w0_plus_w1", "max_furry_violation_w0_plus_w1"),
                                     ("max_singlet_component", "max_singlet_component"),
                                     ("max_abs_inactive_helicities", "max_abs_inactive_helicities")):
                    if rel(row[mine], dr[theirs]) > 1e-9:
                        fails.append(f"subset row p={p}: {mine} {row[mine]!r} vs the independent study {dr[theirs]!r}")
            T = {}
            sc = S.scale_series(mt, 1.0, 12)
            for (p, j), a in absT.items():
                for k, s_ in enumerate(sc):
                    for n in range(S.FIRST, 4):
                        q = n - k - p
                        if q >= S.FIRST and q in m[j]:
                            T[n] = T.get(n, 0) + abs(s_) * a / N_L * abs(m[j][q][0])
        for s, M in amps.items():
            key = f"{ch}/{s}"
            L = Lb if s == "bare" else Lr
            v, Ax, Lx = pieces(ch, M, L)
            dL = {p: ULP_ALLOWANCE * U * np.abs(x) for p, x in Lx.items()}
            allow = {"nl2": abs_ip(ch, Lx, dL), "nl1": abs_ip(ch, Ax, dL) + abs_ip(ch, Lx, {p: N_L * x for p, x in dL.items()}),
                     "nl0": abs_ip(ch, Ax, {p: N_L * x for p, x in dL.items()}), "total": 0.0}
            ind = runs[("independent", "exact")]["channels"][ch]["results"][s]
            after = {p: ind[f"{p}/1"] for p in ("total", "nl0", "nl1", "nl2")}
            for p in after:   # this module's recomputation equals the pipeline value (same route, same order)
                if abs(after[p] - v[p]) > 4e-16 * max(1.0, abs(v[p])):
                    fails.append(f"{key} {p}: recomputed {v[p]!r} differs from the pipeline {after[p]!r}")
            old = runs[("independent", "subset")]["channels"][ch]["results"][s]
            before = {p: old[f"{p}/1"] for p in after}
            hy_a = {p: runs[("hybrid", "exact")]["channels"][ch]["results"][s][f"{p}/1"] for p in after}
            hy_b = {p: runs[("hybrid", "subset")]["channels"][ch]["results"][s][f"{p}/1"] for p in after}
            sm = dig["eps1_order_summary"][key]
            imp = dig["impact"][key]
            x80, xdec = float(sm["independent_binary64_hel"]), float(sm["independent_decimal_onshell"])
            dref = float(ref["nl2"][key]["1"][0])
            pub = lsd[(ch, s)][-1]
            arch_v, arch_e = exp[f"archived_positive/{ch}/{s}/nl2/1"]
            rec = {
                "after": after, "before_11897a9": before,
                "change": {p: after[p] - before[p] for p in after},
                "hybrid_after": hy_a, "hybrid_before_11897a9": hy_b,
                "hybrid_change": {p: hy_a[p] - hy_b[p] for p in after},
                "flavour_closure_after": after["total"] - (after["nl0"] + N_L * after["nl1"] + N_L ** 2 * after["nl2"]),
                "allowance_light_evaluation_and_storage": allow,
                "nl2_80_digit_binary64_chart": sm["independent_binary64_hel"],
                "nl2_80_digit_exact_decimal_onshell_chart": sm["independent_decimal_onshell"],
                "nl2_decimal_reference_same_binary64_inputs": ref["nl2"][key]["1"][0],
                "nl2_after_minus_80_digit": dminus(after["nl2"], sm["independent_binary64_hel"]),
                "nl2_after_minus_80_digit_over_allowance": abs(dminus(after["nl2"], sm["independent_binary64_hel"])) / allow["nl2"],
                "nl2_before_minus_80_digit": dminus(before["nl2"], sm["independent_binary64_hel"]),
                "nl2_after_minus_decimal_reference": dminus(after["nl2"], ref["nl2"][key]["1"][0]),
                "nl2_decimal_reference_minus_80_digit": float(Decimal(ref["nl2"][key]["1"][0]) - Decimal(sm["independent_binary64_hel"])),
                "nl2_chart_offset_decimal_onshell_minus_binary64": float(Decimal(sm["independent_decimal_onshell"])
                                                                         - Decimal(sm["independent_binary64_hel"])),
                "nl2_light_squared_double_virtual_public": pub,
                "nl2_after_minus_light_squared_public": after["nl2"] - pub,
                "nl2_500gev_positive_archived": [arch_v, arch_e],
                "nl2_after_minus_500gev_positive": after["nl2"] - arch_v,
            }
            for name, x, lim in (("80-digit", x80, allow["nl2"]), ("decimal reference", dref, allow["nl2"]),
                                 ("light_squared_double_virtual", pub, allow["nl2"]),
                                 ("500gev-positive", arch_v, allow["nl2"] + arch_e)):
                if not abs(after["nl2"] - x) <= lim:
                    fails.append(f"{key} nl2 after {after['nl2']!r} vs {name} {x!r}: beyond {lim:.3g}")
            if abs(rec["nl2_decimal_reference_minus_80_digit"]) > allow["nl2"]:
                fails.append(f"{key}: decimal reference and the 80-digit study differ by more than the allowance")
            if after["total"] != before["total"] or hy_a["total"] != hy_b["total"]:
                fails.append(f"{key}: the light route changed a total")
            if abs(rec["flavour_closure_after"]) > 1e-14 * max(1.0, abs(after["total"])):
                fails.append(f"{key}: flavour closure {rec['flavour_closure_after']}")
            # historical reproduction: the 11897a9 published values and master-only errors
            hist_err = hel["flavour_errors_subset_historical"][key]
            pub_old, pub_err = imp["published"], imp["published_errors"]
            for p in ("nl0", "nl1", "nl2", "total"):
                if before[p] != pub_old[p]:
                    fails.append(f"{key} {p}: the subset route {before[p]!r} does not reproduce 11897a9 {pub_old[p]!r}")
            for p in ("nl0", "nl1", "nl2"):
                if not (hist_err[p] == pub_err[p] or rel(hist_err[p], pub_err[p]) < 1e-12):
                    fails.append(f"{key} {p} error: historical {hist_err[p]!r} vs 11897a9 {pub_err[p]!r}")
            if ch == "gg":
                # mode B: A from the historical route held fixed, total recomputed with the exact L
                L_s = Lb_s if s == "bare" else Lr_s
                _, A_s, _ = pieces(ch, M, L_s)
                Lx_full = {p: L.get(p, np.zeros_like(M[-2])) for p in M}
                Mb_ = {p: A_s[p] + N_L * Lx_full[p] for p in M}
                tB, tA = sq(ch, Mb_, Mb_), sq(ch, M, M)
                rec["mode_B_fixed_A"] = {
                    "total": tB, "total_shift_vs_published": tB - after["total"],
                    "total_shift_same_summation_order": tB - tA,
                    "published_total_minus_same_order_recomputation": after["total"] - tA,
                    "nl0": sq(ch, A_s, A_s), "nl1": 2 * sq(ch, A_s, Lx_full),
                    "total_shift_over_published_error": (tB - after["total"]) / ind["error_linear_worst_case"],
                    "note": "the shift computed with one summation order equals the independent study's; against "
                            "the published total (another summation order) it differs by binary64 ulps of the total"}
                ms = dig["impact"][key]["mode_B_coherent_fixed_A"]["shifts"]["total"]
                if max(abs(tB - after["total"]), abs(tB - tA)) > 4 * ulp(after["total"]) or \
                        abs(tB - after["total"]) > 1e-8 * ind["error_linear_worst_case"]:
                    fails.append(f"{key}: mode B total shift {tB - after['total']!r} not negligible")
                rec["mode_B_fixed_A"]["independent_study_total_shift"] = ms
                # the historical subset route: errors and their limitations
                x = dminus(before["nl2"], sm["independent_binary64_hel"])
                rad = 2 * sum(float(np.sum(np.einsum("hc,cd,hd->h", np.abs(L_s[1 - i]), np.abs(rs.gram(ch)), U * T[i])))
                              for i in T if (1 - i) in L_s)
                dec = {}
                full = sq(ch, L_s, L_s)    # the same summation order for every term of the decomposition
                for drop in ((-1,), (0,), (-1, 0)):
                    Wd = {k: w for k, w in WL.items() if k[0] not in drop}
                    La = S.bare_amplitude(Wd, m, mt, 1.0, last=3, missing="skip")
                    Lsd = {p: w / N_L for p, w in La.items() if p >= -1}
                    Ld = A.light_series(ch, fx, born, mt, Lsd, route="subset")[0 if s == "bare" else 1]
                    dec["_".join(map(str, drop))] = full - sq(ch, Ld, Ld)
                # total error = spurious p = -1, 0 rows + p = 1..5 weight roundoff + the analytic route's own binary64
                # residual (the study's closure; components relative to the published exact route)
                comp = {"spurious_p_minus1": dec["-1"], "spurious_p_zero": dec["0"], "spurious_p_minus1_and_0": dec["-1_0"],
                        "p1_to_p5_weight_roundoff": (full - dec["-1_0"]) - after["nl2"],
                        "analytic_route_binary64_residual": dminus(after["nl2"], sm["independent_binary64_hel"]),
                        "closure": dminus(before["nl2"], sm["independent_binary64_hel"]) - (
                            dec["-1_0"] + (full - dec["-1_0"]) - after["nl2"] + dminus(after["nl2"], sm["independent_binary64_hel"]))}
                de = dig["gg_subset_exact_additive_decomposition"]
                for mine, theirs in (("spurious_p_minus1", "component_from_spurious_p_minus1"),
                                     ("spurious_p_zero", "component_from_spurious_p_zero"),
                                     ("spurious_p_minus1_and_0", "component_from_both_spurious_p_m1_and_0"),
                                     ("p1_to_p5_weight_roundoff", "component_from_p1_to_p5_native_weight_roundoff")):
                    if abs(comp[mine] - de[f"{theirs}_{SCH[s]}"]) > 4 * ulp(after["nl2"]):
                        fails.append(f"{key} subset decomposition {mine} {comp[mine]!r} vs {de[f'{theirs}_{SCH[s]}']!r}")
                # the study subtracts the shortest decimal repr of the binary64 value; here its exact binary value
                if abs(x - sm["eps1_500gev"]["diff_vs_b64_exact"]) > ulp(before["nl2"]) / 2:
                    fails.append(f"{key}: historical subset error {x!r} vs the study {sm['eps1_500gev']['diff_vs_b64_exact']!r}")
                rb = dig["roundoff_budgets"][s]
                rec["historical_subset_route"] = {
                    "scope": "diagnostic only: the 11897a9 contraction of the 30-graph binary64 light-subset weights "
                             "(weights_gg_L5_subset.json.gz) with the bubble master, reproduced bit for bit by "
                             "assemble_square.py --light-route subset",
                    "nl2": before["nl2"], "actual_error_vs_80_digit": x,
                    "master_only_error_published_11897a9": hist_err["nl2"],
                    "actual_over_master_only": abs(x) / hist_err["nl2"],
                    "pre_cancellation_radius_u_abs_term_sum": rad, "actual_over_radius": abs(x) / rad,
                    "pre_cancellation_radius_definition": "2 sum_h sum_i |L_(1-i)|^T |G| u T_i, T_i = sum |scale_k| "
                                                          "abs_term_sum_(p,1)/5 |I_1^(q)| (the exporter's sum of |terms| "
                                                          "before cancellation), u = 2^-53",
                    "independent_study_radii": {"u_abs_term_sum_mod": rb["exported_abs_term_sum_times_u_mod"],
                                                "u_abs_term_sum_rms": rb["exported_abs_term_sum_times_u_RMS"],
                                                "u_abs_val_post_cancellation_wrong_magnitude": rb["wrong_magnitude_abs_val_times_u_mod"],
                                                "actual_over_post_cancellation_u_abs_val": rb["actual_over_wrong_abs_val_u_mod"]},
                    "additive_decomposition": comp,
                    "limitations": [
                        "the master-only error propagates only the OneLOop bubble error (2.17e-16 on B_0^(0)); it omits "
                        "the binary64 cancellation of the projection, which dominates by the factor actual_over_master_only",
                        "a post-cancellation u|w| or 16u|w| estimate undercovers (the cancellation happens before the "
                        "weights are stored); the pre-cancellation u abs_term_sum covers the total error with a wide "
                        "margin but is not a bound: for p = 1..5 alone the actual error is 1.74x (bare) the study's "
                        "u abs_term_sum, because abs_term_sum sums only the final accumulation and misses upstream "
                        "IBP/numerator cancellation",
                        "both radii are binary64 estimates, not certified bounds"]}
            out["keys"][key] = rec
        # per-helicity n_l^2 (gg): after / before / 80-digit / wrong sheet / orientation
        if ch == "gg":
            for s in ("bare", "renormalized"):
                key = f"{ch}/{s}"
                L = Lb if s == "bare" else Lr
                Lw = Lb_w if s == "bare" else Lr_w
                L_s = Lb_s if s == "bare" else Lr_s
                a_h, b_h, w_h = sq(ch, L, L, each=True), sq(ch, L_s, L_s, each=True), sq(ch, Lw, Lw, each=True)
                # orientation (py -> -py, a reflection): the amplitudes at the reflected event are those of the opposite
                # helicities, h -> 15 - h, up to helicity phases that cancel in every per-helicity bilinear
                Jf = np.array([complex(*h["light_error_scale"]) for h in fx["doc"]["channels"]["gg"]["helicities"]])[::-1]
                Bf = born[::-1]
                Lo = A.gg_light_exact(fx, current=Jf)
                if s == "renormalized":
                    Lo = dict(Lo)
                    Lo[-1] = Lo[-1] + (4 / 3) * S.TF * S.LOOP * Bf
                o_h = sq(ch, Lo, Lo, each=True)
                tab = dig["per_helicity"][s]
                rows = []
                for h in range(16):
                    t = tab[h]
                    if t["helicity"] != names[h]:
                        fails.append(f"helicity order differs from the study at {h}")
                    rows.append({"helicity": names[h], "after": float(a_h[h]), "before_11897a9": float(b_h[h]),
                                 "independent_80_digit_binary64": t["exact_b64"],
                                 "decimal_reference": float(ref["nl2_per_helicity"][key][h]),
                                 "after_minus_80_digit": float(a_h[h]) - t["exact_b64"],
                                 "before_minus_80_digit": float(b_h[h]) - t["exact_b64"],
                                 "wrong_sheet_shift": float(w_h[h] - a_h[h]),
                                 "orientation_shift": float(o_h[h] - a_h[h])})
                    if abs(float(w_h[h] - a_h[h]) - t["wrong_sheet_shift"]) > 1e-12 * max(1e-8, abs(t["wrong_sheet_shift"])) + 1e-22:
                        fails.append(f"{key} {names[h]}: wrong-sheet shift {float(w_h[h] - a_h[h])!r} vs the study {t['wrong_sheet_shift']!r}")
                    if abs(float(a_h[h]) - t["exact_b64"]) > out["keys"][key]["allowance_light_evaluation_and_storage"]["nl2"]:
                        fails.append(f"{key} {names[h]}: after vs 80-digit beyond the allowance")
                out["keys"][key]["per_helicity_nl2"] = rows
                ws = np.abs(w_h - a_h)
                out["controls"][f"sheet_nl2_{key}"] = {
                    "spin_sum_shift": float(np.sum(w_h - a_h)), "max_abs_per_helicity_shift": float(np.max(ws)),
                    "max_abs_per_helicity_shift_independent_study": max(abs(t["wrong_sheet_shift"]) for t in tab)}
                out["controls"][f"orientation_nl2_{key}"] = {
                    "spin_sum_shift": float(np.sum(o_h - a_h)), "max_abs_per_helicity_shift": float(np.max(np.abs(o_h - a_h)))}
        # spin-summed controls on nl1 (sheet) and nl2 (UV sign, T_F, n_l, scale)
        for s, M in amps.items():
            key = f"{ch}/{s}"
            L, Lw, Lu = (Lb, Lb_w, Lb_u) if s == "bare" else (Lr, Lr_w, Lr_u)
            v, _, _ = pieces(ch, M, L)
            vw, _, _ = pieces(ch, M, Lw)
            vu, _, _ = pieces(ch, M, Lu)
            e1 = hel["flavour_errors"][key]["nl1"]
            nc = dig["negative_controls"]
            # wrong sheet of the light loop only: A (no light loop) is held fixed, nl1 = 2Re<A|L>
            _, Ax, Lx = pieces(ch, M, L)
            Lwx = {p: Lw.get(p, np.zeros_like(M[-2])) for p in M}
            d1 = 2 * sq(ch, Ax, Lwx) - 2 * sq(ch, Ax, Lx)
            c = {"wrong_sheet_nl1_spin_sum_shift": d1,
                 "wrong_sheet_nl1_shift_over_nl1_master_error": abs(d1) / e1,
                 "wrong_sheet_nl2_spin_sum_shift": vw["nl2"] - v["nl2"],
                 "uv_counterterm_sign_flip_nl2_rel_shift": abs(vu["nl2"] - v["nl2"]) / abs(v["nl2"]),
                 # L and its counterterm are both proportional to T_F
                 "T_F_1_instead_of_half_nl2_multiplier": sq(ch, {p: 2 * x for p, x in L.items()},
                                                            {p: 2 * x for p, x in L.items()}) / v["nl2"],
                 # the study's relabelling control: the n_l^2 weight 16 instead of 25 at fixed pieces
                 "n_l_4_instead_of_5_total_shift": (16 - 25) * v["nl2"]}
            c["n_l_4_instead_of_5_total_shift_over_total_error"] = abs(c["n_l_4_instead_of_5_total_shift"]) / \
                runs[("independent", "exact")]["channels"][ch]["results"][s]["error_linear_worst_case"]
            st = dig["impact"][key]["nl1_wrong_sheet_spin_sum_shift"]
            if rel(abs(c["wrong_sheet_nl1_spin_sum_shift"]), st) > 1e-9:
                fails.append(f"{key}: nl1 wrong-sheet shift {c['wrong_sheet_nl1_spin_sum_shift']!r} vs the study {st!r}")
            if abs(c["wrong_sheet_nl2_spin_sum_shift"]) > out["keys"][key]["allowance_light_evaluation_and_storage"]["nl2"]:
                fails.append(f"{key}: spin-summed nl2 is not sheet blind")
            uv = nc["uv_counterterm_sign_flip"][f"{ch}_{SCH[s]}_nl2_1_rel_shift"]
            if abs(c["uv_counterterm_sign_flip_nl2_rel_shift"] - uv) > 1e-9 * max(1.0, uv):
                fails.append(f"{key}: UV sign flip {c['uv_counterterm_sign_flip_nl2_rel_shift']!r} vs the study {uv!r}")
            if abs(c["T_F_1_instead_of_half_nl2_multiplier"] - nc["flavour_factor_TF_and_nl"]["wrong_TF_1_vs_half_nl2_multiplier"]) > 1e-12:
                fails.append(f"{key}: T_F control")
            nl4 = nc["flavour_factor_TF_and_nl"][f"wrong_nl_4_vs_5_{ch}_{SCH[s]}_total_shift"]
            if rel(c["n_l_4_instead_of_5_total_shift"], nl4) > 1e-9 or c["n_l_4_instead_of_5_total_shift_over_total_error"] < 3:
                fails.append(f"{key}: n_l = 4 control {c['n_l_4_instead_of_5_total_shift']!r} vs {nl4!r}")
            out["controls"][f"spin_sum_{key}"] = c
        # mu law of the bare n_l^2 piece: nl2[1](mu) = sum_k (2 ln mu^2)^k / k! nl2[1-k](1)
        mu2 = mt * mt
        Lm = A.light_series(ch, fx, born, mt, mu2=mu2)[0]
        nl_mu = sq(ch, Lm, Lm)
        pred = sum((2 * math.log(mu2)) ** k / math.factorial(k) * sq(ch, Lb, Lb, n=1 - k) for k in range(0, 4))
        st = dig["negative_controls"]["reference_scale_mu2_eq_mt2_rg_law"][f"{ch}_bare_nl2_1_at_mu_mt"]
        out["controls"][f"scale_mu_mt_{ch}/bare"] = {"nl2_1_at_mu_mt": nl_mu, "rg_prediction": pred,
                                                     "rel_residual": rel(nl_mu, pred), "independent_study": st}
        if rel(nl_mu, pred) > 1e-12 or rel(nl_mu, st) > 1e-12:
            fails.append(f"{ch}: nl2 scale law at mu = m_t ({nl_mu!r}, {pred!r}, study {st!r})")
    # orientation and sheet: spin sums invariant, helicities resolve
    for s in ("bare", "renormalized"):
        k = f"gg/{s}"
        a = out["keys"][k]["allowance_light_evaluation_and_storage"]["nl2"]
        o, w = out["controls"][f"orientation_nl2_{k}"], out["controls"][f"sheet_nl2_{k}"]
        if abs(o["spin_sum_shift"]) > a or abs(w["spin_sum_shift"]) > a:
            fails.append(f"{k}: spin-summed nl2 not invariant under orientation / sheet")
        po = dig["negative_controls"]["orientation_parity_flip_py_to_minus_py"]["fixed_helicity_gg_ren_nl2_1_max_abs_shift"]
        if s == "renormalized" and (rel(o["max_abs_per_helicity_shift"], po) > 1e-9
                                    or rel(w["max_abs_per_helicity_shift"], w["max_abs_per_helicity_shift_independent_study"]) > 1e-9):
            fails.append(f"{k}: per-helicity nl2 does not resolve the sheet/orientation as found by the study")
        if s == "bare" and w["max_abs_per_helicity_shift"] > a:
            fails.append("gg/bare: per-helicity nl2 is not sheet blind")
    out["failures"] = fails
    (CAMP / "results/light_precision.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, r in out["keys"].items():
        print(k, "nl2 after", repr(r["after"]["nl2"]), "before", repr(r["before_11897a9"]["nl2"]),
              "after-80", f"{r['nl2_after_minus_80_digit']:.3e}", "allow", f"{r['allowance_light_evaluation_and_storage']['nl2']:.3e}")
    print("failures:", len(fails))
    for f in fails:
        print("  ", f)


if __name__ == "__main__":
    main()
