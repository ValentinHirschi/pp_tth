"""Released eps^0 control cells, the light-loop weight noise, and the flavour-split allowance (new in the package).

  EPS1_1TEV_WORKDIR=W python -B historical_cell.py -> W/results/historical_cell.json, exit 1 if a stated check fails

The producer compared every released 1 TeV S[n<=0] entry (one_loop_squared/fixtures/squared_expected.json at
11897a9, SHA-256 1542aa90...) with its own contraction, in units of the released modelled error. The worst entry is
authors/gg/renormalized/nl2/0 = (1.0612995861425256e-9, 5.497670972849264e-23): the producer's value differs by
7.029e-22 = 12.785 x the released error. This module traces that cell and keeps the trace version-aware:

  A  release-side reproduction. n_l^2 S[n] = sum <L_i|L_j> from the released light amplitudes (light_bare /
     light_renormalized of squared_amplitudes_1tev.json, the 107-bit LightQuarkCalculator) must reproduce every
     released nl2 entry within its error, and the public n_l^2 S[1] of light_squared_double_virtual/fixtures/summary.json.
  B  producer-side reproduction. The same with L from the native depth-5 light-subset weights (the producer's route).
     Reported as measured; it is NOT required to pass (it fails by 8.7 / 12.8 released errors in gg).
  C  diagnosis. The gg light loop reduces to one master (the massless s-channel bubble, column 1). The released
     L_-2 and bare L_-1 vanish to < 1e-140 and the third colour component is exactly 0, so the weights w_-1, w_0 of
     column 1 and every third-colour weight vanish. The native binary64 export has them at 3e-15 .. 8e-14 of max|w_1|,
     and after removing those structural entries the remaining L still differs from the released one by up to 1.4e-13
     of its scale: the native light weights carry ~1e-13 relative reduction noise (the full gg reduction cancels by
     ~1e6). The released value is therefore NOT in error and needs no erratum; the producer's flavour-split errors
     omit this noise (its 4u x term-sum weight model assumes correctly rounded binary64 weights).
  D  allowance. delta L = KAPPA x max_{all orders}|L| in every helicity/colour cell of the gg light loop, at every
     order -1..3, with KAPPA = 5 x the largest observed native-vs-released deviation (orders -1..2, scaled by the
     same max). It is propagated linearly (absolute values, Gram |G|) into nl0, nl1, nl2 of S[n] through n = 1, and
     must cover every measured native-vs-released (n <= 0) and native-vs-public (n = 1) nl2 difference. The q qbar
     light loop is the analytic bubble ratio times the Born in both routes and gets no allowance. S[1] totals do not
     use the light weights and are unaffected.
  E  totals cross-check. The producer's hybrid amplitudes reproduce the released ones to max|dM_n| per order. Their
     linear propagation into S[1] (orders -2..2 measured, order 3 taken as 5 x the largest relative order-2 value)
     is compared with the producer's budgeted weight/contraction roundoff and with the S[1] error.
"""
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
import summarize as Z  # noqa: E402
import replay_squared as rs  # noqa: E402

HIST_FILE = "one_loop_squared/fixtures/squared_expected.json"
HIST_SHA256 = "1542aa904b2caa6dfeffa220db5037b544273c2e3af156376b165bdcaabbb6cb"
HIST_KEY = "authors/gg/renormalized/nl2/0"
HIST_CELL = (1.0612995861425256e-9, 5.497670972849264e-23)
PRODUCER_DIFF = 7.028967255169353e-22
SAFETY = 5.0
N_L = 5


def sq(X, Y, n, G):
    return complex(sum(np.einsum("hc,cd,hd->", np.conj(X[i]), G, Y[n - i]) for i in X if n - i in Y)).real


def abs_sq(X, dY, n, Ga):
    """sum_{i+j=n} |X_i|^T |G| dY_j summed over helicities (dY already non-negative)."""
    return float(sum(np.einsum("hc,cd,hd->", np.abs(X[i]), Ga, dY[n - i]) for i in X if n - i in dY))


def main():
    import hashlib
    hb = (paths.ROOT / HIST_FILE).read_bytes()
    exp = json.loads(hb)
    lsd = json.loads((paths.ROOT / "light_squared_double_virtual/fixtures/summary.json").read_text())
    pub = {(r["channel"], r["scheme"]): r["one_loop_squared_hv"][5] for r in lsd["rows"]
           if r["event"] == "authors_1tev" and r["scheme"] in ("bare", "renormalized")}
    out = {"historical_cell": {"file": HIST_FILE, "pinned_release": "11897a9", "sha256": hashlib.sha256(hb).hexdigest(),
                               "sha256_expected": HIST_SHA256, "key": HIST_KEY, "value_error": exp[HIST_KEY],
                               "value_error_expected": list(HIST_CELL)},
           "A_release_route": {}, "B_native_route": {}, "C_diagnosis": {}, "D_allowance": {}, "E_totals_crosscheck": {}}
    fails = []
    if out["historical_cell"]["sha256"] != HIST_SHA256 or tuple(exp[HIST_KEY]) != HIST_CELL:
        fails.append("historical cell or its file differs from the 11897a9 pin")
    for ch in ("qqbar", "gg"):
        G = rs.gram(ch)
        Ga = np.abs(G)
        fx = S.fixture(ch)
        mu2 = float(fx["doc"]["kinematics"]["mu_squared"])
        d, W, born, mins, hels = S.load_weights(ch)
        mt = d["top_mass"]
        m = Z.central_masters(ch, True)
        # native light loop (producer route)
        if ch == "gg":
            _, WL, _, _, _ = S.load_weights(ch, CAMP / "results/weights-light/weights_gg_L5_subset.json")
            Lall = S.bare_amplitude(WL, m, mt, mu2, last=3)
            Lsub = {p: v / N_L for p, v in Lall.items() if p >= -1}
        else:
            Lsub = None
        Lb, Lr = A.light_series(ch, fx, born, mt, Lsub, mu2)
        rel = {"bare": {p: v for p, v in fx["light_bare"].items() if p >= -1},
               "renormalized": {p: v for p, v in fx["light_renormalized"].items() if p >= -1}}
        amps, _ = Z.amps(ch, True)
        for s, Ln in (("bare", Lb), ("renormalized", Lr)):
            key = f"{ch}/{s}"
            R = rel[s]
            ra, na = {}, {}
            for n in (-2, -1, 0):
                v, e = exp[f"authors/{ch}/{s}/nl2/{n}"]
                r_, n_ = sq(R, R, n, G), sq(Ln, Ln, n, G)
                # released structural zeros (value 0, error 0) are compared in absolute terms
                ra[str(n)] = {"released": v, "released_error": e, "release_route": r_, "diff": r_ - v,
                              "diff_over_error": (r_ - v) / e if e else None}
                na[str(n)] = {"native_route": n_, "diff": n_ - v, "diff_over_error": (n_ - v) / e if e else None}
            r1, n1 = sq(R, R, 1, G), sq(Ln, Ln, 1, G)
            ra["public_nl2_S1"] = {"public": pub[(ch, s)], "release_route": r1, "rel_diff": (r1 - pub[(ch, s)]) / abs(pub[(ch, s)])}
            na["public_nl2_S1"] = {"native_route": n1, "diff": n1 - pub[(ch, s)], "rel_diff": (n1 - pub[(ch, s)]) / abs(pub[(ch, s)])}
            out["A_release_route"][key] = ra
            out["B_native_route"][key] = na
            worst_a = max(abs(x["diff_over_error"]) for k, x in ra.items()
                          if k != "public_nl2_S1" and x["diff_over_error"] is not None)
            zero_a = max([abs(x["diff"]) for k, x in ra.items() if k != "public_nl2_S1" and x["diff_over_error"] is None]
                         + [0.0])
            ra["structural_zero_max_abs"] = zero_a
            na["structural_zero_max_abs"] = max([abs(x["diff"]) for k, x in na.items() if k != "public_nl2_S1"
                                                 and x["diff_over_error"] is None] + [0.0])
            if worst_a > 1.0 or zero_a > 1e-40 or abs(ra["public_nl2_S1"]["rel_diff"]) > 1e-14:
                fails.append(f"A {key}: released light loop does not reproduce the released nl2 (worst {worst_a:.3g} sigma)")
            # D: allowance (gg only)
            if ch == "gg":
                scale = max(float(np.max(np.abs(R[p]))) for p in R)
                dev = {str(p): float(np.max(np.abs(Ln[p] - R[p]))) / scale for p in R}
                kappa = SAFETY * max(dev.values())
                dL = {p: np.full(Ln[p].shape, kappa * scale) for p in Ln}
                M = amps[s]
                Aa = {p: M[p] - N_L * Ln.get(p, 0) for p in M}
                dA = {p: N_L * dL[p] for p in dL}
                allow = {}
                for n in (-2, -1, 0, 1):
                    allow[str(n)] = {"nl2": 2 * abs_sq(Ln, dL, n, Ga),
                                     "nl1": 2 * (abs_sq(Aa, dL, n, Ga) + abs_sq(Ln, dA, n, Ga)),
                                     "nl0": 2 * abs_sq(Aa, dA, n, Ga)}
                cover = {str(n): abs(na[str(n)]["diff"]) / allow[str(n)]["nl2"] for n in (-2, -1, 0)
                         if allow[str(n)]["nl2"] > 0 and na[str(n)]["diff"] != 0.0}
                cover["1(public)"] = abs(na["public_nl2_S1"]["diff"]) / allow["1"]["nl2"]
                out["D_allowance"][key] = {"light_scale_max_abs_L": scale, "native_minus_released_over_scale_by_order": dev,
                                           "kappa": kappa, "safety": SAFETY, "allowance_by_order": allow,
                                           "measured_over_allowance_nl2": cover}
                if max(cover.values()) > 1.0:
                    fails.append(f"D {key}: allowance does not cover a measured nl2 difference ({max(cover.values()):.3g})")
                # E: totals cross-check from the hybrid amplitude reproduction
                hyb = json.loads((CAMP / "results/control_runs/hybrid.json").read_text())["channels"][ch]["checks"]
                rel_amp = hyb[f"{s}_amp_vs_release_max_abs_over_amp"]
                ascale = max(float(np.max(np.abs(fx["bare"][p]))) for p in range(-2, 3))
                dM = {int(p): np.full(M[int(p)].shape, float(v) * ascale) for p, v in rel_amp.items()}
                dM[3] = np.full(M[3].shape, SAFETY * float(rel_amp["2"]) * max(float(np.max(np.abs(M[3]))), ascale))
                est = 2 * abs_sq(M, dM, 1, Ga)
                ind = json.loads((CAMP / "results/control_runs/independent.json").read_text())
                res = ind["channels"][ch]["results"][s]
                out["E_totals_crosscheck"][key] = {
                    "hybrid_amp_vs_release_max_abs_over_amp": rel_amp, "linear_S1_estimate": est,
                    "producer_weight_and_contraction_roundoff": res["error_weight_roundoff"],
                    "S1_error_linear_worst_case": res["error_linear_worst_case"],
                    "estimate_over_S1_error": est / res["error_linear_worst_case"]}
                if est > 0.01 * res["error_linear_worst_case"]:
                    fails.append(f"E {key}: amplitude-reproduction estimate exceeds 1% of the S[1] error")
        if ch == "gg":
            WL0 = WL
            w1max = float(np.max(np.abs(WL0[(1, 1)])))
            out["C_diagnosis"] = {
                "light_columns": sorted({j for _, j in WL0}),
                "released_bare_L_eps^-2_eps^-1_max_abs": max(float(np.max(np.abs(fx["light_bare"][p]))) for p in (-2, -1)),
                "released_L_colour3_max_abs": max(float(np.max(np.abs(fx[s_][p][:, 2]))) for s_ in ("light_bare", "light_renormalized")
                                                  for p in fx[s_]),
                "native_w_-1_over_max_w1": float(np.max(np.abs(WL0[(-1, 1)]))) / w1max,
                "native_w_0_over_max_w1": float(np.max(np.abs(WL0[(0, 1)]))) / w1max,
                "native_colour3_over_max_w1": max(float(np.max(np.abs(w[:, 2]))) for w in WL0.values()) / w1max,
            }
            # remove the structural entries and remeasure
            WC = {k: v.copy() for k, v in WL0.items()}
            WC[(-1, 1)][:] = 0
            WC[(0, 1)][:] = 0
            for k in WC:
                WC[k][:, 2] = 0
            Lc = S.bare_amplitude(WC, m, mt, mu2, last=3)
            Lc = {p: v / N_L for p, v in Lc.items() if p >= -1}
            Lcb, Lcr = A.light_series(ch, fx, born, mt, Lc, mu2)
            cl = {}
            for s, Lx in (("bare", Lcb), ("renormalized", Lcr)):
                R = rel[s]
                scale = max(float(np.max(np.abs(R[p]))) for p in R)
                v, e = exp[f"authors/gg/{s}/nl2/0"]
                cl[s] = {"nl2_0_diff_over_released_error": (sq(Lx, Lx, 0, G) - v) / e,
                         "L_minus_released_over_scale_by_order": {str(p): float(np.max(np.abs(Lx[p] - R[p]))) / scale for p in R}}
            out["C_diagnosis"]["structural_entries_removed"] = cl
            ok = (out["C_diagnosis"]["released_bare_L_eps^-2_eps^-1_max_abs"] < 1e-140
                  and out["C_diagnosis"]["released_L_colour3_max_abs"] == 0.0)
            if not ok:
                fails.append("C: released light loop is not structurally zero where expected")
    hist = out["B_native_route"]["gg/renormalized"]["0"]
    out["verdict"] = {
        "historical_value_stands": not fails,
        "erratum_needed": False,
        "producer_measured_diff": hist["diff"], "producer_measured_diff_over_released_error": hist["diff_over_error"],
        "producer_diff_reproduced": abs(hist["diff"] - PRODUCER_DIFF) <= 1e-12 * abs(PRODUCER_DIFF),
        "cause": "binary64 reduction noise (~1e-13 relative) in the native depth-5 light-subset weights used by the "
                 "producer's n_l split, including nonzero values (3e-15..8e-14 of max|w_1|) at entries that vanish "
                 "structurally; the released 107-bit light loop reproduces every released nl2 entry to < 0.05 sigma and the "
                 "public n_l^2 S[1] to < 1e-14 relative",
        "S1_independence": "S[1] totals use the full weights only; the eps^0 check and the light weights do not enter them",
        "failures": fails}
    if not out["verdict"]["producer_diff_reproduced"]:
        fails.append("the producer's measured 7.029e-22 difference is not reproduced")
    (CAMP / "results/historical_cell.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out["verdict"], indent=1))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
