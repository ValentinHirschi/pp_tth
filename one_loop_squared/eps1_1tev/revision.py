"""Revisions REV-1, REV-3, REV-4 of the independent review (signed verdict 58faea1a..., new in the package).

  EPS1_1TEV_WORKDIR=W python -B revision.py -> W/results/revision.json, exit 1 if a stated check fails

The producer's frozen outputs are replayed unchanged by the campaign scripts; this module derives the released
values and errors from the same inputs with the review's corrections. Nothing is re-integrated or re-exported.

REV-1  contraction roundoff and the gg light loop.
  * Weight/contraction roundoff uses the exporter's abs_term_sum (the sum of |terms| before cancellation in the
    binary64 IBP reduction) in place of |w|, for every channel, flavour piece and helicity:
    T_n[h,c] = sum |scale_k| abs_term_sum_(p,j)[h,c] |I_j^(q)|, roundoff = 2 sum |X_(n-i)|^T |G| 4u T_i.
  * The gg light loop (per flavour) is the public exact projection C_gg(D) = 2(D-4)/[(D-2)(D-1)] times the massless
    s-channel bubble times the light-quark current (src/amplitude/gg_light.rs, light_squared_double_virtual):
    L_k(h,c) = f_k / f_0 * L_0^rel(h,c), f(eps) = exp(eps(lmu - lx + i pi)) Gamma(1+eps)Gamma(1-eps)^2/Gamma(1-2eps)
    / (1-2eps) * (-4)/((3-2eps)(2-2eps)) (the gamma_E of S_eps cancels), with L_0^rel the released 107-bit light
    amplitude (squared_amplitudes_1tev.json). The profile is checked against the released L_1, L_2. Its radius is a
    16-ulp binary64 allowance per entry (the release's light model). The renormalized loop adds (4/3) T_F/(16pi^2)
    B/eps (as assemble_square.light_series). A = M1 - 5L, so total = nl0 + 5 nl1 + 25 nl2 holds identically: the
    totals keep the full-weight center and their error; only the gg n_l split moves.
  * The numerical route (native light-subset weights, the producer's center) is kept as a cross-check with its
    honest abs_term_sum radius.
REV-3  per-helicity wrong-sheet test: conjugate the eps^3 masters of the 3-5-line integrals (the physical sheet
       choice), never the helicity amplitude M_3[h] (whose phase is a little-group convention); compare with sigma_h.
REV-4  triangle undercoverage at the physical orders eps^1, eps^2, eps^3 on this chart: per triangle and order the
       ratio |primary - reference| / sigma5, reference AMFlow at eps^1, eps^2 (heldout.json; AMFlow is sharper by
       >= 1e2 there) and the review's exact 1D Cheng-Wu 2F1 values at eps^3 (7 triangles). The errors are common-mode
       (cos theta >= 0.97 between the primary and secondary errors), so the released errors scale every triangle's
       sigma at order q by the largest ratio at that order (2.004, 1.283, 1.978), as the review's propagated estimate;
       the per-cell variant (each measured cell by its own ratio) is reported for comparison. Agreement with AMFlow at
       eps^3 within the combined errors is reported separately: it does not test sigma5, as AMFlow's eps^3 error
       dominates there.
"""
import cmath
import gzip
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

N_L = 5
U = 2.0 ** -53
ULP_ALLOWANCE = 16
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263,
        6: math.pi ** 6 / 945, 7: 1.0083492773819228268}
KEYS = [f"{ch}/{s}" for ch in ("qqbar", "gg") for s in ("bare", "renormalized")]


# ------------------------------------------------------------------------------------------ series helpers
def s_mul(a, b, K):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(K)]


def s_exp(a, K):
    """exp of a power series with a[0] = 0."""
    out = [0j] * K
    out[0] = 1.0 + 0j
    for k in range(1, K):
        out[k] = sum(i * a[i] * out[k - i] for i in range(1, k + 1)) / k
    return out


def s_inv_linear(c, K):
    """1/(1 - c eps)"""
    return [c ** k for k in range(K)]


def light_profile(s, mt, mu2, K=6):
    lx, lmu = math.log(s / mt ** 2), math.log(mu2 / mt ** 2)
    g = [0j] * K
    g[1] = lmu - lx + 1j * math.pi
    for k in range(2, K):
        g[k] = ZETA[k] / k * ((-1) ** k + 2 - 2 ** k)
    f = s_exp(g, K)
    f = s_mul(f, s_inv_linear(2.0, K), K)                          # 1/(1-2eps)
    f = s_mul(f, [x / 3 for x in s_inv_linear(2 / 3, K)], K)       # 1/(3-2eps)
    f = s_mul(f, [x / 2 for x in s_inv_linear(1.0, K)], K)         # 1/(2-2eps)
    return [-4 * x for x in f]


def term_sums_abs(rows, masters, mt, mu2, last=3):
    """T_n[h, c] with the exported abs_term_sum per weight entry (REV-1)."""
    sc = S.scale_series(mt, mu2, last + 8)
    T = {n: None for n in range(S.FIRST, last + 1)}
    for (p, j), a in rows.items():
        for k, s_ in enumerate(sc):
            for n in range(S.FIRST, last + 1):
                q = n - k - p
                if q >= S.FIRST and q in masters[j]:
                    add = abs(s_) * a * abs(masters[j][q][0])
                    T[n] = add if T[n] is None else T[n] + add
    return {n: v for n, v in T.items() if v is not None}


def load_abs(path, nc):
    d = json.loads(Path(path).read_text())
    return {(r["power"], r["column"]): np.array(r["abs_term_sum"])[:, :nc] for r in d["rows"]}


def roundoff(ch, X, T, n=1, h=None):
    """2 sum_{i} |X_{n-i}|^T |G| 4u T_i (summed over helicities, or per helicity if h == 'each')."""
    Ga = np.abs(rs.gram(ch))
    tot = 0.0 if h is None else np.zeros(16)
    for i in T:
        if n - i in X:
            v = np.einsum("hc,cd,hd->h", np.abs(X[n - i]), Ga, 4 * U * T[i])
            tot = tot + (2 * float(np.sum(v)) if h is None else 2 * v)
    return tot


def abs_ip(ch, X, dY, n=1, each=False):
    Ga = np.abs(rs.gram(ch))
    v = sum(np.einsum("hc,cd,hd->h", np.abs(X[i]), Ga, dY[n - i]) for i in X if n - i in dY)
    return 2 * v if each else 2 * float(np.sum(v))


def sq(ch, X, Y, n):
    G = rs.gram(ch)
    return complex(sum(np.einsum("hc,cd,hd->", np.conj(X[i]), G, Y[n - i]) for i in X if n - i in Y)).real


def per_hel(ch, X, Y, n=1):
    G = rs.gram(ch)
    return sum(np.einsum("hc,cd,hd->h", np.conj(X[i]), G, Y[n - i]) for i in X if n - i in Y).real


def lin(g, masters):
    return sum((abs(gr) + abs(gi)) * masters[j][q][1] for (j, q), (gr, gi) in g.items())


def grad_per_hel(ch, X, W, masters, mt, mu2, n=1):
    """per-helicity linear master error of 2Re<X|M(I)>_n (as closure.sigma_per_helicity, without roundoff)."""
    G = rs.gram(ch)
    sc = S.scale_series(mt, mu2, 12)
    sig = np.zeros(16)
    for (p, j), w in W.items():
        for q, (val, e) in masters[j].items():
            g = np.zeros(16, complex)
            for k, s_ in enumerate(sc):
                m = q + p + k
                if m < S.FIRST or m > S.LAST or (n - m) not in X:
                    continue
                g += s_ * np.einsum("hc,cd,hd->h", np.conj(X[n - m]), G, w)
            sig += 2 * (np.abs(g.real) + np.abs(g.imag)) * e
    return sig


# ------------------------------------------------------------------------------------------ REV-4 ratios
def triangle_ratios(review):
    """Per-cell ratios {(gg column, power): ratio} at eps^1..3 (AMFlow at 1, 2 from heldout.json; the review's exact
    Cheng-Wu values at 3, unmeasured triangles absent there), and the uniform factors by order (largest ratio)."""
    defs_ = json.loads((CAMP / "results/definitions.json").read_text())
    held = json.loads((CAMP / "results/heldout.json").read_text())
    tri_cols = sorted({r["column"] for r in held["A_rows"] if r["lines"] == 3})
    exact3 = {r["gg_col"]: r["orders"]["3"]["err_over_sigma5"] for r in review["triangle_eps3_exact_reference"]}
    per_cell = {(r["column"], r["power"]): r["ratio"] for r in held["A_rows"] if r["lines"] == 3 and r["power"] in (1, 2)}
    per_cell.update({(c, 3): x for c, x in exact3.items()})
    uniform = {q: max(x for (c, qq), x in per_cell.items() if qq == q) for q in (1, 2, 3)}
    # gg column -> q qbar column via the shared master key
    gq = {}
    for key, u in defs_["unique"].items():
        for gc in u["columns"].get("gg", []):
            for qc in u["columns"].get("qqbar", []):
                gq[gc] = qc
    return per_cell, uniform, tri_cols, gq, exact3


def scaled_masters(ch, m, factors, gq):
    """sigma -> sigma max(1, factor) on the triangle cells {(gg column, power): factor}."""
    mm = {j: dict(v) for j, v in m.items()}
    for (gc, q), r in factors.items():
        col = gc if ch == "gg" else gq.get(gc)
        if col is None or q not in mm.get(col, {}):
            continue
        v, e = mm[col][q]
        mm[col][q] = (v, e * max(1.0, r))
    return mm


# ------------------------------------------------------------------------------------------ main
def main():
    review = json.loads((CAMP / "results/review_digest.json").read_text())
    exp = json.loads((paths.ROOT / "one_loop_squared/fixtures/squared_expected.json").read_text())
    lsd = json.loads((paths.ROOT / "light_squared_double_virtual/fixtures/summary.json").read_text())
    pub = {(r["channel"], r["scheme"]): r["one_loop_squared_hv"] for r in lsd["rows"]
           if r["event"] == "authors_1tev" and r["scheme"] in ("bare", "renormalized")}
    ind = json.loads((CAMP / "results/control_runs/independent.json").read_text())
    clo = json.loads((CAMP / "results/closure.json").read_text())
    nle = json.loads((CAMP / "results/nl_errors.json").read_text())["independent_positive"]
    per_cell, uniform, tri_cols, gq, exact3 = triangle_ratios(review)
    uni = {(c, q): uniform[q] for c in tri_cols for q in (1, 2, 3)}
    out = {"light_exact": {}, "roundoff": {}, "revised": {}, "helicity": {}, "triangles": {}, "checks": {}}
    fails = []
    for ch in ("qqbar", "gg"):
        nc = S.NC[ch]
        fx = S.fixture(ch)
        mu2 = float(fx["doc"]["kinematics"]["mu_squared"])
        d, W, born, mins, hels = S.load_weights(ch)
        mt = d["top_mass"]
        absW = load_abs(CAMP / f"results/weights/weights_{ch}_L5.json", nc)
        m = Z.central_masters(ch, True)
        mq = scaled_masters(ch, m, uni, gq)
        mq_meas = scaled_masters(ch, m, per_cell, gq)
        amps, _ = Z.amps(ch, True)
        ampc, _ = Z.amps(ch, True, conj=True)
        T = term_sums_abs(absW, m, mt, mu2)
        Tw = S.term_sums(W, m, mt, mu2, last=3)
        mom = fx["doc"]["kinematics"]["momenta"]
        P = np.array(mom[0]) + np.array(mom[1])
        s_hat = P[0] ** 2 - P[1] ** 2 - P[2] ** 2 - P[3] ** 2
        # ---- the light loop center
        if ch == "gg":
            f = light_profile(s_hat, mt, mu2)
            L0 = fx["light_bare"][0]
            Lb = {-1: np.zeros_like(L0), **{k: (f[k] / f[0]) * L0 for k in range(0, 4)}}
            prof = {str(k): float(np.max(np.abs(Lb[k] - fx["light_bare"][k]))) / float(np.max(np.abs(L0)))
                    for k in (1, 2)}
            out["light_exact"]["profile_vs_released_L_k_over_max_L0"] = prof
            out["light_exact"]["f_over_f0"] = [[(f[k] / f[0]).real, (f[k] / f[0]).imag] for k in range(4)]
            if max(prof.values()) > 1e-14:
                fails.append(f"REV-1: exact C_gg(D) profile does not reproduce the released L_1, L_2 ({max(prof.values()):.3g})")
            _, WL, _, _, _ = S.load_weights(ch, CAMP / "results/weights-light/weights_gg_L5_subset.json")
            absL = load_abs(CAMP / "results/weights-light/weights_gg_L5_subset.json", nc)
            Lall = S.bare_amplitude(WL, m, mt, mu2, last=3)
            Lnum = {p: v / N_L for p, v in Lall.items() if p >= -1}
            TL = term_sums_abs({k: v / N_L for k, v in absL.items()}, m, mt, mu2)
        else:
            Lb, Lnum, TL = None, None, None
        Lb_c, Lr_c = A.light_series(ch, fx, born, mt, Lb, mu2)
        Lb_n, Lr_n = A.light_series(ch, fx, born, mt, Lnum, mu2) if ch == "gg" else (Lb_c, Lr_c)
        for s, Lc, Ln in (("bare", Lb_c, Lb_n), ("renormalized", Lr_c, Lr_n)):
            key = f"{ch}/{s}"
            M = amps[s]
            r_ind = ind["channels"][ch]["results"][s]
            Lx = {p: Lc.get(p, np.zeros_like(M[-2])) for p in M}
            Ax = {p: M[p] - N_L * Lx[p] for p in M}
            dL = {p: ULP_ALLOWANCE * U * np.abs(Lx[p]) for p in Lx}
            # values
            tot = sq(ch, M, M, 1)
            v = {"total": tot, "nl0": sq(ch, Ax, Ax, 1), "nl1": 2 * sq(ch, Ax, Lx, 1), "nl2": sq(ch, Lx, Lx, 1)}
            closure = tot - (v["nl0"] + N_L * v["nl1"] + N_L ** 2 * v["nl2"])
            # roundoff (REV-1)
            rnd_tot = roundoff(ch, M, T)
            rnd = {"total": rnd_tot, "nl0": roundoff(ch, Ax, T) + abs_ip(ch, Ax, {p: N_L * x for p, x in dL.items()}),
                   "nl1": roundoff(ch, Lx, T) + abs_ip(ch, Ax, dL) + abs_ip(ch, Lx, {p: N_L * x for p, x in dL.items()}),
                   "nl2": abs_ip(ch, Lx, dL)}
            out["roundoff"][key] = {"total_using_abs_w_producer": r_ind["error_weight_roundoff"],
                                    "total_using_abs_w_recomputed": S.roundoff_S(ch, M, Tw, n=1),
                                    "total_using_abs_term_sum": rnd_tot,
                                    "inflation": rnd_tot / r_ind["error_weight_roundoff"], "pieces": rnd}
            # master-cell errors with and without the triangle qualification
            gM = A.grad_S1(ch, M, W, m, mt, mu2)
            gA = A.grad_S1(ch, Ax, W, m, mt, mu2)
            gL = A.grad_S1(ch, Lx, W, m, mt, mu2)
            # nl1 = 2Re<A|L>: d nl1 = 2Re<L|dM> (L does not depend on the masters with the exact center)
            grads = {"total": gM, "nl0": gA, "nl1": gL}
            mc = {p: lin(g, m) for p, g in grads.items()}
            mcq = {p: lin(g, mq) for p, g in grads.items()}
            mcq_meas = {p: lin(g, mq_meas) for p, g in grads.items()}
            mc["nl2"] = mcq["nl2"] = mcq_meas["nl2"] = 0.0
            err = {p: mcq[p] + rnd[p] for p in v}
            prod = {"total": (r_ind["total/1"], r_ind["error_linear_worst_case"])}
            for p in ("nl0", "nl1", "nl2"):
                prod[p] = (r_ind[f"{p}/1"], nle[ch][s][f"{p}_error"])
            out["revised"][key] = {
                "values": v, "errors": err, "flavour_closure_1_5_25": closure,
                "error_components": {p: {"master_cells": mc[p], "triangle_qualification": mcq[p] - mc[p],
                                         "triangle_qualification_per_cell": mcq_meas[p] - mc[p],
                                         "roundoff_abs_term_sum": rnd[p]} for p in v},
                "producer": {p: {"value": prod[p][0], "error": prod[p][1]} for p in v},
                "change": {p: {"value": v[p] - prod[p][0], "error": err[p] - prod[p][1]} for p in v},
                "triangle_share_of_error": {p: (mcq[p] - mc[p]) / err[p] if err[p] else 0.0 for p in v},
            }
            if abs(v["total"] - prod["total"][0]) > 1e-13 * abs(prod["total"][0]) or abs(mc["total"] - r_ind["error_master_cells"]) > 1e-9 * r_ind["error_master_cells"]:
                fails.append(f"{key}: total value or master-cell error not reproduced")
            if abs(closure) > 1e-12 * abs(tot):
                fails.append(f"{key}: flavour closure")
            # light loop comparisons (gg)
            if ch == "gg":
                rel = fx[f"light_{s}"]
                ln = {}
                for n in (-2, -1, 0):
                    val, e_ = exp[f"authors/gg/{s}/nl2/{n}"]
                    c_, nn = sq(ch, Lc, Lc, n), sq(ch, Ln, Ln, n)
                    ln[str(n)] = {"released": val, "released_error": e_, "exact_center": c_, "exact_minus_released": c_ - val,
                                  "over_released_error": (c_ - val) / e_ if e_ else None, "numerical": nn,
                                  "numerical_minus_released": nn - val}
                radius = roundoff(ch, Ln, TL)
                pub1 = pub[("gg", s)][5]
                ln["1"] = {"public_light_squared": pub1, "exact_center": v["nl2"], "exact_minus_public": v["nl2"] - pub1,
                           "numerical_producer": prod["nl2"][0], "numerical_minus_exact": prod["nl2"][0] - v["nl2"],
                           "numerical_radius_abs_term_sum": radius, "producer_quoted_error": prod["nl2"][1],
                           "numerical_minus_exact_over_producer_error": (prod["nl2"][0] - v["nl2"]) / prod["nl2"][1]}
                out["light_exact"][s] = ln
                if abs(v["nl2"] - pub1) > 1e-23 or abs(prod["nl2"][0] - v["nl2"]) > radius:
                    fails.append(f"REV-1 {key}: exact center vs public or numerical radius")
                for n in ("-2", "-1", "0"):
                    x = ln[n]
                    if x["over_released_error"] is not None and abs(x["over_released_error"]) > 0.05:
                        fails.append(f"REV-2 {key}: exact center vs released nl2/{n} {x['over_released_error']:.3g} sigma")
            # per-helicity: sigma_h with the corrections, and the master-level sheet test (REV-3)
            sig_prod = np.array([clo[ch][s]["sigma_h"][h] for h in clo[ch][s]["sigma_h"]])
            sig = grad_per_hel(ch, M, W, mq, mt, mu2) + roundoff(ch, M, T, h="each")
            ph, pc = per_hel(ch, M, M), per_hel(ch, ampc[s], ampc[s])
            nz = sig_prod > 0
            sh = np.abs(pc - ph)
            names = list(clo[ch][s]["sigma_h"])
            out["helicity"][key] = {
                "sigma_h": {h: float(x) for h, x in zip(names, sig)},
                "sigma_h_producer": {h: float(x) for h, x in zip(names, sig_prod)},
                "sheet_conj_I3_shift": {h: float(x) for h, x in zip(names, sh)},
                "sheet_conj_I3_over_sigma_h_min_max": [float(np.min(sh[nz] / sig[nz])), float(np.max(sh[nz] / sig[nz]))],
                "sheet_conj_I3_over_producer_sigma_h_min_max": [float(np.min(sh[nz] / sig_prod[nz])),
                                                                 float(np.max(sh[nz] / sig_prod[nz]))],
                "sheet_spin_sum_shift": float(np.sum(pc - ph)),
                "superseded_amplitude_conjugation_min_max": clo[ch][s]["conj_M3_one_helicity_min_max_over_sigma_h"],
                "n_nonvanishing": int(np.sum(nz)),
                "helicity_sum_minus_total": float(np.sum(ph) - tot)}
            if np.min(sh[nz] / sig[nz]) < 5:
                fails.append(f"REV-3 {key}: a helicity does not resolve the sheet at 5 sigma_h")
    # REV-4 table
    out["triangles"] = {
        "per_cell_ratio": {f"{c}/{q}": x for (c, q), x in sorted(per_cell.items())},
        "per_cell_reference": {"1": "AMFlow (heldout.json)", "2": "AMFlow (heldout.json)",
                               "3": "exact 1D Cheng-Wu 2F1 (review), 7 triangles"},
        "uniform_factor_by_order": {str(q): x for q, x in uniform.items()},
        "n_triangles": len(tri_cols), "eps3_exact_ratios": exact3,
        "n_cells_over_1_by_order": {str(q): sum(1 for (c, qq), x in per_cell.items() if qq == q and x > 1) for q in (1, 2, 3)},
        "vs_amflow_eps3_within_combined_errors": "|primary - AMFlow| / sigma5 <= 0.49 at eps^3 (heldout.json); AMFlow's "
                                                 "eps^3 error (up to 6.5e-10) dominates there, so this agreement does not test sigma5",
        "max_share_of_error": max(x for k in KEYS for x in out["revised"][k]["triangle_share_of_error"].values()),
        "max_share_per_cell_variant": max(out["revised"][k]["error_components"][p]["triangle_qualification_per_cell"]
                                          / out["revised"][k]["errors"][p] for k in KEYS for p in ("total", "nl0", "nl1")),
    }
    out["checks"]["failures"] = fails
    (CAMP / "results/revision.json").write_text(json.dumps(out, indent=1) + "\n")
    for k in KEYS:
        r = out["revised"][k]
        print(k, {p: f"{r['values'][p]:+.10e} +- {r['errors'][p]:.3e} (dv {r['change'][p]['value']:+.2e}, de {r['change'][p]['error']:+.2e})"
                  for p in r["values"]})
    print("failures:", fails)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
