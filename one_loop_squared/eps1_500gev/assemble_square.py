"""Assemble M1 through eps^3 and S[n] = sum_{i+j=n} <M_i|M_j> (colour + 16 helicities, unaveraged) through eps^1.

  python -B src/assemble_square.py [--eps3 results/masters_eps3.json] [--out results/square_eps1.json]
                                   [--variant NAME] [--perturb SPEC]

Checks performed and recorded:
  * reproduction of the released bare/renormalized amplitudes eps^-2..eps^2 (all helicities, colours)
  * cancellation of the spurious eps^-3 output (weights with a 1/eps pole times eps^-2 masters)
  * reproduction of every released S[n], n = -4..0, and of the published nl2 eps^1 (and eps^2) pieces
  * exact identity S[1] = known(M_-1..M_2) + r Re V_3 with V_3 = 2 sum <B|M_3>, r = -2C/(16pi^2)
  * mu scale law: bare M1(mu^2 = m_t^2) = (m_t^2)^(-eps) M1(mu^2 = 1)  (independent of the masters)
Sensitivities dS[1]/dRe,Im I_j^(q) for every supplied cell give the linear worst-case uncertainty.

Light loop L (one closed massless quark loop per flavour; n_l split A = M1 - 5 L, M1 fixed):
  q qbar  analytic: massless bubble ratio r(eps) times the Born (unchanged since the release)
  gg      --light-route exact (default since the light precision update): the exact D-dimensional projection
          C_gg(D) B_0(s; 0, 0) J_h [T^a, T^b], C_gg(D) = 2(D-4)/[(D-2)(D-1)] = C_bub(D) eps/(2(1-eps)^2), so
          L_gg(eps) = eps/(2(1-eps)^2) r(eps) J_h (1, -1, 0) with the same r(eps) as q qbar and J_h the released
          light-quark current (light_error_scale of squared_amplitudes_500gev_positive.json). No master dependence.
          --light-route subset: the historical contraction of the 30-graph binary64 light-subset weights with the
          bubble master (kept as a diagnostic; its post-projection cancellation leaves spurious p = -1, 0 weights).
"""
import argparse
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
import replay_squared as rs  # noqa: E402

N_L = 5


def load_eps3(path, ch, variant="primary"):
    if path is None:
        return None
    d = json.loads(Path(path).read_text())
    out = {}
    for j, rec in d["channels"][ch].items():
        v = rec[variant]
        out[int(j)] = (complex(*v["value"]), float(v["abs_error"]))
    return out


def s_hat(fx):
    mom = fx["doc"]["kinematics"]["momenta"]
    P = np.array(mom[0]) + np.array(mom[1])
    return P[0] ** 2 - P[1] ** 2 - P[2] ** 2 - P[3] ** 2


def gg_profile(s, mu2=1.0, order=3, wrong_sheet=False):
    """Laurent coefficients {p: g_p}, p = -1..order, of eps/(2(1-eps)^2) r(eps) = LOOP T_F C_gg(D) B_0 (S_eps measure).
    r = rs.massless_bubble_ratio = LOOP T_F C_bub(D) B_0 and C_gg/C_bub = -(D-4)/(D-2)^2 = eps/(2(1-eps)^2)
    = sum_k k eps^k / 2. wrong_sheet: the -i0 -> +i0 control (all other coefficients are real: complex conjugate)."""
    r = rs.massless_bubble_ratio(s, mu2, order=order)
    if wrong_sheet:
        r = {p: v.conjugate() for p, v in r.items()}
    return {p: sum(k / 2 * r[p - k] for k in range(1, order + 3) if (p - k) in r) for p in range(-1, order + 1)}


def gg_light_exact(fx, mu2=1.0, order=3, wrong_sheet=False, current=None):
    """Bare per-flavour gg light loop {p: (16, 3)}: g_p J_h (1, -1, 0) in the basis (T^aT^b, T^bT^a, delta)."""
    J = current if current is not None else np.array([complex(*h["light_error_scale"])
                                                      for h in fx["doc"]["channels"]["gg"]["helicities"]])
    g = gg_profile(s_hat(fx), mu2, order, wrong_sheet)
    col = np.array([1.0, -1.0, 0.0])
    return {p: g[p] * np.outer(J, col) for p in g}


def light_series(ch, fx, born, mt, Lsub=None, mu2=1.0, route="exact", wrong_sheet=False, ct_sign=1.0):
    """Per-flavour light amplitude through eps^3 (bare, renormalized).
    route: gg "exact" (analytic C_gg(D) B_0 J, the published route) or "subset" (Lsub from the light-subset weights,
    historical diagnostic); q qbar is always the analytic bubble ratio times the Born. wrong_sheet and ct_sign
    are control switches (+i0 bubble sheet; sign of the light UV counterterm)."""
    s = s_hat(fx)
    if ch == "qqbar":
        r = rs.massless_bubble_ratio(s, mu2, order=3)
        if wrong_sheet:
            r = {p: v.conjugate() for p, v in r.items()}
        Lb = {p: r[p] * born for p in range(-1, 4)}
    elif route == "exact":
        Lb = gg_light_exact(fx, mu2, wrong_sheet=wrong_sheet)
    else:
        Lb = Lsub
    if Lb is None:
        return None, None
    Lr = {p: v.copy() for p, v in Lb.items()}
    # renormalized light = bare + (4/3) T_F LOOP B / eps  (n_l part of -beta0/eps; per flavour)
    Lr[-1] = Lr[-1] + ct_sign * (4 / 3) * S.TF * S.LOOP * born
    return Lb, Lr


def grad_S1(ch, M, W, masters, mt, mu2=1.0, n=1):
    """dS[n]/d(Re, Im) of every master cell (j, q): returns {(j, q): (dRe, dIm)}.
    S is quadratic in the masters; this is the exact first derivative at the central values."""
    G = rs.gram(ch)
    pmin = min(p for p, _ in W)
    first_out = S.FIRST + min(pmin, 0)
    sc = S.scale_series(mt, mu2, 12)
    # dual vectors: dS[n] = 2 Re sum_m <M_{n-m}| dM_m>
    dual = {m: G @ np.zeros(1) for m in []}
    out = {}
    cols = sorted({j for _, j in W})
    for j in cols:
        for q in sorted(masters[j]):
            dre = 0j
            for (p, jj), w in W.items():
                if jj != j:
                    continue
                for k, s in enumerate(sc):
                    m = q + p + k
                    if m < first_out or (n - m) not in M or m > S.LAST:
                        continue
                    dre += s * np.einsum("hc,cd,hd->", np.conj(M[n - m]), G, w)
            # d/dRe: 2 Re(<M|w>), d/dIm: 2 Re(i <M|w>) = -2 Im(<M|w>)
            out[(j, q)] = (2 * dre.real, -2 * dre.imag)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps3", default=str(CAMP / "results/masters_eps3.json"))
    ap.add_argument("--variant", default="primary")
    ap.add_argument("--out", default=str(CAMP / "results/square_eps1.json"))
    ap.add_argument("--weights-dir", default=str(CAMP / "results/weights"))
    ap.add_argument("--light-dir", default=None)
    ap.add_argument("--perturb", default=None, help="CH:COL:POWER:DELTA_RE:DELTA_IM control perturbation")
    ap.add_argument("--conjugate-eps3", action="store_true", help="wrong-sheet control on all eps^3 cells")
    ap.add_argument("--mu2", type=float, default=1.0)
    ap.add_argument("--independent-positive", action="store_true",
                    help="3-5-line eps^1, eps^2 from this campaign's integrations instead of the transport")
    ap.add_argument("--swap-eps3", default=None, help="CH:J1:J2 wrong-parent control: exchange two eps^3 cells")
    ap.add_argument("--drop-eps4", action="store_true", help="control: omit the tadpole/bubble eps^4 cells")
    ap.add_argument("--light-route", choices=("exact", "subset"), default="exact",
                    help="gg light loop: exact C_gg(D) B_0 J projection (default) or the historical light-subset weights")
    a = ap.parse_args(argv)
    report = {"inputs": {"eps3": a.eps3, "variant": a.variant, "light_route": a.light_route}, "channels": {}}
    for ch in ("qqbar", "gg"):
        d, W, born, mins, hels = S.load_weights(ch, Path(a.weights_dir) / f"weights_{ch}_L5.json")
        fx = S.fixture(ch)
        mt = d["top_mass"]
        rep = {"checks": {}}
        assert [list(h) for h in hels] == [list(h) for h in fx["hel"]], "helicity order"
        rep["checks"]["born_vs_fixture_max_abs"] = float(np.max(np.abs(born - fx["born"])))
        masters, keys = S.released_masters(ch)
        eps3 = load_eps3(a.eps3, ch, a.variant) if Path(a.eps3).exists() else None
        masters = S.add_positive(ch, masters, eps3)
        if a.drop_eps4:
            for j in masters:
                masters[j].pop(4, None)
        if a.independent_positive:
            doc3 = json.loads(Path(a.eps3).read_text())["channels"][ch]
            for j, rec in doc3.items():
                for q in (1, 2):
                    masters[int(j)][q] = (complex(*rec["all_orders_primary"][str(q)]), rec["sigma"][str(q)])
        if a.swap_eps3:
            sc_, j1, j2 = a.swap_eps3.split(":")
            if sc_ == ch:
                j1, j2 = int(j1), int(j2)
                masters[j1][3], masters[j2][3] = masters[j2][3], masters[j1][3]
        if a.conjugate_eps3 and eps3:
            for j in eps3:
                v, e = masters[j][3]
                masters[j][3] = (v.conjugate(), e)
        if a.perturb:
            pc, pj, pq, dr, di = a.perturb.split(":")
            if pc == ch:
                v, e = masters[int(pj)][int(pq)]
                masters[int(pj)][int(pq)] = (v + complex(float(dr), float(di)), e)
        complete = eps3 is not None
        Mb = S.bare_amplitude(W, masters, mt, a.mu2, last=3 if complete else 2,
                              missing="skip" if a.drop_eps4 else "error")
        Mr = S.renormalize(ch, Mb, born, mins, mt, a.mu2)
        scale = max(float(np.max(np.abs(fx["bare"][p]))) for p in range(-2, 3))
        rep["checks"]["spurious_eps^-3_max_abs_over_amp"] = float(np.max(np.abs(Mb.get(-3, np.zeros(1))))) / scale
        if a.mu2 == 1.0:
            for s, M in (("bare", Mb), ("renormalized", Mr)):
                rep["checks"][f"{s}_amp_vs_release_max_abs_over_amp"] = {
                    str(p): float(np.max(np.abs(M[p] - fx[s][p]))) / scale for p in range(-2, 3)}
        # light
        Lsub = None
        if ch == "gg" and a.light_dir:
            dl, WL, _, _, _ = S.load_weights(ch, Path(a.light_dir) / f"weights_{ch}_L5_subset.json")
            Lall = S.bare_amplitude(WL, masters, mt, a.mu2, last=3 if complete else 2,
                                    missing="skip" if a.drop_eps4 else "error")
            Lsub = {p: v / N_L for p, v in Lall.items() if p >= -1}
            rep["checks"]["light_subset_eps^-2_max_abs"] = float(np.max(np.abs(Lall.get(-2, 0)))) if -2 in Lall else 0.0
            rep["checks"]["light_subset_spurious_eps^-3"] = float(np.max(np.abs(Lall.get(-3, np.zeros(1)))))
        Lb, Lr = light_series(ch, fx, born, mt, Lsub, a.mu2, a.light_route)
        if ch == "gg" and Lsub is not None and Lb is not None:
            # the historical subset contraction minus the published route (diagnostic; binary64 cancellation)
            rep["checks"]["light_subset_minus_route_max_abs"] = {
                str(p): float(np.max(np.abs(Lsub.get(p, 0) - Lb[p]))) for p in sorted(Lb)}
        if Lb is not None and a.mu2 == 1.0:
            for s, L in (("light_bare", Lb), ("light_renormalized", Lr)):
                rep["checks"][f"{s}_vs_release_max_abs_over_light"] = {
                    str(p): float(np.max(np.abs(L[p] - fx[s][p])) / max(1e-300, max(np.max(np.abs(fx[s][q])) for q in range(-1, 3))))
                    for p in range(-1, 3) if p in L}
        r = rs.r_universal(ch)
        top = 1 if complete else 0
        res = {}
        for s, M, L in (("bare", Mb, Lb), ("renormalized", Mr, Lr)):
            Mx = {p: v for p, v in M.items() if p >= -2}
            out = {}
            for n in range(-4, top + 1):
                tot = S.square(ch, Mx, n=n)
                out[f"total/{n}"] = tot.real
                out[f"total_imag/{n}"] = tot.imag
                if L is not None:
                    A = {p: Mx[p] - N_L * L.get(p, 0) for p in Mx}
                    out[f"nl0/{n}"] = S.square(ch, A, n=n).real
                    out[f"nl1/{n}"] = 2 * S.square(ch, A, L, n=n).real
                    out[f"nl2/{n}"] = S.square(ch, L, n=n).real
                    out[f"flavour_closure/{n}"] = out[f"nl0/{n}"] + N_L * out[f"nl1/{n}"] + N_L ** 2 * out[f"nl2/{n}"] - out[f"total/{n}"]
            if L is not None:
                out["nl2/2"] = S.square(ch, L, n=2).real
            # decomposition S[1] = known + r Re V_3
            if complete:
                V = {k: 2 * np.einsum("hc,cd,hd->", np.conj(born), rs.gram(ch), Mx[k]) for k in range(-2, 4)}
                known = sum(S.square(ch, {i: Mx[i]}, {1 - i: Mx[1 - i]}, n=1).real for i in range(-1, 3))
                out["decomposition"] = {"known_from_M_-1..M_2": known, "V_3": [V[3].real, V[3].imag],
                                        "r": r, "r_Re_V3": r * V[3].real,
                                        "identity_residual": known + r * V[3].real - out["total/1"],
                                        "M_-2_minus_rB_max_abs": float(np.max(np.abs(Mx[-2] - r * born))),
                                        "V": {str(k): [V[k].real, V[k].imag] for k in V}}
                g = grad_S1(ch, Mx, W, masters, mt, a.mu2)
                if s == "renormalized":
                    pass
                cells = []
                for (j, q), (gr, gi) in g.items():
                    e = masters[j][q][1]
                    cells.append({"column": j, "power": q, "dS_dRe": gr, "dS_dIm": gi, "abs_error": e,
                                  "contribution": (abs(gr) + abs(gi)) * e})
                cells.sort(key=lambda c: -c["contribution"])
                out["error_linear_worst_case"] = sum(c["contribution"] for c in cells)
                out["error_by_power"] = {str(q): sum(c["contribution"] for c in cells if c["power"] == q) for q in range(-2, 5)}
                out["top_cells"] = cells[:25]
                out["all_cells"] = cells
            res[s] = out
        rep["results"] = res
        # mu check: bare M(mu^2 = mt^2) * (mt^2)^(+eps)... compare to M(mu^2=1): M(mu) = (mu^2)^eps M(1)
        if complete and a.mu2 == 1.0:
            Mmt = S.bare_amplitude(W, masters, mt, mt * mt, last=3, missing="skip" if a.drop_eps4 else "error")
            lg = math.log(mt * mt)
            worst = 0.0
            for n in range(-2, 4):
                pred = sum((lg ** k / math.factorial(k)) * Mb[n - k] for k in range(0, n + 3))
                worst = max(worst, float(np.max(np.abs(Mmt[n] - pred))) / scale)
            rep["checks"]["mu_law_bare_max_abs_over_amp"] = worst
        report["channels"][ch] = rep
    Path(a.out).write_text(json.dumps(report, indent=1, default=float) + "\n")
    for ch, rep in report["channels"].items():
        print(ch, json.dumps(rep["checks"], default=float))
        for s, o in rep["results"].items():
            print(" ", s, {k: v for k, v in o.items() if k.startswith(("total/", "nl")) and k.endswith(("/0", "/1", "/2"))})
            if "decomposition" in o:
                print("   S[1] err", o["error_linear_worst_case"], o["error_by_power"])
    return report


if __name__ == "__main__":
    main()
