#!/usr/bin/env python3
"""Independent routes and controls for the n_l n_h double virtual.

Reads the released fixtures and mixed.py's results.json and checks them with
explicit SU(3), scalar, trace and scheme identities plus internal consistency
controls. audit.py supplies an independent orthogonal-colour polarization.
Standard library only. Exit status 0 iff every check passes.

    python -B mixed_light_heavy_double_virtual/check.py [--results PATH] [--json OUT]

Also produces CDR results for both channels, including the finite UV gluon
spin shift and quark kinematic Dirac traces.
"""

from __future__ import annotations

from arithmetic import ordered_sum

import argparse
import itertools
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cdr
import mixed  # noqa: E402

LOOP = mixed.LOOP
C = mixed.C_LIGHT
ZETA = {
    2: 1.6449340668482264,
    3: 1.2020569031595942,
    4: 1.0823232337111381,
    5: 1.0369277551433699,
    6: 1.0173430619844491,
    7: 1.0083492773819228,
}
NORD = 6  # number of Taylor orders kept in exact scalar series


# ------------------------------------------------------- power series (eps) --
# A Taylor series is a list of complex a[k] (k = 0..NORD-1); Laurent series carry
# an integer offset: value = eps^off * sum a[k] eps^k.


def tmul(a, b):
    out = [0j] * NORD
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < NORD:
                out[i + j] += x * y
    return out


def texp(a):
    """exp of a series with a[0] == 0."""
    assert abs(a[0]) == 0
    out = [0j] * NORD
    out[0] = 1
    term = [1 + 0j] + [0j] * (NORD - 1)
    for k in range(1, NORD):
        term = [t / k for t in tmul(term, a)]
        out = [o + t for o, t in zip(out, term)]
    return out


def massless_bubble(x_over_mu2, timelike=True):
    """Exact one-loop massless bubble in the native measure, as {power: coeff}.

    B0 = e^{eps gamma_E} (mu^2)^eps Gamma(eps) Gamma(1-eps)^2/Gamma(2-2eps) (-x-i0)^{-eps}
    """
    lg = math.log(x_over_mu2) - (1j * math.pi if timelike else 0)
    log_terms = [0j] * NORD
    for k in range(2, NORD):
        z = ZETA[k]
        log_terms[k] += z / k * ((-1) ** k + 2 - 2**k)
    for k in range(1, NORD):
        log_terms[k] += 2**k / k  # -ln(1-2eps)
    log_terms[1] += -lg
    t = texp(log_terms)
    return {k - 1: t[k] for k in range(NORD)}  # 1/eps from Gamma(eps) = Gamma(1+eps)/eps


def light_polarization(x_over_mu2):
    """P_l = -c * 3(1-eps)/(3-2eps) * B0, per light flavour (exact)."""
    b = massless_bubble(x_over_mu2)
    f = [0j] * NORD  # 3(1-eps)/(3-2eps) = (1-eps) * sum (2eps/3)^k
    geo = [(2 / 3) ** k for k in range(NORD)]
    f = tmul([1, -1] + [0] * (NORD - 2), geo)
    out = {}
    for p, v in b.items():
        for k, w in enumerate(f):
            if p + k <= NORD - 2:
                out[p + k] = out.get(p + k, 0j) - C * v * w
    return out


def heavy_counterterm(mu2_over_mt2):
    """z_h = (c/eps) (mu^2/m_t^2)^eps e^{eps gamma_E} Gamma(1+eps): decoupling counterterm per heavy flavour."""
    lg = [0j] * NORD
    for k in range(2, NORD):
        lg[k] = (-1) ** k * ZETA[k] / k
    lg[1] = math.log(mu2_over_mt2)
    t = texp(lg)
    return {k - 1: C * t[k] for k in range(NORD)}


def lmul(a, b, top):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= top:
                out[i + j] = out.get(i + j, 0j) + x * y
    return out


def lconj(a):
    return {p: v.conjugate() for p, v in a.items()}


def ladd(*args):
    out = {}
    for a in args:
        for p, v in a.items():
            out[p] = out.get(p, 0j) + v
    return out


def lscale(a, s):
    return {p: s * v for p, v in a.items()}


def rec(records):
    return {r["power"]: complex(r["re"], r["im"]) for r in records}


# ---------------------------------------------------------------- SU(3) ----


def gell_mann():
    s3 = 1 / math.sqrt(3)
    lam = [
        [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
        [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]],
        [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
        [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
        [[0, 0, -1j], [0, 0, 0], [1j, 0, 0]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
        [[0, 0, 0], [0, 0, -1j], [0, 1j, 0]],
        [[s3, 0, 0], [0, s3, 0], [0, 0, -2 * s3]],
    ]
    return [[[complex(x) / 2 for x in row] for row in m] for m in lam]


T = gell_mann()


def matmul(a, b):
    return [[ordered_sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def gg_colour_tensors():
    """Basis tensors c[a][b][k][l] for (T^aT^b, T^bT^a, delta^ab 1)."""
    out = []
    for kind in range(3):
        t = {}
        for a in range(8):
            for b in range(8):
                if kind == 0:
                    m = matmul(T[a], T[b])
                elif kind == 1:
                    m = matmul(T[b], T[a])
                else:
                    m = [[(1.0 if (a == b and k == l) else 0.0) for l in range(3)] for k in range(3)]
                t[a, b] = m
        out.append(t)
    return out


def qq_colour_tensors():
    """Basis tensors c[i][j][k][l] for (T^a_ji T^a_kl, delta_ji delta_kl)."""
    oct_ = {}
    sing = {}
    for i, j, k, l in itertools.product(range(3), repeat=4):
        oct_[i, j, k, l] = ordered_sum(T[a][j][i] * T[a][k][l] for a in range(8))
        sing[i, j, k, l] = (1.0 if i == j else 0.0) * (1.0 if k == l else 0.0)
    return [oct_, sing]


def explicit_gram():
    gg = gg_colour_tensors()
    G = [[0j] * 3 for _ in range(3)]
    for x in range(3):
        for y in range(3):
            G[x][y] = ordered_sum(
                gg[x][a, b][k][l].conjugate() * gg[y][a, b][k][l]
                for a in range(8)
                for b in range(8)
                for k in range(3)
                for l in range(3)
            )
    qq = qq_colour_tensors()
    Q = [
        [ordered_sum(qq[x][key].conjugate() * qq[y][key] for key in qq[x]) for y in range(2)]
        for x in range(2)
    ]
    return {"gg": G, "qqbar": Q}


# ---------------------------------------------------------------- checks ----


class Report:
    def __init__(self):
        self.rows = []

    def add(self, name, value, tol, note=""):
        ok = (value is not None) and math.isfinite(value) and value <= tol
        self.rows.append({"check": name, "value": value, "tolerance": tol, "pass": ok, "note": note})
        return ok

    def flag(self, name, ok, note=""):
        self.rows.append({"check": name, "value": None, "tolerance": None, "pass": bool(ok), "note": note})
        return ok

    @property
    def ok(self):
        return all(r["pass"] for r in self.rows)


def res_series(results, key, scheme, piece):
    s = results["results"][key]["schemes"][scheme][piece]
    return {int(p): (None if v is None else complex(*v)) for p, v in s.items()}


def max_rel(a, b, scale, powers=(-4, -3, -2, -1, 0), real_only=True):
    m = 0.0
    for p in powers:
        x, y = a.get(p, 0j), b.get(p, 0j)
        if x is None or y is None:
            return float("inf")
        d = (x - y).real if real_only else abs(x - y)
        m = max(m, abs(d) / scale)
    return m


def event_inputs(docs, ev):
    light = docs[mixed.EVENTS[ev]["light"]]
    return light, mixed.heavy_event(docs, ev)


def run(results_path, out_json=None, cdr_out=None):
    t0 = time.perf_counter()
    docs = {k: mixed.load(k) for k in mixed.INPUTS}
    with open(results_path) as fh:
        results = json.load(fh)
    R = Report()
    cdr_rows = {}
    gluon_cdr = {}
    quark_scale = {}

    # A. colour metric from explicit SU(3) generators --------------------------
    G = explicit_gram()
    for ch in ("qqbar", "gg"):
        d = max(
            abs(G[ch][i][j] - mixed.GRAM[ch][i][j]) for i in range(len(G[ch])) for j in range(len(G[ch]))
        )
        R.add(f"colour metric {ch}: explicit Gell-Mann sum vs mixed.GRAM", d, 1e-12)

    scal = {}
    for ev in ("archived", "authors"):
        light, heavy = event_inputs(docs, ev)
        km = light["kinematics"]
        mu2 = km["mu_squared"]
        p = km["momenta"]
        s = (p[0][0] + p[1][0]) ** 2 - ordered_sum((p[0][i] + p[1][i]) ** 2 for i in (1, 2, 3))
        u = (p[2][0] + p[3][0]) ** 2 - ordered_sum((p[2][i] + p[3][i]) ** 2 for i in (1, 2, 3))
        ls = next(
            row
            for row in docs["light_squared"]["events"]
            if row["event"] == ("archived_500gev" if ev == "archived" else "authors_1tev")
        )
        gg_input = next(row for row in docs["two_loop_gg"]["points"] if row["point"] == ev)
        same_point = (
            p == heavy["momenta_GeV"] == gg_input["momenta_GeV"] == ls["momenta"]
            and mu2 == heavy["mu_squared_GeV2"] == ls["mu_squared"]
            and km["top_mass"] == heavy["top_mass_GeV"] == ls["top_mass"]
            and km["higgs_mass"] == ls["higgs_mass"]
        )
        if not same_point:
            raise ValueError(f"event data disagree at {ev}")
        qq_doc = docs["two_loop_qq"]
        qq_invariants = (
            next(row for row in qq_doc["points"] if row["point"] == ev)["s_u_h_over_mt_squared"]
            if ev == "archived"
            else qq_doc["independent_published_scalar_bank"]["s_u_h"]
        )
        test_invariants = [x / km["top_mass"] ** 2 for x in (s, u, km["higgs_mass"] ** 2)]
        if any(
            abs(x - y) > 2e-13 * max(1.0, abs(x))
            for x, y in zip(test_invariants, qq_invariants, strict=True)
        ):
            raise ValueError(f"quark two-loop invariants disagree at {ev}")
        Pls = light_polarization(s / mu2)
        Plu = light_polarization(u / mu2)
        qh = heavy["qqbar"]
        born_sum = light["channels"]["qqbar"]["born_spin_colour_sum"]
        scale_qq = C * C * born_sum

        # B. exact Gamma-function light polarization vs exporter L (qq, every helicity, every order)
        lq = light["channels"]["qqbar"]
        pw = lq["light"]["epsilon_powers"]
        worst = 0.0
        for h in lq["helicities"]:
            b = complex(*h["born"][0])
            for k, order in enumerate(h["light_bare"]):
                pp = pw[k]
                pred = Pls.get(pp, 0j) * b
                worst = max(worst, abs(complex(*order[0]) - pred) / (C * abs(b) + 1e-300) if abs(b) else 0)
                worst = max(worst, abs(complex(*order[1])) / C)
        R.add(
            f"{ev} qq: exporter M1_l = exact P_l(s) M0, all helicities, eps^-2..eps^2 (rel. c|M0|)",
            worst,
            1e-10,
        )

        # Heavy amplitude decomposition H = sum_j w_j J_j (Born, metric, momentum) per helicity
        w = [rec(col) for col in qh["one_loop_weights_born_metric_momentum"]]
        zh = rec(qh["uv_z_h"])
        worst = 0.0
        O = [0j, 0j, 0j]
        for hh in qh["helicities"]:
            J = [complex(*x) for x in hh["currents_born_metric_momentum"]]
            Hb = rec(hh["M1_bare"])
            Hu = rec(hh["M1_uv"])
            for pp in Hb:
                pred = ordered_sum(w[j].get(pp, 0j) * J[j] for j in range(3))
                worst = max(worst, abs(Hb[pp] - pred), abs(Hu[pp] - pred - zh.get(pp, 0j) * J[0]))
            for j in range(3):
                O[j] += 4 * J[0].conjugate() * J[j]  # 2<M0|J_j>, octet norm 2
        R.add(
            f"{ev} qq: native M1_h = sum_j w_j J_j and M1_h,uv = M1_h + z_h M0 (abs, GeV^-1)", worst, 1e-18
        )

        def Y_hv(ws, top=2):
            return ladd(*[lscale(ws[j], O[j]) for j in range(3)])

        wren = [ladd(w[0], zh), w[1], w[2]]
        Yb = Y_hv(w)
        Yr = Y_hv(wren)
        # released native heavy Born interference (separate Rust spin sum)
        rel_b = rec(qh["spin_colour_sum"]["one_loop_heavy_interference_bare"])
        rel_u = rec(qh["spin_colour_sum"]["one_loop_heavy_interference_uv"])
        d = max(
            max(abs(Yb.get(pp, 0j) - v) for pp, v in rel_b.items()),
            max(abs(Yr.get(pp, 0j) - v) for pp, v in rel_u.items()),
        )
        R.add(f"{ev} qq: sum_j O_j w_j vs released 2<M0|M1_h> spin sums (abs)", d, 1e-17)

        # C. qq scalar route: 2Re<L|H> = Re[conj(P_l) (x) 2<M0|H>]
        Plr = ladd(Pls, {-1: C})
        for scheme, Pl, Y in (("bare", Pls, Yb), ("renormalized", Plr, Yr), ("hard", Plr, Yr)):
            X = lmul(lconj(Pl), Y, 0)
            prim = res_series(results, f"{ev}/qqbar", scheme, "one_loop_cross_2L_H")
            R.add(
                f"{ev} qq {scheme}: scalar route Re[conj(P_l) x 2<M0|H>] vs colour-vector route (rel c^2 SumB)",
                max_rel(X, prim, scale_qq, real_only=False),
                1e-10,
            )
        scal[(ev, "qqbar")] = {"Pls": Pls, "Plu": Plu}

        # D. qq two-loop HV reconstruction from exact P_l and released heavy weights
        W0 = lscale(lmul(Pls, w[0], 1), 2.0)
        Psu = ladd(Pls, Plu)
        W1 = lmul(Psu, w[1], 1)
        W2 = lmul(Psu, w[2], 1)
        hv2 = ladd(lscale(W0, O[0]), lscale(W1, O[1]), lscale(W2, O[2]))
        two = mixed.two_loop_inputs(docs["two_loop_qq"], docs["two_loop_gg"])[(ev, "qqbar")]
        R.add(
            f"{ev} qq: released 2<M0|M2_lh> bare HV = exact-P_l x released heavy weights (rel c^2 SumB, complex)",
            max_rel(hv2, two["bare"], scale_qq, real_only=False),
            1e-9,
        )
        Rs = ladd(Pls, {-1: 2 * C / 2})  # MS-bar light: P + c/eps
        Ru = ladd(Plu, {-1: C})
        W0r = lscale(lmul(Rs, ladd(w[0], zh), 1), 2.0)
        W1r = lmul(ladd(Rs, Ru), w[1], 1)
        W2r = lmul(ladd(Rs, Ru), w[2], 1)
        hv2r = ladd(lscale(W0r, O[0]), lscale(W1r, O[1]), lscale(W2r, O[2]))
        R.add(
            f"{ev} qq: released 2<M0|M2_lh> UV HV = same map with (P_l+c/eps), (P_h+z_h) (rel c^2 SumB, complex)",
            max_rel(hv2r, two["renormalized"], scale_qq, real_only=False),
            1e-9,
        )

        # At fixed momenta bare coefficients have the two-loop scale factor.
        # The light UV pole residue is -c and the renormalized heavy current
        # is finite. In the interference there are two light insertion sites,
        # and in the cross term there is one light amplitude.
        target_mu2 = km["top_mass"] ** 2 if ev == "archived" else 2 * mu2
        ell_qq = math.log(target_mu2 / mu2)
        unit_scale = {j: ell_qq**j / math.factorial(j) for j in range(5)}
        ws2 = [lmul(col, unit_scale, 2) for col in w]
        ps2, pu2 = light_polarization(s / target_mu2), light_polarization(u / target_mu2)
        zh2 = heavy_counterterm(target_mu2 / km["top_mass"] ** 2)
        y2b = Y_hv(ws2)
        y2r = Y_hv([ladd(ws2[0], zh2), *ws2[1:]])

        def q_two(ps, pu, weights):
            return ladd(
                lscale(lmul(ps, weights[0], 0), 2 * O[0]),
                lscale(lmul(ladd(ps, pu), weights[1], 0), O[1]),
                lscale(lmul(ladd(ps, pu), weights[2], 0), O[2]),
            )

        pr2, ur2 = ladd(ps2, {-1: C}), ladd(pu2, {-1: C})
        bare_at_target = ladd(q_two(ps2, pu2, ws2), lmul(lconj(ps2), y2b, 0))
        uv_at_target = ladd(q_two(pr2, ur2, [ladd(ws2[0], zh2), *ws2[1:]]), lmul(lconj(pr2), y2r, 0))
        dbr = res_series(results, f"{ev}/qqbar", "bare", "total")
        dur = res_series(results, f"{ev}/qqbar", "renormalized", "total")
        pbare = dbr[0] + 2 * ell_qq * dbr[-1] + 2 * ell_qq**2 * dbr[-2]
        puv = dur[0] - 3 * C * ell_qq * Yr[0]
        R.add(
            f"{ev} qq scale: reconstructed bare finite follows exp(2 eps ell) (complex; rel c^2 SumB)",
            abs(pbare - bare_at_target[0]) / scale_qq,
            1e-9,
        )
        R.add(
            f"{ev} qq scale: reconstructed UV/hard finite slope = -3c times the renormalized Born-heavy finite (complex; rel c^2 SumB)",
            abs(puv - uv_at_target[0]) / scale_qq,
            1e-9,
        )
        quark_scale[ev] = {
            "mu_squared_GeV2": target_mu2,
            "scope": "reconstructed from fixed primary inputs, no independent two-loop value at the alternate scale",
            "bare_finite": [bare_at_target[0].real, bare_at_target[0].imag],
            "uv_hard_finite": [uv_at_target[0].real, uv_at_target[0].imag],
        }
        # E. CDR: recover the two real evanescent constants e0, e1 from the released CDR two-loop
        d_bare = {pp: two["cdr_bare"][pp] - two["bare"][pp] for pp in two["bare"]}
        d_ren = {pp: two["cdr_renormalized"][pp] - two["renormalized"][pp] for pp in two["renormalized"]}
        # cdr - hv at power n = e0 W0[n-1] + e1 W1[n-1] + e2 W2[n-1]; e2 = 0 (native SpinBasis::qq)
        e0_fit = (d_bare[-1] / W0[-2]).real
        e1_fit = ((d_bare[0] - e0_fit * W0[-1]) / W1[-1]).real
        e0, e1, e2 = cdr.quark_overlaps(km["momenta"], km["top_mass"])
        R.add(
            f"{ev} qq CDR: direct Born and triangle spin traces vs two constants recovered from bare mixed two-loop data",
            max(abs(e0 - e0_fit) / abs(e0), abs(e1 - e1_fit) / abs(e1), abs(e2)),
            1e-10,
        )
        resid = 0.0
        for dd, (A0, A1) in ((d_bare, (W0, W1)), (d_ren, (W0r, W1r))):
            for n in (-1, 0):
                pred = e0 * A0.get(n - 1, 0j) + e1 * A1.get(n - 1, 0j)
                resid = max(resid, abs(dd[n] - pred) / scale_qq)
        im_part = max(
            abs((d_bare[-1] / W0[-2]).imag), abs(((d_bare[0] - e0 * W0[-1]) / W1[-1]).imag)
        ) / max(abs(e0), abs(e1))
        R.add(
            f"{ev} qq CDR: direct traces reproduce released bare+UV CDR-HV at eps^-1 and eps^0 (complex; rel c^2 SumB)",
            resid,
            1e-9,
        )
        R.add(f"{ev} qq CDR: recovered e0, e1 real (|Im|/|e|)", im_part, 1e-9)
        # independent e0 from the released n_l^2 CDR (light_squared): CDR-HV = e0 * conj? no: 2<M0|P^2 M0> scalar

        lsq = ls["qqbar"]["bare"]["born_two_loop_complex"]
        hvc = {pp: complex(v["re"], v["im"]) for pp, v in zip(range(-4, 2), lsq["hv"])}
        cdc = {pp: complex(v["re"], v["im"]) for pp, v in zip(range(-4, 2), lsq["cdr"])}
        P2 = lmul(Pls, Pls, 1)
        e0_ls = ((cdc[-1] - hvc[-1]) / P2[-2]).real
        R.add(
            f"{ev} qq CDR: direct Born trace vs e0 from released n_l^2 CDR (rel)",
            abs(e0 - e0_ls) / abs(e0),
            1e-10,
        )
        R.add(
            f"{ev} qq CDR: e0 from n_l^2 CDR reproduces eps^0 (rel c^2 SumB)",
            abs((cdc[0] - hvc[0]) - e0_ls * P2[-1]) / scale_qq,
            1e-9,
        )

        # CDR cross: 2<M0|H>_CDR = sum_j O_j w_j + eps (e0 w_0 + e1 w_1)
        def Y_cdr(ws):
            return ladd(
                Y_hv(ws), {pp + 1: v for pp, v in ladd(lscale(ws[0], e0), lscale(ws[1], e1)).items()}
            )

        cdr_rows[ev] = {
            "e0": e0,
            "e1": e1,
            "e2": e2,
            "e0_from_light_squared": e0_ls,
            "bare_two_loop_fit_crosscheck": [e0_fit, e1_fit],
            "schemes": {},
        }
        for scheme, Pl, ws, key in (
            ("bare", Pls, w, "cdr_bare"),
            ("renormalized", Plr, wren, "cdr_renormalized"),
            ("hard", Plr, wren, "cdr_renormalized"),
        ):
            X = lmul(lconj(Pl), Y_cdr(ws), 0)
            X = {pp: X.get(pp, 0j) for pp in (-4, -3, -2, -1, 0)}
            tl = two[key]
            tot = {pp: tl.get(pp, 0j) + X[pp] for pp in X}
            cdr_rows[ev]["schemes"][scheme] = {
                "two_loop_2B_M2lh": {str(pp): [tl.get(pp, 0j).real, tl.get(pp, 0j).imag] for pp in X},
                "one_loop_cross_2L_H": {str(pp): [v.real, v.imag] for pp, v in X.items()},
                "total": {str(pp): [v.real, v.imag] for pp, v in tot.items()},
            }
            hv_error = results["results"][ev + "/qqbar"]["schemes"][scheme]["cross_error"][
                "conditional_absolute_sum"
            ]
            extra_error = (
                mixed.errors.quark_cdr_extra(qh, lq["light"], Pl, (e0, e1, e2), X)
                if scheme == "bare"
                else {}
            )
            cross_err = {pp: hv_error[str(pp)] + extra_error.get(pp, 0.0) for pp in X}
            tl_err = {
                pp: two["errors"][key].get(pp, 0.0) + mixed.errors.copy_roundoff(tl.get(pp, 0j)) for pp in X
            }
            cdr_rows[ev]["schemes"][scheme]["conditional_abs_error"] = {
                "cross": cross_err,
                "two_loop": tl_err,
                "sum": {pp: cross_err[pp] + tl_err[pp] + mixed.errors.copy_roundoff(tot[pp]) for pp in X},
            }
        # hard = renormalized must hold in CDR too; renormalized poles vanish
        xr = cdr_rows[ev]["schemes"]["renormalized"]["total"]
        R.add(
            f"{ev} qq CDR renormalized total poles vanish (rel c^2 SumB)",
            max(abs(xr[str(pp)][0]) for pp in (-4, -3, -2, -1)) / scale_qq,
            1e-12,
        )
        hv_fin = res_series(results, f"{ev}/qqbar", "hard", "total")[0].real
        cdr_fin = xr["0"][0]
        cdr_rows[ev]["hard_finite_cdr_minus_hv"] = cdr_fin - hv_fin
        # All qq hard amplitudes of this monomial are finite, so the CDR-HV difference is O(eps).
        R.add(
            f"{ev} qq: hard finite total CDR = HV (finite hard amplitudes; rel c^2 SumB)",
            abs(cdr_fin - hv_fin) / scale_qq,
            1e-11,
        )
        xc = cdr_rows[ev]["schemes"]["hard"]["one_loop_cross_2L_H"]["0"][0]
        xh = res_series(results, f"{ev}/qqbar", "hard", "one_loop_cross_2L_H")[0].real
        R.add(f"{ev} qq: hard finite cross term CDR = HV (rel c^2 SumB)", abs(xc - xh) / scale_qq, 1e-11)

        # F. gg: L_h(eps) = w_c(eps) C_h with w_c from the light_squared native weights
        ls_gg = ls["gg"]
        wc = {
            pp: complex(v["re"], v["im"])
            for pp, v in zip(range(-1, 3), ls_gg["one_loop_light_bare"]["commutator"])
        }
        wb = {
            pp: complex(v["re"], v["im"])
            for pp, v in zip(range(-1, 3), ls_gg["one_loop_light_bare"]["born"])
        }
        lg = light["channels"]["gg"]
        pw = lg["light"]["epsilon_powers"]
        hg = heavy["gg"]
        worst_fact, worst_col = 0.0, 0.0
        Yc = {}
        gg_tensors = gg_colour_tensors()
        for h, hh in zip(
            mixed.helicities(lg["helicities"], "helicities"),
            mixed.helicities(hg["helicities"], "helicity"),
            strict=True,
        ):
            assert tuple(h["helicities"]) == tuple(hh["helicity"])
            Lser = {pw[k]: [complex(*c) for c in order] for k, order in enumerate(h["light_bare"])}
            ch = Lser[0][0] / wc[0] if abs(wc[0]) else 0j  # commutator coefficient C_h of (T^aT^b - T^bT^a)
            for pp, vec in Lser.items():
                pred = [wc.get(pp, 0j) * ch, -wc.get(pp, 0j) * ch, 0j]
                worst_fact = max(
                    worst_fact,
                    max(abs(a - b) for a, b in zip(vec, pred)) / (abs(wc[0]) * max(abs(ch), 1e-30))
                    if abs(ch)
                    else max(abs(a) for a in vec),
                )
            worst_col = max(worst_col, abs(wb.get(0, 0j)))
            # explicit SU(3) contraction of the commutator with the heavy colour vector
            Hser = [rec(col) for col in hh["M1_ordered"]]
            for pp in set().union(*[set(x) for x in Hser]):
                hv = [x.get(pp, 0j) for x in Hser]
                acc = 0j
                for (a, b), m in gg_tensors[0].items():
                    mT = gg_tensors[1][a, b]
                    d_ = gg_tensors[2][a, b]
                    for k in range(3):
                        for l in range(3):
                            left = (m[k][l] - mT[k][l]) * ch
                            right = hv[0] * m[k][l] + hv[1] * mT[k][l] + hv[2] * d_[k][l]
                            acc += left.conjugate() * right
                Yc[pp] = Yc.get(pp, 0j) + 2 * acc
        R.add(
            f"{ev} gg: exporter M1_l = w_c(eps) C_h [T^a,T^b] with native light_squared weight (all orders)",
            worst_fact,
            1e-10,
        )
        R.add(f"{ev} gg: native light weight has no Born component at eps^0 (bare)", worst_col, 1e-30)
        for scheme, wl in (("bare", wc), ("hard", wc), ("renormalized", None)):
            if scheme == "renormalized":
                # L_ren = L_bare + (c/eps) M0  ->  2Re<L_ren|H> = cross_bare + (c/eps) 2Re<M0|H>
                Vh = rec(hg["spin_colour_sum"]["one_loop_heavy_interference"])
                X = ladd(lmul(lconj(wc), Yc, 0), {pp - 1: C * v for pp, v in Vh.items()})
            else:
                X = lmul(lconj(wl), Yc, 0)
            prim = res_series(results, f"{ev}/gg", scheme, "one_loop_cross_2L_H")
            born_g = lg["born_spin_colour_sum"]
            R.add(
                f"{ev} gg {scheme}: native-weight x explicit-SU(3) route vs colour-vector route (rel c^2 SumB)",
                max_rel(X, prim, C * C * born_g, real_only=False),
                1e-10,
            )

        # G. gg heavy one-loop: released vectors vs released spin sums, the mu^2 = 1 replay and the
        #    separate double-heavy module
        Vg = rec(hg["spin_colour_sum"]["one_loop_heavy_interference"])
        Vvec = {}
        for h, hh in zip(
            mixed.helicities(lg["helicities"], "helicities"),
            mixed.helicities(hg["helicities"], "helicity"),
            strict=True,
        ):
            B = [complex(*c) for c in h["born"]]
            Hs = [rec(col) for col in hh["M1_ordered"]]
            for pp in (0, 1):
                hv = [x.get(pp, 0j) for x in Hs]
                Vvec[pp] = Vvec.get(pp, 0j) + 2 * ordered_sum(
                    B[i].conjugate() * G["gg"][i][j] * hv[j] for i in range(3) for j in range(3)
                )
        R.add(
            f"{ev} gg: sum_h 2<M0|M1_h> from released vectors vs released spin sum, eps^0 and eps^1 (rel)",
            max(abs(Vvec[k] - Vg[k]) / abs(Vg[k]) for k in (0, 1)),
            1e-11,
        )
        if ev == "archived":
            # heavy one-loop interference carries no n_l: the five-flavour entry is not divided by 5
            alt = {p_["point"]: p_ for p_ in docs["two_loop_gg"]["points"]}["archived"][
                "alternate_renormalization_scale"
            ]["five_flavour_spin_sum"]
            f1 = complex(alt["heavy_one_loop_epsilon_one"]["re"], alt["heavy_one_loop_epsilon_one"]["im"])
            f0 = complex(alt["heavy_one_loop_finite"]["re"], alt["heavy_one_loop_finite"]["im"])
            R.add(
                "archived gg: exact (mu^2)^eps rescaling of 2<M0|M1_h> vs released mu^2 = 1 GeV^2 replay (rel)",
                max(abs(Vg[0] - f0) / abs(f0), abs(Vg[1] - f1) / abs(f1)),
                1e-11,
            )
        snap = mixed.helicities(mixed.fixed_event(docs, ev)["gg"]["helicities"], "helicity")
        worst = 0.0
        for a, b in zip(mixed.helicities(hg["helicities"], "helicity"), snap, strict=True):
            for col_a, col_b in zip(a["M1_ordered"], b["M1_ordered"]):
                ra, rb = rec(col_a), rec(col_b)
                for pp in (0, 1):
                    worst = max(worst, abs(ra.get(pp, 0j) - rb.get(pp, 0j)))
        sc_amp = math.sqrt(lg["born_spin_colour_sum"]) * C
        R.add(
            f"{ev} gg: released M1_h (mixed module) vs double-heavy module vectors, eps^0..eps^1 (abs / c sqrt(SumB))",
            worst / sc_amp,
            1e-9,
        )
        scal[(ev, "gg")] = {"Vh": Vg, "wc": wc, "Yc": Yc}

        gluon_cdr[ev], cdr_checks = cdr.gluon_rows(docs, results, ev, C)
        for name, residual in cdr_checks.items():
            R.add(f"{ev} gg CDR: {name} (absolute, native GeV^-2)", residual, 1e-14)
        # H. scheme identities on the totals
        for ch_ in ("qqbar", "gg"):
            born_c = light["channels"][ch_]["born_spin_colour_sum"]
            sc2 = C * C * born_c
            Dr = res_series(results, f"{ev}/{ch_}", "renormalized", "total")
            Dh = res_series(results, f"{ev}/{ch_}", "hard", "total")
            Db = res_series(results, f"{ev}/{ch_}", "bare", "total")
            R.add(
                f"{ev} {ch_}: hard total poles vanish (rel c^2 SumB)",
                max(abs(Dh[p_].real) for p_ in (-4, -3, -2, -1)) / sc2,
                1e-12,
            )
            if ch_ == "qqbar":
                R.add(
                    f"{ev} qq: renormalized total poles vanish",
                    max(abs(Dr[p_].real) for p_ in (-4, -3, -2, -1)) / sc2,
                    1e-12,
                )
                R.add(f"{ev} qq: hard = renormalized (Z1[n_l]=Z1[n_h]=Z2[lh]=0)", max_rel(Dr, Dh, sc2), 0.0)
                # bare leading pole: 2 orderings x 2 (P_l P_h) + |.|^2 cross: 2c^2 SumB (cross) + 4c^2 SumB (2-loop)
                R.add(f"{ev} qq: bare eps^-2 total = 6 c^2 SumB", abs(Db[-2].real - 6 * sc2) / sc2, 1e-12)
            else:
                Vh = scal[(ev, "gg")]["Vh"]
                # D_ren - D_hard = (2c/eps) 2Re<M0|H>  (UV z M0 in L, and -Z1 M1_h in H2, minus Z1 M0 in H1)
                pred = {p_: Dh.get(p_, 0j) + 2 * C * Vh.get(p_ + 1, 0j) for p_ in (-4, -3, -2, -1, 0)}
                R.add(
                    f"{ev} gg: D_ren - D_hard = (2c/eps) 2Re<M0|M1_h> (rel c^2 SumB)",
                    max_rel(pred, Dr, sc2),
                    1e-10,
                )
                Xb = res_series(results, f"{ev}/gg", "bare", "one_loop_cross_2L_H")
                Xh = res_series(results, f"{ev}/gg", "hard", "one_loop_cross_2L_H")
                R.add(
                    f"{ev} gg: hard cross = bare cross (L_hard = L_bare, M1_h finite)",
                    max_rel(Xb, Xh, sc2),
                    0.0,
                )
                R.add(
                    f"{ev} gg: bare cross poles vanish",
                    max(abs(Xb[p_].real) for p_ in (-4, -3, -2, -1)) / sc2,
                    0.0,
                )

    # M. routes that use released inputs only ------------------------------------
    import csv

    root = mixed.ROOT
    for ev in ("archived", "authors"):
        light, heavy = event_inputs(docs, ev)
        km = light["kinematics"]
        mu2, mt = km["mu_squared"], km["top_mass"]
        Pls = scal[(ev, "qqbar")]["Pls"]
        Rs = ladd(Pls, {-1: C})
        zh_exact = heavy_counterterm(mu2 / mt**2)
        snap_zh = rec(heavy["qqbar"]["uv_z_h"])
        R.add(
            f"{ev} qq: exact decoupling counterterm z_h vs native (abs/c)",
            max(abs(zh_exact.get(pp, 0j) - v) for pp, v in snap_zh.items()) / C,
            1e-12,
        )
        two = mixed.two_loop_inputs(docs["two_loop_qq"], docs["two_loop_gg"])[(ev, "qqbar")]
        O0 = 2 * light["channels"]["qqbar"]["born_spin_colour_sum"]
        Xd = ladd(two["renormalized"], lscale(two["bare"], -1), lscale(lmul(Rs, zh_exact, 2), -2 * O0))
        Y = {pp + 1: v / (2 * C) for pp, v in Xd.items()}  # 2<M0|M1_h>, bare, from released data only
        Yr = ladd(Y, lscale(zh_exact, O0))
        Ysnap = rec(heavy["qqbar"]["spin_colour_sum"]["one_loop_heavy_interference_bare"])
        R.add(
            f"{ev} qq: 2<M0|M1_h> recovered from released two-loop UV map vs double-heavy vectors, eps^-1..eps^1 (rel)",
            max(abs(Y.get(pp, 0j) - Ysnap[pp]) for pp in (-1, 0, 1)) / max(abs(v) for v in Ysnap.values()),
            1e-10,
        )
        sc = C * C * light["channels"]["qqbar"]["born_spin_colour_sum"]
        for scheme, Pl, YY in (("bare", Pls, Y), ("renormalized", Rs, Yr), ("hard", Rs, Yr)):
            X = lmul(lconj(Pl), YY, 0)
            prim = res_series(results, f"{ev}/qqbar", scheme, "one_loop_cross_2L_H")
            R.add(
                f"{ev} qq {scheme}: released-only route (exact P_l x two-loop-derived 2<M0|M1_h>) vs primary (rel c^2 SumB)",
                max_rel(X, prim, sc, real_only=False),
                1e-9,
            )
    # MadLoop qq heavy (released oracle) at the archived event: renormalized = hard cross term
    with open(os.path.join(root, "benchmarks/oracle/qq_heavy.csv")) as stream:
        rows = [r for r in csv.DictReader(stream) if r["point"] == "archived" and r["helicity"] == "sum"]
    r = rows[0]
    Yml = {
        pp: complex(float(r[f"heavy_ren_re_eps_{t}"]), float(r[f"heavy_ren_im_eps_{t}"]))
        for pp, t in ((-2, "m2"), (-1, "m1"), (0, "0"))
    }
    Rs = ladd(scal[("archived", "qqbar")]["Pls"], {-1: C})
    X = lmul(lconj(Rs), Yml, 0)
    prim = res_series(results, "archived/qqbar", "renormalized", "one_loop_cross_2L_H")
    light, _ = event_inputs(docs, "archived")
    R.add(
        "archived qq renormalized/hard eps^0: exact P_l x MadLoop heavy (qq_heavy.csv) vs primary (rel c^2 SumB)",
        abs(X[0] - prim[0]) / (C * C * light["channels"]["qqbar"]["born_spin_colour_sum"]),
        1e-8,
    )
    # MadLoop gg colour projections: open-H + closed antisymmetric = Born interference with the [T^a,T^b] part
    with open(os.path.join(root, "benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv")) as stream:
        cols = list(csv.DictReader(stream))
    released_h = docs["gg_heavy_released"]
    for ev in ("archived", "authors"):
        light, heavy = event_inputs(docs, ev)
        lg = light["channels"]["gg"]
        nat = {
            tuple(h["helicities"]): h
            for h in [p_ for p_ in released_h if p_["point"] == ev][0]["helicities"]
        }
        # The physical external open-H measurement and light open-H amplitude
        # determine W_h/W_l because both multiply the same transverse current J_c.
        ext_sum = next(r for r in cols if r["point"] == ev and r["helicity"] == "sum")
        mad_open = complex(float(ext_sum["finite_open_higgs_re"]), float(ext_sum["finite_open_higgs_im"]))
        B_L = 0j
        zero = lg["light"]["epsilon_powers"].index(0)
        for h in lg["helicities"]:
            b = [complex(*v) for v in h["born"]]
            l = [complex(*v) for v in h["light_bare"][zero]]
            B_L += 2 * ordered_sum(
                b[i].conjugate() * G["gg"][i][j] * l[j] for i in range(3) for j in range(3)
            )
        open_values = next(p for p in docs["two_loop_gg"]["points"] if p["point"] == ev)[
            "one_loop_CDR_minus_HV_external_spin_ingredients"
        ]
        light_extra = complex(open_values["light"]["re"], open_values["light"]["im"])
        open_extra = complex(open_values["open_higgs_heavy"]["re"], open_values["open_higgs_heavy"]["im"])
        R.add(
            f"{ev} gg CDR: open-H extra from external finite MadLoop heavy/light ratio times light extra (relative)",
            abs(mad_open / B_L * light_extra - open_extra) / abs(open_extra),
            1e-8,
        )
        csv_rows = {x["helicity"]: x for x in cols if x["point"] == ev and x["helicity"] != "sum"}
        total, matched = 0j, 0
        for h in lg["helicities"]:
            key = tuple(h["helicities"])
            ref = nat[key]["heavy_one_loop_finite"]["interference"]
            v = complex(ref["re"], ref["im"])
            label = "".join("+" if a == 1 else "-" for a in key)
            x = csv_rows[label]
            reference = complex(float(x["finite_all_closed_top_re"]), float(x["finite_all_closed_top_im"]))
            matched += abs(reference - v) <= 1e-8 * abs(v)
            IK = complex(
                float(x["finite_open_higgs_re"]) + float(x["finite_closed_antisymmetric_re"]),
                float(x["finite_open_higgs_im"]) + float(x["finite_closed_antisymmetric_im"]),
            )
            B = [complex(*c) for c in h["born"]]
            l0 = complex(*h["light_bare"][lg["light"]["epsilon_powers"].index(0)][0])
            bk = (B[0] - B[1]) / 2
            if abs(bk) == 0:
                continue
            rho = l0 / bk
            total += rho.conjugate() * IK
        prim = res_series(results, f"{ev}/gg", "bare", "one_loop_cross_2L_H")[0]
        R.flag(
            f"{ev} gg: all 16 helicity labels match the phase-free heavy interference in MadLoop",
            matched == 16,
            f"matched {matched}",
        )
        R.add(
            f"{ev} gg bare/hard eps^0: released L/M0_K ratio x MadLoop [T^a,T^b] projection vs primary (rel c^2 SumB)",
            abs(total - prim) / (C * C * lg["born_spin_colour_sum"]),
            1e-7,
        )

    # I. finite-regulator control: evaluate truncated amplitudes at real eps and refit
    worst = 0.0
    for ev in ("archived", "authors"):
        light, heavy = event_inputs(docs, ev)
        for ch in ("qqbar", "gg"):
            Lrows = mixed.light_vectors(light, ch, "light_bare")
            Hrows = mixed.heavy_vectors(heavy, ch, "bare")
            gram = [[G[ch][i][j].real for j in range(len(G[ch]))] for i in range(len(G[ch]))]
            deg = 8
            xs = [0.03 * (k + 1) * (-1) ** k for k in range(deg + 1)]
            ys = []
            for e in xs:
                tot = 0j
                for (_, lv), (_, hv) in zip(Lrows, Hrows):
                    lval = [ordered_sum(v * e**p for p, v in s.items()) for s in lv]
                    hval = [ordered_sum(v * e**p for p, v in s.items()) for s in hv]
                    for i in range(len(lval)):
                        for j in range(len(hval)):
                            tot += lval[i].conjugate() * gram[i][j] * hval[j]
                ys.append(2 * tot * e**2)
            coef = solve_vandermonde(xs, ys)
            prim = res_series(results, f"{ev}/{ch}", "bare", "one_loop_cross_2L_H")
            born_c = light["channels"][ch]["born_spin_colour_sum"]
            for p_ in (-2, -1, 0):
                worst = max(worst, abs(coef[p_ + 2] - prim[p_]) / (C * C * born_c))
    R.add(
        "finite-regulator: 2Re sum conj(L(eps)) G H(eps) at 9 real eps, Vandermonde refit vs convolution (bare, both events/channels)",
        worst,
        1e-7,
    )

    # J. flavour polynomial: |G + n_l L + n_h H|^2 at several (n_l, n_h); extract coefficients
    worst_lh, worst_ll, worst_hh = 0.0, 0.0, 0.0
    poly_ident = 0.0
    lsum = {(r["event"], r["channel"], r["scheme"]): r for r in docs["light_squared_summary"]["rows"]}
    for ev in ("archived", "authors"):
        light, heavy = event_inputs(docs, ev)
        for ch in ("qqbar", "gg"):
            lc = light["channels"][ch]
            pw = lc["epsilon_powers"]
            nl_full = lc["n_light_in_full_amplitude"]
            Lrows = mixed.light_vectors(light, ch, "light_bare")
            Hrows = mixed.heavy_vectors(heavy, ch, "bare")
            full = []
            for h in mixed.helicities(lc["helicities"], "helicities"):
                full.append(
                    [
                        mixed.series_from_pairs([o[c] for o in h["bare"]], pw)
                        for c in range(len(lc["colour_basis"]))
                    ]
                )
            gram = mixed.GRAM[ch]
            # rest = full - n_l L - n_h H at the physical n_l = 5, n_h = 1 (gluonic + open-line massive)
            Grows = []
            for f, (hl, lv), (_, hv) in zip(full, Lrows, Hrows):
                Grows.append(
                    (
                        hl,
                        [mixed.add(mixed.add(fi, li, -nl_full), hi, -1.0) for fi, li, hi in zip(f, lv, hv)],
                    )
                )

            def S(nl, nh):
                rows = [
                    (hl, [mixed.add(mixed.add(g, l, nl), h, nh) for g, l, h in zip(gv, lv, hv)])
                    for (hl, gv), (_, lv), (_, hv) in zip(Grows, Lrows, Hrows)
                ]
                tot, _ = mixed.spin_colour_cross(rows, rows, gram, 0)
                return tot

            grid = [(a, b) for a in (0, 1, 2, 5) for b in (0, 1, 3)]
            vals = {g: S(*g) for g in grid}
            # exact bilinear: S = s00 + a sl + b sh + a^2 sll + b^2 shh + a b slh
            for p_ in (-2, -1, 0):
                A = [[1, a, b, a * a, b * b, a * b] for a, b in grid]
                y = [vals[g].get(p_, 0j).real for g in grid]
                sol = least_squares(A, y)
                prim = res_series(results, f"{ev}/{ch}", "bare", "one_loop_cross_2L_H")[p_].real
                sc = C * C * lc["born_spin_colour_sum"]
                worst_lh = max(worst_lh, abs(sol[5] - prim) / sc)
                # n_l^2 coefficient vs released light_squared |M1|^2 (HV bare)
                key = ("archived_500gev" if ev == "archived" else "authors_1tev", ch, "bare")
                rel_ll = lsum[key]["one_loop_squared_hv"][p_ + 4]
                worst_ll = max(worst_ll, abs(sol[3] - rel_ll) / sc)
                # n_h^2 coefficient vs released double_heavy |M1_h|^2 (bare)
                dh = docs["heavy_totals"]["events"][ev][ch]["spin_colour_sum"]["bare"]["square_M1"][
                    str(p_)
                ][0]
                worst_hh = max(worst_hh, abs(sol[4] - dh) / sc)
                # polarization identity with released squares: |L+H|^2 - |L|^2 - |H|^2
                LpH = [
                    (hl, [mixed.add(l, h) for l, h in zip(lv, hv)])
                    for (hl, lv), (_, hv) in zip(Lrows, Hrows)
                ]
                s_lh, _ = mixed.spin_colour_cross(LpH, LpH, gram, 0)
                poly_ident = max(poly_ident, abs(s_lh.get(p_, 0j).real - rel_ll - dh - prim) / sc)
    R.add(
        "flavour polynomial: n_l n_h coefficient from 12 (n_l,n_h) points vs cross term (rel c^2 SumB)",
        worst_lh,
        1e-9,
    )
    R.add("flavour polynomial: n_l^2 coefficient vs released light_squared |M1_l|^2", worst_ll, 1e-9)
    R.add("flavour polynomial: n_h^2 coefficient vs double-heavy |M1_h|^2", worst_hh, 1e-8)
    R.add(
        "polarization identity: |L+H|^2 - released |L|^2 - double-heavy |H|^2 = 2Re<L|H>", poly_ident, 1e-8
    )

    # K. scale control at the archived kinematics: gg at mu = m_t from exact bare rescaling
    light, heavy = event_inputs(docs, "archived")
    mt = light["kinematics"]["top_mass"]
    ell = math.log(mt * mt / light["kinematics"]["mu_squared"])
    Vh = scal[("archived", "gg")]["Vh"]
    wc = scal[("archived", "gg")]["wc"]
    Yc = scal[("archived", "gg")]["Yc"]
    rs = {k: ell**k / math.factorial(k) for k in range(5)}  # exp(eps ell)
    wc_mt = lmul(wc, rs, 3)
    Yc_mt = lmul(Yc, rs, 3)
    Vh_mt = lmul(Vh, rs, 3)
    X_b_mt = lmul(lconj(wc_mt), Yc_mt, 0)
    X_r_mt = ladd(X_b_mt, {pp - 1: C * v for pp, v in Vh_mt.items()})
    two = mixed.two_loop_inputs(docs["two_loop_qq"], docs["two_loop_gg"])
    tl_mt = two[("archived_mu_mt", "gg")]
    tl_1 = two[("archived", "gg")]
    X_h_1 = res_series(results, "archived/gg", "hard", "one_loop_cross_2L_H")
    Dh_mt = tl_mt["hard"][0].real + X_b_mt[0].real
    Dh_1 = tl_1["hard"][0].real + X_h_1[0].real
    sc = C * C * light["channels"]["gg"]["born_spin_colour_sum"]
    # Scheme maps: H2[lh] = mu^{4eps} M2~ + (c/eps) mu^{2eps} M1_h ; finite slope in ln mu^2 = -c V_h0
    R.add(
        "scale: gg hard total(m_t) - hard total(1 GeV) = -c 2Re<M0|M1_h>_0 ln(m_t^2/1 GeV^2) (two-loop from native, cross rescaled; rel c^2 SumB)",
        abs((Dh_mt - Dh_1) - (-C * Vh[0].real * ell)) / sc,
        1e-8,
    )
    R.add(
        "scale: gg hard cross term is mu independent (rel)", abs(X_b_mt[0].real - X_h_1[0].real) / sc, 1e-12
    )
    Dr_mt = tl_mt["renormalized"][0].real + X_r_mt[0].real
    Dr_1 = res_series(results, "archived/gg", "renormalized", "total")[0].real
    R.add(
        "scale: gg renormalized total slope = +c 2Re<M0|M1_h>_0 per ln mu^2 (rel c^2 SumB)",
        abs((Dr_mt - Dr_1) - (C * Vh[0].real * ell)) / sc,
        1e-8,
    )
    R.add(
        "scale: gg renormalized single pole total = 2c 2Re<M0|M1_h>_0 at both scales (rel)",
        max(
            abs(tl_mt["renormalized"][-1].real + X_r_mt[-1].real - 2 * C * Vh[0].real),
            abs(res_series(results, "archived/gg", "renormalized", "total")[-1].real - 2 * C * Vh[0].real),
        )
        / sc,
        1e-10,
    )
    extra_scale = {
        "event": "archived 500 GeV kinematics at mu = m_t = 173.3 GeV (gg only; two-loop native at this scale, cross from exact bare rescaling)",
        "gg": {
            "bare": {
                "two_loop": [tl_mt["bare"][-1].real, tl_mt["bare"][0].real],
                "cross": [X_b_mt.get(-1, 0j).real, X_b_mt[0].real],
            },
            "renormalized": {
                "two_loop": [tl_mt["renormalized"][-1].real, tl_mt["renormalized"][0].real],
                "cross": [X_r_mt[-1].real, X_r_mt[0].real],
            },
            "hard": {"two_loop": [0.0, tl_mt["hard"][0].real], "cross": [0.0, X_b_mt[0].real]},
            "powers": [-1, 0],
        },
    }
    for k in ("bare", "renormalized", "hard"):
        r = extra_scale["gg"][k]
        r["total"] = [a + b for a, b in zip(r["two_loop"], r["cross"])]

    summary = {
        "checks": R.rows,
        "all_pass": R.ok,
        "qq_cdr": cdr_rows,
        "gg_cdr": gluon_cdr,
        "extra_scale": extra_scale,
        "reconstructed_qq_scale": quark_scale,
    }
    if out_json:
        with open(out_json, "w") as f:
            json.dump(summary, f, indent=1, sort_keys=True)
            f.write("\n")
    if cdr_out:
        with open(cdr_out, "w") as f:
            json.dump(
                {
                    "schema": "pp_tth.mixed_light_heavy_double_virtual.cdr/2",
                    "scope": "both channels through eps^0; only real parts are physical",
                    "qqbar_method": "independent Dirac traces for the evanescent Born, metric and momentum overlaps",
                    "gg_method": "finite bare and hard cross limits; UV cross finite adds c times the three-class Born-heavy extra spin",
                    "unavailable": "The gg CDR eps^1 bare/hard cross needs the evanescent J_c-heavy overlap. Its UV cross also needs the eps^2 CDR-HV Born-heavy shift. The HV projection is available through eps^2. The mixed two-loop gg input ends at eps^0.",
                    "epsilon_powers": [-4, -3, -2, -1, 0],
                    "qqbar": cdr_rows,
                    "gg": gluon_cdr,
                },
                f,
                indent=1,
                sort_keys=True,
            )
            f.write("\n")
    summary["seconds"] = time.perf_counter() - t0
    return R, summary


def solve(A, y):
    n = len(A)
    M = [list(map(complex, row)) + [complex(v)] for row, v in zip(A, y)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def solve_vandermonde(xs, ys):
    return solve([[x**k for k in range(len(xs))] for x in xs], ys)


def least_squares(A, y):
    n = len(A[0])
    AtA = [[ordered_sum(r[i] * r[j] for r in A) for j in range(n)] for i in range(n)]
    Aty = [ordered_sum(r[i] * v for r, v in zip(A, y)) for i in range(n)]
    return [v.real for v in solve(AtA, Aty)]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "fixtures", "results.json"))
    ap.add_argument("--json", default=None, help="write the check report here")
    ap.add_argument("--cdr", default=None, help="write the quark and gluon CDR tables here")
    a = ap.parse_args(argv)
    R, summary = run(a.results, a.json, a.cdr)
    for r in R.rows:
        v = "" if r["value"] is None else f"{r['value']:.3e}"
        t = "" if r["tolerance"] is None else f"<= {r['tolerance']:.0e}"
        print(f"{'PASS' if r['pass'] else 'FAIL'}  {v:>10s} {t:>9s}  {r['check']}")
    n = len(R.rows)
    print(f"{ordered_sum(r['pass'] for r in R.rows)}/{n} checks pass in {summary['seconds']:.2f} s")
    return 0 if R.ok else 1


if __name__ == "__main__":
    sys.exit(main())
