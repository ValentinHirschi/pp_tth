"""External anchors (checks only; nothing here feeds the released numbers) for gates 2, 3 and 6.

 1. Public C_F T_F six (benchmarks/two-loop-abelian-vector-current.json, 8 points): its 'bare' series is
    reproduced by raw x e^{+2 gE eps} (the exp measure) and NOT by raw or raw x e^{-2 gE eps}; both
    directions are tested from the series (published x e^{-2 gE eps} = raw).
 2. Native RustRed reduction (reduction/fixtures/two-loop-abelian-current.json): the transverse C_F T_F
    functions over Q(d) and the Ward (p p) rows equal ours exactly (ratio 1 and -1, as rational functions).
 3. Renormalisation (MS-bar, Q^2 = mu^2 Euclidean, a = alpha_s/(4 pi), exp measure):
        1 - Pi_R = Z3 [1 - Pi_B(a_B, alpha_B)],  a_B = Z_a a,  Z_a = 1 - beta0/eps a,  1 - alpha_B = Z3 (1 - alpha)
    with the n_f two-loop bare result of this package and the one-loop Pi_1 (n_f part derived from the public
    analytic.py quark bubble, C_A part from RUVV gluonB.h; its alpha^0 part is cross-checked exactly against
    analytic.py's Feynman-gauge gluon + ghost bubbles).  Checks: Z3^(2) is a pure alpha-polynomial pole
    (locality), single poles -2 C_F T_F n_f and -5/2 C_A T_F n_f (Larin-Vermaseren gamma3), double pole
    C_A T_F (5/3 - 2/3 alpha), finite parts vs RUVV resMSbar.h and Davydychev-Osland-Tarasov eq. (Jren)
    at every power of alpha.  Omitting the gauge-parameter running breaks the alpha^0 finite part (shown).
"""
import math
import sys
from decimal import Decimal
from fractions import Fraction as Fr

import common as K
import exact as X
import integrals as I
from derive import G10_SIG, euclid_series, rat_of, sig_dict
from exact import RatE, ZPoly, ZSeries

HI = 2


def rj(j):
    return RatE(tuple(Fr(x) for x in j["num_eps_low_first"]), tuple(Fr(x) for x in j["den_eps_low_first"]))


def forms_totals():
    fo = K.load_json(K.HERE / "forms.json")
    out = {}
    for tag in ("CF_TF", "CA_TF"):
        for a, v in fo["colour_totals_per_side"][tag]["Pi_T"].items():
            out[(tag, int(a.split("^")[1]))] = (rj(v["c_P"]), rj(v["c_U"]))
    return fo, out


def gamma_series(coefs_by_order, measure_shift, hi):
    """multiply a ZSeries by e^{c gE eps}"""
    e = X.exp_series(ZSeries({1: ZPoly.sym("gE") * measure_shift}, hi + 6), hi + 6)
    return ZSeries((coefs_by_order * e).c, hi)


# ------------------------------------------------------------------------------------------- 1
def published_six(tot):
    ctx = X.constants(70)
    pub = K.load_json(K.ABELIAN_CURRENT)
    cP, cU = tot[("CF_TF", 0)]
    raw = euclid_series(cP, cU, HI, "raw")
    variants = {"raw x e^{+2 gE eps} (exp)": gamma_series(raw, 2, HI), "raw": raw,
                "raw x e^{-2 gE eps}": gamma_series(raw, -2, HI)}
    rows = []
    worst = {k: 0.0 for k in variants}
    for p in pub["points"]:
        if p["mu_squared"] == 1.0:
            L = math.log(p["s_over_mt_squared"] * 173.3 ** 2)
            sdef = "s = s_over_mt_squared x 173.3^2 GeV^2, mu^2 = 1 GeV^2"
        else:
            L = math.log(p["s_over_mt_squared"] / p["mu_squared"])
            sdef = "s/mu^2 = s_over_mt_squared/mu_squared (both in m_t^2 units)"
        a = complex(-2 * L, 2 * math.pi)        # (mu^2/s)^{2 eps} e^{2 pi i eps}
        F = [complex(1)]
        for m in range(1, 8):
            F.append(F[-1] * a / m)
        for name, ser in variants.items():
            vals = {k: float(ser.coef(k).evaluate(ctx)) for k in range(-2, HI + 1)}
            pred = {}
            for n in range(-1, HI + 1):
                pred[n] = sum(vals[j] * F[n - j] for j in range(-2, n + 1))
            pubs = {n: complex(p["stripped_form_factor"][n + 4]["re"], p["stripped_form_factor"][n + 4]["im"]) for n in range(-1, HI + 1)}
            rel = max(abs(pred[n] - pubs[n]) / abs(pubs[n]) for n in range(-1, HI + 1))
            worst[name] = max(worst[name], rel)
            rows.append({"point": p["point"], "variant": name, "max_rel_dev_eps-1..2": rel, "s_definition": sdef})
    # reverse direction: published x e^{-2 gE eps} reproduces raw at the archived point
    return {"source": "benchmarks/two-loop-abelian-vector-current.json stripped_form_factor (per unit C_F T_F, mu^2 = 1 or s/mu^2 = 4)",
            "worst_rel_by_variant": worst, "rows": rows,
            "verdict": "bare fields are in the exp measure (raw x e^{+2 gE eps}); raw and raw x e^{-2 gE eps} disagree",
            "pass": worst["raw x e^{+2 gE eps} (exp)"] < 1e-13 and worst["raw"] > 1e-3 and worst["raw x e^{-2 gE eps}"] > 1e-3}


def published_reverse(tot):
    """series identity: published(exp) x e^{-2 gE eps} = raw, exactly as Laurent series of our exact forms"""
    cP, cU = tot[("CF_TF", 0)]
    raw = euclid_series(cP, cU, HI, "raw")
    exp_ = euclid_series(cP, cU, HI, "exp")
    back = gamma_series(exp_, -2, HI)
    ok = all(back.coef(k) == raw.coef(k) for k in range(-2, HI + 1))
    # sign test: e^{+2 gE eps} removes gE from the exp series; e^{-2 gE eps} doubles it
    ok2 = all(all(m[0] == 0 for m in exp_.coef(k).t) for k in range(-2, HI + 1))
    wrong = gamma_series(raw, -2, HI)
    ok3 = any(any(m[0] != 0 for m in wrong.coef(k).t) for k in range(-1, HI + 1))
    return {"exp x e^{-2 gE eps} == raw exactly": ok, "exp series free of gE": ok2, "raw x e^{-2 gE eps} contains gE": ok3,
            "pass": ok and ok2 and ok3}


# ------------------------------------------------------------------------------------------- 2
def native_rows(fo, tot):
    d = K.load_json(K.NATIVE_ROWS)

    def fD(name):
        f = [x for x in d["functions"] if x["name"] == name][0]
        n = X.poly_from_D(tuple(Fr(x) for x in f["numerator_low_degree_first"]))
        dd = X.poly_from_D(tuple(Fr(x) for x in f["denominator_low_degree_first"]))
        return RatE(n) / RatE(dd)
    cP, cU = tot[("CF_TF", 0)]
    rP = cP / fD("transverse_P")
    rU = cU / fD("transverse_S_over_s")
    g = fo["graphs"]
    LS = {n: rj(g[n]["K_L"]["alpha^0"]["c_U"]) * RatE.const(Fr(g[n]["phase_times_colour"]["x_CF_TF"])) for n in ("D091", "D093")}
    LP = {n: rj(g[n]["K_L"]["alpha^0"]["c_P"]) for n in ("D091", "D093")}
    w_self = LS["D091"] / fD("Ward_one_self_S_over_s")
    w_vert = LS["D093"] / fD("Ward_vertex_S_over_s")
    ok = rP == RatE.const(1) and rU == RatE.const(1) and w_self == RatE.const(-1) and w_vert == RatE.const(-1) \
        and LP["D091"].iszero() and LP["D093"].iszero()
    return {"source": "reduction/fixtures/two-loop-abelian-current.json (native signed RustRed reduction, basis P, S/s = I(1,0,0,1,1)/s = U)",
            "transverse_P ratio": repr(rP), "transverse_S_over_s ratio": repr(rU),
            "Ward one self (D091, C_F T_F) ratio": repr(w_self), "Ward vertex (D093, C_F T_F projection) ratio": repr(w_vert),
            "Ward vertex / one self (ours)": repr(LS["D093"] / LS["D091"]),
            "scope": "C_F T_F (Abelian) ranks only; the C_A T_F routes have no native rows",
            "pass": ok}


# ------------------------------------------------------------------------------------------- 3
def one_loop_series(hi):
    """Pi_1 per colour structure and alpha power, exp measure, Euclidean Q^2 = mu^2 = 1, P&S sign:
    n_f: derived from the quark bubble -T_F 2(D-2)/(D-1) B0 (benchmarks/qqbar-bridge-partners/analytic.py),
    C_A: -gluonB(a^1) of RUVV with xi = 1 - alpha (literature input; alpha^0 checked vs analytic.py)."""
    lit = K.load_json(K.HERE / "fixtures/literature.json")["RUVV_gluonB_nf_terms"]["a1"]
    D = X.DIM
    B = RatE.const(1) / X.EPS             # G-scheme bubble
    pi_q = RatE.const(-2) * (D - RatE.const(2)) / (D - RatE.const(1)) * B      # per T_F n_f
    pi_gl_gh = (RatE.const(6) * D - RatE.const(5) + RatE.const(1)) / (RatE.const(4) * (D - RatE.const(1))) * B   # per C_A, Feynman
    ruvv = {"nf": rat_of(lit["tf*nf"]), "ca0": rat_of(lit["ca"]), "ca1": rat_of(lit["xi*ca"]), "ca2": rat_of(lit["xi^2*ca"])}
    checks = {"n_f quark bubble == -gluonB tf*nf (G-scheme)": pi_q == -ruvv["nf"],
              "C_A alpha^0 (xi = 1): analytic.py gluon + ghost == -gluonB": pi_gl_gh == -(ruvv["ca0"] + ruvv["ca1"] + ruvv["ca2"])}
    # alpha form: xi = 1 - alpha: R0 + R1 (1 - a) + R2 (1 - a)^2
    ca = {0: -(ruvv["ca0"] + ruvv["ca1"] + ruvv["ca2"]), 1: -(-ruvv["ca1"] - RatE.const(2) * ruvv["ca2"]), 2: -ruvv["ca2"]}
    # G-scheme -> exp-measure Euclidean value: multiply by eps G_E(1,1) e^{gE eps}
    norm = I.B_NORM * X.EPS
    gser = X.rat_series(norm, hi + 4) * X.gamma_signature_series(sig_dict(I.SIG_B), hi + 6)
    e = X.exp_series(ZSeries({1: ZPoly.sym("gE")}, hi + 6), hi + 6)
    unit = ZSeries((gser * e).c, hi + 3)

    def ser(r):
        s = X.rat_series(r, hi + 3)
        return ZSeries((s * unit).c, hi)
    return {"nf": ser(pi_q), "ca": {a: ser(r) for a, r in ca.items()}}, checks


def series_add(*xs):
    out = ZSeries({}, min(x.hi for x in xs))
    for x in xs:
        out = out + x
    return out


def pole_part(s):
    return ZSeries({k: v for k, v in s.c.items() if k < 0}, s.hi)


def renormalisation(tot):
    hi = HI
    one, ch = one_loop_series(hi + 1)
    two = {key: euclid_series(cP, cU, hi, "exp") for key, (cP, cU) in tot.items()}
    beta_CA, beta_TF = Fr(11, 3), Fr(-4, 3)          # beta0 = 11/3 C_A - 4/3 T_F n_f
    za = {"CA": ZSeries({-1: ZPoly.const(-beta_CA)}, 5), "nf": ZSeries({-1: ZPoly.const(-beta_TF)}, 5)}
    # one-loop Z3 coefficients (pole parts of Pi_1)
    d1 = {"nf": pole_part(one["nf"]), "ca": {a: pole_part(s) for a, s in one["ca"].items()}}
    # alpha-polynomials as dicts power -> ZSeries
    res = {}
    for with_gauge_running in (True, False):
        out = {}
        # C_F T_F n_f: Pi_2 - delta_2
        cf = two[("CF_TF", 0)]
        out[("CF", 0)] = cf
        # C_A T_F n_f at alpha^p
        for p in (0, 1, 2):
            s = two.get(("CA_TF", p), ZSeries({}, hi))
            # delta1^{CA}(alpha) Pi1^{nf} + delta1^{nf} Pi1^{CA}(alpha) + za^{CA} Pi1^{nf} + za^{nf} Pi1^{CA}(alpha)
            terms = [s]
            terms.append(d1["ca"].get(p, ZSeries({}, hi)) * one["nf"])
            terms.append(d1["nf"] * one["ca"].get(p, ZSeries({}, hi)))
            if p == 0:
                terms.append(za["CA"] * one["nf"])
            terms.append(za["nf"] * one["ca"].get(p, ZSeries({}, hi)))
            if with_gauge_running:
                # alpha_B = alpha - delta1^{nf} (1 - alpha):  d Pi1^{CA}/d alpha x (-delta1^{nf})(1 - alpha)
                # Pi1^{CA} = sum_q c_q alpha^q -> sum_q q c_q alpha^{q-1} (-(1 - alpha)) delta1
                #   alpha^p coefficient: -(p+1) c_{p+1} + p c_p
                acc = ZSeries({}, hi)
                c_next = one["ca"].get(p + 1)
                if c_next is not None:
                    acc = acc + (c_next * d1["nf"]).scale(-(p + 1))
                c_p = one["ca"].get(p)
                if c_p is not None and p > 0:
                    acc = acc + (c_p * d1["nf"]).scale(p)
                terms.append(acc)
            tot_s = series_add(*[ZSeries(t.c, hi) for t in terms])
            out[("CA", p)] = tot_s
        res[with_gauge_running] = out
    # MS-bar: delta_2 = pole part; finite part = order-0 coefficient
    out = res[True]
    z2 = {k: pole_part(v) for k, v in out.items()}
    finite = {k: v.coef(0) for k, v in out.items()}
    lit = K.load_json(K.HERE / "fixtures/literature.json")
    rm = lit["RUVV_resMSbar_gluonMSb_a2_nf"]["terms"]
    # RUVV: Pi_RUVV = -Pi;  xi = 1 - alpha
    R = {0: X.parse_zpoly(rm["tf*nf*ca"]), 1: X.parse_zpoly(rm["xi*tf*nf*ca"]), 2: X.parse_zpoly(rm["xi^2*tf*nf*ca"])}
    ruvv_alpha = {0: R[0] + R[1] + R[2], 1: R[1] * -1 + R[2] * -2, 2: R[2]}
    dot = {0: X.parse_zpoly("451/36 + 8*z3"), 1: X.parse_zpoly("10/3"), 2: X.parse_zpoly("-10/9")}   # xi_DOT = alpha
    checks = dict(ch)
    checks["counterterm local: Z3^(2) poles free of gE and z_n, per alpha power"] = all(
        all(all(e == 0 for e in m) or m == X.ONE_M for m in c.t) for v in z2.values() for c in v.c.values())
    checks["finite C_F T_F = -(55/3 - 16 z3) (RUVV resMSbar, DOT Jren, sign Pi = -Pi_RUVV = -(J - 1))"] = \
        finite[("CF", 0)] == X.parse_zpoly(rm["tf*nf*cf"]) * -1 and finite[("CF", 0)] == X.parse_zpoly("55/3 - 16*z3") * -1
    for p in (0, 1, 2):
        checks["finite C_A T_F alpha^%d == -RUVV resMSbar (xi = 1 - alpha)" % p] = finite[("CA", p)] == ruvv_alpha[p] * -1
        checks["finite C_A T_F alpha^%d == -DOT Jren (xi_DOT = alpha)" % p] = finite[("CA", p)] == dot[p] * -1
    # Z3: 1 - Pi_R = Z3(...) -> Z3^(2) = +pole part of the bracket (delta_2)
    sp = {k: v.coef(-1) for k, v in z2.items()}
    dp = {k: v.coef(-2) for k, v in z2.items()}
    checks["Z3 single pole C_F T_F n_f = -2 (LV gamma3: 2 C_F n_f = 4 C_F T_F n_f = -2 x (-2))"] = sp[("CF", 0)] == ZPoly.const(-2)
    checks["Z3 single pole C_A T_F n_f = -5/2 at every alpha power (LV: xi-independent)"] = \
        sp[("CA", 0)] == ZPoly.const(Fr(-5, 2)) and sp[("CA", 1)].iszero() and sp[("CA", 2)].iszero()
    checks["Z3 double pole C_A T_F n_f = 5/3 - 2/3 alpha, C_F T_F n_f = 0"] = \
        dp[("CA", 0)] == ZPoly.const(Fr(5, 3)) and dp[("CA", 1)] == ZPoly.const(Fr(-2, 3)) and dp[("CA", 2)].iszero() and dp[("CF", 0)].iszero()
    # negative control: without the gauge-parameter running
    nr = res[False]
    checks["negative control: omitting gauge-parameter running breaks locality or the finite part"] = not (
        nr[("CA", 0)].coef(0) == finite[("CA", 0)] and all(
            all(all(e == 0 for e in m) or m == X.ONE_M for m in c.t) for c in pole_part(nr[("CA", 0)]).c.values()))
    return {"Z3_two_loop_nf": {"%s alpha^%d" % k: {str(o): str(v.coef(o)) for o in (-2, -1)} for k, v in z2.items()},
            "finite_MSbar_Q2_eq_mu2": {"%s alpha^%d" % k: str(v) for k, v in finite.items()},
            "checks": checks, "pass": all(checks.values())}


def main(out="anchors.json"):
    K.require_pins()
    fo, tot = forms_totals()
    res = {"schema": "qqbar-light-gluon-polarization14-anchors/1",
           "role": "checks only; no released number depends on these anchors",
           "published_C_F_six": published_six(tot),
           "measure_series_identities": published_reverse(tot),
           "native_rustred_rows": native_rows(fo, tot),
           "renormalisation": renormalisation(tot),
           "literature_scope": {
               "RUVV gluonB.h": "complete bare n_f C_F T_F and C_A T_F aggregate coefficient functions (all xi powers) in the G-scheme: exact comparison in derive.py; no per-graph information",
               "RUVV Masters.prc": "G10 expansion through eps^12 (master conversion, independent of colour)",
               "RUVV resMSbar.h": "MS-bar finite parts at a^2 n_f",
               "DOT eq. Jren": "renormalized finite parts at a^2 n_f (independent of RUVV)",
               "LV gamma3": "Z3 single poles at a^2 n_f (n_f C_F, n_f C_A, xi independent)",
               "not claimed": "no external per-graph or isolated-fragment residual, no full ttH prediction"}}
    passes = {k: v.get("pass") for k, v in res.items() if isinstance(v, dict) and "pass" in v}
    res["all_pass"] = all(passes.values())
    K.write_json(K.HERE / out, res)
    return res


if __name__ == "__main__":
    r = main(*(sys.argv[1:] or []))
    print(r["published_C_F_six"]["worst_rel_by_variant"], r["published_C_F_six"]["pass"])
    print(r["measure_series_identities"])
    print({k: v for k, v in r["native_rustred_rows"].items() if k != "source"})
    for k, v in r["renormalisation"]["checks"].items():
        print("%-6s %s" % (v, k))
    print(r["renormalisation"]["Z3_two_loop_nf"])
    print(r["renormalisation"]["finite_MSbar_Q2_eq_mu2"])
    print("all", r["all_pass"])
