"""Exact (symbolic) Laurent expansion of the bare class and of its one-loop forest counterterms.

  python -B poles.py coeffs.json route2-polys.json OUT.json

Normalisation ("K units"): for a graph G = c_G B_k (B_k the Born diagram on the same top line),
  c_G = m^2 (-s-i0)^{-2 eps} K_G(eps),   m = (mu^2)^eps / (16 pi^2)   (raw measure, one m per loop),
i.e. K is the colour-dressed vertex form factor normalised to the tree vertex i gamma^mu T^a, at
s = -1, mu^2 = 1, per unit n_l, g_s = 1.  The forest counterterms replace a divergent one-loop
subgraph by its pole and carry one remaining loop:  CT = m (-s-i0)^{-eps} K_CT(eps).
  * light triangle (f-part, both orientations): CT_tri = -(4/3) T_F/eps x F_NA (one-loop g g g vertex)
  * light bubble in the dressed gluon:           route-2 integrand with Pi -> -(4/3) T_F/eps, power 0
At a general scale  A(L) = a e^{-2 eps L} + b e^{-eps L},  L = ln((-s-i0)/mu^2),  a = K_class, b = K_CT.

Everything below is exact arithmetic in Q[gammaE, zeta2, zeta3, zeta5] starting from the exact rational
coefficients in coeffs.json; every Gamma form is first checked numerically against the complex
evaluator that produced the released numbers.
"""
from fractions import Fraction as Fr
import json
import sys
import time

import mpmath as mp

from common import file_sha, HERE, write_json
from ibp import Family
import compute
import gammaform as GF
import route2
import series as SR

N = 1                     # keep through eps^1 (the bare class is needed through eps^1 for the observables)
PAIR_TRI = ["D096", "D097"]
PAIR_DRE = ["D032", "D034"]
TEST_EPS = [mp.mpf("0.0371"), mp.mpc("-0.023", "0.041")]


def fr(s):
    return Fr(s)


def load(C, n):
    r = C["graphs"][n]
    fam = Family(n, [dict(p) for p in r["family"]["props"]], r["family"]["isps"])
    coeffs = {tuple(int(x) for x in k.split(",")): ([fr(c) for c in v["P"]], [fr(c) for c in v["Q"]])
              for k, v in r["masters"].items()}
    pre = (fr(r["prefactor"][0]), fr(r["prefactor"][1]))
    assert pre[1] == 0, "class prefactors are real (i^k C / i with C = -1/6, 7/12, -+3i/4)"
    return fam, coeffs, pre[0]


def graph_K(C, n, checks):
    """exact series of K_G and a numeric identity check of every master's Gamma form"""
    fam, coeffs, pre = load(C, n)
    tot = SR.S({}, N)
    for nu, (P, Q) in coeffs.items():
        gp = GF.master(fam, nu)
        for e in TEST_EPS:
            lhs = compute.eval_master(fam, nu, e)
            rhs = gp.numeric(e, mp) * mp.expj(2 * mp.pi * e)
            checks.append(float(abs(lhs - rhs) / max(abs(lhs), mp.mpf(10) ** -30)))
        tot = tot + SR.truncate(SR.rational_in_D(P, Q, N + 6) * gp.series(N + 6), N)
    return tot.scale(pre)


def route2_K(polys, dressed, bubble_power0=True):
    """exact series of  (Ig - Ikk) for the route-2 integrand with integer propagator powers (CT: bubble
    power 0), phases stripped: route2.tri = (-1)^a K exp(i pi eps)"""
    out = SR.S({}, N + 3)
    for part, sgn_part in ((0, 1), (1, -1)):
        for (a, b, c), P in zip(route2.MONOS, polys[dressed][part]):
            if not any(P):
                continue
            coefD = SR.S.poly(_poly_at_D(P), N + 8)
            terms = {(0, 0, 0): Fr(1)}

            def mul(t, lin):
                o = {}
                for k, v in t.items():
                    for dk, w in lin:
                        kk = tuple(x + y for x, y in zip(k, dk))
                        o[kk] = o.get(kk, 0) + v * w
                return o
            for _ in range(a):
                terms = mul(terms, [((1, 0, 0), Fr(1))])
            for _ in range(b):
                terms = mul(terms, [((1, 0, 0), Fr(1, 2)), ((0, 1, 0), Fr(-1, 2))])
            for _ in range(c):
                terms = mul(terms, [((0, 0, 1), Fr(1, 2)), ((1, 0, 0), Fr(-1, 2))])
            for (nA, nB, nC), w in terms.items():
                if not w:
                    continue
                sgn = (-1) ** (nA + nB + nC)
                pA, pB, pC = 1 - nA, 1 - nB, 1 - nC
                extra = 1 if part == 1 else 0
                if dressed == 1:
                    pB += extra
                else:
                    pC += extra
                sgn *= (-1) ** (3 + extra)
                atot = pA + pB + pC
                gp = GF.tri(GF.L(pB), GF.L(pA), GF.L(pC))
                if any(x[0] <= 0 and x[1] == 0 for x in gp.den[:2]):
                    continue  # 1/Gamma(non-positive integer) = 0: missing propagator, scaleless
                val = gp.series(N + 3).scale(Fr(sgn * (-1) ** atot) * w * sgn_part)
                out = out + SR.truncate(coefD * val, N + 3)
    return out


def _poly_at_D(P):
    res = [Fr(0)]
    for c in reversed(P):
        res = SR._pmul(res, [Fr(4), Fr(-2)])
        res[0] += c
    return res


def ct_dressed_K(polys, dr):
    # analyse.ct_dressed = -pref * pole * (Ig - Ikk) / (i (4 - 2D)),  pref = 3i/2, pole = -(2/3)/eps
    #                   = (Ig - Ikk) / (eps (4 - 2D)),  4 - 2D = -4 + 4 eps
    I = route2_K(polys, dr)
    inv = SR.S.poly([Fr(-4), Fr(4)], N + 6).inv_rational().shift(-1)
    return SR.truncate(I * inv, N)


def ct_tri_K():
    # -(4/3) T_F/eps * FNA_hat,  FNA_hat = -(C_A/2) rG/(eps(1-2eps)) e^{i pi eps};  -(2/3)(-3/2) = 1
    rG = SR.gamma(1, 1, N + 4) * SR.gamma(1, -1, N + 4) * SR.gamma(1, -1, N + 4) * SR.rgamma(1, -2, N + 4)
    return SR.truncate(rG * SR.S.poly([1, -2], N + 6).inv_rational().shift(-2), N)


CONSTS = None
Z2KEY = next(iter(SR.c_sym("z2")))


def num(c):
    return SR.c_float(c, CONSTS)


def numeric_laurent(f, rho=mp.mpf("0.05"), M=64):
    pts = [rho * mp.expj(2 * mp.pi * j / M) for j in range(M)]
    vals = [f(z) for z in pts]
    return {k: sum(v * mp.expj(-2 * mp.pi * j * k / M) for j, v in enumerate(vals)) / M / rho ** k for k in range(-4, N + 1)}


def txt(s, lo=-4, hi=None):
    hi = N if hi is None else hi
    return {str(k): SR.c_text(s.coef(k)) for k in range(lo, hi + 1)}


def main(cpath, r2path, outp):
    global CONSTS
    t0 = time.perf_counter()
    mp.mp.dps = 40
    CONSTS = {"one": mp.mpf(1), "gE": mp.euler, "z2": mp.zeta(2), "z3": mp.zeta(3), **{"z%d" % k: mp.zeta(k) for k in range(5, 20, 2)}}
    C = json.load(open(cpath))
    R2 = json.load(open(r2path))
    polys = {int(k): [[[Fr(c) for c in P] for P in part] for part in v] for k, v in R2["numerator_polys"].items()}
    checks = []
    K = {n: graph_K(C, n, checks) for n in PAIR_TRI + PAIR_DRE}
    a_tri = K["D096"] + K["D097"]
    a_dre = K["D032"] + K["D034"]
    a = a_tri + a_dre
    b_tri = ct_tri_K()
    b_dre = ct_dressed_K(polys, 1) + ct_dressed_K(polys, 2)
    b = b_tri + b_dre
    # ---- numeric identity checks of the exact series against the complex evaluators (phases restored)
    gcs = {}
    for n in PAIR_TRI + PAIR_DRE:
        fam, coeffs, pre = load(C, n)
        gcs[n] = {"family": fam, "prefactor": mp.mpc(mp.mpf(pre.numerator) / pre.denominator, 0),
                  "coeffs": {nu: compute.RatFun(P, Q) for nu, (P, Q) in coeffs.items()}}
    ident = {}
    for n in PAIR_TRI + PAIR_DRE:
        nl = numeric_laurent(lambda e: compute.chat(gcs[n], e) * mp.expj(-2 * mp.pi * e), rho=mp.mpf("0.02"))
        ident["K_" + n] = float(max(abs(num(K[n].coef(k)) - nl[k]) for k in range(-4, N + 1)))
    TF, CA = mp.mpf(1) / 2, mp.mpf(3)

    def FNA_hat(e):
        rG = mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e)
        return -(CA / 2) * rG / (e * (1 - 2 * e)) * mp.expj(mp.pi * e)
    nl = numeric_laurent(lambda e: -(mp.mpf(4) / 3) * TF / e * FNA_hat(e) * mp.expj(-mp.pi * e))
    ident["K_CT_triangle"] = float(max(abs(num(b_tri.coef(k)) - nl[k]) for k in range(-4, N + 1)))

    def ct_dressed_num(e, dr):
        D = 4 - 2 * e
        Ig, Ikk = route2.integrate(polys[dr], dr, e, bubble_power=0)
        pref = (1j) ** 3 * (-1j) * (-1j) * (1j) * (-0.5j) * 3
        pole = -(mp.mpf(4) / 3) * TF / e
        return -mp.mpc(pref.real, pref.imag) * pole * (Ig - Ikk) / (1j * (4 - 2 * D))
    nl = numeric_laurent(lambda e: (ct_dressed_num(e, 1) + ct_dressed_num(e, 2)) * mp.expj(-mp.pi * e))
    ident["K_CT_dressed"] = float(max(abs(num(b_dre.coef(k)) - nl[k]) for k in range(-4, N + 1)))
    ident["masters_gamma_form_vs_eval_master_max_rel"] = max(checks)
    # ---- exact statements
    resid = a + b
    zero = {}
    gE = SR.c_sym("gE")

    def L_struct(x, y):
        return {"eps^-3 of a and b": [SR.c_text(x.coef(-3)), SR.c_text(y.coef(-3))],
                "eps^-4 of a and b": [SR.c_text(x.coef(-4)), SR.c_text(y.coef(-4))],
                "eps^-2 L  (-2 a_-3 - b_-3)": SR.c_text(SR.c_add(SR.c_scale(x.coef(-3), -2), y.coef(-3), -1)),
                "eps^-1 L  (-2 a_-2 - b_-2)": SR.c_text(SR.c_add(SR.c_scale(x.coef(-2), -2), y.coef(-2), -1)),
                "eps^-1 L^2 (2 a_-3 + b_-3/2)": SR.c_text(SR.c_add(SR.c_scale(x.coef(-3), 2), SR.c_scale(y.coef(-3), Fr(1, 2)))),
                "residual eps^-2 (L = 0)": SR.c_text(SR.c_add(x.coef(-2), y.coef(-2))),
                "residual eps^-1 (L = 0)": SR.c_text(SR.c_add(x.coef(-1), y.coef(-1)))}
    out = {"schema": "qqbar-incoming-nonabelian-poles/1",
           "normalisation": __doc__.split("Everything below")[0].strip(),
           "inputs_sha256": {"coeffs": file_sha(cpath), "route2-polys": file_sha(r2path)},
           "source_sha256": {f: file_sha(HERE / f) for f in ("poles.py", "series.py", "gammaform.py", "compute.py", "route2.py")},
           "numeric_identity_checks_max_abs": ident}
    out["bare_two_loop_K"] = {"class (D032+D034+D096+D097)": txt(a), "triangle pair D096+D097": txt(a_tri),
                              "dressed pair D032+D034": txt(a_dre)}
    for n in PAIR_TRI + PAIR_DRE:
        out["bare_two_loop_K"][n] = txt(K[n], hi=-1)
    out["counterterm_K"] = {"total": txt(b, hi=-1), "light-triangle f-part x one-loop ggg": txt(b_tri, hi=-1),
                            "light bubble pole in the dressed gluon (both sides)": txt(b_dre, hi=-1)}
    out["locality"] = {"class + both counterterms": L_struct(a, b),
                       "triangle pair + its counterterm": L_struct(a_tri, b_tri),
                       "dressed pair + its counterterm": L_struct(a_dre, b_dre)}
    # exactness verdicts (symbolic, no tolerance)
    zero_L = (not SR.c_add(SR.c_scale(a.coef(-2), -2), b.coef(-2), -1)) and not a.coef(-3) and not b.coef(-3) \
        and not a.coef(-4) and not b.coef(-4)
    r2 = resid.coef(-2)
    r1 = resid.coef(-1)
    target2 = SR.c_const(Fr(-5, 4))
    target1 = SR.c_add(SR.c_scale(SR.c_sym("z2"), 4), SR.c_const(Fr(-1, 24)))
    # measure conventions
    e1 = SR.s_exp(SR.S({1: gE}, N + 4))                  # e^{gamma_E eps}
    e2 = SR.s_exp(SR.S({1: SR.c_scale(gE, 2)}, N + 4))   # e^{2 gamma_E eps}
    rg1 = SR.rgamma(1, 1, N + 4)                          # 1/Gamma(1+eps) per loop
    per_loop_exp = SR.truncate(a * e2 + b * e1, N)
    common_exp = SR.truncate((a + b) * e2, N)
    per_loop_rg = SR.truncate(a * rg1 * rg1 + b * rg1, N)
    out["measure_conventions"] = {
        "raw (one (mu^2)^eps/(16 pi^2) per loop)": {"eps^-2": SR.c_text(r2), "eps^-1": SR.c_text(r1)},
        "exp per loop: a e^{2 gE eps} + b e^{gE eps}": {"eps^-2": SR.c_text(per_loop_exp.coef(-2)),
                                                       "eps^-1": SR.c_text(per_loop_exp.coef(-1))},
        "1/Gamma(1+eps) per loop: a/G^2 + b/G": {"eps^-2": SR.c_text(per_loop_rg.coef(-2)),
                                               "eps^-1": SR.c_text(per_loop_rg.coef(-1))},
        "common e^{2 gE eps} applied after adding the counterterm": {"eps^-2": SR.c_text(common_exp.coef(-2)),
                                                                     "eps^-1": SR.c_text(common_exp.coef(-1))},
        "simple-pole shift per-loop exp = gE (2 a_-2 + b_-2)": SR.c_text(SR.c_mul(gE, SR.c_add(SR.c_scale(a.coef(-2), 2), b.coef(-2)))),
        "simple-pole shift common exp = 2 gE (a_-2 + b_-2)": SR.c_text(SR.c_mul(SR.c_scale(gE, 2), SR.c_add(a.coef(-2), b.coef(-2)))),
        "a_-2, b_-2, a_-3, b_-3": [SR.c_text(a.coef(-2)), SR.c_text(b.coef(-2)), SR.c_text(a.coef(-3)), SR.c_text(b.coef(-3))],
    }
    out["verdicts"] = {
        "a_-4 = a_-3 = b_-4 = b_-3 = 0 and -2 a_-2 - b_-2 = 0 (exact)": zero_L,
        "residual eps^-2 == -5/4 (exact)": r2 == target2,
        "residual eps^-1 == 4 zeta2 - 1/24 = 2 pi^2/3 - 1/24 (exact)": r1 == target1,
        "per-loop exp gives identical poles (exact)": per_loop_exp.coef(-2) == r2 and per_loop_exp.coef(-1) == r1,
        "per-loop 1/Gamma(1+eps) gives identical poles (exact)": per_loop_rg.coef(-2) == r2 and per_loop_rg.coef(-1) == r1,
        "common e^{2 gE eps} shifts the simple pole by -5/2 gE (exact)":
            common_exp.coef(-1) == SR.c_add(r1, SR.c_scale(gE, Fr(-5, 2))) and common_exp.coef(-2) == r2,
        "zeta2 enters only through the light-triangle pair":
            SR.c_add(a_dre.coef(-1), b_dre.coef(-1)).get(Z2KEY, 0) == 0
            and SR.c_add(a_tri.coef(-1), b_tri.coef(-1)).get(Z2KEY, 0) == 4,
        "bare class (raw) eps^-2 == 5/4 and eps^-1 == 23/24 + 4 zeta2 - 5/2 gE (exact)":
            a.coef(-2) == SR.c_const(Fr(5, 4)) and a.coef(-1) == SR.c_add(SR.c_add(SR.c_const(Fr(23, 24)), SR.c_scale(SR.c_sym("z2"), 4)), SR.c_scale(gE, Fr(-5, 2))),
    }
    out["per_C_A_T_F_n_l"] = {"residual eps^-2": str(Fr(-5, 4) / Fr(3, 2)), "residual eps^-1": "4/9 pi^2 - 1/36  (= (8/3) zeta2 - 1/36)",
                              "note": "C_A T_F = 3/2 is the colour of the surviving f^{abc} part; values above include it"}
    out["numeric"] = {"residual eps^-1": mp.nstr(num(r1), 30), "2 pi^2/3 - 1/24": mp.nstr(2 * mp.pi ** 2 / 3 - mp.mpf(1) / 24, 30)}
    write_json(outp, out, {"seconds": time.perf_counter() - t0})
    print(json.dumps({k: out[k] for k in ("numeric_identity_checks_max_abs", "verdicts", "measure_conventions")}, indent=1))
    print(json.dumps(out["locality"], indent=1))
    ok = all(out["verdicts"].values()) and max(ident.values()) < 1e-20
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
