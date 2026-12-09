"""Exact derivation of the 14 routes: Pi_T and Pi_L over Q(eps)[alpha] x {P, U} (gates 2 and 6).

For every nonzero route the Feynman-rule integrand of i Pi_{mu nu} is built from the native graph
(feynman.Graph), contracted with g^{mu nu} and q^mu q^nu, reduced exactly to the two masters P, U and split
into Pi_T, Pi_L (alpha = 1 - xi_cov: alpha^0 Feynman gauge).  Checks done here, all exact:

  * the result is independent of the loop-momentum routing (every unimodular family map of the route);
  * the 60 nonzero five-flavour copies give identical forms, colours and phases;
  * transversality: sum Pi_L = 0 separately for the C_F T_F and the C_A T_F set, per Born side, at every
    power of alpha, while individual routes and the -C_A T_F/2 fragment have Pi_L != 0;
  * gauge dependence: C_F T_F set alpha-independent, C_A T_F set has nonzero alpha^1 and alpha^2 terms;
  * the Euclidean exp-measure Laurent series of the colour totals reproduce the reviewer's exact strings;
  * G-scheme comparison with Ruijl-Ueda-Vermaseren-Vogt anc/gluonB.h (n_f terms, every xi power), with
    the master conversion U/(eps G(1,1))^2 = r(eps) G10 derived from Gamma functions here and G10 checked
    against anc/Masters.prc through eps^12 (no coefficient is fitted).

    python -B derive.py            -> forms.json
"""
import sys
import time
from fractions import Fraction as Fr

import common as K
import exact as X
import feynman as F
import integrals as I
from exact import RatE, ZSeries, ZPoly

HI = 2                 # exact form-factor depth (eps^2)
ZERO = RatE(())


def sig_dict(sig):
    d = {}
    for c, e in sig:
        d[Fr(c)] = d.get(Fr(c), 0) + e
    return {c: e for c, e in d.items() if e}


def sig_sub(a, b, k=1):
    d = dict(a)
    for c, e in b.items():
        d[c] = d.get(c, 0) - k * e
    return {c: e for c, e in d.items() if e}


G10_SIG = {Fr(2): 1, Fr(-2): 2, Fr(1): -2, Fr(-1): -1, Fr(-3): -1}   # Gamma(1+2e)Gamma(1-2e)^2/[Gamma(1+e)^2 Gamma(1-e) Gamma(1-3e)]


def euclid_series(cP, cU, hi, measure):
    """Euclidean value (p_E^2 = 1, measure d^Dk_E/pi^{D/2} per loop) of cP P + cU U; exp adds e^{2 gE eps}"""
    tot = ZSeries({}, hi)
    for r, sig, norm in ((cP, I.SIG_P, I.P_NORM), (cU, I.SIG_U, I.U_NORM)):
        r = r * norm
        if r.iszero():
            continue
        pole = max(0, r.pole_order())
        s = X.rat_series(r, hi + pole + 2) * X.gamma_signature_series(sig_dict(sig), hi + pole + 6)
        tot = tot + ZSeries(s.c, hi)
    if measure == "exp":
        e = X.exp_series(ZSeries({1: ZPoly.sym("gE") * 2}, hi + 6), hi + 6)
        tot = ZSeries((tot * e).c, hi)
    return tot


def series_json(s, lo=-2):
    return {str(k): str(s.coef(k)) for k in range(lo, s.hi + 1)}


def ff_equal(a, b):
    keys = set(a) | set(b)
    z = (ZERO, ZERO)
    return all(a.get(k, z)[0] == b.get(k, z)[0] and a.get(k, z)[1] == b.get(k, z)[1] for k in keys)


def ff_scale(ff, x):
    x = RatE.const(x)
    return {k: (v[0] * x, v[1] * x) for k, v in ff.items()}


def ff_add(a, b):
    out = dict(a)
    for k, v in b.items():
        if k in out:
            out[k] = (out[k][0] + v[0], out[k][1] + v[1])
        else:
            out[k] = v
    return {k: v for k, v in out.items() if not (v[0].iszero() and v[1].iszero())}


def ff_json(ff):
    return {"alpha^%d" % k: {"c_P": v[0].to_json(), "c_U": v[1].to_json()} for k, v in sorted(ff.items())}


def derive_route(route, all_maps=True):
    g = F.Graph(route)
    PiT, PiL = F.form_factors(g)
    cp, col, ph = F.colour_phase(g)
    maps_ok = None
    if all_maps:
        maps_ok = 0
        for mp in g.maps:
            h = F.Graph(route, mp)
            T2, L2 = F.form_factors(h)
            if not (ff_equal(T2, PiT) and ff_equal(L2, PiL)):
                raise AssertionError("routing dependence in %s map %s" % (g.name, mp))
            maps_ok += 1
    return {"graph": g, "PiT": PiT, "PiL": PiL, "x": cp["x_CF_TF"][0], "y": cp["y_CA_TF"][0],
            "SU3": cp["SU3"][0], "colour": col, "phase": ph, "maps_checked": maps_ok}


def parse_poly(s):
    """'32*ep^5-128*ep^4+...' -> coefficient tuple (eps low first)"""
    s = s.replace(" ", "").replace("-", "+-")
    out = {}
    for t in s.split("+"):
        if not t:
            continue
        if "ep" in t:
            c, _, p = t.partition("ep")
            c = c.rstrip("*")
            c = Fr(-1) if c == "-" else Fr(1) if c == "" else Fr(c)
            p = int(p[1:]) if p.startswith("^") else 1
        else:
            c, p = Fr(t), 0
        out[p] = out.get(p, 0) + c
    return tuple(out.get(i, Fr(0)) for i in range(max(out) + 1))


def rat_of(pair):
    return RatE(parse_poly(pair[0]), parse_poly(pair[1]))


def gscheme(cP, cU):
    """(eps G(1,1))^-2 (cP P + cU U) = rat + G10 * rat'"""
    B2 = I.B_NORM * I.B_NORM * X.EPS * X.EPS
    rP = I.P_NORM / B2
    rU = I.U_NORM / B2
    assert sig_sub(sig_dict(I.SIG_P), sig_dict(I.SIG_B), 2) == {}
    assert sig_sub(sig_dict(I.SIG_U), sig_dict(I.SIG_B), 2) == G10_SIG
    return cP * rP, cU * rU


def main(out="forms.json"):
    K.require_pins()
    t0 = time.time()
    A = K.load_json(K.ONE)
    Fv = K.load_json(K.FIVE)
    census = K.load_json(K.HERE / "census.json")
    R = {r["name"]: r for r in A["routes"]}
    R5 = {r["id"]: r for r in Fv["routes"]}
    D = {}
    for n in K.NONZERO:
        D[n] = derive_route(R[n])
    t_derive = time.time() - t0
    # five-flavour copies
    t1 = time.time()
    five_checked = 0
    for n in K.NONZERO:
        for c in census["five_flavour_copies"][n]:
            d5 = derive_route(R5[c["id"]], all_maps=False)
            assert ff_equal(d5["PiT"], D[n]["PiT"]) and ff_equal(d5["PiL"], D[n]["PiL"]), (n, c)
            assert (d5["x"], d5["y"], d5["SU3"]) == (D[n]["x"], D[n]["y"], D[n]["SU3"]), (n, c)
            five_checked += 1
    assert five_checked == 60
    t_five = time.time() - t1
    side = {n: census["rows"][n]["born_diagram"] for n in K.NONZERO}
    checks = {}
    # ---------------------------------------------------------------- transversality and gauge structure
    totals = {}
    for s in ("H next to t", "H next to tbar"):
        for tag, key in (("CF_TF", "x"), ("CA_TF", "y")):
            T, L = {}, {}
            for n in K.NONZERO:
                if side[n] != s or D[n][key] == 0:
                    continue
                T = ff_add(T, ff_scale(D[n]["PiT"], D[n][key]))
                L = ff_add(L, ff_scale(D[n]["PiL"], D[n][key]))
            totals[(s, tag)] = (T, L)
            checks["sum PiL = 0 exactly, %s, %s, every alpha power" % (tag, s)] = (L == {})
    for s in ("H next to t", "H next to tbar"):
        T, _ = totals[(s, "CF_TF")]
        checks["CF_TF set alpha-independent, %s" % s] = set(T) == {0}
        T, _ = totals[(s, "CA_TF")]
        checks["CA_TF set has nonzero alpha^1 and alpha^2, %s" % s] = (1 in T and 2 in T)
    sides_equal = ff_equal(totals[("H next to t", "CF_TF")][0], totals[("H next to tbar", "CF_TF")][0]) and \
        ff_equal(totals[("H next to t", "CA_TF")][0], totals[("H next to tbar", "CA_TF")][0])
    checks["both Born sides carry the same Pi_T per colour structure"] = sides_equal
    nonzero_L = {}
    for n in K.NONZERO:
        nonzero_L[n] = sorted(D[n]["PiL"])
    checks["every individual route has Pi_L != 0 at alpha^0"] = all(0 in v for v in nonzero_L.values())
    frag = ff_scale(D["D093"]["PiL"], D["D093"]["y"])
    checks["-C_A T_F/2 fragment of D093 alone has Pi_L != 0"] = 0 in frag
    # ---------------------------------------------------------------- series
    graphs = {}
    for n in K.NONZERO:
        d = D[n]
        ser = {}
        for meas in ("raw", "exp"):
            ser[meas] = {"alpha^%d" % a: series_json(euclid_series(cP, cU, HI, meas)) for a, (cP, cU) in sorted(d["PiT"].items())}
        graphs[n] = {"id": R[n]["id"], "born_diagram": side[n], "AutG": d["graph"].autg,
                     "feynman_rule_phase": [str(d["phase"][0]), str(d["phase"][1])],
                     "colour_x_CF_TF": [str(z) for z in d["colour"]["x_CF_TF"]],
                     "colour_y_CA_TF": [str(z) for z in d["colour"]["y_CA_TF"]],
                     "phase_times_colour": {"x_CF_TF": str(d["x"]), "y_CA_TF": str(d["y"]), "SU3": str(d["SU3"])},
                     "routing_maps_checked": d["maps_checked"],
                     "K_T": ff_json(d["PiT"]), "K_L": ff_json(d["PiL"]),
                     "K_T_euclidean_series": ser}
    tot_json = {}
    tot_series = {}
    s0 = "H next to t"
    for tag in ("CF_TF", "CA_TF"):
        T, L = totals[(s0, tag)]
        tot_series[tag] = {}
        for meas in ("raw", "exp"):
            tot_series[tag][meas] = {a: euclid_series(cP, cU, HI, meas) for a, (cP, cU) in sorted(T.items())}
        tot_json[tag] = {"Pi_T": ff_json(T), "Pi_T_series": {m: {"alpha^%d" % a: series_json(v) for a, v in d.items()}
                                                            for m, d in tot_series[tag].items()}}
    fr_series = {m: {a: euclid_series(*D["D093"]["PiT"][a], HI, m) for a in D["D093"]["PiT"]}
                 for m in ("raw", "exp")}
    # gE absent from exp-measure colour totals (two-loop G-scheme / MS-bar structure)
    checks["no gamma_E in exp-measure colour totals"] = all(
        all(k[0] == 0 for k_ in range(-2, HI + 1) for k in s.coef(k_).t) for tag in tot_series for s in tot_series[tag]["exp"].values())
    # ---------------------------------------------------------------- reviewer exact strings
    rev = K.load_json(K.HERE / "fixtures/reviewer-exact.json")["euclidean_exp_msbar_exact"]
    rev_map = {"CF_TF_total_alpha0": ("CF_TF", 0), "CA_TF_total_alpha0_Feynman": ("CA_TF", 0),
               "CA_TF_total_alpha1_linear_1_minus_xi": ("CA_TF", 1), "CA_TF_total_alpha2_quad_1_minus_xi": ("CA_TF", 2)}
    rev_ok = {}
    for k, (tag, a) in rev_map.items():
        s = tot_series[tag]["exp"].get(a, ZSeries({}, HI))
        rev_ok[k] = all(s.coef(int(o)) == X.parse_zpoly(v) for o, v in rev[k].items())
    s = fr_series["exp"][0]
    # reviewer fragment: per unit C_A T_F, the -C_A T_F/2 piece of one vertex graph = y_CA_TF x K_T(D093)
    fr = {o: (s.coef(int(o)) * D["D093"]["y"]) for o in rev["T2_exch_CA_TF_fragment_PiT_alpha0"]}
    rev_ok["T2_exch_CA_TF_fragment_PiT_alpha0 (y_CA_TF x K_T of D093)"] = all(
        fr[o] == X.parse_zpoly(v) for o, v in rev["T2_exch_CA_TF_fragment_PiT_alpha0"].items())
    su3 = None
    for tag, w in (("CF_TF", Fr(2, 3)), ("CA_TF", Fr(3, 2))):
        x = tot_series[tag]["exp"][0].scale(w)
        su3 = x if su3 is None else su3 + x
    rev_ok["SU3_full_1PI_Feynman"] = all(su3.coef(int(o)) == X.parse_zpoly(v) for o, v in rev["SU3_full_1PI_Feynman"].items())
    checks["reviewer exact Euclidean exp strings reproduced"] = all(rev_ok.values())
    # ---------------------------------------------------------------- literature: G10 and RUVV gluonB
    lit = K.load_json(K.HERE / "fixtures/literature.json")
    g10 = X.gamma_signature_series(G10_SIG, 12)
    g10_ok = all(g10.coef(int(k)) == X.parse_zpoly(v) for k, v in lit["RUVV_Masters_G10"]["coefficients"].items()) and \
        all(g10.coef(k).iszero() for k in range(13) if str(k) not in lit["RUVV_Masters_G10"]["coefficients"])
    checks["G10 = Gamma(1+2e)Gamma(1-2e)^2/[Gamma(1+e)^2 Gamma(1-e)Gamma(1-3e)] equals Masters.prc G10 through eps^12"] = g10_ok
    gl = lit["RUVV_gluonB_nf_terms"]["a2"]
    ruvv = {}
    for tag, cname in (("CF_TF", "cf"), ("CA_TF", "ca")):
        for xp in (0, 1, 2):
            pre = "" if xp == 0 else ("xi*" if xp == 1 else "xi^2*")
            kr = "%stf*nf*%s" % (pre, cname)
            ruvv[(tag, xp)] = (rat_of(gl[kr]) if kr in gl else ZERO, rat_of(gl[kr + "*G10"]) if kr + "*G10" in gl else ZERO)
    # xi = 1 - alpha (paper lines 450-465): R(alpha) = sum_p R_p (1 - alpha)^p
    binom = {0: {0: 1}, 1: {0: 1, 1: -1}, 2: {0: 1, 1: -2, 2: 1}}
    ruvv_alpha = {}
    for (tag, xp), (r0, r1) in ruvv.items():
        for a, c in binom[xp].items():
            p0, p1 = ruvv_alpha.get((tag, a), (ZERO, ZERO))
            ruvv_alpha[(tag, a)] = (p0 + r0 * RatE.const(c), p1 + r1 * RatE.const(c))
    # our Pi in G-scheme; RUVV Pi_RUVV = -Pi (propagator 1/(1+Pi) vs P&S 1/(1-Pi)) ; Euclidean, no extra normalisation
    lit_rows = {}
    ok_all = True
    for tag in ("CF_TF", "CA_TF"):
        T, _ = totals[(s0, tag)]
        for a in (0, 1, 2):
            cP, cU = T.get(a, (ZERO, ZERO))
            ours = gscheme(cP, cU)
            theirs = ruvv_alpha.get((tag, a), (ZERO, ZERO))
            ok = (ours[0] == -theirs[0]) and (ours[1] == -theirs[1])
            ok_all &= ok
            lit_rows["%s alpha^%d" % (tag, a)] = {"rational_part_equal": ours[0] == -theirs[0],
                                                  "G10_part_equal": ours[1] == -theirs[1],
                                                  "ours_rational": ours[0].to_json(), "ours_G10": ours[1].to_json()}
    checks["RUVV gluonB n_f terms: Pi = -gluonB in G-scheme, C_F and C_A, alpha^0,1,2 (rational and G10 parts)"] = ok_all
    res = {
        "schema": "qqbar-light-gluon-polarization14-forms/1",
        "conventions": {
            "Pi": "Pi_{mu nu}^{ab} = delta^{ab} [(q^2 g - q q) Pi_T + q q Pi_L], i Pi = sum of amputated 1PI graphs (Peskin-Schroeder sign), so the s-channel insertion multiplies the Born by +Pi_T(s)",
            "gauge": "gluon propagator -i/k^2 [g - alpha k k/k^2], alpha = 1 - xi_cov; alpha^0 = Feynman gauge (the released physics point)",
            "K": "K_T, K_L: colour-stripped and Feynman-rule-phase-stripped form factors in units of the masters: K = c_P(eps) P + c_U(eps) U, P = G_E(1,1,1,1,0), U = G_E(0,1,1,0,1) (Euclidean, p_E^2 = 1, measure d^Dk_E/pi^{D/2} per loop, no 1/(16 pi^2)). Graph value = phase_times_colour x K; numbers given per unit x C_F T_F n_l and y C_A T_F n_l (SU(3): C_F T_F = 2/3, C_A T_F = 3/2).",
            "series": "Euclidean Laurent series of phase_times_colour-free K at -q^2 = mu^2 = 1: raw = pure measure above; exp = raw x e^{2 gamma_E eps} (e^{gamma_E eps} per loop). Minkowski timelike value: G_M(s) = (-s - i0)^{-2 eps} s^{0} G_E = e^{2 pi i eps} s^{-2 eps} G_E.",
            "symbols": "gE = Euler gamma, z_n = zeta(n); even zetas written as rational x z2^m",
            "depth": "exact form factors kept through eps^%d; the physical table (results.json) stops at eps^1" % HI},
        "masters": {"P": {"norm": I.P_NORM.to_json(), "gamma_signature": {str(c): e for c, e in sig_dict(I.SIG_P).items()}},
                    "U": {"norm": I.U_NORM.to_json(), "gamma_signature": {str(c): e for c, e in sig_dict(I.SIG_U).items()}},
                    "gamma_signature_meaning": "prod_c Gamma(1 + c eps)^e times the rational norm"},
        "graphs": graphs,
        "fragment_-CA_TF/2_of_D093_and_D101": {"definition": "y_CA_TF x K_T of D093 (identical for D101, other Born side)",
                                               "y_CA_TF": str(D["D093"]["y"]), "K_L_nonzero_alpha": sorted(frag)},
        "colour_totals_per_side": tot_json,
        "colour_totals_note": "per Born side (H next to t; the other side is identical, checked); sum over the routes of that side of phase_times_colour x K per unit colour structure",
        "reviewer_comparison": rev_ok,
        "RUVV_gscheme_comparison": lit_rows,
        "checks": checks,
        "five_flavour_routes_rederived": five_checked,
        "timing_note": "timings are written only to the out-of-tree report",
    }
    assert all(checks.values()), {k: v for k, v in checks.items() if not v}
    K.write_json(K.HERE / out, res)
    return res, {"derive_12_routes_all_maps_s": t_derive, "five_flavour_60_s": t_five, "total_s": time.time() - t0}


if __name__ == "__main__":
    r, t = main(*(sys.argv[1:] or []))
    for k, v in r["checks"].items():
        print("%-6s %s" % (v, k))
    print(t)
