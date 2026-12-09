"""Signed observables, error model and old-vs-new comparison (gates 1, 3, 4).

Observable (per chart = event x scale x measure, per route/colour fragment and per subset):
    2 Re, 2 Im of 2 <B|M_G>  (summed, not averaged, over the 16 four-dimensional helicities and colours;
    per unit n_l; GeV^-2; g_s = |g_Htt| = 1; HV, D = 4 - 2 eps, Tr 1 = 4; Feynman gauge alpha = 0)
    2 <B|M_G> = 2 <B|B_k> Pi_T,G(s),   Pi_T,G(s) = w_G K_G(eps) e^{2 pi i eps} (mu^2/s)^{2 eps} [e^{2 gE eps}] / (16 pi^2)^2
with K_G the Euclidean form factor of forms.json, w_G = phase x colour (SU(3): C_F T_F = 2/3, C_A T_F = 3/2),
k the Born diagram on the route's side, (-s - i0)^{-2 eps} = s^{-2 eps} e^{2 pi i eps} (timelike, s > 0).
Measures: raw = (mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop;  exp = raw x e^{gE eps} per loop.

Error model, per order n and per component (Re, Im) separately:
  exact zero   : components proven zero from the exact coefficients (Re_n = 0 iff K_j = 0 for all j <= n,
                 Im_n = 0 iff K_j = 0 for all j <= n - 1, for the summed K of every Born side) -> value 0, radius 0;
  eval         : 60-digit Decimal evaluation of exact forms, bounded by 1e-45 x (sum of moduli of terms);
  storage      : binary64 rounding of the published number, |x| 2^-53;
  input model  : the chart is defined by the binary64 inputs, for which the Born overlap here is exact; a
                 consumer using a binary64 Born (or any input perturbation of relative size u = 1.2e-15) moves
                 the value by at most  u sum_k |<B|B_k>| |C_{k,n}|  (C_{k,n} = complex eps^n coefficient per unit
                 Born on side k; linear propagation, applied to Re and Im).  This bounds u |c_n| by the triangle
                 inequality and is >= 1.2e-15 |c_n| at every order including eps^1.
  total radius = eval + storage + input model (linear sum).
"""
import math
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction as Fr

import born as BN
import common as K
import exact as X

PREC = 60
ORDERS = list(range(-4, 2))
U_INPUT = Fr(12, 10 ** 16)
EVAL_REL = Decimal("1e-45")
SU3 = {"CF_TF": Fr(2, 3), "CA_TF": Fr(3, 2)}
SIDE_K = {"H next to t": 0, "H next to tbar": 1}

SUBSETS = {
    "published_CF_projection_of_six": ["D091:full", "D092:full", "D099:full", "D100:full", "D093:CF_TF", "D101:CF_TF"],
    "correction_to_published_six: -C_A T_F/2 of D093,D101": ["D093:CA_TF", "D101:CA_TF"],
    "six_full_colour": ["D091:full", "D092:full", "D093:full", "D099:full", "D100:full", "D101:full"],
    "light_triangles_4": ["D031:full", "D033:full", "D036:full", "D038:full"],
    "dressed_gluon_loops_2": ["D014:full", "D017:full"],
    "four_gluon_tadpoles_2 (scaleless)": ["D086:zero", "D087:zero"],
    "new_CA_TF_total (residual + triangles + dressed)": ["D093:CA_TF", "D101:CA_TF", "D031:full", "D033:full",
                                                         "D036:full", "D038:full", "D014:full", "D017:full"],
    "all14_full_colour": ["D014:full", "D017:full", "D031:full", "D033:full", "D036:full", "D038:full", "D086:zero",
                          "D087:zero", "D091:full", "D092:full", "D093:full", "D099:full", "D100:full", "D101:full"],
}
CHARTS = [(e, sc, m) for e in ("archived", "authors1tev") for sc in ("mu=mt", "mu2=1") for m in ("raw", "exp")]


def chart_key(e, sc, m):
    return "%s|%s|%s" % (e, sc, m)


def D(x):
    return Decimal(x.numerator) / Decimal(x.denominator) if isinstance(x, Fr) else Decimal(x)


class Ctx:
    def __init__(self):
        self.c = X.constants(PREC + 10)


def load_forms():
    f = K.load_json(K.HERE / "forms.json")
    out = {}
    for n, g in f["graphs"].items():
        out[n] = {"side": g["born_diagram"],
                  "w": {"CF_TF": Fr(g["phase_times_colour"]["x_CF_TF"]) * SU3["CF_TF"],
                        "CA_TF": Fr(g["phase_times_colour"]["y_CA_TF"]) * SU3["CA_TF"]},
                  "K": {m: {int(k): X.parse_zpoly(v) for k, v in g["K_T_euclidean_series"][m]["alpha^0"].items()}
                        for m in ("raw", "exp")}}
        out[n]["w"]["full"] = out[n]["w"]["CF_TF"] + out[n]["w"]["CA_TF"]
    return f, out


def member_K(forms, member, measure=None):
    """{side: {order: ZPoly}} exact raw Euclidean K (times w) of one route:colour member; the measure factor
    e^{2 gE eps} of the exp measure is applied once, in chart_factor_series"""
    n, tag = member.split(":")
    if tag == "zero":
        return {}
    g = forms[n]
    w = g["w"][tag]
    if w == 0:
        raise ValueError("empty colour fragment %s" % member)
    return {g["side"]: {k: v * w for k, v in g["K"]["raw"].items()}}


def add_sideK(a, b):
    out = {s: dict(v) for s, v in a.items()}
    for s, v in b.items():
        d = out.setdefault(s, {})
        for k, p in v.items():
            d[k] = d[k] + p if k in d else p
    return out


def chart_factor_series(s, mu2, measure, ctx, hi=3, sheet=1, gE_power=2):
    """F_m = a^m/m!, a = 2 pi i + 2 ln(mu2/s) [+ 2 gE]: list of complex Decimal
    (sheet = -1 and gE_power != 2 exist only for the adverse-mutation tests)"""
    with localcontext() as c:
        c.prec = PREC + 10
        lnr = (D(mu2) / D(s)).ln()
        re = 2 * lnr + (gE_power * ctx.c["gE"] if measure == "exp" else 0)
        a = X.C(re, 2 * ctx.c["pi"] * sheet)
        out = [X.C(1)]
        for m in range(1, hi + 1):
            out.append(out[-1] * a * (Decimal(1) / m))
        return out


def evaluate_member_set(sideK, born, s, mu2, measure, ctx, **kw):
    """value per order: {n: (re, im, |sum of term moduli| for eval bound, input model bound)} as Decimal;
    also exact zero masks from the exact coefficients"""
    F = chart_factor_series(s, mu2, measure, ctx, **kw)
    with localcontext() as c:
        c.prec = PREC + 10
        norm = Decimal(2) / (16 * ctx.c["pi"] ** 2) ** 2
        res = {}
        for n in ORDERS:
            tot = X.C(0)
            mods = Decimal(0)
            inp = Decimal(0)
            for side, Ks in sideK.items():
                ov = D(born[SIDE_K[side]])
                Cn = X.C(0)
                for j, p in Ks.items():
                    m = n - j
                    if m < 0 or m >= len(F) or p.iszero():
                        continue
                    kv = p.evaluate(ctx.c)
                    term = F[m] * kv
                    Cn = Cn + term
                    mods += abs(term) * abs(ov)
                Cn = Cn * norm
                tot = tot + Cn * ov
                inp += D(U_INPUT) * abs(ov) * abs(Cn)
            mods *= norm
            # exact zero masks
            re_zero = all(Ks.get(j, X.ZPoly()).iszero() for Ks in sideK.values() for j in range(-4, n + 1))
            im_zero = all(Ks.get(j, X.ZPoly()).iszero() for Ks in sideK.values() for j in range(-4, n))
            res[n] = {"re": Decimal(0) if re_zero else tot.re, "im": Decimal(0) if im_zero else tot.im,
                      "re_zero": re_zero, "im_zero": im_zero, "mods": mods, "input": inp}
        return res


def block_json(res):
    out = {"orders": ORDERS, "two_re": [], "two_im": [], "two_re_25digits": [], "two_im_25digits": [],
           "exact_zero_re": [], "exact_zero_im": [],
           "radius_re": [], "radius_im": [], "radius_components": {"eval": [], "storage_re": [], "storage_im": [], "input_model": []}}
    for n in ORDERS:
        r = res[n]
        re, im = float(r["re"]), float(r["im"])
        out["two_re"].append(re)
        out["two_im"].append(im)
        out["two_re_25digits"].append("%.24e" % r["re"] if not r["re_zero"] else "0")
        out["two_im_25digits"].append("%.24e" % r["im"] if not r["im_zero"] else "0")
        out["exact_zero_re"].append(r["re_zero"])
        out["exact_zero_im"].append(r["im_zero"])
        ev = float(r["mods"] * EVAL_REL)
        inp = float(r["input"])
        sre, sim = abs(re) * 2.0 ** -53, abs(im) * 2.0 ** -53
        out["radius_components"]["eval"].append(ev)
        out["radius_components"]["storage_re"].append(sre)
        out["radius_components"]["storage_im"].append(sim)
        out["radius_components"]["input_model"].append(inp)
        out["radius_re"].append(0.0 if r["re_zero"] else ev + sre + inp)
        out["radius_im"].append(0.0 if r["im_zero"] else ev + sim + inp)
    return out


def chart_inputs(ev_name, scale, born_mode="exact", mt_override=None):
    e = BN.load_event(ev_name)
    b0, b1, s = BN.born_overlaps_exact(e, mt=mt_override)
    mt = Fr(e["mt_GeV"]) if mt_override is None else Fr(mt_override)
    mu2 = mt * mt if scale == "mu=mt" else Fr(1)
    return (b0, b1), s, mu2


def compute(forms, charts=CHARTS, born_override=None, extra=None):
    ctx = Ctx()
    out = {}
    for (e, sc, m) in charts:
        born, s, mu2 = chart_inputs(e, sc)
        if born_override is not None:
            born = born_override[e]
        ck = chart_key(e, sc, m)
        blocks = {"subsets": {}, "fragments": {}}
        for name, mem in SUBSETS.items():
            sk = {}
            for x in mem:
                sk = add_sideK(sk, member_K(forms, x, m))
            blocks["subsets"][name] = block_json(evaluate_member_set(sk, born, s, mu2, m, ctx))
        for n in sorted(forms):
            for tag in ("full", "CF_TF", "CA_TF"):
                if forms[n]["w"][tag] == 0:
                    continue
                sk = member_K(forms, "%s:%s" % (n, tag), m)
                blocks["fragments"]["%s:%s" % (n, tag)] = block_json(evaluate_member_set(sk, born, s, mu2, m, ctx))
        out[ck] = {"born_overlaps_exact": [str(born[0]), str(born[1])] if born_override is None else None,
                   "born_overlaps_float": [float(born[0]), float(born[1])], "s_GeV2": float(s),
                   "mu2_GeV2": float(mu2), "mu2_exact": str(mu2), **blocks}
    return out


# ---------------------------------------------------------------------------------- old vs new
def old_vs_new(new, ctx_forms):
    old = K.load_json(K.HERE / "fixtures/producer-blocks.json")
    rows = []
    fails = 0
    model = []
    observed = []
    forms = ctx_forms
    shared = {e: [complex(*old["shared_upstream"][e]["born_overlap_binary64"][k]) for k in (0, 1)] for e in old["shared_upstream"]}
    # reference with the shared binary64 Born (complex, exactly as used upstream), evaluated at 60 digits
    ctx = Ctx()
    for name, sub in old["subsets"].items():
        for ck, ob in sub["values"].items():
            e, sc, m = ck.split("|")
            nb = new[ck]["subsets"][name]
            born, s, mu2 = chart_inputs(e, sc)
            sk = {}
            for x in SUBSETS[name]:
                sk = add_sideK(sk, member_K(forms, x, m))
            mu2_old = Fr(old["shared_upstream"][e]["mu2_GeV2"][sc + "|" + m])
            ref = shared_reference(sk, shared[e], s, mu2_old, m, ctx)
            mem = [shared_reference(member_K(forms, x, m), shared[e], s, mu2_old, m, ctx)
                   for x in SUBSETS[name] if not x.endswith(":zero")]
            Fabs = sum(float(abs(f)) for f in chart_factor_series(s, mu2_old, m, ctx, hi=6))
            unit = sum(float(abs(complex(shared[e][SIDE_K[forms[x.split(":")[0]]["side"]]])) * abs(forms[x.split(":")[0]]["w"][x.split(":")[1]]))
                       for x in SUBSETS[name] if not x.endswith(":zero")) * 2 / (16 * math.pi ** 2) ** 2
            od = ob["delta_per_order"]
            for i, n in enumerate(ob["orders"]):
                j = ORDERS.index(n)
                for comp, ov, nv, rad, z in (("re", ob["two_re"][i], nb["two_re"][j], nb["radius_re"][j], nb["exact_zero_re"][j]),
                                             ("im", ob["two_im"][i], nb["two_im"][j], nb["radius_im"][j], nb["exact_zero_im"][j])):
                    # honest bound of the old number: its stored binary64, its binary64 colour weights
                    # (2^-52 x sum of member moduli) and its complex shared Born (exact deviation term)
                    rb = ref[n][comp + "_born_dev"]
                    mm = sum(float(x[n]["member_mod"]) for x in mem)
                    old_honest = abs(ov) * 2.0 ** -53 + mm * 2.0 ** -52 + rb + 2.2e-35 * Fabs * unit
                    radius = rad + old_honest
                    diff = abs(ov - nv)
                    ok = diff <= radius
                    fails += not ok
                    rows.append({"subset": name, "chart": ck, "order": n, "component": comp, "old": ov, "new": nv,
                                 "abs_diff": diff, "old_radius_scalar": od, "new_radius": rad, "exact_zero": z,
                                 "comparison_radius": radius, "ok": ok})
            # model diagnostic (reviewer): 1.2e-15 |c_1| / old delta at eps^1, c_1 = old 2Re + i 2Im
            i1 = ob["orders"].index(1)
            c1 = math.hypot(ob["two_re"][i1], ob["two_im"][i1])
            if not (c1 == 0 and od == 0):
                model.append({"subset": name, "chart": ck, "ratio": 1.2e-15 * c1 / od, "old_radius": od,
                              "estimated_born_roundoff_eps1": 1.2e-15 * c1})
                # observed: binary64 reference with shared Born, then subtract and hypot, over the old radius
                rre, rim = float(ref[1]["re"]), float(ref[1]["im"])
                d_obs = math.hypot(ob["two_re"][i1] - rre, ob["two_im"][i1] - rim)
                j1 = ORDERS.index(1)
                r_new = math.hypot(nb["radius_re"][j1], nb["radius_im"][j1])
                observed.append({"subset": name, "chart": ck, "observed_abs_diff_eps1": d_obs, "old_radius": od,
                                 "ratio_old": d_obs / od, "new_complex_radius": r_new, "ratio_new": d_obs / r_new})
    return rows, fails, model, observed


def shared_reference(sideK, born_c, s, mu2, measure, ctx):
    F = chart_factor_series(s, mu2, measure, ctx)
    with localcontext() as c:
        c.prec = PREC + 10
        norm = Decimal(2) / (16 * ctx.c["pi"] ** 2) ** 2
        out = {}
        for n in ORDERS:
            tot = X.C(0)
            dev_re = dev_im = Decimal(0)
            mod = Decimal(0)
            for side, Ks in sideK.items():
                k = SIDE_K[side]
                ov = X.C(Decimal(born_c[k].real), Decimal(born_c[k].imag))
                Cn = X.C(0)
                for j, p in Ks.items():
                    if 0 <= n - j < len(F) and not p.iszero():
                        Cn = Cn + F[n - j] * p.evaluate(ctx.c)
                Cn = Cn * norm
                tot = tot + Cn * ov
                mod += abs(Cn) * abs(ov)
                # |shared - exact| is not known to the old producer; bound its effect by |Im ov| |C| + u_in |ov||C|
                dev = abs(Cn) * (abs(ov.im) + Decimal(1.2e-15) * abs(ov))
                dev_re += dev
                dev_im += dev
            out[n] = {"re": tot.re, "im": tot.im, "re_born_dev": float(dev_re), "im_born_dev": float(dev_im),
                      "member_mod": mod}
        return out


def main(out="results.json"):
    K.require_pins()
    t0 = time.time()
    f, forms = load_forms()
    new = compute(forms)
    t_eval = time.time() - t0
    # identity: all14 = published CF projection + new CA, every chart/order/component (25-digit strings)
    ident = []
    for ck, b in new.items():
        S = b["subsets"]
        for comp in ("re", "im"):
            a = [Decimal(x) for x in S["all14_full_colour"]["two_%s_25digits" % comp]]
            p = [Decimal(x) for x in S["published_CF_projection_of_six"]["two_%s_25digits" % comp]]
            q = [Decimal(x) for x in S["new_CA_TF_total (residual + triangles + dressed)"]["two_%s_25digits" % comp]]
            for i, n in enumerate(ORDERS):
                d = abs(a[i] - p[i] - q[i])
                scale = max(abs(a[i]), abs(p[i]), abs(q[i]))
                ident.append(float(d / scale) if scale else 0.0)
    identity_max_rel = max(ident)
    rows, fails, model, observed = old_vs_new(new, forms)
    t_all = time.time() - t0
    res = {
        "schema": "qqbar-light-gluon-polarization14-results/1",
        "observable": __doc__.split("\n\n")[1].strip(),
        "not_averaged": "summed (not averaged) over the 16 four-dimensional helicities and all colours",
        "units": "GeV^-2, per unit n_l, g_s = |g_Htt| = 1",
        "scheme": "HV, D = 4 - 2 eps, Tr 1 = 4, Feynman gauge (alpha = 1 - xi_cov = 0); bare (no counterterms)",
        "timelike": "(-s - i0)^{-2 eps} = s^{-2 eps} e^{2 pi i eps}, s > 0",
        "measures": {"raw": "(mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop",
                     "exp": "raw x e^{gamma_E eps} per loop (e^{2 gamma_E eps} overall at two loops)"},
        "events": {"archived": "500 GeV, m_t = 173.3 GeV (fixture archived-point.json)",
                   "authors1tev": "1 TeV, m_t = 175 GeV as the binary64 175.00000000000017 of authors1tev-point.json"},
        "scales": {"mu=mt": "mu^2 = m_t^2 with m_t the exact rational value of the binary64 fixture entry",
                   "mu2=1": "mu^2 = 1 GeV^2"},
        "shared_data": "Only the pinned public fixtures (event momenta, m_t) and the native inventories are inputs. The Born overlaps are recomputed exactly here; the producer/reviewer shared binary64 Born overlaps appear only in the old-vs-new comparison (fixtures/producer-blocks.json).",
        "orders": ORDERS,
        "error_model": __doc__.split("Error model, per order n and per component (Re, Im) separately:")[1].strip(),
        "subset_members": SUBSETS,
        "charts": new,
        "identity_all14_eq_CF_projection_plus_new_CA_max_rel": identity_max_rel,
        "old_vs_new": {
            "fields_compared": len(rows), "fields_outside_comparison_radius": fails,
            "comparison_radius": "new radius + honest bound of the old number: its binary64 storage (2^-53 |old|), binary64 colour weights (2^-52 x sum over members of |member value|), its quoted Laurent-contour accuracy (2.2e-35 abs on each stripped coefficient, propagated through sum_m |F_m| and 2|<B|B_k>||w|/(16 pi^2)^2), and its complex shared Born (|Im <B|B_k>| |C| + 1.2e-15 |<B|B_k>| |C|)",
            "max_abs_diff_over_comparison_radius": max((r["abs_diff"] / r["comparison_radius"]) if r["comparison_radius"] else (0.0 if r["abs_diff"] == 0 else float("inf")) for r in rows),
            "exact_zero_fields": sum(1 for r in rows if r["exact_zero"]),
            "old_noise_on_exact_zeros_max_abs": max(abs(r["old"]) for r in rows if r["exact_zero"]),
            "rows": rows},
        "old_error_model_diagnostic": {
            "model": {"definition": "1.2e-15 |c_1| / old delta at eps^1, c_1 = old 2Re + i 2Im (a model of the upstream Born input precision, not an observed discrepancy)",
                      "blocks": len(model), "ratio_gt_1": sum(1 for x in model if x["ratio"] > 1),
                      "max": max(model, key=lambda x: x["ratio"]),
                      "max_archived": max((x for x in model if x["chart"].startswith("archived")), key=lambda x: x["ratio"]),
                      "rows": model},
            "observed": {"definition": "complex magnitude of (old binary64 components - binary64 reference computed here with the shared complex binary64 Born overlaps), at eps^1, divided by the old scalar radius; ratio_new divides by the new complex radius hypot(radius_re, radius_im)",
                         "blocks": len(observed), "old_ratio_gt_1": sum(1 for x in observed if x["ratio_old"] > 1),
                         "max_old": max(observed, key=lambda x: x["ratio_old"]),
                         "new_ratio_gt_1": sum(1 for x in observed if x["ratio_new"] > 1),
                         "max_new": max(observed, key=lambda x: x["ratio_new"]),
                         "rows": observed}},
    }
    K.write_json(K.HERE / out, res)
    return res, {"evaluate_8_charts_s": t_eval, "total_with_comparison_s": t_all}


if __name__ == "__main__":
    r, t = main(*(sys.argv[1:] or []))
    print("identity", r["identity_all14_eq_CF_projection_plus_new_CA_max_rel"])
    o = r["old_vs_new"]
    print("old vs new", o["fields_compared"], o["fields_outside_comparison_radius"], o["max_abs_diff_over_comparison_radius"], o["old_noise_on_exact_zeros_max_abs"])
    d = r["old_error_model_diagnostic"]
    print("model", d["model"]["blocks"], d["model"]["ratio_gt_1"], d["model"]["max"], d["model"]["max_archived"]["ratio"])
    ob = d["observed"]
    print("observed", ob["blocks"], ob["old_ratio_gt_1"], ob["max_old"], ob["new_ratio_gt_1"], ob["max_new"]["ratio_new"])
    print(t)
