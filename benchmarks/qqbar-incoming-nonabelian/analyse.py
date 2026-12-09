"""Assembly, checks and controls for the eight-graph coupled non-Abelian incoming-vertex class.

  python -B analyse.py coeffs.json route2-polys.json census.json OUT.json

Inputs: exact per-graph rational coefficients (derive.py), exact route-2 numerator polynomials
(route2_fit.py), the census (census.py), event momenta and binary64 Born overlaps (public
benchmarks/qqbar-bridge-partners/analytic.py), the released 12-partner values (calibration) and the
historic D098+D106 series (external control).  Physics logic ported from the producer's analyse.py;
the prefactors are exact Gaussian rationals here.
"""
from fractions import Fraction as Fr
import json
import math
import sys
import time

import mpmath as mp

from common import HERE, ROOT, file_sha, require_pins, ANALYTIC, RELEASED_12, HISTORIC_D098_D106, PINS, write_json
from ibp import Family
import colour as XC
import compute
import route2

sys.path.insert(0, str(ROOT / "benchmarks/qqbar-bridge-partners"))
import analytic  # noqa: E402  (events + binary64 Born overlaps only)

ORD = list(range(-4, 2))
PHYS = list(range(-4, 1))
CLASS_DRESSED = ["D032", "D034", "D037", "D039"]
CLASS_TRIANGLE = ["D096", "D097", "D104", "D105"]
CLASS = CLASS_DRESSED + CLASS_TRIANGLE
CALIB = ["D030", "D035", "D094", "D102"]
CONTROL = ["D098", "D106"]
BORN_DIAGRAM = {"D032": 0, "D034": 0, "D096": 0, "D097": 0, "D037": 1, "D039": 1, "D104": 1, "D105": 1,
                "D030": 0, "D035": 1, "D094": 0, "D102": 1, "D098": 0, "D106": 1}
GROUPS = {"class": CLASS, "dressed_ggg": CLASS_DRESSED, "light_triangle": CLASS_TRIANGLE,
          "born_H_next_to_t": [n for n in CLASS if BORN_DIAGRAM[n] == 0],
          "born_H_next_to_tbar": [n for n in CLASS if BORN_DIAGRAM[n] == 1],
          "triangle_orientation_A": ["D096", "D104"], "triangle_orientation_B": ["D097", "D105"],
          "control_D098_D106_abelian_dressed": CONTROL,
          "calibration_D030_D035": ["D030", "D035"], "calibration_D094_D102": ["D094", "D102"]}
SCALES = (("mu=mt", None), ("mu2=1GeV2", 1.0))


def mpq(x):
    return mp.mpf(x.numerator) / x.denominator


def load_gc(C, name):
    r = C["graphs"][name]
    fam = Family(name, [dict(p) for p in r["family"]["props"]], r["family"]["isps"])
    coeffs = {tuple(int(x) for x in k.split(",")): compute.RatFun([Fr(c) for c in v["P"]], [Fr(c) for c in v["Q"]])
              for k, v in r["masters"].items()}
    return {"family": fam, "coeffs": coeffs, "prefactor": XC.GQ.from_json(r["prefactor"]),
            "colour": XC.GQ.from_json(r["colour"])}


def eps_poles(gc):
    best = mp.inf
    for rf in gc["coeffs"].values():
        Q = [mpq(c) for c in rf.Q]
        if len(Q) > 1:
            for r in mp.polyroots(list(reversed(Q)), maxsteps=200, extraprec=200):
                e = (4 - r) / 2
                if abs(e) > mp.mpf(10) ** -20:
                    best = min(best, abs(e))
    return best


def series_mul(a, b, lo=-4, hi=1):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if lo <= i + j <= hi:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def exp_series(c, n=8):
    return {k: mp.power(c, k) / mp.factorial(k) for k in range(n)}


def to_obs(chat_ser, ov, mu2, s, measure):
    """2 <B|G> from chat (s = 1 units): 2 m^2 (mu^2/s)^{2 eps} chat <B|B_k> [x e^{2 gamma_E eps}]"""
    f = exp_series(2 * mp.log(mp.mpf(mu2) / mp.mpf(s)))
    if measure == "exp":
        f = series_mul(f, exp_series(2 * mp.euler), 0, 10)
    ser = series_mul(chat_ser, f)
    k = 2 * mp.mpc(ov.real, ov.imag) / (16 * mp.pi ** 2) ** 2
    return {o: ser.get(o, mp.mpc(0)) * k for o in ORD}


def fmt(ser):
    return {"2Re": [float(mp.re(ser[o])) for o in ORD], "2Im": [float(mp.im(ser[o])) for o in ORD]}


def born_own(e):
    """independent Born overlaps: Jordan-Wigner Clifford matrices of route2.Cl(4) (not analytic.py's Dirac basis)"""
    import numpy as np
    cl = route2.Cl(4)
    g, eta = cl.g, cl.eta
    p1, p2, p3, p4, p5 = [np.asarray(p, dtype=float) for p in e["momenta_GeV"]]
    m = e["mt_GeV"]
    one = np.eye(4, dtype=complex)
    s = cl.dot(p1 + p2, p1 + p2)
    P = [p3 + p5, -(p4 + p5)]
    Dn = [cl.dot(x, x) - m * m for x in P]
    bar = lambda M: g[0] @ M.conj().T @ g[0]
    N = lambda k, a: (cl.sl(P[0]) + m * one) @ g[a] / Dn[0] if k == 0 else g[a] @ (cl.sl(P[1]) + m * one) / Dn[1]
    L = np.array([[cl.tr(cl.sl(p2) @ g[a] @ cl.sl(p1) @ g[b]) for b in range(4)] for a in range(4)])
    out = []
    for k in (0, 1):
        tot = 0j
        for kk in (0, 1):
            for a in range(4):
                for b in range(4):
                    H = cl.tr((cl.sl(p3) + m * one) @ N(k, a) @ (cl.sl(p4) - m * one) @ bar(N(kk, b)))
                    tot += eta[a, a] * eta[b, b] * np.conj(L[a, b]) * H
        out.append(complex(2.0 * tot / s ** 2))
    return out


def locality(a, b):
    """A = a x^{-2eps} + b x^{-eps}, x = -s/mu^2: coefficients of L = ln x in the poles"""
    out = {"eps^-3 (a)": abs(a.get(-4, 0)), "eps^-2 L": abs(-2 * a.get(-3, 0) - b.get(-3, 0)),
           "eps^-1 L": abs(-2 * a.get(-2, 0) - b.get(-2, 0)), "eps^-1 L^2": abs(2 * a.get(-3, 0) + b.get(-3, 0) / 2),
           "scale |a_-2|": abs(a.get(-2, 0))}
    return {k: float(v) for k, v in out.items()}


def main(cpath, r2path, cenpath, outp):
    T = {}
    t0 = time.perf_counter()
    require_pins()
    mp.mp.dps = 40
    C = json.load(open(cpath))
    R2 = json.load(open(r2path))
    cen = json.load(open(cenpath))
    names = list(C["graphs"])
    gcs = {n: load_gc(C, n) for n in names}
    T["setup_load_exact_coefficients"] = time.perf_counter() - t0
    res = {"schema": "qqbar-incoming-nonabelian-results/1", "orders": ORD,
           "inputs_sha256": {"coeffs.json": file_sha(cpath), "route2-polys.json": file_sha(r2path),
                             "census.json": file_sha(cenpath)},
           "public_inputs_sha256": PINS,
           "source_sha256": {f: file_sha(HERE / f) for f in ("algebra.py", "graphs.py", "colour.py", "ibp.py", "compute.py",
                                                             "route2.py", "analyse.py", "derive.py", "common.py")}}
    # ---------------------------------------------------------------- invariant-independent chat Laurent (s = 1)
    tl = time.perf_counter()
    chat, stab, radius, tper = {}, {}, {}, {}
    for n in names:
        tg = time.perf_counter()
        gc = gcs[n]
        rmin = eps_poles(gc)
        rho = min(mp.mpf("0.1"), rmin / 3)
        a = compute.laurent(lambda e: compute.chat(gc, e), -4, 2, rho=rho, M=64)
        b = compute.laurent(lambda e: compute.chat(gc, e), -4, 2, rho=rho * mp.mpf("0.6"), M=48)
        chat[n] = a
        stab[n] = float(max(abs(a[k] - b[k]) for k in range(-4, 2)))
        radius[n] = {"rho": float(rho), "nearest_coefficient_pole_in_eps": float(rmin)}
        tper[n] = time.perf_counter() - tg
    T["reusable_factor_laurent_all_graphs"] = time.perf_counter() - tl
    T["reusable_factor_laurent_per_graph"] = tper
    res["chat_laurent_s1"] = {n: {str(k): [float(mp.re(v)), float(mp.im(v))] for k, v in chat[n].items()} for n in names}
    res["laurent_contour"] = radius
    res["laurent_two_contour_max_abs_diff"] = stab
    res["graph_factors"] = {n: {"id": C["graphs"][n]["id"], "colour": C["graphs"][n]["colour_text"],
                                "prefactor_i^k_sign_C_over_i": C["graphs"][n]["prefactor_text"],
                                "colour_relative_to_tree_T^a": C["graphs"][n]["colour_text"],
                                "born_diagram": BORN_DIAGRAM[n], "role": cen["roles"][n]["role"],
                                "masters": list(C["graphs"][n]["masters"])} for n in names}
    # ---------------------------------------------------------------- structural identities
    def K(n):
        c = gcs[n]["colour"]
        cc = mp.mpc(mpq(c.re), mpq(c.im))
        return {k: chat[n][k] / cc for k in chat[n]}
    ident = {}
    for a, b in (("D032", "D037"), ("D034", "D039"), ("D096", "D104"), ("D097", "D105")):
        ident["%s=%s (same incoming side, other Born diagram)" % (a, b)] = float(max(abs(chat[a][k] - chat[b][k]) for k in ORD))
    ident["Furry: K(D096) + K(D097) (colour-stripped), max abs"] = float(max(abs(K("D096")[k] + K("D097")[k]) for k in ORD))
    ident["Furry scale max |K(D096)|"] = float(max(abs(K("D096")[k]) for k in ORD))
    res["identities"] = ident
    # ---------------------------------------------------------------- route 2 (dressed g g g vertex)
    polys = {int(k): [[[Fr(c) for c in P] for P in part] for part in v] for k, v in R2["numerator_polys"].items()}
    r2 = {}
    for n, dr in (("D032", 1), ("D037", 1), ("D034", 2), ("D039", 2)):
        rows = []
        for e in (mp.mpf("0.0371"), mp.mpc("-0.021", "0.047"), mp.mpc("0.08", "-0.02")):
            v1 = compute.chat(gcs[n], e)
            v2 = route2.chat_route2(dr, polys[dr], e)
            rows.append({"eps": [float(mp.re(e)), float(mp.im(e))], "rel_diff": float(abs(v1 - v2) / abs(v1))})
        r2[n] = rows
    res["route2_dressed"] = r2
    # ---------------------------------------------------------------- locality of the poles (forest subtraction)
    TF, CA = mp.mpf(1) / 2, mp.mpf(3)

    def FNA_hat(e):
        rG = mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e)
        return -(CA / 2) * rG / (e * (1 - 2 * e)) * mp.expj(mp.pi * e)
    tri = {k: chat["D096"][k] + chat["D097"][k] for k in ORD}
    ct_tri = compute.laurent(lambda e: -(mp.mpf(4) / 3) * TF / e * FNA_hat(e), -4, 2)

    def ct_dressed(e, dr):
        D = 4 - 2 * e
        Ig, Ikk = route2.integrate(polys[dr], dr, e, bubble_power=0)
        pref = (1j) ** 3 * (-1j) * (-1j) * (1j) * (-0.5j) * 3
        pole = -(mp.mpf(4) / 3) * TF / e
        return -mp.mpc(pref.real, pref.imag) * pole * (Ig - Ikk) / (1j * (4 - 2 * D))
    dre = {k: chat["D032"][k] + chat["D034"][k] for k in ORD}
    ct_dre = compute.laurent(lambda e: ct_dressed(e, 1) + ct_dressed(e, 2), -4, 2)
    r2sum = compute.laurent(lambda e: route2.chat_route2(1, polys[1], e) + route2.chat_route2(2, polys[2], e), -4, 2)
    res["route2_vs_native_dressed_sum_laurent_max_abs"] = float(max(abs(r2sum[k] - dre[k]) for k in ORD))
    loc = {"triangle pair (D096+D097) + light-triangle UV counterterm x one-loop ggg vertex": locality(tri, ct_tri),
           "dressed pair (D032+D034) + bubble UV counterterm": locality(dre, ct_dre)}
    cls = {k: tri[k] + dre[k] for k in ORD}
    ctc = {k: ct_tri[k] + ct_dre[k] for k in ORD}
    loc["CLASS (dressed pair + triangle pair) + both UV subdivergence counterterms"] = locality(cls, ctc)
    res["class_subtracted_poles_chat_s1"] = {str(k): [float(mp.re(cls[k] + ctc[k])), float(mp.im(cls[k] + ctc[k]))]
                                             for k in (-3, -2, -1)}

    def r2part(dr, e, bp, which):
        D = 4 - 2 * e
        Ig, Ikk = route2.integrate(polys[dr], dr, e, bubble_power=bp)
        pref = (1j) ** 3 * (-1j) * (-1j) * (1j) * (-0.5j) * 3
        rG = mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e)
        Pi = -TF * 2 * (D - 2) / (D - 1) * rG / (e * (1 - 2 * e)) if bp != 0 else -(mp.mpf(4) / 3) * TF / e
        sgn = 1 if bp != 0 else -1
        I = Ig if which == "g" else -Ikk
        return sgn * mp.mpc(pref.real, pref.imag) * Pi * I / (1j * (4 - 2 * D))
    for which in ("g", "kk"):
        a_ = compute.laurent(lambda e: r2part(1, e, e, which) + r2part(2, e, e, which), -4, 2)
        b_ = compute.laurent(lambda e: r2part(1, e, 0, which) + r2part(2, e, 0, which), -4, 2)
        loc["dressed pair, %s part of the dressed propagator only" % ("metric g" if which == "g" else "longitudinal -kk/k^2")] = locality(a_, b_)
    res["locality"] = loc
    # ---------------------------------------------------------------- negative controls (must be detected)
    Kn = {n: K(n) for n in CLASS}
    c96, c97 = XC.GQ.from_json(C["graphs"]["D096"]["colour"]), XC.GQ.from_json(C["graphs"]["D097"]["colour"])
    c96, c97 = mp.mpc(mpq(c96.re), mpq(c96.im)), mp.mpc(mpq(c97.re), mpq(c97.im))
    neg = {"missing orientation (D096 only)": locality({k: chat["D096"][k] for k in ORD}, ct_tri),
           "swapped orientation colours": locality({k: Kn["D096"][k] * c97 + Kn["D097"][k] * c96 for k in ORD}, ct_tri),
           "missing dressed side (D032 only, CT of both sides)": locality({k: chat["D032"][k] for k in ORD}, ct_dre),
           "counterterm sign flipped (triangle)": locality(tri, {k: -v for k, v in ct_tri.items()})}
    dcol = mp.mpf(5) / 24
    neg["colour-singlet-like d-part only (both orientations)"] = {
        "max |sum|": float(max(abs(Kn["D096"][k] * dcol + Kn["D097"][k] * dcol) for k in ORD)),
        "max |single orientation|": float(max(abs(Kn["D096"][k] * dcol) for k in ORD))}
    compute.SHEET[0] = -1
    try:
        wrong = {}
        for n in ("D096", "D097"):
            gc = gcs[n]
            wrong[n] = compute.laurent(lambda e: compute.chat(gc, e), -4, 2, rho=mp.mpf(radius[n]["rho"]), M=64)
        tri_w = {k: wrong["D096"][k] + wrong["D097"][k] for k in ORD}
        neg["wrong i0 sheet on the two-loop triangle pair (CT physical)"] = locality(tri_w, ct_tri)
        neg["wrong i0 sheet: finite chat shift |delta eps^0|"] = float(abs(tri_w[0] - tri[0]))
    finally:
        compute.SHEET[0] = 1
    res["negative_controls"] = neg
    # ---------------------------------------------------------------- events, Born, observables
    evs = analytic.load_events()
    values, T_ev = {}, {}
    born = {}
    for en, e in evs.items():
        tk = time.perf_counter()
        b0, b1, s = analytic.born_overlaps(e)
        t_born = time.perf_counter() - tk
        ovs = (b0, b1)
        own = born_own(e)
        born[en] = {"s_GeV2": s, "born_overlap_per_diagram": [[b0.real, b0.imag], [b1.real, b1.imag]],
                    "born_sum_GeV-2": (b0 + b1).real, "mt_GeV": e["mt_GeV"], "mh_GeV": e["mh_GeV"],
                    "independent_overlaps_jordan_wigner": [[x.real, x.imag] for x in own],
                    "independent_overlaps_max_rel": max(abs(x - y) / abs(y) for x, y in zip(own, (b0, b1)))}
        T_ev[en] = {"born_overlaps": t_born, "scales": {}}
        for sk, mu2v in SCALES:
            mu2 = e["mt_GeV"] ** 2 if mu2v is None else mu2v
            key = "%s|%s" % (en, sk)
            values[key] = {"mu2_GeV2": mu2}
            for meas in ("raw", "exp"):
                tsc = time.perf_counter()
                gv = {n: to_obs(chat[n], ovs[BORN_DIAGRAM[n]], mu2, s, meas) for n in names}
                t_obs = time.perf_counter() - tsc
                sums = {g: {o: sum(gv[n][o] for n in ns) for o in ORD} for g, ns in GROUPS.items()}
                blk = {"graphs": {n: dict(fmt(v), id=C["graphs"][n]["id"]) for n, v in gv.items()},
                       "groups": {g: fmt(v) for g, v in sums.items()}}
                # cancellation: sum_graphs |x| / |class| per order and component
                canc = {}
                for o in ORD:
                    for comp, f in (("2Re", mp.re), ("2Im", mp.im)):
                        den = abs(f(sums["class"][o]))
                        num_ = sum(abs(f(gv[n][o])) for n in CLASS)
                        canc["%d_%s" % (o, comp)] = float(num_ / den) if den > mp.mpf(10) ** -30 * num_ and den > 0 else None
                blk["cancellation_sum_abs_graphs_over_abs_class"] = canc
                # factorisation: class / Born overlap per Born diagram must agree
                fac = {}
                for o in PHYS:
                    r0 = sum(gv[n][o] for n in CLASS if BORN_DIAGRAM[n] == 0) / mp.mpc(b0.real, b0.imag)
                    r1 = sum(gv[n][o] for n in CLASS if BORN_DIAGRAM[n] == 1) / mp.mpc(b1.real, b1.imag)
                    fac[str(o)] = float(abs(r0 - r1) / max(abs(r0), mp.mpf(10) ** -30))
                blk["factorisation_rel_diff_per_order"] = fac
                blk["five_flavour_class"] = {"2Re": [5 * x for x in blk["groups"]["class"]["2Re"]],
                                             "2Im": [5 * x for x in blk["groups"]["class"]["2Im"]]}
                values[key][meas] = blk
                T_ev[en]["scales"]["%s|%s" % (sk, meas)] = t_obs
        T_ev[en]["total"] = time.perf_counter() - tk
    T["fresh_kinematics_per_event"] = T_ev
    # new-scale transform: one more scale from the stored chat series (mu^2 = 100 GeV^2), class only
    tn = time.perf_counter()
    e = evs["archived"]
    b0, b1, s = analytic.born_overlaps(e)
    _ = {n: to_obs(chat[n], (b0, b1)[BORN_DIAGRAM[n]], 100.0, s, "raw") for n in CLASS}
    T["new_scale_transform_8_graphs_incl_born"] = time.perf_counter() - tn
    res["born"] = born
    res["values"] = values
    # ---------------------------------------------------------------- calibration: released 12-partner graphs
    rel = json.load(open(RELEASED_12))
    cal = {}

    def rel_err(mv, rv, orders):
        worst, at = 0.0, None
        for comp in ("2Re", "2Im"):
            B = max(abs(x) for x in rv[comp][1:5])
            for j in orders:
                d = abs(mv[comp][j] - rv[comp][j]) / max(B, abs(rv[comp][j]))
                if d > worst:
                    worst, at = d, ORD[j]
        return worst, at
    for n in CALIB:
        gid = C["graphs"][n]["id"]
        w_cf, w_nat, w_nat1 = (0.0, None), (0.0, None), (0.0, None)
        for key in values:
            for meas in ("raw", "exp"):
                mv = values[key][meas]["graphs"][n]
                if meas == "raw":  # the released closed form is stored for raw only (exp follows by the exp law)
                    w_cf = max(w_cf, rel_err(mv, rel["values"][key][meas]["graphs_analytic"][gid], range(6)), key=lambda x: x[0])
                w_nat = max(w_nat, rel_err(mv, rel["values"][key][meas]["graphs"][gid], range(5)), key=lambda x: x[0])
                w_nat1 = max(w_nat1, rel_err(mv, rel["values"][key][meas]["graphs"][gid], [5]), key=lambda x: x[0])
        cal[n] = {"id": gid,
                  "vs_released_closed_form_raw_orders_-4..1": {"max_rel": w_cf[0], "at_order": w_cf[1]},
                  "vs_released_native_orders_-4..0": {"max_rel": w_nat[0], "at_order": w_nat[1]},
                  "vs_released_native_order_1": {"max_rel": w_nat1[0]},
                  "normalisation": "|difference| / max(B, |c_n|), B = max_{m=-3..0} |c_m| of the released component"}
    sel = {}
    for mine_g, rel_s in (("calibration_D030_D035", "incoming_vertex_nonabelian"), ("calibration_D094_D102", "incoming_vertex_abelian")):
        worst = 0.0
        for key in values:
            for meas in ("raw", "exp"):
                m = values[key][meas]["groups"][mine_g]
                r = rel["values"][key][meas]["selections"][rel_s]
                for comp in ("2Re", "2Im"):
                    for j in range(6):
                        worst = max(worst, abs(m[comp][j] - r["central"][comp][j]) / r["delta"][comp][j])
        sel[mine_g] = {"released_selection": rel_s, "max_abs_diff_over_released_delta_all_orders": worst}
    res["calibration_vs_released_12"] = {"graphs": cal, "selections_within_released_delta": sel}
    # ---------------------------------------------------------------- external control: historic D098+D106
    pub = json.load(open(HISTORIC_D098_D106))
    pp = pub["points"][0]
    ext = {}
    for meas in ("exp", "raw"):
        mine = values["archived|mu2=1GeV2"][meas]["groups"]["control_D098_D106_abelian_dressed"]
        rows = []
        for i, o in enumerate(pub["epsilon_powers"]):
            if o in ORD and o >= -3:
                j = ORD.index(o)
                m_ = complex(mine["2Re"][j], mine["2Im"][j])
                p_ = complex(pp["octet_bare_per_light"][i]["re"], pp["octet_bare_per_light"][i]["im"])
                rows.append({"order": o, "package": [m_.real, m_.imag], "historic": [p_.real, p_.imag],
                             "rel_diff": abs(m_ - p_) / abs(p_)})
        ext[meas] = {"rows": rows, "max_rel": max(r["rel_diff"] for r in rows)}
    ext["reading"] = ("the historic 'octet_bare_per_light' series (archived event, mu^2 = 1 GeV^2) is bare and agrees with "
                      "this package's D098+D106 in the e^{2 gamma_E eps} measure; the raw-measure comparison differs at "
                      "eps^-2 and beyond, as expected; the historic file does not state its measure")
    res["external_control_historic_D098_D106"] = ext
    # ---------------------------------------------------------------- empirical error model
    e_cf = max(v["vs_released_closed_form_raw_orders_-4..1"]["max_rel"] for v in cal.values())
    e_nat = max(v["vs_released_native_orders_-4..0"]["max_rel"] for v in cal.values())
    canc_max = max(x for key in values for meas in ("raw", "exp")
                   for o, x in values[key][meas]["cancellation_sum_abs_graphs_over_abs_class"].items() if x is not None)
    eta_born = max(v["independent_overlaps_max_rel"] for v in born.values())
    eta = eta_born + 2.0 ** -53   # binary64 Born overlaps (two independent Dirac bases) + final rounding
    f = 1.1 * max(e_cf, e_nat, eta)
    res["uncertainty"] = {
        "delta_definition": "for 2Re and 2Im separately, per order n: delta_n = f x max(B, |c_n|), c_n complex, "
                            "B = max_{m=-3..0} |c_m| of the same block (event, scale, measure, graph or group)",
        "f": f,
        "f_inputs": {"calibration_vs_released_closed_form_raw_orders_-4..1": e_cf,
                     "calibration_vs_released_native_orders_-4..0": e_nat,
                     "born_overlaps_two_independent_dirac_bases_plus_half_ulp": eta},
        "cancellation": {"max_sum_abs_graphs_over_abs_class": canc_max,
                         "why_not_amplifying": "graph values and group sums are formed in 40-digit mpmath from exact "
                                               "coefficients; the only binary64 inputs are the two Born overlaps, each a "
                                               "common factor of all graphs on its diagram, and the class kinematic factor is "
                                               "identical for both diagrams, so graph-level cancellation does not amplify "
                                               "binary64 errors (bound ~ |d ov0| + |d ov1| over |ov0 + ov1|)"},
        "no_integration_error": "all masters are Gamma-function closed forms; coefficients exact rationals; Laurent "
                                "coefficients from mpmath at 40 digits (two-contour difference below)",
        "laurent_two_contour_max_abs_diff_chat": max(stab.values()),
        "eps1_note": "eps^1 differences vs the released native eps^1 (up to the value in calibration) are inside the "
                     "released per-order delta; the released closed form agrees at eps^1 to the closed-form figure",
        "not_in_delta": "Feynman-gauge and HV scheme definition of the observable (not errors); event representation "
                        "in binary64 as published in the fixtures"}
    for key in values:
        for meas in ("raw", "exp"):
            blk = values[key][meas]
            dl = {}
            for kind in ("graphs", "groups"):
                for g, v in blk[kind].items():
                    c = [complex(x, y) for x, y in zip(v["2Re"], v["2Im"])]
                    B = max(abs(x) for x in c[1:5])
                    dd = [f * max(B, abs(x)) for x in c]
                    d = {"2Re": dd, "2Im": list(dd)}
                    dl["%s:%s" % (kind, g)] = d
            blk["delta"] = dl
    T["warm_numerical_total"] = time.perf_counter() - t0
    write_json(outp, res, T)
    print(json.dumps({k: res[k] for k in ("identities", "laurent_two_contour_max_abs_diff", "calibration_vs_released_12")}, indent=1))
    print(json.dumps(res["uncertainty"]["f_inputs"]), json.dumps(res["uncertainty"]["cancellation"]["max_sum_abs_graphs_over_abs_class"]))
    print(json.dumps(res["locality"], indent=1))
    print(json.dumps({m: ext[m]["max_rel"] for m in ("exp", "raw")}), "f =", f)


if __name__ == "__main__":
    main(*sys.argv[1:5])
