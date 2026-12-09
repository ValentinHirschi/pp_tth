#!/usr/bin/env python3
"""Independent standard-library assembly and gating of the CDR gluon one-loop cross at eps^1.

Observable: [eps^1] X with X = 2<M_{1,l}|M_{1,h}> per unit n_l n_h (light ket conjugated), for
gg -> t tbar H at the archived 500 GeV and authors 1 TeV events, in GeV^-2.

  X_CDR,bare[1] = X_CDR,hard[1] = X_HV,bare[1] + W0 Delta C_1
  X_CDR,UV[1](mu)              = X_HV,UV[1](mu) + W0 Delta C_1 + c Delta V_2(mu)

with c = (4/3) T_F / (16 pi^2) and W0 = -c/2.  The HV inputs are the released files of the
parent package.  The evanescent pieces are rebuilt here from the archived external-spin
polynomials in n = D - 4 = -2 eps (sectors: 4D, n single-axis, n(n-1) unequal-axis pairs) and
loop factors recovered from the four-dimensional projections; the six boxes are taken from the
route-one integration.  Every number is then tested against named anchors, and a set of
numerical corruptions must each be refused by at least one anchor.
"""

import argparse
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parent
PROD = HERE / "fixtures" / "producer"

CLASSES = ("open_H", "compton_R1", "compton_R2", "triangle_R1", "triangle_R2", "triangle_S", "box")
NONBOX = CLASSES[:-1]
CENSUS = {"open_H": 6, "compton_R1": 4, "compton_R2": 4, "triangle_R1": 2, "triangle_R2": 2, "triangle_S": 2, "box": 6}
# Born-side and light-side polynomial keys per class (compton: symmetric + commutator colour).
POLY = {
    "open_H": (("2<B|Jc>",), ("2<Jc|Jc>",)),
    "triangle_R1": (("2<B|tri_R1>",), ("2<Jc|tri_R1>",)),
    "triangle_R2": (("2<B|tri_R2>",), ("2<Jc|tri_R2>",)),
    "compton_R1": (("2<B|comp_R1>_sym", "2<B|comp_R1>_comm"), ("2<Jc|comp_R1>_sym", "2<Jc|comp_R1>_comm")),
    "compton_R2": (("2<B|comp_R2>_sym", "2<B|comp_R2>_comm"), ("2<Jc|comp_R2>_sym", "2<Jc|comp_R2>_comm")),
}
TRI_S = (("2<B|tri_S_met>", "2<B|tri_S_mom>"), ("2<Jc|tri_S_met>", "2<Jc|tri_S_mom>"))
EVENTS = (
    # name, short, index in gg-positive-cross.json, primary scale, auxiliary scale
    ("archived_500gev", "archived", 0, "mu2_1", "mu_mt"),
    ("authors_1tev", "authors", 1, "mu_mt", "mu2_1"),
)
KIN = {
    "archived_500gev": "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json",
    "authors_1tev": "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
}
TF = 0.5
LOOP = 1.0 / (16.0 * math.pi ** 2)
C_LIGHT = (4.0 / 3.0) * TF * LOOP
W0_LIGHT = -0.5 * C_LIGHT
PHYSICAL_FLAVOUR_FACTOR = 5  # n_l n_h at (n_l, n_h) = (5, 1)
DEFAULT = {
    "W0_sign": 1.0, "interference_factor": 2.0, "multiplicity": -2.0, "unequal": "n(n-1)",
    "light_conjugate": True, "heavy_sheet": +1, "extra_sheet": +1, "drop_class": None,
    "drop_symmetric_V": False, "dC1_colour": "commutator", "eps2_terms": "full", "dV_order_for_uv": 2,
    "scale_swap": False, "orientation": "L|H", "apply_shifts": True, "c_sign": 1.0,
}


def cx(v):
    return complex(v[0], v[1])


def enc(z):
    return [float(z.real), float(z.imag)]


def load(path):
    return json.loads(Path(path).read_bytes())


def dot4(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def load_inputs(prod=None):
    """Read the archived inputs; `prod` may point at freshly replayed route outputs (step2-5 JSON)."""
    step = Path(prod) if prod else PROD
    d = {
        "s2": load(step / "step2_nonbox_20graphs.json"),
        "s3": load(step / "step3_box_6graphs.json"),
        "s4": load(step / "step4_native_preibp_crosscheck.json"),
        "s5": load(step / "step5_full_cdr_eps1_report.json"),
        "pos": load(PKG / "fixtures" / "gg-positive-cross.json"),
        "res": load(PKG / "fixtures" / "results.json"),
        "cdr": load(PKG / "fixtures" / "cdr.json"),
        "ins": load(ROOT / "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json"),
        "kin": {ev: load(ROOT / path)["kinematics"] for ev, path in KIN.items()},
        "native_graphs": {},
    }
    for ev, *_ in EVENTS:
        lines = (PROD / f"native_preibp_{ev}.jsonl").read_text().splitlines()
        d["native_graphs"][ev] = [json.loads(x)["graph"] for x in lines[1:]]
    return d


# ----------------------------------------------------------------------------------------------
# Series helpers (truncated at eps^2)
# ----------------------------------------------------------------------------------------------
def sector_poly(p, opts, allow_unequal=True):
    """Rebuild P(eps) = A + n S1 + U(n) S2 with n = m eps from an archived exact polynomial.

    The archived polynomial in eps came from integer-D (n = 0..5) evaluations with n = -2 eps,
    so A = P0, S2 = P2 / 4 (coefficient of n^2, carried only by unequal-axis pairs) and
    S1 = -P1/2 + S2 (n^2 = n(n-1) + n).  U(n) is the number of ordered unequal pairs.
    """
    a, p1, p2 = p
    s2 = p2 / 4.0 if allow_unequal else 0j
    s1 = -p1 / 2.0 + p2 / 4.0
    m = opts["multiplicity"]
    if opts["unequal"] == "n(n-1)":
        u = (0.0, -m, m * m)
    elif opts["unequal"] == "n^2":
        u = (0.0, 0.0, m * m)
    elif opts["unequal"] == "omit":
        u = (0.0, 0.0, 0.0)
    else:
        raise ValueError(opts["unequal"])
    return [a, m * s1 + u[1] * s2, u[2] * s2]


def conv_extra(p, f):
    """Extra (O(eps)) part of p(eps) * f(eps) through eps^2."""
    return [0j, p[1] * f[0], p[1] * f[1] + p[2] * f[0]]


def solve2(a, b, c, d, y1, y2):
    det = a * d - b * c
    return (d * y1 - b * y2) / det, (a * y2 - c * y1) / det


def colour_metric_checks():
    """Exact SU(3) Gram matrix in the (TaTb, TbTa, delta 1) basis (sum over a, b and colours)."""
    nc = 3
    cf = Fraction(nc * nc - 1, 2 * nc)
    tr_tatb_tatb = Fraction(nc * nc - 1, 4) * (cf - Fraction(nc, 2)) * 2  # Tr(TaTbTaTb) summed
    tr_tatb_tbta = Fraction(nc * nc - 1, 4) * cf * 2  # Tr(TaTbTbTa) summed
    g = [[tr_tatb_tbta, tr_tatb_tatb, cf * nc], [tr_tatb_tatb, tr_tatb_tbta, cf * nc], [cf * nc, cf * nc, Fraction(nc * nc - 1) * nc]]
    readme = [[Fraction(16, 3), Fraction(-2, 3), 4], [Fraction(-2, 3), Fraction(16, 3), 4], [4, 4, 24]]
    q = lambda u, v: sum(u[i] * g[i][j] * v[j] for i in range(3) for j in range(3))
    comm, sym = (1, -1, 0), (1, 1, 0)
    return {
        "metric_matches_parent_readme": g == readme,
        "commutator_dot_symmetric": str(q(comm, sym)),
        "commutator_norm": str(q(comm, comm)),
        "symmetric_norm": str(q(sym, sym)),
        "ok": g == readme and q(comm, sym) == 0 and q(comm, comm) == 12,
    }


# ----------------------------------------------------------------------------------------------
# Assembly
# ----------------------------------------------------------------------------------------------
def event_pieces(d, ev, short, idx, prim, aux, opts):
    s2 = d["s2"][ev]
    s3 = d["s3"][ev]["N160"]
    s5 = d["s5"]["events"][ev]
    km = d["kin"][ev]
    mom, mt = km["momenta"], km["top_mass"]
    s_hat = 2.0 * dot4(mom[0], mom[1])
    mu2 = {"mu2_1": 1.0, "mu_mt": mt * mt}
    if abs(mu2[prim] - km["mu_squared"]) > 1e-9 * mu2[prim]:
        raise ValueError("primary scale label does not match the event scale")
    hs, xs = opts["heavy_sheet"], opts["extra_sheet"]
    sheet = lambda z, s: z if s > 0 else z.conjugate()
    out = {"s_hat": s_hat, "mt": mt, "mu2": mu2, "classes": {}, "rebuild": {}}
    for sc in ("mu_mt", "mu2_1"):
        cl = s2["classes"][sc]
        for c in NONBOX:
            r = out["classes"].setdefault(c, {})
            r[sc] = {k: [sheet(cx(v), hs) for v in cl[c][k]] for k in ("C_hv", "V_hv")}
        out["classes"].setdefault("box", {})[sc] = {
            "C_hv": [sheet(cx(v), hs) for v in s3[sc]["C_hv"]],
            "V_hv": [sheet(cx(v), hs) for v in s3[sc]["V_hv"]],
        }
    poly = {k: [cx(v) for v in val] for k, val in s2["kinematic_poly"].items()}
    # Loop factors from the four-dimensional projections, then rebuild every extra piece.
    for sc in ("mu_mt", "mu2_1"):
        for c in NONBOX:
            hv = out["classes"][c][sc]
            if c == "triangle_S":
                (bm, bo), (jm, jo) = [[poly[k] for k in ks] for ks in TRI_S]
                ff = [solve2(bm[0], bo[0], jm[0], jo[0], hv["V_hv"][k], hv["C_hv"][k]) for k in range(3)]
                fm, fo = [f[0] for f in ff], [f[1] for f in ff]
                vb = [sector_poly(bm, opts, False), sector_poly(bo, opts, False)]
                vj = [sector_poly(jm, opts, False), sector_poly(jo, opts, False)]
                vx = [a + b for a, b in zip(conv_extra(vb[0], fm), conv_extra(vb[1], fo))]
                cxs = [a + b for a, b in zip(conv_extra(vj[0], fm), conv_extra(vj[1], fo))]
                cons = 0.0  # two projections determine two factors exactly
                split = None
            else:
                bkeys, jkeys = POLY[c]
                pb = [sum(poly[k][i] for k in bkeys) for i in range(3)]
                pj = [sum(poly[k][i] for k in jkeys) for i in range(3)]
                fb = [v / pb[0] for v in hv["V_hv"]]
                fj = [v / pj[0] for v in hv["C_hv"]]
                cons = max(abs(a - b) / abs(b) for a, b in zip(fb, fj))
                unequal = c.startswith("compton")
                vx = conv_extra(sector_poly(pb, opts, unequal), fb)
                if opts["drop_symmetric_V"] and unequal:
                    vx = conv_extra(sector_poly(poly[bkeys[1]], opts, unequal), fb)
                if opts["dC1_colour"] == "symmetric" and unequal:
                    pj = poly[jkeys[0]]
                cxs = conv_extra(sector_poly(pj, opts, unequal), fj)
                split = None
                if unequal:
                    split = {
                        "symmetric": conv_extra(sector_poly(poly[bkeys[0]], opts, True), fb),
                        "commutator": conv_extra(sector_poly(poly[bkeys[1]], opts, True), fb),
                    }
            if opts["eps2_terms"] == "drop_first_times_first":
                # Drop P1 F1: keep only the eps^2 spin multiplicity times the eps^0 loop.
                vx[2] = _p2f0(c, poly, opts, hv)
            vx = [sheet(z, xs) for z in vx]
            cxs = [sheet(z, xs) for z in cxs]
            out["rebuild"].setdefault(c, {})[sc] = {"C_extra": cxs, "V_extra": vx, "ff_consistency_rel": cons, "colour_split": split}
        # Box: route-one N = 200 values (no polynomial); only n-linear sectors (unequal pairs vanish).
        box = s5["classes"]["box"]
        scale_m = opts["multiplicity"] / -2.0
        bx = {
            "C_extra": [0j, sheet(cx(box["dC1"]), xs * hs) * scale_m, 0j],
            "V_extra": [0j, sheet(cx(box["dV1"]), xs * hs) * scale_m, sheet(cx(box["dV2_" + sc]), xs * hs) * scale_m],
            "ff_consistency_rel": None,
            "colour_split": None,
        }
        out["rebuild"].setdefault("box", {})[sc] = bx
    if opts["drop_class"]:
        for sc in ("mu_mt", "mu2_1"):
            z = out["rebuild"][opts["drop_class"]][sc]
            z["C_extra"] = [0j, 0j, 0j]
            z["V_extra"] = [0j, 0j, 0j]
    tot = lambda key, sc, k: sum(out["rebuild"][c][sc][key][k] for c in CLASSES)
    w0 = opts["W0_sign"] * W0_LIGHT * opts["interference_factor"] / 2.0
    c_l = opts["c_sign"] * C_LIGHT
    dC1 = tot("C_extra", prim, 1)
    dV1 = tot("V_extra", prim, 1)
    dV2 = {sc: tot("V_extra", sc, opts["dV_order_for_uv"]) for sc in ("mu_mt", "mu2_1")}
    if opts["scale_swap"]:
        dV2 = {"mu_mt": dV2["mu2_1"], "mu2_1": dV2["mu_mt"]}
    # Per-class second-order pieces exactly as used in the UV shift (after any corruption).
    other = {"mu_mt": "mu2_1", "mu2_1": "mu_mt"}
    out["used_dV2"] = {c: {sc: out["rebuild"][c][other[sc] if opts["scale_swap"] else sc]["V_extra"][opts["dV_order_for_uv"]]
                           for sc in ("mu_mt", "mu2_1")} for c in CLASSES}
    out.update(dC1=dC1, dC1_aux=tot("C_extra", aux, 1), dV1=dV1, dV1_aux=tot("V_extra", aux, 1), dV2=dV2, w0=w0, c=c_l)
    return out


def _p2f0(c, poly, opts, hv):
    if c == "triangle_S":
        (bm, bo), (jm, jo) = [[poly[k] for k in ks] for ks in TRI_S]
        fm, fo = solve2(bm[0], bo[0], jm[0], jo[0], hv["V_hv"][0], hv["C_hv"][0])
        return sector_poly(bm, opts, False)[2] * fm + sector_poly(bo, opts, False)[2] * fo
    bkeys, _ = POLY[c]
    pb = [sum(poly[k][i] for k in bkeys) for i in range(3)]
    return sector_poly(pb, opts, c.startswith("compton"))[2] * hv["V_hv"][0] / pb[0]


def light_w(s_hat, mu2, opts):
    """Analytic massless light factor W(eps) = W0 exp(eps L) (1 + 11/3 eps + ...), L on +i0."""
    lg = complex(math.log(mu2 / s_hat), math.pi)
    w0 = opts["W0_sign"] * W0_LIGHT
    w1 = w0 * (lg + 11.0 / 3.0)
    if opts["light_conjugate"]:
        w0, w1 = w0.conjugate(), w1.conjugate()
    return w0, w1


def hv_inputs(d, short, idx, prim, aux, mt):
    pos = d["pos"]["events"][idx]
    res = d["res"]["results"][short + "/gg"]["schemes"]
    x0 = cx(res["bare"]["one_loop_cross_2L_H"]["0"])
    xuvm1 = cx(res["renormalized"]["one_loop_cross_2L_H"]["-1"])
    xuv0 = cx(res["renormalized"]["one_loop_cross_2L_H"]["0"])
    born_heavy = {int(k): cx(v) for k, v in d["res"]["results"][short + "/gg"]["heavy_born_interference_2B_M1h_bare"].items()}
    v = [xuvm1 / C_LIGHT, (xuv0 - x0) / C_LIGHT, cx(pos["native_Born_heavy_eps2"])]
    return {
        "X0": x0, "V": v, "born_heavy": born_heavy,
        "bare1": cx(pos["oriented_cross_eps1"]["bare"]), "hard1": cx(pos["oriented_cross_eps1"]["hard"]),
        "uv1": cx(pos["oriented_cross_eps1"]["renormalized"]),
        "radius": pos["conditional_absolute_sum"], "radius_sources": pos["conditional_absolute_by_source"],
    }


def assemble(d, opts=None):
    o = dict(DEFAULT)
    o.update(opts or {})
    out = {}
    for ev, short, idx, prim, aux in EVENTS:
        p = event_pieces(d, ev, short, idx, prim, aux, o)
        hv = hv_inputs(d, short, idx, prim, aux, p["mt"])
        ell = math.log(p["mu2"][aux] / p["mu2"][prim])
        # Exact scale law at fixed momenta: X_bare(mu') = e^{2 eps ell} X_bare(mu); V(mu') = e^{eps ell} V(mu).
        hv_scale = {
            prim: {"bare": hv["bare1"], "hard": hv["hard1"], "uv": hv["uv1"]},
            aux: {"bare": hv["bare1"] + 2 * ell * hv["X0"], "hard": hv["hard1"] + 2 * ell * hv["X0"]},
        }
        v2_aux = hv["V"][2] + ell * hv["V"][1] + 0.5 * ell * ell * hv["V"][0]
        hv_scale[aux]["uv"] = hv_scale[aux]["bare"] + C_LIGHT * v2_aux
        d_bare = p["w0"] * p["dC1"]
        shifts = {sc: {"bare": d_bare, "hard": d_bare, "uv": d_bare + p["c"] * p["dV2"][sc]} for sc in (prim, aux)}
        if not o["apply_shifts"]:
            shifts = {sc: {k: 0j for k in v} for sc, v in shifts.items()}
        cdr = {sc: {k: hv_scale[sc][k] + shifts[sc][k] for k in ("bare", "hard", "uv")} for sc in (prim, aux)}
        if o["orientation"] == "H|L":
            cdr = {sc: {k: z.conjugate() for k, z in v.items()} for sc, v in cdr.items()}
        out[ev] = {"p": p, "hv": hv, "hv_scale": hv_scale, "shifts": shifts, "cdr": cdr, "prim": prim, "aux": aux,
                   "short": short, "ell_prim_to_aux": ell, "opts": o}
    return out


# ----------------------------------------------------------------------------------------------
# Gates (anchors)
# ----------------------------------------------------------------------------------------------
def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def gates(d, asm):
    """Each gate: (value, tolerance, independence note). Pass iff value <= tolerance."""
    g = {}
    s5 = d["s5"]["events"]
    s4 = d["s4"]
    for ev, short, idx, prim, aux in EVENTS:
        a = asm[ev]
        p, hv, o = a["p"], a["hv"], a["opts"]
        # G1 four-dimensional normalization: W0 * sum_26 C_hv[0] = released HV X_bare[0].
        chv = [sum(p["classes"][c][prim]["C_hv"][k] for c in CLASSES) for k in range(3)]
        w0, w1 = light_w(p["s_hat"], p["mu2"][prim], o)
        w0 = w0 * o["interference_factor"] / 2.0
        g[f"{ev}/G1_4D_normalization_X0"] = (rel(w0 * chv[0], hv["X0"]), 1e-8,
                                              "route-1 4D heavy overlaps (26 graphs) x analytic W0 vs released HV (native light/heavy)")
        # G2 light orientation: W0 C_hv[1] + conj(W1) C_hv[0] = released HV X_bare[1].
        g[f"{ev}/G2_light_orientation_X1"] = (rel(w0 * chv[1] + w1 * chv[0], hv["bare1"]), 1e-8,
                                               "conjugated light eps^1 factor on +i0; released HV X_bare[1]")
        # G3 Born-heavy projection: sum_26 V_hv[k] = released 2<B|M1h> through eps^2.
        vhv = [sum(p["classes"][c][prim]["V_hv"][k] for c in CLASSES) for k in range(3)]
        g3 = max(rel(vhv[0], hv["born_heavy"][0]), rel(vhv[1], hv["born_heavy"][1]), rel(vhv[2], hv["V"][2]))
        g[f"{ev}/G3_Born_heavy_eps0_to_2"] = (g3, 1e-8, "route-1 vs released native Born-heavy projection")
        # G4 Delta V1 (summed only) vs the earlier release's native evanescent measurement.
        g[f"{ev}/G4_dV1_vs_released_cdr_json"] = (rel(p["dV1"], cx(d["cdr"]["gg"][short]["full_extra"])), 1e-11,
                                                  "summed 26-graph value only; native evanescent projector lineage")
        # G5 native pre-IBP polynomials integrated independently: per class, Delta V1 and both Delta V2.
        worst = 0.0
        for c in CLASSES:
            nat = s4[ev]["classes"][c]
            for key, sc, k in (("native_dV1", prim, 1), ("native_dV2_mt", "mu_mt", 2), ("native_dV2_u1", "mu2_1", 2)):
                ours = p["used_dV2"][c][sc] if k == 2 else p["rebuild"][c][sc]["V_extra"][1]
                ref = cx(nat[key])
                worst = max(worst, abs(ours - ref) / max(abs(ref), 1e-30))
        g[f"{ev}/G5_native_preIBP_per_class_dV1_dV2"] = (worst, 2e-8,
                                                          "native Rust numerators before IBP; shares kinematics and Python quadrature helpers")
        # G6 Weyl four-dimensional route to Delta C1, per class and total.
        wc = s5[ev]["independent_verifications"]["formulation2_weyl_dC1_by_class"]
        g6 = max(abs(p["rebuild"][c][prim]["C_extra"][1] - cx(wc[c]["form2_dC1"])) / abs(cx(wc[c]["form2_dC1"])) for c in CLASSES)
        g[f"{ev}/G6_weyl_route_dC1_per_class"] = (g6, 1e-11,
                                                   "4D Weyl spinors + analytic extra-axis identity; shares loop-factor integrators and the n=-2eps convention")
        # G7 structural multiplicity: 2<Jc|Jc> = a(1 - eps) <=> 4D sum |e1.e2|^2 = 2 and n = -2 eps.
        pjj = sector_poly([cx(v) for v in d["s2"][ev]["kinematic_poly"]["2<Jc|Jc>"]], o, False)
        g[f"{ev}/G7_JcJc_multiplicity"] = (abs(pjj[1] + pjj[0]) / abs(pjj[0]) + abs(pjj[2]) / abs(pjj[0]), 1e-12,
                                           "exact spin counting; independent of loops")
        # G8 scale bookkeeping: Delta C1, Delta V1 scale independent; Delta V2 law (structural in all routes).
        ellm = math.log(p["mu2"]["mu2_1"] / p["mu2"]["mu_mt"])
        law = abs((p["dV2"]["mu2_1"] - p["dV2"]["mu_mt"]) - ellm * p["dV1"]) / abs(p["dV2"]["mu2_1"])
        law += abs(p["dC1"] - p["dC1_aux"]) / abs(p["dC1"]) + abs(p["dV1"] - p["dV1_aux"]) / abs(p["dV1"])
        g[f"{ev}/G8_scale_law"] = (law, 1e-12, "exact (mu^2)^eps law; bookkeeping check, holds by construction in every route")
        # G9 rebuilt nonbox pieces vs route-one class values (same producer; checks eps-depth bookkeeping).
        g9 = 0.0
        for c in NONBOX:
            for sc in ("mu_mt", "mu2_1"):
                r1 = d["s2"][ev]["classes"][sc][c]
                rb = p["rebuild"][c][sc]
                for k in (1, 2):
                    for key in ("C_extra", "V_extra"):
                        ref = cx(r1[key][k])
                        g9 = max(g9, abs(rb[key][k] - ref) / max(abs(ref), 1e-30))
        g[f"{ev}/G9_rebuild_vs_route1_nonbox"] = (g9, 1e-10, "same producer route; tests the sector/eps-depth reassembly")
        # G10 shift identity: published CDR - HV equals W0 dC1 + c dV2 with anchored pieces.
        anchored_dC1 = sum(cx(s5[ev]["independent_verifications"]["formulation2_weyl_dC1_by_class"][c]["form2_dC1"]) for c in CLASSES)
        anchored_dV2 = sum(cx(s4[ev]["classes"][c]["native_dV2_u1" if prim == "mu2_1" else "native_dV2_mt"]) for c in CLASSES)
        pub = a["cdr"][prim]  # as published in the 2<L|H> slot
        want_bare = hv["bare1"] + W0_LIGHT * anchored_dC1
        want_uv = hv["uv1"] + W0_LIGHT * anchored_dC1 + C_LIGHT * anchored_dV2
        g10 = max(abs(pub["bare"] - want_bare), abs(pub["uv"] - want_uv)) / abs(want_uv)
        g[f"{ev}/G10_published_total_vs_anchored_shift"] = (g10, 1e-9,
                                                            "Weyl dC1 and native dV2 added to released HV; checks sign, orientation and omission")
        # G11 HV UV identity used for aux transport: X_UV[1] = X_bare[1] + c V2 (released values).
        g[f"{ev}/G11_HV_UV_identity"] = (abs(hv["uv1"] - (hv["bare1"] + p["c"] * hv["V"][2])) / abs(hv["uv1"]), 1e-12,
                                          "released HV internal identity; fixes the sign of c")
    return g


def failed(g):
    return sorted(k for k, (v, tol, _) in g.items() if not (v <= tol))


def structural(d):
    """Census, structural zeros, colour algebra and sector counting."""
    out = {"census": {}, "zeros": {}, "colour": colour_metric_checks()}
    for ev, *_ in EVENTS:
        ups = {}
        for r in d["ins"]["native"][ev]["graph_reports"]:
            ups.setdefault(r["class"], []).append(r["graph"])
        out["census"][ev] = {
            "upstream_inputs_json_counts": {c: len(v) for c, v in sorted(ups.items())},
            "native_export_graphs": len(d["native_graphs"][ev]),
            "native_export_matches_upstream_set": sorted(d["native_graphs"][ev]) == sorted(g for v in ups.values() for g in v),
            "ok": {c: len(v) for c, v in ups.items()} == CENSUS and sorted(d["native_graphs"][ev]) == sorted(g for v in ups.values() for g in v),
        }
        poly = d["s2"][ev]["kinematic_poly"]
        z = {}
        for k, v in poly.items():
            if k.startswith("2<Jc|") or k in ("2<B|Jc>",) or "tri" in k:
                z[k + "[eps^2] (no unequal-axis sector)"] = abs(cx(v[2]))
            if "_sym" in k and k.startswith("2<Jc|"):
                z[k + " (commutator x symmetric colour)"] = max(abs(cx(x)) for x in v)
        scale = max(abs(cx(v[0])) for v in poly.values())
        s3 = d["s3"][ev]
        out["zeros"][ev] = {
            "max_relative_polynomial_zero": max(z.values()) / scale,
            "entries": len(z),
            "box_unequal_axis_max": s3["unequal_max"],
            "box_dC1_one_extra_max": max(s3["N160"][sc]["C_extra_1ex_max"] for sc in ("mu_mt", "mu2_1")),
            "box_sector_sum_rel": max(
                abs(cx(s3["N160"][sc]["V_extra_1ex"][k]) + cx(s3["N160"][sc]["V_extra_2eq"][k]) - cx(s3["N160"][sc]["V_extra"][k]))
                / abs(cx(s3["N160"][sc]["V_extra"][k])) for sc in ("mu_mt", "mu2_1") for k in (1, 2)),
            "extra_eps0_max": max(abs(cx(d["s2"][ev]["classes"][sc][c][key][0])) for sc in ("mu_mt", "mu2_1")
                                  for c in NONBOX for key in ("C_extra", "V_extra")),
        }
        out["zeros"][ev]["ok"] = (out["zeros"][ev]["max_relative_polynomial_zero"] < 1e-12 and out["zeros"][ev]["box_unequal_axis_max"] == 0.0
                                  and out["zeros"][ev]["box_sector_sum_rel"] < 1e-12 and out["zeros"][ev]["extra_eps0_max"] == 0.0)
    # External gluon states in D = 4 + n: (2 + n)^2 = 4 + 4n [one extra axis] + n [equal] + n(n-1) [unequal].
    out["sector_counting"] = all((2 + n) ** 2 == 4 + 4 * n + n + n * (n - 1) for n in range(0, 12))
    return out


CONTROLS = {
    "flip_W0_sign": ({"W0_sign": -1.0}, "light normalization sign"),
    "missing_interference_factor_2": ({"interference_factor": 1.0}, "2<L|H> vs <L|H>"),
    "multiplicity_plus_2eps": ({"multiplicity": 2.0}, "n = +2 eps instead of -2 eps"),
    "unequal_pairs_as_n_squared": ({"unequal": "n^2"}, "n^2 instead of n(n-1) unequal-axis count"),
    "omit_unequal_axis_pairs": ({"unequal": "omit"}, "missing unequal axes"),
    "light_not_conjugated": ({"light_conjugate": False}, "wrong light orientation (W1 instead of W1*)"),
    "heavy_sheet_flipped_everywhere": ({"heavy_sheet": -1}, "heavy -i0 sheet in 4D and extra pieces"),
    "heavy_sheet_flipped_extra_only": ({"extra_sheet": -1}, "heavy -i0 sheet only in the evanescent pieces"),
    "drop_box_class": ({"drop_class": "box"}, "missing six boxes"),
    "drop_open_H_class": ({"drop_class": "open_H"}, "missing open-H class"),
    "drop_compton_R1_class": ({"drop_class": "compton_R1"}, "missing compton R1 class"),
    "drop_symmetric_colour_in_dV": ({"drop_symmetric_V": True}, "commutator-only projection used for Delta V"),
    "symmetric_colour_in_dC1": ({"dC1_colour": "symmetric"}, "symmetric instead of commutator projection for Delta C1"),
    "drop_first_order_spin_times_first_order_loop": ({"eps2_terms": "drop_first_times_first"}, "missing eps^1 x eps^1 term at second order"),
    "use_dV1_for_dV2": ({"dV_order_for_uv": 1}, "wrong epsilon depth in the UV shift"),
    "swap_scale_labels": ({"scale_swap": True}, "Delta V2 at the other scale"),
    "published_opposite_orientation": ({"orientation": "H|L"}, "2<H|L> published as 2<L|H>"),
    "omit_cdr_shifts": ({"apply_shifts": False}, "HV published as CDR"),
    "flip_c_sign": ({"c_sign": -1.0}, "sign of the light UV counterterm"),
}


def run_controls(d, base):
    rows = {}
    for name, (opts, what) in CONTROLS.items():
        asm = assemble(d, opts)
        g = gates(d, asm)
        bad = failed(g)
        shift = {}
        for ev, *_ in EVENTS:
            a, b = asm[ev], base[ev]
            prim = a["prim"]
            shift[ev] = {k: enc(a["cdr"][prim][k] - b["cdr"][prim][k]) for k in ("bare", "uv")}
        worst_ratio = max((g[k][0] / g[k][1] for k in bad), default=0.0)
        re_change = max(abs(v[k][0]) for v in shift.values() for k in ("bare", "uv"))
        im_change = max(abs(v[k][1]) for v in shift.values() for k in ("bare", "uv"))
        rows[name] = {
            "corruption": what,
            "refused": bool(bad),
            "failing_gates": bad,
            "largest_gate_value_over_tolerance": worst_ratio,
            "change_of_primary_cdr_eps1": shift,
            "max_change_physical_real_part": re_change,
            "max_change_oriented_imaginary_part": im_change,
            "physical_blind_spot": re_change == 0.0 and im_change > 0.0,
        }
    return rows


def radii(d, asm):
    """Conditional complex-modulus radii, recomputed from the archived measured components."""
    out = {}
    for ev, short, idx, prim, aux in EVENTS:
        iv = d["s5"]["events"][ev]["independent_verifications"]
        bud = d["s5"]["events"][ev]["uncertainty_budget_primary_scale_GeV_minus2"]
        a = asm[ev]
        p = a["p"]
        ulp = lambda z: math.hypot(math.ulp(z.real), math.ulp(z.imag))
        bh = bud["cdr_minus_hv_bare_hard"]
        uvb = bud["cdr_minus_hv_c_Delta_V2"]
        recomputed_bare = bh["box_quadrature_N200_and_lam"] + bh["nonbox_quadrature_triS"] + bh["formulation1_vs_formulation2_weyl_spread"] + bh["binary64_ulp"]
        recomputed_c = uvb["box_quadrature_N200_and_lam"] + uvb["nonbox_quadrature_triS"] + uvb["native_preibp_N128_vs_indep_N200_spread"] + uvb["binary64_ulp"]
        # Independent re-derivation of the two dominant terms from archived spreads.
        box_c1 = abs(W0_LIGHT) * max(iv["box_N200_vs_N160"]["dC1"], iv["box_N200_lam20_vs_lam15"]["dC1"])
        weyl = abs(W0_LIGHT) * iv["formulation2_weyl_dC1_total_abs_diff"]
        key = "dV2_u1" if prim == "mu2_1" else "dV2_mt"
        box_v2 = C_LIGHT * max(iv["box_N200_vs_N160"][key], iv["box_N200_lam20_vs_lam15"][key])
        nat_tot = d["s4"][ev]["total"]
        nat = C_LIGHT * abs(cx(nat_tot["native_dV2_u1" if prim == "mu2_1" else "native_dV2_mt"]) - p["dV2"][prim])
        akey = "dV2_u1" if aux == "mu2_1" else "dV2_mt"
        nat_aux = C_LIGHT * abs(cx(nat_tot["native_dV2_u1" if aux == "mu2_1" else "native_dV2_mt"]) - p["dV2"][aux])
        box_v2_aux = C_LIGHT * max(iv["box_N200_vs_N160"][akey], iv["box_N200_lam20_vs_lam15"][akey])
        hv_b, hv_u = a["hv"]["radius"]["bare_and_hard"], a["hv"]["radius"]["renormalized"]
        shift_b = bh["conditional_sum"]
        shift_u = bud["cdr_minus_hv_uv_5F_sum"]
        out[ev] = {
            "definition": "radius of a disc in the complex plane (modulus), summed in absolute value over sources",
            "primary_scale": prim,
            "shift_bare_hard": {"archived_components": bh, "recomputed_sum": recomputed_bare,
                                "rederived_box_term": box_c1, "rederived_weyl_spread_term": weyl},
            "shift_c_dV2": {"archived_components": uvb, "recomputed_sum": recomputed_c,
                            "rederived_box_term": box_v2, "rederived_native_spread_term": nat},
            "shift_uv_total": shift_u,
            "hv_bare_hard_from_parent": hv_b,
            "hv_uv_from_parent": hv_u,
            "hv_holdout_model_component_bare": a["hv"]["radius_sources"]["bare_and_hard"]["holdout_model"],
            "hv_native_V2_component_uv": a["hv"]["radius_sources"]["renormalized"]["native_Born_heavy_eps2"],
            "cdr_bare_hard_conditional": hv_b + shift_b + ulp(a["cdr"][prim]["bare"]),
            "cdr_uv_conditional": hv_u + shift_u + ulp(a["cdr"][prim]["uv"]),
            "auxiliary_scale": {
                "scale": aux,
                "measured_shift_terms": {"c_box_quadrature": box_v2_aux, "c_native_spread": nat_aux},
                "measured_note": "At the auxiliary scale only the box N200/N160 and deformation spreads and the native pre-IBP spread were measured; no HV radius exists there.",
                "cdr_radius": None,
            },
            "consistency": {
                "bare_sum_rel": abs(recomputed_bare - bh["conditional_sum"]) / bh["conditional_sum"],
                "c_sum_rel": abs(recomputed_c - uvb["conditional_sum"]) / uvb["conditional_sum"],
                "box_c1_rel": abs(box_c1 - bh["box_quadrature_N200_and_lam"]) / bh["box_quadrature_N200_and_lam"],
                "weyl_rel": abs(weyl - bh["formulation1_vs_formulation2_weyl_spread"]) / bh["formulation1_vs_formulation2_weyl_spread"],
                "box_v2_rel": abs(box_v2 - uvb["box_quadrature_N200_and_lam"]) / uvb["box_quadrature_N200_and_lam"],
                "native_rel": abs(nat - uvb["native_preibp_N128_vs_indep_N200_spread"]) / uvb["native_preibp_N128_vs_indep_N200_spread"],
            },
        }
    return out


def orient(z, factor=1):
    return {"2<L|H>": enc(z), "2<H|L>": enc(z.conjugate()), "physical_2Re_per_unit": float(z.real),
            "physical_2Re_times_5": float(PHYSICAL_FLAVOUR_FACTOR * z.real), "oriented_Im": float(z.imag)}


def build_product(d):
    base = assemble(d)
    g = gates(d, base)
    st = structural(d)
    ctl = run_controls(d, base)
    rad = radii(d, base)
    prod = d["s5"]["events"]
    events = {}
    for ev, short, idx, prim, aux in EVENTS:
        a = base[ev]
        p = a["p"]
        mu2 = p["mu2"]
        # Compare the independent assembly with the producer's step-5 values.
        pr = prod[ev]["cdr_eps1_total"]
        prod_diff = max(abs(a["cdr"][sc][k] - cx(pr[sc][k]["2<L|H>"])) for sc in (prim, aux) for k in ("bare", "hard", "uv"))
        events[ev] = {
            "kinematics": {"s_hat_GeV2": p["s_hat"], "top_mass_GeV": p["mt"], "higgs_mass_GeV": d["kin"][ev]["higgs_mass"],
                           "momenta_source": KIN[ev]},
            "scales": {prim: {"role": "primary (event scale of the released HV cross)", "mu_squared_GeV2": mu2[prim]},
                       aux: {"role": "auxiliary (exact scale law at fixed momenta)", "mu_squared_GeV2": mu2[aux]},
                       "ell_primary_to_auxiliary": a["ell_prim_to_aux"]},
            "evanescent": {
                "Delta_C1": enc(p["dC1"]), "Delta_V1": enc(p["dV1"]),
                "Delta_V2": {sc: enc(p["dV2"][sc]) for sc in ("mu_mt", "mu2_1")},
                "by_class": {c: {"Delta_C1": enc(p["rebuild"][c][prim]["C_extra"][1]),
                                 "Delta_V1": enc(p["rebuild"][c][prim]["V_extra"][1]),
                                 "Delta_V2": {sc: enc(p["rebuild"][c][sc]["V_extra"][2]) for sc in ("mu_mt", "mu2_1")},
                                 **({"Delta_V_colour_split_primary": {col: {"eps1": enc(v[1]), "eps2": enc(v[2])}
                                                                      for col, v in p["rebuild"][c][prim]["colour_split"].items()}}
                                    if p["rebuild"][c][prim]["colour_split"] else {})}
                             for c in CLASSES},
            },
            "shift_eps1": {sc: {"bare_and_hard": orient(a["shifts"][sc]["bare"]), "uv_5F": orient(a["shifts"][sc]["uv"])}
                           for sc in (prim, aux)},
            "hv_eps1": {sc: {k: orient(a["hv_scale"][sc][k]) for k in ("bare", "hard", "uv")} for sc in (prim, aux)},
            "cdr_eps1": {sc: {k: orient(a["cdr"][sc][k]) for k in ("bare", "hard", "uv")} for sc in (prim, aux)},
            "radii": rad[ev],
            "producer_step5_max_abs_difference": prod_diff,
        }
    out = {
        "schema": "pp_tth.mixed_light_heavy_double_virtual.gg_cdr_positive_cross/1",
        "observable": "[eps^1] X, X = 2<M_{1,l}|M_{1,h}> per unit n_l n_h; gg -> t tbar H; CDR external states",
        "units": "GeV^-2; two explicit factors 1/(16 pi^2), g_s = 1, y_t/sqrt(2) = 1; multiply by (16 pi^2)^2 for the alpha_s/(4 pi) coefficient",
        "spin_colour": "unaveraged sum over CDR external spins (D-2 = 2 - 2 eps gluon states) and colours; physical-state gg average 1/256",
        "multiplicity": "per unit n_l n_h; physical (n_l, n_h) = (5, 1) multiplies the cross by 5 (columns physical_2Re_times_5)",
        "orientation": "2<L|H> has the light amplitude conjugated coefficientwise at real eps on the +i0 sheet; 2<H|L> = (2<L|H>)^*; Re enters the physical square, Im is an orientation diagnostic",
        "schemes": "bare = minimal Becher-Neubert hard (Z1[l] = c/eps acts on the Born, Z1[h] = 0); 5F UV: MS-bar alpha_s^(5) with the top decoupled, on-shell top mass/Yukawa/residues",
        "scale_law": "at fixed momenta, ell = ln(mu'^2/mu^2): X_bare[1](mu') = X_bare[1](mu) + 2 ell X_bare[0](mu); V2(mu') = V2(mu) + ell V1(mu) + ell^2 V0(mu)/2; X_UV[1] = X_bare[1] + c V2; Delta C1 and Delta V1 are scale independent and Delta V2(mu') - Delta V2(mu) = ell Delta V1",
        "constants": {"c": C_LIGHT, "W0": W0_LIGHT, "T_F": TF},
        "events": events,
        "gates": {k: {"value": v, "tolerance": t, "independence": note, "pass": v <= t} for k, (v, t, note) in sorted(g.items())},
        "structural": st,
        "corruption_controls": ctl,
        "qualifications": QUALIFICATIONS,
    }
    out["status"] = {
        "gates_pass": not failed(g),
        "structural_pass": st["colour"]["ok"] and st["sector_counting"] and all(v["ok"] for v in st["census"].values()) and all(v["ok"] for v in st["zeros"].values()),
        "controls_all_refused": all(r["refused"] for r in ctl.values()),
    }
    return out


QUALIFICATIONS = [
    "The HV eps^1 values and their radii are those released in the parent package (2e1eae1) and are reused unchanged; the CDR totals inherit them.",
    "Conditional: the HV radii exclude an eps^2 heavy-numerator holdout, which has never been measured (the lower-order holdout at 1 TeV reached 332 one-ulp responses). A separate diagnostic (milestones/gg-hv-heavy-v2-numerator-holdout.json) is pending and was not available at release; integrate it when it lands.",
    "The isolated CDR-HV shifts use no native masters, reductions or spinors from the HV chain; they share event kinematics. Route 1 and the Weyl route share the Python loop-factor integrators and the n = -2 eps convention; route 1 and the native pre-IBP route share the Python quadrature helpers.",
    "Delta V1 vs the released cdr.json value tests only the 26-graph sum; class-level errors that cancel in the sum are tested only by the native pre-IBP comparison.",
    "The two-scale law holds by construction in every route (mu enters as (mu^2)^eps); it checks scale bookkeeping and labels, not the integration.",
    "W0 and c are real, so a heavy-sheet error confined to the shifts leaves the physical real part unchanged; only the oriented imaginary part detects it.",
    "Auxiliary-scale totals use the exact scale law for HV; no HV radius exists at the auxiliary scale, so none is quoted for the CDR totals there.",
    "Not included: [eps^1] of the full two-loop mixed double virtual D_lh (the two-loop interference ends at eps^0) and the full CDR one-loop square |M1|^2.",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, required=True, help="output JSON path")
    ap.add_argument("--routes", type=Path, help="directory with replayed route outputs (default: archived fixtures)")
    ap.add_argument("--corrupt", choices=sorted(CONTROLS), help="apply one corruption and exit non-zero if refused")
    args = ap.parse_args()
    d = load_inputs(args.routes)
    if args.corrupt:
        g = gates(d, assemble(d, CONTROLS[args.corrupt][0]))
        bad = failed(g)
        print(f"corruption {args.corrupt}: {'REFUSED by ' + ', '.join(bad) if bad else 'NOT REFUSED'}")
        return 4 if bad else 0
    out = build_product(d)
    args.out.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    st = out["status"]
    for ev in out["events"]:
        e = out["events"][ev]
        prim = [k for k, v in e["scales"].items() if isinstance(v, dict) and v["role"].startswith("primary")][0]
        b, u = e["cdr_eps1"][prim]["bare"]["2<L|H>"], e["cdr_eps1"][prim]["uv"]["2<L|H>"]
        print(f"{ev} {prim}: CDR bare=hard {b[0]:+.9e}{b[1]:+.9e}i  5F UV {u[0]:+.9e}{u[1]:+.9e}i GeV^-2")
    print(f"gates {'PASS' if st['gates_pass'] else 'FAIL'}; structural {'PASS' if st['structural_pass'] else 'FAIL'}; "
          f"{sum(r['refused'] for r in out['corruption_controls'].values())}/{len(CONTROLS)} corruptions refused")
    return 0 if all(st.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
