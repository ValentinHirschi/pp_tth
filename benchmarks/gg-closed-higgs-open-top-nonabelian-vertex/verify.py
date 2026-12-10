#!/usr/bin/env python3
"""Verifier and generator of the Class C release (32 open-top non-Abelian vertex graphs, closed Higgs top loop).

Standard library only.  It reads fixtures/ (byte-pinned gzip copies of the frozen producer campaign, the independent
review and the release runs) and pinned public files of this repository, checks every gate, rebuilds results.json and
TABLES.md and compares them byte for byte with the committed files.

    python -B verify.py               # all gates + byte-for-byte rebuild of results.json and TABLES.md
    python -B verify.py --mutations   # additionally: every corruption in MUTATIONS must be rejected
    python -B verify.py --write       # maintainer: (re)write results.json and TABLES.md
"""
import argparse
import copy
import json
import math
import sys
import time
from decimal import Decimal
from pathlib import Path

import classc as K
import census_classC as CC
import feynman_anchor as FA

HERE = K.HERE
BENCH = K.BENCH
PUBLIC_PINS = {
    "gg-single-heavy-closed-higgs-vp/selection.py": "72e4ff4c9a3c36befd536a947823865b77ee099ffcb48e657d9ce5fb80a079f2",
    "gg-factorized-top-current/fixtures/native-five.json.gz": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c",
    "gg-single-heavy-open-current/fixtures/membership.json.gz": "89457fc842a5fcb6d2e08674fa624da9e109318631f99297d8f464d4cfa98dce",
    "gg-single-heavy-gluon-ghost/results.json": "258b91985e2cac4c0feec20e98d7858125b8fed0ecf3fe390745061e8007f74e",
    "gg-single-heavy-gluon-ghost/fixtures/points.json": "9ded8d36767d7d58fc5eca40a967aab0a79d081b2591543993d42d139a973fa2",
    "oracle/two_loop_gg/closed_higgs_classes.csv": "85c2ea0c926f7cec5d7e958d6314bae0329b6317d99e9439d4a82e94f12218f3",
}
PUBLIC_PINS_LATE = {}          # filled from fixtures/public-pins.json (census_classA.py, six-box results.json, ...)
PRODUCER_MILESTONE_SHA = "a7cc9f93eb818c97e65753c759307a020a7c60755ca2eef9abd837244bd2cda1"
REVIEW_MILESTONE_SHA = "d1c5649c81d9eaf5f73da62801223155ac33745da3f92a5e8f316cccfac1bd68"
PRODUCER_MANIFEST_SHA = "527b92599ffaf2d50eb29c5fa39272573c77ab52df8f8dc8b351d673abbd1c3d"
REVIEW_MANIFEST_SHA = "02ccc6705d3fb834566f417b7386f4558428322ea97199fdbfa980c9dd329377"
READBACK_SHA = None            # read from fixtures/pins.json (coordinator readback, informational)


class Gates:
    def __init__(self):
        self.rows = []

    def add(self, name, ok, value=None, limit=None):
        self.rows.append({"gate": name, "pass": bool(ok), "value": jsonable(value), "limit": jsonable(limit)})
        return bool(ok)

    def le(self, name, value, limit):
        return self.add(name, value is not None and float(value) <= float(limit), value, limit)

    def failed(self):
        return [r["gate"] for r in self.rows if not r["pass"]]


def jsonable(x):
    if isinstance(x, Decimal):
        return float(x)
    if isinstance(x, float):
        return float(f"{x:.6e}") if x == x and abs(x) != float("inf") else str(x)
    if isinstance(x, (list, tuple)):
        return [jsonable(y) for y in x]
    if isinstance(x, dict):
        return {k: jsonable(v) for k, v in x.items()}
    return x


PUBLIC_PINS.update({
    "gg-closed-higgs-open-top-self-energy/census_classA.py": "3617eac5bc0aac885d5aeec306b282f7923d3b2048c6fd7a6ee5259e6d3a051e",
    "gg-closed-higgs-open-top-self-energy/colour_exact.py": "b735c32955c60130a96ed089708650b43f31152c21709d0c8d72696e2f7c7d08",
    "renormalization/gg-heavy-six-boxes-check/results.json": "137fb961465415833a153c7154e26f17fac5ed49e0ef0356618a2ed2be172382",
    "gg-closed-higgs-four-gluon-contacts/results.json": "7d8d149ae952d5df891e6b51dc14a63e7a2f800d523a821bba05be126991e611",
})
RUNS = {  # released base runs and their roles (fixture paths)
    "prod": {(e, s): f"producer/results/production/{e}-{s}.json" for e in K.EVENTS for s in K.SCALES},
    "var": {(e, v): f"producer/results/variations/{e}-mt-{v}.json" for e in K.EVENTS
            for v in ("n56", "ref_top", "cplx_m36_m4_48")},
}
BOX_SEQUENCE = (64, 96, 128)   # archived box rule sequence; the release base is the last entry that exists
EV_LABEL = {"archived": "archived 500 GeV", "authors1TeV": "authors 1 TeV"}


# ======================================================================================================== inputs
def load_inputs():
    I = {"pins": K.pins()}
    for k, rel in RUNS["prod"].items():
        I[("prod",) + k] = K.fixture(rel)
    for k, rel in RUNS["var"].items():
        I[("var",) + k] = K.fixture(rel)
    rel = {p for p in I["pins"] if p.startswith("release/")}
    I["box_m4"] = [m for m in BOX_SEQUENCE if f"release/replay-archived-mt-box_m4_{m}.json" in rel]
    for m in I["box_m4"]:
        I[("box", m)] = K.fixture(f"release/replay-archived-mt-box_m4_{m}.json")
        p = f"release/box-atoms-archived-mt-m4_{m}.json"
        I[("box_meta", m)] = K.fixture(p)["box_refinement"] if p in rel else None
    for e in K.EVENTS:
        I[("nominal", e)] = K.fixture(f"release/replay-{e}-mt-nominal.json")
    for tag in ("d4", "d4all", "conj_sheet"):
        p = f"release/replay-archived-mt-{tag}.json"
        I[("mut", tag)] = K.fixture(p) if p in rel else None
    for e in K.EVENTS:
        p = f"release/replay-{e}-mt-v3third.json"
        I[("v3third", e)] = K.fixture(p) if p in rel else None
    I["third_moments"] = {e: K.fixture(f"release/v3-moments-third-{e}.json") for e in K.EVENTS
                          if f"release/v3-moments-third-{e}.json" in rel}
    I["review"] = K.fixture("review/milestone.json")
    I["producer_milestone"] = K.fixture("producer/milestone.json")
    I["blind"] = K.fixture("review/indep_blind_predictions.json")
    I["audit"] = K.fixture("review/indep_post_unblind_audit.json")
    I["anchors_review"] = K.fixture("review/indep_parent_anchors.json")
    I["summary_old"] = K.fixture("producer/results/summary.json")
    I["census32"] = K.fixture("producer/results/census32.json")
    I["cross"] = K.fixture("producer/results/checks/cross_checks.json")
    I["controls_vertex"] = K.fixture("producer/results/checks/controls_vertex.json")
    I["ints"] = {e: K.fixture(f"producer/results/integrals/{e}.json") for e in K.EVENTS}
    I["sixbox"] = json.loads((BENCH / "renormalization/gg-heavy-six-boxes-check/results.json").read_text())
    I["points"] = json.loads((BENCH / "gg-single-heavy-gluon-ghost/fixtures/points.json").read_text())
    I["contacts18"] = json.loads((BENCH / "gg-closed-higgs-four-gluon-contacts/results.json").read_text())
    import csv
    with (BENCH / "oracle/two_loop_gg/closed_higgs_classes.csv").open() as f:
        I["madloop"] = list(csv.DictReader(f))
    return I


# ======================================================================================================== provenance
PRIVATE_ROOTS = tuple(b"/" + x + b"/" for x in (b"shared", b"home", b"nix" + b"/store", b"tmp", b"scratch", b"Users", b"common"))


def gate_provenance(g, I):
    for rel, want in sorted(PUBLIC_PINS.items()):
        g.add(f"provenance:public {rel} sha256", K.sha256((BENCH / rel).read_bytes()) == want, None, want[:12])
    pins = I["pins"]
    for rel, rec in sorted(pins.items()):
        g.add(f"provenance:fixture {rel} sha256", K.sha256(K.raw_fixture(rel)) == rec["sha256"])
    pm = I["producer_milestone"]
    g.add("provenance:producer milestone sha256 (a7cc9f93...)", pins["producer/milestone.json"]["sha256"] == PRODUCER_MILESTONE_SHA)
    g.add("provenance:review milestone sha256 (d1c5649c...)", pins["review/milestone.json"]["sha256"] == REVIEW_MILESTONE_SHA)
    g.add("provenance:producer MANIFEST sha256 = milestone manifest", pins["producer/MANIFEST.sha256"]["sha256"] == PRODUCER_MANIFEST_SHA
          == pm["manifest"]["sha256"])
    g.add("provenance:review MANIFEST sha256 = review milestone", pins["review/MANIFEST.sha256"]["sha256"] == REVIEW_MANIFEST_SHA
          == I["review"]["review_manifest"]["sha256"])
    g.add("provenance:review reviewed the pinned producer milestone",
          I["review"]["reviewed_handoff"]["milestone_sha256"] == PRODUCER_MILESTONE_SHA)
    man = {}
    for line in K.raw_fixture("producer/MANIFEST.sha256").decode().splitlines():
        if line.strip() and not line.startswith("#"):
            h, f = line.split(None, 1)
            man[f.strip().lstrip("./").lstrip("*")] = h
    ev = pm["evidence_sha256"]
    n_ok = 0
    for rel, rec in pins.items():
        if rel.startswith("producer/") and rel[9:] in ev:
            orig = rec.get("original_sha256", rec["sha256"])
            ok = orig == ev[rel[9:]] and (rel[9:] not in man or man[rel[9:]] == orig)
            n_ok += ok
            g.add(f"provenance:producer {rel[9:]} = milestone evidence and MANIFEST", ok)
    rv = I["review"]["pinned_reviewer_files_sha256"]
    for rel, rec in pins.items():
        if rel.startswith("review/") and rel[7:] in rv:
            g.add(f"provenance:review {rel[7:]} = review milestone pin", rec.get("original_sha256", rec["sha256"]) == rv[rel[7:]])
    redacted = sorted(r for r, rec in pins.items() if "original_sha256" in rec)
    g.add("provenance:only interpreter/checkout-root strings redacted", all(
        set(pins[r]["redactions"]) <= {"<PP_TTH_ROOT>", "<PYTHON_ENV>"} for r in redacted), redacted)
    bad = []
    for rel in pins:
        txt = K.raw_fixture(rel)
        for pat in PRIVATE_ROOTS:
            if pat in txt:
                bad.append((rel, pat.decode()))
    g.add("provenance:no private absolute path, user or host name in any fixture", not bad, bad)
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and p.suffix in (".py", ".md", ".json", ".sh") and "fixtures" not in p.parts:
            t = p.read_bytes()
            if any(s in t for s in PRIVATE_ROOTS):
                bad.append(str(p.relative_to(HERE)))
    g.add("provenance:no private path in package sources", not bad, bad)


# ======================================================================================================== census
def gate_census(g, I):
    s = CC.select()
    C32 = s["classC"]
    g.add("census:92 partition A8 B28 C32 D24", s["partition_counts"] == {
        "A_open_top_self_energy_internal": 8, "B_abelian_top_vertex_triangle": 28, "C_nonabelian_top_vertex_triangle": 32,
        "D_box_1t3g": 8, "D_box_2t2g": 8, "D_box_3t1g": 8}, s["partition_counts"])
    from collections import Counter
    g.add("census:V1/V2/V3/V4 = 12/8/8/4", Counter(r["vertex_type"] for r in C32) == {"V1": 12, "V2": 8, "V3": 8, "V4": 4})
    prod = {r["id"]: r for r in I["census32"]["routes"]}
    same = all(r["id"] in prod and (prod[r["id"]]["name"], prod[r["id"]]["vertex_type"], prod[r["id"]]["closed_top_externals"],
                                    prod[r["id"]]["direct"], prod[r["id"]]["gauge_vertex"]) ==
               (r["name"], r["vertex_type"], r["closed_top_externals"], r["direct"], r["gauge_vertex"]) for r in C32)
    g.add("census:32 directed IDs, names, vertex kinds, closed externals, direct flags = producer census32", same and len(prod) == 32)
    subs = {}
    for r in C32:
        subs.setdefault(r["subclass"], []).append(r["name"])
    g.add("census:ten subfamilies = producer", {k: sorted(v) for k, v in subs.items()} ==
          {k: sorted(v) for k, v in I["census32"]["subclasses"].items()})
    g.add("census:every route AutG 1, closed-top loop sign -1, no ghost", all(
        r["AutG"] == 1 and r["closed_top_fermion_loop_sign"] == -1 and r["ghosts"] == 0 for r in C32))
    ids = {r["id"] for r in C32}
    sets = s["sets"]
    other60 = set().union(*(set(v) for k, v in s["partition"].items() if not k.startswith("C_")))
    g.add("census:disjoint from A8/B28/D24 (the other 60 of the 92)", not ids & other60 and len(other60) == 60)
    for name in ("vp52", "gauge_ghost_triangles_18", "four_gluon_contacts_18", "released_33", "released_28", "released_61",
                 "nonfactorised_778", "open_H_61_census"):
        g.add(f"census:disjoint from {name} ({len(sets[name])})", not ids & set(sets[name]), len(sets[name]))
    g.add("census:inside the 92 and the 180", ids <= set(sets["second_loop_open_top_92"]) and ids <= set(sets["closed_H_180"]))
    g.add("census:released 61 = 33 + 28", set(sets["released_61"]) == set(sets["released_33"]) | set(sets["released_28"])
          and not set(sets["released_33"]) & set(sets["released_28"]) and len(sets["released_61"]) == 61)
    c18 = I["contacts18"]
    rel18 = set()
    for key in ("graphs", "routes", "census"):
        if isinstance(c18.get(key), list):
            rel18 |= {x.get("id") for x in c18[key] if isinstance(x, dict)}
    rel18 |= set(sets["four_gluon_contacts_18"])
    v4 = {r["id"] for r in C32 if r["vertex_type"] == "V4"}
    g.add("census:the 4 V4 contact triangles are disjoint from the 18 released four-gluon contact bubbles",
          len(v4) == 4 and not v4 & rel18 and len(set(sets["four_gluon_contacts_18"])) == 18)
    g.add("census:V4 graphs carry a V_37 vertex and a 3-propagator second loop (bubbles have 2)",
          all(r["gauge_vertex"] == "gggg" for r in C32 if r["vertex_type"] == "V4"))
    rv = I["review"]["inventory_and_v4_disambiguation"]
    g.add("census:independent review inventory agrees (32, V1..V4, ten subfamilies, V4 vs 18 overlap 0)",
          rv["class_c_count"] == 32 and rv["exact_id_and_vertex_type_match_vs_producer"] and rv["ten_subfamilies_count"] == 10
          and rv["v4_vs_18_four_gluon_bubble_disambiguation"]["overlap_count"] == 0)
    return s


# ======================================================================================================== Feynman rules
def gate_feynman(g, I):
    kc = FA.kappa_check()
    g.le("feynman:kappa = f^{cba}T^bT^c/T^a = -(i/2)C_A (max residual)", kc["max_abs_residual"], 1e-15)
    g.le("feynman:C_A Casimir f^{acd}f^{bcd} = 3 delta", kc["C_A_casimir_residual"], 1e-13)
    w = FA.ward_check()
    g.le("feynman:Ward identity of tree gg->gg with the engine ggg/gggg/propagator rules", w["engine"], 1e-12)
    for k in ("contact_sign_flipped", "contact_colour_lorentz_mismatch", "contact_halved_AutG2"):
        g.add(f"feynman:Ward identity violated at O(1) by mutation {k}", w[k] > 0.1, w[k], ">0.1")
    for e in K.EVENTS:
        p = I[("prod", e, "mt")]
        g.add(f"feynman:{e} producer kappa_ggg = -1.5 i", p["kappa_ggg"] == [0.0, -1.5])
        g.le(f"feynman:{e} max route colour residual vs kappa x parent colour",
             max(x["colour_resid_vs_kappa_parent"] or 0 for x in p["graphs"].values()), 1e-14)
    rc = I["review"]["sign_controls_and_blindness_matrix"]
    g.le("feynman:review control 1 (V_37 vs V_36 (-i/s) V_36 Ward, correct sign)", rc["control_1_4g_ward_V37_vs_V36xV36"]["rel_residual_correct_sign"], 1e-14)
    g.add("feynman:review control 1 flipped V_37 sign gives 2", abs(rc["control_1_4g_ward_V37_vs_V36xV36"]["rel_residual_flipped_V37_sign"] - 2) < 1e-6)
    g.le("feynman:review control 2 (on-shell gg->ttbar Ward, V_36 vs V_137)", rc["control_2_tree_gg_ttbar_ward_and_offshell_ST"]["onshell_gg_ttbar_ward_correct_sign"], 1e-14)
    return {"kappa": kc, "ward": w}


# ======================================================================================================== producer checks
def gate_producer_checks(g, I):
    out = {}
    for e in K.EVENTS:
        for s in K.SCALES:
            c = I[("prod", e, s)]["checks"]
            g.le(f"producer:{e}|{s} UV pole V1/V3 = 3 i gamma^sigma", c["uv_pole_V1_V3_vs_3i_gamma"], 1e-24)
            g.le(f"producer:{e}|{s} V1 on-shell transversality k.V (rel)", c["V1_onshell_transversality_k_ubarVv"]["rel"], 1e-15)
            g.le(f"producer:{e}|{s} closed-gluon Ward eps->p per graph (rel)", c["ward_closed_gluon_eps_to_p_per_graph"]["rel"], 1e-12)
            g.le(f"producer:{e}|{s} closed current q.K (abs, O(1) components)", c["closed_current_q_dot_K_eps0..3"]["max_abs"], 1e-14)
            g.le(f"producer:{e}|{s} exp = e^(2 gamma eps) raw", c["exp_eq_e2gamma_raw"], 1e-30)
            g.add(f"producer:{e}|{s} eps^-3 exactly 0", c["eps_minus3_max_abs"] == 0.0)
    cr = I["cross"]
    g.le("producer:exact-D brute-force Clifford numerators D=5,6,7 (max rel)", max(cr["dirac_bruteforce_rel"].values()), 1e-30)
    rc = cr["control_reversed_tau_contour"]
    g.add("producer:reversed (+i0) vertex contour rejected by -i0 PV bubbles (O(1))", rc["pv_max_rel_with_minus_i0_bubbles"] > 1)
    g.le("producer:reversed vertex contour = complex conjugate of production", rc["reversed_equals_conjugate_of_production_rel"], 1e-15)
    cv = I["controls_vertex"]
    g.le("producer:vertex baseline transversality", cv["baseline"]["transversality_rel"], 1e-16)
    g.add("producer:vertex control flip_term3 / drop_term2 visible in transversality",
          cv["flip_term3"]["transversality_rel"] > 1e-3 and cv["drop_term2"]["transversality_rel"] > 1e-3)
    g.add("producer:vertex control drop Gamma(eps) I0 visible in the UV pole (3.0)", abs(cv["drop_UV_I0"]["uv_pole_residual_vs_3i_gamma"] - 3) < 1e-9)
    g.add("producer:D->4 in N0 is INVISIBLE to transversality and the UV pole (blind direction, closed by the D4 product mutation)",
          cv["D_to_4_numerator"]["transversality_rel"] < 1e-15)
    for e in K.EVENTS:
        d = I["ints"][e]
        g.le(f"producer:{e} vertex PV identities (max rel over configs)", max(c["pv_max_rel"] for c in d["configs"].values()), 1e-22)
    for r in cr["closed_orientation_partners"]:
        if "pair" in r:
            g.le(f"producer:{r['point']} orientation partners {'/'.join(r['pair'])} equal", r["rel"], 1e-15)
    for r in cr["mu_transport_mt_to_1"]:
        g.le(f"producer:{r['point']} independent mu = m_t and mu^2 = 1 runs agree (rel)", r["rel"], 1e-15)
    return out


# ======================================================================================================== kinematics
def gate_kinematics(g, I):
    out = {}
    for e in K.EVENTS:
        pt = I["points"][e]
        p1, p2 = pt["momenta_GeV"][0], pt["momenta_GeV"][1]
        cm = p1[1] == p1[2] == p2[1] == p2[2] == 0.0 and p1[3] == -p2[3] and p1[0] == p2[0]
        g.add(f"kinematics:{e} beams along +-z in the CM frame (opposite-beam reference => e^0 = 0, lab-transverse)", cm)
        g.add(f"kinematics:{e} m_t of the public point = producer m_t", pt["mt"] == I[("prod", e, "mt")]["mt"] or
              K.Fraction(pt["mt"]) == K.Fraction(I[("prod", e, "mt")]["mt"]))
        mu2 = K.Fraction(I[("prod", e, "mt")]["mt"]) ** 2
        out[e] = {"mt": pt["mt"], "mu2_mt_GeV2": float(mu2), "born_sum_GeV_minus2": I[("prod", e, "mt")]["born_sum_GeV_minus2"]}
    sb = I["sixbox"]["class_sums"]["archived_500gev"]["born_sum"]["native_born_spin_colour_sum"]
    g.le("kinematics:archived Born sum = six-box release Born (rel)",
         abs(float(I[("prod", "archived", "mt")]["born_sum_GeV_minus2"]) / sb - 1), 1e-11)
    return out


# ======================================================================================================== structure
VTYPES = ("V1", "V2", "V3", "V4")
O_MIN = {"V1": -1, "V2": -2, "V3": -1, "V4": 0}       # first order of the open one-loop vertex series
PARENT_K_MAX = {"V1": 2, "V2": 3, "V3": 2, "V4": 1}   # closed-parent order needed through product eps^+1 = 1 - O_MIN
TRIS_ZERO_HELS = tuple(range(4, 12))                  # h1 != h2 (producer helicity index bits 3, 2 = h1, h2)
ZERO_REL_TOL = Decimal("1e-24")                       # |unmasked value| / sum|cells| for a proved structural zero
ZERO_ABS = Decimal("1e-30")                           # absolute floor (GeV^-2) when the cells themselves are noise (Z4)


def structure(s):
    C32 = sorted(s["classC"], key=lambda r: r["name"])
    kinds = {r["name"]: r["vertex_type"] for r in C32}
    subf = {r["name"]: f"{r['vertex_type']}_{r['closed_parent_family']}" for r in C32}
    aggs = {"all32": [r["name"] for r in C32]}
    for v in VTYPES:
        aggs[v] = [n for n in aggs["all32"] if kinds[n] == v]
    for sf in sorted(set(subf.values())):
        aggs[sf] = [n for n in aggs["all32"] if subf[n] == sf]
    return {"graphs": aggs["all32"], "kinds": kinds, "subf": subf, "aggs": aggs,
            "ids": {r["name"]: r["id"] for r in C32}}


def zero_rule(st, g, n, comp, hsel):
    """structural-zero rule that applies to graph g at (order n, component, helicity selection), or None"""
    k = st["kinds"][g]
    if n < O_MIN[k]:
        return "Z1" if n == -2 else "Z2"
    if hsel is None and comp == "2Im" and k in ("V2", "V3"):
        return "Z3"
    if hsel is not None and st["subf"][g] == "V1_TriangleS" and hsel in TRIS_ZERO_HELS:
        return "Z4"
    return None


ZERO_RULES = {
    "Z1": "eps^-2 of V1, V3, V4 graphs (every basis): their open vertex series starts at eps^-1 (V1, V3) or eps^0 (V4) and "
          "the closed parents at eps^0, so no factorised cell has o + k = -2",
    "Z2": "eps^-1 of V4 graphs (every basis): the contact vertex series starts at eps^0",
    "Z3": "2Im of the SPIN-SUMMED V2 and V3 graphs (and of every spin-summed aggregate made only of them, e.g. all32 at "
          "eps^-2): their closed parents (H+g1, H+g2 triangles below threshold) and open vertices are Euclidean, every "
          "integral is real and the spin sum is a real trace; NOT a zero per helicity (complex polarisation phases)",
    "Z4": "every order and component of the two V1_TriangleS graphs (D1248, D1250) for the 8 helicities with h1 != h2, "
          "ONLY for the opposite-beam polarisation reference: the H-only closed triangle couples to the open line through "
          "the external gluons, and with the opposite-beam reference only eps1.eps2 survives, which vanishes for h1 != h2; "
          "with the top reference (ref_top) these helicities are nonzero",
}


# ======================================================================================================== models
def box_graphs(st):
    return st["aggs"]["V1_Box"]


def build_models(I, st, mutate=None):
    """Released models per event (mutate: optional callable(models_inputs) for mutation tests)."""
    M = {}
    for e in K.EVENTS:
        nom = I[("nominal", e)]
        base = nom
        prod = K.run_graphs(I[("prod", e, "mt")])
        deltas = {"vertex": None, "real_atoms": K.hel_delta(prod, K.run_graphs(I[("var", e, "n56")])),
                  "complex_atoms": K.hel_delta(prod, K.run_graphs(I[("var", e, "cplx_m36_m4_48")]))}
        refined = e == "archived" and len(I["box_m4"]) >= 2
        if refined:
            top, prev = I["box_m4"][-1], I["box_m4"][-2]
            base = I[("box", top)]
            rt, rp = K.run_graphs(base), K.run_graphs(I[("box", prev)])
            d = K.hel_delta({g: rt[g] for g in box_graphs(st)}, {g: rp[g] for g in box_graphs(st)})
            deltas["complex_atoms"].update(d)
        deltas["vertex"] = K.vq_delta(base)
        if I.get(("v3third", e)):
            # second vertex-moment method: producer replay with the V3 moments replaced by the independent evaluation
            deltas["vertex_method"] = K.hel_delta(K.run_graphs(I[("v3third", e)]), K.run_graphs(nom))
        B = K.run_graphs(base)
        inp = {"event": e, "base": B, "scale": K.cell_scale(base), "deltas": deltas, "kinds": st["kinds"],
               "model_terms": dict(MODEL_TERMS.get(e, {})), "base_run": base, "refined_box": refined}
        if mutate:
            mutate(inp, I, st)
        m = K.Model(e, inp["base"], inp["scale"], inp["deltas"], inp["kinds"], inp["model_terms"])
        m.refined_box, m.base_run = refined, inp["base_run"]
        M[e] = m
    return M


MODEL_TERMS = {}     # event -> graph -> kappa; filled only where the evidence requires it (see gate_reviewer_coverage)


def released_cell(m, st, graphs, hsel, scale, tag):
    """Cell with structural zeros applied: per order n -> per component dict(value, u_cons, u_signed, quad parts, round,
    zero rule)."""
    raw = m.cell(graphs, hsel, scale, tag)
    out = {}
    for n in K.ORDERS:
        rec = raw[n]
        out[n] = {}
        for c in K.COMPS:
            rules = [zero_rule(st, g, n, c, hsel) for g in graphs]
            zr = "+".join(sorted(set(rules))) if all(rules) else None
            v = rec["value"].comp(c)
            qg = {s: rec["sources"][s]["graph"][c] for s in rec["sources"]}
            qs = {s: rec["sources"][s]["signed"][c] for s in rec["sources"]}
            rnd = rec["round"]
            if zr:
                out[n][c] = {"value": Decimal(0), "unmasked": v, "zero": zr, "u_cons": Decimal(0), "u_signed": Decimal(0),
                             "quad_graph": {s: Decimal(0) for s in qg}, "quad_signed": {s: Decimal(0) for s in qs},
                             "round": Decimal(0)}
            else:
                out[n][c] = {"value": v, "zero": None, "u_cons": sum(qg.values()) + rnd, "u_signed": sum(qs.values()) + rnd,
                             "quad_graph": qg, "quad_signed": qs, "round": rnd}
    return out


def block_scale(m, st, graphs, hsel, scale, tag):
    """sum over graphs of |component| (block denominator) per order and component"""
    out = {n: {c: Decimal(0) for c in K.COMPS} for n in K.ORDERS}
    for g in graphs:
        src = m.value_tot(g, scale, tag) if hsel is None else m.value_hel(g, hsel, scale, tag)
        for n in K.ORDERS:
            for c in K.COMPS:
                if not zero_rule(st, g, n, c, hsel):
                    out[n][c] += abs(src.get(n, K.C()).comp(c))
    return out


def build_tables(M, st, hel_aggs=("all32", "V1", "V2", "V3", "V4"), with_graph_hel=True):
    """All released cells.  key (event, scale, tag, agg, hsel) -> released_cell + block scale"""
    T = {}
    aggs = st["aggs"]
    for e, m in M.items():
        for sc in K.SCALES:
            for tag in K.TAGS:
                for a, gs in list(aggs.items()) + [(g, [g]) for g in st["graphs"]]:
                    hs = [None]
                    if a in aggs and (a in hel_aggs or a.startswith("V") and "_" in a):
                        hs += list(range(16))
                    if a not in aggs and with_graph_hel:
                        hs += list(range(16))
                    for h in hs:
                        cell = released_cell(m, st, gs, h, sc, tag)
                        bs = block_scale(m, st, gs, h, sc, tag)
                        for n in K.ORDERS:
                            for c in K.COMPS:
                                cell[n][c]["block"] = bs[n][c]
                        T[(e, sc, tag, a, h)] = cell
    return T


# ======================================================================================================== replays
def _leaves(x):
    if isinstance(x, dict):
        for k in sorted(x):
            yield from _leaves(x[k])
    elif isinstance(x, list):
        for y in x:
            yield from _leaves(y)
    else:
        yield x


def gate_replays(g, I, st):
    """warm factorised replays: bit identity with production, closure of the factorised cells, refinement scope"""
    out = {}
    for e in K.EVENTS:
        nom, prod = I[("nominal", e)], I[("prod", e, "mt")]
        same = all(nom["graphs"][n][f"helicity_{t}"] == prod["graphs"][n][f"helicity_{t}"] and
                   nom["graphs"][n]["parent_2B_M1_raw_helicity"] == prod["graphs"][n]["parent_2B_M1_raw_helicity"]
                   for n in st["graphs"] for t in K.TAGS if "parent_2B_M1_raw_helicity" in prod["graphs"][n]) and all(
            nom["graphs"][n][f"helicity_{t}"] == prod["graphs"][n][f"helicity_{t}"] for n in st["graphs"] for t in K.TAGS)
        g.add(f"replay:{e} warm nominal replay = production, every graph x helicity x measure (and parent) bit for bit", same)
        diffs = []
        for n in st["graphs"]:
            for key in ("raw", "exp", "parent_2B_M1_raw"):
                if key in prod["graphs"][n]:
                    diffs += [(x, y) for x, y in zip(_leaves(prod["graphs"][n][key]), _leaves(nom["graphs"][n][key])) if x != y]
        mx = max((max(abs(float(x)), abs(float(y))) for x, y in diffs), default=0.0)
        g.le(f"replay:{e} spin-summed/parent entries that differ ({len(diffs)}) are all structural-zero noise (max |v|, GeV^-2)", mx, 1e-30)
        out.setdefault("noise_differences", {})[e] = {"count": len(diffs), "max_abs": mx}
        g.add(f"replay:{e} replay ran the pinned producer run_c.py", nom["release_export"]["producer_run_c_sha256"] ==
              "c8ccaf6fc8d5a49ff0aa29178530e8fd7be42c54a8fef10e1106e04d75024e28" and not nom["release_export"]["vertex_numerator_d4"])
        g.le(f"replay:{e} factorised cells close on the per-helicity series (max abs, GeV^-2)", nom["factorised_closure_max_abs"], 1e-30)
        # factorised cells reproduce the per-helicity series of the run
        cs, rg = K.cells_sum(nom), K.run_graphs(nom)
        mx = max(abs((cs[n][t][h].get(o, K.C()) - rg[n][t]["hel"][h].get(o, K.C())).abs())
                 for n in st["graphs"] for t in K.TAGS for h in range(16) for o in K.ORDERS)
        g.le(f"replay:{e} sum_(o+k=n) C(o,k) = stored helicity series (float64 storage, max abs)", mx, 1e-21)
        out[e] = {"closure_max_abs": nom["factorised_closure_max_abs"], "cells_vs_float64_storage_max_abs": float(mx)}
    seq = I["box_m4"]
    g.add("refinement:archived box sequence has at least two levels (m4 = 64 replay check + finer)", len(seq) >= 2, seq)
    if 64 in seq:
        r64, nom = I[("box", 64)], I[("nominal", "archived")]
        g.add("refinement:m4 = 64 re-evaluation reproduces production for all 32 graphs x helicities bit for bit",
              all(r64["graphs"][n][f"helicity_{t}"] == nom["graphs"][n][f"helicity_{t}"] for n in st["graphs"] for t in K.TAGS))
    if len(seq) >= 2:
        top = I[("box", seq[-1])]
        nom = I[("nominal", "archived")]
        nb = [n for n in st["graphs"] if n not in box_graphs(st)]
        g.add(f"refinement:m4 = {seq[-1]} changes ONLY the six V1_Box graphs (other 26 bit-identical)",
              all(top["graphs"][n]["helicity_raw"] == nom["graphs"][n]["helicity_raw"] and
                  top["graphs"][n]["helicity_exp"] == nom["graphs"][n]["helicity_exp"] for n in nb))
        g.add(f"refinement:m4 = {seq[-1]} changes every box graph", all(
            top["graphs"][n]["helicity_raw"] != nom["graphs"][n]["helicity_raw"] for n in box_graphs(st)))
        for lvl in seq:
            meta = I.get(("box_meta", lvl)) or {}
            out.setdefault("box_levels", {})[lvl] = {k: meta.get(k) for k in ("m4", "m", "refined_atoms", "seconds", "peak_rss_MiB")}
    return out


# ======================================================================================================== zeros
def gate_zeros(g, I, st, M):
    """prove every structural zero numerically in its basis BEFORE masking, and refute the bases where it is not a zero"""
    out = {"rules": ZERO_RULES, "counts": {}, "counterexamples": {}}
    for e, m in M.items():
        sc = K.cell_scale(m.base_run)
        fac = m.base_run["factorised"]
        # Z1/Z2: no factorised cell below the vertex threshold, and stored series exactly 0
        bad = [(n, h) for n in st["graphs"] for t in K.TAGS for h in range(16)
               for key in fac[n][t][h] if int(key.split(",")[0]) < O_MIN[st["kinds"][n]]]
        exact = all(m.base[n][t]["hel"][h].get(o, K.C()).abs() == 0 and m.base[n][t]["tot"][o].abs() == 0
                    for n in st["graphs"] for t in K.TAGS for h in range(16) for o in K.ORDERS if o < O_MIN[st["kinds"][n]])
        g.add(f"zeros:{e} Z1/Z2 no factorised cell with o < o_min(vertex) and the stored series are exactly 0", not bad and exact)
        # Z3: spin-summed 2Im of V2/V3 at noise level; the helicity Im is NOT zero
        worst, cnt = Decimal(0), 0
        for n in st["graphs"]:
            if st["kinds"][n] not in ("V2", "V3"):
                continue
            for t in K.TAGS:
                for o in K.ORDERS:
                    s = sum((sc[n]["raw"][h][o] for h in range(16)), Decimal(0))
                    if s:
                        worst = max(worst, abs(m.base[n][t]["tot"][o].im) / s)
                        cnt += 1
        g.le(f"zeros:{e} Z3 spin-summed |Im| of V2/V3 graphs / sum|cells| ({cnt} cells)", worst, ZERO_REL_TOL)
        hel_nz = [(n, K.HELS[h], o) for n in st["graphs"] if st["kinds"][n] in ("V2", "V3") for h in range(16) for o in K.ORDERS
                  if sc[n]["raw"][h][o] and abs(m.base[n]["raw"]["hel"][h].get(o, K.C()).im) > Decimal("1e-6") * sc[n]["raw"][h][o]]
        g.add(f"zeros:{e} Z3 is NOT a helicity zero: V2/V3 helicity Im is O(1) relative in many cells (never masked)",
              len(hel_nz) > 100, len(hel_nz))
        out["counterexamples"][e] = {"V2_V3_helicity_Im_nonzero_cells": len(hel_nz)}
        # Z4: TriangleS h1 != h2 zero at the beam reference only
        tri = st["aggs"]["V1_TriangleS"]
        w4 = max(m.base[n][t]["hel"][h].get(o, K.C()).abs() for n in tri for t in K.TAGS for h in TRIS_ZERO_HELS for o in K.ORDERS)
        cs_tri = max(sc[n]["raw"][h][o] for n in tri for h in TRIS_ZERO_HELS for o in K.ORDERS)
        typ = min(sc[n]["raw"][h][o] for n in tri for h in range(16) if h not in TRIS_ZERO_HELS for o in K.ORDERS if o >= -1)
        g.le(f"zeros:{e} Z4 V1_TriangleS h1 != h2: max |value| and max sum|cells| at the beam reference (GeV^-2; the other "
             f"helicities have sum|cells| >= {float(typ):.1e})", max(w4, cs_tri), ZERO_ABS)
        rt = K.run_graphs(I[("var", e, "ref_top")])
        mn = min(rt[n]["raw"]["hel"][h][o].abs() for n in tri for h in TRIS_ZERO_HELS for o in K.ORDERS if o >= -1)
        g.add(f"zeros:{e} Z4 is reference specific: the same helicities are nonzero with the top reference (min |value|)",
              mn > Decimal("1e-12"), float(mn))
        out["counts"][e] = {"Z4_cell_scale_sum": float(cs_tri), "Z4_ref_top_min_abs": float(mn)}
    # regression: D2835 (V2) authors 1 TeV raw first helicity eps^-2 Im = +1.02015798e-10 (undoubled)
    v = M["authors1TeV"].base["D2835"]["raw"]["hel"][0][-2].im
    g.add("zeros:regression D2835 authors1TeV raw ---- eps^-2 Im = +1.02015798e-10 (undoubled), NOT masked",
          abs(v - Decimal("1.02015798e-10")) < Decimal("5e-19") and zero_rule(st, "D2835", -2, "2Im", 0) is None, float(v))
    return out


# ======================================================================================================== transport
def gate_transport(g, I, st, M):
    """exp = e^{2 gamma eps} raw and mu^2 = 1 = exact transport of mu = m_t, checked against the producer's DIRECT runs;
    calibrates RHO (rounding allowance) from the per graph x helicity residuals"""
    out = {}
    for e in K.EVENTS:
        m = M[e]
        nom = K.run_graphs(I[("nominal", e)])
        scl = K.cell_scale(I[("nominal", e)])
        direct = K.run_graphs(I[("prod", e, "mu1")])
        worst, worst_tot, wexp = Decimal(0), Decimal(0), Decimal(0)
        for tag in K.TAGS:
            T = m.T[("mu1", tag)]
            Te = m.T[("mt", tag)]
            for n_ in st["graphs"]:
                for h in range(16):
                    tr = K.transport(nom[n_]["raw"]["hel"][h], T)
                    sc = K.transport_abs(scl[n_]["raw"][h], T)
                    for o in K.ORDERS:
                        if sc[o]:
                            d = tr[o] - direct[n_][tag]["hel"][h].get(o, K.C())
                            worst = max(worst, max(abs(d.re), abs(d.im)) / sc[o])
                    if tag == "exp":
                        tx = K.transport(nom[n_]["raw"]["hel"][h], Te)
                        sx = K.transport_abs(scl[n_]["raw"][h], Te)
                        for o in K.ORDERS:
                            if sx[o]:
                                d = tx[o] - nom[n_]["exp"]["hel"][h].get(o, K.C())
                                wexp = max(wexp, max(abs(d.re), abs(d.im)) / sx[o])
                tr = K.transport(nom[n_]["raw"]["tot"], T)
                for o in K.ORDERS:
                    s = sum((K.transport_abs(scl[n_]["raw"][h], T)[o] for h in range(16)), Decimal(0))
                    if s:
                        d = tr[o] - direct[n_][tag]["tot"][o]
                        worst_tot = max(worst_tot, max(abs(d.re), abs(d.im)) / s)
        g.le(f"transport:{e} direct mu^2 = 1 run vs exact transport, per graph x helicity / sum|cells| (<= RHO)", worst, K.RHO)
        g.le(f"transport:{e} direct mu^2 = 1 run vs exact transport, spin-summed / sum|cells| (<= RHO)", worst_tot, K.RHO)
        g.le(f"transport:{e} stored exp = e^(2 gamma eps) x stored raw, per graph x helicity / sum|cells| (<= RHO)", wexp, K.RHO)
        out[e] = {"mu1_direct_minus_transport_over_cells": float(worst), "spin_summed": float(worst_tot),
                  "exp_minus_e2gamma_raw_over_cells": float(wexp), "RHO": K.RHO,
                  "ln_mu2_over_mt2_mu1": float(-2 * K.Decimal(K.mt_of(e).numerator / K.mt_of(e).denominator).ln())}
    return out


# ======================================================================================================== anchors
def _sixbox_two_born_R(I, e, order, who):
    ev = {"archived": "archived_500gev", "authors1TeV": "authors_1tev"}[e]
    cs = I["sixbox"]["class_sums"][ev]
    born = Decimal(repr(cs["born_sum"]["native_born_spin_colour_sum"]))
    re_, im_ = cs["orders"][f"eps{order}"]["central"][who]
    return K.C(2 * born * Decimal(repr(re_)), 2 * born * Decimal(repr(im_)))


def parent_series(run, graphs, h=None):
    out = {}
    for n_ in graphs:
        src = run["graphs"][n_]["parent_2B_M1_raw"] if h is None else run["graphs"][n_]["parent_2B_M1_raw_helicity"][h]
        if isinstance(src, dict) and "complex" in src:
            src = src["complex"]
        for k, (re_, im_) in src.items():
            out[int(k)] = out.get(int(k), K.C()) + K.C(K.D(re_), K.D(im_))
    return out


def gate_box_anchor(g, I, st, M):
    """three-way closed-parent box anchor: producer six V1-box parents vs the public six-box release (native, its
    producer, its reviewer) and the independent review's 2D box.  Like for like: spin summed, gauge (lab-transverse =
    opposite-beam reference in the CM frame), 2 Born R, mu = m_t, single-loop measure: raw x e^{gamma_E eps}."""
    out = {}
    eg = [Decimal(1), K.GAMMA_E, K.GAMMA_E ** 2 / 2, K.GAMMA_E ** 3 / 6]
    for e in K.EVENTS:
        runs = {"production": I[("nominal", e)]}
        if e == "archived":
            for lvl in I["box_m4"]:
                runs[f"box_m4_{lvl}"] = I[("box", lvl)]
        rec = {}
        for label, run in runs.items():
            P = parent_series(run, box_graphs(st))
            Pexp = {n: sum((P[n - j].scale(eg[j]) for j in range(4) if n - j in P), K.C()) for n in range(4)}
            r = {}
            for o in (0, 1, 2):
                H = _sixbox_two_born_R(I, e, o, "native")
                r[f"eps{o}"] = {"producer_1Lexp": [float(Pexp[o].re), float(Pexp[o].im)],
                                "sixbox_native_2BornR": [float(H.re), float(H.im)],
                                "rel_vs_native": float((Pexp[o] - H).abs() / H.abs()),
                                "rel_raw_vs_native_UNLIKE_measure": float((P[o] - H).abs() / H.abs())}
                for who in ("producer", "reviewer"):
                    Hw = _sixbox_two_born_R(I, e, o, who)
                    r[f"eps{o}"][f"rel_vs_sixbox_{who}"] = float((Pexp[o] - Hw).abs() / Hw.abs())
                h6 = I["anchors_review"]["events"][e]["box_6"][f"eps^{o}"]["h6_review_2BM"]
                h6 = K.C(K.D(h6[0]), K.D(h6[1]))
                r[f"eps{o}"]["rel_vs_h6_full_digits_review_copy"] = float((Pexp[o] - h6).abs() / h6.abs())
                r[f"eps{o}"]["h6_review_copy_vs_public_12digit_rel"] = float((h6 - H).abs() / H.abs())
            rec[label] = r
        rv = I["anchors_review"]["events"][e]["box_6"]
        for o in (0, 1, 2):
            ours = rv[f"eps^{o}"]["ours_2BM_raw"]
            ours = K.C(K.D(ours[0]), K.D(ours[1]))
            rec.setdefault("independent_review_2D_box_raw", {})[f"eps{o}"] = [float(ours.re), float(ours.im)]
        # the review's own box in the 1L-exp measure vs six-box (its archived "rel_ours_1Lexp_vs_h6")
        rec["review_rel_ours_1Lexp_vs_h6"] = {f"eps{o}": rv[f"eps^{o}"]["rel_ours_1Lexp_vs_h6"] for o in (0, 1, 2)}
        rec["review_rel_prod_vs_h6_AS_ARCHIVED"] = {f"eps{o}": rv[f"eps^{o}"]["rel_prod_vs_h6"] for o in (0, 1, 2)}
        base_label = list(runs)[-1]
        for o in (0, 1, 2):
            g.le(f"box-anchor:{e} released producer box parents ({base_label}) vs six-box native, eps^{o}, like for like (rel)",
                 rec[base_label][f"eps{o}"]["rel_vs_native"], 1e-6)
        g.le(f"box-anchor:{e} six-box native vs its reviewer at eps^0..2 (consistency of the anchor, rel)",
             max(I["sixbox"]["class_sums"][{"archived": "archived_500gev", "authors1TeV": "authors_1tev"}[e]]["orders"][f"eps{o}"]
                 ["central"]["reviewer_minus_native_rel"] for o in (0, 1, 2)), 1e-10)
        out[e] = rec
    a = out["archived"]["production"]
    g.add("box-anchor:archived FROZEN production box misses 1e-6 at eps^2 like for like (documented before value)",
          a["eps2"]["rel_vs_native"] > 1e-6, a["eps2"]["rel_vs_native"])
    g.add("box-anchor:coordinator readback reproduced (archived production, like for like, eps^0..2: 1.2498889345e-7, "
          "3.5930709834e-7, 1.2475763378e-6) against the review's full-digit six-box copy",
          all(abs(a[f"eps{o}"]["rel_vs_h6_full_digits_review_copy"] / x - 1) < 1e-6 for o, x in
                                                   ((0, 1.2498889345e-7), (1, 3.5930709834e-7), (2, 1.2475763378e-6))))
    b = out["authors1TeV"]["production"]
    g.add("box-anchor:coordinator readback reproduced (authors 1 TeV: 2.3021419198e-12, 1.5306290325e-12, 2.8274835355e-12) "
          "against the review's full-digit copy (the public results.json carries 12 digits)",
          all(abs(b[f"eps{o}"]["rel_vs_h6_full_digits_review_copy"] / x - 1) < 1e-4 for o, x in
              ((0, 2.3021419198e-12), (1, 1.5306290325e-12), (2, 2.8274835355e-12))))
    g.add("box-anchor:the review's 'rel_prod_vs_h6' at eps^1, eps^2 compares UNLIKE measures (raw vs 1L exp): > 1e-2",
          out["archived"]["review_rel_prod_vs_h6_AS_ARCHIVED"]["eps1"] > 1e-2)
    return out


MADLOOP_MAP = {"Box": ("V1_Box", 1), "TriangleS": ("V1_TriangleS", 1), "TriangleR1": ("V1_TriangleR1", 1),
               "TriangleR2": ("V1_TriangleR2", 1), "ComptonR1": ("V2_TriangleR1", 1), "ComptonR2": ("V2_TriangleR2", 1)}


def gate_madloop(g, I, st):
    """external MadLoop closed-H one-loop classes (eps^0) vs the producer's closed parents, per helicity and summed.
    Map: Box = six V1-box parents; TriangleS = D1248 + D1250; TriangleR1 (closed H+g1) = D1511 + D1513; TriangleR2
    (H+g2) = D1428 + D1430; ComptonR1/R2 'full' = the four H+g1 / H+g2 V2 parents (the V3 parents are the same functions)."""
    out = {}
    pt = {"archived": "archived", "authors1TeV": "authors"}
    for e in K.EVENTS:
        run = I[("nominal", e)] if e != "archived" or len(I["box_m4"]) < 2 else I[("box", I["box_m4"][-1])]
        rows = {(r["class"], r["helicity"]): r for r in I["madloop"] if r["point"] == pt[e]}
        worst = {}
        for cls, (sf, _) in MADLOOP_MAP.items():
            gs = st["aggs"][sf]
            for hl in ["sum"] + K.HELS:
                r = rows.get((cls, hl))
                if r is None:
                    continue
                ml = K.C(Decimal(r["full_re"]), Decimal(r["full_im"]))
                P = parent_series(run, gs, None if hl == "sum" else K.HELS.index(hl))[0]
                tot = parent_series(run, gs)[0]
                d = (P - ml).abs() / max(ml.abs(), tot.abs() * Decimal("1e-3"))
                worst[cls] = max(worst.get(cls, Decimal(0)), d)
        for cls, w in worst.items():
            g.le(f"madloop:{e} {cls} closed parent eps^0, 16 helicities + sum (rel)", w, 1e-9 if cls in ("Box",) else 1e-10)
        # V3 parents coincide with V2 parents (same closed functions)
        p2 = sorted(float(parent_series(run, [n])[0].re) for n in st["aggs"]["V2"])
        p3 = sorted(float(parent_series(run, [n])[0].re) for n in st["aggs"]["V3"])
        g.add(f"madloop:{e} the eight V3 parents are the eight V2 parents (Compton anchors cover V3)", p2 == p3)
        out[e] = {k: float(v) for k, v in worst.items()}
    return out


# ======================================================================================================== reviewer
REV_ROUND = Decimal("1e-15")   # reviewer rounding allowance relative to the complex magnitude of its value (calibration only)
V3_REVIEWER_GAP_REL = Decimal("1e-9")   # a V3 gap is attributed to the reviewer only if it is this small (observed <= 1.9e-10)
REV_SPREAD_FACTOR = 2          # error of the reviewer's finer level <= 2 x |N120 - N96| (contraction ratio <= 2/3 per step)


def _blind(I, e, variant):
    return I["blind"]["events"][e][variant]["by_graph"]


def reviewer_values(I, st, e):
    """graph -> n -> comp -> (r, u_rev, provenance).  V2 eps^0 = frozen production + the post-unblind refined
    diff (the blind V2 eps^0/eps^1 carried a 6.6e-8/5.5e-7 Gauss-Legendre endpoint error, replaced after unblinding);
    V2 eps^1 has no refined per-graph value and is not compared."""
    b120, b96 = _blind(I, e, "mt_beam"), _blind(I, e, "mt_beam_N96")
    prod = I[("prod", e, "mt")]["graphs"]
    aud = {x["name"]: x for x in I["audit"]["comparisons"][e]["per_graph_eps0_mt_raw"]}
    out = {}
    for n_ in st["graphs"]:
        gid = st["ids"][n_]
        out[n_] = {}
        for o in K.ORDERS:
            out[n_][o] = {}
            x120, x96 = b120[gid]["raw"][f"eps^{o}"], b96[gid]["raw"][f"eps^{o}"]
            mag = (Decimal(repr(x120["2Re"])) ** 2 + Decimal(repr(x120["2Im"])) ** 2).sqrt()
            for c, key in (("2Re", "2Re"), ("2Im", "2Im")):
                r = Decimal(repr(x120[key]))
                r96 = Decimal(repr(x96[key]))
                ur = REV_SPREAD_FACTOR * abs(r - r96) + REV_ROUND * mag
                prov = "blind N120 (2 x spread N120-N96)"
                if st["kinds"][n_] == "V2" and o == 0:
                    pv = K.D(prod[n_]["raw"]["two_re_20digits" if c == "2Re" else "two_im_20digits"]["0"])
                    r = pv + Decimal(repr(aud[n_]["diff_2Re" if c == "2Re" else "diff_2Im"]))
                    ur = REV_ROUND * mag
                    r96 = None
                    prov = "post-unblind refined V2 (exact tanh-sinh C0_V2)"
                elif st["kinds"][n_] == "V2" and o == 1:
                    r, ur, r96, prov = None, None, None, "not compared: blind V2 eps^1 carries the replaced 5.5e-7 endpoint error"
                out[n_][o][c] = (r, ur, prov, r96)
    return out


def gate_reviewer(g, I, st, M, T):
    """calibration (NOT certification) of the released uncertainties against the independent review"""
    out = {}
    for e in K.EVENTS:
        R = reviewer_values(I, st, e)
        rows, fails, toward = [], [], []
        for n_ in st["graphs"]:
            cell = T[(e, "mt", "raw", n_, None)]
            for o in K.ORDERS:
                for c in K.COMPS:
                    r, ur, prov, r96 = R[n_][o][c]
                    rec = cell[o][c]
                    if r is None:
                        continue
                    if r96 is not None and r96 != r and abs(rec["value"] - r) > rec["u_cons"] + REV_ROUND * abs(r):
                        toward.append((n_, o, c, abs(r96 - rec["value"]) > abs(r - rec["value"])))
                    p = rec["value"]
                    d = abs(p - r) if not rec["zero"] else abs(r)
                    lim = rec["u_cons"] + ur + (Decimal("1e-28") if rec["zero"] else 0)
                    ok = d <= lim
                    rows.append({"graph": n_, "type": st["kinds"][n_], "order": o, "comp": c, "abs_diff": d, "u_release": rec["u_cons"],
                                 "u_reviewer": ur, "ratio": (d / lim) if lim else None, "covered": ok, "reviewer_value": prov})
                    if not ok:
                        fails.append(rows[-1])
        worst = max(rows, key=lambda x: x["ratio"] or 0)
        # resolution of uncovered V3 cells by the third, method-independent moment evaluation
        third = I["third_moments"].get(e)
        tm = max((c["max_rel"] for c in third["configs"] if c["type"] == "V3"), default=None) if third else None
        swap = K.run_graphs(I[("v3third", e)]) if I.get(("v3third", e)) else None
        nomg = K.run_graphs(I[("nominal", e)])
        explained, unexplained = [], []
        for f in fails:
            if f["type"] == "V3" and swap is not None:
                sh = abs((swap[f["graph"]]["raw"]["tot"][f["order"]] - nomg[f["graph"]]["raw"]["tot"][f["order"]]).comp(f["comp"]))
                cv = T[(e, "mt", "raw", f["graph"], None)][f["order"]]
                mag = (cv["2Re"]["value"] ** 2 + cv["2Im"]["value"] ** 2).sqrt()
                f["rel_to_complex_value"] = float(f["abs_diff"] / mag) if mag else None
                if 10 * sh < f["abs_diff"] and mag and f["abs_diff"] <= V3_REVIEWER_GAP_REL * mag:
                    f["resolved_by"] = (f"independent V3 moments (third method, max rel {tm:.1e}) move the producer graph by "
                                        f"{float(sh):.2e} << |release - reviewer| = {float(f['abs_diff']):.2e}: the gap is on the reviewer side")
                    explained.append(f)
                    continue
            unexplained.append(f)
        if swap is not None:
            g.add(f"reviewer:{e} the third-moment replay changes only the V3 graphs", all(
                I[("v3third", e)]["graphs"][x]["helicity_raw"] == I[("nominal", e)]["graphs"][x]["helicity_raw"]
                for x in st["graphs"] if st["kinds"][x] != "V3"))
        if third:
            g.le(f"reviewer:{e} third evaluation (mpmath 2-D tanh-sinh) of all V3 vertex moments vs producer (max rel)", tm, 1e-12)
        g.add(f"reviewer:{e} every cell NOT covered by u_release + u_reviewer is resolved by the third evaluation "
              f"(uncovered {len(fails)}, resolved {len(explained)})", not unexplained,
              [(f["graph"], f["order"], f["comp"], float(f["abs_diff"]), float(f["u_release"]), float(f["u_reviewer"])) for f in unexplained[:12]])
        g.add(f"reviewer:{e} where |release - reviewer| exceeds u_release, the reviewer's N96 -> N120 sequence moves TOWARD "
              f"the release ({len(toward)} cells)", all(x[3] for x in toward),
              [x[:3] for x in toward if not x[3]][:10])
        out[e] = {"cells": len(rows), "uncovered": [{k: jsonable(v) for k, v in f.items()} for f in fails],
                  "worst": {k: jsonable(v) for k, v in worst.items()},
                  "by_type_max_ratio": {v: float(max((x["ratio"] or 0) for x in rows if x["type"] == v)) for v in VTYPES}}
        # helicities of all32 (blind helicities_raw; V2 part carries the blind endpoint error at eps^0, eps^1)
        hb = I["blind"]["events"][e]["mt_beam"]["all32"]["helicities_raw"]
        hw = Decimal(0)
        for h in range(16):
            cell = T[(e, "mt", "raw", "all32", h)]
            for o in (-2, -1):
                x = hb[K.HELS[h]][f"eps^{o}"]
                mag = (Decimal(repr(x["2Re"])) ** 2 + Decimal(repr(x["2Im"])) ** 2).sqrt()
                for c in K.COMPS:
                    r = Decimal(repr(x[c]))
                    hw = max(hw, abs(cell[o][c]["value"] - r) / mag)
        out[e]["all32_helicity_poles_max_rel"] = float(hw)
        g.le(f"reviewer:{e} all32 x 16 helicities, eps^-2 and eps^-1, release vs blind (rel to |complex value|)", hw, HEL_POLE_TOL[e])
    return out


HEL_POLE_TOL = {"archived": 1e-6, "authors1TeV": 1e-6}


def gate_reference(g, I, st, M):
    """polarisation-reference dependence (gauge-dependent class) in both events; producer vs review ref_top"""
    out = {}
    for e in K.EVENTS:
        rt = K.run_graphs(I[("var", e, "ref_top")])
        base = M[e].base
        rb = _blind(I, e, "mt_ref_top")
        refbad = []
        all_b = sum((base[n]["raw"]["tot"][0] for n in st["graphs"]), K.C())
        all_t = sum((rt[n]["raw"]["tot"][0] for n in st["graphs"]), K.C())
        shift = (all_t - all_b).abs() / all_b.abs()
        g.add(f"reference:{e} all32 eps^0 depends on the polarisation reference (> 1e-3 relative; gauge-dependent class)",
              shift > Decimal("1e-3"), float(shift))
        worst = Decimal(0)
        for n_ in st["graphs"]:
            gid = st["ids"][n_]
            for o in (-1, 0):
                if st["kinds"][n_] == "V2" and o == 0:
                    continue
                sc = sum((rt[x]["raw"]["tot"][o].abs() for x in st["aggs"][st["subf"][n_]]), Decimal(0)) * 2
                for c in K.COMPS:
                    r = Decimal(repr(rb[gid]["raw"][f"eps^{o}"][c]))
                    p = rt[n_]["raw"]["tot"][o].comp(c)
                    if sc:
                        worst = max(worst, abs(p - r) / sc)
                        if abs(p - r) / sc > Decimal("1e-6"):
                            refbad.append((n_, o, c, float(p), float(r)))
        g.le(f"reference:{e} producer ref_top vs blind review ref_top, every graph, eps^-1 and eps^0 (block rel; V2 eps^0 excluded)",
             worst, 1e-6) or print("   ref_top mismatches", refbad[:6])
        out[e] = {"all32_eps0_rel_shift_ref_top_vs_beam": float(shift), "ref_top_producer_vs_review_block_rel": float(worst),
                  "by_type_eps0_2Re": {v: [float(sum((base[n]["raw"]["tot"][0].comp("2Re") for n in st["aggs"][v]), Decimal(0))),
                                           float(sum((rt[n]["raw"]["tot"][0].comp("2Re") for n in st["aggs"][v]), Decimal(0)))]
                                       for v in VTYPES}}
    return out


# ======================================================================================================== error model
def gate_masking(g, T, M, st):
    """every masked (structural-zero) cell must be zero in that basis/aggregation BEFORE masking"""
    worst, n = Decimal(0), 0
    for (e, sc, tag, a, h), cell in T.items():
        gs = st["aggs"].get(a, [a])
        for o in K.ORDERS:
            for c in K.COMPS:
                rec = cell[o][c]
                if rec["zero"]:
                    n += 1
                    s = sum((K.transport_abs(M[e].scale[x]["raw"][hh], M[e].T[(sc, tag)])[o]
                             for x in gs for hh in (range(16) if h is None else [h])), Decimal(0))
                    worst = max(worst, abs(rec["unmasked"]) / max(s * ZERO_REL_TOL, ZERO_ABS))
    g.le(f"masking:every masked cell ({n}) is a proved zero in its basis and aggregation (|unmasked| / max(1e-24 sum|cells|, "
         f"1e-30 GeV^-2))", worst, 1)
    return {"masked_cells": n, "max_unmasked_over_cells": float(worst)}


STORAGE_REL = Decimal("1e-15")    # float64 storage of the helicity values (2^-52 each, summed), per sum|components|


def gate_error_identity(g, I, st, M, T):
    """the signed source of an aggregate equals the transported component of the difference of the class sums of the two
    runs, computed here from the spin-summed series directly (detects magnitudes-before-transport and lost correlations)"""
    worst = Decimal(0)
    for e in K.EVENTS:
        m = M[e]
        prod = K.run_graphs(I[("prod", e, "mt")])
        var = K.run_graphs(I[("var", e, "cplx_m36_m4_48")])
        pairs = {x: (prod[x], var[x]) for x in st["graphs"]}
        if m.refined_box:
            seq = I["box_m4"]
            top, prev = K.run_graphs(I[("box", seq[-1])]), K.run_graphs(I[("box", seq[-2])])
            pairs.update({x: (top[x], prev[x]) for x in box_graphs(st)})
        for a in ("all32",) + VTYPES:
            gs = st["aggs"][a]
            d = {}
            for x in gs:
                d = K.sadd(d, K.sadd(pairs[x][0]["raw"]["tot"], pairs[x][1]["raw"]["tot"], -1))
            for sc in K.SCALES:
                for tag in K.TAGS:
                    tr = K.transport(d, m.T[(sc, tag)])
                    cell = T[(e, sc, tag, a, None)]
                    for o in K.ORDERS:
                        for c in K.COMPS:
                            if cell[o][c]["zero"]:
                                continue
                            want = abs(tr[o].comp(c))
                            got = cell[o][c]["quad_signed"]["complex_atoms"]
                            worst = max(worst, abs(want - got) / (Decimal("1e-6") * want + STORAGE_REL * cell[o][c]["block"]
                                                                  + Decimal("1e-30")))
    g.le("error-model:signed complex-atom source = |component of the transported class-sum difference of the two runs| "
         "(|want - got| / (1e-6 want + 1e-15 sum|components|): spin-summed 20-digit series vs float64 helicity storage)", worst, 1)
    bad = [k for k, cell in T.items() for o in K.ORDERS for c in K.COMPS
           if cell[o][c]["u_signed"] > cell[o][c]["u_cons"] * (1 + Decimal("1e-40"))]
    g.add("error-model:u_signed <= u_conservative in every released cell (50-digit arithmetic, 1e-40 relative)", not bad, len(bad))
    return {"identity_max_rel": float(worst)}


def gate_refinement_coverage(g, I, st, M):
    """the error model applied to the FROZEN m4 = 64 archived box values must cover the actual change to the refined
    values (and every finer level must lie inside the previous level's band)"""
    out = {}
    if len(I["box_m4"]) < 2:
        return out
    seq = I["box_m4"]
    runs = {lvl: K.run_graphs(I[("box", lvl)]) for lvl in seq}
    prod = K.run_graphs(I[("prod", "archived", "mt")])
    cp = K.run_graphs(I[("var", "archived", "cplx_m36_m4_48")])
    top = seq[-1]
    rows = []
    for lvl in seq[:-1]:
        for x in box_graphs(st):
            for o in K.ORDERS:
                ch = runs[top][x]["raw"]["tot"][o] - runs[lvl][x]["raw"]["tot"][o]
                old = prod[x]["raw"]["tot"][o] - cp[x]["raw"]["tot"][o]     # producer's own m4 64 - 48 variation
                for c in K.COMPS:
                    rows.append({"level": lvl, "graph": x, "order": o, "comp": c, "change_to_top": float(ch.comp(c)),
                                 "old_variation_64_vs_48": float(old.comp(c)),
                                 "covered": abs(ch.comp(c)) <= abs(old.comp(c)) + Decimal("1e-28")})
    unc = [r for r in rows if r["level"] == 64 and not r["covered"]]
    g.add(f"refinement:the producer's own 64-vs-48 box variation covers the change 64 -> {top} for every box graph x order x "
          f"component", not unc, [(r["graph"], r["order"], r["comp"]) for r in unc[:8]])
    # geometric convergence: |x(top) - x(prev)| < |x(prev) - x(64)| if three levels
    if len(seq) >= 3:
        a, b = runs[seq[-1]], runs[seq[-2]]
        cvg = max((a[x]["raw"]["tot"][o] - b[x]["raw"]["tot"][o]).abs() / max((b[x]["raw"]["tot"][o] - runs[seq[0]][x]["raw"]["tot"][o]).abs(), Decimal("1e-40"))
                  for x in box_graphs(st) for o in (0, 1))
        g.le(f"refinement:box sequence contracts (|{seq[-1]}-{seq[-2]}| / |{seq[-2]}-{seq[0]}|, eps^0..1)", cvg, 0.5)
        out["contraction"] = float(cvg)
    out["rows"] = rows
    return out


# ======================================================================================================== old vs new
OLD_ROUND_FLOOR = 1e-14


def old_vs_new(g, I, st, M, T):
    s = I["summary_old"]
    # reproduce the review's 0/832 (criterion |v| > 1e-25, u_total/|v| <= 1e-15)
    tot = zeros = noise = nz = le = 0
    mn = 1.0
    for pk, pt in s["points"].items():
        for sk, sub in pt["subsets"].items():
            for tag in K.TAGS:
                for o in ("-2", "-1", "0", "1"):
                    for c in ("two_re", "two_im"):
                        tot += 1
                        v = abs(float(sub[tag][c][o]))
                        u = sub[tag]["u"][o][c]["total"]
                        if v == 0.0:
                            zeros += 1
                        elif v <= 1e-25:
                            noise += 1
                        else:
                            nz += 1
                            mn = min(mn, u / v)
                            le += u / v <= 1e-15
    rec = {"subset_cells": tot, "exact_zero_skipped": zeros, "noise_le_1e-25_skipped": noise, "nonzero": nz,
           "le_1e-15_relative": le, "min_u_over_abs": mn, "criterion": "|v| > 1e-25 GeV^-2 (the review's), u_total/|v| <= 1e-15",
           "old_rounding": "u_round = 1e-14 x max_n |value| per graph (a FLOOR, so u/|v| >= 1e-14 by construction)"}
    g.add("old-vs-new:review's count reproduced: 0 of 832 nonzero old subset cells meet 'u <= 1e-15 relative'",
          (nz, le) == (832, 0) and tot == 1344, rec)
    g.le("old-vs-new:old minimum u/|v| is the 1e-14 floor", abs(mn / OLD_ROUND_FLOOR - 1), 1e-6)
    # side by side on the released aggregates and graphs
    oldname = {a: ("all32" if a == "all32" else f"type|{a}" if a in VTYPES else None) for a in st["aggs"]}
    for sf in st["aggs"]:
        if "_" in sf:
            x = st["aggs"][sf][0]
            oldname[sf] = "sub|" + next(r["subclass"] for r in CC.select()["classC"] if r["name"] == x)
    rows = []
    for e in K.EVENTS:
        for sc in K.SCALES:
            pt = s["points"][f"{e}|{sc}"]
            for a in list(st["aggs"]) + st["graphs"]:
                old = pt["subsets"][oldname[a]] if a in st["aggs"] else pt["graphs"][a]
                for tag in K.TAGS:
                    cell = T[(e, sc, tag, a, None)]
                    for o in K.ORDERS:
                        for c, ck in (("2Re", "two_re"), ("2Im", "two_im")):
                            ov = K.D(old[tag][ck + "_20digits"][str(o)])
                            ou = old[tag]["u"][str(o)][ck]
                            nv = cell[o][c]
                            rows.append({"event": e, "scale": sc, "measure": tag, "agg": a, "order": o, "comp": c,
                                         "old_value": ov, "new_value": nv["value"], "change": nv["value"] - ov,
                                         "old_u_total": ou["total"], "old_u_int": ou["integrals"], "old_u_round": ou["rounding"],
                                         "new_u_cons": nv["u_cons"], "new_u_signed": nv["u_signed"], "zero": nv["zero"]})
    unc = [r for r in rows if not r["zero"] and abs(r["change"]) > Decimal(repr(r["old_u_total"])) + Decimal("1e-30")]
    g.add("old-vs-new:every value change (archived box refinement) lies inside the OLD u_total", not unc,
          [(r["event"], r["scale"], r["agg"], r["order"], r["comp"], float(r["change"]), r["old_u_total"]) for r in unc[:8]])
    new_le = sum(1 for (e, sc, tag, a, h), cell in T.items() if h is None and a in st["aggs"] for o in K.ORDERS for c in K.COMPS
                 if not cell[o][c]["zero"] and abs(cell[o][c]["value"]) > Decimal("1e-25")
                 and cell[o][c]["u_cons"] <= Decimal("1e-15") * abs(cell[o][c]["value"]))
    new_nz = sum(1 for (e, sc, tag, a, h), cell in T.items() if h is None and a in st["aggs"] for o in K.ORDERS for c in K.COMPS
                 if not cell[o][c]["zero"] and abs(cell[o][c]["value"]) > Decimal("1e-25"))
    rec["new_aggregate_cells_nonzero"] = new_nz
    rec["new_aggregate_cells_le_1e-15_relative"] = new_le
    return {"reconcile_1e15": rec, "rows": rows}


# ======================================================================================================== orders
def gate_required_orders(g, I, st, M):
    """required closed-parent orders per vertex type from the factorised cells; truncation effects"""
    out = {}
    for e in K.EVENTS:
        fac = M[e].base_run["factorised"]
        rec = {}
        for v in VTYPES:
            kmax_used, omin_used, drop = -1, 9, {}
            vals = {n: K.C() for n in K.ORDERS}
            for x in st["aggs"][v]:
                for h in range(16):
                    for key, (re_, im_) in fac[x]["raw"][h].items():
                        o, k = (int(y) for y in key.split(","))
                        if o + k > 1:
                            continue
                        cv = K.C(K.D(re_), K.D(im_))
                        omin_used = min(omin_used, o)
                        if cv.abs():
                            kmax_used = max(kmax_used, k)
                        vals[o + k] = vals[o + k] + cv
                        drop.setdefault((o + k, k), K.C())
                        drop[(o + k, k)] = drop[(o + k, k)] + cv
            need = {n: n - O_MIN[v] for n in K.ORDERS if n >= O_MIN[v]}
            trunc = {n: float(drop.get((n, need[n]), K.C()).abs() / vals[n].abs()) if vals[n].abs() else 0.0 for n in need}
            rec[v] = {"vertex_series_starts": omin_used, "max_parent_order_used_through_eps1": kmax_used,
                      "needed_parent_order_by_product_order": need,
                      "dropping_the_highest_needed_parent_order_changes_product_by_rel": trunc}
            g.add(f"orders:{e} {v} vertex starts at eps^{O_MIN[v]} and needs closed parents through eps^{PARENT_K_MAX[v]} "
                  f"for product eps^+1", omin_used == O_MIN[v] and kmax_used == PARENT_K_MAX[v], (omin_used, kmax_used))
            g.add(f"orders:{e} {v} the highest needed parent order is NOT negligible at eps^+1 (truncation changes it by > 1e-3 rel)",
                  trunc[1] > 1e-3, trunc[1])
        out[e] = rec
    out["reach"] = {
        "MadLoop (external, closed-H classes, eps^0 only)": "parents eps^0 -> product V2 eps^-2, V1/V3 eps^-1, V4 eps^0",
        "public six-box release (closed boxes eps^0..eps^2)": "V1_Box parents through eps^2 -> V1_Box product through eps^+1",
        "independent review (own integration)": "all closed parents through eps^3 and all open vertices: all 32 graphs through "
                                                "eps^+1 (V2 per-graph eps^+1 only via the refined V2 aggregate)",
        "this release": "products through eps^+1 from producer parents through eps^3 (V2), eps^2 (V1, V3), eps^1 (V4)"}
    return out


# ======================================================================================================== signs and percentages
def pct(delta, v):
    return {"signed_denominator_pct": float(100 * delta / v) if v else None,
            "magnitude_denominator_pct": float(100 * delta / abs(v)) if v else None}


def gate_signs(g, I, st, M, T):
    out = {}
    for e in K.EVENTS:
        for label, base in (("production", K.run_graphs(I[("prod", e, "mt")])), ("release", M[e].base)):
            v4 = sum((base[x]["raw"]["tot"][0].comp("2Re") for x in st["aggs"]["V4"]), Decimal(0))
            a32 = sum((base[x]["raw"]["tot"][0].comp("2Re") for x in st["graphs"]), Decimal(0))
            out.setdefault("V4_flip", {}).setdefault(e, {})[label] = {"all32_eps0_2Re": float(a32), "shift": float(-2 * v4),
                                                                      **pct(-2 * v4, a32)}
    f = out["V4_flip"]
    g.add("signs:V4 flip at archived shifts all32 eps^0 2Re (raw, mu = m_t) by +1.0061027e-7 = -2.4933% signed / +2.4933% of |value|",
          abs(f["archived"]["production"]["shift"] / 1.0061027e-7 - 1) < 1e-6 and
          abs(f["archived"]["production"]["signed_denominator_pct"] + 2.4933) < 5e-4 and
          abs(f["archived"]["production"]["magnitude_denominator_pct"] - 2.4933) < 5e-4, f["archived"]["production"])
    g.add("signs:V4 flip at 1 TeV: signed-denominator ratio -911.7653%",
          abs(f["authors1TeV"]["production"]["signed_denominator_pct"] + 911.7653) < 5e-3, f["authors1TeV"]["production"])
    nomr = K.run_graphs(I[("nominal", "archived")])
    rv5 = I["review"]["sign_controls_and_blindness_matrix"]["evanescent_D_to_4_shifts_archived_mt"]
    for tag, what in (("d4", "N0 at D = 4 only (the (2D-2) Gamma(eps) I0 term kept in D dimensions)"),
                      ("d4all", "N0 AND the (2D-2) coefficient at D = 4 (the review's TEST 5)")):
        run = I[("mut", tag)]
        if not run:
            continue
        mr = K.run_graphs(run)
        rec = {"what": what}
        for v in ("all32",) + VTYPES:
            gs = st["aggs"][v]
            for o in K.ORDERS:
                a = sum((mr[x]["raw"]["tot"][o] for x in gs), K.C())
                b = sum((nomr[x]["raw"]["tot"][o] for x in gs), K.C())
                rec[f"{v}|eps^{o}"] = {"shift_2Re": float((a - b).comp("2Re")), "shift_2Im": float((a - b).comp("2Im")),
                                       "nominal_2Re": float(b.comp("2Re")), **pct((a - b).comp("2Re"), b.comp("2Re")),
                                       "rel_shift_complex": float((a - b).abs() / b.abs()) if b.abs() else None}
        out[f"D_to_4_{tag}"] = rec
        if tag == "d4all":
            worst = max(abs(rec[f"{v}|eps^{o}"][f"shift_{c}"] - rv5[v][f"eps^{o}"][f"delta_{c}"]) /
                        max(abs(rv5[v][f"eps^{o}"][f"delta_{c}"]), 1e-30) for v in ("all32",) + VTYPES for o in (0,)
                        for c in ("2Re",) if abs(rv5[v][f"eps^{o}"][f"delta_{c}"]) > 1e-12)
            g.le("signs:full D -> 4 open-vertex mutation reproduces the review's TEST 5 eps^0 2Re shifts per vertex type (rel)", worst, 1e-6)
            g.add("signs:review TEST 5: archived all32 eps^0 2Re shift +1.367e-6 = -33.88% signed / +33.88% of |value| "
                  "(the review's '+33.6%' is the COMPLEX-magnitude ratio 0.3363)",
                  abs(rec["all32|eps^0"]["shift_2Re"] / 1.3671981339e-6 - 1) < 1e-6 and
                  abs(rec["all32|eps^0"]["rel_shift_complex"] - 0.33634312517533604) < 1e-6, rec["all32|eps^0"])
        else:
            g.add("signs:N0-only D -> 4 changes nothing through eps^0 and shifts eps^+1 (evanescent at O(eps))",
                  all(rec[f"all32|eps^{o}"]["shift_2Re"] == 0 for o in (-2, -1, 0)) and abs(rec["all32|eps^1"]["shift_2Re"]) > 1e-10,
                  rec["all32|eps^1"])
    out["convention"] = ("percent changes are quoted with the SIGNED nominal value as denominator (a positive shift of a "
                         "negative value is a negative percentage); the magnitude-denominator percentage is given next to it")
    return out


# ======================================================================================================== costs
def costs(I):
    sc = I["review"]["provenance_chronology_replay_and_costs"]["producer_true_cost_scopes"]
    prod = {k: {"seconds": round(v["timing_seconds"]["total"], 1), "atoms_seconds": round(v["timing_seconds"]["atoms_and_expansion_both_measures"], 1),
                "peak_rss_MiB": round(v["peak_rss_MiB"]), "atoms_loaded_from_cache": v.get("atoms_loaded_from_cache_count")}
            for k, v in sc.items()}
    cold = sum(v["seconds"] for k, v in prod.items() if k.endswith("_cold"))
    warm = sum(v["seconds"] for k, v in prod.items() if k.endswith("_warm"))
    rel = {}
    for key, label in ((("nominal", "archived"), "archived-mt nominal (warm, producer atom cache)"),
                       (("nominal", "authors1TeV"), "authors1TeV-mt nominal (warm, producer atom cache)"),
                       *[((("box", m)), f"archived-mt box m4 = {m} (warm, refined box cache)") for m in I["box_m4"]],
                       (("mut", "d4"), "archived-mt mutation D = 4 N0 (warm)"), (("mut", "d4all"), "archived-mt mutation D = 4 full (warm)"),
                       (("mut", "conj_sheet"), "archived-mt mutation wrong sheet (warm)"),
                       (("v3third", "archived"), "archived-mt V3 third-moment swap (warm)"),
                       (("v3third", "authors1TeV"), "authors1TeV-mt V3 third-moment swap (warm)")):
        run = I.get(key)
        if run:
            rel[label] = {"seconds": round(run["timing_seconds"]["total"], 1), "peak_rss_MiB": round(run["peak_rss_MiB"])}
    third = {e: {"configs": len(v["configs"]), "seconds": round(sum(c["seconds"] for c in v["configs"]), 1)}
             for e, v in I["third_moments"].items()}
    box = {m: {k: (round(v, 1) if isinstance(v, float) else v) for k, v in (I.get(("box_meta", m)) or {}).items()
               if k in ("seconds", "peak_rss_MiB", "refined_atoms", "m4")} for m in I["box_m4"]}
    return {
        "units": "wall seconds of one single-threaded worker; RSS MiB",
        "producer_literal": {"runs": prod, "cold_total_seconds": round(cold, 1), "warm_variations_total_seconds": round(warm, 1),
                             "vertex_moment_integrals": "not timed by the producer (peak RSS 51 MiB per event)"},
        "optional_atom_construction": {"producer_cold_atoms_seconds": {k: v["atoms_seconds"] for k, v in prod.items() if k.endswith("_cold")},
                                       "box_refinement_atoms": box},
        "release_runs_warm_replays": rel,
        "v3_third_moment_evaluation_mpmath": third,
        "fresh_point": "a new phase-space point needs a cold producer run per scale (archived: 2447 s at mu = m_t, of which 2247 s "
                       "atoms; mu^2 = 1 is an exact transport here, so one cold run per point suffices) plus the vertex moments",
        "clean_replay_of_this_package": "python -B verify.py: output-only, standard library, no engine (time printed by verify.py)",
    }


# ======================================================================================================== output
COLUMNS = ["value", "u_conservative", "u_signed", "u_quadrature_graphwise", "u_quadrature_signed", "u_rounding",
           "u_cons_over_abs_component", "u_cons_over_block_sum_abs", "structural_zero"]
SOURCE_COLUMNS = ["vertex", "vertex_method", "real_atoms", "complex_atoms"]


def row(rec, full=True):
    v = rec["value"]
    qg = sum(rec["quad_graph"].values(), Decimal(0))
    qs = sum(rec["quad_signed"].values(), Decimal(0))
    rel = (rec["u_cons"] / abs(v)) if v else None
    blk = (rec["u_cons"] / rec["block"]) if rec["block"] and not rec["zero"] else None
    out = [K.fmt(v), K.fmtu(rec["u_cons"]), K.fmtu(rec["u_signed"]), K.fmtu(qg), K.fmtu(qs), K.fmtu(rec["round"]),
           K.fmtu(rel) if rel is not None else None, K.fmtu(blk) if blk is not None else None, rec["zero"]]
    if full:
        out.append({s: [K.fmtu(rec["quad_graph"][s]), K.fmtu(rec["quad_signed"][s])] for s in SOURCE_COLUMNS if s in rec["quad_graph"]})
    return out


def values_json(T, st, main_aggs=True):
    vals, ghel = {}, {}
    for (e, sc, tag, a, h), cell in T.items():
        is_agg = a in st["aggs"]
        tgt = vals if (h is None or a in ("all32",) + VTYPES) else ghel
        d = tgt.setdefault(e, {}).setdefault(sc, {}).setdefault(tag, {}).setdefault(a, {})
        key = "spin_summed" if h is None else K.HELS[h]
        d[key] = {str(o): {c: row(cell[o][c], full=(h is None and is_agg)) if tgt is vals else row(cell[o][c], False)[:3] + [cell[o][c]["zero"]]
                           for c in K.COMPS} for o in K.ORDERS}
    return vals, ghel


def tables_md(T, st, R):
    L = ["# Class C (32 open-top non-Abelian vertex graphs): generated tables", "",
         "Generated by `verify.py --write`; do not edit.  Units GeV^-2.  Values are 2Re and 2Im of 2<B|M> (bare, strict HV,",
         "n_h^1 n_l^0, fixed gauge and opposite-beam polarisation reference).  `u` = conservative (non-cancelling over graphs),",
         "`us` = signed (shared-input class variation); both include the rounding term.  `rel` = u/|component|, `blk` =",
         "u / sum_g |component of g|.  0* = proved structural zero (see README).", ""]
    order = ["all32", *VTYPES] + sorted(a for a in st["aggs"] if "_" in a)
    for e in K.EVENTS:
        for sc in K.SCALES:
            for tag in K.TAGS:
                L += [f"## {EV_LABEL[e]}, {'mu = m_t' if sc == 'mt' else 'mu^2 = 1 GeV^2'}, {tag} measure", "",
                      "| set | eps | 2Re | u | us | rel | blk | 2Im | u | us | rel | blk |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
                for a in order + st["graphs"]:
                    cell = T[(e, sc, tag, a, None)]
                    for o in K.ORDERS:
                        cols = []
                        for c in K.COMPS:
                            r = row(cell[o][c], False)
                            v = "0*" if r[8] else r[0]
                            cols += [v, r[1], r[2], r[6] or "-", r[7] or "-"]
                        L.append(f"| {a} | {o:+d} | " + " | ".join(cols) + " |")
                L.append("")
    for e in K.EVENTS:
        L += [f"## {EV_LABEL[e]}, all32 per helicity (mu = m_t, raw)", "",
              "| hel | eps | 2Re | u | us | 2Im | u | us |", "|---|---|---|---|---|---|---|---|"]
        for h in range(16):
            cell = T[(e, "mt", "raw", "all32", h)]
            for o in K.ORDERS:
                cols = []
                for c in K.COMPS:
                    r = row(cell[o][c], False)
                    cols += ["0*" if r[8] else r[0], r[1], r[2]]
                L.append(f"| {K.HELS[h]} | {o:+d} | " + " | ".join(cols) + " |")
        L.append("")
    return "\n".join(L) + "\n"


# ======================================================================================================== driver
def run_all(I, light=False, mutate_model=None, mutate_st=None, sections=None):
    g = Gates()
    rep = {}
    s = gate_census(g, I)
    st = structure(s)
    if mutate_st:
        mutate_st(st)
    if not light:
        gate_provenance(g, I)
        rep["feynman"] = gate_feynman(g, I)
        rep["producer_checks"] = gate_producer_checks(g, I)
        rep["kinematics"] = gate_kinematics(g, I)
        rep["replays"] = gate_replays(g, I, st)
    M = build_models(I, st, mutate_model)
    hel_aggs = ("all32", "V1", "V2", "V3", "V4")
    T = build_tables(M, st, hel_aggs=hel_aggs, with_graph_hel=not light) if not light else _light_tables(M, st)
    rep["zeros"] = gate_zeros(g, I, st, M)
    rep["masking"] = gate_masking(g, T, M, st) if not light else None
    rep["transport"] = gate_transport(g, I, st, M)
    rep["box_anchor"] = gate_box_anchor(g, I, st, M)
    rep["madloop"] = gate_madloop(g, I, st)
    rep["reviewer"] = gate_reviewer(g, I, st, M, T)
    rep["reviewer_by_vertex"] = gate_reviewer_by_vertex(g, I, st, T)
    rep["reference"] = gate_reference(g, I, st, M)
    rep["error_identity"] = gate_error_identity(g, I, st, M, T)
    rep["refinement"] = gate_refinement_coverage(g, I, st, M)
    rep["orders"] = gate_required_orders(g, I, st, M)
    rep["signs"] = gate_signs(g, I, st, M, T)
    if not light:
        rep["old_vs_new"] = old_vs_new(g, I, st, M, T)
    return g, rep, st, M, T


def _light_tables(M, st):
    T = {}
    for e, m in M.items():
        for sc in K.SCALES:
            for tag in K.TAGS:
                for a in ["all32", *VTYPES] + st["graphs"]:
                    gs = st["aggs"].get(a, [a])
                    for h in ([None] + (list(range(16)) if a == "all32" else [])):
                        cell = released_cell(m, st, gs, h, sc, tag)
                        bs = block_scale(m, st, gs, h, sc, tag)
                        for o in K.ORDERS:
                            for c in K.COMPS:
                                cell[o][c]["block"] = bs[o][c]
                        T[(e, sc, tag, a, h)] = cell
    return T


def gate_reviewer_by_vertex(g, I, st, T):
    """V1..V4 aggregates (mu = m_t, raw) vs the review's post-unblind (refined V2) by-vertex values, all orders incl. eps^+1"""
    out = {}
    for e in K.EVENTS:
        bv = I["audit"]["comparisons"][e]["by_vertex_mt_raw"]
        w = {}
        for v in VTYPES:
            for o in K.ORDERS:
                r = bv[v][f"eps^{o}"]
                mag = (Decimal(repr(r["ours_2Re"])) ** 2 + Decimal(repr(r["ours_2Im"])) ** 2).sqrt()
                for c in K.COMPS:
                    rv = Decimal(repr(r[f"ours_{c}"]))
                    cell = T[(e, "mt", "raw", v, None)][o][c]
                    d = abs(cell["value"] - rv)
                    w[(v, o, c)] = float(d / mag) if mag else float(d)
            g.le(f"reviewer-by-vertex:{e} {v} all orders eps^-2..+1, both components vs refined review (rel to |complex value|)",
                 max(x for (vv, o, c), x in w.items() if vv == v), BY_VERTEX_TOL[v])
        out[e] = {f"{v}|{o}|{c}": x for (v, o, c), x in w.items()}
    return out


BY_VERTEX_TOL = {"V1": 1e-8, "V2": 1e-9, "V3": 1e-9, "V4": 1e-9}


# ======================================================================================================== mutations
def _scale_graph(inp, names, f):
    for x in names:
        for tag in K.TAGS:
            b = inp["base"][x][tag]
            b["hel"] = [{n: v.scale(f) for n, v in h.items()} for h in b["hel"]]
            b["tot"] = {n: v.scale(f) for n, v in b["tot"].items()}


def _mut_v4_sign(inp, I, st):
    _scale_graph(inp, st["aggs"]["V4"], Decimal(-1))


def _mut_autg(inp, I, st):
    _scale_graph(inp, ["D3387"], Decimal("0.5"))


def _mut_id_swap(inp, I, st):
    b = inp["base"]
    b["D3387"], b["D3403"] = b["D3403"], b["D3387"]


def _mut_tensor_hel(inp, I, st):
    perm = [((h & 0b0011) | ((h >> 1) & 0b0100) | ((h << 1) & 0b1000)) for h in range(16)]   # swap h1 <-> h2 bits
    for x in st["aggs"]["V1_Box"]:
        for tag in K.TAGS:
            inp["base"][x][tag]["hel"] = [inp["base"][x][tag]["hel"][perm[h]] for h in range(16)]


def _mut_replace_base(tagname):
    def f(inp, I, st):
        if inp["event"] == "archived":
            run = I[("mut", tagname)]
            inp["base"] = K.run_graphs(run)
            inp["base_run"] = run
            inp["scale"] = K.cell_scale(run)
    return f


def _mut_drop_parent(kdrop_from):
    def f(inp, I, st):
        run = inp["base_run"]
        for x in st["graphs"]:
            if PARENT_K_MAX[st["kinds"][x]] < kdrop_from:
                continue
            for tag in K.TAGS:
                hs = []
                for cells in run["factorised"][x][tag]:
                    s = {}
                    for key, (re_, im_) in cells.items():
                        o, k = (int(y) for y in key.split(","))
                        if o + k in K.ORDERS and k < kdrop_from:
                            s[o + k] = s.get(o + k, K.C()) + K.C(K.D(re_), K.D(im_))
                    hs.append(s)
                inp["base"][x][tag]["hel"] = hs
                inp["base"][x][tag]["tot"] = {n: sum((h.get(n, K.C()) for h in hs), K.C()) for n in K.ORDERS}
    return f


def _mut_magnitude_before_transport(inp, I, st):
    for s, d in inp["deltas"].items():
        for x, hs in d.items():
            d[x] = [{n: K.C(abs(v.re), abs(v.im)) for n, v in h.items()} for h in hs]


def _mut_zero_misuse(st):
    global zero_rule
    orig = zero_rule

    def zr(st_, g_, n, comp, hsel):
        r = orig(st_, g_, n, comp, hsel)
        if r is None and comp == "2Im" and st_["kinds"][g_] in ("V2", "V3"):
            return "Z3"                       # WRONG: spin-summed zero applied per helicity
        return r
    zero_rule = zr
    return orig


MUTATIONS = {
    "V4 contact sign flipped": ("model", _mut_v4_sign),
    "AutG = 2 on D3387 (graph halved)": ("model", _mut_autg),
    "native IDs D3387 <-> D3403 swapped (values)": ("model", _mut_id_swap),
    "tensor/helicity basis: h1 <-> h2 permuted in the V1 box graphs": ("model", _mut_tensor_hel),
    "D = 4 open-vertex numerator N0 only (archived)": ("model", _mut_replace_base("d4")),
    "D = 4 open vertex: N0 and the (2D-2) Gamma(eps) I0 term (archived; review TEST 5)": ("model", _mut_replace_base("d4all")),
    "wrong causal sheet (+i0) for the closed parents (archived)": ("model", _mut_replace_base("conj_sheet")),
    "missing positive-order parent input eps^3 (V2)": ("model", _mut_drop_parent(3)),
    "missing positive-order parent input eps^2 (V1, V2, V3)": ("model", _mut_drop_parent(2)),
    "uncertainty: magnitudes taken before the scale/measure transport": ("model", _mut_magnitude_before_transport),
    "exact-zero misuse: spin-summed Im zero applied per helicity": ("zero", _mut_zero_misuse),
    "uncertainty: rounding allowance RHO / 100": ("rho", 1e-2),
    "wrong scale: mu^2 = 1 transport with ln(1/m_t) instead of ln(1/m_t^2)": ("scale", None),
    "census: AutG 2 recorded for D3387": ("census", "autg"),
}


MUTATION_INPUTS = {"D = 4 open-vertex numerator N0 only (archived)": "d4",
                   "D = 4 open vertex: N0 and the (2D-2) Gamma(eps) I0 term (archived; review TEST 5)": "d4all",
                   "wrong causal sheet (+i0) for the closed parents (archived)": "conj_sheet"}


def run_mutations(I):
    global zero_rule
    res = {}
    gb, *_ = run_all(I, light=True)
    gm = Gates()
    st0 = structure(gate_census(Gates(), I))
    M0 = build_models(I, st0)
    gate_masking(gm, _light_tables(M0, st0), M0, st0)
    baseline = set(gb.failed()) | set(gm.failed())
    res["_baseline_failed_gates_excluded"] = sorted(baseline)
    for name, (kind, f) in MUTATIONS.items():
        t0 = time.perf_counter()
        need = MUTATION_INPUTS.get(name)
        if need and not I.get(("mut", need)):
            res[name] = {"rejected": None, "not_run": f"input run '{need}' absent"}
            print(f"  mutation NOT RUN (input absent): {name}", flush=True)
            continue
        orig_rho, orig_tc, orig_zr, orig_sel = K.RHO, K.transport_coeffs, zero_rule, CC.select
        try:
            if kind == "model":
                g, *_ = run_all(I, light=True, mutate_model=f)
            elif kind == "zero":
                f(None)
                g = Gates()
                st = structure(gate_census(Gates(), I))
                M = build_models(I, st)
                T = _light_tables(M, st)
                gate_masking(g, T, M, st)
            elif kind == "rho":
                K.RHO = orig_rho * f
                g, *_ = run_all(I, light=True)
            elif kind == "scale":
                def tc(event, scale, tag, kmax=3, _o=orig_tc):
                    t = _o(event, "mt", tag, kmax)
                    if scale == "mu1":
                        a = 2 * K.GAMMA_E if tag == "exp" else Decimal(0)
                        m = K.mt_of(event)
                        a += 2 * (Decimal(m.denominator) / Decimal(m.numerator)).ln()          # 2 ln(1/m_t): WRONG (should be 2 ln(1/m_t^2))
                        t, x = [], Decimal(1)
                        for k in range(kmax + 1):
                            t.append(x)
                            x = x * a / (k + 1)
                    return t
                K.transport_coeffs = tc
                g, *_ = run_all(I, light=True)
            elif kind == "census":
                def sel(_o=orig_sel):
                    s = _o()
                    s = copy.deepcopy(s)
                    for r in s["classC"]:
                        if r["name"] == "D3387":
                            r["AutG"] = 2
                    return s
                CC.select = sel
                g = Gates()
                gate_census(g, I)
            failed = [x for x in g.failed() if x not in baseline]
        finally:
            K.RHO, K.transport_coeffs, zero_rule, CC.select = orig_rho, orig_tc, orig_zr, orig_sel
        res[name] = {"rejected": bool(failed), "n_failed_gates": len(failed), "first_failed": failed[:6],
                     "seconds": round(time.perf_counter() - t0, 1)}
        print(f"  mutation {'REJECTED' if failed else 'ACCEPTED (BAD)'}: {name}  [{len(failed)} gates, e.g. {failed[:2]}]", flush=True)
    return res


# ======================================================================================================== main
def build_results(I, g, rep, st, T):
    vals, ghel = values_json(T, st)
    s = CC.select()
    res = {
        "schema": "pp_tth/gg-closed-higgs-open-top-nonabelian-vertex/v1",
        "scope": {
            "graphs": "the 32 class-C graphs of the 92 second-loop open-top graphs of the closed-Higgs-top-loop family: one-loop "
                      "non-Abelian open-line vertex (ggg: V1, V2, V3; gggg contact: V4) times a closed top loop with the Higgs",
            "what": "bare 2<B|M2> per graph, subfamily, vertex type and all32, spin summed and per helicity; strict HV "
                    "(four-dimensional external states, D = 4 - 2 eps internal), n_h^1 n_l^0 per unit, fixed Feynman gauge and "
                    "opposite-beam polarisation reference (lab-transverse in the CM frame)",
            "not": "NOT renormalised, NOT gauge invariant, NOT a physical subtotal: no 180, 92 or physical sum is released",
            "events": EV_LABEL, "scales": {"mt": "mu = m_t", "mu1": "mu^2 = 1 GeV^2 (exact transport)"},
            "measures": {"raw": "(i/(16 pi^2)) mu^{2 eps} d^D l / (i pi^{D/2}) per loop",
                         "exp": "raw x e^{2 gamma_E eps} (two loops)"},
            "orders": "eps^-2 .. eps^+1", "units": "GeV^-2",
        },
        "census": {"counts": {v: len(st["aggs"][v]) for v in VTYPES}, "graphs": {x: {"id": st["ids"][x], "vertex_type": st["kinds"][x],
                   "subfamily": st["subf"][x]} for x in st["graphs"]}, "partition_of_92": s["partition_counts"]},
        "zero_rules": ZERO_RULES,
        "error_model": K.__doc__.split("Uncertainty per cell")[1].strip(),
        "columns": COLUMNS, "source_columns": SOURCE_COLUMNS,
        "values": vals,
        "checks": {k: jsonable(v) for k, v in rep.items() if k not in ("old_vs_new",)},
        "old_vs_new": {"reconcile_1e15": jsonable(rep["old_vs_new"]["reconcile_1e15"])},
        "box_levels": I["box_m4"],
        "costs": costs(I),
        "eps1_promotion": eps1_promotion(g),
        "gates": {"count": len(g.rows), "failed": g.failed(), "rows": g.rows},
    }
    return res, ghel


def eps1_promotion(g):
    need = ("box-anchor:", "madloop:", "reviewer:", "reviewer-by-vertex:", "orders:", "error-model:", "transport:", "zeros:",
            "masking:", "refinement:")
    rows = [r for r in g.rows if r["gate"].startswith(need)]
    ok = all(r["pass"] for r in rows)
    return {
        "promoted": ok, "supporting_gates": len(rows), "failed": [r["gate"] for r in rows if not r["pass"]],
        "evidence_and_reach": {
            "public six-box release (external to the producer)": "V1_Box closed parents eps^0..eps^2 like for like "
                                                                  "-> V1_Box product through eps^+1",
            "MadLoop (external)": "closed parents at eps^0 only -> product V2 eps^-2, V1/V3 eps^-1, V4 eps^0",
            "independent review (own integration, blind; calibration not certification)": "all 32 graphs eps^-2..eps^+1 "
                "(V2 eps^+1 per graph only through the refined V2 aggregate; V2 eps^0 per graph refined after unblinding)",
            "third V3 moment method (this release)": "V3 vertex moments orders 0..2 -> V3 products through eps^+1",
            "error model": "component-wise signed transport per order, graph-wise conservative sums, rounding calibrated "
                           "on the direct mu^2 = 1 runs, refinement and method sources"},
        "statement": "eps^+1 is released at graph, subfamily, vertex-type and all32 level with the same error model as "
                     "eps^-2..eps^0; the external (non-review) anchors reach eps^+1 only for V1_Box (six-box) and the V3 "
                     "vertices (third method); the rest rests on the producer plus the independent review"}


def dump(x):
    return json.dumps(x, indent=1, sort_keys=False, default=str) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--mutations", action="store_true")
    a = ap.parse_args()
    t0 = time.perf_counter()
    I = load_inputs()
    g, rep, st, M, T = run_all(I)
    res, ghel = build_results(I, g, rep, st, T)
    out = {"results.json": dump(res).encode(), "TABLES.md": tables_md(T, st, rep).encode(),
           "graph_helicities.json.gz": __import__("gzip").compress(dump(ghel).encode(), mtime=0)}
    ovn = rep["old_vs_new"]["rows"]
    out["OLD_VS_NEW.md"] = old_vs_new_md(ovn, rep["old_vs_new"]["reconcile_1e15"]).encode()
    if a.write:
        for k, b in out.items():
            (HERE / k).write_bytes(b)
    for k, b in out.items():
        p = HERE / k
        g.add(f"rebuild:{k} byte for byte", p.exists() and p.read_bytes() == b)
    fails = g.failed()
    for r in g.rows:
        if not r["pass"]:
            print("FAIL", r["gate"], r["value"], r["limit"])
    print(f"{len(g.rows)} gates, {len(fails)} failed, {time.perf_counter() - t0:.0f}s")
    if a.mutations:
        mres = run_mutations(I)
        bad = [k for k, v in mres.items() if not k.startswith("_") and v["rejected"] is not True]
        n = len([k for k in mres if not k.startswith("_")])
        print(f"mutations: {n - len(bad)}/{n} rejected (by gates that pass unmutated)" + (f"; NOT REJECTED: {bad}" if bad else ""))
        (HERE / "mutations.json").write_text(dump(mres)) if a.write else None
        fails += bad
    sys.exit(1 if fails else 0)


def old_vs_new_md(rows, rec):
    L = ["# Old (producer summary) versus new (release) values and uncertainties", "",
         "Generated by `verify.py --write`.  Old = the frozen producer `summary.json` (u_total = u_int + u_round with "
         "u_round = 1e-14 x max|value| per graph, complex-magnitude transport, linear sums); new = this release "
         "(component-wise signed transport, conservative u).  `ratio` = new u_cons / old u_total.  `change` = new - old "
         "value (nonzero only for the archived box refinement).", "",
         f"Review count reproduced: {rec['le_1e-15_relative']} of {rec['nonzero']} nonzero old subset cells meet "
         f"u_total/|v| <= 1e-15 ({rec['subset_cells']} cells, {rec['exact_zero_skipped']} exact zeros and "
         f"{rec['noise_le_1e-25_skipped']} noise values |v| <= 1e-25 skipped; minimum old u/|v| = {rec['min_u_over_abs']:.6e}, "
         f"the 1e-14 rounding floor).  New: {rec['new_aggregate_cells_le_1e-15_relative']} of "
         f"{rec['new_aggregate_cells_nonzero']} nonzero released aggregate cells meet 1e-15 relative.", "",
         "| event | scale | measure | set | eps | comp | old value | new value | change | old u | new u_cons | new u_signed | ratio |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        ratio = (Decimal(repr(r["old_u_total"])) and r["new_u_cons"] / Decimal(repr(r["old_u_total"]))) if r["old_u_total"] else None
        L.append(f"| {r['event']} | {r['scale']} | {r['measure']} | {r['agg']} | {r['order']:+d} | {r['comp']} | "
                 f"{K.fmt(r['old_value'])} | {'0*' if r['zero'] else K.fmt(r['new_value'])} | {K.fmtu(r['change'])} | "
                 f"{K.fmtu(r['old_u_total'])} | {K.fmtu(r['new_u_cons'])} | {K.fmtu(r['new_u_signed'])} | "
                 f"{K.fmtu(ratio) if ratio is not None else '-'} |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
