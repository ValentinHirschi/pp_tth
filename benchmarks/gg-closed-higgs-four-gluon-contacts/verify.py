#!/usr/bin/env python3
"""Standard-library verifier of the 18 closed-Higgs four-gluon contact graphs of gg -> t tbar H (n_h^1 n_l^0).

python -B verify.py                   re-select, re-derive, recompute the analytic route, re-check every published number
                                      and uncertainty, run the targeted corruptions; exit 0 only if all pass and
                                      results.json is reproduced (published values exactly, binary64 diagnostics
                                      within tolerance)
python -B verify.py --no-corruptions  the same without the corruption suite
python -B verify.py --write           maintainer: rewrite results.json from the same computation
python -B verify.py --graph D1874     print the 16 helicity series of one graph (engine and analytic route)

Also re-reads the byte-pinned independent review (fixtures/review) and runs its regressions: the 24 all-18
coefficients, every nonzero graph component and helicity, the changed-reference TS pair (O1) and the conj_i0 audit.
Needs Python >= 3.10 and this repository (pinned public inputs).  No numpy, mpmath, network or producer campaign.
"""
import argparse
import copy
import csv
import gzip
import hashlib
import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
FIX = HERE / "fixtures"
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(BENCH / "gg-single-heavy-closed-higgs-vp"))
import census_contact as CC  # noqa: E402
import contact_exact as CX  # noqa: E402
import kin4 as K  # noqa: E402
import sewn as W  # noqa: E402
import selection as VS  # noqa: E402  (public, pinned)
import series as VSS  # noqa: E402  (public, pinned)
import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("vp_verify", BENCH / "gg-single-heavy-closed-higgs-vp/verify.py")
VPV = importlib.util.module_from_spec(_spec)   # public 52-graph verifier, used as a library for its pinned engine fixtures
_spec.loader.exec_module(VPV)

EVENTS = {"archived": ("archived", "archived"), "1TeV": ("authors1TeV", "authors")}   # -> points.json key, MadLoop key
SCALES = ("mt", "mu1")
ORDERS = (-1, 0, 1)
GAMMA_E = 0.57721566490153286061
PUBLIC = {   # raw-byte sha256 of the public inputs (pinned at 79aa8be, unchanged at 3a4576b)
    "gg-single-heavy-closed-higgs-vp/selection.py": "72e4ff4c9a3c36befd536a947823865b77ee099ffcb48e657d9ce5fb80a079f2",
    "gg-single-heavy-closed-higgs-vp/series.py": None,
    "gg-single-heavy-closed-higgs-vp/tensor.py": None,
    "gg-single-heavy-closed-higgs-vp/verify.py": None,
    "gg-single-heavy-closed-higgs-vp/replay.py": None,
    "gg-single-heavy-closed-higgs-vp/fixtures/producer-pins.json": None,
    "gg-single-heavy-closed-higgs-vp/fixtures/producer-controls-tri8-archived-mt-eps1_to_p1.json.gz": None,
    "gg-factorized-top-current/fixtures/native-five.json.gz": "3516bf319f8451f63783927807767a494b10964540495a719957e04e4596ff0c",
    "gg-single-heavy-open-current/fixtures/membership.json.gz": "89457fc842a5fcb6d2e08674fa624da9e109318631f99297d8f464d4cfa98dce",
    "gg-single-heavy-gluon-ghost/results.json": "928a36300eec876b6ade34e544890d7e4de03817dd004256134df555cd6f1c57",
    "gg-single-heavy-gluon-ghost/fixtures/points.json": "9ded8d36767d7d58fc5eca40a967aab0a79d081b2591543993d42d139a973fa2",
    "oracle/two_loop_gg/closed_higgs_classes.csv": "85c2ea0c926f7cec5d7e958d6314bae0329b6317d99e9439d4a82e94f12218f3",
}
PUBLIC_PINS_FILE = HERE / "public-pins.json"
CENSUS_RAW_SHA256 = "274c541839a8824c9be1b670aff9268f0c1aa06d94e80eb7991f85e0deee4994"
SCALELESS = ("D1771", "D1772", "D1793", "D1796", "D1844", "D1845", "D1894", "D1897")
TSPAIR = ("D1816", "D1817")
TOL_AB = 5e-14          # A (engine, 30 digits) vs analytic route (binary64), relative to the graph's largest value
CTRL_FILES = {"archived|ref_top": "archived-mt-ref_top", "archived|shift": "archived-mt-ref_shift",
              "archived|eps_generic": "archived-mt-eps_generic", "archived|eps1_to_p1": "archived-mt-eps1_to_p1",
              "1TeV|ref_top": "1TeV-mt-ref_top", "1TeV|eps_generic": "1TeV-mt-eps_generic"}


class VerifyError(AssertionError):
    pass


def require(ok, what):
    if not ok:
        raise VerifyError(what)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def cplx(x):
    return complex(x[0], x[1])


# ------------------------------------------------------------------ pins and fixtures
def public_pins():
    pins = json.loads(PUBLIC_PINS_FILE.read_text())
    out = {}
    for rel, want in pins.items():
        got = sha((BENCH / rel).read_bytes())
        require(got == want, f"public input bytes {rel}")
        if PUBLIC.get(rel):
            require(PUBLIC[rel] == want, f"public pin table {rel}")
        out[rel] = got
    require(set(pins) == set(PUBLIC), "public pin list")
    return out


_CACHE = {}


def producer(key):
    if key not in _CACHE:
        pins = json.loads((FIX / "producer-pins.json").read_text())
        raw = gzip.decompress((FIX / key).read_bytes())
        require(sha(raw) == pins["shipped"][key]["sha256"], f"producer bytes {key}")
        _CACHE[key] = json.loads(raw)
    return copy.deepcopy(_CACHE[key])


def producer_record():
    pins = json.loads((FIX / "producer-pins.json").read_text())
    rec = json.loads(gzip.decompress((FIX / "producer-record.json.gz").read_bytes()))
    require(sha(rec.pop("MANIFEST.sha256").encode()) == pins["manifest_sha256"], "producer manifest bytes")
    require(set(rec) == set(pins["record_files"]), "producer record file list")
    for n, text in rec.items():
        require(sha(text.encode()) == pins["record_files"][n], f"producer record bytes {n}")
    require(sha((FIX / "producer-handoff.json").read_bytes()) == pins["handoff_sha256"], "producer handoff bytes")
    return rec


def manifest_consistency():
    pins = json.loads((FIX / "producer-pins.json").read_text())
    rec = json.loads(gzip.decompress((FIX / "producer-record.json.gz").read_bytes()))
    man = {}
    for line in rec["MANIFEST.sha256"].splitlines():
        h, n = line.split(None, 1)
        man[n.strip().lstrip("./")] = h
    for k, v in pins["shipped"].items():
        require(man[v["source"]] == v["sha256"], f"shipped {k} is the manifest entry")
    for n, h in pins["record_files"].items():
        require(man[n] == h, f"record {n} is the manifest entry")
    for n, h in pins["not_shipped"].items():
        require(man[n] == h, f"pinned-only {n} is the manifest entry")
    require(len(man) == pins["manifest_entries"] == len(pins["shipped"]) + len(pins["record_files"]) + len(pins["not_shipped"]),
            "every manifest entry is shipped, recorded or pinned")
    return len(man)


def load_A():
    A = {(e, m): producer(f"producer-methodA-all18-{e}-{m}.json.gz") for e in EVENTS for m in SCALES}
    C = {k: producer(f"producer-controls-A-all18-{v}.json.gz") for k, v in CTRL_FILES.items()}
    C["archived|wrong_sym"] = producer("producer-controls-A-real8-archived-mt-wrong_sym.json.gz")
    Bnp = {(e, m): producer(f"producer-methodB-B-{e}-{m}.json.gz") for e in EVENTS for m in SCALES}
    Bnp.update({(e, "mt-n48"): producer(f"producer-methodB-B-{e}-mt-n48.json.gz") for e in EVENTS})
    return {"A": A, "C": C, "Bnp": Bnp}


# ------------------------------------------------------------------ census
def census_checks(cen, data):
    rows = {r["name"]: r for r in cen["routes"]}
    require(len(rows) == 18 and len({r["id"] for r in rows.values()}) == 18, "18 distinct directed contact routes")
    cells = {}
    for r in rows.values():
        cells.setdefault((r["position"], r["bubble_leg_role"] if r["position"] != "TS" else r["bubble_on"],
                          r["orientation"]), []).append(r["name"])
    require(len(cells) == 18 and all(len(v) == 1 for v in cells.values()), "3 positions x 3 bubble legs x 2 heavy flows")
    require({p for p, _, _ in cells} == {"TS", "TR1", "TR2"} and {o for _, _, o in cells} == {"o1", "o2"}, "partition axes")
    for pos in ("TS", "TR1", "TR2"):
        require(len({b for p, b, _ in cells if p == pos}) == 3, f"three bubble legs at {pos}")
    for r in rows.values():
        require(r["scaleless_by_momentum"] == r["census_proven_scaleless"], f"{r['name']} scaleless flag vs census")
        require(r["AutG"] == 2 and r["fermion_loop_sign"] == -1 and r["ghosts"] == 0 and r["powers"] == [1] * 5
                and r["gggg_vertices"] == 1, f"{r['name']} weight/topology")
    require(sorted(n for n, r in rows.items() if r["scaleless_by_momentum"]) == list(SCALELESS), "the eight scaleless IDs")
    require(sorted(n for n, r in rows.items() if r["opposite_beam_reference_zero"]) == list(TSPAIR), "the two TS-s IDs")
    real8 = sorted(set(rows) - set(SCALELESS) - set(TSPAIR))
    require(real8 == sorted(W.REAL8), "the eight scale-present real-family IDs")
    for n in real8:   # the analytic route's leg table is the census' own
        fam, bl, legs = W.REAL8[n]
        r = rows[n]
        require(r["position"] == fam and r["bubble_leg_role"] == bl and
                sorted({"q": "R2" if fam == "TR2" else "R1"}.get(x, x) for x in legs) == r["gggg_legs"],
                f"{n} analytic-route legs from the census")
    ids = {r["id"] for r in rows.values()}
    inter = {k: len(ids & set(v)) for k, v in cen["sets"].items()}
    require(inter == {k: (18 if k == "closed_H_180" else 0) for k in cen["sets"]}, f"non-overlap {inter}")
    mem = {k: len(ids & set(v)) for k, v in cen["membership_outside"].items() if ids & set(v)}
    require(mem == {"closed_H|ghost0|3": 18}, f"membership class {mem}")
    partners = {}
    for r in rows.values():
        partners.setdefault((r["position"], r["bubble_on"]), []).append(r["name"])
    require(all(len(v) == 2 for v in partners.values()) and len(partners) == 9, "nine orientation pairs")
    # every engine file carries exactly these IDs with the census classes
    sel = producer("producer-selection.json.gz")
    require({g["name"]: g["id"] for g in sel["graphs"]} == {n: r["id"] for n, r in rows.items()}, "producer selection IDs")
    ho = json.loads((FIX / "producer-handoff.json").read_text())
    require({n: v["id"] for n, v in ho["ids"].items()} == {n: r["id"] for n, r in rows.items()}, "handoff IDs")
    for (e, m), d in list(data["A"].items()) + [((k, "ctrl"), d) for k, d in data["C"].items()]:
        names = set(d["graphs"])
        want = set(real8) if d.get("set") == "real" else set(rows)
        require(names == want, f"engine file {e} {m} graph membership")
        for n in names:
            g = d["graphs"][n]
            require(g["id"] == rows[n]["id"] and g["scaleless"] == rows[n]["scaleless_by_momentum"]
                    and g["symmetry_factor"] == rows[n]["AutG"] and g["loop_sign"] == rows[n]["fermion_loop_sign"],
                    f"engine record {n} in {e} {m} matches the census")
            require(g["orientation_partner"] in rows and rows[g["orientation_partner"]]["position"] == rows[n]["position"]
                    and rows[g["orientation_partner"]]["bubble_on"] == rows[n]["bubble_on"] and g["orientation_partner"] != n,
                    f"orientation partner of {n}")
        sub = d["subsets"]["all_selected"]
        require(sorted(sub["names"]) == sorted(want) and sub["graphs"] == len(want), f"engine subset {e} {m}")
    return {"rows": rows, "real8": real8, "cells": {"|".join(k): v[0] for k, v in sorted(cells.items())},
            "intersections": inter, "membership": mem}


# ------------------------------------------------------------------ contact vertex
def contact_checks(rows):
    lor, col, num = CX.derive()
    for d, t in lor.items():
        require(all(ok and y == 0 for (_, y, ok) in t.values()), f"d={d}: only X, exact fit")
        require([t[i][0] for i in (1, 2, 3)] == [Fr(3), Fr(3, 2), Fr(-3, 2)], f"d={d}: Lorentz coefficients")
    for N, c in col.items():
        require(all(ok and v.b == 0 for (v, ok) in c.values()), f"SU({N}) colour exact")
        require([c[i][0].a for i in (1, 2, 3)] == [Fr(N), Fr(N, 2), Fr(-N, 2)], f"SU({N}) colour coefficients")
        require(num[N] == Fr(9 * N, 2), f"SU({N}) numerator 9N/2")
    sym = Fr(1, rows["D1868"]["AutG"])
    require(all(r["AutG"] == 2 for r in rows.values()), "AutG 2 everywhere")
    # (1/AutG)(-i)(-1)(i)(9N/2) -> real coefficient of I2/(16 pi^2) f X
    coef = sym * (-1) * num[3]
    require(coef == Fr(-27, 4), "Gamma = -(9N/4)/(16pi^2) I2 f X")
    require(abs(W.contact_coefficient(-1.0, 1.0, 3)[0] * 16 * math.pi ** 2 - float(coef)) < 1e-15,
            "analytic route uses the derived coefficient (eps^-1 of I2 is 1)")
    ward = CX.ward_checks()
    require(all(ward.values()), f"contact Ward/orientation {ward}")
    return {"lorentz_coefficients_d4_to_d8": ["3", "3/2", "-3/2"], "gmunu_Qrho_coefficient": "0",
            "colour_SU2": ["N", "N/2", "-N/2"], "colour_SU3": ["N", "N/2", "-N/2"], "numerator": "9N/2 f X",
            "symmetry_factor": "1/2 (AutG 2 of every route)", "Gamma": "-(9 N_c/4)/(16 pi^2) I2(Q^2) f^{abc} X",
            "D_dependent_rational_part": "none (identical exact coefficients in d = 4..8, contraction at most linear in d)",
            **ward}


# ------------------------------------------------------------------ events, states, Born
def event_inputs():
    pts = json.loads((BENCH / "gg-single-heavy-gluon-ghost/fixtures/points.json").read_text())
    out = {}
    for e, (pk, _) in EVENTS.items():
        p = [[float(x) for x in v] for v in pts[pk]["momenta_GeV"]]
        mt_exact = Fr(pts[pk]["mt"])
        out[e] = {"p": p, "fm": [[Fr(x) for x in v] for v in p], "mt_exact": mt_exact, "mt": float(mt_exact),
                  "mh_exact": Fr(pts[pk]["mh"])}
    return out


def ml_rows():
    rows = {}
    with open(BENCH / "oracle/two_loop_gg/closed_higgs_classes.csv") as f:
        for r in csv.DictReader(f):
            rows[(r["point"], r["class"], r["helicity"])] = (float(r["born"]), complex(float(r["full_re"]), float(r["full_im"])))
    return rows


def kinematics_checks(ev, data, ml, ctx):
    out = {}
    dev = K.gell_mann_check()
    require(dev < 1e-14, f"exact Gram / f T identity vs float SU(3): {dev}")
    out["gram_vs_su3_float"] = dev
    for e, x in ev.items():
        fm, mt = x["fm"], x["mt_exact"]
        md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        P = [a + b for a, b in zip(fm[2], fm[3])]
        inv = {"s": 2 * md(fm[0], fm[1]), "K": md(P, P), "R1": md([d - b for b, d in zip(fm[1], P)], [d - b for b, d in zip(fm[1], P)]),
               "R2": md([d - a for a, d in zip(fm[0], P)], [d - a for a, d in zip(fm[0], P)])}
        for m in SCALES:
            A = data["A"][(e, m)]
            require(all(Fr(A["invariants"][k]) == v for k, v in inv.items()), f"{e} {m}: engine used the public momenta")
            require(Fr(A["mt_used"]) == mt, f"{e} {m}: engine m_t")
            mu2 = Fr(A["mu2"]) if m == "mt" else Fr(1)
            require(abs(float(mu2) - (x["mt"] ** 2 if m == "mt" else 1.0)) <= 1e-12 * float(mu2), f"{e} {m}: scale")
        tot = [sum(v[i] for v in fm[2:]) - fm[0][i] - fm[1][i] for i in range(4)]
        require(max(abs(float(t)) for t in tot) < 1e-10, f"{e}: momentum conservation")
        c = ctx[e]["none"]
        p1, p2 = x["p"][0], x["p"][1]
        Kv = [a + b for a, b in zip(x["p"][2], x["p"][3])]
        for (e1, e2), J in zip(c["eps"], c["JK"]):
            require(K.mdot(e1, p2) == 0 and K.mdot(e2, p1) == 0 and e1[0] == 0 and e2[0] == 0,
                    f"{e}: opposite-beam reference exactly (eps^0 = 0, eps1.p2 = eps2.p1 = 0)")
            require(abs(K.mdot(e1, p1)) < 1e-12 and abs(K.mdot(e1, [z.conjugate() for z in e1]) + 1) < 1e-15, f"{e}: eps1")
            require(abs(K.mdot(Kv, J)) < 1e-9 * max(abs(z) for z in J) * Kv[0], f"{e}: K.J_K = 0")
        mlp = EVENTS[e][1]
        labs = [K.helicity_label(h) for h in c["hels"]]
        db = max(abs(K.colour_project(b, b).real / ml[(mlp, "TriangleR2", l)][0] - 1) for b, l in zip(c["borns"], labs))
        require(db < 1e-13, f"{e}: Born per helicity vs MadLoop {db}")
        bsum = c["born_sum"]
        require(abs(bsum / float(data["A"][(e, "mt")]["born_sum_GeV_minus2"]) - 1) < 1e-13, f"{e}: Born sum vs engine")
        out[e] = {"born_sum_GeV-2": bsum, "born_per_helicity_rel_vs_MadLoop": db,
                  "born_sum_rel_vs_engine": abs(bsum / float(data["A"][(e, "mt")]["born_sum_GeV_minus2"]) - 1)}
    return out


def helicity_slots(d):
    """The label of each per-graph helicity slot of an engine file, recovered from its labelled subset sums."""
    sub = d["subsets"]["all_selected"]
    labels = list(sub["helicity_raw"])
    out = []
    for ih in range(16):
        tot = {o: sum(cplx(d["graphs"][n]["helicity_raw"][ih]["complex"][str(o)]) for n in sub["names"]) for o in ORDERS}
        match = [l for l in labels if max(abs(tot[o] - cplx(sub["helicity_raw"][l]["complex"][str(o)])) for o in ORDERS)
                 <= 1e-12 * max([abs(v) for v in tot.values()] + [1e-300])]
        require(len(match) == 1, f"helicity slot {ih}")
        out.append(match[0])
    require(out == [K.helicity_label(h) for h in K.helicity_list()], "engine helicity order")
    return out


# ------------------------------------------------------------------ analytic route
def orient_map(rows):
    return {n: rows[n]["orientation"] for n in W.REAL8}


def analytic(ev, rows, cache, e, mu, n=64, ref="none", mutate=None, mt_scale=1.0):
    """Contact graphs of the real families from the analytic route (cached heavy tensors)."""
    x = ev[e]
    mt = x["mt"] * mt_scale
    mu2 = x["mt"] ** 2 if mu == "mt" else 1.0
    kh = (e, mu, n, mt_scale, mutate == "drop_hv_rational")
    if kh not in cache["heavy"]:
        t0 = time.perf_counter()
        cache["heavy"][kh] = W.heavy_tensors(x["p"], mt, mu2, n, drop_hv=(mutate == "drop_hv_rational"))
        cache["t_heavy"].append(time.perf_counter() - t0)
    kc = (e, ref, mt_scale)
    if kc not in cache["ctx"]:
        cache["ctx"][kc] = W.event_context(x["p"], mt, ref)
    t0 = time.perf_counter()
    res = W.sew(x["p"], mt, mu2, cache["ctx"][kc], cache["heavy"][kh][0], orient_map(rows), mutate)
    cache["t_sew"].append(time.perf_counter() - t0)
    return res


def graph_scale(A, nm):
    return max([abs(cplx(A["graphs"][nm]["helicity_raw"][ih]["complex"][str(o)])) for ih in range(16) for o in ORDERS] + [1e-300])


def compare_AB(A, B, names, what, tol=TOL_AB, floor=1e-6):
    worst = 0.0
    cs = lambda nm: max(abs(cplx(c[str(o)])) for ih in range(16) for c in A["graphs"][nm]["colour_component_amplitudes_raw"][ih]
                        for o in ORDERS)
    fs, fcs = max(graph_scale(A, n) for n in names), max(cs(n) for n in names)
    for nm in names:   # graph scale, floored at 1e-6 of the file scale (graphs that vanish identically in a control)
        sc, csc = max(graph_scale(A, nm), floor * fs), max(cs(nm), floor * fcs)
        for ih in range(16):
            for o in ORDERS:
                d = abs(cplx(A["graphs"][nm]["helicity_raw"][ih]["complex"][str(o)]) - B[nm]["hel"][ih][o]) / sc
                worst = max(worst, d)
                for x in range(3):
                    dc = abs(cplx(A["graphs"][nm]["colour_component_amplitudes_raw"][ih][x][str(o)]) - B[nm]["colour"][ih][o][x]) / csc
                    worst = max(worst, dc)
    require(worst <= tol, f"{what}: engine vs analytic route {worst:.3e}")
    return worst


def heavy_checks(ev, rows, cache, ml, vp):
    out = {}
    for e in EVENTS:
        info = cache["heavy"][(e, "mt", 64, 1.0, False)][1]
        for fam, i in info.items():
            sc = i["scale_maxabs_eps0"]
            require(i["Delta_min"] > 0, f"{e} {fam}: real Delta")
            require(i["uv_pole_maxabs"] <= 1e-14 * sc, f"{e} {fam}: UV pole of the triangle tensor cancels")
            require(max(i["ward_q_T_maxabs_eps0..2"] + i["ward_T_p_maxabs_eps0..2"]) <= 1e-11 * sc * 500, f"{e} {fam}: Ward")
            require(max(i["orientation_diff_maxabs_eps0..2"]) <= 1e-13 * sc, f"{e} {fam}: both heavy flows")
        heavy = cache["heavy"][(e, "mt", 64, 1.0, False)][0]
        c = cache["ctx"][(e, "none", 1.0)]
        par = W.parents(ev[e]["p"], c, heavy)
        labs = [K.helicity_label(h) for h in c["hels"]]
        mlp = EVENTS[e][1]
        rec = {}
        for fam, mlc in (("TR2", "TriangleR2"), ("TR1", "TriangleR1")):
            dh = max(abs(par[fam + "|o1"][i][0] + par[fam + "|o2"][i][0] - ml[(mlp, mlc, l)][1]) for i, l in enumerate(labs))
            tot = sum(par[fam + "|o1"][i][0] + par[fam + "|o2"][i][0] for i in range(16))
            ref = ml[(mlp, mlc, "sum")][1]
            require(dh <= 1e-9 * c["born_sum"] and abs(tot - ref) <= 1e-11 * abs(ref), f"{e} {fam}: parents vs MadLoop")
            rec[f"{fam}~MadLoop_{mlc}_eps0"] = {"per_helicity_max_abs_diff": dh, "sum_rel_diff": abs(tot - ref) / abs(ref)}
        # bridge-extracted parents (public 52-graph engine fixtures): orders 0, 1, 2 with orientation from the census
        t, inv, mu2, vsel, vlabels = vp[e]
        m1 = VPV.extract_parents(t, vsel, inv, mu2)
        for (q, line), hs in m1.items():
            fam = vp_parent_family(vsel, q)
            if fam is None:
                continue
            o = vp_parent_orientation(vsel, q)
            for k in (0, 1, 2):
                a = sum(2 * hs[i].get(k, 0) for i in range(16))
                b = sum(par[f"{fam}|{o}"][i][k] for i in range(16))
                dh = max(abs(2 * hs[i].get(k, 0) - par[f"{fam}|{o}"][vlabels_to_slot(vlabels, i)][k]) for i in range(16))
                require(abs(a - b) <= 1e-13 * abs(b) and dh <= 1e-13 * max(abs(par[f"{fam}|{o}"][i][k]) for i in range(16)),
                        f"{e} {fam} {o} eps^{k}: bridge-extracted parent {q}/{line}")
                key = f"{fam}|{o}~{q}/{line}|eps^{k}"
                rec[key] = {"sum_rel_diff": abs(a - b) / abs(b), "per_helicity_rel": dh / max(abs(par[f'{fam}|{o}'][i][k]) for i in range(16))}
        out[e] = {"heavy_info": info, "parents": rec}
    return out


def vlabels_to_slot(vlabels, i):
    return [K.helicity_label(h) for h in K.helicity_list()].index(vlabels[i])


def vp_parent_family(vsel, q):
    lines = vsel["one_loop_parents"][q]
    if sorted(lines) == ["K", "R2"]:
        return "TR2"
    if sorted(lines) == ["K", "R1"]:
        return "TR1"
    return None


def vp_parent_orientation(vsel, q):
    g = next(p["gluon"] for p in vsel["pairs"] if p["one_loop_parent"] == q)
    r = next(x for x in VS.census()["routes"] if x["name"] == g)
    top = set(VS.traces(r)[0]["edges"])
    first = VS.closed_cycle(r, top)[1]
    return "o1" if first[0] in ("g1", "g2") else "o2"


def vp_tables():
    vsel = VS.select()
    data = VPV.load_data()
    table = VPV.graph_table(data, vsel)
    out = {}
    for e in EVENTS:
        d0 = data[("real32", e, "mt")]
        inv = {k: float(Fr(v)) for k, v in d0["invariants"].items()}
        out[e] = (table[(e, "mt")], inv, float(d0["mu2"]), vsel, table[(e, "mt")]["labels"])
    return out


# ------------------------------------------------------------------ engine-file internal checks
def series_mul(a, b, lo=-1, hi=1):
    return {n: sum(a.get(n - k, 0) * b[k] for k in b if n - k in a) for n in range(lo, hi + 1)}


def exp_series(c, n=6):
    return {k: c ** k / math.factorial(k) for k in range(n)}


def engine_internal(data, rows):
    out = {"exp_vs_raw": 0.0, "mu_transport": 0.0, "partners": 0.0, "two_im_pole": 0.0, "subset_closure": 0.0,
           "deep_poles": 0.0}
    E2 = exp_series(2 * GAMMA_E)
    for e in EVENTS:
        Amt, Amu = data["A"][(e, "mt")], data["A"][(e, "mu1")]
        L = 2 * math.log(1.0 / float(Fr(Amt["mu2"])))
        for nm in rows:
            sc = graph_scale(Amu, nm)
            for ih in range(16):
                for d, lab in ((Amt, "mt"), (Amu, "mu1")):
                    raw = {int(k): cplx(v) for k, v in d["graphs"][nm]["helicity_raw"][ih]["complex"].items()}
                    ex = {int(k): cplx(v) for k, v in d["graphs"][nm]["helicity_exp"][ih]["complex"].items()}
                    out["deep_poles"] = max(out["deep_poles"], max(abs(raw[k]) for k in (-4, -3, -2)))
                    pred = series_mul(raw, E2)
                    out["exp_vs_raw"] = max(out["exp_vs_raw"], max(abs(pred[o] - ex[o]) for o in ORDERS) / sc)
                a = {int(k): cplx(v) for k, v in Amt["graphs"][nm]["helicity_raw"][ih]["complex"].items()}
                b = {int(k): cplx(v) for k, v in Amu["graphs"][nm]["helicity_raw"][ih]["complex"].items()}
                pred = series_mul(a, exp_series(L))
                out["mu_transport"] = max(out["mu_transport"], max(abs(pred[o] - b[o]) for o in ORDERS) / sc)
        for d in (Amt, Amu):
            for nm, g in d["graphs"].items():
                p = d["graphs"][g["orientation_partner"]]
                for o in ORDERS:
                    out["partners"] = max(out["partners"], abs(g["raw"]["two_re"][str(o)] - p["raw"]["two_re"][str(o)]),
                                          abs(g["raw"]["two_im"][str(o)] - p["raw"]["two_im"][str(o)]))
                out["two_im_pole"] = max(out["two_im_pole"], abs(g["raw"]["two_im"]["-1"]))
            sub = d["subsets"]["all_selected"]["raw"]
            for o in ORDERS:
                for part in ("two_re", "two_im"):
                    s = sum(d["graphs"][n]["raw"][part][str(o)] for n in sorted(d["graphs"]))
                    out["subset_closure"] = max(out["subset_closure"], abs(s - sub[part][str(o)]))
    require(out["deep_poles"] == 0, "eps^-4..eps^-2 exactly zero")
    require(out["exp_vs_raw"] < 1e-13, f"exp = e^(2 gamma eps) raw {out['exp_vs_raw']}")
    require(out["mu_transport"] < 1e-13, f"exact mu transport mt -> 1 GeV^2 {out['mu_transport']}")
    require(out["partners"] < 1e-20, f"orientation partners equal {out['partners']}")
    require(out["two_im_pole"] < 1e-30, f"2Im eps^-1 = 0 {out['two_im_pole']}")
    require(out["subset_closure"] < 1e-20, f"engine subset sums {out['subset_closure']}")
    return out


# ------------------------------------------------------------------ zeros and references
def all_numbers(g):
    for ih in range(16):
        for v in g["helicity_raw"][ih]["complex"].values():
            yield cplx(v)
        for v in g["helicity_exp"][ih]["complex"].values() if "helicity_exp" in g else ():
            yield cplx(v)
        for comp in g["colour_component_amplitudes_raw"][ih]:
            for v in comp.values():
                yield cplx(v)
    for part in ("two_re", "two_im"):
        for v in g["raw"][part].values():
            yield v


def zero_checks(data, rows, ev, cache):
    out = {"scaleless_max_abs_any_number_any_file": 0.0, "TS_nominal_rel_to_real": {}, "TS_under_reference_change": {},
           "contraction_factor": {}}
    files = list(data["A"].items()) + [((k, "ctrl"), d) for k, d in data["C"].items()]
    for (e, m), d in files:
        for nm in SCALELESS:
            if nm not in d["graphs"]:
                continue
            g = d["graphs"][nm]
            require(g["scaleless"] is True, f"{nm} scaleless flag in {e} {m}")
            mx = max(abs(z) for z in all_numbers(g))
            require(mx == 0, f"{nm} exactly zero in {e} {m}")
    for e in EVENTS:
        for m in SCALES:
            d = data["A"][(e, m)]
            real = max(abs(z) for n in W.REAL8 for z in all_numbers(d["graphs"][n]) if isinstance(z, complex))
            ts = max(abs(z) for n in TSPAIR for z in all_numbers(d["graphs"][n]) if isinstance(z, complex))
            require(ts <= 1e-28 * real, f"{e} {m}: TS pair zero at the opposite-beam reference {ts / real}")
            out["TS_nominal_rel_to_real"][f"{e}|{m}"] = ts / real
    for k, d in data["C"].items():
        if k.endswith(("wrong_sym", "eps1_to_p1")):
            continue
        real = max(abs(cplx(c[str(o)])) for n in W.REAL8 for ih in range(16)
                   for c in d["graphs"][n]["colour_component_amplitudes_raw"][ih] for o in ORDERS)
        ts = max(abs(cplx(c[str(o)])) for n in TSPAIR for ih in range(16)
                 for c in d["graphs"][n]["colour_component_amplitudes_raw"][ih] for o in ORDERS)
        require(ts >= real, f"{k}: TS pair becomes nonzero under the reference change ({ts / real:.2f} x real)")
        pair = {o: [sum(d["graphs"][n]["raw"]["two_re"][str(o)] for n in TSPAIR),
                    sum(d["graphs"][n]["raw"]["two_im"][str(o)] for n in TSPAIR)] for o in ORDERS}
        out["TS_under_reference_change"][k] = {"TS_over_real_colour_amplitude": ts / real, "TS_pair_raw": pair}
    # the analytic statement behind both zero kinds, on this package's own states
    for e in EVENTS:
        p1, p2 = ev[e]["p"][0], ev[e]["p"][1]
        for ref in ("none", "ref_top", "shift", "eps_generic"):
            c = W.event_context(ev[e]["p"], ev[e]["mt"], ref)
            f = max(max(abs(K.mdot(p2, e1)), abs(K.mdot(p1, e2))) for e1, e2 in c["eps"])
            out["contraction_factor"][f"{e}|{ref}"] = f
            require((f == 0) == (ref == "none"), f"{e} {ref}: (p2.eps1, p1.eps2) zero only at the opposite-beam reference")
    out["scaleless_reason"] = "Q = on-shell beam momentum: int d^Dl {1, l}/(l^2 (l-p_i)^2) = 0 in dim reg at any reference"
    return out


def reference_controls(data, rows, ev, cache):
    out = {}
    for k, d in data["C"].items():
        e, ref = k.split("|")
        if ref == "wrong_sym":
            prod = data["A"][(e, "mt")]
            rmax = 0.0
            for n in W.REAL8:
                for o in ORDERS:
                    for part in ("two_re", "two_im"):
                        a, b = prod["graphs"][n]["raw"][part][str(o)], d["graphs"][n]["raw"][part][str(o)]
                        rmax = max(rmax, abs(b - 2 * a) / max(abs(prod["graphs"][n]["raw"]["two_re"]["0"]), 1e-300))
            require(rmax < 1e-12, f"engine without AutG doubles every real-family graph {rmax}")
            out[k] = {"wrong_sym_over_production": 2.0, "max_rel_dev_from_2": rmax}
            continue
        require(d["control"] == {"shift": "ref_shift"}.get(ref, ref), f"control label {k}")
        require(complex(d["c1"]) == 0.37 + 0.21j and complex(d["c2"]) == -0.53 + 0.11j, f"control constants {k}")
        B = analytic(ev, rows, cache, e, "mt", ref=ref)
        # eps1 -> p1: the TR1 graphs vanish by the heavy-current Ward identity; compare them on the file scale
        w = compare_AB(d, B, W.REAL8, f"control {k}", floor=1.0 if ref == "eps1_to_p1" else 1e-6)
        out[k] = {"engine_vs_analytic_real8": w}
        if ref == "eps1_to_p1":
            tr1 = max(abs(B[n]["hel"][ih][o]) for n in W.REAL8 if W.REAL8[n][0] == "TR1" for ih in range(16) for o in ORDERS)
            tr2 = max(abs(B[n]["hel"][ih][o]) for n in W.REAL8 if W.REAL8[n][0] == "TR2" for ih in range(16) for o in ORDERS)
            tr1A = max(graph_scale(d, n) for n in W.REAL8 if W.REAL8[n][0] == "TR1")
            require(tr1 <= 1e-12 * tr2 and tr1A <= 1e-25 * tr2, "eps1 -> p1: TR1 (g1 on the closed top) vanishes")
            out[k]["TR1_over_TR2"] = {"analytic": tr1 / tr2, "engine": tr1A / tr2}
            out[k]["TS_vs_bridge"] = ts_bridge(d)
    return out


def ts_bridge(d):
    """eps1 -> p1: D1816 = R(D) [D0712 + D0322], D1817 = R(D) [D0713 + D0323], R = -(9N/8)/A_YM(D) per order."""
    br = VPV.producer("controls/tri8-archived-mt-eps1_to_p1")
    require(br["control"] == "eps1_to_p1", "bridge control label")
    labs = helicity_slots(br) if "subsets" in br else None
    dd = VSS.derived()
    aym = [x + y for x, y in zip(dd["A_g"] + [Fr(0)] * 4, dd["A_gh"] + [Fr(0)] * 4)]
    while aym and aym[-1] == 0:
        aym.pop()
    Rs = VSS.rational_series([Fr(-1), Fr(1)], aym, 4)   # (D-1)/A_YM-numerator
    R = {k: float(Fr(-27, 8) * v) for k, v in Rs.items()}
    out = {"R_series_eps0..2": [R[0], R[1], R[2]]}
    for mine, (g1, g2) in (("D1816", ("D0712", "D0322")), ("D1817", ("D0713", "D0323"))):
        worst, sc = 0.0, 0.0
        for ih in range(16):
            vb = {int(k): cplx(br["graphs"][g1]["helicity_raw"][ih]["complex"][k]) + cplx(br["graphs"][g2]["helicity_raw"][ih]["complex"][k])
                  for k in ("-1", "0", "1")}
            for nn in ORDERS:
                pred = sum(R[j] * vb.get(nn - j, 0) for j in range(0, nn + 2))
                va = cplx(d["graphs"][mine]["helicity_raw"][ih]["complex"][str(nn)])
                worst, sc = max(worst, abs(va - pred)), max(sc, abs(va))
        require(sc > 0 and worst <= 1e-13 * sc, f"{mine} vs bridge {g1}+{g2}: {worst / sc}")
        out[mine] = {"bridge": [g1, g2], "rel": worst / sc, "max_abs": sc}
    require(abs(R[0] + 27 / 8 * 3 / 15) < 1e-15, "R(4) = -(9/4)(3/10)")
    return out


# ------------------------------------------------------------------ results and uncertainties
CLASSES = {"TS_bubble_on_g1": ("TS", "g1"), "TS_bubble_on_g2": ("TS", "g2"), "TS_bubble_on_s": ("TS", "s"),
           "TR2_bubble_on_g1": ("TR2", "g1"), "TR2_bubble_on_q": ("TR2", "R2"), "TR2_bubble_on_K": ("TR2", "K"),
           "TR1_bubble_on_g2": ("TR1", "g2"), "TR1_bubble_on_q": ("TR1", "R1"), "TR1_bubble_on_K": ("TR1", "K")}


def subsets(rows):
    s = {"all18": sorted(rows), "real8": sorted(W.REAL8), "scaleless8": list(SCALELESS), "reference_zero2": list(TSPAIR)}
    for c, (pos, b) in CLASSES.items():
        s[c] = sorted(n for n, r in rows.items() if r["position"] == pos and r["bubble_on"] == b)
    for n in sorted(rows):
        s[n] = [n]
    return s


def to_exp(ser):
    return series_mul(ser, exp_series(2 * GAMMA_E), -1, 1)


def b_totals(B):
    """graph -> {order: complex helicity sum <B|M>} from analytic-route output."""
    return {n: {o: sum(B[n]["hel"][ih][o] for ih in range(16)) for o in ORDERS} for n in B}


def np_totals(Bnp):
    return {n: {o: complex(Bnp["graphs"][n]["raw"]["two_re"][str(o)], Bnp["graphs"][n]["raw"]["two_im"][str(o)]) / 2
                for o in ORDERS} for n in W.REAL8}


def fmt_u(x):
    """Round an uncertainty up to two significant digits (platform-stable)."""
    if x == 0:
        return "0"
    e = math.floor(math.log10(x))
    m = math.ceil(x / 10 ** (e - 1) - 1e-9)
    if m >= 100:
        m, e = 10, e + 1
    return f"{m / 10:.1f}e{e:+03d}"


U53 = 2.0 ** -53
ETA_INPUT = 16 * U53        # relative m_t input allowance (independent reconstructions: m_t = 175.00000000000017, 8.7 x 2^-53)
NOISE_PROBES = (-3, -1, 1, 3)   # m_t -> m_t (1 + 2 j 2^-53): re-rounded binary64 evaluations of the analytic route
NOISE_FACTOR = 4            # a-priori safety factor on the largest probe residual
MODEL = {"transport_u": True, "mask": True, "u_scale": 1.0}   # switched only by the corruption suite
UCOMP = ("engine_minus_analytic", "quadrature_n64_minus_n48", "binary64_implementations", "input_mt",
         "binary64_noise", "transport_consistency")


def zero_reason(rows, n, o, part):
    """Exact zeros used for the official enumeration (no numerical cutoff)."""
    r = rows[n]
    if not MODEL["mask"] and n in W.REAL8:
        return None
    if r["scaleless_by_momentum"]:
        return "momentum_scaleless"
    if r["opposite_beam_reference_zero"]:
        return "opposite_beam_reference"
    if part == "im" and o == -1:
        return "pole_2Im"          # I2 pole is momentum independent and the heavy current is real
    if part == "im" and W.REAL8[n][1] == "q":
        return "spacelike_bubble_2Im"   # I2(R<0) real and the heavy current is real
    return None


def zero_preconditions(ev):
    """Heavy current real (closed-top triangle legs 0, m_H^2 < 4 m_t^2, R < 0) and q-bubbles spacelike, exactly."""
    out = {}
    for e, x in ev.items():
        fm, mt, mh = x["fm"], x["mt_exact"], x["mh_exact"]
        md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        P = [a + b for a, b in zip(fm[2], fm[3])]
        R1 = [d - b for b, d in zip(fm[1], P)]
        R2 = [d - a for a, d in zip(fm[0], P)]
        H = [a + b - c for a, b, c in zip(fm[0], fm[1], P)]
        inv = {"R1": md(R1, R1), "R2": md(R2, R2), "pH2": md(H, H), "K": md(P, P), "4mt2": 4 * mt * mt}
        require(inv["R1"] < 0 and inv["R2"] < 0, f"{e}: q-bubbles spacelike")
        require(inv["pH2"] < inv["4mt2"] and abs(inv["pH2"] - mh * mh) < Fr(1, 10 ** 6), f"{e}: Higgs leg below the top threshold")
        require(inv["K"] > 0, f"{e}: K-bubble timelike (the only absorptive part)")
        out[e] = {k: float(v) for k, v in inv.items()}
    return out


def transport_coeffs(e, m, meas, ev):
    c = (2 * math.log(1.0 / ev[e]["mt"] ** 2) if m == "mu1" else 0.0) + (2 * GAMMA_E if meas == "exp" else 0.0)
    return [c ** j / math.factorial(j) for j in range(len(ORDERS))]


def transport(ser, t):
    return {o: sum(t[o - k] * ser[k] for k in ORDERS if k <= o) for o in ORDERS}


def engine_graph(A, n, meas):
    g = A["graphs"][n][meas]
    return {o: complex(g["two_re"][str(o)], g["two_im"][str(o)]) for o in ORDERS}


def graph_components(data, rows, ev, cache):
    """Per real-family graph, (event, m_t, raw), per order, separately for 2Re and 2Im: the six absolute components."""
    out = {}
    for e in EVENTS:
        x = ev[e]
        A = data["A"][(e, "mt")]
        B = b_totals(analytic(ev, rows, cache, e, "mt"))
        B48 = b_totals(analytic(ev, rows, cache, e, "mt", n=48))
        Bn = np_totals(data["Bnp"][(e, "mt")])
        h = 1e-6
        Bp = b_totals(analytic(ev, rows, cache, e, "mt", mt_scale=1 + h))
        Bm = b_totals(analytic(ev, rows, cache, e, "mt", mt_scale=1 - h))
        Pj = {j: b_totals(analytic(ev, rows, cache, e, "mt", mt_scale=1 + 2 * j * U53)) for j in NOISE_PROBES}
        for n in W.REAL8:
            a = engine_graph(A, n, "raw")
            dl = {o: 2 * (Bp[n][o] - Bm[n][o]) / (2 * h) for o in ORDERS}   # d(2<B|M>)/d ln m_t
            c = {}
            for o in ORDERS:
                vals = {"engine_minus_analytic": a[o] - 2 * B[n][o], "quadrature_n64_minus_n48": 2 * (B[n][o] - B48[n][o]),
                        "binary64_implementations": 2 * (B[n][o] - Bn[n][o]), "input_mt": dl[o] * ETA_INPUT}
                c[o] = {k: [abs(v.real), abs(v.imag)] for k, v in vals.items()}
                nz = [2 * (Pj[j][n][o] - B[n][o]) - dl[o] * 2 * j * U53 for j in NOISE_PROBES]
                c[o]["binary64_noise"] = [NOISE_FACTOR * max(abs(z.real) for z in nz), NOISE_FACTOR * max(abs(z.imag) for z in nz)]
                c[o]["transport_consistency"] = [0.0, 0.0]
            out[(e, n)] = c
    return out


def subset_guard(subs, rows):
    """ID membership: all18 is exactly the census ledger, partitioned into real8 + scaleless8 + reference_zero2 and into
    the nine classes; zero-valued IDs cannot be omitted silently."""
    require(len(subs["all18"]) == 18 and set(subs["all18"]) == set(rows), "all18 is the 18-ID ledger")
    parts = subs["real8"] + subs["scaleless8"] + subs["reference_zero2"]
    require(sorted(parts) == sorted(subs["all18"]), "real8 + scaleless8 + reference_zero2 partition all18")
    cls = [n for c in CLASSES for n in subs[c]]
    require(sorted(cls) == sorted(subs["all18"]) and all(len(subs[c]) == 2 for c in CLASSES), "nine classes of two partition all18")


def build_results(data, rows, ev, cache):
    subs = subsets(rows)
    subset_guard(subs, rows)
    res = {"values": {}, "uncertainty_components": {}, "zero_flags": {}, "masked_engine_residues": {}, "graph_u": {}}
    for n, r in sorted(rows.items()):
        res["zero_flags"][n] = ("momentum_scaleless" if r["scaleless_by_momentum"] else
                                "opposite_beam_reference" if r["opposite_beam_reference_zero"] else
                                "2Im_pole; 2Im all orders (spacelike bubble)" if n in W.REAL8 and W.REAL8[n][1] == "q" else
                                "2Im_pole" if n in W.REAL8 else None)
    src = graph_components(data, rows, ev, cache)
    for e in EVENTS:
        A0 = data["A"][(e, "mt")]
        for m in SCALES:
            A = data["A"][(e, m)]
            for meas in ("raw", "exp"):
                key3 = f"{e}|{m}|{meas}"
                t = transport_coeffs(e, m, meas, ev)
                tu = [abs(c) for c in t] if MODEL["transport_u"] else [1.0, 0.0, 0.0]
                gval, gcomp, resid = {}, {}, {}
                for n in rows:
                    a = engine_graph(A, n, meas)
                    gval[n] = {}
                    for o in ORDERS:
                        v = [a[o].real, a[o].imag]
                        for i, part in enumerate(("re", "im")):
                            if zero_reason(rows, n, o, part):
                                if v[i] != 0:
                                    resid.setdefault(n, {})[f"{o}|{part}"] = repr(v[i])
                                v[i] = 0.0
                        gval[n][o] = v
                    if n not in W.REAL8:
                        gcomp[n] = {c: {o: [0.0, 0.0] for o in ORDERS} for c in UCOMP}
                        continue
                    s = src[(e, n)]
                    gcomp[n] = {c: {o: [MODEL["u_scale"] * sum(tu[o - k] * s[k][c][i] for k in ORDERS if k <= o) for i in (0, 1)]
                                    for o in ORDERS} for c in UCOMP}
                    if (m, meas) != ("mt", "raw"):
                        tr = transport(engine_graph(A0, n, "raw"), t)
                        for o in ORDERS:
                            gcomp[n]["transport_consistency"][o] = [abs(a[o].real - tr[o].real), abs(a[o].imag - tr[o].imag)]
                    for o in ORDERS:
                        for i, part in enumerate(("re", "im")):
                            if zero_reason(rows, n, o, part):
                                for c in UCOMP:
                                    gcomp[n][c][o][i] = 0.0
                if resid:
                    res["masked_engine_residues"][key3] = resid
                res["graph_u"][key3] = {n: {o: [sum(gcomp[n][c][o][i] for c in UCOMP) for i in (0, 1)] for o in ORDERS}
                                        for n in W.REAL8}
                for sname, names in subs.items():
                    key = f"{key3}|{sname}"
                    vals = {o: [math.fsum(gval[n][o][i] for n in names) for i in (0, 1)] for o in ORDERS}
                    cu = {c: {str(o): [math.fsum(gcomp[n][c][o][i] for n in names) for i in (0, 1)] for o in ORDERS}
                          for c in UCOMP}
                    u = {str(o): [fmt_u(math.fsum(cu[c][str(o)][i] for c in UCOMP)) for i in (0, 1)] for o in ORDERS}
                    res["values"][key] = {"orders": {str(o): {"two_re": repr(v[0] + 0.0), "two_im": repr(v[1] + 0.0),
                                                              "u_two_re": u[str(o)][0], "u_two_im": u[str(o)][1]}
                                                     for o, v in vals.items()}}
                    if sname in ("all18", "real8") or sname in CLASSES or sname in W.REAL8:
                        res["uncertainty_components"][key] = {c: {o: [fmt_u(v[0]), fmt_u(v[1])] for o, v in cv.items()}
                                                              for c, cv in cu.items()}
    return res


def results_sanity(res, data, rows):
    """Published values vs engine subset sums (masked components excepted) and the producer summary."""
    for e in EVENTS:
        for m in SCALES:
            A = data["A"][(e, m)]
            for meas in ("raw", "exp"):
                v = res["values"][f"{e}|{m}|{meas}|all18"]["orders"]
                ref = A["subsets"]["all_selected"][meas]
                for o in ORDERS:
                    scale = abs(ref["two_re"][str(o)]) + abs(ref["two_im"][str(o)])
                    require(abs(float(v[str(o)]["two_re"]) - ref["two_re"][str(o)]) <= 1e-15 * scale and
                            abs(float(v[str(o)]["two_im"]) - ref["two_im"][str(o)]) <= 1e-15 * scale, f"{e} {m} {meas} all18 vs engine")
                    for p in ("re", "im"):
                        require(float(v[str(o)][f"u_two_{p}"]) < 1e-12 * scale, f"{e} {m} {meas} {o} u small")
                require(float(v["-1"]["two_im"]) == 0.0, f"{e} {m} {meas}: pole 2Im exactly zero")
    # every masked engine residue is binary dust relative to its graph
    worst = 0.0
    for key3, d in res["masked_engine_residues"].items():
        e, m, meas = key3.split("|")
        for n, cells in d.items():
            sc = max(abs(z) for z in engine_graph(data["A"][(e, m)], n, meas).values()) if n in W.REAL8 else \
                max(abs(z) for nn in W.REAL8 for z in engine_graph(data["A"][(e, m)], nn, meas).values())
            for val in cells.values():
                worst = max(worst, abs(float(val)) / sc)
    require(worst < 1e-28, f"masked engine residues are 30-digit dust: {worst}")
    ho = json.loads((FIX / "producer-handoff.json").read_text())
    for meas in ("raw", "exp"):
        for k, vv in ho[f"all18_{meas}"].items():
            e, m = k.split("|")
            for o, x in vv.items():
                mine = res["values"][f"{e}|{m}|{meas}|all18"]["orders"][o]
                require(abs(float(mine["two_re"]) - x["two_re"]) <= 1e-14 * abs(x["two_re"]) + 1e-30 and
                        abs(float(mine["two_im"]) - x["two_im"]) <= 1e-14 * abs(x["two_im"]) + 1e-30, f"handoff {k} {meas} {o}")
    return {"masked_engine_residue_max_rel_to_graph": worst}


# ------------------------------------------------------------------ independent review: pinned evidence and regressions
REV = FIX / "review"
REVIEW_MILESTONE_SHA256 = "1a710bda973d17ad1330da3e707a439ec1fe6f547f6eac87e3d4fda338054beb"
REVIEW_MANIFEST_SHA256 = "ccada02d8c22e6c98e9cd9bc15f35de546b769b284703722f364cdb4adf1f5af"
REVIEW_RUNS = {(e, m): f"review-run-{e}-{m}-" + ("chosen-contour" if m == "mt" else "nominal") + ".json.gz"
               for e in EVENTS for m in SCALES}
# coordinator read-back of the review (independently recomputed below from the pinned bytes)
READBACK = {"all18_max_complex_rel": 3.477375946e-15, "all18_worst_real_rel": 1.068959209e-13,
            "all18_worst_real_cell": "1TeV|mt|raw|1", "all18_max_imag_rel": 8.974481321e-15,
            "historical_u_outside": 28, "historical_u_worst_cell": "1TeV|mu1|D1913|0|re", "historical_u_worst_ratio": 9.677122793,
            "active_complex_above_1.6e-14": 12, "active_worst_complex_cell": "1TeV|mt|D1919|-1", "active_worst_complex_rel": 3.626614409e-12}
_RCACHE = {}


def review_file(name):
    if name not in _RCACHE:
        pins = json.loads((REV / "review-pins.json").read_text())
        raw = gzip.decompress((REV / name).read_bytes())
        require(sha(raw) == pins["files"][name]["sha256"], f"review bytes {name}")
        _RCACHE[name] = raw
    return json.loads(_RCACHE[name]) if name.endswith(".json.gz") else _RCACHE[name].decode()


def review_pins():
    pins = json.loads((REV / "review-pins.json").read_text())
    require(pins["milestone_sha256"] == REVIEW_MILESTONE_SHA256 and pins["manifest_sha256"] == REVIEW_MANIFEST_SHA256,
            "review pins name the delivered milestone and manifest")
    require(sha(gzip.decompress((REV / "review-milestone.json.gz").read_bytes())) == REVIEW_MILESTONE_SHA256, "review milestone bytes")
    man_raw = (REV / "review-MANIFEST.sha256").read_bytes()
    require(sha(man_raw) == REVIEW_MANIFEST_SHA256, "review manifest bytes")
    man = {}
    for line in man_raw.decode().splitlines():
        h, n = line.split(None, 1)
        man[n.strip().lstrip("./")] = h
    require(len(man) == pins["manifest_entries"] == 89, "review manifest entries")
    for k, v in pins["files"].items():
        require(man[v["source"]] == v["sha256"], f"review file {k} is its manifest entry")
        review_file(k)
    ms = json.loads(gzip.decompress((REV / "review-milestone.json.gz").read_bytes()))
    return {"milestone_sha256": REVIEW_MILESTONE_SHA256, "manifest_sha256": REVIEW_MANIFEST_SHA256, "manifest_entries": len(man),
            "files_shipped": len(pins["files"]), "milestone_keys": sorted(ms)[:40]}


def rev_graph(rg, n, meas):
    return {o: complex(rg["graphs"][n][meas][str(o)]["re"], rg["graphs"][n][meas][str(o)]["im"]) for o in ORDERS}


def all18_table(res):
    """24 complex all-18 coefficients (2 events x 2 scales x raw/exp x 3 orders): published vs reviewer."""
    rd = review_file("review-data.json.gz")["reviewer_all18_nominal"]
    rows_, cplx_max, re_max, im_max, pole_dust = [], (0, ""), (0, ""), (0, ""), 0.0
    for e in EVENTS:
        for m in SCALES:
            for meas in ("raw", "exp"):
                k3 = f"{e}|{m}|{meas}"
                for o in ORDERS:
                    p = res["values"][f"{k3}|all18"]["orders"][str(o)]
                    z = complex(float(p["two_re"]), float(p["two_im"]))
                    r = complex(*rd[k3][str(o)])
                    d = r - z
                    row = {"cell": f"{k3}|{o}", "published": [p["two_re"], p["two_im"]], "reviewer": [repr(r.real), repr(r.imag)],
                           "abs_diff_2Re": abs(d.real), "abs_diff_2Im": abs(d.imag),
                           "denominator_complex_abs": abs(z), "rel_complex": abs(d) / abs(z),
                           "denominator_abs_2Re": abs(z.real), "rel_2Re": abs(d.real) / abs(z.real),
                           "u_two_re": p["u_two_re"], "u_two_im": p["u_two_im"],
                           "abs_diff_2Re_over_u": abs(d.real) / float(p["u_two_re"])}
                    cplx_max = max(cplx_max, (row["rel_complex"], row["cell"]))
                    re_max = max(re_max, (row["rel_2Re"], row["cell"]))
                    if o == -1:
                        require(z.imag == 0.0, "published pole 2Im is the analytic zero")
                        pole_dust = max(pole_dust, abs(r.imag))
                        row["2Im"] = "analytic zero; reviewer value is binary64 dust"
                    else:
                        row["denominator_abs_2Im"] = abs(z.imag)
                        row["rel_2Im"] = abs(d.imag) / abs(z.imag)
                        row["abs_diff_2Im_over_u"] = abs(d.imag) / float(p["u_two_im"])
                        im_max = max(im_max, (row["rel_2Im"], row["cell"]))
                    require(row["abs_diff_2Re_over_u"] <= 1 and row.get("abs_diff_2Im_over_u", 0) <= 1,
                            f"review coverage: all18 {row['cell']} outside the published allowance")
                    rows_.append(row)
    require(len(rows_) == 24, "24 all-18 coefficients")
    require(abs(cplx_max[0] / READBACK["all18_max_complex_rel"] - 1) < 1e-6, f"max complex relative {cplx_max}")
    require(abs(re_max[0] / READBACK["all18_worst_real_rel"] - 1) < 1e-6 and re_max[1] == READBACK["all18_worst_real_cell"],
            f"worst real component {re_max}")
    require(abs(im_max[0] / READBACK["all18_max_imag_rel"] - 1) < 1e-6, f"max imaginary component {im_max}")
    require(pole_dust < 1e-21, "reviewer pole 2Im dust")
    # the worst real component is a cancellation: |sum| much smaller than the sum of |graph| contributions
    e, m, meas, o = re_max[1].split("|")
    f5 = lambda x: f"{x:.4e}"
    return {"headline": {"max_complex_rel_all18_24_coefficients": [f5(cplx_max[0]), cplx_max[1]],
                         "max_rel_real_component_all18": [f5(re_max[0]), re_max[1], "cancelled 2Re, see cancellation"],
                         "max_rel_imag_component_16_nonzero": [f5(im_max[0]), im_max[1]]},
            "rows": rows_, "max_complex_rel": cplx_max, "max_real_component_rel": re_max,
            "max_imag_component_rel_over_16_nonzero": im_max, "reviewer_pole_2Im_dust_max": pole_dust,
            "max_abs_diff_over_u": max(max(r["abs_diff_2Re_over_u"], r.get("abs_diff_2Im_over_u", 0)) for r in rows_),
            "note": "the complex metric (denominator |z|) and the componentwise metric (denominator |2Re| or |2Im|) are "
                    "different statistics; the componentwise worst case is a cancelled real part, see cancellation"}


def cancellation(res, data, cell):
    e, m, meas, o = cell.split("|")
    A = data["A"][(e, m)]
    tot = float(res["values"][f"{e}|{m}|{meas}|all18"]["orders"][o]["two_re"])
    absum = math.fsum(abs(A["graphs"][n][meas]["two_re"][o]) for n in W.REAL8)
    require(abs(tot) < 0.05 * absum, f"{cell}: worst real component is a cancellation")
    return {"cell": cell, "all18_2Re": tot, "sum_abs_graph_2Re": absum, "ratio": abs(tot) / absum}


def graph_coverage(res, data, rows):
    """Per-graph, per-component regression against the independent review: reviewer - engine vs published graph u.
    Exact-zero physics as in the official enumeration (no numerical cutoff)."""
    ho = review_file  # noqa
    summ = producer("producer-summary.json.gz")["points"]
    out = {"cells": 0, "masked_cells": 0, "max_ratio_to_u": (0, ""), "historical": [], "masked_reviewer_dust_max_rel": 0.0,
           "complex_rel": []}
    for (e, m), name in REVIEW_RUNS.items():
        rg = review_file(name)["results"]["nominal"]
        for meas in ("raw", "exp"):
            gu = res["graph_u"][f"{e}|{m}|{meas}"]
            for n in sorted(rows):
                a = engine_graph(data["A"][(e, m)], n, meas)
                r = rev_graph(rg, n, meas)
                sc = max(abs(z) for z in a.values()) if n in W.REAL8 else 1.0
                for o in ORDERS:
                    if meas == "raw" and n in W.REAL8:
                        out["complex_rel"].append((abs(r[o] - a[o]) / abs(a[o]), f"{e}|{m}|{n}|{o}", abs(r[o] - a[o])))
                    for i, part in enumerate(("re", "im")):
                        av, rv = (a[o].real, r[o].real) if i == 0 else (a[o].imag, r[o].imag)
                        if zero_reason(rows, n, o, part):
                            out["masked_cells"] += 1
                            if n in W.REAL8:
                                out["masked_reviewer_dust_max_rel"] = max(out["masked_reviewer_dust_max_rel"], abs(rv) / sc)
                            else:
                                require(rv == 0.0, f"{e} {m} {n}: reviewer zero graph")
                            continue
                        out["cells"] += 1
                        d = abs(rv - av)
                        u = gu[n][o][i]
                        out["max_ratio_to_u"] = max(out["max_ratio_to_u"], (d / u, f"{e}|{m}|{meas}|{n}|{o}|{part}"))
                        if meas == "raw":
                            uh = summ[f"{e}|{m}"]["graphs"][n]["u_raw"][f"two_{part}"][str(o)]
                            if d > uh:
                                out["historical"].append({"cell": f"{e}|{m}|{n}|{o}|{part}", "abs_diff": d, "historical_u_raw": uh,
                                                          "ratio_historical": d / uh, "new_u": u, "ratio_new": d / u})
    require(out["max_ratio_to_u"][0] <= 1, f"review coverage: per-graph {out['max_ratio_to_u']}")
    require(out["masked_reviewer_dust_max_rel"] < 1e-13, "reviewer dust on exact zeros")
    raw_active = sum(1 for _ in out["complex_rel"]) * 2 - sum(1 for (_, c, _) in out["complex_rel"]
                                                             if c.split("|")[3] == "-1" or W.REAL8[c.split("|")[2]][1] == "q")
    hist = sorted(out["historical"], key=lambda x: -x["ratio_historical"])
    require(len(hist) == READBACK["historical_u_outside"] and hist[0]["cell"] == READBACK["historical_u_worst_cell"] and
            abs(hist[0]["ratio_historical"] / READBACK["historical_u_worst_ratio"] - 1) < 1e-6,
            f"historical u enumeration {len(hist)} {hist[0]}")
    cr = sorted(out["complex_rel"], reverse=True)
    above = sum(1 for x in cr if x[0] > 1.6e-14)
    tied = sorted(c for r, c, _ in cr if r == cr[0][0])   # the pole is identical at both scales
    require(above == READBACK["active_complex_above_1.6e-14"] and READBACK["active_worst_complex_cell"] in tied and
            abs(cr[0][0] / READBACK["active_worst_complex_rel"] - 1) < 1e-6, f"active complex residuals {above} {cr[0]}")
    return {"nonzero_components_compared_raw_and_exp": out["cells"], "raw_nonzero_components": raw_active,
            "exact_zero_cells": out["masked_cells"], "max_reviewer_diff_over_published_u": out["max_ratio_to_u"],
            "masked_reviewer_dust_max_rel_to_graph": out["masked_reviewer_dust_max_rel"],
            "outside_historical_producer_u_raw": {"count": len(hist), "cells": hist},
            "active_complex_rel": {"cells": len(cr), "above_1.6e-14": above, "worst": cr[:3], "worst_tied_cells": tied,
                                   "denominator": "|engine complex graph value| at that order"}}


def helicity_regression(data, rows):
    """Per-helicity reviewer vs engine; denominator: the graph's largest |helicity value| over 16 helicities and 3 orders."""
    out = {}
    labels = [K.helicity_label(h) for h in K.helicity_list()]
    for (e, m), name in REVIEW_RUNS.items():
        rg = review_file(name)["results"]["nominal"]["graphs_per_helicity"]
        A = data["A"][(e, m)]
        w, wabs, wh = (0.0, ""), 0.0, (0.0, "")
        for n in W.REAL8:
            sc = 2 * graph_scale(A, n)
            for ih, lab in enumerate(labels):
                for o in ORDERS:
                    a = 2 * cplx(A["graphs"][n]["helicity_raw"][ih]["complex"][str(o)])
                    r = complex(rg[n][lab][str(o)]["re"], rg[n][lab][str(o)]["im"])
                    d = abs(r - a)
                    w = max(w, (d / sc, f"{n}|{lab}|{o}"))
                    wabs = max(wabs, d)
                    if abs(a) > 1e-3 * sc:
                        wh = max(wh, (d / abs(a), f"{n}|{lab}|{o}"))
        require(w[0] < 1e-13, f"{e} {m}: per-helicity reviewer vs engine {w}")
        out[f"{e}|{m}"] = {"max_abs_diff": wabs, "max_diff_over_graph_helicity_scale": w,
                           "max_rel_entries_above_1e-3_scale": wh}
    for n in TSPAIR + SCALELESS:
        for (e, m), name in REVIEW_RUNS.items():
            rg = review_file(name)["results"]["nominal"]["graphs_per_helicity"]
            require(all(rg[n][l][str(o)]["re"] == 0 and rg[n][l][str(o)]["im"] == 0 for l in labels for o in ORDERS),
                    f"{e} {m} {n}: reviewer exact zero per helicity")
    out["denominators"] = ("max_diff_over_graph_helicity_scale: |reviewer - engine| / max_{h,o}|2 M_h,o| of that graph; "
                           "max_rel_entries_above_1e-3_scale: |difference| / |entry| for entries above 1e-3 of that scale")
    return out


def ts_pair(gr, n_get):
    return {o: sum(n_get(gr, n, o) for n in TSPAIR) for o in ORDERS}


def o1_reference_pair(data, rows, ev, cache):
    """O1. The producer's residual A(all18) - B(real8) - A(TS pair) cancels any coherent change of A's TS pair; the
    reviewer's independent TS pair under the same changed reference detects it."""
    rd = review_file("review-data.json.gz")
    conv = {"archived": ("(24, 8, 2.0)", rd["tsconv_archived"]), "1TeV": ("(32, 8, 1.0)", rd["tsconv_1TeV"])}
    getA = lambda d, n, o: complex(d["graphs"][n]["raw"]["two_re"][str(o)], d["graphs"][n]["raw"]["two_im"][str(o)])
    out = {"producer_runs": {}, "reviewer_only": [], "tsconv_chosen_contour": {}}
    kappa = 1e-6
    for e in EVENTS:
        cfg, tc = conv[e]
        tol = [10 * x for x in tc["rel_diff_to_reference_per_order"][cfg][:3]]
        out["tsconv_chosen_contour"][e] = {"config": cfg, "reference_config": tc["reference_config"],
                                           "rel_diff_per_order_eps-1_to_eps2": tc["rel_diff_to_reference_per_order"][cfg],
                                           "status": "control-only contour convergence of the reviewer's TS family; not a universal bound"}
        rv = review_file(REVIEW_RUNS[(e, "mt")])["results"]
        for gname in rv:
            if gname == "nominal":
                continue
            ref = "shift" if gname == "ref_shift" else gname
            pr = ts_pair(rv[gname], lambda g, n, o: complex(g["graphs"][n]["raw"][str(o)]["re"], g["graphs"][n]["raw"][str(o)]["im"]))
            key = f"{e}|{ref}"
            if key not in data["C"]:
                out["reviewer_only"].append({"control": f"{e}|{gname}", "TS_pair_raw_abs": [abs(pr[o]) for o in ORDERS]})
                continue
            d = data["C"][key]
            pa = ts_pair(d, getA)
            B = b_totals(analytic(ev, rows, cache, e, "mt", ref=ref))
            a18 = {o: complex(math.fsum(d["graphs"][n]["raw"]["two_re"][str(o)] for n in rows),
                              math.fsum(d["graphs"][n]["raw"]["two_im"][str(o)] for n in rows)) for o in ORDERS}
            b8 = {o: 2 * sum(B[n][o] for n in W.REAL8) for o in ORDERS}
            res0 = {o: a18[o] - b8[o] - pa[o] for o in ORDERS}
            # coherent mutation of A's TS pair (both its all-18 sum and the pair itself)
            a18m = {o: a18[o] + kappa * pa[o] for o in ORDERS}
            pam = {o: (1 + kappa) * pa[o] for o in ORDERS}
            res1 = {o: a18m[o] - b8[o] - pam[o] for o in ORDERS}
            blind = max(abs(res1[o] - res0[o]) / abs(pa[o]) for o in ORDERS)
            require(blind < 1e-13 * 1e6 * kappa, f"{key}: producer residual is blind to a coherent TS-pair change")
            rel = [abs(pa[o] - pr[o]) / abs(pr[o]) for o in ORDERS]
            relm = [abs(pam[o] - pr[o]) / abs(pr[o]) for o in ORDERS]
            require(all(r <= t for r, t in zip(rel, tol)), f"{key}: TS pair engine vs reviewer {rel} (tol {tol})")
            require(all(r > t for r, t in zip(relm, tol)), f"{key}: reviewer comparison detects the coherent TS-pair change")
            out["producer_runs"][f"{e}|{gname}"] = {
                "producer_residual_max_rel": max(abs(res0[o]) / abs(pa[o]) for o in ORDERS),
                "producer_residual_change_under_mutation_rel": blind,
                "TS_pair_engine_vs_reviewer_rel_per_order": rel, "tolerance_10x_contour_convergence": tol,
                "TS_pair_mutated_vs_reviewer_rel_per_order": relm, "mutation_kappa": kappa}
    out["note"] = ("producer falsify.py forms A(all18) - B(real8) - A(D1816+D1817): a coherent change of A's pair cancels "
                   "identically (shown above). The independent changed-reference TS pair is the reviewer's "
                   "(credited): producer runs exist for archived ref_top/ref_shift/eps_generic/eps1_to_p1 and 1TeV "
                   "ref_top/eps_generic; ref_q, generic_new and 1TeV ref_shift are reviewer-only. eps1_to_p1 is the "
                   "bridge Ward relation checked in reference_controls.")
    return out


def o3_conjugation(rec, data):
    """O3. No shipped or recorded producer run used the inherited conj_i0 sheet switch; cite the review's reversal test."""
    ctrls = set()
    for k in [f"producer-methodA-all18-{e}-{m}.json.gz" for e in EVENTS for m in SCALES]:
        ctrls.add(producer(k)["control"])
    for d in data["C"].values():
        ctrls.add(d["control"])
    import re as _re
    queue = _re.findall(r"--control\s+(\S+)", rec["scripts/queue_A.txt"])
    logs = [n for n in rec if n.startswith("logs/")]
    logc = set()
    for n in logs:
        logc.update(_re.findall(r"--control\s+(\S+)", rec[n]))
    allc = ctrls | set(queue) | logc
    require(not any(c.startswith("conj") for c in allc), f"no producer run used conj_*: {sorted(allc)}")
    rd = review_file("review-data.json.gz")
    cite = {e: {fam: rd[f"conj_{e}"][fam]["reversed_minus_conj_causal_rel_per_order"] for fam in ("TS1", "TS2")} for e in EVENTS}
    sens = {e: {fam: rd[f"conj_{e}"][fam]["reversed_minus_causal_rel_per_order"] for fam in ("TS1", "TS2")} for e in EVENTS}
    return {"producer_controls_seen": sorted(allc), "conj_runs": 0,
            "review_full_contour_reversal_equals_conjugate_rel": cite, "review_reversal_minus_causal_rel": sens,
            "status": ("the true massive-sheet conjugation is blind in the nominal gauge (TS pair = 0); it is tested only by "
                       "the review's full contour reversal under switched references; no producer contact run exercised the "
                       "inherited conj_i0 switch")}


def positive_parent_depth():
    rd = review_file("review-data.json.gz")
    return {e: {o: {k: rd[f"positive_order_dependence_{e}"][o][k] for k in
                    ("share_from_positive_parent_orders_2Re", "share_from_positive_parent_orders_2Im")}
                for o in ("-1", "0", "1")} for e in EVENTS}


def review_regressions(res, data, rows, ev, cache, rec):
    out = {"pins": review_pins()}
    out["all18"] = all18_table(res)
    out["all18"]["cancellation"] = cancellation(res, data, out["all18"]["max_real_component_rel"][1])
    out["graphs"] = graph_coverage(res, data, rows)
    out["helicities"] = helicity_regression(data, rows)
    out["O1_reference_pair"] = o1_reference_pair(data, rows, ev, cache)
    out["O3_conjugation"] = o3_conjugation(rec, data)
    out["positive_parent_order_share_review"] = positive_parent_depth()
    return out


def sheet_checks(rows, ev, cache):
    """Timelike sheet: the K-line bubble carries all absorptive parts; the wrong sheet flips only their 2Im."""
    out = {}
    for e in EVENTS:
        B = b_totals(analytic(ev, rows, cache, e, "mt"))
        Bw = b_totals(analytic(ev, rows, cache, e, "mt", mutate="i2_wrong_sheet"))
        for n, (fam, bl, _) in W.REAL8.items():
            sc = max(abs(v) for v in B[n].values())
            for o in ORDERS:
                if bl == "q":
                    require(abs(B[n][o].imag) <= 1e-13 * sc and Bw[n][o] == B[n][o], f"{e} {n}: spacelike bubble is real")
                else:
                    require(abs(B[n][o].real - Bw[n][o].real) <= 1e-13 * sc, f"{e} {n}: sheet leaves 2Re")
            if bl == "K":
                require(abs(B[n][0].imag - Bw[n][0].imag) > 1e-3 * sc, f"{e} {n}: sheet changes 2Im eps^0")
        out[e] = {"K_bubble_2Im_eps0_physical_vs_wrong": {n: [2 * B[n][0].imag, 2 * Bw[n][0].imag] for n in W.REAL8
                                                           if W.REAL8[n][1] == "K"}}
    return out


# ------------------------------------------------------------------ corruptions
def rejected(name, fn, outlog):
    try:
        fn()
    except VerifyError as exc:
        outlog.append({"corruption": name, "rejected_by": str(exc)[:160]})
        return
    raise VerifyError(f"corruption not detected: {name}")


def corruptions(data, rows, cen, ev, cache, res=None):
    log = []
    if res is not None:
        def model(**kw):
            saved = (dict(MODEL), ETA_INPUT, NOISE_FACTOR)
            g = globals()
            try:
                for k, v in kw.items():
                    if k in MODEL:
                        MODEL[k] = v
                    else:
                        g[k] = v
                r = build_results(data, rows, ev, cache)
                results_sanity(r, data, rows)
                all18_table(r)
                graph_coverage(r, data, rows)
            finally:
                MODEL.clear()
                MODEL.update(saved[0])
                g["ETA_INPUT"], g["NOISE_FACTOR"] = saved[1], saved[2]
        rejected("uncertainty:historical_three_term_model_(no_input_no_noise)", lambda: model(ETA_INPUT=0.0, NOISE_FACTOR=0), log)
        rejected("uncertainty:no_linear_transport_to_mu1_exp", lambda: model(transport_u=False), log)
        rejected("uncertainty:all_u_times_0.4", lambda: model(u_scale=0.4), log)
        rejected("mask:engine_2Im_dust_published_instead_of_analytic_zeros", lambda: model(mask=False), log)
        rejected("membership:zero_valued_D1816_omitted_from_all18", lambda: subset_guard(
            {**subsets(rows), "all18": [n for n in sorted(rows) if n != "D1816"]}, rows), log)
        rejected("membership:scaleless_D1844_counted_in_real8", lambda: subset_guard(
            {**subsets(rows), "real8": sorted(W.REAL8) + ["D1844"]}, rows), log)

        def hel_labels_reversed():
            name = REVIEW_RUNS[("archived", "mt")]
            saved = _RCACHE[name]
            d = json.loads(saved)
            gph = d["results"]["nominal"]["graphs_per_helicity"]
            for n in gph:
                gph[n] = dict(zip(list(gph[n]), reversed(list(gph[n].values()))))
            try:
                _RCACHE[name] = json.dumps(d).encode()
                helicity_regression(data, rows)
            finally:
                _RCACHE[name] = saved
        rejected("review:reviewer_helicity_labels_reversed", hel_labels_reversed, log)
    A0 = data["A"][("archived", "mt")]
    for mut in W.MUTATIONS:
        if mut in ("drop_hv_rational",):
            rejected(f"analytic:{mut}", lambda: compare_AB(A0, analytic(ev, rows, cache, "archived", "mt", mutate=mut),
                                                         W.REAL8, mut), log)
        elif mut == "i2_wrong_sheet":
            rejected(f"analytic:{mut}", lambda: compare_AB(A0, analytic(ev, rows, cache, "archived", "mt", mutate=mut),
                                                         W.REAL8, mut), log)
        else:
            rejected(f"analytic:{mut}", lambda: compare_AB(A0, analytic(ev, rows, cache, "archived", "mt", mutate=mut),
                                                         W.REAL8, mut), log)
    rejected("analytic:heavy_families_exchanged", lambda: compare_AB(
        data["C"]["archived|eps_generic"], swapped_orientation(ev, rows, cache), W.REAL8, "orientation"), log)
    rejected("analytic:eps1_to_p1_with_swapped_gggg_lorentz", lambda: compare_AB(
        data["C"]["archived|eps1_to_p1"], analytic(ev, rows, cache, "archived", "mt", ref="eps1_to_p1",
                                                   mutate="swap_gggg_legs"), W.REAL8, "Ward projection"), log)
    rejected("analytic:quadrature_n8", lambda: compare_AB(A0, analytic(ev, rows, cache, "archived", "mt", n=8), W.REAL8, "n8"), log)

    def with_A(fn):
        d = copy.deepcopy(data)
        fn(d)
        return d
    # engine-data corruptions (each caught by a numerical or reconstruction check, after the pins)
    def drop_zero(d):
        del d["A"][("archived", "mt")]["graphs"]["D1771"]
    rejected("engine:drop_zero_valued_D1771", lambda: census_checks(cen, with_A(drop_zero)), log)

    def dup_orient(d):
        g = d["A"][("1TeV", "mt")]["graphs"]
        g["D1817"] = copy.deepcopy(g["D1816"])
    rejected("engine:duplicate_orientation_D1816_as_D1817", lambda: census_checks(cen, with_A(dup_orient)), log)

    def tiny_scaleless(d):
        d["C"]["1TeV|ref_top"]["graphs"]["D1894"]["helicity_raw"][5]["complex"]["0"] = [1e-40, 0.0]
    rejected("engine:scaleless_D1894_nonzero_1e-40_under_ref_top", lambda: zero_checks(with_A(tiny_scaleless), rows, ev, cache), log)

    def ts_nonzero(d):
        d["A"][("archived", "mu1")]["graphs"]["D1816"]["helicity_raw"][3]["complex"]["1"] = [1e-20, 0.0]
    rejected("engine:TS_pair_nonzero_at_nominal_reference", lambda: zero_checks(with_A(ts_nonzero), rows, ev, cache), log)

    def ts_zero_under_ref(d):
        for n in TSPAIR:
            for ih in range(16):
                for c in d["C"]["archived|shift"]["graphs"][n]["colour_component_amplitudes_raw"][ih]:
                    for o in c:
                        c[o] = [0.0, 0.0]
    rejected("engine:TS_pair_zero_under_ref_shift", lambda: zero_checks(with_A(ts_zero_under_ref), rows, ev, cache), log)

    def perturb(d):
        hs = d["A"][("archived", "mt")]["graphs"]["D1874"]["helicity_raw"]
        ih = max(range(16), key=lambda i: abs(cplx(hs[i]["complex"]["0"])))   # the dominant helicity
        v = hs[ih]["complex"]["0"]
        v[0] *= 1 + 1e-12
        v[1] *= 1 + 1e-12
    rejected("engine:D1874_dominant_helicity_eps0_times_(1+1e-12)", lambda: compare_AB(
        with_A(perturb)["A"][("archived", "mt")], analytic(ev, rows, cache, "archived", "mt"), W.REAL8, "perturb"), log)

    def colour_swap(d):
        g = d["A"][("1TeV", "mt")]["graphs"]["D1910"]["colour_component_amplitudes_raw"]
        for ih in range(16):
            g[ih][0], g[ih][1] = g[ih][1], g[ih][0]
    rejected("engine:D1910_colour_components_swapped", lambda: compare_AB(
        with_A(colour_swap)["A"][("1TeV", "mt")], analytic(ev, rows, cache, "1TeV", "mt"), W.REAL8, "colour"), log)

    def hel_swap(d):
        h = d["A"][("archived", "mt")]["graphs"]["D1868"]["helicity_raw"]
        h[0], h[15] = h[15], h[0]
    rejected("engine:D1868_helicity_slots_swapped", lambda: compare_AB(
        with_A(hel_swap)["A"][("archived", "mt")], analytic(ev, rows, cache, "archived", "mt"), W.REAL8, "helicity"), log)

    def mu_swap(d):
        d["A"][("1TeV", "mu1")] = copy.deepcopy(d["A"][("1TeV", "mt")])
    rejected("engine:mu1_file_replaced_by_mt", lambda: engine_internal(with_A(mu_swap), rows), log)

    def exp_bad(d):
        d["A"][("archived", "mt")]["graphs"]["D1916"]["helicity_exp"][2]["complex"]["1"][1] *= 1.001
    rejected("engine:exp_measure_edited", lambda: engine_internal(with_A(exp_bad), rows), log)

    def sym_off(d):
        g = d["C"]["archived|wrong_sym"]["graphs"]["D1913"]["raw"]["two_re"]
        g["0"] /= 2
    rejected("engine:wrong_sym_control_not_doubled", lambda: reference_controls_subset(with_A(sym_off), rows, ev, cache), log)

    def ts_bridge_bad(d):
        v = d["C"]["archived|eps1_to_p1"]["graphs"]["D1817"]["helicity_raw"][7]["complex"]["0"]
        v[0], v[1] = -v[0], -v[1]
    rejected("engine:TS_eps1_to_p1_sign_flip_vs_bridge", lambda: ts_bridge(with_A(ts_bridge_bad)["C"]["archived|eps1_to_p1"]), log)

    def mom(d):
        d["A"][("archived", "mt")]["invariants"]["K"] = str(Fr(d["A"][("archived", "mt")]["invariants"]["K"]) * (1 + Fr(1, 10 ** 12)))
    rejected("engine:invariant_K_edited", lambda: kinematics_checks(ev, with_A(mom), ml_rows(), cache_ctx(cache)), log)

    def ref_label(d):
        d["C"]["archived|shift"]["control"] = "ref_top"
    rejected("engine:control_label_mismatch", lambda: reference_controls(with_A(ref_label), rows, ev, cache), log)
    # census corruptions
    def cen_bad():
        c2 = copy.deepcopy(cen)
        r = next(x for x in c2["routes"] if x["name"] == "D1916")
        r["orientation"] = "o1" if r["orientation"] == "o2" else "o2"
        census_checks(c2, data)
    rejected("census:orientation_flag_of_D1916", cen_bad, log)

    def cen_overlap():
        c2 = copy.deepcopy(cen)
        c2["sets"]["vp52"] = c2["sets"]["vp52"] + [rows["D1845"]["id"]]
        census_checks(c2, data)
    rejected("census:contact_ID_inserted_into_vp52", cen_overlap, log)

    def cen_scaleless():
        c2 = copy.deepcopy(cen)
        next(x for x in c2["routes"] if x["name"] == "D1816")["census_proven_scaleless"] = True
        census_checks(c2, data)
    rejected("census:TS_s_marked_scaleless", cen_scaleless, log)
    return log


def cache_ctx(cache):
    return {e: {"none": cache["ctx"][(e, "none", 1.0)]} for e in EVENTS}


def reference_controls_subset(data, rows, ev, cache):
    d = {"A": data["A"], "C": {"archived|wrong_sym": data["C"]["archived|wrong_sym"]}}
    return reference_controls(d, rows, ev, cache)


def swapped_orientation(ev, rows, cache):
    """eps_generic control with the two heavy-flow tensors exchanged inside each orientation pair."""
    x = ev["archived"]
    mt, mu2 = x["mt"], x["mt"] ** 2
    heavy = cache["heavy"][("archived", "mt", 64, 1.0, False)][0]
    # break the C-even symmetry by evaluating the partner tensor of the *other* family
    bad = {"TR2": heavy["TR1"], "TR1": heavy["TR2"]}
    ctx = W.event_context(x["p"], mt, "eps_generic")
    return W.sew(x["p"], mt, mu2, ctx, bad, orient_map(rows))


# ------------------------------------------------------------------ costs and output
def producer_costs(rec, data):
    """Measured producer costs from the shipped GNU time logs and the engine files' own timing records."""
    runs = {}
    for n, text in rec.items():
        if not n.endswith(".time"):
            continue
        f = {}
        for line in text.splitlines():
            if ":" in line:
                k, _, val = line.strip().rpartition(": ")
                f[k] = val
        el = [float(x) for x in f["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":")]
        wall = el[-1] + 60 * el[-2] + (3600 * el[-3] if len(el) > 2 else 0)
        runs[n.split("/")[-1][:-5]] = {"wall_s": round(wall, 1), "cpu_s": round(float(f["User time (seconds)"]) + float(f["System time (seconds)"]), 1),
                                       "max_rss_MB": round(int(f["Maximum resident set size (kbytes)"]) / 1024, 1)}
    A = {k: v for k, v in runs.items() if k.startswith(("all18", "A-"))}
    B = {k: v for k, v in runs.items() if k.startswith("B-")}
    eng = {f"{e}|{m}": {k: round(x, 1) for k, x in data["A"][(e, m)]["timing"].items()} for e, m in data["A"]}
    return {"engine_runs": A, "analytic_numpy_runs": B, "archive_scan": runs.get("archive_scan"),
            "engine_process_s_total": round(sum(v["cpu_s"] for v in A.values()), 1),
            "analytic_numpy_process_s_total": round(sum(v["cpu_s"] for v in B.values()), 1),
            "engine_timing_records": eng}


def run(write=False, do_corruptions=True, write_costs=False):
    t_all = time.perf_counter()
    T = {}
    rep = {}
    t0 = time.perf_counter()
    rep["public_pins"] = public_pins()
    rep["producer_manifest_entries"] = manifest_consistency()
    producer_record()
    data = load_A()
    T["load_and_pins"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    cen = CC.select()
    cc = census_checks(cen, data)
    rows = cc["rows"]
    rep["census"] = {k: v for k, v in cc.items() if k != "rows"}
    rep["census"]["routes"] = {n: {k: r[k] for k in ("id", "position", "bubble_on", "Q", "gggg_legs", "orientation",
                                                     "scaleless_by_momentum", "opposite_beam_reference_zero")}
                               for n, r in sorted(rows.items())}
    T["census"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    rep["contact_vertex"] = contact_checks(rows)
    T["contact_exact"] = time.perf_counter() - t0
    ev = event_inputs()
    ml = ml_rows()
    cache = {"heavy": {}, "ctx": {}, "t_heavy": [], "t_sew": []}
    t0 = time.perf_counter()
    prod = {}
    for e in EVENTS:
        for m in SCALES:
            helicity_slots(data["A"][(e, m)])
            prod[(e, m)] = analytic(ev, rows, cache, e, m)
    T["analytic_route_fresh_4_event_scales"] = time.perf_counter() - t0
    rep["kinematics"] = kinematics_checks(ev, data, ml, cache_ctx(cache))
    rep["engine_vs_analytic"] = {f"{e}|{m}": compare_AB(data["A"][(e, m)], prod[(e, m)], W.REAL8, f"{e} {m}")
                                 for (e, m) in prod}
    rep["analytic_vs_producer_numpy"] = {}
    for (e, m), B in prod.items():
        Bn = data["Bnp"][(e, m)]
        w = max(abs(complex(*Bn["graphs"][n]["helicity_raw"][ih][str(o)]) - B[n]["hel"][ih][o]) / graph_scale(data["A"][(e, m)], n)
                for n in W.REAL8 for ih in range(16) for o in ORDERS)
        require(w < TOL_AB, f"{e} {m}: two binary64 implementations {w}")
        rep["analytic_vs_producer_numpy"][f"{e}|{m}"] = w
    t0 = time.perf_counter()
    vp = vp_tables()
    rep["heavy_current"] = heavy_checks(ev, rows, cache, ml, vp)
    T["heavy_current_anchors"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    rep["engine_internal"] = engine_internal(data, rows)
    T["engine_internal"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    L = {e: 2 * math.log(1.0 / ev[e]["mt"] ** 2) for e in EVENTS}
    moved = {}
    for e in EVENTS:
        B = prod[(e, "mt")]
        moved[e] = {n: [series_mul(B[n]["hel"][ih], exp_series(L[e]), -1, 1) for ih in range(16)] for n in W.REAL8}
    T["exact_scale_move_analytic"] = time.perf_counter() - t0
    rep["scale_move"] = {}
    for e in EVENTS:
        Bd = prod[(e, "mu1")]
        w = max(abs(moved[e][n][ih][o] - Bd[n]["hel"][ih][o]) / max(abs(Bd[n]["hel"][i][oo]) for i in range(16) for oo in ORDERS)
                for n in W.REAL8 for ih in range(16) for o in ORDERS)
        require(w < 1e-13, f"{e}: analytic route mu transport vs direct mu^2 = 1 {w}")
        rep["scale_move"][e] = {"analytic_transport_vs_direct": w}
    t0 = time.perf_counter()
    rep["zeros"] = zero_checks(data, rows, ev, cache)
    rep["reference_controls"] = reference_controls(data, rows, ev, cache)
    rep["timelike_sheet"] = sheet_checks(rows, ev, cache)
    T["zeros_references_sheet"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    rep["zero_preconditions"] = zero_preconditions(ev)
    res = build_results(data, rows, ev, cache)
    rep["results_sanity"] = results_sanity(res, data, rows)
    T["results_and_uncertainties"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    rep["review"] = review_regressions(res, data, rows, ev, cache, producer_record())
    T["review_regressions"] = time.perf_counter() - t0
    chart = {}
    for k, d in list(data["C"].items()) + [(f"{e}|{m}", data["A"][(e, m)]) for e, m in data["A"]]:
        if "complex_family_quadrature" in d:
            chart[k] = {kk: {"lambda_c": v["lambda_c"], "scalar_rel_change_m_vs_3m/4": v["scalar_rel_change_m_vs_3m/4"]}
                        for kk, v in d["complex_family_quadrature"].items()}
    rep["chart_TS_complex_family"] = chart
    rep["producer_costs"] = producer_costs(producer_record(), data)
    if do_corruptions:
        t0 = time.perf_counter()
        rep["corruptions"] = corruptions(data, rows, cen, ev, cache, res)
        T["corruptions"] = time.perf_counter() - t0
    out = {"schema": "gg-closed-higgs-four-gluon-contacts-results-v2",
           "observable": "bare 2<B|M2> (n_h^1 n_l^0), HV, Feynman gauge, opposite-beam polarisation reference, 16 helicities,"
                         " unit couplings, one top; raw = (i/16pi^2) mu^{2eps} d^Dk/(i pi^{D/2}) per loop, exp = e^{2 gamma eps} raw;"
                         " values in GeV^-2 (units of the public Born); gauge- and reference-dependent class, no total with other sets",
           "values_source": "engine (Method A) sums; uncertainties from the analytic route recomputed here",
           "exact_zero_enumeration": {
               "momentum_scaleless": "D1771 D1772 D1793 D1796 D1844 D1845 D1894 D1897: every component, every order",
               "opposite_beam_reference": "D1816 D1817 (nominal reference only): every component, every order",
               "pole_2Im": "2Im at eps^-1 of every graph: the I2 pole is momentum independent and the closed-top current "
                           "(legs 0, m_H^2 < 4 m_t^2, R < 0) is real",
               "spacelike_bubble_2Im": "2Im of D1868 D1871 D1910 D1913 at every order: I2(R < 0) and the current are real",
               "engine_residues": "the 30-digit engine's residues at these cells are kept in masked_engine_residues (max "
                                  "5.8e-31 of the graph); no numerical cutoff is used"},
           "uncertainty_model": (
               "Absolute, per graph, order and component (2Re, 2Im), built at (event, mu = m_t, raw) from six named terms: "
               "engine_minus_analytic |A - B|; quadrature_n64_minus_n48 |B64 - B48|; binary64_implementations "
               "|B(stdlib) - B(producer numpy)|; input_mt |dB/dln m_t| x 16 x 2^-53 (independent reconstructions carry "
               "m_t = 175.00000000000017, 8.7 x 2^-53 relative; momenta are the shared public binary64 strings); "
               "binary64_noise 4 x max_j |B(m_t(1 + 2j 2^-53)) - B - linear| over j = -3,-1,1,3 (re-rounded evaluations "
               "sample the route's rounding noise including cancellations; factor 4 a priori). Propagated linearly to "
               "mu^2 = 1 GeV^2 and to exp through |coefficients| of the exact real series e^{(L + 2 gamma_E [exp]) eps}, "
               "L = 2 ln(mu'^2/m_t^2), plus transport_consistency |A(target) - transport(A(m_t, raw))|. Subsets add graph "
               "terms linearly. Exact zeros carry u = 0. Calibration: the two constants (16 x 2^-53, factor 4) were set once, "
               "knowing the reviewer's m_t reconstruction and that the historical three-term u missed 28 reviewer "
               "components, and were not tuned after the coverage test; the independent review is therefore a "
               "validation, not a fit (max |reviewer - engine|/u <= 0.63 per graph component and <= 0.40 all18 on Python "
               "3.11-3.14; the noise term itself moves by up to 2x between Python builds). Not included, "
               "named separately: reference dependence and the TS complex-family chart (the published nominal numbers "
               "have neither)."),
           "zero_flags": res["zero_flags"], "values": res["values"], "uncertainty_components": res["uncertainty_components"],
           "masked_engine_residues": res["masked_engine_residues"],
           "checks": strip(rep)}
    text = json.dumps(out, indent=1, sort_keys=True) + "\n"
    T["total"] = time.perf_counter() - t_all
    T["heavy_tensor_builds"] = {"count": len(cache["t_heavy"]), "mean_s": sum(cache["t_heavy"]) / len(cache["t_heavy"])}
    T["sewing_calls"] = {"count": len(cache["t_sew"]), "mean_s": sum(cache["t_sew"]) / len(cache["t_sew"])}
    if write_costs:
        (HERE / "costs.json").write_text(json.dumps({"verifier_measured_s": strip_t(T), "python": sys.version.split()[0],
                                                     "note": "this machine; producer costs are in results.json checks.producer_costs"},
                                                    indent=1, sort_keys=True) + "\n")
    path = HERE / "results.json"
    if write:
        path.write_text(text)
        print("wrote results.json")
    else:
        pub = json.loads(path.read_text())
        if not do_corruptions:
            pub["checks"].pop("corruptions", None)
        _MAG.clear()
        for key, rec in pub["values"].items():
            for o, x in rec["orders"].items():
                _MAG[(key, o)] = max(abs(float(x["two_re"])), abs(float(x["two_im"])))
                _UTOT[(key, o)] = max(float(x["u_two_re"]), float(x["u_two_im"]))
        same(pub, json.loads(text), "")
        if path.read_text() == text:
            print("results.json reproduced byte for byte")
        else:
            print("results.json reproduced: published values exact, binary64 residual diagnostics within tolerance")
    print(json.dumps({"status": "PASS", "timing_s": T, "corruptions_rejected": len(rep.get("corruptions", []))}, indent=1))
    return out, T


_MAG = {}
_UTOT = {}


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def same(pub, new, path):
    """Published vs recomputed results.  Published values (two_re/two_im) and every non-numeric field: exact.
    Residual-type diagnostics and uncertainties (rounded binary64 differences, which move in their last bits between
    Python versions and libm builds): published u within a factor 3, other residuals within 10.  Other floats:
    relative 1e-5."""
    require(type(pub) is type(new) or (_num(pub) is not None and _num(new) is not None), f"results.json type at {path}")
    if isinstance(pub, dict):
        require(set(pub) == set(new), f"results.json keys at {path}: {sorted(set(pub) ^ set(new))[:5]}")
        if {"two_re", "two_im", "u_two_re", "u_two_im"} <= set(pub):   # one published order of one subset
            require(pub["two_re"] == new["two_re"] and pub["two_im"] == new["two_im"], f"published value at {path}")
            mag = max(abs(float(pub["two_re"])), abs(float(pub["two_im"])))
            for k in ("u_two_re", "u_two_im"):
                a, b = float(pub[k]), float(new[k])
                require(a == b or (a > 0 and b > 0 and 1 / 3 <= b / a <= 3) or abs(a - b) <= 1e-12 * mag,
                        f"published uncertainty at {path}/{k}: {pub[k]} vs {new[k]}")
            return
        for k in pub:
            same(pub[k], new[k], f"{path}/{k}")
        return
    if isinstance(pub, list):
        require(len(pub) == len(new), f"results.json length at {path}")
        for i, (a, b) in enumerate(zip(pub, new)):
            same(a, b, f"{path}[{i}]")
        return
    last = path.rsplit("/", 1)[-1]
    if isinstance(pub, str) and _num(pub) is None and "over_published_u" in path:
        return   # the location of the largest noise-normalised ratio may move between Python builds
    if last in ("two_re", "two_im") or _num(pub) is None or isinstance(pub, bool):
        if last == "rejected_by":
            require(pub.split(":")[0] == new.split(":")[0], f"results.json at {path}")
            return
        require(pub == new, f"results.json at {path}: {pub} vs {new}")
        return
    a, b = _num(pub), _num(new)
    if a == b:
        return
    if any(t in path for t in ("over_u", "over_published_u", "ratio_new", "/new_u", "/u_two_")):
        # quantities normalised by (or equal to) a binary64-noise-based allowance: factor 3, like u itself
        require(a > 0 and b > 0 and 1 / 3 <= b / a <= 3, f"results.json at {path}: {pub} vs {new}")
        return
    if isinstance(pub, str) or abs(a) < 1e-3:      # rounded residual / uncertainty
        # rounding-level residuals and uncertainty components: factor 10, or (components) within the larger of
        # 1e-14 x the subset's published magnitude and its published total u at that order
        floor = 0.0
        if path.startswith("/uncertainty_components/"):
            key, order = path.split("/")[2], path.split("/")[4].split("[")[0]
            floor = max(1e-14 * _MAG.get((key, order), 0.0), _UTOT.get((key, order), 0.0))   # within the published total u
        require((a > 0 and b > 0 and 0.1 <= b / a <= 10) or abs(a - b) <= floor, f"results.json at {path}: {pub} vs {new}")
    else:
        require(abs(a - b) <= 1e-5 * abs(a), f"results.json at {path}: {pub} vs {new}")


def strip_t(T):
    return {k: (round(v, 3) if isinstance(v, float) else strip_t(v) if isinstance(v, dict) else v) for k, v in T.items()}


def strip(x):
    """Checks section with floats rounded to 3 digits so results.json is platform-stable."""
    if isinstance(x, dict):
        return {str(k): strip(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [strip(v) for v in x]
    if isinstance(x, float):
        return fmt_u(abs(x)) if abs(x) < 1e-3 else float(f"{x:.6g}")
    if isinstance(x, complex):
        return [strip(x.real), strip(x.imag)]
    return x


def show_graph(name):
    data = load_A()
    ev = event_inputs()
    rows = {r["name"]: r for r in CC.select()["routes"]}
    cache = {"heavy": {}, "ctx": {}, "t_heavy": [], "t_sew": []}
    for e in EVENTS:
        for m in SCALES:
            A = data["A"][(e, m)]
            B = analytic(ev, rows, cache, e, m) if name in W.REAL8 else {}
            print(f"== {name} {e} {m} (raw, <B|M2> per helicity: engine | analytic)")
            for ih, h in enumerate(K.helicity_list()):
                a = [cplx(A["graphs"][name]["helicity_raw"][ih]["complex"][str(o)]) for o in ORDERS]
                b = [B[name]["hel"][ih][o] for o in ORDERS] if B else ["analytic zero"]
                print(K.helicity_label(h), " ".join(f"{z.real:+.15e}{z.imag:+.15e}i" for z in a), "|",
                      " ".join(f"{z.real:+.15e}{z.imag:+.15e}i" if isinstance(z, complex) else z for z in b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--no-corruptions", action="store_true")
    ap.add_argument("--graph")
    ap.add_argument("--costs", action="store_true", help="also write costs.json with this run's timings")
    a = ap.parse_args()
    if a.graph:
        show_graph(a.graph)
        return
    try:
        run(write=a.write, do_corruptions=not a.no_corruptions, write_costs=a.costs)
    except VerifyError as exc:
        print("FAIL:", exc)
        sys.exit(1)


if __name__ == "__main__":
    main()
