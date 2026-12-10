#!/usr/bin/env python3
"""Standard-library verifier of GG-NL0-PGFACT95, first stage: 53 factorised pure-gauge g g -> t tbar H two-loop graphs.

Run from anywhere (no network, no private path, no third-party module):
    python3 -B -I verify.py            # all checks and negative controls; compares with results.json; exit code 0 = pass
    python3 -B -I verify.py --write    # regenerate results.json (release steward only)

What it does, from the shipped fixtures and pinned public files of this repository only:
  pins        sha256 of every fixture and public input
  events      the two events equal their public sources; on-shell masses and momentum conservation
  census      the census of the 381 factorised pure-gauge graphs is regenerated from the public native catalogue with the
              producer's census code (producer/census.py) and must equal fixtures/census.json byte for byte; class counts;
              families of the audited inventory; the six withheld graphs are exactly the soft abelian-box graphs
  components  2Re, 2Im = 2 x the complex parts exactly; exp series = exp(2 gamma_E eps) x raw series
  allowances  the producer's allowance a recomputed from the shipped variation runs (exact), a propagated to the exp
              measure, u = max(2a, eps_ind x graph max) and 2u
  class sums  every published building-block sum equals the sum of its released graphs; no withheld graph enters
  ratio       exact gluon/ghost bubble ratio (6d - 5) = (19 - 12 eps) on the graph values of the 9 released pairs
  zeros       the opposite-beam reference zeros, derived structurally from the public routes
  independent |producer - independent| <= u for every value (2Re, 2Im: 2u), the review's own values
  C4a         ghost/gluon-bubble graphs = R_x(eps) x public quark-bubble graph, recomputed from public values
  ward_gggg   tree g g -> g g Ward identity with the four-gluon vertex
  5a          the producer's bubble transversality residuals against an order-scaled tolerance (precision check)
  refinement  the N52/lambda6 refinement against the allowance: counts of the measured exceedances
  not_bounds  the review's comparison of independent values with the bare allowance (17 of 208)
  controls    six negative controls, each checked for the failure it must produce
"""
import argparse
import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE / "producer"))

import census as CEN  # noqa: E402  (standard library only)
import topword as TW  # noqa: E402  (standard library only)

FIXTURES = ["fixtures/census.json", "fixtures/events.json", "fixtures/inventory-families.json", "fixtures/values.json.gz",
            "fixtures/variations.json.gz", "fixtures/independent.json.gz", "fixtures/producer-checks.json"]
PUBLIC = {
    "native_five": "benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz",
    "native_one": "benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz",
    "production": "benchmarks/gg-factorized-top-current/fixtures/production.json.gz",
    "shared_analytic": "benchmarks/gg-factorized-top-current/fixtures/shared-analytic.json.gz",
    "self_energy": "benchmarks/two-loop-gluon-self-energy.json",
    "mixed_points": "benchmarks/two-loop-complete-mixed-gg.json",
    "points": "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json",
    "single_heavy_results": "benchmarks/gg-single-heavy-gluon-ghost/results.json",
}
PINS_FILE = HERE / "fixtures" / "pins.json"
CONFIGS = [f"{ev}|{mu}|{b}" for ev in ("archived", "1TeV") for mu in ("mt", "1") for b in ("helicity", "helicity_ref_top")]
MEAS = ("raw", "exp")
SOFT = ["D0313", "D0314", "D0697", "D0698", "D1805", "D1806"]
SOFT_WORDS = {"ta~G~H~atb", "ta~H~G~atb"}       # abelian box currents a0-G-H-a0 / a0-H-G-a0
WIDE = {"D0248", "D0519", "D0945", "D0897", "D3494"}
EG = 0.5772156649015329
EXPC = [1.0]
for _k in range(1, 6):
    EXPC.append(EXPC[-1] * 2 * EG / _k)
DOC = {  # numbers stated in the README; the verifier recounts them
    "refinement_values": 844, "refinement_exceed_a": 78, "refinement_component_exceed_2a": 78,
    "refinement_component_exceed_1a": 111, "independent_allowance_test_values": 208, "independent_allowance_exceeded": 17,
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(p):
    p = Path(p)
    return json.load(gzip.open(p, "rt")) if p.suffix == ".gz" else json.loads(p.read_text())


def e3(x):
    return float("%.3g" % x)


def cx(L):
    return [complex(a, b) for a, b in L]


def gmax(ser):
    return max(abs(x) for x in ser)


class Ctx:
    def __init__(self):
        self.values = load(HERE / "fixtures/values.json.gz")
        self.var = load(HERE / "fixtures/variations.json.gz")
        self.ind = load(HERE / "fixtures/independent.json.gz")
        self.census = load(HERE / "fixtures/census.json")
        self.fam = load(HERE / "fixtures/inventory-families.json")
        self.events = load(HERE / "fixtures/events.json")
        self.pc = load(HERE / "fixtures/producer-checks.json")
        self.G = {g["name"]: g for g in self.values["graphs"]}
        self.n5 = {r["id"]: r for r in load(REPO / PUBLIC["native_five"])["routes"]}


# ============================================================================================ checks
def check_pins(ctx, out):
    pins = load(PINS_FILE)
    bad = [f for f in FIXTURES if sha(HERE / f) != pins["fixtures"].get(f)]
    bad += [p for p in PUBLIC.values() if sha(REPO / p) != pins["public"].get(p)]
    n = len(FIXTURES) + len(PUBLIC)
    out["pins"] = {"pass": not bad and len(pins["fixtures"]) == len(FIXTURES) and len(pins["public"]) == len(PUBLIC),
                   "compared": n, "measured": {"files": n, "mismatches": bad}}


def check_events(ctx, out):
    ev = ctx.events
    mixed = load(REPO / PUBLIC["mixed_points"])
    arch = next(x for x in mixed["points"] if x["point"] == "archived")
    pts = load(REPO / PUBLIC["points"])["authors1TeV"]
    same = (ev["archived"]["momenta_GeV"] == arch["momenta_GeV"] and ev["archived"]["mt_GeV"] == arch["mt_GeV"]
            and ev["archived"]["mh_GeV"] == arch["mh_GeV"] and ev["1TeV"]["momenta_GeV"] == pts["momenta_GeV"]
            and ev["1TeV"]["mt"] == pts["mt"] and ev["1TeV"]["mh"] == pts["mh"])
    worst = 0.0
    masses = {}
    for name, mt, mh in (("archived", ev["archived"]["mt_GeV"], ev["archived"]["mh_GeV"]),
                         ("1TeV", float(Fr(ev["1TeV"]["mt"])), float(Fr(ev["1TeV"]["mh"])))):
        p = ev[name]["momenta_GeV"]
        md = lambda a: a[0] ** 2 - a[1] ** 2 - a[2] ** 2 - a[3] ** 2  # noqa: E731
        E = p[0][0] + p[1][0]
        worst = max(worst, abs(md(p[0])) / E ** 2, abs(md(p[1])) / E ** 2, abs(md(p[2]) - mt ** 2) / mt ** 2,
                    abs(md(p[3]) - mt ** 2) / mt ** 2, abs(md(p[4]) - mh ** 2) / mh ** 2,
                    max(abs(p[0][i] + p[1][i] - p[2][i] - p[3][i] - p[4][i]) for i in range(4)) / E)
        masses[name] = {"sqrt_s_GeV": round(E, 9), "mt_GeV": round(mt, 9), "mh_GeV": round(mh, 9)}
    out["events"] = {"pass": same and worst < 1e-9, "compared": 2,
                     "measured": {"equal_to_public_sources": same, "max_rel_shell_or_conservation": e3(worst), "events": masses}}


def regenerate_census():
    """Run the producer's census code on the public inputs; return the JSON text its command line writes."""
    doc = CEN.census(load(REPO / PUBLIC["native_five"]), load(REPO / PUBLIC["self_energy"]))
    return json.dumps(doc, indent=1)


def soft_box(row, route):
    return row["class"] == "bubble_x_current" and TW.top_word(route) in SOFT_WORDS


def check_census(ctx, out):
    text = regenerate_census()
    fixture_text = (HERE / "fixtures/census.json").read_text()
    rows = ctx.census["rows"]
    s = ctx.census["summary"]
    cls = {}
    for r in rows:
        cls.setdefault(r["class"], []).append(r)
    fam = {f: set(v["ids"]) for f, v in ctx.fam["families"].items()}
    nonpub = {r["id"] for r in rows if r["class"] not in ("scaleless", "public")}
    computed = [r for r in rows if r["class"] in ("bubble_x_current", "bubble_x_bubble_no_top_loop", "bubble_x_triangle_no_top_loop")]
    withheld = sorted(r["name"] for r in computed if soft_box(r, ctx.n5[r["id"]]))
    released = sorted(r["name"] for r in computed if r["name"] not in withheld)
    published = sorted(ctx.G)
    ids53 = {r["id"] for r in computed if r["name"] in released}
    absent = {}
    for key in ("production", "shared_analytic", "single_heavy_results", "self_energy"):
        raw = (REPO / PUBLIC[key]).read_bytes()
        txt = gzip.decompress(raw).decode() if PUBLIC[key].endswith(".gz") else raw.decode()
        absent[PUBLIC[key]] = sum(1 for i in ids53 if i in txt)
    counts = {k: len(v) for k, v in sorted(cls.items())}
    m = {"regenerated_equals_fixture_bytes": text == fixture_text, "pure_gauge": s["pure_gauge"], "factorised": len(rows),
         "by_class": counts, "one_loop_products_family_equal": nonpub == fam["one-loop-products"],
         "scaleless_in_family": {r["id"] for r in cls["scaleless"]} <= fam["scaleless"],
         "public_in_family": {r["id"] for r in cls["public"]} <= fam["pure-gauge-gluon-self-energy"],
         "computed_by_producer": len(computed), "withheld_soft_boxes": withheld, "released": len(released),
         "released_equal_published": released == published,
         "released_ids_found_in_public_value_files": absent}
    ok = (m["regenerated_equals_fixture_bytes"] and s["pure_gauge"] == 2250 and len(rows) == 381
          and counts == {"bubble_x_bubble_no_top_loop": 6, "bubble_x_current": 39, "bubble_x_triangle_no_top_loop": 14,
                         "deferred_both_loops_on_top_line": 202, "public": 10, "scaleless": 74, "triangle_x_current": 36}
          and len(fam["one-loop-products"]) == 297 and m["one_loop_products_family_equal"] and m["scaleless_in_family"]
          and m["public_in_family"] and len(computed) == 59 and withheld == sorted(SOFT) and len(released) == 53
          and m["released_equal_published"] and not any(absent.values()))
    out["census"] = {"pass": ok, "compared": 2250, "measured": m}


def check_components(ctx, out):
    n = 0
    bad = 0
    worst_exp = 0.0
    for g in ctx.values["graphs"]:
        for key, cv in g["values"].items():
            for meas in MEAS:
                v = cv[meas]
                c = cx(v["complex"])
                n += 12
                if [2 * x.real for x in c] != v["2Re"] or [2 * x.imag for x in c] != v["2Im"]:
                    bad += 1
                if v.get("structural_zero"):
                    if any(x != 0 for x in c):
                        bad += 1
                    continue
                if meas == "raw":
                    e = cx(cv["exp"]["complex"])
                    sc = gmax(e)
                    for k in range(6):
                        pred = sum(EXPC[j] * c[k - j] for j in range(k + 1))
                        worst_exp = max(worst_exp, abs(pred - e[k]) / sc)
    out["components"] = {"pass": bad == 0 and worst_exp < 1e-14, "compared": n,
                         "measured": {"2Re_2Im_not_twice_complex": bad, "exp_vs_exp(2gammaE eps)_x_raw_rel_graph_max": e3(worst_exp)}}


def allowance(ctx, g, key):
    rec = ctx.var["graphs"][g["name"]][key]
    f = cx(rec["production"])
    sc = gmax(f)
    al = [1e-14 * sc] * 6
    used = ("N34", "lam4", "massless", "ndim", "nface") if g["class"] == "bubble_x_current" else ("massless",)
    for v in used:
        al = [a + abs(x - y) for a, x, y in zip(al, f, cx(rec[v]))]
    return f, al


def check_allowances(ctx, out):
    n = 0
    bad = []
    resid = 0.0
    for g in ctx.values["graphs"]:
        for key, cv in g["values"].items():
            ev = key.split("|")[0]
            f, a = allowance(ctx, g, key)
            aexp = [sum(EXPC[j] * a[k - j] for j in range(k + 1)) for k in range(6)]
            eps = 1e-7 if (ev == "1TeV" and g["name"] in WIDE) else 1e-9
            if g["eps_ind"][ev] != eps:
                bad.append((g["name"], key, "eps_ind"))
            if cv["raw"].get("structural_zero"):
                resid = max(resid, gmax(f))
                if gmax(f) != cv["raw"]["producer_binary64_residual_max_abs"]:
                    bad.append((g["name"], key, "residual"))
                continue
            if cx(cv["raw"]["complex"]) != f:
                bad.append((g["name"], key, "production"))
            for meas, al in (("raw", a), ("exp", aexp)):
                v = cv[meas]
                sc = gmax(cx(v["complex"]))
                u = [max(2 * x, eps * sc) for x in al]
                n += 6
                if v["a"] != al or v["u"] != u or v["2u"] != [2 * x for x in u]:
                    bad.append((g["name"], key, meas))
    out["allowances"] = {"pass": not bad and resid < 1e-37, "compared": n,
                         "measured": {"mismatches": bad[:10], "structural_zero_producer_residual_max_GeV^-2": e3(resid)}}


def class_sums(ctx, graphs):
    res = {}
    for key in CONFIGS:
        groups = {}
        for g in graphs:
            for lab in dict.fromkeys([g["class"], g["subclass"], g["subclass"] + "|" + g["massless_loops"]]):
                for meas in MEAS:
                    v = g["values"][key][meas]
                    s = groups.setdefault(lab, {}).setdefault(meas, {"graphs": [], "2Re": [0.0] * 6, "2Im": [0.0] * 6, "sum_2u": [0.0] * 6})
                    s["graphs"].append(g["name"])
                    s["2Re"] = [x + y for x, y in zip(s["2Re"], v["2Re"])]
                    s["2Im"] = [x + y for x, y in zip(s["2Im"], v["2Im"])]
                    s["sum_2u"] = [x + y for x, y in zip(s["sum_2u"], v.get("2u", [0.0] * 6))]
        res[key] = groups
    return res


def check_class_sums(ctx, out):
    mine = class_sums(ctx, ctx.values["graphs"])
    pub = ctx.values["class_sums"]
    names = {n for key in pub for grp in pub[key].values() for m in grp.values() for n in m["graphs"]}
    n = sum(len(m["graphs"]) for key in pub for grp in pub[key].values() for m in grp.values())
    out["class_sums"] = {"pass": mine == pub and not names & set(SOFT), "compared": n,
                         "measured": {"equal_to_sum_of_graphs": mine == pub, "groups": len(pub["archived|mt|helicity"]),
                                      "withheld_graphs_in_any_sum": sorted(names & set(SOFT))}}


def ratio_relation(ctx, graphs=None, ghost_sign=1):
    """gluon-bubble graph = (19 - 12 eps) x ghost-bubble graph with the same top word, as Laurent series."""
    graphs = graphs or ctx.values["graphs"]
    by = {}
    for g in graphs:
        if g["subclass"] in ("bubble_x_current/ghost-bubble", "bubble_x_current/gluon-bubble"):
            by.setdefault(g["top_word"], {})[g["subclass"].split("/")[1]] = g
    pairs = [(w, d["gluon-bubble"], d["ghost-bubble"]) for w, d in sorted(by.items()) if len(d) == 2]
    worst = 0.0
    n = 0
    for w, G, Hh in pairs:
        for key in CONFIGS:
            for meas in MEAS:
                gv = cx(G["values"][key][meas]["complex"])
                hv = [ghost_sign * x for x in cx(Hh["values"][key][meas]["complex"])]
                sc = gmax(gv)
                for k in range(6):
                    pred = 19 * hv[k] - (12 * hv[k - 1] if k else 0)
                    worst = max(worst, abs(gv[k] - pred) / sc)
                    n += 1
    return pairs, n, worst


def check_ratio(ctx, out):
    # exact: A_gl / A_gh = (3(6d-5)/(4(d-1))) / (3/(4(d-1))) = 6d - 5; at d = 4 - 2 eps: 19 - 12 eps
    d0, d1 = Fr(4), Fr(-2)            # d = d0 + d1 eps
    exact = (6 * d0 - 5, 6 * d1) == (Fr(19), Fr(-12))
    pairs, n, worst = ratio_relation(ctx)
    out["gluon_ghost_ratio"] = {"pass": exact and len(pairs) == 9 and worst < 1e-11, "compared": n,
                                "measured": {"exact_A_gl_over_A_gh": "6d-5 = 19-12eps", "pairs": len(pairs),
                                             "top_words": [p[0] for p in pairs], "max_rel_graph_max": e3(worst)}}


def structural_zeros(ctx):
    z = []
    for r in ctx.census["rows"]:
        if r["class"] not in ("bubble_x_current", "bubble_x_bubble_no_top_loop", "bubble_x_triangle_no_top_loop"):
            continue
        rt = ctx.n5[r["id"]]
        ext = dict(zip(("g1", "g2", "t", "tbar", "H"), rt["external_vertices"]))
        V = ext["g1"]
        if V != ext["g2"] or rt["vertices"][str(V)] != "V_37":
            continue
        top = set(v for L in r["loops"] if L["top_props"] for v in L["vertices"])
        ml = [L for L in r["loops"] if not L["top_props"] and V in L["vertices"]]
        if ml and not (set(ml[0]["vertices"]) - {V}) & top:
            z.append(r["name"])
    return sorted(z)


def check_zeros(ctx, out, graphs=None, values_key="helicity"):
    graphs = graphs or ctx.values["graphs"]
    G = {g["name"]: g for g in graphs}
    zs = structural_zeros(ctx)
    flagged = sorted(g["name"] for g in graphs if g["reference_zero_opposite_beam"])
    bad = []
    top_min = math.inf
    n = 0
    for nm in sorted(set(zs) - set(SOFT)):
        g = G[nm]
        for key in CONFIGS:
            ind = ctx.ind["graphs"][nm][key]
            for meas in MEAS:
                c = cx(g["values"][key][meas]["complex"])
                n += 6
                if key.endswith("|" + values_key):
                    if any(x != 0 for x in c) or any(complex(*x) != 0 for x in ind[meas]):
                        bad.append((nm, key, meas))
                else:
                    top_min = min(top_min, gmax(c))
    ok = (len(zs) == 17 and flagged == sorted(set(zs) - set(SOFT)) and not bad and top_min > 1e-12)
    return ok, {"structural_zeros_all_59": zs, "released_zeros": len(flagged), "nonzero_at_beam": len(bad), "first_nonzero": bad[:3],
                "min_graph_max_at_top_reference_GeV^-2": e3(top_min)}, n


def check_reference_zeros(ctx, out):
    ok, m, n = check_zeros(ctx, out)
    out["reference_zeros"] = {"pass": ok, "compared": n, "measured": m}


def independent_rows(ctx, graphs=None):
    graphs = graphs or ctx.values["graphs"]
    rows = []
    for g in graphs:
        ig = ctx.ind["graphs"][g["name"]]
        for key in CONFIGS:
            slot = ig[key]
            src = slot.get("refined", slot)
            for meas in MEAS:
                v = g["values"][key][meas]
                p = cx(v["complex"])
                q = cx(src[meas])
                sc = gmax(p)
                for k in range(6):
                    d = p[k] - q[k]
                    if v.get("structural_zero"):
                        u = 0.0
                    else:
                        u = v["u"][k]
                    rows.append({"name": g["name"], "key": key, "meas": meas, "order": k - 4, "route": ig["route"],
                                 "refined": "refined" in slot, "d": abs(d), "dRe2": abs(2 * d.real), "dIm2": abs(2 * d.imag),
                                 "u": u, "sc": sc, "zero": bool(v.get("structural_zero")),
                                 "ok": (abs(d) == 0) if v.get("structural_zero") else (abs(d) <= u and max(abs(2 * d.real), abs(2 * d.imag)) <= 2 * u)})
    return rows


def check_independent(ctx, out):
    rows = independent_rows(ctx)
    fails = [r for r in rows if not r["ok"]]
    worst = {}
    for r in rows:
        if r["zero"] or r["sc"] == 0:
            continue
        k = "%s|%s|eps^%d" % (r["key"].split("|")[0], r["route"], r["order"])
        worst[k] = max(worst.get(k, 0.0), r["d"] / r["sc"])
    c3 = max(r["d"] / r["sc"] for r in rows if r["route"] == "C3" and not r["zero"] and r["sc"])
    seag = [r for r in rows if r["key"].endswith("ref_top") and ctx.G[r["name"]]["subclass"] in
            ("bubble_x_current/s-channel-four-gluon-bubble", "bubble_x_current/shared-four-gluon-vertex")]
    out["independent"] = {"pass": not fails, "compared": len(rows),
                          "measured": {"values": len(rows), "failures": [(r["name"], r["key"], r["meas"], r["order"]) for r in fails[:8]],
                                       "structural_zero_values": sum(r["zero"] for r in rows),
                                       "max_d_over_u": e3(max(r["d"] / r["u"] for r in rows if r["u"])),
                                       "max_rel_graph_max": {k: e3(v) for k, v in sorted(worst.items())}}}
    out["exact_pieces_20_without_top_loop"] = {"pass": c3 < 1e-11, "compared": sum(r["route"] == "C3" for r in rows),
                                               "measured": {"max_rel_graph_max": e3(c3), "tolerance": 1e-11}}
    out["seagull_and_shared_vertex_top_reference"] = {
        "pass": all(r["ok"] for r in seag) and len({r["name"] for r in seag}) == 15, "compared": len(seag),
        "measured": {"graphs": len({r["name"] for r in seag}), "max_d_over_u": e3(max(r["d"] / r["u"] for r in seag if r["u"]))}}
    return rows


def check_c4a(ctx, out):
    prod = load(REPO / PUBLIC["production"])
    sh = load(REPO / PUBLIC["shared_analytic"])
    n1 = {r["id"]: r for r in load(REPO / PUBLIC["native_one"])["routes"]}
    # exact R series: R_gl = -3(6d-5)/(4(d-2)), R_gh = -3/(4(d-2)), d = 4 - 2 eps -> 1/(2(1-eps)) = sum eps^k / 2
    Rgh = [Fr(-3, 8)] * 6
    Rgl = [Fr(-57, 8)] + [Fr(-21, 8)] * 5
    ok = True
    worst = 0.0
    n = 0
    pairs = []
    for nm, e in sorted(ctx.ind["C4a_ratio_500GeV_beam"]["graphs"].items()):
        g = ctx.G[nm]
        R = Rgl if e["kind"] == "gluon" else Rgh
        for run, mu in (("archived", "mt"), ("archived_mu1", "1")):
            pid = e[run]["public_id"]
            ok &= TW.top_word(n1[pid]) == g["top_word"]
            src = prod["runs"][run]["graphs"] if pid in prod["runs"][run]["graphs"] else sh[run]
            Q = [complex(float(a), float(b)) for a, b in src[pid]["complex_raw"]]
            pred = [sum(float(R[i]) * Q[k - i] for i in range(k + 1)) for k in range(6)]
            mine = cx(g["values"][f"archived|{mu}|helicity"]["raw"]["complex"])
            sc = gmax(mine)
            for k in range(6):
                worst = max(worst, abs(mine[k] - pred[k]) / sc)
                n += 1
            pairs.append((nm, e[run]["public_quark_graph"]))
    ok &= [float(x) for x in Rgl] == [c[0] for c in ctx.ind["C4a_ratio_500GeV_beam"]["R_gluon"]]
    out["C4a_ratio_to_public"] = {"pass": ok and worst < 1e-9 and len(pairs) == 36, "compared": n,
                                  "measured": {"graphs": len(pairs) // 2, "max_rel_graph_max": e3(worst), "tolerance": 1e-9,
                                               "pairing": "same top word, from the public native routes"}}


# ------------------------------------------------------------------ tree g g -> g g Ward identity (four-gluon vertex)
def _gellmann():
    z = [[0j] * 3 for _ in range(3)]
    L = [[r[:] for r in z] for _ in range(8)]
    L[0][0][1] = L[0][1][0] = 1
    L[1][0][1], L[1][1][0] = -1j, 1j
    L[2][0][0], L[2][1][1] = 1, -1
    L[3][0][2] = L[3][2][0] = 1
    L[4][0][2], L[4][2][0] = -1j, 1j
    L[5][1][2] = L[5][2][1] = 1
    L[6][1][2], L[6][2][1] = -1j, 1j
    L[7][0][0] = L[7][1][1] = 1 / math.sqrt(3)
    L[7][2][2] = -2 / math.sqrt(3)
    return [[[x / 2 for x in row] for row in m] for m in L]


def _mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _tr(a):
    return a[0][0] + a[1][1] + a[2][2]


def structure_constants():
    T = _gellmann()
    f = [[[0.0] * 8 for _ in range(8)] for _ in range(8)]
    for a in range(8):
        for b in range(8):
            ab, ba = _mm(T[a], T[b]), _mm(T[b], T[a])
            for c in range(8):
                f[a][b][c] = (-2j * (_tr(_mm(ab, T[c])) - _tr(_mm(ba, T[c])))).real
    return f


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def pol_basis(p, n):
    out = []
    for c in ([0, 1.0, 0, 0], [0, 0, 1.0, 0], [0, 0, 0, 1.0]):
        M = [[mdot(p, p), mdot(n, p)], [mdot(p, n), mdot(n, n)]]
        r = [mdot(c, p), mdot(c, n)]
        det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        a = (r[0] * M[1][1] - M[0][1] * r[1]) / det
        b = (M[0][0] * r[1] - r[0] * M[1][0]) / det
        v = [c[i] - a * p[i] - b * n[i] for i in range(4)]
        for e in out:
            ve = mdot(v, e)
            v = [v[i] + ve * e[i] for i in range(4)]
        nv = mdot(v, v)
        if nv < -1e-6:
            out.append([x / math.sqrt(-nv) for x in v])
        if len(out) == 2:
            return out
    raise RuntimeError("polarisation basis")


def gg4(ks, es, f, sign4=1):
    """Tree g g -> g g, all momenta incoming, Peskin-Schroeder rules with g_s = 1; colour tensor amp[a][b][c][d]."""
    amp = {}
    idx = [(a, b, c, d) for a in range(8) for b in range(8) for c in range(8) for d in range(8)]
    ff = [[[[sum(f[a][b][x] * f[c][d][x] for x in range(8)) for d in range(8)] for c in range(8)] for b in range(8)] for a in range(8)]

    def V3(i, j, ki, kj, kk, ei, ej):
        # A^r = V^{m n r}(ki, kj, kk) e_i,m e_j,n
        return [mdot(ei, ej) * (ki[r] - kj[r]) + ej[r] * mdot([kj[s] - kk[s] for s in range(4)], ei)
                + ei[r] * mdot([kk[s] - ki[s] for s in range(4)], ej) for r in range(4)]
    for (i, j, l, n) in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        P = [ks[i][r] + ks[j][r] for r in range(4)]
        A = V3(i, j, ks[i], ks[j], [-x for x in P], es[i], es[j])
        B = V3(l, n, ks[l], ks[n], [-(ks[l][r] + ks[n][r]) for r in range(4)], es[l], es[n])
        kin = mdot(A, B) * (-1j) / mdot(P, P)
        for t in idx:
            amp[t] = amp.get(t, 0) + kin * ff[t[i]][t[j]][t[l]][t[n]]
    e1, e2, e3_, e4 = es
    L = [mdot(e1, e3_) * mdot(e2, e4) - mdot(e1, e4) * mdot(e2, e3_),
         mdot(e1, e2) * mdot(e3_, e4) - mdot(e1, e4) * mdot(e2, e3_),
         mdot(e1, e2) * mdot(e3_, e4) - mdot(e1, e3_) * mdot(e2, e4)]
    for (a, b, c, d) in idx:
        C = (ff[a][b][c][d], ff[a][c][b][d], ff[a][d][b][c])
        amp[(a, b, c, d)] += sign4 * (-1j) * sum(Ci * Li for Ci, Li in zip(C, L))
    return amp


def ward_gggg(sign4=1):
    f = structure_constants()
    ml = lambda E, th, ph: [E, E * math.sin(th) * math.cos(ph), E * math.sin(th) * math.sin(ph), E * math.cos(th)]  # noqa: E731
    k1, k2 = ml(1, 0, 0), ml(1, math.pi, 0)
    k3 = [-x for x in ml(1, 1.1, 0.3)]
    k4 = [-x for x in ml(1, math.pi - 1.1, 0.3 + math.pi)]
    ks = [k1, k2, k3, k4]
    es = [pol_basis(k, ks[(i + 1) % 4])[0] for i, k in enumerate(ks)]
    a0 = gg4(ks, es, f, sign4)
    aw = gg4(ks, [k1] + es[1:], f, sign4)
    return max(abs(x) for x in aw.values()) / max(abs(x) for x in a0.values())


def check_ward(ctx, out):
    r = ward_gggg(1)
    out["ward_gg_to_gg"] = {"pass": r < 1e-13, "compared": 4096, "measured": {"residual_rel": e3(r), "tolerance": 1e-13}}


def check_5a(ctx, out):
    rows = ctx.pc["5a_bubble_transversality_rows"]["rows"]
    tol = lambda k: 1e-14 * 10.0 ** k  # noqa: E731
    worst = max(r[2] / tol(r[0]) for r in rows)
    out["5a_bubble_transversality_precision"] = {
        "pass": worst <= 1 and ctx.pc["5a_bubble_transversality_rows"]["negative_control_ghost_sign_reversed_min_rel"] > 1,
        "compared": len(rows),
        "measured": {"order_scaled_tolerance": "1e-14 x 10^k at eps^k", "max_residual_over_tolerance": e3(worst),
                     "residual_eps3": e3(max(r[2] for r in rows if r[0] == 3)),
                     "note": "recorded producer residuals; binary64 cancellation growing ~10x per order (exact evaluation is zero, review)"}}


def refinement_rows(ctx, comp_factor=2):
    rows = []
    for g in ctx.values["graphs"]:
        if g["class"] != "bubble_x_current":
            continue
        for key in CONFIGS:
            rec = ctx.var["graphs"][g["name"]][key]
            f = cx(rec["production"])
            r = cx(rec["N52lam6"])
            sc = gmax(f)
            _, a = allowance(ctx, g, key)
            for k in range(6):
                if sc < 1e-30 or abs(f[k]) < 1e-6 * sc:
                    continue
                d = r[k] - f[k]
                rows.append({"name": g["name"], "key": key, "order": k - 4, "ratio": abs(d) / a[k],
                             "comp_ratio": max(abs(2 * d.real), abs(2 * d.imag)) / (comp_factor * a[k]), "rel": abs(d) / sc})
    return rows


def check_refinement(ctx, out, comp_factor=2):
    rows = refinement_rows(ctx, comp_factor)
    ex = [r for r in rows if r["ratio"] > 1]
    comp = [r for r in rows if r["comp_ratio"] > 1]
    m = {"values": len(rows), "exceed_a": len(ex), "worst_ratio": e3(max(r["ratio"] for r in rows)),
         "component_exceed": len(comp), "component_allowance": f"{comp_factor}a",
         "max_rel_graph_max_of_exceedances": e3(max(r["rel"] for r in ex))}
    ok = (len(rows) == DOC["refinement_values"] and len(ex) == DOC["refinement_exceed_a"]
          and len(comp) == DOC["refinement_component_exceed_2a"] and m["max_rel_graph_max_of_exceedances"] <= 1.6e-11)
    return ok, m, len(rows)


def check_refinement_counts(ctx, out):
    ok, m, n = check_refinement(ctx, out)
    out["refinement_vs_allowance"] = {"pass": ok, "compared": n, "measured": m}


def check_not_bounds(ctx, out):
    """The review's test of the bare allowance against its own values (only where its own error is < |difference|/10)."""
    test = []
    for g in ctx.values["graphs"]:
        ig = ctx.ind["graphs"][g["name"]]
        if ig["route"] != "C4b":
            continue
        for key in CONFIGS:
            slot = ig[key]
            src = slot.get("refined", slot)
            v = g["values"][key]["raw"]
            if v.get("structural_zero"):
                continue
            p, q = cx(v["complex"]), cx(src["raw"])
            sc = gmax(p)
            for k in range(6):
                a = v["a"][k]
                d = abs(p[k] - q[k])
                qe = src["quad_err_abs"][k]
                if qe > 0.2 * max(5 * a, 1e-7 * sc) or abs(p[k]) <= 1e-6 * sc:
                    continue
                if qe < 0.1 * d:
                    test.append((g["name"], key, k - 4, d / a, d / sc))
    ex = [t for t in test if t[3] > 1]
    m = {"values_tested": len(test), "exceed_bare_allowance": len(ex), "worst_ratio": e3(max(t[3] for t in ex)),
         "max_rel_graph_max_of_exceedances": e3(max(t[4] for t in ex))}
    out["allowance_not_a_bound"] = {"pass": len(test) == DOC["independent_allowance_test_values"] and len(ex) == DOC["independent_allowance_exceeded"],
                                    "compared": len(test), "measured": m}


def check_readme(ctx, out):
    t = (HERE / "README.md").read_text()
    names = sorted(ctx.G)
    miss = [n for n in names + SOFT if n not in t]
    nums = ["111 of 1,004", "78 of 1,004", "17 of 208", "1.97", "1.6e-11", "1.41", "m_t = 175 GeV"]
    missn = [x for x in nums if x not in t]
    out["readme"] = {"pass": not miss and not missn, "compared": len(names) + len(SOFT) + len(nums),
                     "measured": {"names_missing": miss, "statements_missing": missn}}


# ============================================================================================ negative controls
def mutate(ctx, fn):
    gs = json.loads(json.dumps(ctx.values["graphs"]))
    for g in gs:
        fn(g)
    return gs


def scale_values(g, keys, factor):
    for key in keys:
        for meas in MEAS:
            v = g["values"][key][meas]
            v["complex"] = [[factor * a, factor * b] for a, b in v["complex"]]
            v["2Re"] = [factor * x for x in v["2Re"]]
            v["2Im"] = [factor * x for x in v["2Im"]]


def controls(ctx):
    out = {}
    # 1 ghost sign
    _, _, worst = ratio_relation(ctx, ghost_sign=-1)
    out["ghost_sign_flipped"] = {"check_that_must_fail": "gluon_ghost_ratio", "measured_max_rel": e3(worst),
                                 "failed_for_stated_reason": worst > 0.5,
                                 "reason": "gluon-bubble graph = (19 - 12 eps) x ghost-bubble graph holds only with the closed-ghost-loop sign -1"}
    # 2 four-gluon sign: tree Ward identity, and the graphs with an odd number of four-gluon vertices change sign
    w = ward_gggg(-1)
    n4 = {g["name"]: sum(1 for k in ctx.n5[g["id"]]["vertices"].values() if k == "V_37") for g in ctx.values["graphs"]}
    gs = mutate(ctx, lambda g: scale_values(g, CONFIGS, -1) if n4[g["name"]] % 2 else None)
    rows = independent_rows(ctx, gs)
    f = sorted({r["name"] for r in rows if not r["ok"]})
    odd = sorted(n for n, k in n4.items() if k % 2)
    out["four_gluon_sign_flipped"] = {"check_that_must_fail": "ward_gg_to_gg and independent", "ward_residual": e3(w),
                                      "graphs_failing_independent": f,
                                      "failed_for_stated_reason": w > 0.1 and f and set(f) <= set(odd),
                                      "reason": "g g -> g g is gauge invariant only with the correct relative sign of the four-gluon vertex; "
                                                "every released graph with one four-gluon vertex flips sign and leaves the independent values"}
    # 3 dropped seagull: the s-channel four-gluon-bubble graphs set to zero
    sg = {g["name"] for g in ctx.values["graphs"] if g["subclass"] == "bubble_x_current/s-channel-four-gluon-bubble"}
    gs = mutate(ctx, lambda g: scale_values(g, CONFIGS, 0.0) if g["name"] in sg else None)
    rows = independent_rows(ctx, gs)
    fr = [r for r in rows if not r["ok"]]
    out["seagull_dropped"] = {"check_that_must_fail": "independent (top reference)", "graphs": len(sg),
                              "failures": len(fr), "failing_references": sorted({r["key"].split("|")[2] for r in fr}),
                              "failed_for_stated_reason": bool(fr) and {r["name"] for r in fr} == sg and all(r["key"].endswith("ref_top") for r in fr),
                              "reason": "the seagull x current graphs vanish at the opposite beam but not at the top reference"}
    # 4 swapped reference
    def swap(g):
        for ev in ("archived", "1TeV"):
            for mu in ("mt", "1"):
                a, b = f"{ev}|{mu}|helicity", f"{ev}|{mu}|helicity_ref_top"
                g["values"][a], g["values"][b] = g["values"][b], g["values"][a]
                g["values"][a]["raw"].pop("structural_zero", None)
    gs = mutate(ctx, swap)
    okz, mz, _ = check_zeros(ctx, {}, gs)
    rows = independent_rows(ctx, gs)
    out["reference_swapped"] = {"check_that_must_fail": "reference_zeros and independent", "zeros_check_passes": okz,
                                "zeros_nonzero_at_beam": mz["nonzero_at_beam"], "independent_failures": sum(not r["ok"] for r in rows),
                                "failed_for_stated_reason": (not okz) and any(not r["ok"] for r in rows),
                                "reason": "the 15 released reference-zero graphs vanish only at the opposite-beam reference"}
    # 5 component allowance without the factor 2
    ok, m, _ = check_refinement(ctx, {}, comp_factor=1)
    out["component_allowance_without_factor_2"] = {"check_that_must_fail": "refinement_vs_allowance", "component_exceed": m["component_exceed"],
                                                   "failed_for_stated_reason": (not ok) and m["component_exceed"] == DOC["refinement_component_exceed_1a"],
                                                   "reason": "the allowance is the modulus of a complex shift; 2Re and 2Im need 2a"}
    # 6 one value perturbed by 2u
    tgt = ("D0505", "archived|mt|helicity", "raw", 4)

    def bump(g):
        if g["name"] == tgt[0]:
            v = g["values"][tgt[1]][tgt[2]]
            k = tgt[3]
            v["complex"][k][0] += 2 * v["u"][k]
            v["2Re"][k] = 2 * v["complex"][k][0]
    gs = mutate(ctx, bump)
    rows = independent_rows(ctx, gs)
    fr = [(r["name"], r["key"], r["meas"], r["order"] + 4) for r in rows if not r["ok"]]
    out["one_value_perturbed_by_2u"] = {"check_that_must_fail": "independent", "target": list(tgt), "failures": fr,
                                        "failed_for_stated_reason": fr == [tgt],
                                        "reason": "a shift of 2u exceeds u on that value and on no other"}
    return out


# ============================================================================================ main
def run():
    ctx = Ctx()
    out = {}
    check_pins(ctx, out)
    check_events(ctx, out)
    check_census(ctx, out)
    check_components(ctx, out)
    check_allowances(ctx, out)
    check_class_sums(ctx, out)
    check_ratio(ctx, out)
    check_reference_zeros(ctx, out)
    check_independent(ctx, out)
    check_c4a(ctx, out)
    check_ward(ctx, out)
    check_5a(ctx, out)
    check_refinement_counts(ctx, out)
    check_not_bounds(ctx, out)
    check_readme(ctx, out)
    ctl = controls(ctx)
    return {"schema": "gg-pure-gauge-factorised53/results/1", "package": "GG-NL0-PGFACT95 first stage (53 graphs)",
            "checks": out, "controls": ctl,
            "summary": {"checks": len(out), "checks_passed": sum(1 for v in out.values() if v["pass"]),
                        "values_compared": sum(v["compared"] for v in out.values()),
                        "controls": len(ctl), "controls_failed_for_stated_reason": sum(1 for v in ctl.values() if v["failed_for_stated_reason"])}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write results.json (release steward)")
    a = ap.parse_args()
    res = run()
    text = json.dumps(res, indent=1) + "\n"
    for k, v in res["checks"].items():
        print("%-42s %s  %s" % (k, "PASS" if v["pass"] else "FAIL", json.dumps(v.get("measured", ""))[:150]))
    for k, v in res["controls"].items():
        print("control %-36s %s" % (k, "fails as required" if v["failed_for_stated_reason"] else "DID NOT FAIL AS REQUIRED"))
    s = res["summary"]
    print("checks %d/%d passed, %d values compared; controls %d/%d failed for the stated reason"
          % (s["checks_passed"], s["checks"], s["values_compared"], s["controls_failed_for_stated_reason"], s["controls"]))
    ok = s["checks_passed"] == s["checks"] and s["controls_failed_for_stated_reason"] == s["controls"]
    path = HERE / "results.json"
    if a.write:
        path.write_text(text)
        print("wrote results.json sha256 %s" % hashlib.sha256(text.encode()).hexdigest())
    else:
        same = path.exists() and path.read_text() == text
        print("results.json regenerated identically (sha256 %s)" % hashlib.sha256(text.encode()).hexdigest() if same else "results.json DIFFERS from this run")
        ok = ok and same
    print("VERIFY: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
