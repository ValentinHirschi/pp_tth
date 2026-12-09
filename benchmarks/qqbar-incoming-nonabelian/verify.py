"""Verifier for the eight-graph coupled non-Abelian q qbar -> g* incoming-vertex benchmark.

  python -B verify.py                 # quick: standard library only, about a second
  python -B verify.py --self-test     # quick + proof that corrupted IDs, colour, factors, routes,
                                      #   measures, scales, copies, values and deltas are rejected
  python -B verify.py --warm DIR      # + re-run census/analyse/poles/masters_det from the shipped exact
                                      #   coefficients into DIR, byte-compare with the shipped files
  python -B verify.py --cold DIR      # + re-derive everything (derive.py on 2 workers, route-2 fit, MB
                                      #   anchors, reduction anchors, hand integrands) into DIR and then
                                      #   analyse the REGENERATED coefficients; byte-compare
  --report FILE                       # write a JSON report
Exit status 0 only if every check passes.  warm/cold need numpy + mpmath (PYTHONPATH as in run.sh).
"""
import copy
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import colour as XC  # noqa: E402  (standard library)
import common  # noqa: E402  (standard library)

GAMMA_E = 0.57721566490153286060651209
ORD = list(range(-4, 2))
REL = 1e-14
CLASS = ["D032", "D034", "D037", "D039", "D096", "D097", "D104", "D105"]
CALIB = ["D030", "D035", "D094", "D102"]
CONTROL = ["D098", "D106"]
BORN = {"D032": 0, "D034": 0, "D096": 0, "D097": 0, "D037": 1, "D039": 1, "D104": 1, "D105": 1,
        "D030": 0, "D035": 1, "D094": 0, "D102": 1, "D098": 0, "D106": 1}
EXPECTED_COLOUR = {"D096": "-1/6", "D104": "-1/6", "D097": "7/12", "D105": "7/12", "D032": "-3/4i", "D037": "-3/4i",
                   "D034": "3/4i", "D039": "3/4i", "D098": "-1/12", "D106": "-1/12", "D094": "-1/12", "D102": "-1/12",
                   "D030": "3/4i", "D035": "3/4i"}
GROUPS = {"class": CLASS, "dressed_ggg": CLASS[:4], "light_triangle": CLASS[4:],
          "born_H_next_to_t": [n for n in CLASS if BORN[n] == 0], "born_H_next_to_tbar": [n for n in CLASS if BORN[n] == 1],
          "triangle_orientation_A": ["D096", "D104"], "triangle_orientation_B": ["D097", "D105"],
          "control_D098_D106_abelian_dressed": CONTROL, "calibration_D030_D035": ["D030", "D035"],
          "calibration_D094_D102": ["D094", "D102"]}
# released IDs only (census-partners.json is a full census listing every coupled route, so it is not a release source)
PUBLISHED_ID_SOURCES = ["benchmarks/qqbar-bridge-partners/results.json",
                        "benchmarks/qqbar-bridge-top-current/results.json", "benchmarks/qqbar-bridge23/results.json",
                        "benchmarks/qqbar-topline-nl.json", "benchmarks/qqbar-topline-nl-graphs.jsonl",
                        "benchmarks/two-loop-current-graphs.json"]
DATA = ["results.json", "census.json", "coeffs.json", "route2-polys.json", "poles.json", "masters-det.json",
        "mb-anchors.json", "anchors.json", "numerator-check.json"]


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def cplx(v):
    return [complex(a, b) for a, b in zip(v["2Re"], v["2Im"])]


def load_all(base=HERE):
    return {f: json.loads((base / f).read_text()) for f in DATA}


# ------------------------------------------------------------------ checks (each raises Fail)
def check_files():
    prov = json.loads((HERE / "provenance.json").read_text())
    for rel, h in prov["package_sha256"].items():
        p = HERE / rel
        need(p.exists(), "missing package file " + rel)
        need(hashlib.sha256(p.read_bytes()).hexdigest() == h, "sha256 mismatch " + rel)
    for rel, kind, ok, exp, found in common.check_pins():
        need(ok, "pinned public input changed: %s (%s)" % (rel, kind))
    return len(prov["package_sha256"])


def check_links(A):
    R = A["results.json"]
    sha = lambda f: hashlib.sha256((HERE / f).read_bytes()).hexdigest()
    need(R["inputs_sha256"]["coeffs.json"] == sha("coeffs.json"), "results.json not built from shipped coeffs.json")
    need(R["inputs_sha256"]["route2-polys.json"] == sha("route2-polys.json"), "results.json not built from route2-polys.json")
    need(R["inputs_sha256"]["census.json"] == sha("census.json"), "results.json not built from census.json")
    need(A["poles.json"]["inputs_sha256"]["coeffs"] == sha("coeffs.json"), "poles.json not built from coeffs.json")
    need(A["masters-det.json"]["inputs_sha256"]["coeffs"] == sha("coeffs.json"), "masters-det.json not from coeffs.json")
    need(A["anchors.json"]["inputs_sha256"]["coeffs"] == sha("coeffs.json"), "anchors.json not from coeffs.json")
    need(A["anchors.json"]["inputs_sha256"]["mb-anchors"] == sha("mb-anchors.json"), "anchors.json not from mb-anchors.json")


def check_census(A):
    cen, R, CO = A["census.json"], A["results.json"], A["coeffs.json"]
    inv = common.load_one()
    byname = {r["name"]: r for r in inv["routes"]}
    ids = [byname[n]["id"] for n in CLASS]
    need(cen["class_one_flavour"] == ids, "census class IDs differ from the eight release graphs")
    need(len(set(ids)) == 8, "eight unique directed IDs")
    copies = [c["id"] for p in ids for c in cen["class_five_flavour"][p]]
    need(len(copies) == 40 and len(set(copies)) == 40, "40 unique five-flavour copies")
    for p in ids:
        need(sorted(f for c in cen["class_five_flavour"][p] for f in c["closed_flavours"]) == [1, 2, 3, 4, 5],
             "five-flavour copies must carry flavours 1..5 once")
    need(cen["counts"]["incoming vertex: closed light triangle (CLASS)"] == 4 and
         cen["counts"]["incoming vertex: g g g, one dressed internal gluon (CLASS)"] == 4, "census class counts")
    need(cen["coupled_one_flavour"] == 56, "56 coupled one-flavour routes")
    for n in CLASS + CALIB + CONTROL:
        role = cen["roles"][n]["role"]
        need((role == "release") == (n in CLASS), "role of %s" % n)
        need(cen["roles"][n]["id"] == byname[n]["id"], "census id of %s" % n)
        need(R["graph_factors"][n]["id"] == byname[n]["id"] == CO["graphs"][n]["id"], "graph id of %s" % n)
        need(R["graph_factors"][n]["born_diagram"] == BORN[n], "Born diagram of %s" % n)
        bd = "H next to t" if BORN[n] == 0 else "H next to tbar"
        need(cen["roles"][n]["born_diagram"] == bd, "census Born diagram of %s" % n)
    need(not set(CALIB + CONTROL) & set(CLASS), "controls must stay outside the eight")
    # disjoint from every published qqbar package (directed IDs)
    pub = set()
    for rel in PUBLISHED_ID_SOURCES:
        pub |= set(re.findall(r"\b[0-9a-f]{32}\b", (common.ROOT / rel).read_text()))
    need(not (set(ids) | set(copies)) & pub, "a release ID occurs in a published qqbar package")
    for key, blk in R["values"].items():
        for meas in ("raw", "exp"):
            need(sorted(blk[meas]["graphs"]) == sorted(CLASS + CALIB + CONTROL), "%s %s: graph list" % (key, meas))
            for n, v in blk[meas]["graphs"].items():
                need(v["id"] == byname[n]["id"], "%s %s %s: graph id" % (key, meas, n))


def native_dens(route):
    out = []
    for e in route["edges"]:
        c = e["coeff"]
        if c[0] or c[1]:
            v = {b: int(x) for b, x in zip(("k1", "k2", "p1", "p2"), c[:4]) if x}
            out.append(v)
    return out


def same_up_to_sign(a, b):
    keys = set(a) | set(b)
    return all(a.get(k, 0) == b.get(k, 0) for k in keys) or all(a.get(k, 0) == -b.get(k, 0) for k in keys)


def check_routes_and_factors(A):
    CO, R = A["coeffs.json"], A["results.json"]
    byname = {r["name"]: r for r in common.load_one()["routes"]}
    for n in CLASS + CALIB + CONTROL:
        g = CO["graphs"][n]
        props = [dict(p) for p in g["family"]["props"]]
        dens = native_dens(byname[n])
        need(all(any(same_up_to_sign(p, d) for d in dens) for p in props) and
             all(any(same_up_to_sign(d, p) for p in props) for d in dens), "%s: family differs from the native route" % n)
        col = XC.GQ.from_json(g["colour"])
        need(col.text() == EXPECTED_COLOUR[n] == g["colour_text"] == R["graph_factors"][n]["colour"], "%s: colour" % n)
        need(abs(complex(col) - complex(*g["colour_binary64_gellmann"])) < 1e-14, "%s: exact vs Gell-Mann colour" % n)
        pre = XC.ipow(g["i_pow"] - 1) * g["loop_sign"] * col
        need(XC.GQ.from_json(g["prefactor"]) == pre and g["prefactor_text"] == pre.text() ==
             R["graph_factors"][n]["prefactor_i^k_sign_C_over_i"], "%s: prefactor i^k sign C / i" % n)
        need(g["loop_sign"] == -1, "%s: one closed fermion loop" % n)
    c96, c97 = Fr(CO["graphs"]["D096"]["colour"][0]), Fr(CO["graphs"]["D097"]["colour"][0])
    need((c96 + c97) / 2 == Fr(5, 24) and (c96 - c97) / 2 == Fr(-3, 8),
         "Tr(T^a T^b T^c) T^b T^c = (d + i f)/4 ...: symmetric 5/24, antisymmetric -3/8")


def check_values(A):
    R = A["results.json"]
    f = R["uncertainty"]["f"]
    fin = R["uncertainty"]["f_inputs"]
    need(set(fin) == {"calibration_vs_released_closed_form_raw_orders_-4..1", "calibration_vs_released_native_orders_-4..0",
                      "born_overlaps_two_independent_dirac_bases_plus_half_ulp"}, "error-model inputs")
    need(abs(f - 1.1 * max(fin.values())) <= 1e-12 * f, "f = 1.1 x max(calibration, Born) inputs")
    cal = R["calibration_vs_released_12"]["graphs"]
    need(fin["calibration_vs_released_native_orders_-4..0"] >= max(v["vs_released_native_orders_-4..0"]["max_rel"] for v in cal.values())
         and fin["calibration_vs_released_closed_form_raw_orders_-4..1"] >= max(v["vs_released_closed_form_raw_orders_-4..1"]["max_rel"]
                                                                                for v in cal.values()), "f inputs below calibration")
    born = R["born"]
    for key, blk in R["values"].items():
        en, sk = key.split("|")
        ov = [complex(*x) for x in born[en]["born_overlap_per_diagram"]]
        for meas in ("raw", "exp"):
            b = blk[meas]
            sc = max(abs(x) for x in cplx(b["groups"]["class"])[1:5])
            for g, ns in GROUPS.items():
                s = [sum(c) for c in zip(*[cplx(b["graphs"][n]) for n in ns])]
                for o, (x, y) in enumerate(zip(s, cplx(b["groups"][g]))):
                    gs = max(abs(z) for z in cplx(b["groups"][g])[1:5]) or sc
                    need(abs(x - y) <= REL * max(gs, abs(y)), "%s %s %s eps^%d: graphs do not sum to group" % (key, meas, g, ORD[o]))
            # same incoming side, other Born diagram: value / overlap identical
            for a, c in (("D032", "D037"), ("D034", "D039"), ("D096", "D104"), ("D097", "D105")):
                va, vc = cplx(b["graphs"][a]), cplx(b["graphs"][c])
                gs = max(abs(z) for z in va[1:5])
                for o in range(6):
                    need(abs(va[o] / ov[0] - vc[o] / ov[1]) * abs(ov[0]) <= 1e-13 * max(gs, abs(va[o])),
                         "%s %s %s/%s eps^%d: Born factorisation" % (key, meas, a, c, ORD[o]))
            # deltas and exact zeros
            for kind in ("graphs", "groups"):
                for g, v in b[kind].items():
                    d = b["delta"]["%s:%s" % (kind, g)]
                    c = cplx(v)
                    B = max(abs(x) for x in c[1:5])
                    for comp in ("2Re", "2Im"):
                        need(all(abs(dx - f * max(B, abs(x))) <= 1e-12 * f * max(B, abs(x)) + 1e-300
                                 for dx, x in zip(d[comp], c)), "%s %s %s: delta" % (key, meas, g))
            cl, dcl = b["groups"]["class"], b["delta"]["groups:class"]
            for o, comp in ((0, "2Re"), (0, "2Im"), (1, "2Re"), (1, "2Im"), (2, "2Im")):
                need(abs(cl[comp][o]) <= dcl[comp][o], "%s %s: class %s eps^%d not zero within delta" % (key, meas, comp, ORD[o]))
            need(abs(cl["2Re"][2]) > 100 * dcl["2Re"][2], "%s %s: class eps^-2 must be nonzero" % (key, meas))
            five = b["five_flavour_class"]
            need(five["2Re"] == [5 * x for x in cl["2Re"]] and five["2Im"] == [5 * x for x in cl["2Im"]], "five = 5 x one")
        # exp = raw x e^{2 gamma_E eps}
        for kind in ("graphs", "groups"):
            for g in blk["raw"][kind]:
                r, e = cplx(blk["raw"][kind][g]), cplx(blk["exp"][kind][g])
                sc = max(abs(x) for x in r[1:5] + e[1:5])
                for o in range(6):
                    pred = sum(r[o - j] * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(o + 1))
                    need(abs(pred - e[o]) <= 1e-13 * max(sc, abs(e[o])), "%s %s %s eps^%d: exp != raw x e^{2 gamma_E eps}" % (key, kind, g, ORD[o]))
    # scale law: value ~ (mu^2)^{2 eps}
    for en in born:
        a, b = R["values"][en + "|mu=mt"], R["values"][en + "|mu2=1GeV2"]
        L = 2 * math.log(b["mu2_GeV2"] / a["mu2_GeV2"])
        need(abs(a["mu2_GeV2"] - born[en]["mt_GeV"] ** 2) < 1e-9 and b["mu2_GeV2"] == 1.0, "scale labels")
        for meas in ("raw", "exp"):
            for g in a[meas]["groups"]:
                x, y = cplx(a[meas]["groups"][g]), cplx(b[meas]["groups"][g])
                sc = max(abs(z) for z in x[1:5])
                for o in range(6):
                    pred = sum(x[o - j] * L ** j / math.factorial(j) for j in range(o + 1))
                    need(abs(pred - y[o]) <= 1e-12 * max(sc, abs(y[o]), abs(pred)), "%s %s %s eps^%d: scale law" % (en, meas, g, ORD[o]))


def check_physics(A):
    R, P, MB, AN, MD, NC = (A[f] for f in ("results.json", "poles.json", "mb-anchors.json", "anchors.json",
                                           "masters-det.json", "numerator-check.json"))
    idn = R["identities"]
    need(all(v == 0.0 for k, v in idn.items() if "Born" in k), "same incoming side: identical chat")
    need(idn["Furry: K(D096) + K(D097) (colour-stripped), max abs"] < 1e-30, "Furry cancellation")
    need(max(x["rel_diff"] for v in R["route2_dressed"].values() for x in v) < 1e-30, "route 2 vs graph route")
    need(R["route2_vs_native_dressed_sum_laurent_max_abs"] < 1e-30, "route-2 colour convention")
    need(max(R["laurent_two_contour_max_abs_diff"].values()) < 1e-25, "Laurent contour stability")
    loc = R["locality"]
    need(all(v < 1e-30 for k, v in loc["CLASS (dressed pair + triangle pair) + both UV subdivergence counterterms"].items()
             if "scale" not in k), "class-level locality")
    for k in ("triangle pair (D096+D097) + light-triangle UV counterterm x one-loop ggg vertex",
              "dressed pair (D032+D034) + bubble UV counterterm"):
        need(abs(loc[k]["eps^-1 L"] - 4) < 1e-25, "sub-family log remainder must be 4: " + k)
    neg = R["negative_controls"]
    for k in ("missing orientation (D096 only)", "swapped orientation colours", "counterterm sign flipped (triangle)",
              "missing dressed side (D032 only, CT of both sides)"):
        need(neg[k]["eps^-1 L"] > 0.1, "negative control not detected: " + k)
    need(neg["wrong i0 sheet: finite chat shift |delta eps^0|"] > 1, "wrong-sheet control")
    need(neg["colour-singlet-like d-part only (both orientations)"]["max |sum|"] < 1e-30, "d-part cancellation")
    for v in R["values"].values():
        for meas in ("raw", "exp"):
            need(max(v[meas]["factorisation_rel_diff_per_order"].values()) < 1e-30, "Born factorisation of the class")
    cal = R["calibration_vs_released_12"]["graphs"]
    need(all(v["vs_released_closed_form_raw_orders_-4..1"]["max_rel"] < 2e-15 for v in cal.values()), "calibration vs closed form")
    need(all(v["vs_released_native_orders_-4..0"]["max_rel"] < 2e-14 for v in cal.values()), "calibration vs released native")
    need(all(b["independent_overlaps_max_rel"] < 1e-15 for b in R["born"].values()), "independent Born overlaps")
    ext = R["external_control_historic_D098_D106"]
    need(ext["exp"]["max_rel"] < 1e-14 and ext["raw"]["max_rel"] > 1e-2, "historic D098+D106 is the exp measure")
    need(all(P["verdicts"].values()) and len(P["verdicts"]) == 8, "exact pole verdicts")
    need(max(P["numeric_identity_checks_max_abs"].values()) < 1e-20, "Gamma forms vs evaluators")
    need(P["measure_conventions"]["raw (one (mu^2)^eps/(16 pi^2) per loop)"] == {"eps^-2": "-5/4", "eps^-1": "-1/24 + 4*z2"},
         "subtracted poles -5/4 and 4 zeta2 - 1/24")
    payload = json.dumps(MB["anchors"], sort_keys=True)
    need(hashlib.sha256(payload.encode()).hexdigest() == MB["predictions_sha256"] == AN["mb_predictions_sha256_verified"],
         "MB predictions hash")
    need([k for k, v in MB["anchors"].items() if v["complete"]] == ["26/5|scalar", "23/5|scalar", "23/5|k1p1"], "MB anchor set")
    need(all(MB["anchors"][k]["step_difference_rel"] < 1e-11 for k in ("26/5|scalar", "23/5|scalar", "23/5|k1p1")), "MB steps")
    need(AN["max_rel_diff"] < 1e-11 and all(AN["rows"][k]["rel_diff"] < 1e-11 for k in ("26/5|scalar", "23/5|scalar", "23/5|k1p1")),
         "IBP reduction vs MB anchors")
    need(MD["levels"]["distinct_functions"] == 3 and MD["deterministic_max_rel"] < 1e-25, "deterministic masters")
    q = MD["producer_qmc_rows"]
    need((q["rows"], q["distinct_ordered_parametric_integrands"], q["distinct_functions"]) == (13, 4, 3),
         "producer QMC rows: 13 rows = 4 ordered integrands = 3 functions")
    bp = [v for k, v in MD["korobov"].items() if "D096:1,1,0,1,1,0,0" in k]
    need(len(bp) == 1 and [bp[0][D]["variance_finite"] for D in ("3.4", "3.7", "3.85")] == [True, False, False]
         and all(abs(bp[0][D]["worst_face"]["alpha"] - (1 - float(D) / 2)) < 1e-6 for D in ("3.4", "3.7", "3.85")),
         "bubble-product Korobov variance finite only for D < 11/3 (alpha = 1 - D/2)")
    need(max(NC.values()) < 1e-12, "hand-derived integrands")


def quick(A):
    t0 = time.perf_counter()
    n = check_files()
    check_links(A)
    check_census(A)
    check_routes_and_factors(A)
    check_values(A)
    check_physics(A)
    return {"files": n, "seconds": time.perf_counter() - t0}


# ------------------------------------------------------------------ corruptions
def corruptions():
    def c_id(A):
        A["results.json"]["values"]["archived|mu=mt"]["raw"]["graphs"]["D032"]["id"] = "0" * 32

    def c_census_id(A):
        A["census.json"]["class_one_flavour"][0] = A["census.json"]["roles"]["D030"]["id"]

    def c_colour(A):
        A["coeffs.json"]["graphs"]["D096"]["colour"] = ["-1/3", "0"]

    def c_colour_df(A):
        g = A["coeffs.json"]["graphs"]["D097"]
        g["colour"], g["colour_text"] = ["5/24", "0"], "5/24"

    def c_factor(A):
        g = A["coeffs.json"]["graphs"]["D097"]
        g["prefactor"] = ["7/12", "0"]

    def c_route(A):
        A["coeffs.json"]["graphs"]["D034"]["family"]["props"][0] = [["k2", 1], ["p1", 1]]

    def c_born_route(A):
        A["results.json"]["graph_factors"]["D032"]["born_diagram"] = 1

    def c_measure(A):
        b = A["results.json"]["values"]["authors1tev|mu=mt"]
        b["raw"], b["exp"] = b["exp"], b["raw"]

    def c_scale(A):
        v = A["results.json"]["values"]
        v["archived|mu=mt"]["raw"], v["archived|mu2=1GeV2"]["raw"] = v["archived|mu2=1GeV2"]["raw"], v["archived|mu=mt"]["raw"]

    def c_copy(A):
        p = A["census.json"]["class_one_flavour"][1]
        A["census.json"]["class_five_flavour"][p][2] = A["census.json"]["class_five_flavour"][p][1]

    def c_value(A):
        g = A["results.json"]["values"]["archived|mu=mt"]["raw"]["groups"]["class"]
        g["2Re"][4] += 10 * A["results.json"]["values"]["archived|mu=mt"]["raw"]["delta"]["groups:class"]["2Re"][4]

    def c_graph_value(A):
        g = A["results.json"]["values"]["archived|mu2=1GeV2"]["exp"]["graphs"]["D105"]
        g["2Im"][4] *= 1 + 1e-9

    def c_delta(A):
        d = A["results.json"]["values"]["authors1tev|mu2=1GeV2"]["raw"]["delta"]["groups:class"]
        d["2Re"] = [x / 10 for x in d["2Re"]]

    def c_control_in_class(A):
        A["census.json"]["roles"]["D098"]["role"] = "release"

    def c_pole(A):
        A["poles.json"]["measure_conventions"]["raw (one (mu^2)^eps/(16 pi^2) per loop)"]["eps^-1"] = "-1/24 + 4*z2 - 5/2*gE"

    def c_five(A):
        A["results.json"]["values"]["archived|mu=mt"]["exp"]["five_flavour_class"]["2Re"][4] *= 4 / 5

    def c_mb(A):
        A["mb-anchors.json"]["anchors"]["23/5|scalar"]["value"]["0.0125"][0] *= 1 + 1e-6

    return {"altered graph ID in values": c_id, "census class ID replaced by a calibration graph": c_census_id,
            "colour factor of D096": c_colour, "colour of D097 replaced by its symmetric d-part": c_colour_df,
            "prefactor sign of D097": c_factor, "route: D034 family propagator": c_route,
            "route: D032 assigned to the other Born diagram": c_born_route, "measure: raw and exp swapped": c_measure,
            "scale: mu=mt and mu2=1 swapped": c_scale, "duplicated five-flavour copy": c_copy,
            "class eps^0 shifted by 10 delta": c_value, "single graph value perturbed": c_graph_value,
            "delta shrunk": c_delta, "control D098 moved into the release": c_control_in_class,
            "subtracted simple pole altered": c_pole, "five-flavour total": c_five, "MB prediction altered": c_mb}


def self_test(A):
    out = {}
    for name, fn in corruptions().items():
        B = copy.deepcopy(A)
        fn(B)
        try:
            check_links(B)
            check_census(B)
            check_routes_and_factors(B)
            check_values(B)
            check_physics(B)
            out[name] = "NOT REJECTED"
        except Fail as e:
            out[name] = "rejected: " + str(e)[:120]
    return out


# ------------------------------------------------------------------ replays
def py():
    return [sys.executable, "-B"]


def run(cmd, log, cwd=HERE):
    t0 = time.perf_counter()
    with open(log, "w") as fh:
        subprocess.run(cmd, cwd=cwd, check=True, stdout=fh, stderr=subprocess.STDOUT)
    return time.perf_counter() - t0


def compare(f, d, numeric=False):
    a, b = (HERE / f).read_bytes(), (d / f).read_bytes()
    if a == b:
        return "byte-identical"
    need(numeric, "%s differs from the shipped file" % f)
    x, y = json.loads(a), json.loads(b)
    worst = [0.0]

    def walk(u, v):
        if isinstance(u, dict):
            need(isinstance(v, dict) and set(u) == set(v), "%s: structure" % f)
            for k in u:
                walk(u[k], v[k])
        elif isinstance(u, list):
            need(isinstance(v, list) and len(u) == len(v), "%s: structure" % f)
            for p, q in zip(u, v):
                walk(p, q)
        elif isinstance(u, float) and isinstance(v, float):
            worst[0] = max(worst[0], abs(u - v) / max(abs(u), 1e-300))
        else:
            need(u == v, "%s: value %r != %r" % (f, u, v))
    walk(x, y)
    need(worst[0] < 1e-11, "%s: numerical difference %.2e" % (f, worst[0]))
    return "numerically identical (max rel %.1e), not byte-identical" % worst[0]


def warm(d, coeffs_dir=None):
    d.mkdir(parents=True, exist_ok=True)
    src = coeffs_dir or HERE
    T = {}
    T["census"] = run(py() + ["census.py", str(d / "census.json")], d / "census.log")
    T["analyse"] = run(py() + ["analyse.py", str(src / "coeffs.json"), str(src / "route2-polys.json"), str(d / "census.json"),
                               str(d / "results.json")], d / "analyse.log")
    T["poles"] = run(py() + ["poles.py", str(src / "coeffs.json"), str(src / "route2-polys.json"), str(d / "poles.json")], d / "poles.log")
    T["masters_det"] = run(py() + ["masters_det.py", str(src / "coeffs.json"), str(d / "masters-det.json")], d / "masters.log")
    cmp = {f: compare(f, d) for f in ("census.json", "results.json", "poles.json", "masters-det.json")}
    return T, cmp


def cold(d):
    d.mkdir(parents=True, exist_ok=True)
    T = {}
    T["derive (2 workers)"] = run(py() + ["derive.py", str(d / "coeffs.json"), "2"], d / "derive.log")
    T["route2 fit"] = run(py() + ["route2.py", str(d / "route2-polys.json")], d / "route2.log")
    T["hand integrands"] = run(py() + ["check_numerators.py", str(d / "numerator-check.json")], d / "numerators.log")
    T["mb anchors"] = run(py() + ["mb.py", str(d / "mb-anchors.json")], d / "mb.log")
    T["reduction anchors"] = run(py() + ["anchors.py", str(d / "coeffs.json"), str(d / "mb-anchors.json"), str(d / "anchors.json")],
                                 d / "anchors.log")
    cmp = {"coeffs.json": compare("coeffs.json", d), "route2-polys.json": compare("route2-polys.json", d),
           "numerator-check.json": compare("numerator-check.json", d, numeric=True),
           "mb-anchors.json": compare("mb-anchors.json", d, numeric=True)}
    # anchors.json embeds the sha256 of its mb-anchors input: compare its numbers only
    cmp["anchors.json"] = compare("anchors.json", d, numeric=True) if (HERE / "mb-anchors.json").read_bytes() == \
        (d / "mb-anchors.json").read_bytes() else "regenerated against the regenerated MB file (checked in quick mode)"
    Tw, cw = warm(d, coeffs_dir=d)   # analyse the regenerated coefficients and route-2 polynomials
    T.update({"warm-on-regenerated " + k: v for k, v in Tw.items()})
    cmp.update({"from regenerated coefficients: " + k: v for k, v in cw.items()})
    return T, cmp


def main():
    args = sys.argv[1:]
    rep = {"schema": "qqbar-incoming-nonabelian-verify/1", "mode": [], "pass": False}
    A = load_all()
    try:
        rep["quick"] = quick(A)
        print("quick checks: ALL PASS (%d package files, pins, IDs, routes, exact factors, sums, deltas, measures, scales, "
              "poles, anchors) in %.2f s" % (rep["quick"]["files"], rep["quick"]["seconds"]))
        if "--self-test" in args:
            st = self_test(A)
            rep["self_test"] = st
            bad = [k for k, v in st.items() if not v.startswith("rejected")]
            for k, v in st.items():
                print("  corruption %-50s %s" % (k, v[:90]))
            need(not bad, "corruptions not rejected: %s" % bad)
            print("self-test: %d/%d corruptions rejected" % (len(st), len(st)))
        for mode in ("--warm", "--cold"):
            if mode in args:
                d = Path(args[args.index(mode) + 1]).resolve()
                T, cmp = (warm if mode == "--warm" else cold)(d)
                rep[mode[2:]] = {"seconds": T, "comparison": cmp}
                print(mode[2:], json.dumps(cmp, indent=1))
                print(mode[2:], "seconds", json.dumps({k: round(v, 1) for k, v in T.items()}))
        rep["pass"] = True
        print("ALL PASS")
    except Fail as e:
        rep["failure"] = str(e)
        print("FAIL:", e)
    if "--report" in args:
        Path(args[args.index("--report") + 1]).write_text(json.dumps(rep, indent=1) + "\n")
    sys.exit(0 if rep["pass"] else 1)


if __name__ == "__main__":
    main()
