"""Standard-library verifier of the 52 closed-Higgs gluon/ghost vacuum-polarization graphs.

python -B verify.py               re-select, re-derive, re-check and compare every published number; run corruptions
python -B verify.py --graph D0861 print the 16 helicity series (raw, complex <B|M>) of one graph at every event/scale
python -B verify.py --write       maintainer: rewrite results.json from the fixtures (never edits provenance pins)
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
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import replay  # noqa: E402
import selection  # noqa: E402
import series as S  # noqa: E402
import tensor  # noqa: E402

ROOT = HERE.parents[1]
FIX = HERE / "fixtures"
POINTS = {"archived": "archived 500 GeV", "1TeV": "authors' 1 TeV"}
SCALES = {"mt": "mu = m_t", "mu1": "mu^2 = 1 GeV^2"}
SETS = ("real32", "tri8", "box12")
CLASSES = selection.CLASSES
ORDERS = (-2, -1, 0, 1)
STORED = (-4, -3, -2, -1, 0, 1)
SUBTOTALS = {"bridge_both_beams": ["bridge_R1", "bridge_R2"],
             "real_Delta_32": ["bridge_R1", "bridge_R2", "K_line_in_Compton_s_ordering"],
             "H_triangle_8": ["S_line_on_H_triangle", "K_line_on_H_triangle"], "box_12": ["K_line_on_box"],
             "all_52": CLASSES}
MADLOOP_POINT = {"archived": "archived", "1TeV": "authors"}
FLOOR = 1e-14


class Failure(ValueError):
    pass


def require(ok, what):
    if not ok:
        raise Failure(what)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_gz(path):
    return gzip.decompress(Path(path).read_bytes())


def producer(name):
    """A shipped producer file, after checking its decompressed bytes against the producer manifest pin."""
    pins = json.loads((FIX / "producer-pins.json").read_text())
    key = "producer-" + name.replace("/", "-") + ".json.gz"
    raw = read_gz(FIX / key)
    require(hashlib.sha256(raw).hexdigest() == pins["shipped"][key]["sha256"], f"producer bytes {name}")
    return json.loads(raw)


def record():
    pins = json.loads((FIX / "producer-pins.json").read_text())
    rec = json.loads(read_gz(FIX / "producer-record.json.gz"))
    require(set(rec) == set(pins["record_files"]), "producer record file list")
    for n, text in rec.items():
        require(hashlib.sha256(text.encode()).hexdigest() == pins["record_files"][n], f"producer record bytes {n}")
    return rec


def ser(d):
    return {int(k): complex(*v) for k, v in d["complex"].items()}


# ----------------------------------------------------------------------------------------------------- inputs
def verify_pins():
    prov = json.loads((HERE / "provenance.json").read_text())
    for name, want in prov["repository_inputs_sha256"].items():
        require(sha256(ROOT / name) == want, f"pinned repository input {name}")
    for name, want in prov["release_files_sha256"].items():
        require(sha256(HERE / name) == want, f"release file {name}")
    pins = json.loads((FIX / "producer-pins.json").read_text())
    require(pins["manifest_sha256"] == prov["producer"]["manifest_sha256"], "producer manifest pin")
    files = sorted(q.relative_to(HERE).as_posix() for q in HERE.rglob("*")
                   if q.is_file() and q.name != "provenance.json" and "__pycache__" not in q.parts)
    require(files == sorted(prov["release_files_sha256"]), "no unpinned or missing release file")
    inputs = json.loads(gzip.decompress((FIX / "replay-inputs.json.gz").read_bytes()))
    require({n: hashlib.sha256(t.encode()).hexdigest() for n, t in inputs.items()}
            == prov["producer"]["inputs_outside_git_sha256"], "shipped producer inputs outside git")
    rev = json.loads((FIX / "review-independent.json").read_text())["source"]
    require(rev["milestone_sha256"] == prov["independent_review"]["milestone_sha256"]
            and rev["audit_03_triangles_and_born_json_sha256"]
            == prov["independent_review"]["audit_03_triangles_and_born_json_sha256"], "review pins")
    return prov


def load_data():
    data = {}
    for e in POINTS:
        for m in SCALES:
            for s in SETS:
                data[(s, e, m)] = producer(f"methodA/{s}-{e}-{m}")
    return data


def helicity_labels(d):
    """Recover the label of each per-graph helicity slot from the labelled subset sums."""
    sub = d["subsets"]["all_selected"]
    names = sub["names"]
    labels = list(sub["helicity_raw"])
    require(len(labels) == 16, "16 helicities")
    out = []
    for ih in range(16):
        tot = {k: sum(ser(d["graphs"][n]["helicity_raw"][ih]).get(k, 0) for n in names) for k in STORED}
        match = [lab for lab in labels if S.maxdiff(tot, ser(sub["helicity_raw"][lab]), STORED)
                 <= 1e-12 * S.scale_of(tot, STORED)]
        require(len(match) == 1, f"helicity slot {ih} label")
        out.append(match[0])
    require(len(set(out)) == 16, "helicity labels distinct")
    return out


def events_check(data):
    """Exact invariants from the released binary64 events reproduce the producer's rational invariants."""
    pts = json.loads((ROOT / "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json").read_text())
    key = {"archived": "archived", "1TeV": "authors1TeV"}
    out = {}
    for e, k in key.items():
        p = pts[k]
        fm = [[Fraction(c) for c in v] for v in p["momenta_GeV"]]

        def md(a, b):
            return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        P = [a + b for a, b in zip(fm[2], fm[3])]
        inv = {"s": 2 * md(fm[0], fm[1]), "K": md(P, P), "p1P": md(fm[0], P), "p2P": md(fm[1], P)}
        inv["h"] = inv["s"] + inv["K"] - 2 * inv["p1P"] - 2 * inv["p2P"]
        r1 = [d - b for b, d in zip(fm[1], P)]
        r2 = [d - a for a, d in zip(fm[0], P)]
        inv["R1"], inv["R2"] = md(r1, r1), md(r2, r2)
        mt = Fraction(p["mt"])
        for (s, e2, m), d in data.items():
            if e2 != e:
                continue
            require({x: Fraction(v) for x, v in d["invariants"].items()} == inv, f"invariants {s} {e} {m}")
            require(Fraction(d["mt_used"]) == mt, f"top mass {s} {e} {m}")
        borns = {d["born_sum_GeV_minus2"] for (s, e2, m), d in data.items() if e2 == e}
        require(len(borns) == 1, f"one Born sum at {e}")
        out[e] = {"mt_GeV": str(mt), "mH_GeV": p["mh"], "sqrt_s_GeV": math.sqrt(float(inv["s"])),
                  "K_over_4mt2": float(inv["K"] / (4 * mt * mt)), "R1": float(inv["R1"]), "R2": float(inv["R2"]),
                  "born_sum_GeV_minus2": float(borns.pop()), "invariants": {x: float(v) for x, v in inv.items()}}
    return out


# ----------------------------------------------------------------------------------------------------- graphs
def graph_table(data, sel):
    """(event, scale) -> name -> dict(raw, exp, hel_raw, hel_exp); checks closure, exp/raw, twos, membership."""
    want = {g["name"]: g for g in sel["graphs"]}
    table = {}
    expf = S.exp_factor(2)
    for e in POINTS:
        for m in SCALES:
            rows = {}
            labels = None
            for s in SETS:
                d = data[(s, e, m)]
                lab = helicity_labels(d)
                require(labels is None or lab == labels, "same helicity order in every file")
                labels = lab
                for n, g in d["graphs"].items():
                    require(n not in rows, f"{n} appears once")
                    require(n in want and g["id"] == want[n]["id"] and g["class"] == want[n]["class"]
                            and g["bubble"] == want[n]["bubble"], f"graph {n} matches the census selection")
                    rows[n] = {"raw": ser(g["raw"]), "exp": ser(g["exp"]),
                               "hel_raw": [ser(h) for h in g["helicity_raw"]],
                               "hel_exp": [ser(h) for h in g["helicity_exp"]]}
            require(set(rows) == set(want), f"all 52 graphs at {e} {m}")
            table[(e, m)] = {"graphs": rows, "labels": labels}
    return table


def check_graph_rows(table, data):
    """Helicity closure, exp = e^{2 gamma eps} raw, doubled parts, vanishing eps^-4..eps^-2."""
    worst = {"closure": 0.0, "exp_over_raw": 0.0, "doubled_parts": 0.0, "low_orders": 0.0}
    for (e, m), t in table.items():
        for n, r in t["graphs"].items():
            for tag in ("raw", "exp"):
                tot = {k: sum(h.get(k, 0) for h in r["hel_" + tag]) for k in STORED}
                worst["closure"] = max(worst["closure"],
                                       S.maxdiff(tot, r[tag], STORED) / S.scale_of(r[tag], STORED))
                worst["low_orders"] = max(worst["low_orders"], max(S.cabs(r[tag].get(k, 0)) for k in (-4, -3, -2)))
            pred = S.mul(r["raw"], S.exp_factor(2), 1)
            worst["exp_over_raw"] = max(worst["exp_over_raw"], S.maxdiff(pred, r["exp"], STORED) /
                                        S.scale_of(r["exp"], STORED))
    for (s, e, m), d in data.items():
        for n, g in d["graphs"].items():
            for tag in ("raw", "exp"):
                for k, v in g[tag]["complex"].items():
                    dd = max(abs(2 * v[0] - g[tag]["two_re"][k]), abs(2 * v[1] - g[tag]["two_im"][k]))
                    worst["doubled_parts"] = max(worst["doubled_parts"], dd)
    require(worst["closure"] < 1e-14 and worst["exp_over_raw"] < 1e-14 and worst["doubled_parts"] == 0
            and worst["low_orders"] < 1e-30, f"graph rows {worst}")
    return worst


def mu_transport(table, data):
    worst = 0.0
    for e in POINTS:
        L2 = 2 * math.log(float(data[("real32", e, "mu1")]["mu2"]) / float(data[("real32", e, "mt")]["mu2"]))
        for n, r in table[(e, "mt")]["graphs"].items():
            for ih, h in enumerate(r["hel_raw"]):
                pred = S.mu_shift(h, L2, 1)
                got = table[(e, "mu1")]["graphs"][n]["hel_raw"][ih]
                worst = max(worst, S.maxdiff(pred, got, STORED) / S.scale_of(got, STORED))
    require(worst < 1e-13, f"mu transport {worst}")
    return worst


# ----------------------------------------------------------------------------------------------------- identities
def gluon_ghost(table, sel):
    """G_g = (6D-5) G_gh per dressed parent, helicity and order, from the exact-D derivation.

    On the four bridge pairs whose gluon and ghost routes reach the tree ggg vertex (V36) with an odd role order, the
    kinematic factor and f^{abc} both flip (tensor.ggg_leg_exchange): the ratio stays +(6D-5).  Applying only one of
    the two flips would give -(6D-5); that alternative is measured and must fail."""
    r = S.ratio_series("g", "gh")
    worst, wrong_sign_min = 0.0, float("inf")
    for (e, m), t in table.items():
        for p in sel["pairs"]:
            G, H = t["graphs"][p["gluon"]], t["graphs"][p["ghost"]]
            for ih in range(16):
                pred = S.mul(r, H["hel_raw"][ih], 1)
                sc = S.scale_of(G["hel_raw"][ih], STORED)
                worst = max(worst, S.maxdiff(G["hel_raw"][ih], pred, STORED) / sc)
                if p["tree_ggg_parity"] == -1:
                    flipped = {k: -v for k, v in pred.items()}
                    wrong_sign_min = min(wrong_sign_min, S.maxdiff(G["hel_raw"][ih], flipped, STORED) / sc)
    require(worst < 1e-11, f"gluon = (6D-5) ghost {worst}")
    require(wrong_sign_min > 1.0, "the four odd-role-order pairs: one V36 flip alone (ratio -(6D-5)) is excluded")
    odd = [[p["gluon"], p["ghost"]] for p in sel["pairs"] if p["tree_ggg_parity"] == -1]
    require(len(odd) == 4, "four odd-role-order bridge pairs")
    return {"max_rel": worst, "odd_role_order_pairs": odd, "single_V36_flip_min_rel_violation": wrong_sign_min}


def line_q2(inv, line):
    return {"s": inv["s"], "K": inv["K"], "R1": inv["R1"], "R2": inv["R2"]}[line]


def madloop_class(sel, parent):
    lines = sorted(sel["one_loop_parents"][parent])
    cls = {p["class"] for p in sel["pairs"] if p["one_loop_parent"] == parent}
    if "K_line_on_box" in cls:
        return "Box"
    if lines == ["K", "s"]:
        return "TriangleS"
    beam = [x for x in lines if x in ("R1", "R2")]
    require(len(beam) == 1, f"parent {parent} beam")
    return ("Triangle" if "K" in lines else "Compton") + beam[0]


def extract_parents(t, sel, inv, mu2, branch=1, hel_key="hel_raw"):
    """M1 = (G_g + G_gh)/Pi_YM(q^2) per (one-loop parent, dressed line) and helicity, orders 0..2."""
    out = {}
    for p in sel["pairs"]:
        P = S.pi_series("YM", float(line_q2(inv, p["line"])), mu2, branch)
        hs = []
        for ih in range(16):
            g, h = t["graphs"][p["gluon"]][hel_key][ih], t["graphs"][p["ghost"]][hel_key][ih]
            hs.append(S.div({k: g.get(k, 0) + h.get(k, 0) for k in STORED}, P, 2))
        out[(p["one_loop_parent"], p["line"])] = hs
    return out


def madloop_rows():
    rows = {}
    with open(ROOT / "benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv") as f:
        for r in csv.DictReader(f):
            rows[(r["point"], r["class"], r["helicity"])] = complex(float(r["full_re"]), float(r["full_im"]))
    return rows


def parents_checks(table, data, sel, ml, branch=1):
    """Same parent from two dressed lines, eps^-1 cross-class identity and the MadLoop eps^0 parent classes."""
    res = {"two_lines": 0.0, "pole_cross_class": 0.0, "madloop": {}}
    for (e, m), t in table.items():
        d = data[("real32", e, m)]
        inv = {k: float(Fraction(v)) for k, v in d["invariants"].items()}
        mu2 = float(d["mu2"])
        m1 = extract_parents(t, sel, inv, mu2, branch)
        for q, lines in sel["one_loop_parents"].items():
            if len(lines) == 2:
                a, b = m1[(q, lines[0])], m1[(q, lines[1])]
                for ih in range(16):
                    sc = S.scale_of(a[ih], (0, 1, 2))
                    res["two_lines"] = max(res["two_lines"], S.maxdiff(a[ih], b[ih], (0, 1, 2)) / sc)
                    # the eps^-1 of the two dressed lines is the same (pole of Pi is q^2-independent)
                    pa = [x for x in sel["pairs"] if x["one_loop_parent"] == q and x["line"] == lines[0]][0]
                    pb = [x for x in sel["pairs"] if x["one_loop_parent"] == q and x["line"] == lines[1]][0]
                    ga = t["graphs"][pa["gluon"]]["hel_raw"][ih][-1] + t["graphs"][pa["ghost"]]["hel_raw"][ih][-1]
                    gb = t["graphs"][pb["gluon"]]["hel_raw"][ih][-1] + t["graphs"][pb["ghost"]]["hel_raw"][ih][-1]
                    res["pole_cross_class"] = max(res["pole_cross_class"], abs(ga - gb) / max(abs(ga), 1e-300))
        born = float(d["born_sum_GeV_minus2"])
        for (q, line), hs in m1.items():
            mlc = madloop_class(sel, q)
            key = (e, m, mlc, line)
            acc = res["madloop"].setdefault(key, {"mine": [0j] * 16, "parents": []})
            acc["parents"].append(q)
            for ih in range(16):
                acc["mine"][ih] += 2 * hs[ih].get(0, 0)
    out = {}
    for (e, m, mlc, line), acc in sorted(res["madloop"].items()):
        refs = [ml[(MADLOOP_POINT[e], mlc, lab)] for lab in table[(e, m)]["labels"]]
        born = float(data[("real32", e, m)]["born_sum_GeV_minus2"])
        dh = max(abs(a - b) for a, b in zip(acc["mine"], refs))
        tot, tref = sum(acc["mine"]), ml[(MADLOOP_POINT[e], mlc, "sum")]
        out[f"{e}|{m}|{mlc}|{line}"] = {"parents": sorted(acc["parents"]), "helicity_sum_2B_M1_eps0": [tot.real, tot.imag],
                                        "madloop": [tref.real, tref.imag],
                                        "sum_rel_diff": abs(tot - tref) / abs(tref),
                                        "max_helicity_abs_diff_over_born": dh / born}
    res["madloop"] = out
    require(res["two_lines"] < 1e-11, f"same parent from two lines {res['two_lines']}")
    require(res["pole_cross_class"] < 1e-11, f"eps^-1 cross-class identity {res['pole_cross_class']}")
    for k, v in out.items():
        lim = 5e-7 if "Box" in k and k.startswith("archived") else 1e-9 if "Box" in k else 1e-11
        require(v["sum_rel_diff"] < lim and v["max_helicity_abs_diff_over_born"] < 1e-9, f"MadLoop {k} {v}")
    return res


def light_sibling(table, sel, data):
    """B2: G_g + G_gh = -3(3D-2)/(2(D-2)) G_q per helicity on the 12 bridge parents (archived, mu^2 = 1 GeV^2)."""
    sib = producer("sibling/q1-bridge12-full-archived-mu1")
    require(sib["mu2"] == data[("real32", "archived", "mu1")]["mu2"] and not sib["sym_colour"], "sibling run")
    r = S.ratio_series("YM", "q")
    t = table[("archived", "mu1")]
    worst, used = 0.0, []
    for p in sel["pairs"]:
        q1 = [x for x in p["light_siblings"] if x["pdg"] == 1][0]
        if q1["name"] not in sib["graphs"]:
            continue
        require(sib["graphs"][q1["name"]]["id"] == q1["id"], f"sibling id {q1['name']}")
        used.append(q1["name"])
        for ih in range(16):
            gq = ser(sib["graphs"][q1["name"]]["helicity_raw"][ih])
            pred = S.mul(r, gq, 1)
            got = {k: t["graphs"][p["gluon"]]["hel_raw"][ih].get(k, 0) + t["graphs"][p["ghost"]]["hel_raw"][ih].get(k, 0)
                   for k in STORED}
            worst = max(worst, S.maxdiff(pred, got, STORED) / S.scale_of(got, STORED))
    require(len(used) == 12 and set(used) == set(sib["graphs"]), "12 bridge q1 siblings")
    require(worst < 1e-12, f"light-sibling identity {worst}")
    return {"parents": 12, "flavour_tag": "q1 = PDG 1 (d), one massless flavour", "max_rel": worst}


def pinned_compton(sel):
    """C1: the 8 bridge t/u q1 siblings, symmetric colour, exp measure, vs the pinned n_l n_h Compton benchmark."""
    pin = json.loads((ROOT / "benchmarks/two-loop-closed-higgs-compton.json").read_text())
    ref = next(x for x in pin["points"] if x["point"] == "archived")["bare_unaveraged_2_Born_M2_per_light"]
    mine = producer("sibling/q1-tu-sym-archived-mu1")
    require(mine["sym_colour"] and float(mine["mu2"]) == 1.0, "symmetric-colour sibling run at mu^2 = 1")
    tu = {x["light_siblings"][0]["name"] for x in sel["pairs"]
          if x["line"] in ("R1", "R2") and len(sel["one_loop_parents"][x["one_loop_parent"]]) == 1}
    require(set(mine["subsets"]["all_selected"]["names"]) == tu and len(tu) == 8, "the 8 t/u q1 siblings")
    s = ser(mine["subsets"]["all_selected"]["exp"])
    rows, worst = [], 0.0
    for i, o in enumerate(pin["epsilon_powers"]):
        a, b = 2 * s.get(o, 0), complex(ref[i]["re"], ref[i]["im"])
        if abs(b):
            worst = max(worst, abs(a - b) / abs(b))
        rows.append([o, a.real, b.real])
    require(worst < 1e-14, f"pinned Compton {worst}")
    return {"orders": pin["epsilon_powers"], "max_rel": worst, "rows_order_mine_pinned_2Re": rows}


def gauge_and_ward(table, data, sel):
    """Reference dependence of the dressed classes and invariance of the complete one-loop parent set."""
    out = {"reference": {}, "ward": {}}
    for e in POINTS:
        base = table[(e, "mt")]
        d = data[("real32", e, "mt")]
        inv = {k: float(Fraction(v)) for k, v in d["invariants"].items()}
        mu2 = float(d["mu2"])
        alt = {"graphs": {}}
        for s in SETS:
            c = producer(f"controls/{s}-{e}-mt-ref_top")
            require(c["control"] == "ref_top" and c["invariants"] == d["invariants"], "ref_top control")
            for n, g in c["graphs"].items():
                alt["graphs"][n] = {"raw": ser(g["raw"]), "hel_raw": [ser(h) for h in g["helicity_raw"]]}
        require(set(alt["graphs"]) == set(base["graphs"]), "ref_top covers 52 graphs")
        cls = {}
        for c in CLASSES + ["all_52"]:
            names = [g["name"] for g in sel["graphs"] if c == "all_52" or g["class"] == c]
            b = sum(base["graphs"][n]["raw"][0] for n in names)
            a = sum(alt["graphs"][n]["raw"][0] for n in names)
            cls[c] = {"opposite_beam_2Re_eps0": 2 * b.real, "top_momentum_2Re_eps0": 2 * a.real,
                      "delta_2Re_eps0": 2 * (a - b).real, "delta_2Im_eps0": 2 * (a - b).imag,
                      "relative": abs(a - b) / abs(b)}
        pb = extract_parents(base, sel, inv, mu2)
        pa = extract_parents(alt, sel, inv, mu2)
        tot = {}
        for tag, m1 in (("base", pb), ("alt", pa)):
            seen, total, per = set(), 0j, defaultdict(complex)
            for (q, line), hs in m1.items():
                if q in seen:
                    continue
                seen.add(q)
                v = 2 * sum(h.get(0, 0) for h in hs)
                total += v
                per[madloop_class(sel, q)] += v
            require(len(seen) == 20, "20 one-loop parents")
            tot[tag] = (total, per)
        largest = max(abs(v) for v in tot["base"][1].values())
        inv_rel = abs(tot["alt"][0] - tot["base"][0]) / abs(tot["base"][0])
        out["reference"][e] = {"dressed": cls, "parent_total_rel_change": inv_rel,
                               "parent_class_rel_change": {k: abs(tot["alt"][1][k] - v) / abs(v)
                                                           for k, v in tot["base"][1].items()},
                               "parent_total_2B_M1_eps0": [tot["base"][0].real, tot["base"][0].imag]}
        require(inv_rel < (1e-8 if e == "archived" else 1e-11), f"parent set reference invariance {e} {inv_rel}")
    # Ward eps1 -> p1 on the complete parent set (archived, mu = m_t)
    d = data[("real32", "archived", "mt")]
    inv = {k: float(Fraction(v)) for k, v in d["invariants"].items()}
    w = {"graphs": {}}
    for s in SETS:
        c = producer(f"controls/{s}-archived-mt-eps1_to_p1")
        require(c["control"] == "eps1_to_p1", "Ward control")
        for n, g in c["graphs"].items():
            w["graphs"][n] = {"hel_raw": [ser(h) for h in g["helicity_raw"]]}
    m1 = extract_parents(w, sel, inv, float(d["mu2"]))
    seen, total, per = set(), 0j, defaultdict(complex)
    for (q, line), hs in m1.items():
        if q not in seen:
            seen.add(q)
            v = sum(h.get(0, 0) for h in hs)
            total += v
            per[madloop_class(sel, q)] += v
    phys = defaultdict(complex)
    seen = set()
    for (q, line), hs in extract_parents(table[("archived", "mt")], sel, inv, float(d["mu2"])).items():
        if q not in seen:
            seen.add(q)
            phys[madloop_class(sel, q)] += sum(h.get(0, 0) for h in hs)
    max_alt = max(abs(v) for v in per.values())
    max_base = max(abs(v) for v in phys.values())
    out["ward"] = {
        "quantity": "complex <B|M1> at eps^0 (no factor 2), sum over the 20 one-loop parents, 16 helicities, colour; "
                    "archived, mu = m_t; gluon 1 polarization replaced by its momentum p1",
        "total_abs": abs(total),
        "max_Ward_contracted_class_abs": max_alt,
        "max_physical_class_abs": max_base,
        "total_over_max_Ward_contracted_class": abs(total) / max_alt,
        "total_over_max_physical_class": abs(total) / max_base,
        "Ward_contracted_classes_abs": {k: abs(v) for k, v in sorted(per.items())},
        "physical_classes_abs": {k: abs(v) for k, v in sorted(phys.items())},
        "producer_record": "gauge_parent-eps1_to_p1-archived.json (2<B|M1>, twice these) labels the largest physical "
                           "class 1.93e-5 as its denominator; its Ward-contracted classes reach 4.31e-4 (TriangleR2) "
                           "and 1.91e-4 (Box). Both ratios are given here."}
    require(abs(total) < 1e-5 * max_alt and abs(total) < 1e-5 * max_base, "Ward identity on the parent set")
    return out


def helicity_selection(table, sel):
    """Opposite-beam gauge: on the two H-triangle classes only the 8 same-gluon-helicity (J_z = 0) states are
    non-zero; the 8 opposite-helicity states vanish at binary64 noise.  Every other class has all 16."""
    out = {}
    for (e, m), t in table.items():
        labels = t["labels"]
        for c in CLASSES:
            names = [g["name"] for g in sel["graphs"] if g["class"] == c]
            mag = [max(abs(sum(t["graphs"][n][tag][ih].get(k, 0) for n in names)) for k in STORED
                       for tag in ("hel_raw", "hel_exp")) for ih in range(16)]
            top = max(mag)
            nonzero = sorted(labels[ih] for ih in range(16) if mag[ih] > 1e-20 * top)
            small = max((mag[ih] / top for ih in range(16) if mag[ih] <= 1e-20 * top), default=0.0)
            out[f"{e}|{m}|{c}"] = {"nonzero": len(nonzero), "max_vanishing_over_max": small}
            if c in H_TRIANGLES:
                require(nonzero == sorted(l for l in labels if l[0] == l[1]) and small < 1e-25,
                        f"H-triangle helicity selection {e} {m} {c}")
            else:
                require(len(nonzero) == 16, f"16 non-zero helicities {e} {m} {c}")
    return {"H_triangle_nonzero_of_16": 8, "nonzero_states": "same gluon helicity (--xx, ++xx): J_z = 0",
            "per_class": out}


# ----------------------------------------------------------------------------------------------------- results
def class_value(t, names, tag):
    return {k: sum(t["graphs"][n][tag].get(k, 0) for n in names) for k in ORDERS}


MARGIN = {"real32": 2.0, "tri8": 2.0, "box12": 1.0}
TWO_GAMMA = 2 * S.GAMMA_E
FIVE = CLASSES[:5]
H_TRIANGLES = ("S_line_on_H_triangle", "K_line_on_H_triangle")


def review_values():
    """The independent reviewer's class values (fixtures/review-independent.json; pinned in provenance)."""
    r = json.loads((FIX / "review-independent.json").read_text())
    return {(pt, c, tag, int(o)): complex(*v) for pt, w in r["independent_2Re_2Im"].items() for c, x in w.items()
            for tag, y in x.items() for o, v in y.items()}


def propagate(u, coef):
    """Linear worst-case propagation of componentwise radii through a real positive series factor (no cancellation)."""
    return {k: [sum(u.get(k - j, [0, 0])[i] * coef ** j / math.factorial(j) for j in range(k - ORDERS[0] + 1))
                for i in (0, 1)] for k in ORDERS}


def build_results(table, data, sel):
    """Class, subtotal and graph tables with the release error model (and the candidate model kept for comparison).

    Release model, per class, order and component (2Re, 2Im), on the raw measure:
      u = MARGIN * max(|prod - variation|, |prod - independent|) + 1e-14 |prod| (complex modulus of that order)
    MARGIN = 2 for real32 and tri8 (the variation/independent references are ~100x more accurate than production, so
    |prod - ref| estimates the production error itself and needs a safety factor), 1 for box12 (its m4=48 variation is
    the less accurate rule, so |prod - var| already overestimates the m4=64 production error).  Box at mu^2=1 and
    every exp entry are obtained by linear propagation of the raw radii through the exact positive factors e^{2L eps}
    and e^{2 gamma_E eps}: no signed cancellation can shrink a radius.  Candidate (pre-review package, = producer) model:
    max(|prod - var|, 1e-14 |component|) on each measure separately.
    """
    by_class = {c: [g["name"] for g in sel["graphs"] if g["class"] == c] for c in CLASSES}
    set_of = {"bridge_R1": "real32", "bridge_R2": "real32", "K_line_in_Compton_s_ordering": "real32",
              "S_line_on_H_triangle": "tri8", "K_line_on_H_triangle": "tri8", "K_line_on_box": "box12"}
    variations = {("real32", "archived", "mt"): "controls/real32-archived-mt-n56"}
    for e in POINTS:
        for m in SCALES:
            variations[("tri8", e, m)] = f"variations/tri8-{e}-{m}-m64-c2"
        variations[("box12", e, "mt")] = f"variations/box12-{e}-mt-m4_48"
    vdata = {k: producer(v) for k, v in variations.items()}
    indep = review_values()
    res = {}
    unc_mt, cand_mt = {}, {}
    for e in POINTS:
        for m in ("mt", "mu1"):
            t = table[(e, m)]
            key = f"{e}|{m}"
            rec = {"classes": {}, "subtotals": {}, "graphs": {}}
            for c in CLASSES:
                s = set_of[c]
                vd = vdata.get((s, e, m))
                out = rec["classes"].setdefault(c, {"graphs": by_class[c]})
                u_raw = None
                for tag in ("raw", "exp"):
                    val = class_value(t, by_class[c], tag)
                    comp = {}
                    # ---- candidate model (unchanged, kept for the before/after record and the producer comparison)
                    if vd is not None:
                        alt = {k: complex(*vd["subsets"][c][tag]["complex"][str(k)]) for k in ORDERS}
                        var = {k: [abs(2 * (val[k] - alt[k]).real), abs(2 * (val[k] - alt[k]).imag)] for k in ORDERS}
                        vsrc = variations[(s, e, m)]
                    elif s == "box12":
                        L2 = abs(2 * math.log(float(data[(s, e, m)]["mu2"]) / float(data[(s, e, "mt")]["mu2"])))
                        var = propagate(cand_mt[(e, c, tag)], L2)
                        vsrc = f"variations/box12-{e}-mt-m4_48 (candidate radius moved to mu^2=1 linearly in |2L|)"
                    else:
                        var = {k: [0.0, 0.0] for k in ORDERS}
                        vsrc = "none (real-Delta n=56 vs n=40 measured at archived, mu=m_t only: 1e-34)"
                    cfloor = {k: [FLOOR * abs(2 * val[k].real), FLOOR * abs(2 * val[k].imag)] for k in ORDERS}
                    cand = {k: [max(var[k][i], cfloor[k][i]) for i in (0, 1)] for k in ORDERS}
                    if m == "mt":
                        cand_mt[(e, c, tag)] = cand
                    # ---- release model
                    if tag == "raw":
                        floor = {k: [FLOOR * 2 * abs(val[k])] * 2 for k in ORDERS}
                        if s == "box12" and m == "mu1":
                            L2 = abs(2 * math.log(float(data[(s, e, m)]["mu2"]) / float(data[(s, e, "mt")]["mu2"])))
                            u = propagate(unc_mt[(e, c)], L2)
                            comp["scale_transport"] = {"source": f"release raw radius at mu=m_t moved to mu^2=1 "
                                                       f"linearly through e^(2L eps), |2L| = {L2:.6f}", "abs": u}
                        else:
                            ref = {k: list(var[k]) for k in ORDERS}
                            if vd is not None:
                                comp["variation"] = {"source": vsrc, "abs": var}
                            if c in FIVE:
                                ind = {k: [abs(2 * val[k].real - indep[(key, c, tag, k)].real),
                                           abs(2 * val[k].imag - indep[(key, c, tag, k)].imag)] for k in ORDERS}
                                comp["independent"] = {"source": "fixtures/review-independent.json (reviewer's "
                                                       "zero-import first-principles values)", "abs": ind}
                                ref = {k: [max(ref[k][i], ind[k][i]) for i in (0, 1)] for k in ORDERS}
                            comp["floor"] = {"source": "1e-14 x complex modulus of the order (binary64 summation and "
                                             "quadrature floor)", "abs": floor}
                            u = {k: [MARGIN[s] * ref[k][i] + floor[k][i] for i in (0, 1)] for k in ORDERS}
                        u_raw = u
                        if m == "mt":
                            unc_mt[(e, c)] = u
                        rule = (f"u = {MARGIN[s]:g} x max(variation, independent) + floor" if not
                                (s == "box12" and m == "mu1") else "u = scale_transport")
                    else:
                        u = propagate(u_raw, TWO_GAMMA)
                        comp["exp_propagation"] = {"source": "release raw radii through e^(2 gamma_E eps), positive "
                                                   "coefficients, linear in each order", "abs": u}
                        rule = "u = exp_propagation"
                    out[tag] = {
                        "two_re": [2 * val[k].real for k in ORDERS], "two_im": [2 * val[k].imag for k in ORDERS],
                        "u_two_re": [u[k][0] for k in ORDERS], "u_two_im": [u[k][1] for k in ORDERS],
                        "u_rule": rule,
                        "u_two_re_candidate": [cand[k][0] for k in ORDERS],
                        "u_two_im_candidate": [cand[k][1] for k in ORDERS],
                        "components": {n: {"source": x["source"], "u_two_re": [x["abs"][k][0] for k in ORDERS],
                                           "u_two_im": [x["abs"][k][1] for k in ORDERS]} for n, x in comp.items()}}
            for tag in ("raw", "exp"):
                for sname, cl in SUBTOTALS.items():
                    r = rec["subtotals"].setdefault(sname, {"classes": cl, "graphs": sum(len(by_class[c]) for c in cl)})
                    r[tag] = {f: [sum(rec["classes"][c][tag][f][i] for c in cl) for i in range(len(ORDERS))]
                              for f in ("two_re", "two_im", "u_two_re", "u_two_im", "u_two_re_candidate",
                                        "u_two_im_candidate")}
                for bub in ("g", "gh"):
                    names = [g["name"] for g in sel["graphs"] if g["bubble"] == bub]
                    val = class_value(t, names, tag)
                    rec["subtotals"].setdefault("gluon_loops_26" if bub == "g" else "ghost_loops_26",
                                                {"graphs": 26})[tag] = {
                        "two_re": [2 * val[k].real for k in ORDERS], "two_im": [2 * val[k].imag for k in ORDERS]}
            for g in sel["graphs"]:
                r = t["graphs"][g["name"]]
                rec["graphs"][g["name"]] = {
                    "class": g["class"], "bubble": g["bubble"],
                    **{f"{tag}_two_re": [2 * r[tag].get(k, 0).real for k in ORDERS] for tag in ("raw", "exp")},
                    **{f"{tag}_two_im": [2 * r[tag].get(k, 0).imag for k in ORDERS] for tag in ("raw", "exp")}}
            res[key] = rec
    return res


def uncertainty_review(res):
    """OBJ-1/OBJ-2 regression: candidate vs release error model against the independent values and the exp guard."""
    indep = review_values()
    out = {"vs_independent": {}, "references_agree": {}, "exp_guard": {}}
    for model, f in (("candidate", "_candidate"), ("release", "")):
        for scope, classes in (("H_triangle_96", H_TRIANGLES), ("five_classes_240", FIVE)):
            n = tot = zero = 0
            worst = (0.0, "")
            by_point = defaultdict(int)
            for key, rec in res.items():
                for c in classes:
                    for tag in ("raw", "exp"):
                        r = rec["classes"][c][tag]
                        for i, k in enumerate(ORDERS):
                            if k == -2:
                                continue
                            for comp, part in (("re", "real"), ("im", "imag")):
                                tot += 1
                                d = abs(r["two_" + comp][i] - getattr(indep[(key, c, tag, k)], part))
                                u = r[f"u_two_{comp}{f}"][i]
                                if d > u:
                                    n += 1
                                    by_point[key.split("|")[0]] += 1
                                zero += (u == 0 and d > 0)
                                ratio = d / u if u else 0.0
                                if ratio > worst[0]:
                                    worst = (ratio, f"{key} {c} {tag} eps^{k} 2{comp.capitalize()}")
            out["vs_independent"][f"{model}|{scope}"] = {
                "entries": tot, "exceedances": n, "by_event": dict(sorted(by_point.items())),
                "zero_radius_but_nonzero_difference": zero,
                "max_true_over_u": worst[0], "at": worst[1]}
    # the two references of the tri8 classes agree with each other within the floor (non-circular check)
    worst = 0.0
    for key, rec in res.items():
        for c in H_TRIANGLES:
            comps = rec["classes"][c]["raw"]["components"]
            for i, k in enumerate(ORDERS):
                for comp in ("re", "im"):
                    d = abs(comps["variation"][f"u_two_{comp}"][i] - comps["independent"][f"u_two_{comp}"][i])
                    worst = max(worst, d / comps["floor"][f"u_two_{comp}"][i] if d else 0.0)
    out["references_agree"] = {"what": "| |prod-m64c2| - |prod-independent| | / floor, H-triangle raw, all points",
                               "max": worst}
    # exp radii never below the linear propagation of the raw radii (and the candidate count that violated it)
    viol = {"candidate": [], "release": []}
    for key, rec in res.items():
        for grp in ("classes", "subtotals"):
            for name, r in rec[grp].items():
                if "u_two_re" not in r["raw"]:
                    continue
                for model, f in (("candidate", "_candidate"), ("release", "")):
                    ur = {k: [r["raw"][f"u_two_re{f}"][i], r["raw"][f"u_two_im{f}"][i]] for i, k in enumerate(ORDERS)}
                    pr = propagate(ur, TWO_GAMMA)
                    for i, k in enumerate(ORDERS):
                        for j, comp in enumerate(("re", "im")):
                            if r["exp"][f"u_two_{comp}{f}"][i] < pr[k][j] * (1 - 1e-12):
                                viol[model].append(f"{key} {grp[:-2] if grp == 'classes' else 'subtotal'} {name} "
                                                   f"eps^{k} 2{comp.capitalize()}")
    out["exp_guard"] = {m: {"below_propagated_raw": len(v),
                            "eps0_below_raw": None, "examples": v[:4]} for m, v in viol.items()}
    for model, f in (("candidate", "_candidate"), ("release", "")):
        n = 0
        for key, rec in res.items():
            for grp in ("classes", "subtotals"):
                for name, r in rec[grp].items():
                    if "u_two_re" in r["raw"]:
                        i = ORDERS.index(0)
                        n += sum(r["exp"][f"u_two_{comp}{f}"][i] < r["raw"][f"u_two_{comp}{f}"][i]
                                 for comp in ("re", "im"))
        out["exp_guard"][model]["eps0_below_raw"] = n
    ratios, below = [], []
    for key, rec in res.items():
        for grp in ("classes", "subtotals"):
            for name, r in rec[grp].items():
                if "u_two_re" not in r["raw"]:
                    continue
                for tag in ("raw", "exp"):
                    for comp in ("re", "im"):
                        for i, k in enumerate(ORDERS):
                            o, n = r[tag][f"u_two_{comp}_candidate"][i], r[tag][f"u_two_{comp}"][i]
                            if o > 0:
                                ratios.append(n / o)
                            if n < o * (1 - 1e-12):
                                below.append(f"{key} {name} {tag} eps^{k} 2{comp.capitalize()}")
    out["release_over_candidate"] = {"entries_with_candidate_radius": len(ratios), "min": min(ratios),
                                     "max": max(ratios), "entries_where_release_is_smaller": len(below),
                                     "examples_smaller": below[:6]}
    return out


def require_uncertainty(ur, rev):
    """Regression of the review's OBJ-1/OBJ-2 numbers on the candidate model, and the release model's guarantees."""
    c = ur["vs_independent"]["candidate|H_triangle_96"]
    require((c["entries"], c["exceedances"], c["by_event"]) == (96, 44, {"1TeV": 10, "archived": 34}),
            f"candidate model: 44/96 H-triangle exceedances (34 + 10) {c}")
    require(abs(c["max_true_over_u"] - 1.1538461538461537) < 1e-9
            and c["at"] == "1TeV|mu1 S_line_on_H_triangle exp eps^1 2Im", "candidate worst entry")
    require(rev["count_exceedances"] == c["exceedances"] and abs(rev["max_ratio"] - c["max_true_over_u"]) < 1e-12,
            "review's computed OBJ-1 count and ratio")
    for scope in ("H_triangle_96", "five_classes_240"):
        r = ur["vs_independent"][f"release|{scope}"]
        require(r["exceedances"] == 0 and r["max_true_over_u"] <= 0.5, f"release model covers {scope} with margin 2")
    require(ur["references_agree"]["max"] < 1, "m64-c2 variation and independent values agree within the floor")
    require(ur["release_over_candidate"]["entries_where_release_is_smaller"] == 0, "release radii never below candidate")
    require(ur["exp_guard"]["release"]["below_propagated_raw"] == 0 and ur["exp_guard"]["release"]["eps0_below_raw"] == 0,
            "exp radii not below the propagated raw radii")


def replay_commands():
    """Every shipped run is replayed with explicit quadrature flags; the 11:23Z tri8 files need --m 48 --lam-c 4.0."""
    cmds = {n: replay.command(f) for n, f in replay.runs().items()}
    for n, a in cmds.items():
        d = replay.load(replay.runs()[n])
        if "lam_c_complex_over_Smax" in d["quadrature"]:
            require("--lam-c" in a and "--m" in a, f"explicit complex-family flags in the replay of {n}")
    pre_edit = sorted(n for n, f in replay.runs().items() if "lam_c_complex_over_Smax" in replay.load(f)["quadrature"]
                      and "m_composite_box" not in replay.load(f)["quadrature"])
    for e in POINTS:
        for m in SCALES:
            a = cmds[f"methodA-tri8-{e}-{m}"]
            require(a[a.index("--m") + 1] == "48" and a[a.index("--lam-c") + 1] == "4.0", f"tri8 {e} {m} replay flags")
    return {"runs": len(cmds), "pre_edit_complex_runs_without_stored_family_quadrature": pre_edit,
            "tri8_production_flags": "--m 48 --lam-c 4.0"}


def before_after(res):
    """Release / candidate radius for every class and subtotal entry (both measures, every order, 2Re and 2Im)."""
    out = {}
    for key, rec in res.items():
        for grp in ("classes", "subtotals"):
            for name, r in rec[grp].items():
                if "u_two_re" not in r["raw"]:
                    continue
                for tag in ("raw", "exp"):
                    out[f"{key}|{name}|{tag}"] = {
                        comp: [[r[tag][f"u_two_{comp}_candidate"][i], r[tag][f"u_two_{comp}"][i]]
                               for i in range(len(ORDERS))] for comp in ("re", "im")}
    return out


def compare_tables(mine, published, rel=1e-13):
    def walk(a, b, path):
        if isinstance(a, dict):
            require(isinstance(b, dict) and set(a) == set(b), f"keys at {path}")
            for k in a:
                walk(a[k], b[k], path + "/" + str(k))
        elif isinstance(a, list):
            require(isinstance(b, list) and len(a) == len(b), f"length at {path}")
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]")
        elif isinstance(a, float) or isinstance(b, float):
            require(abs(a - b) <= rel * max(abs(a), abs(b)) + 1e-300, f"value at {path}: {a} vs {b}")
        else:
            require(a == b, f"entry at {path}")
    walk(mine, published, "")


def producer_summary_agrees(res, rec):
    """Our rebuilt class values and candidate-model uncertainties equal the producer's summary.json (record)."""
    summ = json.loads(rec["results/summary.json"])
    worst = 0.0
    for key, p in summ["points"].items():
        for c, cr in p["classes"].items():
            for tag in ("raw", "exp"):
                mine = res[key]["classes"][c][tag]
                scale = max(abs(x) for f in ("two_re", "two_im") for x in mine[f])
                for i, k in enumerate(ORDERS):
                    v, u = cr[tag]["value"][str(k)], cr[tag]["uncertainty"][str(k)]
                    for a, b in ((mine["two_re"][i], v[0]), (mine["two_im"][i], v[1]), (mine["u_two_re_candidate"][i], u[0]),
                                 (mine["u_two_im_candidate"][i], u[1])):
                        # summation order differs (graph sums vs subset sums): allow 1e-14 of the class magnitude
                        worst = max(worst, abs(a - b) / (1e-9 * abs(b) + 1e-14 * scale))
    require(worst < 1, f"producer summary {worst}")
    return worst


# ----------------------------------------------------------------------------------------------------- corruption
def rejected(name, fn):
    try:
        fn()
    except (Failure, selection.SelectionError):
        return name
    raise Failure("deliberate corruption escaped detection: " + name)


def corruptions(table, data, sel, ml, published):
    caught = []

    def mutated(edit):
        t = copy.deepcopy(table)
        edit(t)
        return t

    def scale_graph(t, n, f, keys=("raw", "exp", "hel_raw", "hel_exp"), points=None):
        for (e, m), tt in t.items():
            if points and (e, m) not in points:
                continue
            r = tt["graphs"][n]
            for k in keys:
                if k.startswith("hel"):
                    r[k] = [{o: f(v) for o, v in h.items()} for h in r[k]]
                else:
                    r[k] = {o: f(v) for o, v in r[k].items()}

    t = mutated(lambda t: scale_graph(t, "D1593", lambda v: -v))
    caught.append(rejected("sign flip of one gluon graph", lambda: gluon_ghost(t, sel)))
    t = mutated(lambda t: scale_graph(t, "D0369", lambda v: -v))
    caught.append(rejected("only one of the two V36 flips (sign -1) on one odd-role-order bridge pair",
                           lambda: gluon_ghost(t, sel)))
    bad = copy.deepcopy(sel)
    a, b = bad["pairs"][0], bad["pairs"][5]
    a["ghost"], b["ghost"] = b["ghost"], a["ghost"]
    caught.append(rejected("ghost routes attached to the wrong dressed parents", lambda: gluon_ghost(table, bad)))
    caught.append(rejected("mixed ghost-momentum (leg orientation) convention in the bubble tensor",
                           lambda: require(tensor.checks()["controls"]["mixed_ghost_momentum"]["transverse"], "x")))
    t = mutated(lambda t: [scale_graph(t, g["name"], lambda v: 2 * v) for g in sel["graphs"] if g["bubble"] == "gh"])
    caught.append(rejected("ghost normalisation x2 (symmetry factor)", lambda: gluon_ghost(t, sel)))
    t = mutated(lambda t: [scale_graph(t, g["name"], lambda v: 2 * v) for g in sel["graphs"]])
    caught.append(rejected("overall normalisation x2", lambda: parents_checks(t, data, sel, ml)))
    caught.append(rejected("conjugated timelike bubble branch", lambda: parents_checks(table, data, sel, ml, branch=-1)))

    def swap_scale(t):
        for e in POINTS:
            t[(e, "mt")], t[(e, "mu1")] = t[(e, "mu1")], t[(e, "mt")]
    t = mutated(swap_scale)
    caught.append(rejected("mu = m_t and mu^2 = 1 GeV^2 runs exchanged", lambda: mu_transport(t, data)))
    bad_data = dict(data)
    bad_data[("real32", "1TeV", "mu1")] = dict(data[("real32", "1TeV", "mu1")], mu2="2.0")
    caught.append(rejected("scale mislabelled as mu^2 = 2 GeV^2", lambda: mu_transport(table, bad_data)))
    def relabel(t):
        r = t[("archived", "mt")]["graphs"]["D0447"]
        r["exp"] = dict(r["raw"])
    t = mutated(relabel)
    caught.append(rejected("raw values relabelled as exp", lambda: check_graph_rows(t, data)))

    def drop_hel(t):
        r = t[("1TeV", "mt")]["graphs"]["D1584"]
        r["hel_raw"][3] = {o: 0j for o in STORED}
    t = mutated(drop_hel)
    caught.append(rejected("dropped helicity of one box graph", lambda: check_graph_rows(t, data)))
    res = build_results(table, data, sel)

    def recompute_with(names_edit):
        bad_sel = copy.deepcopy(sel)
        names_edit(bad_sel)
        return lambda: compare_tables(build_results(table, data, bad_sel)["archived|mt"]["classes"],
                                      published["points"]["archived|mt"]["classes"])
    caught.append(rejected("dropped insertion (one ghost graph removed from its class)",
                           recompute_with(lambda s: s["graphs"].remove(next(g for g in s["graphs"]
                                                                            if g["name"] == "D0453")))))
    caught.append(rejected("duplicated insertion (one gluon graph counted twice)",
                           recompute_with(lambda s: s["graphs"].append(dict(next(g for g in s["graphs"]
                                                                                 if g["name"] == "D1599"))))))

    def altered(path, f):
        bad_pub = copy.deepcopy(published)
        node = bad_pub["points"]
        for p in path[:-1]:
            node = node[p]
        node[path[-1]] = f(node[path[-1]])
        return lambda: compare_tables(res, bad_pub["points"])
    caught.append(rejected("altered published finite 2Re of all 52 (1 TeV, mu^2=1)",
                           altered(["1TeV|mu1", "subtotals", "all_52", "raw", "two_re"],
                                   lambda v: v[:2] + [v[2] * (1 + 1e-9)] + v[3:])))
    caught.append(rejected("altered published box uncertainty (archived, m_t)",
                           altered(["archived|mt", "classes", "K_line_on_box", "raw", "u_two_re"],
                                   lambda v: v[:2] + [v[2] / 10] + v[3:])))
    caught.append(rejected("bridge branch value swapped for the S-line value",
                           altered(["archived|mt", "classes", "bridge_R1", "raw", "two_im"],
                                   lambda v: published["points"]["archived|mt"]["classes"]["S_line_on_H_triangle"]["raw"]
                                   ["two_im"])))
    bad = copy.deepcopy(sel)
    bad["graphs"][0] = dict(bad["graphs"][0], name="D9999")
    caught.append(rejected("invented graph ID", lambda: graph_table(data, bad)))
    # ---- one per review objection (OBJ-1 .. OBJ-5)
    rev = json.loads((FIX / "review-independent.json").read_text())["review_OBJ1_as_signed"]

    def candidate_radii(classes, tags=("raw", "exp")):
        bad = copy.deepcopy(res)
        for rec in bad.values():
            for c in classes:
                for tag in tags:
                    r = rec["classes"][c][tag]
                    r["u_two_re"], r["u_two_im"] = r["u_two_re_candidate"], r["u_two_im_candidate"]
        return bad
    caught.append(rejected("OBJ-1: H-triangle radii from the zero-margin candidate rule",
                           lambda: require_uncertainty(uncertainty_review(candidate_radii(H_TRIANGLES)), rev)))

    def no_margin():
        old = dict(MARGIN)
        MARGIN["tri8"] = MARGIN["real32"] = 1.0
        try:
            require_uncertainty(uncertainty_review(build_results(table, data, sel)), rev)
        finally:
            MARGIN.update(old)
    caught.append(rejected("OBJ-1: safety margin 2 dropped from the real32/tri8 rule", no_margin))
    caught.append(rejected("OBJ-1: the review prose count 34/96 instead of the computed 44/96",
                           lambda: require_uncertainty(uncertainty_review(res), dict(rev, count_exceedances=34))))

    def direct_exp():
        bad = copy.deepcopy(res)
        r = bad["archived|mt"]["classes"]["bridge_R1"]["exp"]
        r["u_two_re"], r["u_two_im"] = r["u_two_re_candidate"], r["u_two_im_candidate"]
        require_uncertainty(uncertainty_review(bad), rev)
    caught.append(rejected("OBJ-2: exp radius taken on the exp series (signed cancellation, floor on |val_exp|)",
                           direct_exp))

    def default_cli():
        orig = replay.command
        replay.command = lambda f, d=None, graphs=None, post_edit_default=False: orig(f, d, graphs, True)
        try:
            replay_commands()
        finally:
            replay.command = orig
    caught.append(rejected("OBJ-3: tri8 replay relying on the post-11:30Z default lam_c", default_cli))
    def symmetric_colour():
        orig = tensor.su3_f
        tensor.su3_f = lambda: [[[abs(x) for x in row] for row in m] for m in orig()]
        try:
            require(tensor.exchange_ok(tensor.ggg_leg_exchange()), "V36 leg exchange")
        finally:
            tensor.su3_f = orig
    caught.append(rejected("OBJ-4: V36 kinematic flip without the colour flip (symmetric f)", symmetric_colour))

    def leak(t):
        r = t[("1TeV", "mu1")]["graphs"]["D0712"]
        i = t[("1TeV", "mu1")]["labels"].index("-+--")
        r["hel_raw"][i] = {**r["hel_raw"][i], 0: r["hel_raw"][0][0]}
    t = mutated(leak)
    caught.append(rejected("OBJ-5: non-zero J_z = 2 helicity on an H-triangle graph", lambda: helicity_selection(t, sel)))
    return caught


# ----------------------------------------------------------------------------------------------------- diagnostics
def contour_diagnostics(data, res):
    """Per-family contour choice and convergence of the complex-Delta families, the class-level quadrature
    variations, and the measured offsets of the superseded contours (not published values)."""
    out = {"families": {}, "class_variation_rel_eps0": {}, "superseded_offsets_rel_2Re_eps0": {}}
    for (s, e, m), d in data.items():
        for key, q in d.get("complex_family_quadrature", {}).items():
            out["families"][f"{s}|{e}|{m}|family{len(out['families'])}"] = {
                "lambda_c": q["lambda_c"], "m": q["m"], "scalar_rel_change_m_vs_3m_over_4": q["scalar_rel_change_m_vs_3m/4"],
                "scan_lambda_c": q["scan"]}
    for key, rec in res.items():
        for c in ("S_line_on_H_triangle", "K_line_on_H_triangle", "K_line_on_box", "bridge_R1"):
            r = rec["classes"][c]["raw"]
            v = r["components"].get("variation") or r["components"].get("scale_transport")
            if v is None:
                continue
            q = v["u_two_re"][2]
            out["class_variation_rel_eps0"][f"{key}|{c}"] = {"abs": q, "rel": q / abs(r["two_re"][2]),
                                                             "source": v["source"]}
    pins = json.loads((FIX / "producer-pins.json").read_text())
    for n, entry in pins["superseded"].items():
        dev = entry.get("class_deviation_rel_2Re_and_abs_complex")
        if dev:
            out["superseded_offsets_rel_2Re_eps0"][n.split("/")[-1]] = {c: v["0"][0] for c, v in dev.items()}
    return out


def costs(data):
    """Producer timings (one core each, itphlies load 250-470) split into setup, evaluation and the scale move."""
    rows = {}
    for (s, e, m), d in sorted(data.items()):
        t = d["timing"]
        rows[f"{s}|{e}|{m}"] = {k: round(v, 1) for k, v in t.items()}
    per_point = {}
    for e in POINTS:
        for m in SCALES:
            sel = [data[(s, e, m)]["timing"] for s in SETS]
            per_point[f"{e}|{m}"] = {
                "cold_symbolic_setup_s": round(sum(t["symbolic_build_at_event"] + t["states_borns"] +
                                                   t["born_projected_forms"] for t in sel), 1),
                "event_scale_evaluation_s": round(sum(t["atoms_and_assembly_both_measures"] + t["route_B"]
                                                      for t in sel), 1),
                "total_s": round(sum(t["total"] for t in sel), 1)}
    return {"producer_runs_shipped": rows, "per_event_scale": per_point,
            "box_family_lambda_selection_note": "the box evaluation is dominated by the automatic lambda_c scan "
                                                "(eight complex128 builds per family); a fixed lambda_c takes about "
                                                "2 min (producer README)",
            **literal_and_projected_costs()}


def literal_and_projected_costs():
    """OBJ-6: the literal producer cost, its avoidable parts, and the projected cost, kept apart."""
    t = json.loads((FIX / "producer-pins.json").read_text())["run_timings_total_s"]
    cat = defaultdict(float)
    for n, v in t.items():
        cat[n.split("/")[1]] += v
    mu1 = sum(v for n, v in t.items() if n.startswith("results/methodA/") and n.endswith("-mu1.json"))
    box_ctl = sum(v for n, v in t.items() if n.startswith("results/controls/box12-"))
    total = sum(t.values())
    require(len(t) == 36 and abs(total - 19966.5) < 0.1, "literal producer cost over the 36 non-superseded runs")
    return {
        "literal_producer_cost": {
            "what": "measured process seconds (one core each, shared host at load 250-470) of the 36 non-superseded "
                    "producer runs: 4 points x 3 sets, the redundant 24-graph bridge run, 15 controls, 6 variations, "
                    "2 light-sibling runs; superseded runs excluded",
            "runs": len(t), "total_s": round(total, 1), "total_process_hours": round(total / 3600, 3),
            "by_category_s": {k: round(v, 1) for k, v in sorted(cat.items())},
            "scope": "the 52 VP insertions only: not the cost of the full two-loop amplitude, nor of the 128 excluded "
                     "closed-Higgs routes, nor of the 61 released graphs"},
        "avoidable_parts_of_the_literal_cost": {
            "mu2_1_recomputed_from_scratch_s": round(mu1, 1),
            "mu2_1_by_exact_transport": "measured here: 0.013 s per event for all 52 graphs x 16 helicities x 2 "
                                        "measures (replay-measured.json); the reviewer reports below 1 ms for the class-level transport",
            "box_atoms_recomputed_in_3_box_controls_s": round(box_ctl, 1),
            "box_atom_reuse": "not measured: the polarization/Ward controls change only the numerators, so the "
                              "invariant-only box atoms could be reused; the saving is an estimate, not a timing"},
        "projected_cost_per_new_event": {
            "status": "extrapolation, not timed end-to-end",
            "basis": "producer README: a fixed lambda_c box takes about 2 min instead of the 1899-2584 s automatic "
                     "lambda_c scan; plus real32 (152-210 s) and tri8 (54-56 s) at one scale and exact transport to "
                     "the other; the reviewer estimates 6-8 min per event",
            "partial_timings_measured_here": "replay-measured.json (bitwise replays of single graphs and one full "
                                             "tri8 file on the same shared host)"}}


# ----------------------------------------------------------------------------------------------------- driver
def run(write=False):
    t0 = time.time()
    prov = verify_pins() if not write else json.loads((HERE / "provenance.json").read_text())
    S.check_zeta()
    sel = selection.select()
    led = selection.ledger_checks(sel)
    rec = record()
    psel = json.loads(rec["results/selection.json"])
    require({g["name"]: (g["class"], g["bubble"]) for g in psel["graphs"]} ==
            {g["name"]: (g["class"], g["bubble"]) for g in sel["graphs"]}, "producer selection agrees")
    tens = tensor.checks()
    require(tens["all_ok"], "exact-D tensor identities")
    data = load_data()
    ev = events_check(data)
    table = graph_table(data, sel)
    rows = check_graph_rows(table, data)
    mu = mu_transport(table, data)
    gg = gluon_ghost(table, sel)
    ml = madloop_rows()
    par = parents_checks(table, data, sel, ml)
    sib = light_sibling(table, sel, data)
    pin = pinned_compton(sel)
    gw = gauge_and_ward(table, data, sel)
    hel = helicity_selection(table, sel)
    res = build_results(table, data, sel)
    summ = producer_summary_agrees(res, rec)
    ur = uncertainty_review(res)
    rev = json.loads((FIX / "review-independent.json").read_text())["review_OBJ1_as_signed"]
    require_uncertainty(ur, rev)
    rc = replay_commands()
    checks = {"selection": led, "tensor": tens["identities"], "tensor_controls": tens["controls"], "events": ev,
              "graph_rows": rows, "mu_transport_max_rel": mu, "gluon_ghost": gg,
              "same_parent_two_lines_max_rel": par["two_lines"], "pole_cross_class_max_rel": par["pole_cross_class"],
              "madloop": par["madloop"], "light_sibling": sib, "pinned_compton": pin, "reference_and_ward": gw,
              "helicity_selection": hel, "producer_summary_max_rel": summ,
              "uncertainty_review": ur, "uncertainty_before_after": before_after(res), "replay_commands": rc,
              "contours": contour_diagnostics(data, res)}
    cost = costs(data)
    inventory = {"ledger": sel["ledger"], "graphs": sel["graphs"], "dressed_parents": sel["pairs"],
                 "one_loop_parents": {q: {"lines": v, "madloop_class": madloop_class(sel, q)}
                                      for q, v in sorted(sel["one_loop_parents"].items())},
                 "excluded_closed_H_128": sel["rejected"],
                 "excluded_reasons": {
                     "second_loop_with_open_top": "the second loop contains an open-top propagator: not a pure "
                                                  "gauge/ghost loop (top-current and mass-insertion topologies)",
                     "gauge_ghost_triangle_vertex_correction": "three-propagator gauge/ghost loop: vertex correction, "
                                                               "outside the vacuum-polarization class",
                     "four_gluon_contact_bubble": "two-propagator loop through a four-gluon vertex: contact vertex "
                                                  "correction, not a propagator insertion (8 are proven scaleless)"}}
    if write:
        (HERE / "costs.json").write_text(json.dumps(cost, indent=1) + "\n")
        out = {"schema": "gg-single-heavy-closed-higgs-vp-52-results-v1",
               "observable": "bare n_h^1 n_l^0 2<B|M2> (2Re and 2Im, GeV^-2), 16 HV helicities and colour summed, "
                             "opposite-beam polarization reference, eps^-2..eps^1; per unit n_h (one top), n_l = 0",
               "orders": list(ORDERS), "points": res, "inventory": inventory, "checks": checks}
        (HERE / "results.json").write_text(json.dumps(out, indent=1) + "\n")
        print("wrote results.json")
        return out
    published = json.loads((HERE / "results.json").read_text())
    compare_tables(res, published["points"])
    compare_tables(json.loads(json.dumps(checks)), published["checks"], rel=1e-9)
    compare_tables(json.loads(json.dumps(inventory)), published["inventory"])
    compare_tables(json.loads(json.dumps(cost)), json.loads((HERE / "costs.json").read_text()), rel=1e-9)
    caught = corruptions(table, data, sel, ml, published)
    print(json.dumps({"verified": True, "graphs": 52, "events": list(POINTS), "scales": list(SCALES),
                      "deliberate_corruptions_rejected": caught, "seconds": round(time.time() - t0, 1),
                      "all_52_raw_2Re_eps0": {k: v["subtotals"]["all_52"]["raw"]["two_re"][2] for k, v in res.items()}},
                     indent=1))
    return published


def show_graph(name):
    data = load_data()
    sel = selection.select()
    table = graph_table(data, sel)
    for (e, m), t in table.items():
        r = t["graphs"][name]
        print(f"== {name} {POINTS[e]}, {SCALES[m]} (raw, complex <B|M>, GeV^-2, orders {list(STORED)})")
        for lab, h in zip(t["labels"], r["hel_raw"]):
            print(lab, " ".join(f"{h.get(k, 0).real:+.12e}{h.get(k, 0).imag:+.12e}i" for k in STORED))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    if a.graph:
        show_graph(a.graph)
    else:
        run(write=a.write)
