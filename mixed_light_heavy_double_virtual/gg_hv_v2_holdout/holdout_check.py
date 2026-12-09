#!/usr/bin/env python3
"""Rebuild and gate the HV heavy eps^2 numerator holdout of V2 = [eps^2] 2<B|M1,h>.

Reads the filtered driver evidence (fixtures/evidence.json) and the pinned
public HV and CDR releases, recomputes every reported number with the
standard library, applies the gates and numerical corruption controls, and
writes the product.

  python -B holdout_check.py --out DIR      write DIR/v2-holdout.json
  python -B holdout_check.py --check        rebuild and compare byte for byte with fixtures/v2-holdout.json

Exit status 0 means every gate passed and (with --check) the product is
identical. This is a numerical numerator diagnostic. It is not a two-loop
coefficient and not a statement about the native integrand.
"""

import argparse
import copy
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C_LIGHT = 1.0 / (24.0 * math.pi**2)
EVENTS = ("archived_500gev", "authors_1tev")
SCALES = ("mu_mt", "mu2_1")
PRIMARY = {"archived_500gev": "mu2_1", "authors_1tev": "mu_mt"}
NATIVE_KEY = {"mu_mt": "all:central", "mu2_1": "all:central@mu2=1"}
CLASS_SIZES = {"open_H": 6, "box": 6, "triangle_S": 2, "triangle_R1": 2, "triangle_R2": 2, "compton_R1": 4, "compton_R2": 4}
PARENT = {"box": "Box", "triangle_S": "Triangle(S)", "triangle_R1": "Triangle(R1)", "triangle_R2": "Triangle(R2)",
          "compton_R1": "Compton(R1)", "compton_R2": "Compton(R2)"}
REFITS = ("shift_a", "shift_b_scale075", "scale05_shift013", "dims78_native_nodes", "dims79_shift_a", "dims68_shift_c")
ULP = ("sample_ulp_seed1", "sample_ulp_seed2", "sample_ulp_seed3")
TIMING_KEYS = {"seconds", "projector_setup_seconds", "total_seconds", "all_projection_seconds", "projection_seconds"}

PUBLIC = {
    "inputs": "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json",
    "hv": "mixed_light_heavy_double_virtual/fixtures/gg-positive-cross.json",
    "cdr": "mixed_light_heavy_double_virtual/gg_cdr_cross/fixtures/gg-cdr-positive-cross.json",
    "fixed_events": "double_heavy_double_virtual/fixtures/fixed_events.json.gz",
    "kin_500": "one_loop_squared/fixtures/squared_amplitudes_500gev.json",
    "kin_1tev": "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
    "cdr_step2": "mixed_light_heavy_double_virtual/gg_cdr_cross/fixtures/producer/step2_nonbox_20graphs.json",
    "cdr_step3": "mixed_light_heavy_double_virtual/gg_cdr_cross/fixtures/producer/step3_box_6graphs.json",
}
# Released digests: a changed public input is refused before any comparison.
PUBLIC_SHA256 = {
    "inputs": "bff2e5e59cde33016a5430cc1a31b20602dffab5e7cb9b9bebbdeb7c0f42f80d",
    "hv": "ef35739bb96a996d8b7070c8cbe52b3067925a59bbe9d1d49da3f20a569fae6a",
    "cdr": "8ea07bb2a5dc6d55efcda247996182ba68d5ffc6e991214bf186175243e7452c",
    "fixed_events": "d8d5d7afaac1f59a2cd171ca4a8f961d929b52b55e8bd91d0ba1bfa64f139f9d",
    "kin_500": None,
    "kin_1tev": None,
    "cdr_step2": "409e05bab8da0a17edfcda2f50df552988d6619bbb4d4cda68fa6bf34229e884",
    "cdr_step3": "fa3dd4b19a0e055aa160df5e4c01af1adfb9e9b45b9b824fa2246d3d45b1dde9",
}
EXACT_GRAM = [[16 / 3, -2 / 3, 4.0], [-2 / 3, 16 / 3, 4.0], [4.0, 4.0, 24.0]]
COMMON_MODE_V2 = 1e-13  # GeV^-2, added to every projection in the common-mode blindness control


# ------------------------------------------------------------------ helpers
def cz(v):
    return complex(v[0], v[1])


def pair(z):
    return [z.real, z.imag]


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def load_public(root=ROOT):
    out, digests = {}, {}
    for key, rel in PUBLIC.items():
        raw = (root / rel).read_bytes()
        digests[rel] = sha256(raw)
        out[key] = json.loads(gzip.decompress(raw) if rel.endswith(".gz") else raw)
    return out, digests


def load_evidence(path=HERE / "fixtures" / "evidence.json"):
    sys.path.insert(0, str(HERE))
    import extract_evidence
    doc = json.loads(path.read_text())
    return extract_evidence.merge_colour(doc, json.loads(extract_evidence.colour_path(path).read_text()))


def variants(ev_doc, run):
    return {v["name"]: v for v in ev_doc["runs"][run]["variants"]}


def series(v, ev, scale, graph=None):
    e = v["events"][ev]
    node = e["all"][scale] if graph is None else e["graphs"][graph][scale]
    return [cz(x) for x in node["V"]]


# ----------------------------------------------------- SU(3) colour algebra
def gell_mann():
    i = 1j
    m = [
        [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
        [[0, -i, 0], [i, 0, 0], [0, 0, 0]],
        [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
        [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
        [[0, 0, -i], [0, 0, 0], [i, 0, 0]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
        [[0, 0, 0], [0, 0, -i], [0, i, 0]],
        [[1 / math.sqrt(3), 0, 0], [0, 1 / math.sqrt(3), 0], [0, 0, -2 / math.sqrt(3)]],
    ]
    return [[[complex(x) / 2 for x in row] for row in g] for g in m]


def colour_gram():
    """<c_i|c_j> = sum_{a,b,k,l} conj(c_i^{ab}_{kl}) c_j^{ab}_{kl} for (TaTb, TbTa, delta^ab 1)."""
    t = gell_mann()

    def mul(a, b):
        return [[sum(a[r][k] * b[k][c] for k in range(3)) for c in range(3)] for r in range(3)]

    one = [[1 if r == c else 0 for c in range(3)] for r in range(3)]
    gram = [[0j] * 3 for _ in range(3)]
    for a in range(8):
        for b in range(8):
            basis = [mul(t[a], t[b]), mul(t[b], t[a]), one if a == b else [[0] * 3] * 3]
            for i in range(3):
                for j in range(3):
                    gram[i][j] += sum(basis[i][r][c].conjugate() * basis[j][r][c] for r in range(3) for c in range(3))
    return [[g.real for g in row] for row in gram], max(abs(g.imag) for row in gram for g in row)


def colour_inner(left, gram, right):
    return sum(left[i].conjugate() * gram[i][j] * right[j] for i in range(3) for j in range(3))


# ------------------------------------------- spin-dimension interpolation (F3)
def spin_dimension_value(lo, hi, da, db, d):
    """Value of an affine N(D) = A + (D - 4) B at D = d from samples at D = da and D = db."""
    return lo + (d - da) * (hi - lo) / (db - da)


def rust_cartesian_dimension(da, db):
    """Dimension at which the driver's built-in Cartesian check `2 hi - lo` actually evaluates."""
    return 2 * db - da


# ------------------------------------------------------------ statistics
def shift_statistics(rows):
    """Distinct measures of a set of refit shifts of c*V2 (v = variant, g = graph, h = helicity, k = colour).

    rows: {v: {"total": complex, "graphs": {g: z}, "helicity": {(g, h): z}, "colour": {(g, h, k): z}}}
    coherent                     max_v |sum_{g,h} delta|: complex modulus, all correlations kept
    componentwise                max_v |Re delta| and max_v |Im delta| separately (may come from different v)
    variant_outer_*_L1           max_v sum |delta| over graphs (g), graphs and helicities (gh), or also colours (ghk)
    variant_inner_*_L1           sum over the same cells of max_v |delta| (no cancellation, no common variant)
    """
    coherent = max(abs(r["total"]) for r in rows.values())
    arg = max(rows, key=lambda n: abs(rows[n]["total"]))
    re_name = max(rows, key=lambda n: abs(rows[n]["total"].real))
    im_name = max(rows, key=lambda n: abs(rows[n]["total"].imag))
    re = abs(rows[re_name]["total"].real)
    im = abs(rows[im_name]["total"].imag)
    graph_sum = {n: sum(abs(z) for z in r["graphs"].values()) for n, r in rows.items()}
    hel_sum = {n: sum(abs(z) for z in r["helicity"].values()) for n, r in rows.items()}
    graphs = next(iter(rows.values()))["graphs"]
    hel = next(iter(rows.values()))["helicity"]
    col = next(iter(rows.values())).get("colour")
    extra = {}
    if col is not None:
        col_sum = {n: sum(abs(z) for z in r["colour"].values()) for n, r in rows.items()}
        extra = {"variant_outer_ghk_L1": max(col_sum.values()),
                 "variant_inner_ghk_L1": sum(max(abs(r["colour"][k]) for r in rows.values()) for k in col)}
    return {
        "coherent_complex_max": coherent,
        "coherent_complex_argmax": arg,
        "componentwise_max_Re": re,
        "componentwise_max_Re_variant": re_name,
        "componentwise_max_Im": im,
        "componentwise_max_Im_variant": im_name,
        "componentwise_modulus": math.hypot(re, im),
        "variant_outer_g_L1": max(graph_sum.values()),
        "variant_inner_g_L1": sum(max(abs(r["graphs"][g]) for r in rows.values()) for g in graphs),
        "variant_outer_gh_L1": max(hel_sum.values()),
        "variant_outer_gh_L1_argmax": max(hel_sum, key=hel_sum.get),
        "variant_inner_gh_L1": sum(max(abs(r["helicity"][k]) for r in rows.values()) for k in hel),
        **extra,
    }


# --------------------------------------------------------------- the build
class Gate:
    def __init__(self):
        self.failures = []
        self.passed = 0

    def __call__(self, ok, label):
        if ok:
            self.passed += 1
        else:
            self.failures.append(label)
        return ok


def transport(a, L, last=5):
    """Exact (mu'^2/mu^2)^eps law: V_k(mu') = sum_j L^j/j! V_{k-j}(mu)."""
    return [sum(a[k - j] * L**j / math.factorial(j) for j in range(k + 1)) for k in range(last)]


def build(ev_doc, pub, digests, *, log_sign=-1.0, gram_override=None, conjugate_born=True, gate=None):
    g = gate if gate is not None else Gate()
    out = {}
    nat = variants(ev_doc, "native")["native"]
    refit_run = variants(ev_doc, "refits")
    ctrl_run = variants(ev_doc, "controls")
    gen = variants(ev_doc, "native_generation_order")["native"]
    inputs = pub["inputs"]["native"]
    hv = {e["event"]: e for e in pub["hv"]["events"]}
    hv_of = {"archived_500gev": hv["archived"], "authors_1tev": hv["authors"]}
    cdr = pub["cdr"]["events"]

    # ---- 0. constants, census, kinematics
    g(C_LIGHT == pub["hv"]["c_light"], "c = 1/(24 pi^2) equals the released c_light")
    census = {}
    for name, cls in ev_doc["graphs"]:
        census.setdefault(cls, []).append(name)
    g({k: len(v) for k, v in census.items()} == CLASS_SIZES and len(ev_doc["graphs"]) == 26, "26 graphs in seven classes")
    graph_names = [n for n, _ in ev_doc["graphs"]]
    g(sorted(graph_names) == sorted(r["graph"] for r in inputs["archived_500gev"]["graph_reports"]), "graph names equal the released graph reports")
    kin = {"archived_500gev": pub["kin_500"]["kinematics"], "authors_1tev": pub["kin_1tev"]["kinematics"]}
    L = {}
    for ev in EVENTS:
        mt = ev_doc["events"][ev]["top_mass"]
        g(mt == kin[ev]["top_mass"] == inputs[ev]["top_mass"], f"{ev} top mass equals the public kinematics")
        g(inputs[ev]["mu_squared"] == mt * mt or abs(inputs[ev]["mu_squared"] / (mt * mt) - 1) < 1e-15, f"{ev} native scale is m_t^2")
        L[ev] = log_sign * math.log(mt * mt)  # ln(mu'^2/mu^2) with mu'^2 = 1 GeV^2, mu^2 = m_t^2
    out["constants"] = {"c": C_LIGHT, "c_definition": "1/(24 pi^2) = (4/3) T_F/(16 pi^2)",
                        "log_mu2_1_over_mt2": L, "top_mass_GeV": {ev: ev_doc["events"][ev]["top_mass"] for ev in EVENTS}}
    out["census"] = {"graphs": len(graph_names), "classes": {k: sorted(v) for k, v in sorted(census.items())}}

    # every variant: same census, 16 helicities, configured as specified
    all_variants = [(r, v) for r in ev_doc["runs"] for v in ev_doc["runs"][r]["variants"]]
    for r, v in all_variants:
        for ev in EVENTS:
            e = v["events"][ev]
            for s in SCALES:
                g(len(e["all"][s]["V"]) == 5 and len(e["all"][s]["per_helicity"]) == 16, f"{r}/{v['name']}/{ev}/{s} all-graph shape")
            if "graphs" in e:
                g(sorted(e["graphs"]) == sorted(graph_names), f"{r}/{v['name']}/{ev} graph census")
                for gn, x in e["graphs"].items():
                    g(x["class"] == dict(ev_doc["graphs"])[gn], f"{r}/{v['name']}/{ev}/{gn} class label")
                    for s in SCALES:
                        g(len(x[s]["per_helicity_eps2"]) == 16 and len(x[s]["V"]) == 5, f"{r}/{v['name']}/{ev}/{gn}/{s} shape")
        resolved = v["resolved"]
        cfg = v["config"]
        expect = {"node_shift": cfg.get("node_shift", 0.0), "mu2_shift": cfg.get("mu2_shift", 0.0),
                  "node_scale": cfg.get("node_scale", 1.0), "dims": cfg.get("dims", [5, 6, 7]),
                  "eps_scale": cfg.get("eps_scale", 1.0), "sample_ulp_seed": cfg.get("sample_ulp_seed", 0)}
        text = ("HoldoutVariant { " + ", ".join(
            f"{k}: {json.dumps(x) if isinstance(x, list) else (repr(float(x)) if isinstance(x, float) else x)}"
            for k, x in expect.items()) + " }")
        g(resolved == text, f"{r}/{v['name']} resolved configuration")

    # ---- 1. native gate against the public releases
    gate = {}
    for ev in EVENTS:
        rows = {}
        for s in SCALES:
            rel = inputs[ev]["projections"][NATIVE_KEY[s]]
            mine = nat["events"][ev]["all"][s]
            row = {"V_bitwise_equal": mine["V"] == rel["2<B|.>_hv"], "abs_error_bitwise_equal": mine["abs_error"] == rel["abs_error"]}
            if s == "mu_mt":
                row["per_helicity_bitwise_equal"] = mine["per_helicity"] == rel["per_helicity_2<B|.>"]
            comp = mine["abs_error_components"]
            row["components_sum_vs_abs_error_max_rel"] = max(
                abs(comp["scalar"][k] + comp["projection_roundoff"][k] + comp["numerator_one_ulp"][k] - mine["abs_error"][k])
                / max(mine["abs_error"][k], 1e-300) for k in range(5))
            for tag in ("refits", "controls"):
                twin = variants(ev_doc, tag)["native"]["events"][ev]
                row[f"identical_in_{tag}_run"] = twin["all"][s] == mine
            for k, ok in row.items():
                if k.endswith("max_rel"):
                    g(ok < 1e-14, f"native {ev} {s} {k}")
                else:
                    g(ok, f"native {ev} {s} {k}")
            rows[s] = row
        block = {gn: {s: {"V": x[s]["V"], "per_helicity_eps2": x[s]["per_helicity_eps2"]} for s in SCALES}
                 for gn, x in nat["events"][ev]["graphs"].items()}
        digest = sha256(canonical(block).encode())
        for tag in ("refits", "controls"):
            same = variants(ev_doc, tag)["native"]["events"][ev]["graphs_sha256"] == digest
            g(same, f"native per-graph block identical in {tag} run {ev}")
            rows[f"per_graph_identical_in_{tag}_run"] = same
        cls_rel = {}
        for c in CLASS_SIZES:
            s_ = [sum(series(nat, ev, "mu_mt", gn)[k] for gn in census[c]) for k in range(5)]
            ref = [cz(x) for x in inputs[ev]["projections"][f"{c}:central"]["2<B|.>_hv"]]
            cls_rel[c] = max(abs(a - b) for a, b in zip(s_, ref)) / max(abs(z) for z in ref)
            g(cls_rel[c] < 1e-13, f"native {ev} class {c} sum vs released class projection")
        rows["per_graph_class_sums_vs_released_class_projection_max_rel"] = cls_rel
        for s in SCALES:
            tot = [sum(series(nat, ev, s, gn)[k] for gn in graph_names) for k in range(5)]
            allv = series(nat, ev, s)
            rel = abs(tot[4] - allv[4]) / abs(allv[4])
            g(rel < 1e-14, f"native {ev} {s} graph sum vs all eps^2")
            rows[f"graph_sum_vs_all_eps2_rel_{s}"] = rel
        # released HV positive cross uses c*V2 at the primary scale
        ps = PRIMARY[ev]
        v2 = series(nat, ev, ps)[4]
        h = hv_of[ev]
        cv2 = C_LIGHT * v2
        diff = abs(cv2 - cz(h["c_times_Born_heavy_eps2"]))
        rows["released_hv_cross"] = {"scale": ps, "V2_bitwise_equal_before_shift": pair(v2) == h["native_Born_heavy_eps2"], "c_times_V2_bitwise_equal": pair(cv2) == h["c_times_Born_heavy_eps2"],
                                     "c_times_V2_abs_difference": diff,
                                     "V2_radius_released": h["native_Born_heavy_eps2_conditional_radius"],
                                     "V2_radius_run": nat["events"][ev]["all"][ps]["abs_error"][4]}
        g(diff <= 1e-22, f"{ev} c*V2 equals the released HV cross value")
        g(abs(h["native_Born_heavy_eps2_conditional_radius"] / nat["events"][ev]["all"][ps]["abs_error"][4] - 1) < 1e-14,
          f"{ev} released V2 radius")
        # F1: the released cross was evaluated at the light packet's printed mu^2. At 1 TeV this differs from the
        # native m_t^2 by two parts in 1e15; the exact (mu'^2/mu^2)^eps shift, summed left to right as in
        # positive_cross.py, reproduces the released V2 and its radius bit for bit.
        ref_mu2 = 1.0 if ps == "mu2_1" else inputs[ev]["mu_squared"]
        ell = math.log(kin[ev]["mu_squared"] / ref_mu2)
        row = inputs[ev]["projections"][NATIVE_KEY[ps]]
        vals = {k: cz(z) for k, z in zip(range(-2, 3), row["2<B|.>_hv"])}
        rads = dict(zip(range(-2, 3), row["abs_error"]))

        def shifted(series_, el, power=2):
            acc = 0
            for k, val in series_.items():
                if k <= power:
                    acc = acc + val * el ** (power - k) / math.factorial(power - k)
            return acc

        v2s, r2s = shifted(vals, ell), shifted(rads, abs(ell))
        rows["released_hv_cross"].update({
            "light_packet_mu_squared": kin[ev]["mu_squared"], "native_mu_squared": ref_mu2, "ell": ell,
            "V2_after_ell_shift_bitwise_equal": pair(v2s) == h["native_Born_heavy_eps2"],
            "radius_after_ell_shift_bitwise_equal": r2s == h["native_Born_heavy_eps2_conditional_radius"],
            "c_times_V2_after_ell_shift_bitwise_equal": pair(C_LIGHT * v2s) == h["c_times_Born_heavy_eps2"],
            "cause": "exact scale shift ell = ln(mu_light^2/mu_native^2); not a summation-order difference"})
        for k in ("V2_after_ell_shift_bitwise_equal", "radius_after_ell_shift_bitwise_equal", "c_times_V2_after_ell_shift_bitwise_equal"):
            g(rows["released_hv_cross"][k], f"{ev} F1 {k}")
        # generation-order run: V2 identical, only lower orders and radii move
        gv = gen["events"][ev]["all"]
        rows["generation_order"] = {s: {
            "V2_bitwise_equal": gv[s]["V"][4] == nat["events"][ev]["all"][s]["V"][4],
            "max_abs_delta_V_any_order": max(abs(a - b) for a, b in zip(series(gen, ev, s), series(nat, ev, s))),
            "abs_delta_V2_radius": abs(gv[s]["abs_error"][4] - nat["events"][ev]["all"][s]["abs_error"][4])} for s in SCALES}
        for s in SCALES:
            g(rows["generation_order"][s]["V2_bitwise_equal"], f"{ev} {s} V2 independent of graph addition order")
        gate[ev] = rows
    out["native_gate"] = gate

    # ---- 2. colour, helicity and spin-dimension directions
    gram, gram_imag = colour_gram()
    if gram_override is not None:
        gram = gram_override
    g(gram_imag < 1e-13, "colour Gram is real")
    directions = {"colour_gram_from_gell_mann": gram}
    g(max(abs(gram[i][j] - EXACT_GRAM[i][j]) for i in range(3) for j in range(3)) < 1e-13, "Gell-Mann Gram equals the exact SU(3) Gram")
    trees_of = {}
    for ev in EVENTS:
        born = ev_doc["events"][ev]["born_helicity_amplitudes"]
        trees = [[cz(b["amplitudes"][0]), cz(b["amplitudes"][1]), 0j] for b in born]
        if not conjugate_born:
            trees = [[z.conjugate() for z in t] for t in trees]
        trees_of[ev] = trees
        bsum = sum(colour_inner(t, gram, t).real for t in trees)
        d = {"born_spin_colour_sum_rel": abs(bsum / ev_doc["events"][ev]["born_spin_colour_sum"] - 1),
             "born_zero_helicities": [b["helicities"] for b, t in zip(born, trees) if all(z == 0 for z in t)]}
        g(d["born_spin_colour_sum_rel"] < 1e-13, f"{ev} Born spin-colour sum from the Gell-Mann Gram")
        g(not d["born_zero_helicities"], f"{ev} every helicity has a nonzero Born")
        worst = 0.0
        hel_sum = 0.0
        singlet_graph = {}
        for gn, x in nat["events"][ev]["graphs"].items():
            for s in SCALES:
                ph = x[s]["per_helicity_eps2"]
                for h in range(16):
                    col = [cz(c) for c in x[s]["colour_eps2"][h]]
                    v = 2 * colour_inner(trees[h], gram, col)
                    worst = max(worst, abs(v - cz(ph[h])) / max(abs(cz(ph[h])), 1e-300))
                    singlet_graph[gn] = max(singlet_graph.get(gn, 0.0), abs(col[2]))
                tot = sum(cz(z) for z in ph)
                hel_sum = max(hel_sum, abs(tot - series(nat, ev, s, gn)[4]) / abs(series(nat, ev, s, gn)[4]))
        d["per_graph_helicity_eps2_from_colour_max_rel"] = worst
        d["per_graph_helicity_sum_vs_graph_V2_max_rel"] = hel_sum
        g(worst < 1e-12, f"{ev} per-helicity V2 rebuilt from colour amplitudes and Born")
        g(hel_sum < 1e-12, f"{ev} helicity sums equal graph V2")
        # F5: the singlet delta^ab component is nonzero only on individual box and open-H graphs and cancels
        # (Furry pairs) in every class sum and in the 26-graph sum, so it does not enter V2.
        by_class, class_sum, all_sum, share = {}, {}, 0.0, 0.0
        for c in CLASS_SIZES:
            by_class[c] = max(singlet_graph[gn] for gn in census[c])
            m = 0.0
            for s in SCALES:
                for h in range(16):
                    z = sum(cz(nat["events"][ev]["graphs"][gn][s]["colour_eps2"][h][2]) for gn in census[c])
                    m = max(m, abs(z))
            class_sum[c] = m
        for s in SCALES:
            contrib = 0j
            for h in range(16):
                z = sum(cz(nat["events"][ev]["graphs"][gn][s]["colour_eps2"][h][2]) for gn in graph_names)
                all_sum = max(all_sum, abs(z))
                contrib += 2 * sum(trees[h][i].conjugate() * gram[i][2] for i in range(3)) * z
            share = max(share, abs(contrib) / abs(series(nat, ev, s)[4]))
        d["singlet_colour"] = {
            "max_abs_per_graph_by_class": by_class,
            "max_abs_class_sum_by_class": class_sum,
            "max_abs_26_graph_sum": all_sum,
            "V2_share_of_26_graph_singlet": share,
            "statement": "nonzero only on individual box and open-H graphs; cancels in every class and in the total (F5)",
        }
        g(all(by_class[c] == 0.0 for c in CLASS_SIZES if c not in ("box", "open_H")), f"{ev} singlet exactly zero outside box/open-H graphs")
        g(min(by_class["box"], by_class["open_H"]) > 1e-6, f"{ev} singlet nonzero on individual box and open-H graphs")
        g(max(class_sum.values()) < 1e-12 * max(by_class.values()), f"{ev} singlet cancels in every class sum")
        g(share < 1e-14, f"{ev} singlet does not enter the 26-graph V2")
        # per-class shares at both scales
        shares = {}
        for s in SCALES:
            tot = series(nat, ev, s)[4]
            shares[s] = {c: {"V2": pair(sum(series(nat, ev, s, gn)[4] for gn in census[c])),
                             "abs_over_total": abs(sum(series(nat, ev, s, gn)[4] for gn in census[c])) / abs(tot)}
                         for c in CLASS_SIZES}
        d["per_class_V2"] = shares
        d["max_abs_graph_V_eps-2_eps-1"] = max(abs(z) for gn in graph_names for s in SCALES for z in series(nat, ev, s, gn)[:2])
        # spin-dimension coefficient: removed by eps_direction_zeroed
        zer = ctrl_run["eps_direction_zeroed"]
        base = ctrl_run["native"]
        spin = {}
        for s in SCALES:
            v = series(base, ev, s)
            z = series(zer, ev, s)
            spin[s] = {"V2_from_spin_dimension_coefficient": pair(v[4] - z[4]),
                       "spin_dimension_share_abs": abs(v[4] - z[4]) / abs(v[4]),
                       "V1_spin_dimension_part": pair(v[3] - z[3]), "V0_spin_dimension_part": pair(v[2] - z[2])}
            g(spin[s]["spin_dimension_share_abs"] < 1e-14, f"{ev} {s} spin-dimension coefficient does not enter V2")
        d["spin_dimension_direction"] = spin
        directions[ev] = d
    out["directions"] = directions

    # ---- 3. scale transport of every projection
    trans = {}
    for ev in EVENTS:
        tol = inputs[ev]["projections"][NATIVE_KEY["mu2_1"]]["abs_error"][4]
        a = series(nat, ev, "mu_mt")
        b = series(nat, ev, "mu2_1")
        t = {"tolerance_released_V2_radius_mu2_1": tol, "L": L[ev],
             "native_terms": {"V2": pair(a[4]), "L_V1": pair(L[ev] * a[3]), "L2_over_2_V0": pair(L[ev] ** 2 / 2 * a[2]),
                              "V2_mu2_1": pair(b[4])}}
        worst_all = worst_graph = 0.0
        for r, v in all_variants:
            e = v["events"][ev]
            pa, pb = series(v, ev, "mu_mt"), series(v, ev, "mu2_1")
            worst_all = max(worst_all, max(abs(x - y) for x, y in zip(transport(pa, L[ev]), pb)))
            for gn in e.get("graphs", {}):
                ga, gb = series(v, ev, "mu_mt", gn), series(v, ev, "mu2_1", gn)
                worst_graph = max(worst_graph, max(abs(x - y) for x, y in zip(transport(ga, L[ev]), gb)))
        t["max_abs_residual_all_variants_all_graph"] = worst_all
        t["max_abs_residual_all_variants_per_graph"] = worst_graph
        g(worst_all <= 1e-3 * tol, f"{ev} all-graph scale law, every variant")
        g(worst_graph <= 1e-3 * tol, f"{ev} per-graph scale law, every variant")
        t["rejections"] = {
            "V1_used_as_V2": abs(a[3] + L[ev] * a[2] + L[ev] ** 2 / 2 * a[1] - b[4]) > tol,
            "mu_mt_value_quoted_at_mu2_1": abs(a[4] - b[4]) > tol,
            "log_sign_flipped": abs(transport(a, -L[ev])[4] - b[4]) > tol,
            "log_of_mt_not_mt2": abs(transport(a, L[ev] / 2)[4] - b[4]) > tol,
        }
        for k, ok in t["rejections"].items():
            g(ok, f"{ev} scale-law control {k}")
        trans[ev] = t
    out["scale_transport"] = trans

    # ---- 4. refit and one-ulp propagation
    radii = {}
    for ev in EVENTS:
        h = hv_of[ev]
        c = cdr[ev]["radii"]
        radii[ev] = {
            "primary_scale": PRIMARY[ev],
            "hv_X_uv_eps1": h["conditional_absolute_sum"]["renormalized"],
            "hv_X_bare_eps1": h["conditional_absolute_sum"]["bare_and_hard"],
            "hv_c_V2_component": h["conditional_absolute_by_source"]["renormalized"]["native_Born_heavy_eps2"],
            "hv_lower_order_holdout_model_component": h["conditional_absolute_by_source"]["bare_and_hard"]["holdout_model"],
            "cdr_X_uv_eps1": c["cdr_uv_conditional"],
            "cdr_X_bare_eps1": c["cdr_bare_hard_conditional"],
            "cdr_shift_uv_own_radius": c["shift_uv_total"],
        }
        g(c["hv_uv_from_parent"] == radii[ev]["hv_X_uv_eps1"], f"{ev} CDR release inherits the HV UV radius")
        g(c["primary_scale"] == PRIMARY[ev], f"{ev} CDR primary scale")
        g(c["auxiliary_scale"]["cdr_radius"] is None, f"{ev} no CDR radius at the auxiliary scale")
    out["published_radii_GeV_minus2"] = radii

    STAT_KEYS = ("coherent_complex_max", "componentwise_modulus", "variant_outer_gh_L1", "variant_inner_gh_L1",
                 "variant_outer_ghk_L1", "variant_inner_ghk_L1")

    def propagate(group, reference, label, v2_offset=0.0):
        """Refit shifts of c*V2. v2_offset is added to every all-graph V2 (common-mode control)."""
        res = {}
        for ev in EVENTS:
            res[ev] = {}
            weights = [[sum(trees_of[ev][hh][i].conjugate() * gram[i][k] for i in range(3)) for k in range(3)]
                       for hh in range(16)]
            for s in SCALES:
                nv = series(reference, ev, s)
                nv[4] += v2_offset
                ref = reference["events"][ev]
                rows, per_variant = {}, {}
                colour_closure = 0.0
                hel_scale = C_LIGHT * max(abs(cz(z)) for gn in graph_names
                                          for z in nat["events"][ev]["graphs"][gn][s]["per_helicity_eps2"])
                for name in group:
                    v = (refit_run if label == "refits" else ctrl_run)[name]
                    vv = series(v, ev, s)
                    vv[4] += v2_offset
                    vg, ng = v["events"][ev]["graphs"], nat["events"][ev]["graphs"]
                    graphs = {gn: C_LIGHT * (series(v, ev, s, gn)[4] - series(nat, ev, s, gn)[4]) for gn in graph_names}
                    helicity = {(gn, hh): C_LIGHT * (cz(vg[gn][s]["per_helicity_eps2"][hh]) - cz(ng[gn][s]["per_helicity_eps2"][hh]))
                                for gn in graph_names for hh in range(16)}
                    colour = {}
                    for gn in graph_names:
                        for hh in range(16):
                            a_v, a_n = vg[gn][s]["colour_eps2"][hh], ng[gn][s]["colour_eps2"][hh]
                            cells = [C_LIGHT * 2 * weights[hh][k] * (cz(a_v[k]) - cz(a_n[k])) for k in range(3)]
                            for k in range(3):
                                colour[(gn, hh, k)] = cells[k]
                            colour_closure = max(colour_closure, abs(sum(cells) - helicity[(gn, hh)]))
                    total = C_LIGHT * (vv[4] - nv[4])
                    rows[name] = {"total": total, "graphs": graphs, "helicity": helicity, "colour": colour}
                    dV = [x - y for x, y in zip(vv, nv)]
                    per_class = {cl: pair(sum(graphs[gn] for gn in census[cl])) for cl in CLASS_SIZES}
                    per_variant[name] = {
                        "delta_V_all_orders": [pair(z) for z in dV],
                        "delta_cV2": pair(total),
                        "abs_delta_cV2": abs(total),
                        "variant_cV2": pair(C_LIGHT * vv[4]),
                        "delta_cV2_by_class": per_class,
                        "sum_abs_over_graphs": sum(abs(z) for z in graphs.values()),
                        "sum_abs_over_graphs_helicities": sum(abs(z) for z in helicity.values()),
                        "sum_abs_over_graphs_helicities_colours": sum(abs(z) for z in colour.values()),
                        "graph_sum_vs_total_abs": abs(sum(graphs.values()) - total),
                    }
                    if s == "mu2_1":
                        # c dV2(mu^2=1) = sum_j c L^j/j! dV_{2-j}(mu=m_t): which Laurent order of the refit change dominates
                        a = [x - y for x, y in zip(series(v, ev, "mu_mt"), series(reference, ev, "mu_mt"))]
                        terms = {f"c_L^{j}/{j}!_dV[eps^{2 - j}]_mu_mt": C_LIGHT * L[ev] ** j / math.factorial(j) * a[4 - j]
                                 for j in range(5)}
                        per_variant[name]["transport_terms_c_delta"] = {k: pair(z) for k, z in terms.items()}
                        per_variant[name]["transport_terms_sum_minus_total_abs"] = abs(sum(terms.values()) - total)
                        per_variant[name]["dominant_transport_term"] = max(terms, key=lambda k: abs(terms[k]))
                        g(per_variant[name]["transport_terms_sum_minus_total_abs"] <= 1e-3 * C_LIGHT * trans[ev]["tolerance_released_V2_radius_mu2_1"],
                          f"{label} {name} {ev} transported shift terms sum to the mu^2=1 shift")
                    g(per_variant[name]["graph_sum_vs_total_abs"] <= 1e-6 * max(abs(total), 1e-300) + 64 * 2**-52 * C_LIGHT * abs(nv[4]),
                      f"{label} {name} {ev} {s} graph shifts sum to the total")
                    if label == "refits":
                        g(vv != nv, f"{name} {ev} {s} differs from native")
                stats = shift_statistics(rows)
                g(colour_closure <= 1e-13 * hel_scale,
                  f"{label} {ev} {s} colour cells sum to the per-helicity shift")
                comp = ref["all"][s]["abs_error_components"]
                existing = {k: C_LIGHT * comp[k][4] for k in comp}
                existing["total"] = C_LIGHT * ref["all"][s]["abs_error"][4]
                summary = dict(stats)
                summary["colour_cell_closure_max_abs"] = colour_closure
                summary["colour_cell_closure_over_max_c_per_helicity_V2"] = colour_closure / hel_scale
                summary["native_V2"] = pair(nv[4])
                summary["native_cV2"] = pair(C_LIGHT * nv[4])
                summary["existing_native_V2_radius_times_c"] = existing
                ratios = {}
                for key in STAT_KEYS:
                    ratios[f"{key}_over_c_native_V2_radius"] = stats[key] / existing["total"]
                    ratios[f"{key}_over_c_numerator_one_ulp_component"] = stats[key] / existing["numerator_one_ulp"]
                if s == PRIMARY[ev]:
                    r = radii[ev]
                    for rk in ("hv_X_uv_eps1", "cdr_X_uv_eps1", "hv_c_V2_component"):
                        for key in STAT_KEYS:
                            ratios[f"{key}_over_{rk}"] = stats[key] / r[rk]
                    summary["published_X_uv_radius_exists"] = True
                else:
                    summary["published_X_uv_radius_exists"] = False
                summary["ratios"] = ratios
                res[ev][s] = {"variants": per_variant, "summary": summary}
        return res

    nat_ref = refit_run["native"]
    out["statistic_definitions"] = {
        "cells": "delta_{g,h,k}(v) = c * 2 sum_i conj(B_{h,i}) G_{ik} (a_{g,h,k}(v) - a_{g,h,k}(native)); sum_k = delta_{g,h}; sum_{g,h} = delta",
        "coherent_complex_max": "max_v |delta(v)|: the signed refit, all correlations kept",
        "componentwise_max_Re/Im": "max_v |Re delta| and max_v |Im delta| separately (may come from different variants)",
        "variant_outer_*_L1": "max_v sum_cells |delta_cell(v)|  (cells = g, gh or ghk)",
        "variant_inner_*_L1": "sum_cells max_v |delta_cell(v)|  (no common variant, no cancellation)",
        "ordering": "coherent <= outer_g <= outer_gh <= outer_ghk; outer_X <= inner_X; inner_g <= inner_gh <= inner_ghk",
    }
    out["refit_propagation"] = propagate(REFITS, nat_ref, "refits")
    out["one_ulp_training_noise"] = propagate(ULP, ctrl_run["native"], "controls")
    for ev in EVENTS:
        for s in SCALES:
            sm = out["refit_propagation"][ev][s]["summary"]
            g(sm["coherent_complex_max"] <= sm["componentwise_modulus"], f"{ev} {s} coherent <= componentwise modulus")
            g(sm["coherent_complex_max"] <= sm["variant_outer_g_L1"] <= sm["variant_outer_gh_L1"] <= sm["variant_outer_ghk_L1"],
              f"{ev} {s} coherent <= outer g <= outer gh <= outer ghk")
            g(sm["variant_inner_g_L1"] <= sm["variant_inner_gh_L1"] <= sm["variant_inner_ghk_L1"], f"{ev} {s} inner g <= gh <= ghk")
            for cell in ("g", "gh", "ghk"):
                g(sm[f"variant_outer_{cell}_L1"] <= sm[f"variant_inner_{cell}_L1"], f"{ev} {s} outer {cell} <= inner {cell}")
            g(sm["coherent_complex_max"] < sm["existing_native_V2_radius_times_c"]["numerator_one_ulp"],
              f"{ev} {s} refit shift inside the one-ulp numerator component")
    rows_flat = [(ev, s, out["refit_propagation"][ev][s]["summary"]) for ev in EVENTS for s in SCALES]
    peak = max(rows_flat, key=lambda x: x[2]["coherent_complex_max"])
    env = max(rows_flat, key=lambda x: x[2]["variant_inner_ghk_L1"])
    out["global_extremes"] = {
        "peak_coherent_refit": {"event": peak[0], "scale": peak[1], "variant": peak[2]["coherent_complex_argmax"],
                                "abs_delta_cV2": peak[2]["coherent_complex_max"]},
        "strongest_all_colour_envelope": {"event": env[0], "scale": env[1], "statistic": "variant_inner_ghk_L1",
                                          "value": env[2]["variant_inner_ghk_L1"]},
    }

    # ---- 4b. common-mode blindness: an error shared by every fit cancels in the refit subtraction
    cm = {}
    blind = propagate(REFITS, nat_ref, "refits", v2_offset=COMMON_MODE_V2)
    for ev in EVENTS:
        cm[ev] = {}
        for s in SCALES:
            a, b = out["refit_propagation"][ev][s]["summary"], blind[ev][s]["summary"]
            dif = abs(a["coherent_complex_max"] - b["coherent_complex_max"])
            cm[ev][s] = {"injected_c_delta_V2": C_LIGHT * COMMON_MODE_V2,
                         "coherent_with_injection": b["coherent_complex_max"],
                         "coherent_change_abs": dif}
            g(dif <= 16 * 2**-52 * C_LIGHT * (abs(cz(a["native_V2"])) + COMMON_MODE_V2), f"{ev} {s} refit statistic blind to a common V2 offset")
    out["common_mode_control"] = {"injected_V2_GeV_minus2": COMMON_MODE_V2, "rows": cm,
                                  "statement": "a shift common to the native fit and every refit (shared integrand, masters, "
                                               "scalar data) is invisible to refit subtraction; only an independent anchor sees it"}

    # ---- 4c. public independent anchor (40f257e CDR producer steps 2 and 3, HV parts)
    anchor = {}
    for ev in EVENTS:
        anchor[ev] = {}
        for s in SCALES:
            cls = {}
            for c in CLASS_SIZES:
                mine = sum(series(nat, ev, s, gn)[4] for gn in census[c])
                src = pub["cdr_step3"][ev]["N160"][s] if c == "box" else pub["cdr_step2"][ev]["classes"][s][c]
                cls[c] = {"anchor_cV2": pair(C_LIGHT * cz(src["V_hv"][2])), "native_cV2": pair(C_LIGHT * mine),
                          "abs_difference_cV2": C_LIGHT * abs(cz(src["V_hv"][2]) - mine)}
            tot_anchor = C_LIGHT * sum(cz(cls[c]["anchor_cV2"]) / C_LIGHT for c in CLASS_SIZES)
            tot_native = C_LIGHT * series(nat, ev, s)[4]
            rad = C_LIGHT * nat["events"][ev]["all"][s]["abs_error"][4]
            diff = abs(tot_anchor - tot_native)
            inj = abs(tot_anchor - tot_native - C_LIGHT * COMMON_MODE_V2)
            tol = 0.05 * rad
            anchor[ev][s] = {"by_class": cls, "total_abs_difference_cV2": diff, "c_native_V2_radius": rad,
                             "difference_over_c_native_V2_radius": diff / rad, "gate_tolerance": tol,
                             "difference_over_coherent_refit": diff / out["refit_propagation"][ev][s]["summary"]["coherent_complex_max"],
                             "common_mode_injection_detected": inj > tol}
            g(diff <= tol, f"{ev} {s} native V2 agrees with the public 40f257e anchor within 5% of its radius")
    out["public_anchor_40f257e"] = {
        "source": {"nonbox": PUBLIC["cdr_step2"], "box": PUBLIC["cdr_step3"] + " (N160)"}, "rows": anchor,
        "statement": "an independent quadrature of the same HV integrand; it bounds common-mode error only to its own precision. "
                     "The private six-box anchor used by the producer and reviewer is not shipped and not used here."}

    # ---- 5. fit self-consistency and numerator-space holdouts
    fits = {}
    for name in REFITS + ULP:
        v = refit_run.get(name) or ctrl_run[name]
        dims = v["config"].get("dims", [5, 6, 7])
        fits[name] = {"dims": dims}
        for ev in EVENTS:
            gr = v["events"][ev]["graphs"]
            cv = {gn: x["coefficients_vs_native"] for gn, x in gr.items()}
            zero = sorted(gn for gn, c in cv.items() if c["scale_epsilon"] == 0.0)
            fits[name][ev] = {
                "max_scale_at_four": max(c["scale_at_four"] for c in cv.values()),
                "max_builtin_holdout_scaled_error": max(x["builtin_holdout_scaled_error"] for x in gr.values()),
                "max_coefficient_rel_change_at_four": max(c["rel_at_four"] for c in cv.values()),
                "max_abs_epsilon_coefficient_variant": max(c["max_abs_epsilon"] for c in cv.values()),
                "max_abs_epsilon_over_own_scale_at_four": max(c["max_abs_epsilon"] / c["scale_at_four"] for c in cv.values()),
                "max_abs_change_at_four_over_own_scale_at_four": max(c["max_abs_at_four"] / c["scale_at_four"] for c in cv.values()),
                "graphs_with_native_scale_epsilon_zero": len(zero),
                "rel_epsilon": "raw field kept in evidence; divides by max(scale_epsilon, MIN_POSITIVE) and is meaningless where "
                               "scale_epsilon = 0 (F2); not used",
                "target_keys_only_in_one_fit": sum(c["keys_only_native"] + c["keys_only_variant"] for c in cv.values()),
                "builtin_cartesian_check": {
                    "fit_dimensions": dims[:2], "intended_holdout_dimension": dims[2],
                    "dimension_actually_evaluated": rust_cartesian_dimension(dims[0], dims[1]),
                    "valid_as_holdout": rust_cartesian_dimension(dims[0], dims[1]) == dims[2],
                    "max_raw_error": max(x["builtin_holdout_cartesian_error"] for x in gr.values()),
                    "used_in_conclusions": False},
            }
            f = fits[name][ev]
            g(f["target_keys_only_in_one_fit"] == 0, f"{name} {ev} same monomial targets as native")
            g(zero == sorted(gn for gn in graph_names if gn not in census["open_H"]), f"{name} {ev} F2 scale_epsilon zero exactly on the 20 closed-H graphs")
            g(f["max_abs_epsilon_over_own_scale_at_four"] < 1e-9, f"{name} {ev} spin-dimension coefficient at fit roundoff")
            # F3: an affine synthetic N(D) = A + (D-4) B with B != 0 separates the correct interpolation from 2 hi - lo
            A, B = 1.25 + 0.5j, -0.75 + 0.125j
            n_at = (lambda d: A + (d - 4) * B)
            exact = spin_dimension_value(n_at(dims[0]), n_at(dims[1]), dims[0], dims[1], dims[2])
            cart = 2 * n_at(dims[1]) - n_at(dims[0])
            g(abs(exact - n_at(dims[2])) < 1e-14, f"{name} {ev} F3 interpolation exact on a non-constant N(D)")
            g((abs(cart - n_at(dims[2])) < 1e-14) == f["builtin_cartesian_check"]["valid_as_holdout"],
              f"{name} {ev} F3 synthetic N(D) detects the 2 hi - lo check where it is not a holdout")
    out["fit_consistency"] = fits
    held = {}
    fixed = {e["event"]: e for e in pub["fixed_events"]["events"]}
    for ev, tag in (("archived_500gev", "archived"), ("authors_1tev", "authors")):
        parents = {p["class"]: p["holdout"] for p in fixed[tag]["gg"]["sewing_inputs"]["parents"]}
        rel = {r["graph"]: r["numerator_holdout_scaled_error"] for r in inputs[ev]["graph_reports"]}
        mine = {gn: x["builtin_holdout_scaled_error"] for gn, x in nat["events"][ev]["graphs"].items()}
        worst, points, dims = {}, 0, set()
        for name in ("native",):
            for gn, x in nat["events"][ev]["graphs"].items():
                for D, row in x["numerator_holdouts"].items():
                    points += row["points"]
                    dims.add(int(D))
                    g(row["errors"] == 0, f"{ev} {gn} D={D} holdout evaluated")
                    p = PARENT.get(x["class"], x["class"])
                    worst[p] = max(worst.get(p, 0.0), row["max_scaled_error"])
        held[ev] = {
            "builtin_D7_equals_released_graph_reports": mine == rel,
            "native_offtraining_points": points,
            "native_offtraining_dimensions": sorted(dims),
            "native_offtraining_worst_scaled_error_by_parent": dict(sorted(worst.items())),
            "public_six_parent_worst_target_residual": {k: parents[k]["worst_target_residual"] for k in sorted(parents)},
        }
        g(held[ev]["builtin_D7_equals_released_graph_reports"], f"{ev} built-in D=7 holdouts equal the released graph reports")
        g(max(worst.values()) < 1e-11, f"{ev} off-training numerator residuals at roundoff")
    out["numerator_space_holdouts"] = held

    # ---- 6. costs
    out["costs_seconds"] = {r: {"run_total": ev_doc["runs"][r]["total_seconds"],
                                "per_variant": {v["name"]: v["seconds"] for v in ev_doc["runs"][r]["variants"]}}
                            for r in ev_doc["runs"]}

    # ---- 7. consequences (derived, not a new radius)
    cons = {}
    for ev in EVENTS:
        r = radii[ev]
        p = out["refit_propagation"][ev]
        prim = p[PRIMARY[ev]]["summary"]
        aux_scale = [s for s in SCALES if s != PRIMARY[ev]][0]
        aux = p[aux_scale]["summary"]
        strongest = prim["variant_inner_ghk_L1"]
        cons[ev] = {
            "primary_scale": PRIMARY[ev],
            "uv_primary": {
                "hv_radius_published": r["hv_X_uv_eps1"],
                "cdr_radius_published": r["cdr_X_uv_eps1"],
                "measured": {k: prim[k] for k in STAT_KEYS},
                "ratio_to_hv_radius": {k: prim["ratios"][f"{k}_over_hv_X_uv_eps1"] for k in STAT_KEYS},
                "ratio_to_cdr_radius": {k: prim["ratios"][f"{k}_over_cdr_X_uv_eps1"] for k in STAT_KEYS},
                "ratio_to_hv_c_V2_component": {k: prim["ratios"][f"{k}_over_hv_c_V2_component"] for k in STAT_KEYS},
                "hv_radius_plus_strongest_envelope_for_illustration": r["hv_X_uv_eps1"] + strongest,
                "published_radius_changes_at_3_significant_digits": f"{r['hv_X_uv_eps1']:.2e}" != f"{r['hv_X_uv_eps1'] + strongest:.2e}",
                "cdr_radius_changes_at_3_significant_digits": f"{r['cdr_X_uv_eps1']:.2e}" != f"{r['cdr_X_uv_eps1'] + strongest:.2e}",
                "constrained": "the eps^2 numerator-refit (training-site, node, scale, D-pair) part of c V2 only",
                "unconstrained_components": {
                    "lower_order_holdout_model (bare, from the light-heavy contraction)": r["hv_lower_order_holdout_model_component"],
                    "c * scalar (masters) part of V2 radius": prim["existing_native_V2_radius_times_c"]["scalar"],
                    "common-mode error shared by every fit": "invisible to refits (common_mode_control); public anchor only to its precision"},
                "limits": ["shared integrand: all fits use the same native integrand, masters and scalar data",
                           "finite sample: six refits and three one-ulp seeds; a maximum over a finite set is not a bound"],
                "conclusion": "measured primary HV and CDR UV radii are kept unchanged",
            },
            "bare_and_minimal_hard": "c V2 does not enter X_bare[1] = X_hard[1]; those radii are insensitive to V2 and not constrained here",
            "cdr_shift_itself": "W0 Delta C1 + c Delta V2 come from separate routes not varied here; its own radius "
                                f"({r['cdr_shift_uv_own_radius']:.4g}) stays as released; this diagnostic concerns the inherited HV c V2 part",
            "auxiliary_scale": {
                "scale": aux_scale,
                "published_X_uv_radius": None,
                "measured": {k: aux[k] for k in STAT_KEYS},
                "c_native_V2_radius_at_this_scale": aux["existing_native_V2_radius_times_c"]["total"],
                "ratio_to_c_native_V2_radius": {k: aux["ratios"][f"{k}_over_c_native_V2_radius"] for k in STAT_KEYS},
                "statement": "constrains only the eps^2 numerator-refit part of the c V2 term at this scale; no complete X_UV[1] "
                             "radius exists there and none is formed",
            },
        }
        g(not cons[ev]["uv_primary"]["published_radius_changes_at_3_significant_digits"], f"{ev} no change to the printed HV UV radius")
        g(not cons[ev]["uv_primary"]["cdr_radius_changes_at_3_significant_digits"], f"{ev} no change to the printed CDR UV radius")
    out["consequences"] = cons
    out["review_resolution"] = {
        "review_sha256": "b1e2716fccd1e8d89226659c93dbfcc57e313dccb61e29aee644a2c8eea7fc65",
        "verdict": "PASS_WITH_MINOR_QUALIFICATIONS",
        "F1": "native_gate.<event>.released_hv_cross: exact ell shift reproduces the released V2, c V2 and radius bit for bit",
        "F2": "fit_consistency.<variant>.<event>: scale_epsilon = 0 on the 20 closed-H graphs; normalised by scale_at_four; raw rel_epsilon kept, unused",
        "F3": "fit_consistency.<variant>.<event>.builtin_cartesian_check: evaluated dimension, validity, synthetic affine N(D) gate; not used",
        "F4": "statistic_definitions; refit_propagation summaries carry coherent, componentwise, variant-outer and variant-inner g/gh/ghk",
        "F5": "directions.<event>.singlet_colour: nonzero only per box/open-H graph, cancels in every class and the total",
    }
    out["public_inputs_sha256"] = digests
    return out, g


def public_digest_gate(digests, g):
    for key, rel in PUBLIC.items():
        want = PUBLIC_SHA256[key]
        if want is not None:
            g(digests[rel] == want, f"public input {rel} digest")


# --------------------------------------------------------- corruption controls
def mutations(ev_doc):
    """Each returns (label, mutated evidence, build kwargs)."""
    def m(f):
        d = copy.deepcopy(ev_doc)
        f(d)
        return d

    def var(d, run, name):
        return next(v for v in d["runs"][run]["variants"] if v["name"] == name)

    def ulp(x):
        return math.nextafter(x, math.inf)

    a, t = "archived_500gev", "authors_1tev"
    yield "one-ulp flip native V2 Re (500, mu2=1)", m(lambda d: var(d, "native", "native")["events"][a]["all"]["mu2_1"]["V"][4].__setitem__(0, ulp(var(d, "native", "native")["events"][a]["all"]["mu2_1"]["V"][4][0]))), {}
    yield "one-ulp flip native V2 Im (1 TeV, mu=mt)", m(lambda d: var(d, "native", "native")["events"][t]["all"]["mu_mt"]["V"][4].__setitem__(1, ulp(var(d, "native", "native")["events"][t]["all"]["mu_mt"]["V"][4][1]))), {}
    yield "native V2 radius one ulp larger", m(lambda d: var(d, "native", "native")["events"][a]["all"]["mu2_1"]["abs_error"].__setitem__(4, ulp(var(d, "native", "native")["events"][a]["all"]["mu2_1"]["abs_error"][4]))), {}

    def swap_scales(d):
        e = var(d, "refits", "dims79_shift_a")["events"][a]
        e["all"]["mu_mt"], e["all"]["mu2_1"] = e["all"]["mu2_1"], e["all"]["mu_mt"]
    yield "scale labels swapped in a refit", m(swap_scales), {}

    def v1_as_v2(d):
        x = var(d, "refits", "shift_a")["events"][t]["graphs"]["D104"]["mu_mt"]["V"]
        x[4] = list(x[3])
    yield "eps^1 used as eps^2 in a refit graph", m(v1_as_v2), {}
    yield "log sign flipped", ev_doc, {"log_sign": 1.0}

    def drop_graph(d):
        del var(d, "refits", "shift_b_scale075")["events"][a]["graphs"]["D135"]
    yield "graph omitted from a refit", m(drop_graph), {}

    def drop_hel(d):
        var(d, "controls", "sample_ulp_seed2")["events"][t]["graphs"]["D049"]["mu2_1"]["per_helicity_eps2"].pop()
    yield "helicity omitted", m(drop_hel), {}

    def flip_hel(d):
        x = var(d, "native", "native")["events"][a]["graphs"]["D107"]["mu2_1"]["per_helicity_eps2"][3]
        x[0], x[1] = -x[0], -x[1]
    yield "sign of one native helicity V2 flipped", m(flip_hel), {}

    def relabel(d):
        d["graphs"] = [[n, "box" if n == "D114" else c] for n, c in d["graphs"]]
    yield "graph moved to another class", m(relabel), {}

    def native_copy(d):
        r = var(d, "refits", "scale05_shift013")
        nat = var(d, "native", "native")
        for ev in (a, t):
            for s in SCALES:
                r["events"][ev]["all"][s]["V"] = copy.deepcopy(nat["events"][ev]["all"][s]["V"])
                for gn, x in r["events"][ev]["graphs"].items():
                    for k in ("V", "per_helicity_eps2"):
                        x[s][k] = copy.deepcopy(nat["events"][ev]["graphs"][gn][s][k])
    yield "refit replaced by the native projection", m(native_copy), {}

    def config(d):
        var(d, "refits", "shift_a")["config"]["node_shift"] = 0.0
    yield "refit configuration edited", m(config), {}

    def singlet(d):
        for row in var(d, "native", "native")["events"][t]["graphs"]["D113"]["mu_mt"]["colour_eps2"]:
            row[2] = [0.0, 0.0]
    yield "singlet colour component dropped", m(singlet), {}
    yield "unconjugated Born in the colour contraction", ev_doc, {"conjugate_born": False}
    yield "SU(2) instead of SU(3) colour Gram", ev_doc, {"gram_override": [[9 / 8, -3 / 8, 3 / 2], [-3 / 8, 9 / 8, 3 / 2], [3 / 2, 3 / 2, 6.0]]}

    def twin(d):
        var(d, "controls", "native")["events"][a]["graphs_sha256"] = "0" * 64
    yield "native per-graph block differs between processes", m(twin), {}

    def spin(d):
        z = var(d, "controls", "eps_direction_zeroed")["events"][t]["all"]["mu_mt"]["V"][4]
        z[0] *= 1 + 1e-12
    yield "spin-dimension coefficient enters V2", m(spin), {}

    def kin(d):
        d["events"][a]["top_mass"] = 173.0
    yield "wrong top mass", m(kin), {}

    def singlet_outside(d):
        name = next(n for n, c in d["graphs"] if c == "triangle_S")
        row = var(d, "native", "native")["events"][a]["graphs"][name]["mu2_1"]["colour_eps2"][5]
        row[2] = [1e-4, 0.0]
    yield "singlet colour on a closed triangle graph (F5)", m(singlet_outside), {}

    def colour_cell(d):
        row = var(d, "refits", "dims68_shift_c")["events"][t]["graphs"]["D104"]["mu2_1"]["colour_eps2"][7]
        row[0] = [row[0][0] * (1 + 1e-9), row[0][1]]
    yield "refit colour amplitude off by 1e-9 (F4 cells)", m(colour_cell), {}

    def common_mode(d):
        for r in d["runs"].values():
            for v in r["variants"]:
                x = v["events"][a]["all"]["mu2_1"]["V"][4]
                x[0] += COMMON_MODE_V2
    yield "common V2 offset in every fit (anchor, not refits, sees it)", m(common_mode), {}


def run_controls(ev_doc, pub, digests):
    rows = []
    for label, d, kw in mutations(ev_doc):
        g = Gate()
        try:
            build(d, pub, digests, gate=g, **kw)
            first = g.failures[:2] + [f for f in g.failures[2:] if "anchor" in f]
        except (KeyError, IndexError, StopIteration, ValueError, TypeError, ZeroDivisionError) as e:
            first = g.failures[:2] + [f"aborted: {type(e).__name__}"]
        refused = bool(first)
        rows.append({"corruption": label, "refused": refused, "failing_gates": first})
    return rows


def public_mutation_controls(ev_doc, pub, digests):
    """Changing a pinned public radius must be refused by the digest gate."""
    rows = []
    for key, path in (("hv", ("events", 0, "conditional_absolute_sum", "renormalized")),
                      ("cdr", ("events", "authors_1tev", "radii", "cdr_uv_conditional"))):
        p = copy.deepcopy(pub)
        node = p[key]
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] *= 2
        raw = json.dumps(p[key]).encode()
        dig = dict(digests)
        dig[PUBLIC[key]] = sha256(raw)
        g = Gate()
        public_digest_gate(dig, g)
        rows.append({"corruption": f"published {key} radius doubled", "refused": bool(g.failures), "failing_gates": g.failures[:1]})
    return rows


def product(ev_doc, pub, digests):
    out, g = build(ev_doc, pub, digests)
    public_digest_gate(digests, g)
    controls = run_controls(ev_doc, pub, digests) + public_mutation_controls(ev_doc, pub, digests)
    for c in controls:
        g(c["refused"], f"corruption refused: {c['corruption']}")
    doc = {
        "schema": "pp_tth.mixed_light_heavy_double_virtual.gg_hv_v2_holdout/1",
        "observable": "V2 = [eps^2] 2<B|M1,h> (HV, 16 helicities, unaveraged SU(3) colour sum, g_s = 1, y_t/sqrt2 = 1, GeV^-2) "
                      "and its term c V2 in X_UV[eps^1] = X_bare[eps^1] + c V2 of the gg mixed cross, per unit n_l n_h",
        "scope": "Numerical diagnostic of the fitted HV heavy one-loop numerators of the 26 closed-top graphs: six refits with "
                 "disjoint training samples and/or spin dimensions, and three one-ulp training-noise controls. Kinematics, Born, "
                 "colour basis, masters and contraction are the native ones. Not a two-loop coefficient, not a statement about the "
                 "native integrand, masters or other scalar data.",
        "complex_encoding": "[real (physical), imaginary (orientation diagnostic)]",
        "gates": {"passed": g.passed, "failed": g.failures},
        "corruption_controls": controls,
        **out,
    }
    return doc, g


def write(doc):
    return json.dumps(doc, indent=1, sort_keys=True, allow_nan=False) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--evidence", type=Path, default=HERE / "fixtures" / "evidence.json")
    args = ap.parse_args(argv)
    ev_doc = load_evidence(args.evidence)
    pub, digests = load_public()
    doc, g = product(ev_doc, pub, digests)
    text = write(doc)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / "v2-holdout.json").write_text(text)
    status = 0
    if g.failures:
        print(f"FAIL {len(g.failures)} gates:", *g.failures[:20], sep="\n  ")
        status = 1
    else:
        print(f"PASS {g.passed} gates, {len(doc['corruption_controls'])} corruptions refused")
    if args.check:
        fixed = (HERE / "fixtures" / "v2-holdout.json").read_text()
        same = fixed == text
        print("Product", "IDENTICAL" if same else "DIFFERS")
        status = status or (0 if same else 2)
    return status


if __name__ == "__main__":
    sys.exit(main())
