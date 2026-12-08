"""Assemble the full light-triangle class of D0409/D0410 and project it onto the Born.

Each stage and lane was reduced separately:
  generic  T1 (sub-95 bubble + sub-215 triangle words) and T2 (e9-cancelled, no e8)
  s215     maximal-cut sector 215 (T1[85,86]) + its proper tails in T1 + T2 words
  both     words with e8 and e12, in two independent orders:
             euler-first  T1 + T2 with the dotted X bubble integrated
             shift-first  T1 with the dotted Y bubble integrated + T2
Lanes: D0409, D0410 (own numerators), joint (Born-weighted sum of both numerators before
reduction), D0409_low (low binary64 words of the double-double numerator).

Usage: python -B d0409_full_triangle_value.py WORKDIR census.json [identity-check.json] > out.json
WORKDIR/<stage>/{physical-T1-<lane>.json, physical-T2-<lane>.json} and WORKDIR/s215/four-<lane>.json.
"""

import json
import sys
from fractions import Fraction
from math import factorial, fsum, pi
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FX = ROOT / "reduction/fixtures"
LANES = ("D0409", "D0410", "joint", "D0409_low")
ORDERS = (-4, -3, -2, -1, 0)


def read(p):
    return json.loads(Path(p).read_bytes())


def zero():
    return {"a": [Fraction(0), Fraction(0)], "b": [Fraction(0), Fraction(0)], "bound": 0.0, "missing": []}


def add(acc, a, b, bound, missing=()):
    for j in range(2):
        acc["a"][j] += Fraction(a[j])
        acc["b"][j] += Fraction(b[j])
    acc["bound"] += bound
    acc["missing"] += list(missing)


def t1(path):
    d = read(path)
    out = {k: zero() for k in ORDERS}
    for r in d["laurent"]:
        v = r["signed_lower_source_contribution"]
        add(out[r["epsilon"]], v["decimal"], v["alternate_decimal"], v["two_source_master_error_bound"],
            r["missing_master_orders"])
    return out, {"highest_canonical_order_needed": d["highest_canonical_order_needed"],
                 "literal_paper_Insertion_checks": d["literal_paper_Insertion_checks"]}


def t2(path):
    d = read(path)
    out = {k: zero() for k in ORDERS}
    for r in d["laurent"]:
        add(out[r["epsilon"]], r["decimal"], r["alternate_decimal"], r["transport_error_bound"])
    return out, {"maximum_required_canonical_weight": d["maximum_required_canonical_weight"],
                 "exact_quartic_pole": d["quartic_pole"]}


def four(path):
    d = read(path)
    out = {k: zero() for k in ORDERS}
    for r in d["sector_sums"]:
        if r["sector"] == 215:
            add(out[r["epsilon_power"]], r["primary_decimal"], r["alternate_decimal"],
                r["absolute_propagated_transport_error_bound"], r["missing_canonical_cells"])
    return out, {"masters": [(m["master"], m["required_canonical_weight_for_finite"]) for m in d["masters"]]}


def total(parts):
    out = {k: zero() for k in ORDERS}
    for p in parts:
        for k in ORDERS:
            add(out[k], p[k]["a"], p[k]["b"], p[k]["bound"], p[k]["missing"])
    return out


def c(v):
    return complex(float(v[0]), float(v[1]))


def stage_values(work, lane, order):
    w = Path(work)
    meta = {}
    parts = {}
    parts["generic_T1"], meta["generic_T1"] = t1(w / "generic" / f"physical-T1-{lane}.json")
    parts["generic_T2"], meta["generic_T2"] = t2(w / "generic" / f"physical-T2-{lane}.json")
    parts["s215_canonical"], meta["s215_canonical"] = four(w / "s215" / f"four-{lane}.json")
    parts["s215_T1"], meta["s215_T1"] = t1(w / "s215" / f"physical-T1-{lane}.json")
    parts["s215_T2"], meta["s215_T2"] = t2(w / "s215" / f"physical-T2-{lane}.json")
    stage3 = {"euler-first": "both-euler", "shift-first": "both-shift"}[order]
    parts["both_T1"], meta["both_T1"] = t1(w / stage3 / f"physical-T1-{lane}.json")
    parts["both_T2"], meta["both_T2"] = t2(w / stage3 / f"physical-T2-{lane}.json")
    return parts, meta


def encode(series):
    return {str(k): {"value": [float(v["a"][0]), float(v["a"][1])],
                     "decimal": [str(float(v["a"][0])), str(float(v["a"][1]))],
                     "s4_minus_s0": [float(v["a"][0] - v["b"][0]), float(v["a"][1] - v["b"][1])],
                     "transport_bound": v["bound"], "missing_master_orders": v["missing"]}
            for k, v in series.items()}


def born():
    pair = read(ROOT / "benchmarks/two-loop-D0409-D0410-charge-conjugation.json")
    tree = pair["native_cartesian_reversal_check"]["colour_summed_Born_dagger_times_loop_factor_GeV_minus2"][5]
    num = lambda z: complex(z["re"], z["im"])
    return tree, {"D0409": num(tree["D0409"]), "D0410": 8 * num(tree["D0410"]), "pair_D0409_weights": num(tree["pair"])}


def main(work, census_path, identity=None):
    census = read(census_path)
    tree, beta = born()
    gamma2 = 2 * 0.5772156649015328606
    expw = {k: gamma2 ** (-k) / factorial(-k) for k in ORDERS}
    result = {"schema": "pp-tth.d0409.full-triangle-physical.v1", "event": census["event"],
              "class": census["selected_class"], "selected_words_per_orientation": census["selected_words"],
              "selected_sectors": len(census["selected_sectors"]), "stages": census["stages"],
              "measure": "two raw d^Dk/(i pi^{D/2}) measures, D=4-2eps, mt^2=mu^2=1, unit couplings, bare",
              "lanes": {}, "orders": {}}
    totals = {}
    for order in ("euler-first", "shift-first"):
        per = {}
        for lane in LANES:
            parts, meta = stage_values(work, lane, order)
            tot = total(parts.values())
            per[lane] = {"parts": {k: encode(v) for k, v in parts.items()}, "meta": meta, "total": encode(tot)}
            totals[(order, lane)] = tot
        result["orders"][order] = per
    # Stage-3 orders: euler-first (dotted X bubble, T2) against shift-first (dotted Y bubble, T1).
    agreement = {}
    for lane in LANES:
        a, b = totals[("euler-first", lane)], totals[("shift-first", lane)]
        agreement[lane] = {str(k): [float(a[k]["a"][j] - b[k]["a"][j]) for j in range(2)] for k in ORDERS}
    result["stage3_euler_minus_shift"] = agreement
    groups = {"generic": ("generic_T1", "generic_T2"), "s215": ("s215_canonical", "s215_T1", "s215_T2"),
              "both": ("both_T1", "both_T2")}
    stage_born = {}
    for order in ("euler-first", "shift-first"):
        for g, keys in groups.items():
            rows = {}
            for k in ORDERS:
                vals = {}
                for lane in ("D0409", "D0410", "joint"):
                    parts = result["orders"][order][lane]["parts"]
                    z = sum(complex(*parts[x][str(k)]["value"]) for x in keys)
                    vals[lane] = z
                pair = 2 * (beta["D0409"] * vals["D0409"]).real + 2 * (beta["D0410"] * vals["D0410"]).real
                rows[str(k)] = {"D0409_raw": [vals["D0409"].real, vals["D0409"].imag], "pair_GeV_minus2": pair,
                                "joint_GeV_minus2": 2 * vals["joint"].real}
            stage_born[f"{order}:{g}"] = rows
    result["stage_contributions"] = stage_born
    main_order = "euler-first"
    T = {lane: totals[(main_order, lane)] for lane in LANES}
    laurent = []
    for k in ORDERS:
        v9, v10, vj = (c(T[l][k]["a"]) for l in ("D0409", "D0410", "joint"))
        d9, d10, dj = (complex(float(T[l][k]["a"][0] - T[l][k]["b"][0]), float(T[l][k]["a"][1] - T[l][k]["b"][1]))
                       for l in ("D0409", "D0410", "joint"))
        low = c(T["D0409_low"][k]["a"])
        i9 = 2 * (beta["D0409"] * v9).real
        i10 = 2 * (beta["D0410"] * v10).real
        ordered = [v9 * f + v10 * 8 * g for f, g in zip((1, 1 / 8, 0), (1 / 8, -1 / 8, 3 / 16))]
        bound = sum(2 * (abs(beta[g].real) + abs(beta[g].imag)) * T[g][k]["bound"] for g in ("D0409", "D0410"))
        laurent.append({
            "epsilon": k,
            "D0409_ordered_colour_0_raw": [v9.real, v9.imag],
            "D0410_ordered_colour_0_raw": [v10.real, v10.imag],
            "eight_D0410_minus_D0409": [(8 * v10 - v9).real, (8 * v10 - v9).imag],
            "D0409_s4_minus_s0": [d9.real, d9.imag],
            "D0409_transport_bound": T["D0409"][k]["bound"],
            "pair_ordered_raw": [[z.real, z.imag] for z in ordered],
            "twice_real_Born_interference_GeV_minus2": {"D0409": i9, "D0410": i10, "pair": i9 + i10},
            "joint_lane_twice_real_GeV_minus2": 2 * vj.real,
            "joint_minus_separate_GeV_minus2": 2 * vj.real - (i9 + i10),
            "joint_lane_s4_minus_s0_GeV_minus2": 2 * dj.real,
            "joint_lane_transport_bound_GeV_minus2": 2 * T["joint"][k]["bound"],
            "pair_s4_minus_s0_GeV_minus2": 2 * (beta["D0409"] * d9 + beta["D0410"] * d10).real,
            "pair_transport_bound_GeV_minus2": bound,
            "precursor_convention_D0409_weights_for_both_GeV_minus2": 2 * (beta["pair_D0409_weights"] * v9).real,
            "D0409_low_word_shift_raw": [low.real, low.imag],
            "D0409_low_word_shift_GeV_minus2": 2 * (beta["D0409"] * low).real,
        })
    result["laurent"] = laurent
    result["finite_pair_with_exp_2gammaE_epsilon_GeV_minus2"] = fsum(
        expw[r["epsilon"]] * r["twice_real_Born_interference_GeV_minus2"]["pair"] for r in laurent)
    result["finite_joint_with_exp_2gammaE_epsilon_GeV_minus2"] = fsum(
        expw[r["epsilon"]] * r["joint_lane_twice_real_GeV_minus2"] for r in laurent)
    result["exp_2gammaE_epsilon_weights"] = {str(k): w for k, w in expw.items()}
    result["born_weights"] = {"D0409": [beta["D0409"].real, beta["D0409"].imag],
                              "eight_times_D0410": [beta["D0410"].real, beta["D0410"].imag],
                              "convention": "pair = 2 Re(B409 v409 + 8 B410 v410); B from the archived colour-summed Born dagger times -i/[(16 pi^2)^2 m_t]"}
    if identity:
        result["identity_check"] = read(identity)["fields"]
    result["cumulative"] = cumulative(laurent, census)
    result["scope"] = ("Bare n_l^1, both orientations, helicity (-,+,-,+), summed over colours and not averaged, "
                       "before UV renormalization; stage 3 enters through the Euler-first order, the shift-first "
                       "order is the independent check.")
    return result


def cumulative(laurent, census):
    """Contract faces + e9 bubble + e10 bubble + this class in ordered colour with the Born vector."""
    faces = read(FX / "two-loop-gg-d0409-d0410-two-face-interference.json")
    e9 = read(FX / "two-loop-gg-d0409-next-e9-daughters-pair.json")
    e10 = read(FX / "two-loop-gg-d0409-e10-bubble-pair.json")
    c9 = read(FX / "two-loop-gg-d0409-next-e9-daughters-census.json")
    c10 = read(FX / "two-loop-gg-d0409-e10-bubble-census.json")
    zero = read(FX / "two-loop-gg-d0409-scaleless-sectors.json")
    born = read(FX / "two-loop-gg-light-box-born.json")
    spin = born["helicities"][5]
    for d in (faces, e9, e10):
        if d["helicity"] != spin["helicities"]:
            raise ValueError("helicity mismatch")
    top = frozenset(range(5, 13))
    sets = {
        "faces": {top, top - {9}, top - {12}},
        "e9_bubble": {frozenset(r["native_edges"]) for r in c9["selected_sectors"]},
        "e10_bubble": {frozenset(r["native_edges"]) for r in c10["selected_sectors"]},
        "full_triangle": {frozenset(r["native_edges"]) for r in census["selected_sectors"]},
        "scaleless": {frozenset(s["native_edges"]) for s in zero["scaleless_sector_certificates"]},
    }
    names = list(sets)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            if sets[names[i]] & sets[names[j]]:
                raise ValueError(f"overlapping sectors {names[i]} {names[j]}")
    words = {k: v["words"] for k, v in census["classes"].items()}
    if sum(words.values()) != census["native_words"] or words.get("unexpected"):
        raise ValueError("census does not partition the native words")
    if not all({9, 10, 11} <= s for s in sets["full_triangle"]):
        raise ValueError("selected sector without the full triangle")
    tree = [complex(z["re"], z["im"]) for z in spin["ordered"]]
    gram = ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4))
    e10_rows = [{"epsilon": -4, "pair_ordered_raw": [[0, 0]] * 3,
                 "twice_real_Born_interference_GeV_minus2": {"pair": 0}}] + e10["laurent"]
    out = {}
    for rows in zip(faces["laurent"], e9["laurent"], e10_rows, laurent, strict=True):
        k = rows[0]["epsilon"]
        if any(r["epsilon"] != k for r in rows):
            raise ValueError("Laurent orders differ")
        comps = zip(*(r["pair_ordered_raw"] for r in rows), strict=True)
        ordered = [complex(fsum(z[0] for z in col), fsum(z[1] for z in col)) for col in comps]
        contraction = sum(a.conjugate() * sum(g * x for g, x in zip(line, ordered, strict=True))
                          for a, line in zip(tree, gram, strict=True))
        contracted = 2 * (contraction * (-1j / ((16 * pi ** 2) ** 2 * born["point"]["top_mass_GeV"]))).real
        separate = fsum(r["twice_real_Born_interference_GeV_minus2"]["pair"] for r in rows)
        previous = fsum(r["twice_real_Born_interference_GeV_minus2"]["pair"] for r in rows[:3])
        out[str(k)] = {"previous_three_classes": previous, "this_class": rows[3]["twice_real_Born_interference_GeV_minus2"]["pair"],
                       "sum_of_separate_interferences": separate, "ordered_colour_contraction": contracted,
                       "relative_difference": abs(contracted - separate) / max(abs(separate), 1e-300)}
    gamma2 = 2 * 0.5772156649015328606
    fin = fsum(gamma2 ** (-int(k)) / factorial(-int(k)) * v["ordered_colour_contraction"] for k, v in out.items())
    return {"non_scaleless_words_per_orientation": words["committed_e9_e12_faces"] + words["selected_e9_cancelled_light_bubble_e10_e11"]
            + words["open_e10_cancelled_light_bubble_e9_e11"] + words["open_full_light_triangle_e9_e10_e11"],
            "certified_scaleless_words": words["scaleless"], "native_words": census["native_words"],
            "disjoint_sector_sets": {k: len(v) for k, v in sets.items()},
            "laurent": out, "finite_with_exp_2gammaE_epsilon_GeV_minus2": fin}


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=1, allow_nan=False))
