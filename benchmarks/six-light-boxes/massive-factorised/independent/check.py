"""Stdlib replay of the two independent quadratures, 96 loop-aware pinches and helicity phase controls."""

import gzip
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent.parent)]
import verify as box
from replay import ACTIVE, MASK_COUNTS, read_pinned


def at(path, digest):
    raw = path.read_bytes()
    box.require(hashlib.sha256(raw).hexdigest() == digest, f"Input digest differs: {path.name}")
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def close(x, y, rtol=2e-12, atol=1e-28):
    box.require(math.isclose(x, y, rel_tol=rtol, abs_tol=atol), f"Comparison differs: {x} vs {y}")


def compare_kernels(fixture, packet, audit, oracle):
    reference = {(r["target"], tuple(r["word"])): r for r in packet["rows"]}
    expected = {(r["target"], tuple(r["word"])): r for r in fixture["requests"]}
    box.require(
        len(reference) == len(packet["rows"]) == 309
        and reference.keys() == expected.keys()
        and packet["chart"] == fixture["kinematic_chart"]
        and packet["orders"] == fixture["orders"],
        "Independent kernel support differs",
    )
    max_diff = defaultdict(float)
    max_between = defaultdict(float)
    weight_totals = {
        grid: {g: box.empty() for g in ACTIVE} for grid in ["primary", "second_rule", "published"]
    }
    for k, row in reference.items():
        old = expected[k]
        values = {
            grid: {o: box.pair(z) for o, z in zip(packet["orders"], row[grid], strict=True)}
            for grid in ["primary", "second_rule"]
        }
        values["published"] = box.read_series(old["kernel"])
        scale = max(1.0, *(math.hypot(*z) for z in values["primary"].values()))
        for o, z in values["primary"].items():
            for target, d in [("published", max_diff), ("second_rule", max_between)]:
                delta = box.plus(z, values[target].get(o, box.ZERO), -1)
                d[old["mask"]] = max(d[old["mask"]], math.hypot(*delta) / scale)
        for graph, w in old["born_weights"].items():
            for grid, series in values.items():
                weight_totals[grid][graph] = box.combine(
                    weight_totals[grid][graph], box.convolve(list(map(box.pair, w)), series)
                )
    for m, n in MASK_COUNTS.items():
        target = audit["per_mask_all_309"][str(m)]
        box.require(n == target["requests"], "Wrong per-mask count")
        close(max_diff[m], target["max_scaled_diff_vs_stored"])
        close(max_between[m], target["max_scaled_self_contour_diff"])
    mt = fixture["top_mass_GeV"]
    for groups in weight_totals.values():
        groups["n_l1"] = box.sum_series(groups.values())
    differences = {}
    for g in sorted(ACTIVE | {"n_l1"}):
        # Subtract exact decimal input pairs before converting units to preserve small differences.
        high = weight_totals["primary"][g]
        delta = box.physical(box.combine(high, weight_totals["published"][g], -1), mt)
        ref = audit["physical_comparison"][g]
        for o, x in delta["raw_GeV_minus2"].items():
            close(abs(x), ref["abs_diff_raw_by_order"][str(o)], rtol=2e-5, atol=2e-19)
        close(
            abs(delta["finite_with_exp_2gammaE_epsilon_GeV_minus2"]),
            ref["abs_diff_fin"],
            rtol=2e-5,
            atol=2e-18,
        )
        differences[g] = delta
    scalar_references = {
        (tuple(r["masses_sq"]), tuple(r["invariants"])): complex(*r["olo_eps0"])
        for r in oracle["oneloop_scalar_eps0"]
    }
    scalar_diffs = []
    for row in packet["scalar_comparisons"]:
        v = complex(*box.pair(row["scalar_eps0"][0]))
        r = scalar_references[tuple(row["masses_sq"]), tuple(row["invariants"])]
        scalar_diffs.append(abs(v - r) / abs(r))
    box.require(
        len(scalar_diffs) == 5 and max(scalar_diffs) < 6e-12,
        "Independent scalar geometries do not match OneLOop",
    )
    return {
        "complex_coefficients_checked": 309 * 5,
        "max_scaled_difference_per_mask": dict(sorted(max_diff.items())),
        "max_change_between_independent_rules_per_mask": dict(sorted(max_between.items())),
        "signed_independent_minus_published_GeV_minus2": differences,
        "quadrature_rule_change_signed_GeV_minus2": box.physical(
            box.combine(weight_totals["primary"]["n_l1"], weight_totals["second_rule"]["n_l1"], -1), mt
        ),
        "OneLOop_five_massive_scalar_eps0_largest_relative_difference": max(scalar_diffs),
    }


def check_pinches(physical, audit, routing):
    slots = {ed["edge"]: ed for ed in routing["edges"]}
    props = [slots[i] for i in routing["physical_edge_order"]]

    def loop(v):
        return next(x for x in (tuple(v), tuple(-n for n in v)) if next(n for n in x if n) > 0)

    wanted = {}
    for m in MASK_COUNTS:
        active = [i for i in range(8) if m & (1 << i)]
        (mass_loop,) = {loop(props[i]["loops"]) for i in active if not props[i]["massless"]}
        heavy = [i for i in active if loop(props[i]["loops"]) == mass_loop]
        for slot in heavy:
            for extra in (None, 8, 10):
                wanted[m, slot, extra] = "box_to_triangle" if len(heavy) == 4 else "triangle_to_bubble"

    def indexed(rows):
        return {(r["mask"], r["cancelled_slot"], r["extra_numerator_slot"]): r for r in rows}

    old = indexed(physical["pinch_identities"])
    new = indexed(audit["corrected_pinch_checks"]["identities"])
    box.require(
        new.keys() == wanted.keys() and len(new) == 96 and len(old) == 108,
        "Incorrect pinch identity selection",
    )
    excluded = {(m, 2, e) for m in [111, 175, 238, 239] for e in (None, 8, 10)}
    box.require(
        old.keys() - new.keys() == excluded and not new.keys() - old.keys(), "Unexpected excluded pinch"
    )
    for (m, s, e), row in new.items():
        box.require(
            row["sub_mask"] == m & ~(1 << s) and old[m, s, e] == row,
            "Fresh numerical pinch differs from the historical row",
        )
    counts = Counter(wanted.values())
    box.require(
        counts == {"triangle_to_bubble": 72, "box_to_triangle": 24}, "Wrong daughter geometry counts"
    )
    return {
        "fresh_identities": len(new),
        "routes": dict(counts),
        "historical_companion_entries_excluded": len(excluded),
        "worst_scaled_difference": max(r["scaled_difference_all_orders"] for r in new.values()),
    }


def check_helicities(fixture, packet, recorded):
    box.require(
        packet["words"] == [r["word"] for r in fixture["requests"]]
        and packet["fixture_sha256"]
        == "c7d85fd6df49ef1dcd931fa8c9fc7489b9c193bfe637ef63776c7ea9035a5d9f",
        "Helicity weight support differs",
    )
    mt = fixture["top_mass_GeV"]
    out = {}
    for g, helicities in packet["born_weights"].items():
        data = recorded[g]
        per = data["per_helicity"]
        box.require(set(per) == {str(n) for n in range(16)}, "Missing spin")
        sums = {k: box.empty() for k in ("raw", "conj")}
        for row in fixture["requests"]:
            kernel = box.read_series(row["kernel"])
            w = list(map(box.pair, row["born_weights"][g]))
            for key, k in [("raw", kernel), ("conj", {o: (a, -b) for o, (a, b) in kernel.items()})]:
                sums[key] = box.combine(sums[key], box.convolve(w, k))
        for key, label in [("raw", ""), ("conj", "_conj")]:
            ph = box.physical(sums[key], mt)
            close(math.fsum(v["raw_eps0" + label] for v in per.values()), ph["raw_GeV_minus2"][0])
            close(
                math.fsum(v["fin" + label] for v in per.values()),
                ph["finite_with_exp_2gammaE_epsilon_GeV_minus2"],
            )
        for v in per.values():
            for label, field in (("raw_eps0", "eps0"), ("fin", "fin")):
                close(abs(v[label + "_conj"] - v[label]) / abs(v[label]), v["rel_change_" + field])
        maxima = {}
        for key in ("eps0", "fin"):
            rel = "rel_change_" + key
            h = max(per, key=lambda n: per[n][rel])
            box.require(h in helicities, "Missing extremal weight witness")
            maxima[key] = {"h": int(h), "relative_change": per[h][rel]}
        for h, weights in helicities.items():
            raw, conj = box.empty(), box.empty()
            for row, packed in zip(fixture["requests"], weights, strict=True):
                w = list(map(box.pair, packed))
                k = box.read_series(row["kernel"])
                raw = box.combine(raw, box.convolve(w, k))
                conj = box.combine(conj, box.convolve(w, {o: (a, -b) for o, (a, b) in k.items()}))
            for v, suffix in [(raw, ""), (conj, "_conj")]:
                ph = box.physical(v, mt)
                close(ph["raw_GeV_minus2"][0], per[h]["raw_eps0" + suffix])
                close(ph["finite_with_exp_2gammaE_epsilon_GeV_minus2"], per[h]["fin" + suffix])
        out[g] = maxima
    box.require(set(out) == {"D0934", "D0938"}, "Missing planar spin controls")
    return out


def run():
    audit = at(HERE / "audit.json", "6783917579e131218e5faa0320c065ee56bf0c6d54e784cf41b11264ebe7e0ee")
    hf = audit["released_packet_sha256"]
    fixture = read_pinned("fixture.json.gz")
    physics = read_pinned("physics-checks.json.gz")
    routing = at(
        HERE.parent.parent / "d0934-routing.json",
        "9ae3ffa725295a0704d22b64cc633e70e2c0d3b6bedfa048dcee87ac349243b4",
    )
    chart = list(map(Q, fixture["kinematic_chart"]))
    _, s, t13, t14, t23, t24 = chart
    bridge = {
        "(H+p3)^2=(p1+p2-p4)^2_over_mt2": s + t14 + t24 - 1,
        "(H+p4)^2=(p1+p2-p3)^2_over_mt2": s + t13 + t23 - 1,
    }
    box.require(
        {k: str(v) for k, v in bridge.items()} == audit["kinematics"], "Wrong threshold invariants"
    )
    pole = at(
        HERE.parent / "leading-pole.json",
        "1a4102e476e2ace08f14f71c2da08786addd2b03d954e234aa52c559e52c39c1",
    )
    for g in ACTIVE:
        close(
            pole["per_light_graph"][g]["rational_residue_187_plus_309_raw_GeV_minus2"],
            audit["independent_rational_pole"][g]["sum_exact_kernel_GeV2"],
        )
    return {
        "kinematics_over_mt2": {k: float(v) for k, v in bridge.items()},
        "independent_integrals": compare_kernels(
            fixture, at(HERE / "kernels.json.gz", hf["kernels.json.gz"]), audit, physics
        ),
        "loop_aware_pinches": check_pinches(physics, audit, routing),
        "helicity_phase_controls": check_helicities(
            fixture,
            at(HERE / "helicity-weights.json.gz", hf["helicity-weights.json.gz"]),
            audit["independent_per_helicity"],
        ),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
