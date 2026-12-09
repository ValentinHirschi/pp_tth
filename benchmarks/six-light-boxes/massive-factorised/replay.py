"""Replay the 309-key increment and the 1,986- and 2,049-key six-box Born interferences."""

import argparse
import copy
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import sector151
import verify as box

ACTIVE = {"D0934", "D0935", "D0936", "D0938"}
MASK_COUNTS = {107: 22, 171: 22, 233: 22, 234: 22, 111: 39, 175: 39, 237: 39, 238: 39, 235: 29, 239: 36}
LINE_COUNTS = {5: 88, 6: 185, 7: 36}
FILE_SHA = {
    "fixture.json.gz": "c7d85fd6df49ef1dcd931fa8c9fc7489b9c193bfe637ef63776c7ea9035a5d9f",
    "result.json": "36fdc3ec58f1c5ef3ea7b1bdfe26ef60d3f3a8d60e93c8df464b32bcc48ad79a",
    "combined-1677-plus-309.json": "62d336e2c332b396b1ffedf581701a6bb2376ec2228d93e17c8045b1e541824e",
    "physics-checks.json.gz": "d04316fe6e434f96baacd8ff865feebcf248bfff1aea8e89dda4155c228c9a52",
    "production-report.json.gz": "dfcc584ec4c7c1179d1999bb2f2a5eb8d6685256153ca9fd888df18cc63ff903",
}


def read_pinned(name):
    payload = (HERE / name).read_bytes()
    box.require(hashlib.sha256(payload).hexdigest() == FILE_SHA[name], f"Digest mismatch for {name}")
    return json.loads(gzip.decompress(payload) if name.endswith(".gz") else payload)


def support(fixture, original, census, old_rows, result):
    box.require(
        fixture["kinematic_chart"] == original["kinematic_chart"] == result["event"]["chart"]
        and fixture["top_mass_GeV"] == original["top_mass_GeV"] == 173.3,
        "Wrong event",
    )
    box.require(
        fixture["graphs"] == original["graphs"] and tuple(fixture["orders"]) == box.ORDERS,
        "Graph inventory or Laurent orders differ",
    )
    expected = {
        (target, tuple(word)): (lines, mask, graphs, status)
        for target, word, lines, mask, graphs, status, _ in census["rows"]
        if status.startswith("no_kernel:D0934_chart_factorised_massive_triangle_or_box_")
    }
    rows = {(r["target"], tuple(r["word"])): r for r in fixture["requests"]}
    box.require(
        len(rows) == len(fixture["requests"]) == 309 and rows.keys() == expected.keys(),
        "Missing, additional or duplicate 309-request key",
    )
    box.require(
        not rows.keys() & old_rows.keys() and len(rows.keys() | old_rows.keys()) == 1986,
        "Selections overlap or have the wrong cardinality",
    )
    for (target, word), r in rows.items():
        lines, mask, graphs, status = expected[target, word]
        box.require(
            target == "D0934/id"
            and len(word) == 11
            and max(word) == 1
            and mask == sum(1 << i for i, p in enumerate(word[:8]) if p > 0)
            and (r["lines"], r["mask"], r["status"]) == (lines, mask, status)
            and lines == mask.bit_count(),
            f"Wrong sector or status at {word}",
        )
        weights = r["born_weights"]
        box.require(
            graphs.split("+") == r["graphs"] and set(r["graphs"]) == weights.keys() == ACTIVE,
            f"Wrong graph membership at {word}",
        )
        box.require(
            all(len(w) == 2 and any(box.pair(z) != box.ZERO for z in w) for w in weights.values()),
            f"Invalid or zero graph weight at {word}",
        )
        kernel = box.read_series(r["kernel"])
        box.require(
            set(kernel) <= set(box.ORDERS) and any(k != box.ZERO for k in kernel.values()),
            f"Invalid or zero kernel at {word}",
        )
    box.require(
        Counter(r["mask"] for r in rows.values()) == MASK_COUNTS
        and Counter(r["lines"] for r in rows.values()) == LINE_COUNTS,
        "Sector counts differ",
    )
    return rows


def contract(rows, fixture, result):
    graphs = fixture["graphs"]
    by_lines = {n: {g: box.empty() for g in graphs} for n in LINE_COUNTS}
    merged = box.empty()
    for row in rows.values():
        kernel = box.read_series(row["kernel"])
        summed = [box.ZERO, box.ZERO]
        block = by_lines[row["lines"]]
        for g, packed in row["born_weights"].items():
            w = list(map(box.pair, packed))
            block[g] = box.combine(block[g], box.convolve(w, kernel))
            summed = [box.plus(a, b) for a, b in zip(summed, w, strict=True)]
        merged = box.combine(merged, box.convolve(summed, kernel))
    totals = {g: box.sum_series(v[g] for v in by_lines.values()) for g in graphs}
    ref = result["results"]
    for n, parts in by_lines.items():
        expected = ref["by_lines"][f"{n}_line"]
        box.require(
            all(
                parts[g] == box.read_series(expected["per_graph"][g]["raw_complex_series"])
                for g in box.LIGHT
            )
            and box.sum_series(parts[g] for g in box.LIGHT)
            == box.read_series(expected["n_l1"]["raw_complex_series"]),
            f"{n}-line contraction differs",
        )
    for g in graphs:
        box.require(
            totals[g]
            == box.read_series(fixture["expected"]["per_graph"][g])
            == box.read_series(ref["per_graph"][g]["raw_complex_series"]),
            f"Graph contraction differs for {g}",
        )
    box.require(
        merged
        == box.sum_series(totals[g] for g in box.LIGHT)
        == box.read_series(ref["six_box_n_l1"]["raw_complex_series"])
        == box.read_series(fixture["expected"]["six_box_n_l1"]),
        "Merged and separate light series differ",
    )
    return totals, merged, by_lines


def negative_controls(fixture, original, census, old_rows, result):
    def kernel(fx):
        values = fx["requests"][0]["kernel"]
        power = max(values, key=int)
        values[power][0] = str(box.Q(values[power][0]) + 1)

    def wrong_flavour(fx):
        weights = fx["requests"][0]["born_weights"]
        weights[box.CONTROL] = weights.pop("D0935")

    def overlap(fx):
        fx["requests"][0].update({k: original["requests"][0][k] for k in ("target", "word")})

    edits = {
        "altered_kernel": kernel,
        "wrong_flavour": wrong_flavour,
        "prior_key": overlap,
        "duplicated_key": lambda f: f["requests"].append(f["requests"][0]),
        "wrong_event": lambda f: f["kinematic_chart"].reverse(),
    }
    rejected = {}
    for name, edit in edits.items():
        altered = copy.deepcopy(fixture)
        edit(altered)
        try:
            rows = support(altered, original, census, old_rows, result)
            contract(rows, altered, result)
        except ValueError as err:
            rejected[name] = str(err)
        else:
            raise ValueError(f"Accepted negative control {name}")
    return rejected


def add_sector151(old_fx, census, old_rows, new_rows, old, combined, zero_light, remaining):
    """Assemble both transported boundaries directly from each unique integral and its graph weights."""
    packet = sector151.load_pinned(HERE.parent / "sector151.json.gz", sector151.EXTENSION_SHA)
    manifest = sector151.load_pinned(
        sector151.REDUCTION / "two-loop-gg-sector151-manifest.json", sector151.MANIFEST_SHA
    )
    name = "two-loop-gg-sector151-release.json.gz"
    release = sector151.load_pinned(sector151.REDUCTION / name, manifest["fixture_sha256"][name])
    orders = packet["scalar_orders"]
    box.require(
        packet["chart"] == old_fx["kinematic_chart"] == release["chart"]
        and orders == list(range(-4, 2))
        and packet["full_scalars_sha256"] == manifest["intermediate_sha256"]["scalars-500.json.gz"],
        "Wrong sector-151 chart, scalar input or Laurent depth",
    )
    section = sector151.check_support(packet, census, old_fx)
    sector_keys = {("D0937/id", w) for w in section}
    box.require(
        len(sector_keys) == 63 and sector_keys <= remaining,
        "Sector-151 selection overlaps an earlier key",
    )
    mt = old_fx["top_mass_GeV"]
    totals151, groups151, _ = sector151.contract(section, orders, mt)
    sector151.validate_prior(release, groups151, mt)
    graphs = old_fx["graphs"]
    projected = {}
    light_series = {}
    for boundary in ("s4", "s0"):
        all_rows = {**old_rows, **new_rows}
        for word, row in section.items():
            all_rows["D0937/id", word] = {
                "born_weights": row["born_weights"],
                "kernel": dict(zip(orders, row[boundary]["laurent"], strict=True)),
            }
        box.require(
            len(all_rows) == 2049 and len(sector_keys | old_rows.keys()) == 1740, "Wrong direct-key union"
        )
        by_graph = {g: box.empty() for g in graphs}
        counts = Counter()
        merged = box.empty()
        for row in all_rows.values():
            kernel = box.read_series(row["kernel"])
            summed = [box.ZERO, box.ZERO]
            for g, packed in row["born_weights"].items():
                weights = list(map(box.pair, packed))
                by_graph[g] = box.combine(by_graph[g], box.convolve(weights, kernel))
                counts[g] += 1
                if g in box.LIGHT:
                    summed = [box.plus(a, b) for a, b in zip(summed, weights, strict=True)]
            merged = box.combine(merged, box.convolve(summed, kernel))
        delta = totals151[boundary]
        for g, series in by_graph.items():
            base = zero_light if g == box.CONTROL else combined[g]
            box.require(
                series == box.combine(base, delta.get(g, box.empty())), f"Wrong {boundary} total for {g}"
            )
        light_series[boundary] = merged
        box.require(
            merged
            == box.sum_series(by_graph[g] for g in box.LIGHT)
            == box.combine(combined["n_l1"], groups151[boundary]["light_increment_over_1677"]),
            f"Merged and graph-separate 2,049-key contractions differ at {boundary}",
        )
        prior = {g: box.combine(old[g], delta.get(g, box.empty())) for g in box.LIGHT}
        prior["n_l1"] = box.sum_series(prior[g] for g in box.LIGHT)
        post = {**by_graph, "n_l1": merged}
        projected[boundary] = {
            "six_light_1740": box.physical(prior["n_l1"], mt),
            "six_light_2049": box.physical(merged, mt),
            "per_light_graph_2049": {g: box.physical(post[g], mt) for g in box.LIGHT},
            "D0496_separate_zero_light": box.physical(by_graph[box.CONTROL], mt),
            "sector151_direct_overlap": {
                label: box.physical(v, mt) for label, v in groups151[boundary].items()
            },
            "eps_minus3_residual_over_abs_1740_pole": {
                g: float(abs(post[g][-3][1] / prior[g][-3][1])) for g in sorted(ACTIVE | {"n_l1"})
            },
        }
    left = remaining - sector_keys
    light_count = sum(counts[g] for g in box.LIGHT)
    box.require(
        len(left) == 10672 and light_count == 9186 and counts[box.CONTROL] == 1553,
        "Wrong cumulative census",
    )
    return {
        "unique_keys": len(all_rows),
        "light_graph_request_pairs": light_count,
        "counts_including_separate_control": dict(counts),
        "additional_sector151_keys": len(sector_keys),
        "shared_keys_between_three_disjoint_sets": 0,
        "remaining_direct": len(left),
        "remaining_by_chart": dict(sorted(Counter(k[0] for k in left).items())),
        "per_boundary": projected,
        "s4_minus_s0_six_light_2049": box.physical(
            box.combine(light_series["s4"], light_series["s0"], -1), mt
        ),
    }


def run(controls=False):
    fixture, result, reference, report, physics = (
        read_pinned(name)
        for name in (
            "fixture.json.gz",
            "result.json",
            "combined-1677-plus-309.json",
            "production-report.json.gz",
            "physics-checks.json.gz",
        )
    )
    old_fx, census = (box.checked_input(name) for name in ("weights", "census"))
    box.require(result["event"]["point"] == box.checked_input("born")["point"], "Wrong external momenta")
    old_rows, classifications = box.check_membership(old_fx, census)
    _, old, old_sum, _, _, old_counts = box.contract_requests(old_fx, old_rows)
    rows = support(fixture, old_fx, census, old_rows, result)
    new, new_sum, groups = contract(rows, fixture, result)
    mt = fixture["top_mass_GeV"]
    combined = {g: box.combine(old[g], new[g]) for g in box.LIGHT}
    combined["n_l1"] = box.combine(old_sum, new_sum)
    box.require(
        combined["n_l1"] == box.sum_series(combined[g] for g in box.LIGHT), "Combined contractions differ"
    )
    combined_physical = {}
    for g, series in combined.items():
        physical = box.physical(series, mt)
        raw = physical["raw_GeV_minus2"]
        box.require(
            all(math.isclose(raw[o], reference[g]["raw"][str(o)], rel_tol=2e-15) for o in box.ORDERS)
            and math.isclose(
                physical["finite_with_exp_2gammaE_epsilon_GeV_minus2"], reference[g]["fin"], rel_tol=2e-15
            ),
            f"Physical normalization differs for {g}",
        )
        if g in ACTIVE or g == "n_l1":
            before = old_sum if g == "n_l1" else old[g]
            physical["eps_minus3_residual_over_abs_old_pole"] = float(abs(series[-3][1] / before[-3][1]))
        combined_physical[g] = physical
    counts = {}
    for g in fixture["graphs"]:
        before = {k for k, r in old_rows.items() if g in r["born_weights"]}
        extra = {k for k, r in rows.items() if g in r["born_weights"]}
        box.require(not before & extra, f"Repeated graph request for {g}")
        counts[g] = {"earlier": len(before), "additional": len(extra), "combined": len(before | extra)}
    tiny = {
        k: max(abs(complex(*box.pair(z))) for w in r["born_weights"].values() for z in w)
        for k, r in rows.items()
    }
    cutoff = 1e-9 * max(tiny.values())
    tiny_keys = {k for k, value in tiny.items() if value < cutoff}
    checked_tiny = {(t, tuple(w)) for t, w in report["checks"]["zeros"]["weights_below_1e-9_of_max"]}
    box.require(tiny_keys == checked_tiny and len(tiny_keys) == 199, "Small-weight list differs")
    remaining = {
        k for k, label in classifications.items() if label.startswith("no_kernel:")
    } - rows.keys()
    remainder = Counter(k[0] for k in remaining)
    box.require(
        remainder == {"D0934/id": 2687, "D0934/beam": 1308, "D0937/id": 6740}, "Census remainder differs"
    )
    cumulative = add_sector151(old_fx, census, old_rows, rows, old, combined, old[box.CONTROL], remaining)
    output = {
        "direct_unique_keys": {
            "earlier": len(old_rows),
            "additional": len(rows),
            "combined": len(old_rows) + len(rows),
            "by_lines_additional": LINE_COUNTS,
            "per_graph": counts,
        },
        "unaveraged_GeV_minus2_per_light_flavour": {
            "additional": box.physical(new_sum, mt),
            "additional_by_graph": {g: box.physical(new[g], mt) for g in box.LIGHT},
            "additional_by_lines": {
                n: box.physical(box.sum_series(v[g] for g in box.LIGHT), mt) for n, v in groups.items()
            },
            "combined": combined_physical,
        },
        "exact_graph_separate_equals_merged": True,
        "light_graph_request_pairs": {
            "earlier": sum(old_counts.values()),
            "additional": sum(r["additional"] for r in counts.values()),
            "combined": sum(counts[g]["combined"] for g in box.LIGHT),
        },
        "D0496_separate_zero_light": {
            "additional": box.physical(new[box.CONTROL], mt),
            "earlier": box.physical(old[box.CONTROL], mt),
        },
        "small_weight_keys": len(tiny_keys),
        "census_keys_outside_this_direct_subtotal": dict(sorted(remainder.items())),
        "outside_this_subtotal_total": len(remaining),
        "of_these_in_separate_sector151_release": cumulative["additional_sector151_keys"],
        "cumulative_with_sector151": cumulative,
        "certified_scaleless": sum(x.startswith("zero:") for x in classifications.values()),
        "archived_physics_checks": physics["summary"],
    }
    if controls:
        output["rejected_controls"] = negative_controls(fixture, old_fx, census, old_rows, result)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    print(json.dumps(run(parser.parse_args().controls), indent=2))
