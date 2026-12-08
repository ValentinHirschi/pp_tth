"""Apply the seven-line mask-223 matrix once to both projected flavour coefficients."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
from time import perf_counter

from shared_nonplanar_requests import SOURCES, mask
from three_line_sunsets import F


def global_denominator(spec):
    coefficients = [spec["factor"]]
    for offset, multiplicity in spec["D_plus_shift_multiplicities"].items():
        for _ in range(multiplicity):
            shifted = [0] * (len(coefficients) + 1)
            for i, c in enumerate(coefficients):
                shifted[i] += (4 + int(offset)) * c
                shifted[i + 1] -= 2 * c
            coefficients = shifted
    if coefficients[:2] != [0, 0] or not coefficients[2]:
        raise ValueError("expected a double pole in the cleared seven-line matrix")
    return coefficients[2:]


def series_quotient(values, denominator, scale):
    result = []
    for i, pair in enumerate(values):
        current = []
        for component, value in enumerate(pair):
            rem = sum(
                denominator[j] * result[i - j][component]
                for j in range(1, min(i + 1, len(denominator)))
            )
            current.append((Q(value, scale) - rem) / denominator[0])
        result.append(current)
    return result


def apply_matrix(matrix, packet):
    weights = {tuple(row[0]): row[1:] for row in packet["rows"]}
    if (
        len(weights) != len(packet["rows"])
        or packet["schema"] != "ttH-shared-H11-singlet-direct-high-sector-requests-v1"
        or packet["chart_coordinates"] != matrix["external_chart"]
        or matrix["observed_nonconstant_variables"] != ["D", "t14", "t23"]
    ):
        raise ValueError("incompatible scalar table or repeated input label")
    targets = list(map(tuple, matrix["ordered_targets"]))
    if set(targets) != {word for word in weights if mask(word) == 223} or len(
        set(targets)
    ) != len(targets):
        raise ValueError("mask-223 targets disagree with the shared request list")
    if packet["epsilon_orders"] != list(range(-2, 5)) or packet["row_order"] != [
        "scalar_word",
        *(key for _, key in SOURCES),
    ]:
        raise ValueError("incompatible packet flavour or regulator order")
    zero = [[0, 0] for _ in range(7)]
    sources = [
        [jet if jet is not None else zero for jet in weights[w]] for w in targets
    ]
    common_weight = lcm(
        *(
            x.as_integer_ratio()[1]
            for group in sources
            for by_flavour in group
            for pair in by_flavour
            for x in pair
        )
    )
    scaled = [
        [
            [[int(Q(x) * common_weight) for x in pair] for pair in series]
            for series in group
        ]
        for group in sources
    ]
    powers = {(a, b) for _, _, terms in matrix["rows"] for _, a, b, _ in terms}
    t14, t23 = map(Q, packet["chart"][3:5])
    products = {k: t14 ** k[0] * t23 ** k[1] for k in powers}
    common_kin = lcm(*(q.denominator for q in products.values()))
    multipliers = {k: int(q * common_kin) for k, q in products.items()}
    labels = list(map(tuple, matrix["ordered_six_line_labels"]))
    accum = [[[[0, 0] for _ in range(7)] for _ in SOURCES] for _ in labels]
    # Strip the common epsilon² from the denominator only after combining
    # the two weighted Laurent series with the numerators at D=4-2*epsilon.
    for src, dest, terms in matrix["rows"]:
        coeff = {}
        for power, a, b, c in terms:
            coeff[power] = coeff.get(power, 0) + c * multipliers[a, b]
        expanded = [
            sum(
                x * comb(d, j) * 4 ** (d - j) * (-2) ** j
                for d, x in coeff.items()
                if d >= j
            )
            for j in range(7)
        ]
        for output, source in zip(accum[dest], scaled[src], strict=True):
            for shift, value in enumerate(expanded):
                if value:
                    for i in range(7 - shift):
                        r, im = source[i]
                        output[i + shift][0] += value * r
                        output[i + shift][1] += value * im
    denom = global_denominator(matrix["global_denominator"])
    result = []
    for vector in accum:
        result.append(
            [series_quotient(jet, denom, common_weight * common_kin) for jet in vector]
        )
    return weights, labels, result


def check_and_pack(weights, labels, result, packet):
    references = []
    for graph, label in SOURCES:
        path = F / f"two-loop-gg-{graph}-mask223-physical.json.gz"
        source = json.loads(gzip.decompress(path.read_bytes()))
        if (
            source["graph"] != packet["source"][label]["native_graph_id"]
            or source["chart"] != packet["chart"]
            or (source["helicity"], source["colour"]) != (11, 2)
        ):
            raise ValueError("different reference graph or chart")
        signed = source["physical_regulator_weights"]
        if (
            signed["first_stored_laurent_order"] != -4
            or signed["last_stored_laurent_order"] < 2
        ):
            raise ValueError("incompatible reference jets")
        refs = {tuple(w): (induced, total) for w, induced, total in signed["weights"]}
        if set(refs) != set(labels):
            raise ValueError("reference daughter support differs")
        references.append(refs)
    gaps = {key: {"induced": 0.0, "after_adding_direct": 0.0} for _, key in SOURCES}
    absolute = {key: {"induced": 0.0, "after_adding_direct": 0.0} for _, key in SOURCES}
    nonzero_counts = {
        key: {"induced": 0, "after_adding_direct": 0} for _, key in SOURCES
    }
    packed = []
    comparisons = 0
    for word, flavours in zip(labels, result, strict=True):
        row = [word]
        for i, ((_, key), jet) in enumerate(zip(SOURCES, flavours, strict=True)):
            direct = weights.get(word, (None, None))[i]
            ref = references[i][word]
            row.append([[str(x) for x in pair] for pair in jet])
            nonzero = set()
            for j, pair in enumerate(jet):
                combined = [
                    x + (Q(direct[j - 2][c]) if direct is not None and j >= 2 else 0)
                    for c, x in enumerate(pair)
                ]
                for kind, v, old in (
                    ("induced", pair, ref[0][j]),
                    ("after_adding_direct", combined, ref[1][j]),
                ):
                    if any(v):
                        nonzero.add(kind)
                    delta = abs(
                        complex(*(float(x - Q(y)) for x, y in zip(v, old, strict=True)))
                    )
                    absolute[key][kind] = max(absolute[key][kind], delta)
                    gaps[key][kind] = max(
                        gaps[key][kind], delta / max(1.0, abs(complex(*old)))
                    )
                    comparisons += 1
            for kind in nonzero:
                nonzero_counts[key][kind] += 1
        packed.append(row)
    if max(v for group in gaps.values() for v in group.values()) > 1e-13:
        raise ValueError(
            f"shared contraction disagrees with the individual graph reductions: {gaps}"
        )
    return packed, {
        "complex_comparisons": comparisons,
        "max_absolute_differences": absolute,
        "max_scaled_differences": gaps,
        "nonzero_daughters_through_epsilon_squared": nonzero_counts,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packet", type=Path)
    p.add_argument(
        "--output",
        type=Path,
        help="write all exact induced Laurent coefficients as a gzip JSON file",
    )
    args = p.parse_args()
    start = perf_counter()
    matrix_raw = gzip.decompress(
        (F / "two-loop-gg-mask223-all-five-reduction.json.gz").read_bytes()
    )
    packet_raw = gzip.decompress(args.packet.read_bytes())
    matrix = json.loads(matrix_raw)
    packet = json.loads(packet_raw)
    ready = perf_counter()
    weights, labels, result = apply_matrix(matrix, packet)
    solved = perf_counter()
    rows, checks = check_and_pack(weights, labels, result, packet)
    checked = perf_counter()
    doc = {
        "schema": "ttH-mask223-shared-induction-v1",
        "chart": packet["chart"],
        "source": packet["source"],
        "epsilon_orders": list(range(-4, 3)),
        "row_order": packet["row_order"],
        "scope": "Exact rational arithmetic on the seven supplied binary64 incoming coefficients. Rows are induced six-line weights before adding pre-existing lower terms.",
        "scalar_matrix_logical_sha256": hashlib.sha256(matrix_raw).hexdigest(),
        "source_packet_logical_sha256": hashlib.sha256(packet_raw).hexdigest(),
        "rows": rows,
    }
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    if args.output:
        args.output.write_bytes(gzip.compress(raw, mtime=0))
    print(
        json.dumps(
            {
                **{k: v for k, v in doc.items() if k != "rows"},
                "targets": len(matrix["ordered_targets"]),
                "daughters": len(labels),
                "daughters_already_in_packet": sum(w in weights for w in labels),
                "joint_candidate_labels_after_substitution": len(
                    {w for w in weights if mask(w) != 223}.union(labels)
                ),
                "matrix_nonzero_cells": len(matrix["rows"]),
                "physical_orders_checked": checks,
                "exact_result_logical_sha256": hashlib.sha256(raw).hexdigest(),
                "read_inputs_seconds": ready - start,
                "joint_kinematic_evaluation_and_application_seconds": solved - ready,
                "validation_and_convert_exact_strings_seconds": checked - solved,
                "in_process_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )
