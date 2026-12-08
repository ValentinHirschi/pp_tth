"""Eliminate positive powers of l.p2 on the full S126 triangle and retain both pinches."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from functools import cache
from math import prod
from pathlib import Path
from time import perf_counter

from reduce_s126_tensor_triangle import evaluate, kinematics, power_ratio, read_table, scalar
from verify_s126_tensor_triangle import scalar_function

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"
INNER = FIXTURES / "two-loop-gg-s126-complete-inner.json.gz"
H = Q(1562500, 3003289)


def build(inner):
    kernels = inner["kernel_order_a_b_c_metric_pairs_alphaA_alphaC"]
    matrix = inner["entries_kernel_dot_factors_integer"]
    requested = set()
    for graph in inner["graph_sources"].values():
        for word, row in graph["signed_targets_with_map_row"]:
            if word[10] > 0:
                raise ValueError("unexpected positive ISP denominator")
            requested.update((k, -word[10]) for k, _, _ in matrix[row])
    nodes = []

    @cache
    def add(d, a, b, c, w):
        # Nonterminal = (s/2)*same + [(D+2d-a-b-c)/(D+2d-2a-2b)]*(A pinch - B pinch).
        children = []
        if w and a and b:
            children = [add(d, a, b, c, w - 1), add(d, a - 1, b, c, w - 1),
                        add(d, a, b - 1, c, w - 1)]
        index = len(nodes)
        nodes.append([d, a, b, c, w, children])
        return index

    roots = []
    for k, w in sorted(requested):
        a, b, c, m, i, j = kernels[k]
        roots.append([k, w, add(m + i + j, a + i, b, c + j, w)])
    return {
        "schema": "ttH-S126-outer-ISP-reduction-v1",
        "inner_table_sha256": hashlib.sha256(INNER.read_bytes()).hexdigest(),
        "node_order": ["half_dimension_shift", "A", "B", "C", "Z_power", "children"],
        "children": ["lower_Z", "lower_A_and_Z", "lower_B_and_Z"],
        "coefficients": ["s/2", "(D+2d-a-b-c)/(D+2d-2a-2b)", "-(D+2d-a-b-c)/(D+2d-2a-2b)"],
        "nodes": nodes,
        "roots_inner_kernel_Z_power_node": roots,
    }


def terminal_values(nodes, e, x, y, z):
    @cache
    def ibp(d):
        return scalar_function(e - d, x, y)

    result = {}
    for index, (d, a, b, c, w, children) in enumerate(nodes):
        if children:
            continue
        if a and b and w:
            raise ValueError("a full-triangle terminal still has a positive Z power")
        # B11 in D+2d divided by B11 in D. Contacts use the independent bubble IBPs.
        denom = 2**d * prod(3 - 2 * e + 2 * j for j in range(d))
        if x == y:
            coeff = scalar(a, b, c, e - d, x, x)[0] if a and b else sum(ibp(d)(a, b, c))
            result[index] = (coeff * z**w * (-x)**d / denom,)
        else:
            result[index] = tuple(
                v * z**w * (-scale)**d / denom for v, scale in zip(ibp(d)(a, b, c), (x, y), strict=True)
            )
    return result


def verify_point(inner, transfer, e, invariants, loop):
    s = invariants[0]
    x, y, dots = kinematics(invariants, H, loop)
    z = loop[2]
    if x - y != s - 2 * z:
        raise ValueError("outer chart does not implement x-y=s-2Z")
    nodes = transfer["nodes"]
    terms = terminal_values(nodes, e, x, y, z)
    values, reversed_values = {}, {}
    for index, (d, a, b, c, _, children) in enumerate(nodes):
        if not children:
            values[index] = reversed_values[index] = terms[index]
            continue
        same, lower_a, lower_b = children
        if min(children) < 0 or max(children) >= index:
            raise ValueError("invalid child order")
        dimension = 4 - 2 * e + 2 * d
        ratio = (dimension - a - b - c) / (dimension - 2 * a - 2 * b)
        for output, sign in ((values, 1), (reversed_values, -1)):
            output[index] = tuple(
                s * t / 2 + sign * ratio * (A - B)
                for t, A, B in zip(output[same], output[lower_a], output[lower_b], strict=True)
            )

    matrix = inner["entries_kernel_dot_factors_integer"]
    roots = {(k, w): n for k, w, n in transfer["roots_inner_kernel_Z_power_node"]}
    prefactors = []
    for a, _, c, m, i, j in inner["kernel_order_a_b_c_metric_pairs_alphaA_alphaC"]:
        d = m + i + j
        prefactors.append(Q((-1)**d * power_ratio(a, i) * power_ratio(c, j), 2**m))

    @cache
    def assembled(row, w, wrong_sign):
        output = [Q(0)] * (1 if x == y else 2)
        for k, factors, weight in matrix[row]:
            factor = weight * prefactors[k] * prod(dots[f] for f in factors)
            branch = (reversed_values if wrong_sign else values)[roots[k, w]]
            for j, v in enumerate(branch):
                output[j] += factor * v
        return output

    original = evaluate(inner, e, x, y, dots)
    records = {}
    l_sq, _, _, l_top, l_antitop = loop
    d7 = -y - (2 - invariants[2] - invariants[4]) + 2 * l_antitop
    d8 = l_sq - 2 * l_top
    for graph, group in inner["graph_sources"].items():
        count = nontrivial = wrong = 0
        for n, row in group["signed_targets_with_map_row"]:
            if [n[1], n[6], n[7]] != [1, 1, 1] or n[0] > 0:
                raise ValueError("unexpected outer spectator powers")
            spectator = (-y)**(-n[0]) / (l_sq * d7 * d8)
            w = -n[10]
            expected = [spectator * v * z**w for v in original[row]]
            if [spectator * v for v in assembled(row, w, False)] != expected:
                raise ValueError(f"exact S126 outer reduction failed for {graph} {n}")
            count += len(expected)
            nontrivial += bool(w)
            wrong += [spectator * v for v in assembled(row, w, True)] != expected
        if x != y and not wrong:
            raise ValueError("a reversed daughter sign passed all noncoincident checks")
        records[graph] = {"coefficient_comparisons": count, "rows_with_Z": nontrivial,
                          "rows_rejecting_reversed_contact_sign": wrong}
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    inner = read_table(INNER)
    loaded = perf_counter()
    transfer = build(inner)
    built = perf_counter()
    args.output.write_bytes(gzip.compress(json.dumps(transfer, separators=(",", ":")).encode(), mtime=0))
    written = perf_counter()
    # Re-open the serialized reduction, like a downstream evaluation.
    transfer = read_table(args.output)
    if transfer["inner_table_sha256"] != hashlib.sha256(INNER.read_bytes()).hexdigest():
        raise ValueError("inner and outer reduction files disagree")
    samples = [
        (Q(1, 5), [Q(778, 21), -Q(376063, 14448), -Q(159, 25), -Q(103, 16), -Q(134237, 8925)],
         [-3, 2, -5, Q(3, 2), -Q(7, 3)]),
        (-Q(3, 11), [19, -4, -7, -8, -2], [5, -2, 13, 4, -6]),
        (Q(2, 7), [18, -3, -4, -5, -6], [-3, 2, 9, 1, -2]),
    ]
    checks = [verify_point(inner, transfer, e, list(map(Q, q)), list(map(Q, l))) for e, q, l in samples]
    end = perf_counter()
    leaves = [n for n in transfer["nodes"] if not n[-1]]
    row_powers = {(row, -n[10]) for graph in inner["graph_sources"].values()
                  for n, row in graph["signed_targets_with_map_row"]}
    print(json.dumps({"read_inner_seconds": loaded - start, "symbolic_build_seconds": built - loaded,
                      "serialization_seconds": written - built, "exact_validation_seconds": end - written,
                      "total_seconds": end - start, "nodes": len(transfer["nodes"]),
                      "active_kernel_Z_pairs": len(transfer["roots_inner_kernel_Z_power_node"]),
                      "full_triangle_terminals": sum(a > 0 and b > 0 for _, a, b, *_ in leaves),
                      "pinched_bubble_terminals": sum(a == 0 or b == 0 for _, a, b, *_ in leaves),
                      "pinched_bubble_terminals_with_Z": sum((a == 0 or b == 0) and w > 0 for _, a, b, _, w, _ in leaves),
                      "distinct_tensor_rule_and_Z_pairs": len(row_powers),
                      "distinct_pairs_applying_recurrence": sum(w > 0 for _, w in row_powers),
                      "checks": checks}, indent=2))


if __name__ == "__main__":
    main()
