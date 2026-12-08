"""Compare every S126 inner tensor with an independent longitudinal/transverse reduction."""

import argparse
import gzip
import json
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path
from time import perf_counter

from reduce_s126_tensor_triangle import evaluate, kinematics, read_table

# A polynomial in the three original inverse propagators A,B,C.
ONE = {(0, 0, 0): Q(1)}
A, B, C = [{tuple(int(j == i) for j in range(3)): Q(1)} for i in range(3)]


def add(*terms):
    out = {}
    for scalar, poly in terms:
        for key, v in poly.items():
            out[key] = out.get(key, 0) + scalar * v
    return {k: v for k, v in out.items() if v}


def multiply(left, right):
    out = {}
    for (a, b, c), v in left.items():
        for (i, j, k), w in right.items():
            key = a + i, b + j, c + k
            out[key] = out.get(key, 0) + v * w
    return {k: v for k, v in out.items() if v}


def tensor_polynomials(
    e, x, y, dots, loop, numerator_keys, reverse_transverse_sign=False
):
    # q.p2=(B-A)/2, q.r=(C-B+y)/2, q.q=B, r=l-P, L=l-p2.
    dimension = 4 - 2 * e
    g = (y - x) / 2
    u = add((Q(1, 2), B), (-Q(1, 2), A))
    v = add((Q(1, 2), C), (-Q(1, 2), B), (y / 2, ONE))
    transverse_q2 = add((1, B), (-y / g**2, multiply(u, u)), (-2 / g, multiply(u, v)))
    L2 = loop[0] - 2 * loop[2]
    # E=(L,pt,ptbar). Independent checks keep k²=B+2q.L+L² throughout.
    p2e = [loop[2], dots[4], dots[5]]
    re = [L2 - dots[0], dots[7], dots[8]]
    gram = [[L2, dots[1], dots[2]], [dots[1], 1, dots[11]], [dots[2], dots[11], 1]]
    qt = [
        [
            gram[i][j]
            - y * p2e[i] * p2e[j] / g**2
            - (p2e[i] * re[j] + re[i] * p2e[j]) / g
            for j in range(3)
        ]
        for i in range(3)
    ]
    long = [
        add((offset, ONE), (y * p2e[i] / g**2 + re[i] / g, u), (p2e[i] / g, v))
        for i, offset in enumerate((0, dots[1], dots[2]))
    ]
    if reverse_transverse_sign:
        transverse_q2 = add((-1, transverse_q2))

    @cache
    def projected(vectors, pairs):
        if not vectors:
            return ONE
        i, *rest = vectors
        contributions = [(1, multiply(long[i], projected(tuple(rest), pairs)))]
        for pos, j in enumerate(rest):
            remaining = tuple(rest[:pos] + rest[pos + 1 :])
            term = multiply(transverse_q2, projected(remaining, pairs + 1))
            contributions.append((qt[i][j] / (dimension - 2 + 2 * pairs), term))
        return add(*contributions)

    def scalar_shift(poly, n):
        for _ in range(n):
            poly = multiply(poly, add((1, B), (L2, ONE)))
        return poly

    return {
        (t, u1, v1): add(
            *[
                (
                    comb(t, j) * 2**j,
                    scalar_shift(projected((0,) * j + (1,) * u1 + (2,) * v1, 0), t - j),
                )
                for j in range(t + 1)
            ]
        )
        for t, u1, v1 in numerator_keys
    }


def scalar_function(e, x, y):
    """Pure momentum IBP/Beta scalar controls, including negative denominator powers."""
    dimension = 4 - 2 * e

    def rising(q, n):
        out = Q(1)
        for j in range(abs(n)):
            if n < 0:
                out /= q - (j + 1)
            else:
                out *= q + j
        return out

    @cache
    def bubble(a, c, h):
        if min(a, c) < 1:
            return 0
        # Start from the undotted bubble. Raising each power gives a rational ratio.
        value = Q(1)
        i, j = 1, 1
        for _ in range(a - 1):
            value *= (
                -(i + j - dimension / 2)
                * (dimension - i - j - 1)
                / (i * (dimension / 2 - i - 1) * h)
            )
            i += 1
        for _ in range(c - 1):
            value *= (
                -(i + j - dimension / 2)
                * (dimension - i - j - 1)
                / (j * (dimension / 2 - j - 1) * h)
            )
            j += 1
        return value

    def pinched(d, b, c, h, delta):
        # The missing line is (q-p2)² or (q'+p2)². p2²=0 removes every
        # tensor metric term. Only the shifted bubble mean contributes.
        total = Q(0)
        for j in range(d + 1):
            p = b - d + j
            if p < 1:
                continue
            total += (
                comb(d, j)
                * delta**j
                * bubble(p, c, h)
                * rising(dimension / 2 - p, j)
                / rising(dimension - p - c, j)
            )
        return total

    @cache
    def triangle(a, b, c):
        if c < 1 or max(a, b) < 1:
            return (0, 0)
        if a < 1:
            return (0, pinched(-a, b, c, y, y - x))
        if b < 1:
            return (pinched(-b, a, c, x, x - y), 0)
        return strip(a + b, c)[a - 1]

    @cache
    def strip(s, c):
        # Subtract x times the (q) divergence from y times the (q-p2)
        # divergence. The unknown raised-C integral cancels. At fixed
        # a+b=s and c this leaves a tridiagonal system, with pinched
        # bubbles on its edges and integrals at a+b=s-1 on its RHS.
        size = s - 1
        matrix = []
        for a in range(1, s):
            b = s - a
            i = a - 1
            row = [Q(0)] * (size + 2)
            row[i] = y * (dimension - s - c - a) - x * (dimension - s - c - b)
            for delta, weight in ((-1, -y * b), (1, x * a)):
                if 0 <= i + delta < size:
                    row[i + delta] += weight
                else:
                    edge = triangle(a + delta, b - delta, c)
                    for j in range(2):
                        row[size + j] -= weight * edge[j]
            left = triangle(a - 1, b, c + 1)
            right = triangle(a, b - 1, c + 1)
            for j in range(2):
                row[size + j] += c * (y * left[j] - x * right[j])
            matrix.append(row)
        for i in range(size):
            pivot = next(j for j in range(i, size) if matrix[j][i])
            matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
            pivot_value = matrix[i][i]
            matrix[i] = [v / pivot_value for v in matrix[i]]
            for j in range(size):
                if j == i:
                    continue
                weight = matrix[j][i]
                matrix[j] = [u - weight * v for u, v in zip(matrix[j], matrix[i])]
        return [tuple(row[size:]) for row in matrix]

    return triangle


def check_projection(table, invariants, loop, e):
    x, y, dots = kinematics(invariants, Q(1562500, 3003289), loop)
    result = evaluate(table, e, x, y, dots)
    keys = table["row_order_a_b_c_power_k2_power_kpt_power_kptbar"]
    numerator_keys = {tuple(row[3:]) for row in keys}
    polys = tensor_polynomials(e, x, y, dots, loop, numerator_keys)
    scalar = scalar_function(e, x, y)

    def contract(row, polynomials):
        a, b, c, t, u, v = row
        summed = [Q(0), Q(0)]
        for (da, db, dc), value in polynomials[t, u, v].items():
            pair = scalar(a - da, b - db, c - dc)
            for i in (0, 1):
                summed[i] += value * pair[i]
        return summed

    for k, actual in zip(keys, result, strict=True):
        expected = contract(k, polys)
        if not all(isinstance(v, (int, Q)) for v in (*actual, *expected)):
            raise ValueError("an exact rational comparison lost its precision")
        if actual != expected:
            raise ValueError(
                f"independent tensor projection failed at {k}: {actual}, {expected}"
            )
    flipped = tensor_polynomials(
        e, x, y, dots, loop, numerator_keys, reverse_transverse_sign=True
    )
    caught = sum(
        actual != contract(k, flipped) for k, actual in zip(keys, result, strict=True)
    )
    if not caught:
        raise ValueError("the wrong transverse metric sign escaped all controls")
    return {
        "distinct_rules": len(keys),
        "matched_bubble_coefficients": 2 * len(keys),
        "wrong_metric_sign_rejected_by_rules": caught,
    }


def equal_limit(table, invariants, loop, e):
    # Choose y/x=(1+delta)^q for e=p/q, so even the normalized bubble ratio
    # at the second scale is rational. Compare against the independent equal chart.
    s = invariants[0]
    l2, l1, _, lt, ltb = loop
    x = -l2 + 2 * l1
    xe, ye, dots = kinematics(invariants, Q(1562500, 3003289), (l2, l1, s / 2, lt, ltb))
    assert xe == ye == x
    common = evaluate(table, e, x, x, dots)
    delta = Q(1, 10**24)
    y = x * (1 + delta) ** e.denominator
    near_loop = (l2, l1, (y - x + s) / 2, lt, ltb)
    xn, yn, near_dots = kinematics(invariants, Q(1562500, 3003289), near_loop)
    assert (xn, yn) == (x, y)
    near = evaluate(table, e, x, y, near_dots)
    ratio = (1 + delta) ** (-e.numerator)
    errors = [
        abs((a + b * ratio) - c[0]) / max(1, abs(c[0]))
        for (a, b), c in zip(near, common, strict=True)
    ]
    if max(errors) > Q(1, 10**18):
        raise ValueError("equal-scale limit failed")
    return {
        "matched_limits": len(common),
        "relative_scale_perturbation": float(y / x - 1),
        "largest_scaled_difference": float(max(errors)),
    }


def check_sources(table):
    root = Path(__file__).resolve().parents[1] / "fixtures"
    keys = table["row_order_a_b_c_power_k2_power_kpt_power_kptbar"]
    counts = {}

    def read(graph, suffix):
        with gzip.open(root / f"two-loop-gg-{graph}-{suffix}.json.gz", "rt") as handle:
            return json.load(handle)

    for graph, group in table["graph_sources"].items():
        upper = read(graph, "complete-native-physical")
        daughter = read(graph, "mask223-physical")
        if (
            group["native_id"] != upper["source_graph"]
            or group["native_id"] != daughter["graph"]
        ):
            raise ValueError(f"the scalar map has the wrong source for {graph}")
        raw = upper["exact_uncut"]["uncut_physical_laurent"][
            "top_and_proper_laurent_weights_binary64"
        ]
        all_sources = {tuple(r[0]) for r in raw} | set(
            map(tuple, daughter["triangular_ledger"]["unweighted_terminal_labels"])
        )
        expected = {
            r
            for r in all_sources
            if tuple(i for i, p in enumerate(r[:8]) if p > 0) == (1, 2, 3, 4, 6, 7)
        }
        applied = group["signed_targets_with_map_row"]
        if len(applied) != len(expected) or {tuple(w) for w, _ in applied} != expected:
            raise ValueError(f"the signed targets differ for {graph}")
        for w, i in applied:
            if keys[i] != [w[2], w[3], w[4], -w[5], -w[8], -w[9]]:
                raise ValueError(f"wrong inner rule for native powers {w}")
        counts[graph] = len(applied)
    return counts


def check_five_invariants(table, inv, loop, e):
    def at(values):
        x, y, dots = kinematics(values, Q(1562500, 3003289), loop)
        return evaluate(table, e, x, y, dots)

    reference = at(inv)
    changed = []
    for i in range(5):
        variant = inv.copy()
        variant[i] += Q(13, 97)
        shifted = at(variant)
        changed.append(
            sum(
                a != b
                for row, other in zip(reference, shifted, strict=True)
                for a, b in zip(row, other, strict=True)
            )
        )
    if min(changed) == 0:
        raise ValueError("one of the five invariant variations is invisible")
    return changed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    table = read_table(args.table)
    signed = check_sources(table)
    points = [
        (
            ["778/21", "-376063/14448", "-159/25", "-103/16", "-134237/8925"],
            ["-3", "2", "-5", "3/2", "-7/3"],
            "1/5",
        ),
        (["31", "-15", "-6", "-5", "-11"], ["-7/3", "1/2", "6/5", "2", "-4"], "-3/11"),
        (["43", "-19", "-7", "-8", "-13"], ["-4", "-2/3", "13/7", "-2", "9/7"], "2/7"),
    ]
    runs = []
    for inv, loop, e in points:
        tick = perf_counter()
        inv, loop, e = list(map(Q, inv)), list(map(Q, loop)), Q(e)
        check = check_projection(table, inv, loop, e)
        check.update(
            invariants=list(map(str, inv)),
            outer_scalar_products=list(map(str, loop)),
            epsilon=str(e),
            validation_seconds=perf_counter() - tick,
        )
        runs.append(check)
    inv, loop, e = points[0]
    tick = perf_counter()
    common = equal_limit(table, list(map(Q, inv)), list(map(Q, loop)), Q(e))
    common["seconds"] = perf_counter() - tick
    varied = check_five_invariants(table, list(map(Q, inv)), list(map(Q, loop)), Q(e))
    print(
        json.dumps(
            {
                "independent_tensor_checks": runs,
                "matched_signed_source_rows": signed,
                "changed_bubble_coefficients_under_individual_invariant_shifts": varied,
                "coincident_limit": common,
                "validation_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )
