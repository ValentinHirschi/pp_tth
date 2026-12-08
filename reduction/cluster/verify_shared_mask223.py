"""Verify every stored rational daughter coefficient by independent modular interpolation."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from three_line_sunsets import F


def residue(value, p):
    q = Fraction(value)
    return q.numerator * pow(q.denominator, -1, p) % p


def first_coefficients(node_count, p):
    # The row s supplies the coefficients of the cardinal polynomial for node s.
    result = []
    for s in range(node_count):
        coeff = [1]
        for u in range(node_count):
            if s == u:
                continue
            inverse = pow(s - u, -1, p)
            coeff = [
                ((coeff[k - 1] if k else 0) - u * (coeff[k] if k < len(coeff) else 0))
                * inverse
                % p
                for k in range(min(7, len(coeff) + 1))
            ]
        result.append(coeff)
    return result


def check_prime(packet, matrix, output, p):
    target_set = set(map(tuple, matrix["ordered_targets"]))
    zero = [[0, 0] for _ in range(7)]
    incoming = {
        tuple(w): [
            list(col)
            for jet in series
            for col in zip(*(jet if jet is not None else zero), strict=True)
        ]
        for w, *series in packet["rows"]
        if tuple(w) in target_set
    }
    inputs = [
        [[residue(v, p) for v in column] for column in incoming[tuple(w)]]
        for w in matrix["ordered_targets"]
    ]
    t14, t23 = (residue(packet["chart"][i], p) for i in (3, 4))
    powers = {
        (a, b): pow(t14, a, p) * pow(t23, b, p) % p for a in range(5) for b in range(5)
    }
    cells = []
    degree = 0
    for src, dest, terms in matrix["rows"]:
        dmax = max(row[0] for row in terms)
        coeff = [0] * (dmax + 1)
        for d, a, b, c in terms:
            coeff[d] += c * powers[a, b]
        cells.append((src, dest, tuple(v % p for v in coeff)))
        degree = max(degree, dmax)
    # After multiplying the matrix numerator by epsilon² times the source,
    # the result is a polynomial of degree at most degree+6 for every label.
    nodes = degree + 7
    cardinals = first_coefficients(nodes, p)
    recovered = [[[0] * 7 for _ in range(4)] for _ in matrix["ordered_six_line_labels"]]
    spec = matrix["global_denominator"]
    # Compute the regular denominator directly at the nodes, including the
    # exact limit of (D-4)^m / epsilon^m at epsilon=0.
    denom_samples = []
    multiplicities = {int(k): v for k, v in spec["D_plus_shift_multiplicities"].items()}
    pole = multiplicities.pop(-4)
    if pole != 2 or sum(multiplicities.values()) >= nodes:
        raise ValueError("unexpected regulator denominator degree")
    for e, basis in enumerate(cardinals):
        d = 4 - 2 * e
        den = spec["factor"] * (-2) ** pole
        for shift, count in multiplicities.items():
            den = den * pow(d + shift, count, p) % p
        denom_samples.append(den)
        ep = [pow(e, i, p) for i in range(7)]
        d_powers = [pow(d, i, p) for i in range(degree + 1)]
        iw = [
            [sum(x * y for x, y in zip(v, ep, strict=True)) % p for v in row]
            for row in inputs
        ]
        values = [[0] * 4 for _ in recovered]
        for src, dest, coeff in cells:
            v = sum(q * d_powers[k] for k, q in enumerate(coeff)) % p
            for c, val in enumerate(iw[src]):
                values[dest][c] += v * val
        for store, row in zip(recovered, values, strict=True):
            for dest, sample in zip(store, row, strict=True):
                multiple = sample % p
                for k, weight in enumerate(basis):
                    dest[k] += weight * multiple
    den = [
        sum(v * c[k] for v, c in zip(denom_samples, cardinals, strict=True)) % p
        for k in range(7)
    ]
    expected = {tuple(row[0]): row[1:] for row in output["rows"]}
    if len(expected) != len(output["rows"]) or set(expected) != set(
        map(tuple, matrix["ordered_six_line_labels"])
    ):
        raise ValueError("missing, repeated or unknown daughter")
    comparisons = 0
    for label, num in zip(matrix["ordered_six_line_labels"], recovered, strict=True):
        columns = [
            col for jet in expected[tuple(label)] for col in zip(*jet, strict=True)
        ]
        for coeff, values in zip(num, columns, strict=True):
            vals = [residue(x, p) for x in values]
            for k, x in enumerate(coeff):
                if (sum(den[j] * vals[k - j] for j in range(k + 1)) - x) % p:
                    raise ValueError(
                        f"modular coefficient mismatch at {label}, epsilon^{k - 4}, p={p}"
                    )
                comparisons += 1
    return {
        "prime": p,
        "distinct_interpolation_nodes": nodes,
        "real_or_imaginary_residues": comparisons,
    }


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def reviewed_controls(packet, matrix, output):
    from copy import deepcopy
    from shared_nonplanar_requests import inputs, verify_contents
    from transfer_shared_mask223 import apply_matrix, check_and_pack

    for _, _, terms in matrix["rows"]:
        at_roots = {}
        for d, a, b, c in terms:
            if c % 2:
                raise ValueError("missing common integer factor in the scalar matrix")
            for r in (2, 3, 4, 5):
                key = (r, a, b)
                at_roots[key] = at_roots.get(key, 0) + c * r**d
        if any(at_roots.values()):
            raise ValueError("matrix numerator lacks the common dimension factor")
    sources, sectors, header = inputs()

    def rejected(call, reason):
        try:
            call()
        except ValueError as err:
            if reason in str(err):
                return True
            raise
        raise ValueError("a deliberate corruption passed")

    rows = packet["rows"]
    omitted = rejected(
        lambda: verify_contents({**packet, "rows": rows[1:]}, sources, sectors, header),
        "incomplete high-sector support",
    )
    swapped = list(rows)
    i = next(
        i
        for i, (_, a, b) in enumerate(rows)
        if a is not None and b is not None and a != b
    )
    w, a, b = rows[i]
    swapped[i] = [w, b, a]
    exchanged = rejected(
        lambda: verify_contents({**packet, "rows": swapped}, sources, sectors, header),
        "altered native weights",
    )
    altered = deepcopy(output)
    jet = altered["rows"][0][1][4]
    jet[0] = str(Fraction(jet[0]) + Fraction(1, 2**210))
    small = rejected(
        lambda: check_prime(packet, matrix, altered, 1000000007),
        "modular coefficient mismatch",
    )
    changed = deepcopy(packet)
    targets = {tuple(w) for w in matrix["ordered_targets"]}
    parent = next(r for r in changed["rows"] if tuple(r[0]) in targets)
    parent[1][2][0] += 1.0
    weights, labels, induced = apply_matrix(matrix, changed)
    large = rejected(
        lambda: check_and_pack(weights, labels, induced, changed),
        "disagrees with the individual graph",
    )
    return {
        "universally_divisible_matrix_cells": len(matrix["rows"]),
        "common_factor": "2*(D-2)*(D-3)*(D-4)*(D-5)",
        "omitted_word_rejected": omitted,
        "swapped_flavours_rejected": exchanged,
        "2^-210_daughter_change_rejected": small,
        "changed_parent_rejected": large,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packet", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--review-controls", action="store_true")
    args = p.parse_args()
    start = perf_counter()
    packet_raw = gzip.decompress(args.packet.read_bytes())
    packet = json.loads(packet_raw)
    output = load(args.output)
    matrix_raw = gzip.decompress(
        (F / "two-loop-gg-mask223-all-five-reduction.json.gz").read_bytes()
    )
    matrix = json.loads(matrix_raw)
    if (
        output["epsilon_orders"] != list(range(-4, 3))
        or packet["epsilon_orders"] != list(range(-2, 5))
        or packet["chart_coordinates"] != matrix["external_chart"]
        or packet["row_order"] != ["scalar_word", "n_l^0", "n_l^1"]
        or output["scalar_matrix_logical_sha256"]
        != hashlib.sha256(matrix_raw).hexdigest()
        or output["source_packet_logical_sha256"]
        != hashlib.sha256(packet_raw).hexdigest()
        or [r[0] for r in output["rows"]] != matrix["ordered_six_line_labels"]
        or output["row_order"] != packet["row_order"]
        or output["source"] != packet["source"]
        or output["chart"] != packet["chart"]
    ):
        raise ValueError("wrong signed source, chart, range or flavour order")
    ready = perf_counter()
    results = [
        check_prime(packet, matrix, output, prime) for prime in (1000000007, 2013265921)
    ]
    validated = perf_counter()
    extra = reviewed_controls(packet, matrix, output) if args.review_controls else None
    print(
        json.dumps(
            {
                "checks": results,
                "read_inputs_seconds": ready - start,
                "validation_seconds": validated - ready,
                **(
                    {
                        "review_controls": extra,
                        "review_controls_seconds": perf_counter() - validated,
                    }
                    if extra
                    else {}
                ),
            },
            indent=2,
        )
    )
