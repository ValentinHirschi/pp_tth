"""Verify the two opposite massless boxes directly in their native spin and colour basis."""

import argparse
import hashlib
import json
from pathlib import Path
from random import Random
from time import perf_counter

import numpy as np


def light_box(path, name):
    with path.open() as stream:
        (report,) = (
            r
            for r in map(json.loads, stream)
            if r.get("stage") == "cartesian_and_transverse_polynomial"
            and r["native_graph"]["name"] == name
            and r["closed_quark_selection"] == "one light"
        )
    return report


def colour_word(graph):
    edges = graph["edges"]
    labels = {
        e["target"]: ("a", "b")[e["external_index"]]
        for e in edges
        if e["external_index"] in (0, 1)
    }
    labels.update(
        {e["target"]: {7: "c", 8: "d"}[e["edge"]] for e in edges if e["edge"] in (7, 8)}
    )
    (quarks,) = graph["closed_quark_edges"]
    following = {e["source"]: e["target"] for e in edges if e["edge"] in quarks}
    (vertex,) = (v for v, label in labels.items() if label == "a")
    order = []
    for _ in quarks:
        order.append(labels[vertex])
        vertex = following[vertex]
    if labels[vertex] != "a":
        raise ValueError("open quark trace")
    return "".join(order)


def check_routings(left, right):
    for key in (
        "point",
        "model_fingerprint",
        "training_dimensions",
        "held_out_spin_dimension",
    ):
        if left[key] != right[key]:
            raise ValueError(f"native settings differ in {key}")
    a, b = (r["native_graph"] for r in (left, right))
    (quarks,) = a["closed_quark_edges"]
    if b["closed_quark_edges"] != [quarks] or len(quarks) != 4:
        raise ValueError("closed paths differ")
    for x, y in zip(a["edges"], b["edges"], strict=True):
        for key in ("edge", "pdg", "massless", "external_index"):
            if x[key] != y[key]:
                raise ValueError(f"edge labels differ in {key}")
        rev = x["edge"] in quarks
        ends = (y["target"], y["source"]) if rev else (y["source"], y["target"])
        q = [x["loops"][0], -x["loops"][1], *x["shift"]]
        if (
            ends != (x["source"], x["target"])
            or [(-v if rev else v) for v in q] != y["loops"] + y["shift"]
        ):
            raise ValueError(f"edge {x['edge']} fails the native reversal")
    for report in (left, right):
        if report["check"].get("cubic_spin_degree", {}).get("maximum_degree") != 1:
            raise ValueError(
                "the two light boxes need their affine metric-routing certificates"
            )
    orders = [colour_word(g) for g in (a, b)]
    if orders != ["adbc", "acbd"]:
        raise ValueError("unexpected ordering on the light loop")
    return orders


def generators(n):
    matrices = []
    for i in range(n):
        for j in range(i + 1, n):
            real = np.zeros((n, n), complex)
            real[i, j] = real[j, i] = 0.5
            imag = np.zeros_like(real)
            imag[i, j], imag[j, i] = -0.5j, 0.5j
            matrices.extend((real, imag))
    for k in range(1, n):
        diag = np.zeros(n)
        diag[:k], diag[k] = 1, -k
        matrices.append(np.diag(diag) / np.sqrt(2 * k * (k + 1)))
    return np.array(matrices)


def colour_check(orders):
    errors = {}
    for n in range(2, 6):
        gen = generators(n)
        products = np.einsum("aij,bjk->abik", gen, gen, optimize=True)
        trace = np.einsum("abij,cdji->abcd", products, products, optimize=True)
        fierz = -(products + products.swapaxes(0, 1)) / (4 * n) + np.einsum(
            "ab,ij->abij", np.eye(n * n - 1), np.eye(n)
        ) / (8 * n * n)
        differences = [
            float(
                np.max(
                    abs(
                        np.einsum(word + ",dcij->abij", trace, products, optimize=True)
                        - fierz
                    )
                )
            )
            for word in orders
        ]
        if max(differences) > 6e-16:
            raise ValueError(
                "closed fundamental colour trace differs from Fierz contraction"
            )
        errors[n] = differences
    return errors


def clifford_trace(vectors):
    """Trace divided by tr(1), evaluated using the anticommutator in (+---...)."""
    if not vectors:
        return 1
    head = vectors[0]
    total = 0
    for j, v in enumerate(vectors[1:], 1):
        inner = head[0] * v[0] - sum(
            a * b for a, b in zip(head[1:], v[1:], strict=True)
        )
        total += (
            (-1) ** (j - 1) * inner * clifford_trace(vectors[1:j] + vectors[j + 1 :])
        )
    return total


def check_spin():
    rng = Random(11937)
    count = 0
    for dimension in (4, 6, 7, 8, 9):
        for _ in range(8):
            vectors = [
                tuple(rng.randrange(-3, 4) for _ in range(dimension)) for _ in range(8)
            ]
            # Reverse the four slashed propagator momenta along with the direction of the trace.
            backward = [vectors[0]] + [
                tuple(-v for v in vectors[i]) if i % 2 else vectors[i]
                for i in range(7, 0, -1)
            ]
            if clifford_trace(vectors) != clifford_trace(backward):
                raise ValueError("four-vector box spin trace changes under reversal")
            count += 1
    return count


def cartesian(path):
    coefficients = {}
    with path.open() as stream:
        for row in map(json.loads, stream):
            word = tuple(row["powers"])
            value = np.array(
                [
                    [[complex(z["re"], z["im"]) for z in hel] for hel in order]
                    for order in row["epsilon_coefficients"]
                ]
            )
            if (
                word in coefficients
                or len(word) != 11
                or value.shape != (3, 16, 3)
                or not np.isfinite(value).all()
            ):
                raise ValueError("malformed or duplicate Cartesian coefficient")
            coefficients[word] = value
    return coefficients


def affine_cartesian(path):
    coefficients = cartesian(path)
    largest_quadratic = max(float(abs(v[2]).max()) for v in coefficients.values())
    if largest_quadratic:
        # The native degree-one interpolation uses Ds=6,8, i.e. epsilon=-1,-2.
        for value in coefficients.values():
            value[0] -= 2 * value[2]
            value[1] -= 3 * value[2]
            value[2] = 0
    return coefficients, largest_quadratic


def compare_cartesian(paths):
    (left, left_raw), (right, right_raw) = map(affine_cartesian, paths)
    scale = np.zeros((3, 16, 3))
    residual = np.zeros_like(scale)
    unflipped = np.zeros_like(scale)
    words = left.keys() | right.keys()
    for word in words:
        a, b = left.get(word, 0), right.get(word, 0)
        # Flip the four components of loop 2 and mu12; mu11 and mu22 are unchanged.
        sign = (-1) ** (sum(word[4:8]) + word[9])
        scale = np.maximum(scale, np.maximum(abs(a), abs(b)))
        residual = np.maximum(residual, abs(b - sign * a))
        unflipped = np.maximum(unflipped, abs(b - a))
    error = (residual / np.maximum(1, scale)).max(axis=(1, 2))
    if max(error) > 1e-8 or unflipped[0].max() < 0.1 * scale[0].max():
        raise ValueError(
            f"native box reversal or negative control failed: {error.tolist()}"
        )
    return {
        "independent_Cartesian_input_sha256": [
            hashlib.sha256(p.read_bytes()).hexdigest() for p in paths
        ],
        "monomial_counts_left_right_union": [len(left), len(right), len(words)],
        "real_and_imaginary_components_compared": 2 * 3 * 16 * 3 * len(words),
        "real_and_imaginary_components_at_affine_orders": 2 * 2 * 16 * 3 * len(words),
        "degree_two_components_zero_by_certificate": 2 * 16 * 3 * len(words),
        "quadratic_input_maximum_before_conversion": [left_raw, right_raw],
        "absolute_difference_by_regulator_order": residual.max(axis=(1, 2)).tolist(),
        "largest_coefficient_by_regulator_order": scale.max(axis=(1, 2)).tolist(),
        "max_difference_scaled_per_spin_colour_and_regulator_order": error.tolist(),
        "no_loop_reversal_max_absolute_difference": float(unflipped.max()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("D0937_native_report", type=Path)
    parser.add_argument("D0939_native_report", type=Path)
    parser.add_argument("D0937_weights", type=Path)
    parser.add_argument("D0939_weights", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    reports = [
        light_box(p, n)
        for p, n in (
            (args.D0937_native_report, "D0937"),
            (args.D0939_native_report, "D0939"),
        )
    ]
    order = check_routings(*reports)
    result = {
        "closed_loop_orders": order,
        "native_edges_checked": len(reports[0]["native_graph"]["edges"]),
        "componentwise_colour_residual_against_Fierz": colour_check(order),
        "exact_spin_trace_comparisons": check_spin(),
        "numerator_comparison": compare_cartesian(
            (args.D0937_weights, args.D0939_weights)
        ),
    }
    print(
        json.dumps(
            {**result, "seconds_including_inputs": perf_counter() - start}, indent=2
        )
    )
