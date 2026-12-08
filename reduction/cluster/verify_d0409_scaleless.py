"""Certify scaleless sectors in the complete native D0409 numerator at the archived event."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isfinite, prod
from pathlib import Path

from replay_d0409_sector215 import read


def external_gram(chart):
    h, s, t13, t14, t23, t24 = map(Fraction, chart)
    top_pair = h + 2 - s - t13 - t14 - t23 - t24
    twice_gram = (
        (0, s, 1 - t13, 1 - t14),
        (s, 0, 1 - t23, 1 - t24),
        (1 - t13, 1 - t23, 2, top_pair),
        (1 - t14, 1 - t24, top_pair, 2),
    )
    return [[Fraction(v, 2) for v in row] for row in twice_gram]


def dot(a, b, gram):
    return sum(
        x * y * gram[i][j] for i, x in enumerate(a) for j, y in enumerate(b) if x and y
    )


def symanzik(edges, gram):
    """Construct U and F from the loop-flow minors, including the internal mass term."""
    first, second = {}, defaultdict(Fraction)

    def minor(i, j):
        a, b = edges[i]["loops"]
        c, d = edges[j]["loops"]
        return a * d - b * c

    for i, j in combinations(range(len(edges)), 2):
        weight = minor(i, j) ** 2
        if weight:
            first[i, j] = weight
            for k, edge in enumerate(edges):
                if not edge["massless"]:
                    second[tuple(sorted((i, j, k)))] += weight
    for i, j, k in combinations(range(len(edges)), 3):
        shifts = zip(
            edges[i]["shift"], edges[j]["shift"], edges[k]["shift"], strict=True
        )
        momentum = [
            minor(j, k) * a + minor(k, i) * b + minor(i, j) * c for a, b, c in shifts
        ]
        second[i, j, k] -= dot(momentum, momentum, gram)
    return first, {monomial: value for monomial, value in second.items() if value}


def complete_square(edges, gram, x):
    a = sum(z * e["loops"][0] ** 2 for z, e in zip(x, edges))
    b = sum(z * prod(e["loops"]) for z, e in zip(x, edges))
    c = sum(z * e["loops"][1] ** 2 for z, e in zip(x, edges))
    linear = [
        [
            sum(z * e["loops"][loop] * e["shift"][i] for z, e in zip(x, edges))
            for i in range(4)
        ]
        for loop in (0, 1)
    ]
    constant = sum(
        z * (int(not e["massless"]) - dot(e["shift"], e["shift"], gram))
        for z, e in zip(x, edges)
    )
    first = a * c - b * b
    second = (
        first * constant
        + c * dot(linear[0], linear[0], gram)
        - 2 * b * dot(linear[0], linear[1], gram)
        + a * dot(linear[1], linear[1], gram)
    )
    return first, second


def check_polynomials(edges, gram, first, second):
    # U is homogeneous of degree two and F of degree three. Singletons fix
    # pure powers, each pair fixes both mixed cubic powers, and each triple
    # fixes its remaining coefficient. These assignments determine every term.
    checks = 0
    for size in (1, 2, 3):
        for slots in combinations(range(len(edges)), size):
            for last in (1, 2) if size == 2 else (1,):
                x = [int(i in slots) for i in range(len(edges))]
                x[slots[-1]] = last
                values = tuple(
                    sum(
                        weight * prod(x[i] for i in term)
                        for term, weight in poly.items()
                    )
                    for poly in (first, second)
                )
                if values != complete_square(edges, gram, x):
                    raise ValueError(
                        f"Symanzik polynomials differ from square completion at {x}"
                    )
                checks += 1
    return checks


def scaling(monomials, slots):
    """Find rational weights for sum_i w_i x_i (dG/dx_i) = G by row reduction."""
    pivots = {}
    for term in monomials:
        row = [Fraction(term.count(i)) for i in slots] + [Fraction(1)]
        for i, basis in sorted(pivots.items()):
            if row[i]:
                factor = row[i]
                row = [x - factor * y for x, y in zip(row, basis, strict=True)]
        pivot = next((i for i, x in enumerate(row[:-1]) if x), None)
        if pivot is None:
            if row[-1]:
                return None
        else:
            pivots[pivot] = [x / row[pivot] for x in row]
    weights = [Fraction(0)] * len(slots)
    for i, row in sorted(pivots.items(), reverse=True):
        weights[i] = row[-1] - sum(
            c * w for c, w in zip(row[i + 1 : -1], weights[i + 1 :], strict=True)
        )
    if any(sum(weights[slots.index(i)] for i in term) != 1 for term in monomials):
        raise ValueError("scaling witness fails a monomial of U+F")
    return weights


def momentum_proof(edges, slots, gram):
    active = [edges[i] for i in slots]
    inner = [edge for edge in active if edge["loops"][1]]
    if not inner:
        return "free_inner_loop"
    if len(inner) == 1 and inner[0]["massless"]:
        return "massless_inner_tadpole"
    if len(inner) == 2 and all(e["massless"] for e in inner):
        a, b = inner
        k1, l1 = a["loops"]
        k2, l2 = b["loops"]
        delta = [l2 * x - l1 * y for x, y in zip(a["shift"], b["shift"], strict=True)]
        if l2 * k1 == l1 * k2 and dot(delta, delta, gram) == 0:
            return "null_inner_bubble"
    if any(not edge["massless"] for edge in active):
        return None
    # In the second frame k = K - p1. Every surviving denominator then depends
    # on only one null external momentum. Tensor numerators may use other vectors.
    for shift_k, beam, label in ((0, 0, "only_p1"), (1, 1, "only_p2_after_shift")):
        if gram[beam][beam] == 0 and all(
            entry == (edge["loops"][0] * shift_k if i == 0 else 0)
            for edge in active
            for i, entry in enumerate(edge["shift"])
            if i != beam
        ):
            return label
    return None


def verify(root):
    graph_path = root / "reduction/fixtures/two-loop-gg-d0409-source.json"
    numerator_path = root / "benchmarks/two-loop-D0409-uncut-scalar-numerator.json.gz"
    graph, numerator = read(graph_path), read(numerator_path)
    edges = sorted(
        (e for e in graph["native_graph"]["edges"] if not e["external"]),
        key=lambda e: e["edge"],
    )
    labels = [e["edge"] for e in edges]
    chart = graph["physical_point"]["coordinates"]
    if (
        labels != numerator["physical_edge_order"]
        or labels != list(range(5, 13))
        or graph["native_graph"]["edges"] != numerator["native_graph_edges"]
        or graph["physical_point"]["chart"] != ["h", "s", "t13", "t14", "t23", "t24"]
        or chart != numerator["exact_kinematic_chart"]
        or numerator["native_id"] != graph["native_graph"]["id"]
        or any(abs(e["pdg"]) != 6 for e in edges if not e["massless"])
    ):
        raise ValueError("native routing, masses or event disagree with the numerator")
    gram = external_gram(chart)
    first, second = symanzik(edges, gram)
    checked_polynomials = check_polynomials(edges, gram, first, second)
    powers = [tuple(r["powers"]) for r in numerator["rows"]]
    for row in numerator["rows"]:
        components = [
            (h, l)
            for high, low in zip(
                row["epsilon_coefficients"], row["epsilon_coefficients_low"], strict=True
            )
            for h, l in zip(high, low, strict=True)
        ]
        if any(not isfinite(h) or not isfinite(l) for h, l in components):
            raise ValueError("non-finite coefficient in the archived numerator")
        if all(h == -l for h, l in components):
            raise ValueError(
                "a word in the archived numerator has an identically zero coefficient"
            )
    if len(set(powers)) != len(powers) or any(
        len(row) != 11 or any(v > 0 for v in row[8:]) for row in powers
    ):
        raise ValueError("expected unique native integral words with polynomial ISPs")
    counts = Counter(tuple(i for i, v in enumerate(row[:8]) if v > 0) for row in powers)
    proven = []
    by_proof = Counter()
    covered = 0
    selected_faces = {
        tuple(i for i in range(8) if i != omitted) for omitted in (-1, 4, 7)
    }
    if not selected_faces.issubset(counts):
        raise ValueError("missing a sector of the signed native two-face projection")
    null_by_mask = {}
    for slots, count in sorted(counts.items()):
        support = [term for term in (*first, *second) if all(i in slots for i in term)]
        weights = scaling(support, slots)
        reason = momentum_proof(edges, slots, gram)
        if (weights is not None) != (reason is not None) or (not support) != (
            reason == "free_inner_loop"
        ):
            raise ValueError(
                f"momentum-space and parameter-space tests differ in {slots}"
            )
        null_by_mask[tuple(labels[i] for i in slots)] = reason is not None
        if slots in selected_faces:
            if reason:
                raise ValueError(
                    "signed contact result overlaps an identified scaleless sector"
                )
            covered += count
        if reason:
            by_proof[reason] += count
            proven.append(
                {
                    "native_edges": [labels[i] for i in slots],
                    "words": count,
                    "momentum_proof": reason,
                    "weighted_scaling": list(map(str, weights)) if support else None,
                }
            )
    # The three-line massive on-shell and timelike massless sunset integrals are known nonzero.
    if any(null_by_mask[mask] for mask in ((6, 10, 11), (7, 10, 11))):
        raise ValueError("a nonzero physical sunset was marked scaleless")
    total_zero = sum(by_proof.values())
    return {
        "graph": numerator["native_name"],
        "event": graph["physical_point"]["id"],
        "helicity": numerator["helicity_index"],
        "ordered_colour": numerator["ordered_colour_index"],
        "uncut_numerator_sha256": sha256(numerator_path.read_bytes()).hexdigest(),
        "graph_file_sha256": sha256(graph_path.read_bytes()).hexdigest(),
        "native_words": len(powers),
        "occupied_sectors": len(counts),
        "scaleless_sectors": len(proven),
        "zero_words": total_zero,
        "zero_words_by_proof": dict(sorted(by_proof.items())),
        "two_face_words": covered,
        "remaining_words": len(powers) - total_zero - covered,
        "remaining_sectors": len(counts) - len(proven) - len(selected_faces),
        "square_completion_determining_assignments": checked_polynomials,
        "scaleless_sector_certificates": proven,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root", nargs="?", type=Path, default=Path(__file__).resolve().parents[2]
    )
    args = parser.parse_args()
    print(json.dumps(verify(args.root), indent=2))
