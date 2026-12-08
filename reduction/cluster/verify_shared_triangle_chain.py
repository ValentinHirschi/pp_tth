"""Prove the regulator functions against the separate scalar matrices at determining rational nodes."""

import argparse
import gzip
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import lcm, prod
from pathlib import Path
from time import perf_counter

from shared_nonplanar_requests import mask
from shared_triangle_chain import (
    SIX,
    SOURCES,
    F,
    load_sources,
    path_denominator,
    read_gzip,
)

EMPTY = (Q(0),) * 4


def value(coeff, x):
    result = 0
    for c in reversed(coeff):
        result = result * x + c
    return result


def prepare_matrix(table, chart, label_field):
    keys = {(a, b) for _, _, terms in table["rows"] for _, a, b, _ in terms}
    mon = {(a, b): Q(chart[3]) ** a * Q(chart[4]) ** b for a, b in keys}
    scale = lcm(*(v.denominator for v in mon.values()))
    mon = {k: int(v * scale) for k, v in mon.items()}
    polys, cells = {}, []
    for src, dest, terms in table["rows"]:
        coeff = [0] * (1 + max(t[0] for t in terms))
        for d, a, b, c in terms:
            coeff[d] += c * mon[a, b]
        key = tuple(coeff)
        cells.append((src, dest, polys.setdefault(key, len(polys))))
    spec = table["global_denominator"]
    shifts = {int(k): v for k, v in spec["D_plus_shift_multiplicities"].items()}
    if any(len(p) - 1 > sum(shifts.values()) for p in polys):
        raise ValueError("the numerator exceeds the matrix degree bound")
    return (
        list(map(tuple, table["ordered_targets"])),
        list(map(tuple, table[label_field])),
        cells,
        list(polys),
        scale * spec["factor"],
        shifts,
    )


def apply_table(weights, table, e):
    targets, labels, cells, polynomials, scale, shifts = table
    d = 4 - 2 * e
    ins = [weights.get(w, EMPTY) for w in targets]
    common = lcm(*(v.denominator for row in ins for v in row))
    cols = [[v.numerator * (common // v.denominator) for v in row] for row in ins]
    den = common * scale * prod((d + k) ** m for k, m in shifts.items())
    if not den:
        raise ValueError("singular exact probe")
    coeff = [value(poly, d) for poly in polynomials]
    accumulated = [[0] * 4 for _ in labels]
    for i, j, k in cells:
        out = accumulated[j]
        c = coeff[k]
        for n, v in enumerate(cols[i]):
            out[n] += c * v
    for w, row in zip(labels, accumulated, strict=True):
        old = weights.get(w, EMPTY)
        weights[w] = tuple(Q(v, den) + a for v, a in zip(row, old, strict=True))


def source_at(sources, upper, retained, e):
    weights = {}
    for w in retained:
        row = []
        for group in sources:
            row.extend(
                tuple(value(col, e) for col in zip(*group[w], strict=True))
                if w in group
                else (0, 0)
            )
        if any(row):
            weights[w] = row
    for seed, terms in upper:
        if seed not in weights:
            continue
        row = weights.pop(seed)
        a, b = terms[seed]
        pivot = a + b * e
        for w, (c, s) in terms.items():
            if w == seed or w not in retained:
                continue
            factor = -(c + s * e) / pivot
            weights[w] = tuple(
                x + y * factor for x, y in zip(weights.get(w, EMPTY), row, strict=True)
            )
    return weights


def check_source_degree(sources):
    for weights in sources:
        for word, coeffs in weights.items():
            if any(any(c) for c in coeffs[2:]):
                raise ValueError(
                    f"raw numerator exceeds first degree in epsilon at {word}"
                )


def five_denominator_bound(seven, six, upper_certificates, upper):
    # The eight-line upper source has its own certified denominator and degree.
    certs = [
        (
            list(map(Q, u["common_denominator_epsilon_low_to_high"])),
            u["bounded_numerator_degree"],
        )
        for u in upper_certificates
    ]
    if len(certs) != len(SOURCES) or any(c != certs[0] for c in certs):
        raise ValueError("the two graph-specific upper degree certificates differ")
    coeff, degree = certs[0]
    if degree > len(coeff) or not coeff[-1]:
        raise ValueError("upper numerator degree exceeds denominator degree plus one")
    pivots = [Q(1)]
    for root, count in path_denominator(upper):
        for _ in range(count):
            pivots = [
                a - root * b for a, b in zip([0, *pivots], [*pivots, 0], strict=True)
            ]
    if pivots != [v / coeff[-1] for v in coeff]:
        raise ValueError("upper certificate does not match the ordinary pivot factors")
    den_roots = Counter()
    for shift, m in seven[-1].items():
        den_roots[Q(4 + shift, 2)] += m
    lower = Counter()
    for table in six:
        lower |= Counter({Q(4 + k, 2): m for k, m in table[-1].items()})
    return coeff, den_roots + lower


def certify_degrees(output, upper_polynomial, matrix_roots):
    bound = matrix_roots.copy()
    factors = output["epsilon_factors_constant_then_linear"]
    # Factor the independent upper denominator before checking that each
    # archived denominator divides the same common product.
    upper = upper_polynomial[:]
    for a, b in factors:
        root = Q(-a, b)
        while len(upper) > 1 and value(upper, root) == 0:
            q = []
            for c in reversed(upper[1:]):
                q.append(c + (q[-1] * root if q else 0))
            upper = q[::-1]
            bound[root] += 1
    if len(upper) != 1:
        raise ValueError("unaccounted upper denominator factor")
    for group in ("six_line_weights_after_223", "five_line_weights_after_95_159_221"):
        for w, powers, *jets in output[group]:
            if len(powers) != len(factors) or any(
                not 0 <= n <= bound[Q(-a, b)]
                for n, (a, b) in zip(powers, factors, strict=True)
            ):
                raise ValueError(f"denominator outside independent bound at {w}")
            if any(
                d <= 0 or len(poly) - 1 > sum(powers) + 1
                for pair in jets
                for d, poly in pair
            ):
                raise ValueError(f"numerator degree outside bound at {w}")
    return sum(bound.values()) + 1


def compare(weights, rows, factors, e):
    vals = [a + b * e for a, b in factors]
    denominators = {}
    for w, powers, *jets in rows:
        key = tuple(powers)
        if key not in denominators:
            denominators[key] = prod(v**k for k, v in zip(key, vals, strict=True))
        den = denominators[key]
        if not den:
            raise ValueError(f"singular comparison at epsilon={e} for {w}")
        expected = weights[tuple(w)]
        for ref, (scale, poly) in zip(expected, (*jets[0], *jets[1]), strict=True):
            if ref.numerator * scale * den != ref.denominator * value(poly, e):
                raise ValueError(f"exact coefficient mismatch at epsilon={e} for {w}")


def rust_checks(output, sources):
    rows = {
        tuple(w): (powers, parts)
        for w, powers, *parts in output["five_line_weights_after_95_159_221"]
    }
    checks, distinct, by_flavour = 0, 0, {}
    for i, (graph, flavour) in enumerate(SOURCES):
        reference, _ = read_gzip(
            F / f"two-loop-gg-{graph}-mask223-six-to-five-weights.json.gz"
        )
        if (
            reference["graph"],
            reference["chart"],
            reference["colour"],
            reference["helicity"],
        ) != (output["sources"][flavour]["native_id"], output["chart"], 2, 11):
            raise ValueError("wrong independent graph reference")
        largest = 0.0
        for sample in reference["weights"]:
            e = Q(sample["epsilon"])
            if Q(sample["D"]) != 4 - 2 * e or {
                tuple(r[0]) for r in sample["five_line_weights"]
            } != set(rows):
                raise ValueError("independent five-line support or dimension differs")
            vals = [
                a + b * e for a, b in output["epsilon_factors_constant_then_linear"]
            ]
            den_by_powers = {}
            for w, induced, total in sample["five_line_weights"]:
                w = tuple(w)
                powers, parts = rows[w]
                key = tuple(powers)
                if key not in den_by_powers:
                    den_by_powers[key] = prod(
                        v**k for k, v in zip(key, vals, strict=True)
                    )
                got = [
                    value(poly, e) / (scale * den_by_powers[key])
                    for scale, poly in parts[i]
                ]
                base = [
                    value(col, e)
                    for col in zip(*sources[i].get(w, [(0, 0)]), strict=True)
                ]
                distinct += 1 + int(any(base))
                for want, actual in (
                    (total, got),
                    (induced, [v - b for v, b in zip(got, base, strict=True)]),
                ):
                    diff = abs(
                        complex(
                            *(
                                float(v - Q(r))
                                for v, r in zip(actual, want, strict=True)
                            )
                        )
                    ) / max(1, abs(complex(*want)))
                    largest = max(largest, diff)
                    checks += 1
        by_flavour[flavour] = largest
    if max(by_flavour.values()) > 1e-13:
        raise ValueError("independent Rust graph sample does not reproduce")
    return {
        "induced_and_recombined_complex_comparisons": checks,
        "comparisons_after_counting_equal_induced_and_total_once_per_word_and_dimension": distinct,
        "max_scaled_difference": by_flavour,
    }


def scalar_point(tables, file):
    endpoint = json.loads(file.read_bytes())
    chart = endpoint["native_event"]["coordinates"]
    if Q(chart[0]) != Q(1562500, 3003289):
        raise ValueError("unexpected mass ratio for the additional scalar probe")
    start = perf_counter()
    mats = [
        prepare_matrix(tables[str(m)], chart, "ordered_five_line_labels") for m in SIX
    ]
    ready = perf_counter()
    d = Q(34, 9)
    digest = hashlib.sha256()
    cells = 0
    for m, (_, _, rows, pool, scale, shifts) in zip(SIX, mats, strict=True):
        den = scale * prod((d + k) ** n for k, n in shifts.items())
        evaluated = [value(p, d) / den for p in pool]
        for i, j, k in rows:
            digest.update(f"{m} {i} {j} {evaluated[k]}\n".encode())
        cells += len(rows)
    return {
        "point": "fixed_mass_paper1",
        "chart": chart,
        "D": str(d),
        "epsilon": "1/9",
        "nonzero_matrix_cells_evaluated": cells,
        "ordered_rational_sha256": digest.hexdigest(),
        "kinematic_specialization_seconds": ready - start,
        "dimension_evaluation_and_digest_seconds": perf_counter() - ready,
    }


def verify(path):
    start = perf_counter()
    out = json.loads(gzip.decompress(path.read_bytes()))
    sources, chart, upper, meta = load_sources()
    check_source_degree(sources)
    if (
        out["schema"] != "ttH-shared-native-ordinary-triangle-chain-v1"
        or out["sources"] != meta
        or out["chart"] != chart
        or out["flavours"] != [key for _, key in SOURCES]
    ):
        raise ValueError("unexpected snapshot, flavour order or event")
    seven = prepare_matrix(
        read_gzip(F / "two-loop-gg-mask223-all-five-reduction.json.gz")[0],
        chart,
        "ordered_six_line_labels",
    )
    tables = read_gzip(F / "two-loop-gg-mask223-six-to-five-reduction.json.gz")[0][
        "tables"
    ]
    six = [
        prepare_matrix(tables[str(m)], chart, "ordered_five_line_labels") for m in SIX
    ]
    first, final = (
        out["six_line_weights_after_223"],
        out["five_line_weights_after_95_159_221"],
    )
    for rows, expected in (
        (first, set(seven[1])),
        (final, set.union(*(set(t[1]) for t in six))),
    ):
        if [tuple(row[0]) for row in rows] != sorted(expected):
            raise ValueError("misordered or missing daughter")
    retained = set.union(
        {w for w, _ in upper}, *(set(t[k]) for t in [seven, *six] for k in (0, 1))
    )
    if any(mask(w).bit_count() < 7 for _, row in upper for w in row):
        raise ValueError("the native five-line term also receives an eight-line source")
    bounds = five_denominator_bound(
        seven,
        six,
        [
            read_gzip(F / f"two-loop-gg-{graph}-complete-native-physical.json.gz")[0][
                "exact_uncut"
            ]["uncut_physical_laurent"]
            for graph, _ in SOURCES
        ],
        upper,
    )
    degree = certify_degrees(out, *bounds)
    setup = perf_counter()
    for e in range(-7, -7 - degree - 1, -1):
        weights = source_at(sources, upper, retained, e)
        apply_table(weights, seven, e)
        compare(weights, first, out["epsilon_factors_constant_then_linear"], e)
        for table in six:
            apply_table(weights, table, e)
        compare(weights, final, out["epsilon_factors_constant_then_linear"], e)
    verified = perf_counter()
    # Three external reference dimensions cannot detect this perturbation.
    # A determining node detects it without relying on floating point.
    from copy import deepcopy

    altered = deepcopy(final[0])
    poly = altered[2][0][1]
    perturb = (9, -129, 130, 2200)  # (20e-3)(10e+3)(11e-1)
    if any(value(perturb, x) != 0 for x in (Q(3, 20), Q(-3, 10), Q(1, 11))):
        raise ValueError("invalid mutation polynomial")
    poly.extend([0] * max(0, len(perturb) - len(poly)))
    for i, v in enumerate(perturb):
        poly[i] += v
    try:
        compare(weights, [altered], out["epsilon_factors_constant_then_linear"], e)
    except ValueError as exc:
        if "exact coefficient mismatch" not in str(exc):
            raise
    else:
        raise ValueError("missed a changed regulator coefficient")
    independent = rust_checks(out, sources)
    checked = perf_counter()
    from shared_triangle_chain import ROOT

    scalar = scalar_point(
        tables, ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"
    )
    return {
        "independent_common_denominator_degree": degree - 1,
        "polynomial_difference_degree_bound": degree,
        "distinct_exact_regulator_values": degree + 1,
        "first_epsilon": -7,
        "last_epsilon": e,
        "exact_real_and_imaginary_equalities": (degree + 1)
        * 4
        * (len(first) + len(final)),
        "mutation_vanishing_at_all_three_Rust_points_rejected": True,
        "Rust_graphs_at_three_dimensions": independent,
        "source_and_matrix_preparation_seconds": setup - start,
        "determining_rational_probes_seconds": verified - setup,
        "mutation_and_graph_reference_seconds": checked - verified,
        "separate_fixed_mass_scalar_point": scalar,
        "in_process_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("result", type=Path)
    print(json.dumps(verify(p.parse_args().result), indent=2))
