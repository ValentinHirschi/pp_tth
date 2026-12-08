"""Reconstruct both four-line graph sums using the two top crossings of T1 rows 1, 2 and 3."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp
from build_massless_four_line import F, inputs
from evaluate_massless_four_line import jet_mul
from evaluate_three_line_sunsets import POINTS, text_pair
from on_shell_four_line import corner
from project_bubble_tensors import coefficients, point_kernels, surface
from sunset_integrals import number
from verify_massless_four_published import master_data, unrounded_sum
from verify_three_line_sunsets import cauchy, massive_integral, relative


def series_product(a, b, n=5):
    return [
        sum(a[i] * b[k - i] for i in range(k + 1) if i < len(a) and k - i < len(b))
        for k in range(n)
    ]


def linear_denominator(a, b):
    return [(-Q(b, a)) ** k / a for k in range(5)]


def canonical_coefficients(z):
    """Rows multiply canonical T1 values to give epsilon² times the four-line and sunset masters."""
    inv2 = linear_denominator(1, -2)
    norm = series_product(inv2, linear_denominator(1, -3))
    divide = linear_denominator(2, -3)
    if z == 1:
        four = [a / 2 for a in norm]
        return {1: (four, series_product(four, series_product((2, -8), divide)))}
    base = series_product((2, -(7 + z)), divide)
    extra = series_product(inv2, divide)
    linear = {}
    for row, factor in ((2, Q(1, 2)), (3, -1 / z)):
        four = [factor * a for a in norm]
        three = series_product(four, base)
        if row == 3:
            three = [a + 2 * (1 - z) / z * b for a, b in zip(three, extra, strict=True)]
        linear[row] = (four, three)
    return linear


def transported_sum(coefficients_by_row, sources, boundary, count):
    total = [mp.mpc(0) for _ in range(count)]
    error = [mp.mpf(0) for _ in range(count)]
    for (orientation, row), coefficients_for_row in coefficients_by_row.items():
        value, uncertainty = master_data(sources[orientation], row, boundary)
        for i, z in enumerate(series_product(coefficients_for_row, value, count)):
            total[i] += z
            error[i] += sum(
                abs(coefficients_for_row[j]) * uncertainty[i - j] for j in range(i + 1)
            )
    return total, error


def check_with_errors(observed, expected, errors, floor="1e-54"):
    gaps = [abs(a - b) for a, b in zip(observed, expected, strict=True)]
    for gap, a, uncertainty in zip(gaps, expected, errors, strict=True):
        if gap > 2 * uncertainty + mp.mpf(floor) * max(1, abs(a)):
            raise ValueError(
                f"Transport residual {gap} exceeds estimated uncertainty {uncertainty}"
            )
    return gaps


def endpoint_check(doc, sources, analytic, graphs):
    coords = tuple(map(Q, sources["original"]["native_event"]["coordinates"]))
    masters, kernels = point_kernels(doc, (Q(1), *coords))
    grouped = {g: {} for g in graphs}
    for g, (chart, sha, _) in graphs.items():
        if tuple(map(Q, chart)) != coords or doc["graphs"][g] != sha:
            raise ValueError("Graph numerator and T1 endpoint differ")
    phases = [mp.exp(2j * mp.pi * k / 24) for k in range(24)]
    radius = mp.mpf(".0004")
    eps = [radius * p for p in phases]
    checked = set()
    word_checks = master_checks = 0
    master_gap = tensor_gap = mp.mpf(0)
    for sector in doc["sectors"]:
        z, polys = surface(sector, (Q(1), *coords))
        orientation = "complementary" if sector["mask"] == 102 else "original"
        v12, _, _, _, _, top_mass, h = map(
            Q, sources[orientation]["top_crossed_paper_chart"]
        )
        if top_mass != 1 or (z != 1 and z != top_mass + h + v12):
            raise ValueError(
                "The native momentum and transported T1 scalar virtuality differ"
            )
        matrix = {
            (orientation, row): tuple(tuple(map(number, jet)) for jet in pair)
            for row, pair in canonical_coefficients(z).items()
        }
        if (orientation, z) not in checked:
            checked.add((orientation, z))
            virtuality = number(z)
            scalar_samples = (
                [e**2 * corner(virtuality, e) for e in eps],
                [e**2 * massive_integral(1, 1, 1, virtuality, e) for e in eps],
            )
            for index, samples in enumerate(scalar_samples):
                expected = cauchy(samples, phases, radius, 4)
                coeff = {key: pair[index] for key, pair in matrix.items()}
                for source in ("primary", "alternate"):
                    actual, errors = transported_sum(coeff, sources, source, 5)
                    check_with_errors(actual, expected, errors)
                    master_gap = max(
                        master_gap,
                        *(
                            relative(a, b)
                            for a, b in zip(actual, expected, strict=True)
                        ),
                    )
                    master_checks += 5
        i0, i1 = masters[z]
        for word, poly in polys.items():
            a, b = (tuple(map(number, r)) for r in coefficients(poly, z))
            word_coeff = {
                key: [v + w for v, w in zip(jet_mul(a, c), jet_mul(b, d), strict=True)]
                for key, (c, d) in matrix.items()
            }
            expected = [
                v + w for v, w in zip(jet_mul(a, i0), jet_mul(b, i1), strict=True)
            ]
            for source in ("primary", "alternate"):
                actual, errors = transported_sum(word_coeff, sources, source, 3)
                check_with_errors(actual, expected, errors)
                tensor_gap = max(
                    tensor_gap,
                    *(relative(x, y) for x, y in zip(actual, expected, strict=True)),
                )
                word_checks += 3
            for g, (_, _, weights) in graphs.items():
                regulator = [mp.mpc(*weights[word][i]) for i in range(3)]
                for key, c in word_coeff.items():
                    accum = grouped[g].setdefault(key, [mp.mpc(0)] * 3)
                    for i, val in enumerate(jet_mul(regulator, c)):
                        accum[i] += val
    out = {
        "scalar_comparisons_through_weight_four": master_checks,
        "max_scaled_scalar_difference": mp.nstr(master_gap, 12),
        "individual_tensor_coefficients_checked": word_checks,
        "max_scaled_tensor_difference": mp.nstr(tensor_gap, 12),
    }
    on_shell = cauchy(
        [2 * e**2 * (1 - 2 * e) * (1 - 3 * e) * corner(1, e) for e in eps],
        phases,
        radius,
        4,
    )
    for source in ("primary", "alternate"):
        data, errors = master_data(sources["complementary"], 1, source)
        check_with_errors(data, on_shell, errors)
    out["additional_complementary_on_shell_anchor_checks"] = 2 * len(on_shell)
    if graphs:
        signed = {}
        for g, coeff in grouped.items():
            ref = unrounded_sum(
                graphs[g][2], kernels, analytic["signed"][g]["signed_laurent"]
            )
            signed[g] = {}
            for source in ("primary", "alternate"):
                values, errors = transported_sum(coeff, sources, source, 3)
                gaps = check_with_errors(values, ref, errors, "1e-70")
                signed[g][source] = {
                    "signed_laurent": list(map(text_pair, values)),
                    "absolute_difference_from_analytic": [mp.nstr(x, 12) for x in gaps],
                    "propagated_scalar_error_estimate": [
                        mp.nstr(x, 12) for x in errors
                    ],
                }
        out["signed_graphs"] = signed
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--crossed", type=Path, default=F / "two-loop-gg-coincident-crossed-T1.json"
    )
    args = p.parse_args()
    mp.mp.dps = 80
    raw = gzip.decompress(
        (F / "two-loop-gg-coincident-two-master.json.gz").read_bytes()
    )
    table = json.loads(raw)
    phys = json.loads(
        (F / "two-loop-gg-coincident-two-master-physical.json").read_bytes()
    )
    if hashlib.sha256(raw).hexdigest() != phys["uncompressed_projector_sha256"]:
        raise ValueError("Physical reference and symbolic projector differ")
    crossings = json.loads(args.crossed.read_bytes())["points"]
    graphs, _ = inputs({q["mask"] for q in table["sectors"]})
    result = {
        "scope": "Three T1 rows at the two top crossings. Common transported entries are combined before propagating numerical errors. Signed graph weights exist at 500 GeV only.",
        "points": {},
    }
    for name, path in POINTS:
        raw = path.read_bytes()
        original = json.loads(raw)
        crossed = crossings[name]
        h, s, t13, t14, t23, t24 = original["native_event"]["coordinates"]
        expected_event = {
            **original["native_event"],
            "coordinates": [h, s, t14, t13, t24, t23],
        }
        if (
            crossed["original_endpoint_sha256"] != hashlib.sha256(raw).hexdigest()
            or crossed["top_crossed_paper_chart"] != original["native_paper_chart"]
            or crossed["complementary_native_event"] != expected_event
        ):
            raise ValueError("Complementary T1 endpoint provenance differs")
        for endpoint in (original, crossed):
            if [b["source"] for b in endpoint["sources"]] != ["s4", "s0"] or not all(
                b["all_physical_destination_sheets_checked"]
                for b in endpoint["sources"]
            ):
                raise ValueError(
                    "Invalid T1 boundary ordering or unverified physical sheet"
                )
        result["points"][name] = endpoint_check(
            table,
            {"original": original, "complementary": crossed},
            {
                "points": phys["points"][name],
                "signed": phys["signed_graphs_at_500_GeV"],
            },
            graphs if name == "500_GeV" else {},
        )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
