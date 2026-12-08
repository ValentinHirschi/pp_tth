"""Reassemble every direct four-massless-line singlet term using transported T1[4] and T1[20]."""

import gzip
import hashlib
import json
from fractions import Fraction

import mpmath as mp
from build_massless_four_line import F, inputs
from evaluate_massless_four_line import (
    coefficient_jet,
    iterated_scalar,
    jet_mul,
    outer_geometry,
)
from evaluate_massless_four_line import (
    endpoint as analytic_endpoint,
)
from evaluate_three_line_sunsets import POINTS, text_pair
from sunset_integrals import number
from verify_three_line_sunsets import cauchy, relative

# epsilon²(1-2epsilon)(1-3epsilon) I = sign * T1[row].
CANONICAL = {"triangle_unit": (20, 1), "bubble": (4, -1), "triangle_fractional": (4, 1)}
INVERSE_NORMALIZATION = (1, 5, 19)


def master_data(endpoint, row, source):
    entries = next(
        x["coefficients"] for x in endpoint["canonical"] if x["published_row"] == row
    )
    if [x["weight"] for x in entries] != list(range(5)):
        raise ValueError("Unexpected canonical weights")
    prefix = "" if source == "primary" else "alternate_"
    return (
        [mp.mpc(x[prefix + "re"], x[prefix + "im"]) for x in entries],
        [mp.mpf(x[source + "_error"]) for x in entries],
    )


def verify_endpoint(table, reference, endpoint, graphs):
    chart = tuple(map(Fraction, endpoint["native_event"]["coordinates"]))
    for graph, (coordinates, digest, _) in graphs.items():
        if (
            tuple(map(Fraction, coordinates)) != chart
            or table["graphs"][graph]["source_sha256"] != digest
        ):
            raise ValueError("Scalar and numerator provenance differ")
    phases = [mp.exp(2 * mp.pi * mp.j * k / 24) for k in range(24)]
    radius = mp.mpf(".0004")
    eps = [radius * v for v in phases]
    signed_weights = {g: {m: [mp.mpc(0)] * 3 for m in (4, 20)} for g in graphs}
    canonical_gap = raw_gap = mp.mpf(0)
    canonical_checks = raw_checks = 0
    mapping = {}
    for sector in table["sectors"]:
        if not sector["shape"]:
            continue
        mask = sector["mask"]
        geometry = outer_geometry(sector["slots"])
        master, sign = CANONICAL[geometry]
        mapping[mask] = [master, sign]
        direct = cauchy(
            [
                sign
                * e**2
                * (1 - 2 * e)
                * (1 - 3 * e)
                * iterated_scalar(geometry, number(chart[1]), e)
                for e in eps
            ],
            phases,
            radius,
            4,
        )
        for source in ("primary", "alternate"):
            values, errors = master_data(endpoint, master, source)
            for observed, expected, error in zip(direct, values, errors, strict=True):
                canonical_gap = max(canonical_gap, relative(observed, expected))
                if abs(observed - expected) > 2 * error + mp.mpf("1e-31") * max(
                    1, abs(observed)
                ):
                    raise ValueError(
                        f"T1[{master}] boundary transport differs from the scalar integral"
                    )
                canonical_checks += 1
            for x, pair in zip(
                jet_mul(INVERSE_NORMALIZATION, values),
                reference["unit_corners"][str(mask)],
                strict=True,
            ):
                raw_gap = max(raw_gap, relative(sign * x, mp.mpc(*pair)))
                raw_checks += 1
        if not graphs:
            continue
        for row in sector["rows"]:
            word = tuple(row["word"])
            projected = jet_mul(
                INVERSE_NORMALIZATION,
                tuple(map(number, coefficient_jet(row["coefficient"], chart))),
            )
            for graph, (_, _, weights) in graphs.items():
                if word not in weights:
                    continue
                numerator = [mp.mpc(*weights[word][i]) for i in range(3)]
                for j, v in enumerate(jet_mul(projected, numerator)):
                    signed_weights[graph][master][j] += sign * v
    return {
        "native_mask_to_published_row_and_sign": mapping,
        "scalar_comparisons_through_weight_four": canonical_checks,
        "max_scaled_canonical_difference": mp.nstr(canonical_gap, 12),
        "raw_corner_Laurent_comparisons": raw_checks,
        "max_scaled_raw_corner_difference": mp.nstr(raw_gap, 12),
    }, signed_weights


def unrounded_sum(weights, kernels, archived):
    total = [mp.mpc(0)] * 3
    for word, coefficients in weights.items():
        if word in kernels:
            for i, value in enumerate(
                jet_mul([mp.mpc(*coefficients[j]) for j in range(3)], kernels[word])
            ):
                total[i] += value
    if list(map(text_pair, total)) != archived:
        raise ValueError("Unrounded signed sum disagrees with the archived digits")
    return total


def signed_comparison(graphs, reference, endpoint):
    results = {}
    for graph, weights in graphs.items():
        expected = reference[graph]
        results[graph] = {}
        for source in ("primary", "alternate"):
            result = [mp.mpc(0)] * 3
            bound = [mp.mpf(0)] * 3
            for row, coeff in weights.items():
                value, error = master_data(endpoint, row, source)
                for j, z in enumerate(jet_mul(coeff, value)):
                    result[j] += z
                    bound[j] += sum(abs(coeff[j - i]) * error[i] for i in range(j + 1))
            diff = [abs(z - v) for z, v in zip(result, expected, strict=True)]
            if any(
                delta > tol + mp.mpf("1e-70") * max(1, abs(z))
                for delta, tol, z in zip(diff, bound, expected, strict=True)
            ):
                raise ValueError(
                    f"Signed {graph} differs from the {source} T1 prediction"
                )
            results[graph][source] = {
                "signed_laurent": [
                    [mp.nstr(z.real, 36), mp.nstr(z.imag, 36)] for z in result
                ],
                "absolute_difference_from_gamma_result": [mp.nstr(x, 12) for x in diff],
                "propagated_scalar_error_estimate": [mp.nstr(x, 12) for x in bound],
            }
    return results


def main():
    mp.mp.dps = 80
    raw = gzip.decompress(
        (F / "two-loop-gg-direct-four-line-massless.json.gz").read_bytes()
    )
    table = json.loads(raw)
    physical = json.loads(
        (F / "two-loop-gg-direct-four-line-massless-physical.json").read_bytes()
    )
    if hashlib.sha256(raw).hexdigest() != physical["uncompressed_table_sha256"]:
        raise ValueError("Massless tensor source differs from its signed archive")
    graph_inputs, _ = inputs()
    result = {
        "scope": "Direct four-massless-line terms with the archived rational tensor reduction and fixed 500 GeV fitted weights. The propagated scalar estimates combine common master coefficients before taking absolute values.",
        "physical_laurent_orders": [-2, -1, 0],
        "points": {},
    }
    for name, path in POINTS:
        data = path.read_bytes()
        endpoint = json.loads(data)
        reference = physical["points"][name]
        if reference["native_event"] != endpoint["native_event"]:
            raise ValueError("Transport and reference endpoint differ")
        check, weights = verify_endpoint(
            table, reference, endpoint, graph_inputs if name == "500_GeV" else {}
        )
        if mp.mpf(check["max_scaled_raw_corner_difference"]) > mp.mpf("1e-24"):
            raise ValueError("Unnormalized physical corner differs")
        result["points"][name] = {
            **check,
            "transport_sha256": hashlib.sha256(data).hexdigest(),
        }
        if weights:
            _, _, kernels = analytic_endpoint(table, endpoint)
            reference_sums = {
                g: unrounded_sum(
                    data[2],
                    kernels,
                    physical["signed_graphs_at_500_GeV"][g]["signed_laurent"],
                )
                for g, data in graph_inputs.items()
            }
            result["signed_reconstruction"] = signed_comparison(
                weights, reference_sums, endpoint
            )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
