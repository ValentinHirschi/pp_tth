"""Independent rational extrapolation of the native physical regulator samples."""

import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import Chebyshev, chebvander


def complex_value(value):
    return complex(value["re"], value["im"])


def rational_laurent(samples, poles, window, numerator_degree, denominator_degree):
    selected = [row for row in samples if window[0] <= row["epsilon"] <= window[1]]
    epsilon = np.array([row["epsilon"] for row in selected])
    integrals = np.array([complex_value(row["value"]) for row in selected])
    leading = complex_value(poles["epsilon_minus3"])
    subleading = complex_value(poles["epsilon_minus2"])
    values = (epsilon**3 * integrals - leading - subleading * epsilon) / epsilon**2
    midpoint = (epsilon.max() + epsilon.min()) / 2
    half_range = (epsilon.max() - epsilon.min()) / 2
    x = (epsilon - midpoint) / half_range
    numerator = chebvander(x, numerator_degree)
    denominator_tail = chebvander(x, denominator_degree)[:, 1:]
    matrix = np.column_stack((numerator, -values[:, None] * denominator_tail))
    coeffs, _, rank, _ = np.linalg.lstsq(matrix, values, rcond=None)
    if rank != matrix.shape[1]:
        raise ValueError("rank-deficient rational regulator fit")
    p = Chebyshev(coeffs[: numerator_degree + 1])
    q = Chebyshev(np.r_[1.0, coeffs[numerator_degree + 1 :]])
    x0 = -midpoint / half_range
    finite = (p.deriv()(x0) * q(x0) - p(x0) * q.deriv()(x0)) / (half_range * q(x0) ** 2)
    return {"real": float(finite.real), "imaginary": float(finite.imag)}


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name(
        "two-loop-qq-pentagon-laurent.json"
    )
    data = json.loads(path.read_text())
    report = []
    for graph in data["graphs"]:
        grid = graph["grids"][-1]
        results = []
        for window in ((-0.21, -0.06), (-0.18, -0.05), (-0.16, -0.05), (-0.15, -0.061)):
            for numerator_degree, denominator_degree in ((4, 2), (4, 3), (5, 3)):
                finite = rational_laurent(
                    grid["samples"], graph["physical_analytic_leading_poles"],
                    window, numerator_degree, denominator_degree,
                )
                results.append({
                    "epsilon_window": window, "numerator_degree": numerator_degree,
                    "denominator_degree": denominator_degree, "finite": finite,
                })
        report.append({
            "graph": graph["graph"], "quadrature_order": grid["quadrature_order"],
            "rational_fits": results,
        })
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
