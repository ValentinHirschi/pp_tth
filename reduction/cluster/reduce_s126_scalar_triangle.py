"""Integrate the inner scalar triangle of native sector 222 for both physical graph sources."""

import argparse
import gzip
import json
from collections import Counter
from functools import cache
from math import comb, factorial
from pathlib import Path
from time import perf_counter

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
EPS, X, Y = sp.symbols("eps x y")


def sector_targets(graph):
    fx = ROOT / "reduction/fixtures"

    def read(tag):
        with gzip.open(fx / f"two-loop-gg-{graph}-{tag}.json.gz", "rt") as handle:
            return json.load(handle)

    upper, seven = read("complete-native-physical"), read("mask223-physical")
    if upper["source_graph"] != seven["graph"] or any(
        upper[k] != seven[k] for k in ("chart", "colour", "helicity")
    ):
        raise ValueError(
            "the two inputs must have the same graph, point, colour and helicity"
        )
    old = upper["exact_uncut"]["uncut_physical_laurent"][
        "top_and_proper_laurent_weights_binary64"
    ]
    rows = {tuple(r[0]) for r in old}
    rows.update(map(tuple, seven["triangular_ledger"]["unweighted_terminal_labels"]))
    sector = [
        n for n in rows if sum(1 << i for i, v in enumerate(n[:8]) if v > 0) == 222
    ]
    return upper["source_graph"], sector


def requests(graph):
    graph_id, sector = sector_targets(graph)
    scalar = sorted(n for n in sector if n[5] == n[8] == n[9] == 0)
    return {
        "source_graph": graph_id,
        "sector_targets": len(sector),
        "scalar_targets": len(scalar),
        "remaining_inner_tensor_targets": len(sector) - len(scalar),
        "ordered_signed_scalar_targets": scalar,
    }


def bubble(a, b, invariant):
    if min(a, b) == 0:
        return sp.Integer(0)
    n = a + b
    return sp.cancel(
        (-1) ** n
        * sp.rf(EPS, n - 2)
        * sp.rf(1 - EPS, 1 - a)
        * sp.rf(1 - EPS, 1 - b)
        * invariant ** (2 - n)
        / (factorial(a - 1) * factorial(b - 1) * sp.rf(2 - 2 * EPS, 2 - n))
    )


def prefactor(a, b, c):
    n = a + b + c
    return sp.cancel(
        (-1) ** n
        * sp.rf(EPS, n - 2)
        * sp.rf(1 - EPS, 1 - a - b)
        * sp.rf(1 - EPS, 1 - c)
        / (
            factorial(a - 1)
            * factorial(b - 1)
            * factorial(c - 1)
            * sp.rf(2 - 2 * EPS, 2 - n)
        )
    )


@cache
def coefficients(a, b, c):
    """Coefficients of B11 at x and y. All three pinches have ordinary bubble values."""
    if a == 0:
        return 0, bubble(b, c, Y)
    if b == 0:
        return bubble(a, c, X), 0
    if c == 0:
        return 0, 0
    n = a + b + c
    left = right = 0
    for s in range(b):
        j = a - 1 + s
        weight = (-1) ** s * comb(b - 1, s) / (X - Y) ** (j + 1)
        for r in range(j + 1):
            power = r + 3 - n
            term = weight * comb(j, r) * (-Y) ** (j - r) / (power - EPS)
            left += term * X**power
            right -= term * Y**power
    k = prefactor(a, b, c)
    return sp.factor(left * k), sp.factor(right * k)


def ordinary_checks(a, b, c):
    # Contract the loop derivative with the momentum of each of the three lines.
    # The null A–B interval drops out. The A–C and B–C intervals are -x, -y.
    n = (a, b, c)
    intervals = ((0, 0, -X), (0, 0, -Y), (-X, -Y, 0))
    for centre in range(3):
        terms = [(4 - 2 * EPS - sum(n) - n[centre], coefficients(*n))]
        for line in range(3):
            if line == centre:
                continue
            raised = list(n)
            raised[line] += 1
            pinched = raised.copy()
            pinched[centre] -= 1
            terms.append((-n[line], coefficients(*pinched)))
            if intervals[centre][line] != 0:
                terms.append((n[line] * intervals[centre][line], coefficients(*raised)))
        for component in range(2):
            if sp.cancel(sum(weight * row[component] for weight, row in terms)) != 0:
                raise ValueError(
                    f"ordinary triangle IBP failed for {n}, centre {centre}"
                )


def quadrature(a, b, c, equal, coeffs):
    # In this convergent dimension half-integer endpoint powers become smooth
    # under z=sin(theta)^2. Integrate both Feynman parameters independently.
    half_d = max(a + b, c) + mp.mpf("0.5")
    e, nu, n = 2 - half_d, a + b + c - half_d, a + b + c
    beta_integral = mp.quad(
        lambda t: (
            2 * mp.sin(t) ** (2 * (c - nu) - 1) * mp.cos(t) ** (2 * (a + b - nu) - 1)
        ),
        [0, mp.pi / 2],
    )
    normalization = (
        (-1) ** n
        * mp.gamma(nu)
        / (factorial(a - 1) * factorial(b - 1) * factorial(c - 1))
    )
    bubble0 = mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
    f = sp.lambdify((EPS, X, Y), coeffs, "mpmath")
    coincident = sp.lambdify((EPS, X), equal, "mpmath")
    points = [
        (mp.mpf(5) / 3, mp.mpf(11) / 7),
        (mp.mpc(2, -1) / 3, mp.mpc(-7, -1) / 4),
        (mp.mpf(4) / 3, mp.mpf(4) / 3),
    ]
    worst = mp.mpf(0)
    for x, y in points:
        direct = (
            normalization
            * beta_integral
            * mp.quad(
                lambda t: (
                    t ** (a - 1) * (1 - t) ** (b - 1) * (t * x + (1 - t) * y) ** (-nu)
                ),
                [0, mp.mpf("0.5"), 1],
            )
        )
        if x == y:
            analytic = coincident(e, x) * bubble0 * x ** (-e)
        else:
            u, v = f(e, x, y)
            analytic = bubble0 * (u * x ** (-e) + v * y ** (-e))
        worst = max(worst, abs(analytic - direct) / max(1, abs(direct)))
    if worst > mp.mpf("1e-44"):
        raise ValueError(f"Feynman-parameter check failed for {(a, b, c)}: {worst}")
    return worst


def run(timings):
    start = perf_counter()
    graphs = {g: requests(g) for g in ("d0937", "d0496")}
    histograms = {
        g: Counter(n[2:5] for n in data["ordered_signed_scalar_targets"])
        for g, data in graphs.items()
    }
    keys = sorted(set().union(*histograms.values()))
    rows, errors = [], []
    timings.update(
        source_selection_seconds=perf_counter() - start,
        symbolic_build_seconds=0.0,
        exact_IBP_validation_seconds=0.0,
        quadrature_validation_seconds=0.0,
    )
    mp.mp.dps = 62
    for a, b, c in keys:
        t = perf_counter()
        coeffs = coefficients(a, b, c)
        equal = sp.factor(
            prefactor(a, b, c)
            * sp.Rational(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))
            * X ** (2 - a - b - c)
        )
        timings["symbolic_build_seconds"] += perf_counter() - t
        t = perf_counter()
        ordinary_checks(a, b, c)
        timings["exact_IBP_validation_seconds"] += perf_counter() - t
        t = perf_counter()
        errors.append(quadrature(a, b, c, equal, coeffs))
        timings["quadrature_validation_seconds"] += perf_counter() - t
        rows.append(
            {
                "inner_powers_A_B_C": [a, b, c],
                "physical_targets": {g: h[a, b, c] for g, h in histograms.items()},
                "B11_x_coefficient": str(coeffs[0]),
                "B11_y_coefficient": str(coeffs[1]),
                "coincident_B11_x_coefficient": str(equal),
            }
        )
    return {
        "native_mask": 222,
        "paper_T1_sector": 126,
        "dimension": "4-2*eps",
        "x": "-(l-p1)^2-i0",
        "y": "-(l-p1-p2)^2-i0",
        "scalar_bubble": "gamma(eps)*gamma(1-eps)^2/gamma(2-2*eps) * x^(-eps)",
        "scope": "Inner k integration only. Keep the original signed outer powers and all five external invariants.",
        "graphs": graphs,
        "integration_rules": rows,
        "divergence_identities": 3 * len(keys),
        "exact_independent_bubble_coefficient_residuals": 6 * len(keys),
        "parameter_quadratures": 3 * len(keys),
        "quadrature_digits": mp.mp.dps,
        "largest_scaled_quadrature_difference": mp.nstr(max(errors), 5),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--timings", type=Path, help="write phase timings to a separate JSON file"
    )
    args = parser.parse_args()
    timing = {}
    start = perf_counter()
    print(json.dumps(run(timing), indent=2))
    timing["selection_build_validation_and_encoding_seconds"] = perf_counter() - start
    if args.timings:
        args.timings.write_text(json.dumps(timing, indent=2) + "\n")
