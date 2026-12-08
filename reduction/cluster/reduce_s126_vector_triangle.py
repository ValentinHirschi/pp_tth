"""Integrate the first tensor moment of the native S126 triangle and check its Gram projection."""

import argparse
import json
from collections import Counter
from math import factorial
from pathlib import Path
from time import perf_counter

import mpmath as mp
import sympy as sp

from reduce_s126_scalar_triangle import (
    EPS,
    X,
    Y,
    coefficients,
    prefactor,
    sector_targets,
)


def vector_rule(a, b, c):
    # q = k-l+p2. After combining the three propagators, the mean of q is
    # alpha_A*p2 - alpha_C*(l-P). Each parameter raises a line in D+2.
    u, v = [], []
    for line, scale in enumerate((X, Y)):
        factor = scale / (2 * (3 - 2 * EPS))
        u.append(
            sp.factor(a * factor * coefficients(a + 1, b, c)[line].subs(EPS, EPS - 1))
        )
        v.append(
            sp.factor(-c * factor * coefficients(a, b, c + 1)[line].subs(EPS, EPS - 1))
        )
    n = a + b + c
    nu = n - 2 + EPS
    scalar_equal = (
        prefactor(a, b, c)
        * sp.Rational(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))
        * X ** (2 - n)
    )
    equal = [
        sp.factor(scalar_equal * a * (a + b - nu) / ((a + b) * (n - 2 * nu))),
        sp.factor(-scalar_equal * (c - nu) / (n - 2 * nu)),
    ]
    return u, v, equal


def check_gram(a, b, c, u, v):
    # Independently use 2 q.p2 = B-A and 2 q.(l-P) = C-B+y.
    gram = (Y - X) / 2
    scalar = coefficients(a, b, c)
    lower_a, lower_b, lower_c = (
        coefficients(a - 1, b, c),
        coefficients(a, b - 1, c),
        coefficients(a, b, c - 1),
    )
    for i in range(2):
        if sp.cancel(2 * gram * v[i] - lower_b[i] + lower_a[i]) != 0:
            raise ValueError("the p2 contraction disagrees with the scalar pinches")
        if (
            sp.cancel(
                2 * (gram * u[i] - Y * v[i]) - lower_c[i] + lower_b[i] - Y * scalar[i]
            )
            != 0
        ):
            raise ValueError("the (l-P) contraction disagrees with the scalar pinches")


def parameter_check(a, b, c, u, v, equal):
    n = a + b + c
    half_d = max(a + b, c) + mp.mpf("0.5")
    nu, e = n - half_d, 2 - half_d
    value = sp.lambdify((EPS, X, Y), [u, v], "mpmath")
    at_equal = sp.lambdify((EPS, X), equal, "mpmath")

    def z_integral(extra_z, extra_one_minus_z):
        return mp.quad(
            lambda t: (
                2
                * mp.sin(t) ** (2 * (c - nu + extra_z) - 1)
                * mp.cos(t) ** (2 * (a + b - nu + extra_one_minus_z) - 1)
            ),
            [0, mp.pi / 2],
        )

    z_u, z_v = z_integral(0, 1), -z_integral(1, 0)
    norm = (
        (-1) ** n
        * mp.gamma(nu)
        / (factorial(a - 1) * factorial(b - 1) * factorial(c - 1))
    )
    b11 = mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
    err = mp.mpf(0)
    for x, y in (
        (mp.mpf(2), mp.mpf(3)),
        (mp.mpc(2, -1) / 3, mp.mpc(-7, -1) / 4),
        (mp.mpf(2), mp.mpf(2)),
    ):

        def t_integral(extra_t):
            return mp.quad(
                lambda t: (
                    t ** (a - 1 + extra_t)
                    * (1 - t) ** (b - 1)
                    * (t * x + (1 - t) * y) ** (-nu)
                ),
                [0, mp.mpf("0.5"), 1],
            )

        reference = [norm * z_u * t_integral(1), norm * z_v * t_integral(0)]
        if x == y:
            actual = [z * b11 * x ** (-e) for z in at_equal(e, x)]
        else:
            actual = [
                b11 * (z[0] * x ** (-e) + z[1] * y ** (-e)) for z in value(e, x, y)
            ]
        for calc, direct in zip(actual, reference, strict=True):
            err = max(err, abs(calc - direct) / max(1, abs(direct)))
    if err > mp.mpf("1e-44"):
        raise ValueError("first-vector Feynman parameter moments do not agree")
    return err


def run(timings):
    mp.mp.dps = 62
    start = perf_counter()
    graphs, keys = {}, set()
    for graph in ("d0937", "d0496"):
        graph_id, sector = sector_targets(graph)
        degrees = Counter(-n[5] - n[8] - n[9] for n in sector)
        selected = sorted(n for n in sector if -n[5] - n[8] - n[9] == 1)
        scalar_count = sum(n[5] == n[8] == n[9] == 0 for n in sector)
        types = Counter(
            "k_squared" if n[5] else "k_dot_top" if n[8] else "k_dot_antitop"
            for n in selected
        )
        keys.update(n[2:5] for n in selected)
        graphs[graph] = {
            "graph": graph_id,
            "scalar_targets": scalar_count,
            "first_moment_targets": len(selected),
            "types": dict(sorted(types.items())),
            "inner_numerator_degree_histogram": dict(sorted(degrees.items())),
            "unintegrated_inner_targets": len(sector) - scalar_count - len(selected),
            "signed_first_moment_targets": selected,
        }
    timings.update(
        source_selection_seconds=perf_counter() - start,
        symbolic_build_seconds=0.0,
        exact_Gram_validation_seconds=0.0,
        quadrature_validation_seconds=0.0,
    )
    rules, residuals = [], []
    for a, b, c in sorted(keys):
        start = perf_counter()
        u, v, equal = vector_rule(a, b, c)
        timings["symbolic_build_seconds"] += perf_counter() - start
        start = perf_counter()
        check_gram(a, b, c, u, v)
        timings["exact_Gram_validation_seconds"] += perf_counter() - start
        start = perf_counter()
        residuals.append(parameter_check(a, b, c, u, v, equal))
        timings["quadrature_validation_seconds"] += perf_counter() - start
        rules.append(
            {
                "A_B_C_powers": [a, b, c],
                "p2_coefficients_Bx_By": list(map(str, u)),
                "l_minus_P_coefficients_Bx_By": list(map(str, v)),
                "coincident_p2_and_l_minus_P_coefficients_Bx": list(map(str, equal)),
            }
        )
    return {
        "native_mask": 222,
        "paper_T1_sector": 126,
        "graphs": graphs,
        "first_moment_rules": rules,
        "application": {
            "q": "k-l+p2",
            "integral_of_q": "p2*u + (l-P)*v",
            "integral_of_k_dot_E": "(l-p2).E * I_abc + p2.E*u + (l-P).E*v",
            "integral_of_k_squared": "I_ab(c-1) + 2*integral_of_k_dot_p1, since C=(k-p1)^2 and p1^2=0",
            "when_c_equals_one": "I_ab0 is the massless null-leg bubble and vanishes",
        },
        "independent_symbolic_Gram_coefficient_residuals": 4 * len(keys),
        "parameter_components_checked": 6 * len(keys),
        "quadrature_digits": mp.mp.dps,
        "largest_scaled_parameter_difference": mp.nstr(max(residuals), 5),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timings", type=Path, help="write phase timings to a separate JSON file")
    args = parser.parse_args()
    timing = {}
    start = perf_counter()
    print(json.dumps(run(timing), indent=2))
    timing["selection_build_validation_and_encoding_seconds"] = perf_counter() - start
    if args.timings:
        args.timings.write_text(json.dumps(timing, indent=2) + "\n")
