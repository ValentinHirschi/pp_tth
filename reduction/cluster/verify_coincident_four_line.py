"""Check massive four-line tensors with independent Schwinger source derivatives at physical and Euclidean virtualities."""

import argparse
from fractions import Fraction as Q
from functools import cache
import gzip
import json
from math import prod
from pathlib import Path
from time import perf_counter
import mpmath as mp

from evaluate_three_line_sunsets import POINTS
from on_shell_four_line import rational_value
from sunset_integrals import number
from three_line_sunsets import F
from verify_massless_four_line import (
    beta_ratio,
    check,
    differential_terms,
    forms,
    gamma_shift,
)
from verify_three_line_sunsets import relative, sheet


def euler(K, L, powers):
    i, j, k, l = powers
    H = i + j + 2 - K + 2 * L
    return [
        (1 + k + H, 1 + l + H),
        (j + 1, K - i - j - 2 - 2 * L),
        (K - i - 2 * L - 1, i + L + 1),
    ], (-L, K - i - 2 * L - 1, K - L)


@cache
def hyper(a, b, c, z):
    return mp.hyp2f1(number(a), number(b), number(c), sheet(number(z)))


@cache
def moment(z, e, n, nu, nf, powers):
    K = 2 - 3 * e
    L = -2 * e
    base, base_hyp = euler(K, L, (0, 0, 0, 0))
    target, target_hyp = euler(K + n + nu, L + n - nf, powers)
    ratio = gamma_shift(2 * e - n, 2 * e) * prod(
        beta_ratio(*new, *old) for new, old in zip(target, base, strict=True)
    )
    return number(ratio) * hyper(*target_hyp, z) / hyper(*base_hyp, z)


def validate(table):
    start = perf_counter()
    on = {**table, "sectors": [sec for sec in table["sectors"] if sec["shape"] == "A²"]}
    receipt = check(
        on, json.loads((F / "two-loop-gg-d0937-d0496-scaleless.json").read_bytes())
    )
    prechecked = perf_counter()
    charts = [
        list(map(Q, json.loads(p.read_bytes())["native_event"]["coordinates"]))
        for _, p in POINTS
    ]
    charts.append(list(map(Q, ["2/3", 7, -8, -6, -3, -4])))
    worst = mp.mpf(0)
    checks = 0
    for chart in charts:
        for sec in table["sectors"]:
            if sec["shape"] == "A²":
                continue
            z = sum(
                a * Q(b) for a, b in zip([1, *chart], sec["Q_squared"], strict=True)
            )
            u, f, labels = forms(sec["parameter_order"], chart)
            for e in (Q(1, 9), Q(-2, 13)):
                base = hyper(2 * e, 1 + e, 2 - e, z)
                for row in sec["rows"]:
                    markers = tuple(
                        sorted(
                            labels[i]
                            for i, p in enumerate(row["word"])
                            for _ in range(max(0, -p))
                        )
                    )
                    ref = mp.mpc(0)
                    for nu, nf, poly in differential_terms(u, f, markers, e):
                        for term, coeff in poly.items():
                            powers = tuple(term.count(i) for i in range(4))
                            ref += number(coeff) * moment(
                                z, e, len(markers), nu, nf, powers
                            )
                    stored = mp.mpc(0)
                    for cell in row["coefficient"]:
                        kin = prod(chart[i] for i in cell["kinematic_monomial"])
                        a, b, c = cell["hypergeometric_shifts"]
                        pref = rational_value(
                            tuple(cell["epsilon_numerator"]),
                            tuple(map(tuple, cell["epsilon_denominator_roots"])),
                            number(e),
                        )
                        stored += (
                            number(kin)
                            * pref
                            * hyper(2 * e + a, 1 + e + b, 2 - e + c, z)
                            / base
                        )
                    worst = max(worst, relative(stored, ref))
                    checks += 1
    if worst > mp.mpf("1e-44"):
        raise ValueError(f"massive off-shell tensor mismatch {worst}")
    return {
        "on_shell_exact": receipt,
        "off_shell_derivative_comparisons": checks,
        "off_shell_regulators": ["1/9", "-2/13"],
        "off_shell_charts": [
            "500 GeV",
            "fixed-mass paper1",
            "two spacelike virtualities",
        ],
        "off_shell_max_scaled_difference": mp.nstr(worst, 12),
        "on_shell_exact_seconds": prechecked - start,
        "off_shell_independent_seconds": perf_counter() - prechecked,
        "total_seconds": perf_counter() - start,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    a = p.parse_args()
    mp.mp.dps = 75
    print(
        json.dumps(
            validate(json.loads(gzip.decompress(a.table.read_bytes()))), indent=2
        )
    )


if __name__ == "__main__":
    main()
