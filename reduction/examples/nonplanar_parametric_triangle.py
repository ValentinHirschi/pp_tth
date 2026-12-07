"""Reduce the physical mask-223 targets whose numerator is independent of k.

Run with python -B and supply an output JSON path. All integral powers follow
the eleven-coordinate nonplanar family. A map entry [n, [s,...]] denotes the
coefficient n / product(D-s). Kinematics are symbolic throughout the reduction.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
import json
from math import prod
from pathlib import Path
from time import perf_counter


FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"


def targets(graph):
    archive = FIXTURES / f"two-loop-gg-d{graph}-complete-native-physical.json.gz"
    with gzip.open(archive, "rt") as stream:
        section = json.load(stream)["exact_uncut"]["uncut_physical_laurent"]
    selected = set()
    for powers, weights in section["top_and_proper_laurent_weights_binary64"]:
        mask = sum(1 << i for i, p in enumerate(powers[:8]) if p > 0)
        if mask == 223 and powers[5] == powers[8] == powers[9] == 0:
            if any(re or im for re, im in weights):
                selected.add(tuple(powers))
    return selected


def shift(powers, raised, lowered):
    daughter = list(powers)
    daughter[raised] += 1
    daughter[lowered] -= 1
    return tuple(daughter)


@cache
def reduce_word(powers, degree):
    if powers[0] == 0 or powers[3] == 0:
        return {powers: {(): 1}}
    a, b, c = powers[2:5]
    pole = a + 2*b + c - degree
    branches = [(a, 2, 3), (c, 4, 3), (-c, 4, 0)]
    result = defaultdict(Counter)
    for multiplier, raised, lowered in branches:
        for daughter, terms in reduce_word(shift(powers, raised, lowered), degree).items():
            for factors, numerator in terms.items():
                denominator = tuple(sorted((*factors, pole)))
                result[daughter][denominator] += multiplier * numerator
    return {
        daughter: {f: n for f, n in terms.items() if n}
        for daughter, terms in result.items() if any(terms.values())
    }


def dot(x, y):
    return x[0]*y[0] - sum(a*b for a, b in zip(x[1:], y[1:]))


def add(x, y, factor=1):
    return tuple(a + factor*b for a, b in zip(x, y))


def check_derivatives():
    count = 0
    for n in (2, 5, 9):
        p1, p2 = (n, 0, 0, n), (n, 0, 0, -n)
        k, ell = (2, n+1, 7, -3), (4, -5, 2*n, 1)
        q = add(add(k, ell, -1), p2)
        def triangle(momentum):
            ka = add(momentum, ell, -1)
            kb, kc = add(ka, p2), add(momentum, p1, -1)
            return (dot(ka, ka), dot(kb, kb), dot(kc, kc))
        a, b, c = triangle(k)
        spectator = add(add(ell, p1, -1), p2, -1)
        directional = [Fraction(x-y, 2) for x, y in
                       zip(triangle(add(k, q)), triangle(add(k, q, -1)))]
        assert directional == [a+b, 2*b, b+c-dot(spectator, spectator)]
        count += len(directional)
    return count


def verify_rows(rows):
    checked_rows = 0
    checked_coefficients = 0
    for dimension in (Fraction(37, 10), Fraction(23, 5), Fraction(63, 13)):
        @cache
        def numeric(p):
            if p[0] == 0 or p[3] == 0:
                return {p: Fraction(1)}
            a, b, c = p[2:5]
            result = defaultdict(Fraction)
            pivot = dimension-a-2*b-c
            for m, t in ((a, shift(p, 2, 3)), (c, shift(p, 4, 3)), (-c, shift(p, 4, 0))):
                for key, value in numeric(t).items():
                    result[key] += m*value/pivot
            return {key: value for key, value in result.items() if value}
        for powers, daughters in rows.items():
            evaluated = {}
            for daughter, terms in daughters.items():
                assert sum(power > 0 for power in daughter[:8]) == 6
                evaluated[daughter] = sum(n/prod(dimension-s for s in factors)
                                          for factors, n in terms.items())
            assert evaluated == numeric(powers)
            checked_rows += 1
            checked_coefficients += len(evaluated)
    return checked_rows, checked_coefficients


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    words = targets("0496")
    if words != targets("0937") or not words:
        raise ValueError("the two physical numerator sources have different spectator-only support")
    loaded = perf_counter()
    rows = {p: reduce_word(p, 0) for p in sorted(words)}
    reduced = perf_counter()
    derivative_checks = check_derivatives()
    regulator_checks, coefficient_checks = verify_rows(rows)
    checked = perf_counter()
    table = [{"powers": p, "daughters": [
        {"powers": t, "coefficient_terms": [[n, f] for f, n in sorted(v.items())]}
        for t, v in sorted(ds.items())]} for p, ds in rows.items()]
    output = {
        "graphs": {"D0496": "n_f^0", "D0937": "n_f^1"},
        "sector_mask": 223,
        "scope": "All requested k-independent numerators in this sector of the two archived H11 singlet projections. The five scattering invariants remain symbolic. All coefficients here depend only on D.",
        "masses": "Both outgoing top lines on shell. Valid for arbitrary mt and mH, including mt^2=1, mH^2=(1250/1733)^2.",
        "integral_basis": "D1 through D8, k.pt, k.ptbar, l.p2",
        "coefficient_terms": "Sum of n / product(D-s) for each [n,[s,...]].",
        "input_rows": len(rows),
        "nonzero_map_entries": sum(map(len, rows.values())),
        "distinct_daughters": len(set().union(*(r.keys() for r in rows.values()))),
        "off_shell_derivative_checks": derivative_checks,
        "rational_dimension_checks": regulator_checks,
        "specialized_terminal_coefficients_checked": coefficient_checks,
        "seconds": {"read_and_select_two_archives": loaded-start,
                    "symbolic_reduction": reduced-loaded,
                    "independent_checks": checked-reduced},
        "rows": table,
    }
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({k: output[k] for k in ("input_rows", "nonzero_map_entries",
                     "distinct_daughters", "off_shell_derivative_checks",
                     "rational_dimension_checks", "seconds")}))


if __name__ == "__main__":
    main()
