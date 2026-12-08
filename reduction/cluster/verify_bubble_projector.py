"""Compare every two-master tensor with the independent parameter reduction and the physical source cuts."""

import argparse
import gzip
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from evaluate_massless_four_line import coefficient_jet, jet_mul, unit_jet
from evaluate_three_line_sunsets import POINTS, F
from on_shell_four_line import corner, off_shell_jet, sample_rows
from project_bubble_tensors import coefficients, coefficients_at, surface
from sunset_integrals import number, sunset
from verify_massless_four_line import evaluate_rule
from verify_three_line_sunsets import cauchy, massive_integral, relative


def verify(projector, table):
    mp.mp.dps = 80
    reference = {r["mask"]: r for r in table["sectors"]}
    charts = [
        tuple(map(Q, json.loads(p.read_bytes())["native_event"]["coordinates"]))
        for _, p in POINTS
    ]
    charts.append(tuple(map(Q, ["2/3", 7, -8, -6, -3, -4])))
    exact = regular = jets = 0
    sample_gap = finite_gap = mp.mpf(0)
    t = perf_counter()
    for n, chart in enumerate(charts):
        for sec in projector["sectors"]:
            z, polys = surface(sec, (Q(1), *chart))
            ref = reference[sec["mask"]]
            for e in [Q(3, 17), Q(-2, 13), Q(5, 23)]:
                if z == 1:
                    ratio = 2 * (1 - 4 * e) / (2 - 3 * e)
                    for row in ref["rows"]:
                        a, b = coefficients_at(polys[tuple(row["word"])], z, e)
                        if a + b * ratio != evaluate_rule(row["coefficient"], chart, e):
                            raise ValueError("on-shell rational tensor mismatch")
                        exact += 1
                else:
                    x, ep = number(z), number(e)
                    i0, i1 = corner(x, ep), massive_integral(1, 1, 1, x, ep)
                    other = sample_rows(ref, x, chart, [ep])
                    for w, poly in polys.items():
                        a, b = coefficients_at(poly, z, e)
                        sample_gap = max(
                            sample_gap,
                            relative(number(a) * i0 + number(b) * i1, other[w][0]),
                        )
                        regular += 1
            if n < 2:
                i0 = unit_jet("A²", 1) if z == 1 else off_shell_jet(number(z))
                i1 = sunset(number(z), True)[0]
                if z != 1:
                    phases = [mp.exp(2 * mp.pi * mp.j * k / 16) for k in range(16)]
                    radius = mp.mpf(".0006")
                    eps = [radius * phase for phase in phases]
                    other = sample_rows(ref, number(z), chart, eps)
                for row in ref["rows"]:
                    w = tuple(row["word"])
                    a, b = coefficients(polys[w], z)
                    got = [
                        v + x
                        for v, x in zip(
                            jet_mul(tuple(map(number, a)), i0),
                            jet_mul(tuple(map(number, b)), i1),
                            strict=True,
                        )
                    ]
                    want = (
                        jet_mul(
                            tuple(
                                map(number, coefficient_jet(row["coefficient"], chart))
                            ),
                            i0,
                        )
                        if z == 1
                        else cauchy(
                            [e * e * q for e, q in zip(eps, other[w], strict=True)],
                            phases,
                            radius,
                            2,
                        )
                    )
                    for x, y in zip(got, want, strict=True):
                        finite_gap = max(finite_gap, relative(x, y))
                        jets += 1
    if sample_gap > mp.mpf("1e-48") or finite_gap > mp.mpf("1e-25"):
        raise ValueError("off-shell or Laurent tensor mismatch")
    return {
        "exact_on_shell_noninteger_regulator_checks": exact,
        "off_shell_noninteger_regulator_checks": regular,
        "regulators": ["3/17", "-2/13", "5/23"],
        "max_scaled_noninteger_residual": mp.nstr(sample_gap, 12),
        "per_word_Laurent_comparisons_at_two_points": jets,
        "max_scaled_Laurent_difference": mp.nstr(finite_gap, 12),
        "validation_seconds": perf_counter() - t,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("projector", type=Path)
    p.add_argument(
        "--parameters",
        type=Path,
        default=F / "two-loop-gg-coincident-four-line.json.gz",
    )
    args = p.parse_args()
    print(
        json.dumps(
            verify(
                *(
                    json.loads(gzip.decompress(v.read_bytes()))
                    for v in (args.projector, args.parameters)
                )
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
