"""Check the null-pair rules by native loop contractions, sunset quadrature and regulator refinement."""

import argparse
import gzip
import json
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import DIR, inputs
from evaluate_massless_four_line import jet_mul
from evaluate_three_line_sunsets import POINTS
from null_pair_four_line import endpoint, form, moments
from sunset_integrals import number
from three_line_sunsets import LINES, P2, TB, ZERO, T, add, dot, scale
from verify_three_line_sunsets import relative


def exact_checks(table):
    base = (1, Q(4, 7), 17, -2, -4, -3, -6)
    charts = [base] + [
        tuple(x + int(j == i) for j, x in enumerate(base)) for i in range(1, 7)
    ]
    checks = 0
    for sec in table["sectors"]:
        d0, d1, s, h = sec["pair_light_massive"]
        us, hs = sec["light_and_massive_signs"]
        xdir = scale(DIR[LINES[h][0]], hs)
        ydir = DIR[LINES[d0][0]]
        det = xdir[0] * ydir[1] - xdir[1] * ydir[0]
        if abs(det) != 1:
            raise ValueError("non-unit loop-coordinate Jacobian")
        for t in (Q(-1, 2), Q(1, 4), Q(4, 5)):
            y0 = add(scale(LINES[d0][1], 1 - t), scale(LINES[d1][1], t))
            x0 = add(y0, scale(LINES[s][1], -us))
            q = add(scale(LINES[h][1], hs), scale(x0, -1))
            for chart in charts:
                z = form(dot(q, q), chart)
                if z != (1 - t) * form(sec["z_endpoints"][0], chart) + t * form(
                    sec["z_endpoints"][1], chart
                ):
                    raise ValueError("wrong virtuality")
                for row in sec["rows"]:
                    w = row["word"]
                    idx = w.index(-1) if -1 in w else None
                    if idx is not None:
                        direction, shift, mass = (
                            LINES[idx]
                            if idx < 8
                            else (("k" if idx < 10 else "l"), ZERO, 0)
                        )
                        k, l = DIR[direction]
                        ax = Q(k * ydir[1] - l * ydir[0], det)
                        ay = Q(l * xdir[0] - k * xdir[1], det)
                        delta = add(shift, scale(x0, -ax), scale(y0, -ay))
                        ext = (T, TB, P2)[idx - 8] if idx >= 8 else delta
                        c = form(dot(delta, delta if idx < 8 else ext), chart) - mass
                        v = form(dot(q, ext), chart)
                    for e in (Q(1, 9), Q(-2, 13)):
                        sig = 2 * e - 1
                        rho = e / sig
                        for mass_scalar, mass_vector in ((1, 0), (0, 1)):
                            # M=<1>, V*Q=<x+Q>. Cancelling the heavy line fixes <x²>.
                            J = ((1 + z) * mass_scalar - 2 * z * mass_vector) / sig
                            want = mass_scalar
                            if idx is not None:
                                first = (
                                    (ax + rho * ay) * (mass_vector - mass_scalar) * v
                                )
                                want = c * mass_scalar + first
                                if idx < 8:
                                    # <y²>=J and <(y-x)²>=0 fix the mixed moment.
                                    want += (
                                        first
                                        + (sig * ax**2 + ay**2 + (1 + sig) * ax * ay)
                                        * J
                                    )
                            functions = (
                                mass_scalar / sig,
                                J,
                                (mass_scalar - mass_vector) / sig,
                            )
                            got = sum(
                                form(vv, chart) * e**ep * t**tp * functions[fn]
                                for fn, ep, tp, vv in row["cells"]
                            )
                            if want != got:
                                raise ValueError(
                                    f"native numerator contraction: mask {sec['mask']}, word {w}"
                                )
                            checks += 1
    return checks


def direct_moments(z0, z1, e, nodes, degree=1):
    # Independent dotted-sunset Feynman parameters. The factor beta/(2-e)
    # inserts the massive-line longitudinal moment V in the unsplit sunset.
    H = 2 - e
    sig = 2 * e - 1
    common = mp.gamma(1 - e) ** 2 / mp.gamma(H)
    dotted = common * mp.gamma(2 * e) * mp.gamma(1 + e) * mp.gamma(-e) / mp.gamma(1 - e)
    ordinary = -common * mp.gamma(2 * e - 1) * mp.gamma(e)

    def integrands(z):
        M = dotted * mp.hyp2f1(2 * e, 1 + e, H, z)
        V = dotted * (1 + e) / H * mp.hyp2f1(2 * e, 2 + e, H + 1, z)
        J = ordinary * mp.hyp2f1(2 * e - 1, e, H, z)
        functions = [M / sig, J, (M - V) / sig]
        if degree == 2:
            V2 = (
                dotted
                * (1 + e)
                * (2 + e)
                / (H * (H + 1))
                * mp.hyp2f1(2 * e, 3 + e, H + 2, z)
            )
            functions.append((M - 2 * V + V2) / sig)
        return functions

    if z0 == z1:
        # mpmath takes the lower lip at real z>1. Select the physical upper lip explicitly.
        z = mp.mpc(z0, mp.eps * max(1, abs(z0))) if z0 > 1 else z0
        return [[v / (k + 1) for k in range(degree + 1)] for v in integrands(z)]

    moments0 = [[mp.mpc(0)] * (degree + 1) for _ in range(3 if degree == 1 else 4)]
    dz = z1 - z0
    split = [0, 1]
    if dz and 0 < (1 - z0) / dz < 1:
        split.insert(1, (1 - z0) / dz)
    for lo, hi in pairwise(split):
        for v, weight in nodes:
            for u in (v**7 / 2, 1 - v**7 / 2):
                height = mp.j * mp.sign(dz) * mp.mpf(".45")
                width = hi - lo
                t = lo + width * (u + height * u * (1 - u))
                dt = width * (1 + height * (1 - 2 * u)) * 7 * v**6 / 2
                z = z0 + t * dz
                functions = integrands(z)
                for i, value in enumerate(functions):
                    for k in range(degree + 1):
                        moments0[i][k] += weight * dt * t**k * value
    return moments0


def verify(table, reference):
    start = perf_counter()
    n_exact = exact_checks(table)
    exact_done = perf_counter()
    mp.mp.dps = 65
    x, w = mp.gauss_quadrature(28, "legendre")
    nodes = [((v + 1) / 2, a / 2) for v, a in zip(x, w, strict=True)]
    worst = mp.mpf(0)
    nquad = 0
    for name, path in POINTS:
        chart = (
            Q(1),
            *map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"]),
        )
        for sec in table["sectors"]:
            z0, z1 = (number(form(v, chart)) for v in sec["z_endpoints"])
            for e in (mp.mpf(1) / 9, -mp.mpf(2) / 13):
                direct = direct_moments(z0, z1, e, nodes)
                for row in sec["rows"]:
                    actual = expected = mp.mpc(0)
                    for fn, ep, tp, affine in row["cells"]:
                        coeff = number(form(affine, chart)) * e**ep
                        actual += coeff * moments(fn, z0, z1, e)[tp]
                        expected += coeff * direct[fn][tp]
                    worst = max(worst, relative(actual, expected))
                    nquad += 1
    if worst > mp.mpf("2e-12"):
        raise ValueError(f"physical-sheet quadrature mismatch {worst}")
    quad_done = perf_counter()
    mp.mp.dps = 85
    phases = [mp.exp(2j * mp.pi * k / 24) for k in range(24)]
    radius = mp.mpf(".0003")
    eps = [radius * q for q in phases]
    jet_gap = signed_gap = mp.mpf(0)
    count = 0
    graphs, _ = inputs({s["mask"] for s in table["sectors"]})
    for name, path in POINTS:
        chart = tuple(
            map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"])
        )
        ks = endpoint(table, chart, eps, phases, radius)
        for row in reference["points"][name]["tensors"]:
            for v, pair in zip(ks[tuple(row["word"])], row["laurent"], strict=True):
                jet_gap = max(jet_gap, relative(v, mp.mpc(*pair)))
                count += 1
        if name == "500_GeV":
            for g, (_, _, weights) in graphs.items():
                sums = [mp.mpc(0)] * 3
                for word, jet in ks.items():
                    for i, v in enumerate(
                        jet_mul([mp.mpc(*weights[word][k]) for k in range(3)], jet)
                    ):
                        sums[i] += v
                for v, pair in zip(
                    sums,
                    reference["signed_graphs_at_500_GeV"][g]["signed_laurent"],
                    strict=True,
                ):
                    signed_gap = max(signed_gap, relative(v, mp.mpc(*pair)))
    if max(jet_gap, signed_gap) > mp.mpf("1e-31"):
        raise ValueError("unstable Laurent extraction or signed weights")
    return {
        "exact_native_tensor_checks": n_exact,
        "exact_kinematic_charts": 7,
        "exact_pair_parameters": ["-1/2", "1/4", "4/5"],
        "noninteger_regulators": ["1/9", "-2/13"],
        "quadrature_word_checks": nquad,
        "physical_sheet_quad_max_scaled_difference": mp.nstr(worst, 12),
        "refined_contour_word_coefficients": count,
        "refined_contour_scaled_difference": mp.nstr(jet_gap, 12),
        "signed_Laurent_coefficients": 6,
        "signed_max_scaled_difference": mp.nstr(signed_gap, 12),
        "exact_seconds": exact_done - start,
        "physical_quadrature_seconds": quad_done - exact_done,
        "regulator_refinement_seconds": perf_counter() - quad_done,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument("physical", type=Path)
    a = p.parse_args()
    print(
        json.dumps(
            verify(
                json.loads(gzip.decompress(a.table.read_bytes())),
                json.loads(a.physical.read_bytes()),
            ),
            indent=2,
        )
    )
