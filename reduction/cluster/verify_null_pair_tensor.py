"""Validate every null-pair tensor with native angular contractions and a deformed parameter integral."""

import argparse
import gzip
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import DIR, inputs
from evaluate_massless_four_line import jet_mul
from evaluate_three_line_sunsets import POINTS
from null_pair_four_line import form, moments
from null_pair_tensor import point, polynomial
from sunset_integrals import number
from three_line_sunsets import LINES, P2, TB, ZERO, F, T, add, dot, scale
from verify_massless_four_line import quadratic_charts
from verify_null_pair_four_line import direct_moments
from verify_three_line_sunsets import relative

PARAMETERS = (Q(2, 11), Q(3, 7), Q(4, 5))
REGULATORS = (Q(1, 9), Q(-2, 13), Q(5, 17))
RADII_SQUARED = (-2, 1, 4)
CHARTS = quadratic_charts()


def native_vectors(sec, parameter):
    a, b, light, heavy = sec["pair_light_massive"]
    us, hs = sec["light_and_massive_signs"]
    xdir = scale(DIR[LINES[heavy][0]], hs)
    ydir = DIR[LINES[a][0]]
    determinant = xdir[0] * ydir[1] - xdir[1] * ydir[0]
    if abs(determinant) != 1:
        raise ValueError("non-unit loop change of variables")
    y0 = add(scale(LINES[a][1], 1 - parameter), scale(LINES[b][1], parameter))
    x0 = add(y0, scale(LINES[light][1], -us))
    total = add(scale(LINES[heavy][1], hs), scale(x0, -1))
    factors = {None: ((1, 0, 0, 0, 0, 0, 0), 0, 0, ZERO, ZERO)}
    for i in range(11):
        direction, shift, mass = (
            LINES[i] if i < 8 else (("k" if i < 10 else "l"), ZERO, 0)
        )
        k, l = DIR[direction]
        ax = Q(k * ydir[1] - l * ydir[0], determinant)
        ay = Q(l * xdir[0] - k * xdir[1], determinant)
        delta = add(shift, scale(x0, -ax), scale(y0, -ay))
        if i < 8:
            constant = list(dot(delta, delta))
            constant[0] -= mass
            # 2 x.y = w+u on the undotted massless line.
            factors[i] = (
                constant,
                ax * (ax + ay),
                ay * (ax + ay),
                scale(delta, 2 * ax),
                scale(delta, 2 * ay),
            )
        else:
            ext = (T, TB, P2)[i - 8]
            factors[i] = (dot(delta, ext), 0, 0, scale(ext, ax), scale(ext, ay))
    return total, factors


def numerator_pair(row):
    slots = [i for i, n in enumerate(row["word"]) for _ in range(max(-n, 0))]
    i, j = [None] * (2 - len(slots)) + slots
    return i, j


def native_expectation(first, second, gram, z, regulator, w):
    dim = 4 - 2 * regulator
    f = (1 - z - w) / (2 * z)
    transverse = (w - z * f**2) / (dim - 1)
    parallel = f**2 - transverse / z
    a0, aw, au, qx, qy = first
    b0, bw, bu, qv, qs = second
    xx, mixed, yy = gram
    outer_yy = parallel * qy * qs + transverse * yy

    def angular(u):
        eta = (w + u) / (2 * w)
        a, b = a0 + aw * w + au * u, b0 + bw * w + bu * u
        qa, qb = qx + eta * qy, qv + eta * qs
        outer = parallel * qa * qb + transverse * (xx + eta * mixed + eta**2 * yy)
        inner = (u - w * eta**2) / (dim - 1) * (yy - outer_yy / w)
        return a * b + f * (a * qb + b * qa) + outer + inner

    # Normalized moments of u=y² in the dotted massless bubble are 1, w/sigma, 0.
    return (2 * regulator - 1) * angular(0) + w * (angular(1) - angular(-1)) / 2


def exact_checks(table):
    checks = 0
    for sec in table["sectors"]:
        pairs = [numerator_pair(row) for row in sec["rows"]]
        tables = [[polynomial(row, chart) for row in sec["rows"]] for chart in CHARTS]
        for t in PARAMETERS:
            total, raw = native_vectors(sec, t)
            qq = dot(total, total)
            contractions = {
                i: (c, a, b, dot(total, x), dot(total, y))
                for i, (c, a, b, x, y) in raw.items()
            }
            grams = []
            for i, j in pairs:
                x, y = raw[i][3:]
                v, s = raw[j][3:]
                grams.append((dot(x, v), add(dot(x, s), dot(y, v)), dot(y, s)))
            for chart, polys in zip(CHARTS, tables, strict=True):
                full = (1, *chart)
                z = form(qq, full)
                ends = [form(v, full) for v in sec["z_endpoints"]]
                if not z or z != (1 - t) * ends[0] + t * ends[1]:
                    raise ValueError("invalid virtuality for the transverse projection")
                scalars = {
                    i: (form(c, full), a, b, form(x, full), form(y, full))
                    for i, (c, a, b, x, y) in contractions.items()
                }
                metrics = [tuple(form(v, full) for v in g) for g in grams]
                for e in REGULATORS:
                    dim = 4 - 2 * e
                    rule_values = []
                    for poly in polys:
                        coefficients = [Q(0)] * 4
                        for (fn, ep, tp), value in poly.items():
                            coefficients[fn] += value * e**ep * t**tp / dim
                        rule_values.append(coefficients)
                    for w0 in RADII_SQUARED:
                        w = Q(w0)
                        f = (1 - z - w) / (2 * z)
                        master_values = (
                            1,
                            w,
                            -f,
                            f**2 - (w - z * f**2) / (z * (dim - 1)),
                        )
                        for k, ((i, j), gram, coeff) in enumerate(
                            zip(pairs, metrics, rule_values, strict=True)
                        ):
                            actual = sum(
                                c * v for c, v in zip(coeff, master_values, strict=True)
                            )
                            expected = native_expectation(
                                scalars[i], scalars[j], gram, z, e, w
                            )
                            if expected != actual:
                                raise ValueError(
                                    f"mask {sec['mask']}, word {sec['rows'][k]['word']}: native contraction differs by {actual - expected}"
                                )
                            checks += 1
    return checks


def physical_quadrature(table):
    mp.mp.dps = 65
    xs, ws = mp.gauss_quadrature(28, "legendre")
    nodes = [((x + 1) / 2, w / 2) for x, w in zip(xs, ws, strict=True)]
    count, worst = 0, mp.mpf(0)
    for _, path in POINTS:
        chart = tuple(
            map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"])
        )
        for sec in table["sectors"]:
            z0, z1 = [number(form(v, (1, *chart))) for v in sec["z_endpoints"]]
            polys = [polynomial(row, chart) for row in sec["rows"]]
            for reg in REGULATORS[:2]:
                e = number(reg)
                direct = direct_moments(z0, z1, e, nodes, degree=2)
                analytic = [moments(fn, z0, z1, e, degree=2) for fn in range(4)]
                for poly in polys:
                    values = [mp.mpc(0), mp.mpc(0)]
                    for (fn, ep, tp), c in poly.items():
                        factor = number(c) * e**ep / (4 - 2 * e)
                        for i, ref in enumerate((direct, analytic)):
                            values[i] += factor * ref[fn][tp]
                    worst = max(worst, relative(*values))
                    count += 1
    if worst > mp.mpf("2e-12"):
        raise ValueError(f"physical contour disagrees: {worst}")
    return count, mp.nstr(worst, 12)


def coincident_cut():
    mp.mp.dps = 65
    z = mp.mpf(5) / 2
    gaps = []
    for reg in REGULATORS[:2]:
        e = number(reg)
        for degree in (1, 2):
            direct = direct_moments(z, z, e, (), degree)
            for f, row in enumerate(direct):
                for obtained, reference in zip(
                    row, moments(f, z, z, e, degree), strict=True
                ):
                    gaps.append(relative(obtained, reference))
    if max(gaps) > mp.mpf("1e-55"):
        raise ValueError("coincident timelike quadrature on the wrong sheet")
    return {
        "coincident_timelike_checks": len(gaps),
        "coincident_timelike_max_scaled_difference": mp.nstr(max(gaps), 12),
    }


def laurent_checks(table, reference):
    mp.mp.dps = 85
    phases = [mp.exp(2j * mp.pi * k / 24) for k in range(24)]
    radius = mp.mpf(".0003")
    eps = [radius * q for q in phases]
    graphs, targets = inputs({s["mask"] for s in table["sectors"]})
    supported = set().union(*targets.values())
    previous = json.loads(
        (F / "two-loop-gg-null-pair-four-line-physical.json").read_bytes()
    )
    jet_gap = signed_gap = overlap_gap = mp.mpf(0)
    count = overlap = 0
    for name, path in POINTS:
        chart = tuple(
            map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"])
        )
        ks = point(table, chart, eps, phases, radius)
        if set(ks) != supported:
            raise ValueError("table support differs from union of native graph words")
        for doc, partial in ((reference, False), (previous, True)):
            stored = doc["points"][name]["tensors"]
            if len(stored) != (64 if partial else len(ks)) or len(
                {tuple(r["word"]) for r in stored}
            ) != len(stored):
                raise ValueError("unexpected stored tensor coverage")
            for row in stored:
                vals = ks[tuple(row["word"])]
                for value, pair in zip(vals, row["laurent"], strict=True):
                    gap = relative(value, mp.mpc(*pair))
                    if partial:
                        overlap += 1
                        overlap_gap = max(overlap_gap, gap)
                    else:
                        count += 1
                        jet_gap = max(jet_gap, gap)
        if name == "500_GeV":
            for g, (_, _, weights) in graphs.items():
                sums = [mp.mpc(0)] * 3
                for w, coefficients in weights.items():
                    for i, val in enumerate(
                        jet_mul([mp.mpc(*coefficients[k]) for k in range(3)], ks[w])
                    ):
                        sums[i] += val
                record = reference["signed_graphs_at_500_GeV"][g]
                if record["direct_words"] != len(weights):
                    raise ValueError("wrong graph word count")
                for val, pair in zip(sums, record["signed_laurent"], strict=True):
                    signed_gap = max(signed_gap, relative(val, mp.mpc(*pair)))
    if max(jet_gap, signed_gap, overlap_gap) > mp.mpf("1e-31"):
        raise ValueError(
            "regulator refinement, signed convolution or original 64-word check failed"
        )
    return {
        "refined_contour_word_coefficients": count,
        "refined_contour_max_scaled_difference": mp.nstr(jet_gap, 12),
        "one_factor_overlapping_coefficients": overlap,
        "one_factor_overlap_max_scaled_difference": mp.nstr(overlap_gap, 12),
        "signed_Laurent_coefficients": 6,
        "signed_max_scaled_difference": mp.nstr(signed_gap, 12),
    }


def verify(table, reference):
    start = perf_counter()
    exact = exact_checks(table)
    exact_done = perf_counter()
    quad, residual = physical_quadrature(table)
    quad_done = perf_counter()
    refined = laurent_checks(table, reference)
    return {
        "exact_native_angular_checks": exact,
        "exact_kinematic_charts": [list(map(str, c)) for c in CHARTS],
        "exact_regulators": list(map(str, REGULATORS)),
        "exact_pair_parameters": list(map(str, PARAMETERS)),
        "formal_outer_squared_momenta": RADII_SQUARED,
        **coincident_cut(),
        "physical_quadrature_word_checks": quad,
        "physical_quadrature_max_scaled_difference": residual,
        **refined,
        "exact_seconds": exact_done - start,
        "quadrature_seconds": quad_done - exact_done,
        "regulator_refinement_and_graph_checks_seconds": perf_counter() - quad_done,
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
