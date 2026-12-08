"""Check native tensor contraction, physical-sheet Laurent kernels, pinches, refinement and signed assembly."""

import argparse
import gzip
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import DIR, inputs
from evaluate_fractional_triangle import endpoint, point_charts
from evaluate_massless_four_line import jet_mul
from fractional_triangle_four_line import KERNELS, build
from fractional_triangle_kernels import (
    all_kernels,
    amplitude_prefactors,
    gauss_nodes,
    integrate,
)
from fractional_triangle_scalar_check import check_scalar_corners
from null_pair_four_line import form
from null_pair_tensor import polynomial
from project_bubble_tensors import point_kernels
from sunset_integrals import number, sunset
from three_line_sunsets import LINES, P2, TB, ZERO, F, T, add, dot, scale
from verify_massless_four_line import quadratic_charts
from verify_three_line_sunsets import cauchy, relative

CHARTS = quadratic_charts()
PARAMETERS = (Q(3, 11), Q(4, 9), Q(5, 7))
REGULATORS = (Q(1, 9), Q(-2, 13), Q(5, 17))


def native_factors(k, c):
    r = LINES[k][1]
    origin = add(r, scale(LINES[c][1], -1))
    terms = {None: ((1, 0, 0, 0, 0, 0, 0), 0, ZERO, ZERO)}
    for i in range(11):
        typ, shift, mass = LINES[i] if i < 8 else (("k" if i < 10 else "l"), ZERO, 0)
        a, b = DIR[typ]
        delta = add(shift, scale(r, -a), scale(origin, -b))
        if i < 8:
            con = list(dot(delta, delta))
            con[0] -= mass
            terms[i] = (con, b * b + a * b, scale(delta, 2 * b), scale(delta, 2 * a))
        else:
            ext = (T, TB, P2)[i - 8]
            terms[i] = (dot(delta, ext), 0, scale(ext, b), scale(ext, a))
    return terms, origin


def native_checks(table):
    checks = 0
    for sec in table["sectors"]:
        a, b, k, c = sec["outer_and_inner_slots"]
        factors, origin = native_factors(k, c)
        rows = []
        for row in sec["rows"]:
            ids = [i for i, v in enumerate(row["word"]) for _ in range(max(0, -v))]
            i, j = [None] * (2 - len(ids)) + ids
            ci, di, xi, yi = factors[i]
            cj, dj, xj, yj = factors[j]
            li, lj = add(xi, scale(yi, Q(1, 2))), add(xj, scale(yj, Q(1, 2)))
            rows.append((ci, di, cj, dj, li, lj, yi, yj, dot(li, lj), dot(yi, yj)))
        for chart in CHARTS:
            dimensionless = (1, *chart)
            polys = [polynomial(row, chart) for row in sec["rows"]]
            for t in PARAMETERS:
                R = add(
                    scale(LINES[a][1], 1 - t), scale(LINES[b][1], t), scale(origin, -1)
                )
                z = form(dot(R, R), dimensionless)
                if not z:
                    raise ValueError("singular transverse test chart")
                products = {
                    v: form(dot(R, v), dimensionless) for row in rows for v in row[4:8]
                }
                for e in REGULATORS:
                    D = 4 - 2 * e
                    for row, p in zip(rows, polys, strict=True):
                        ci, di, cj, dj, li, lj, yi, yj, ll, yy = row
                        ci, cj, ll, yy = [
                            form(v, dimensionless) for v in (ci, cj, ll, yy)
                        ]
                        co = [Q(0)] * 6
                        for (fn, ep, tp), v in p.items():
                            co[fn] += v * e**ep * t**tp / (4 * D * (D - 1))
                        # Independent radial and longitudinal moments, on y²=(y-x)²=0.
                        for w, rx in (
                            (Q(-2), Q(3, 5)),
                            (Q(1), Q(-2, 3)),
                            (Q(4), Q(3, 2)),
                        ):
                            f = rx / z
                            trans = (w - z * f * f) / (D - 1)
                            angular = f * f - trans / z
                            integral = (1, w, w * w, -f, -w * f, angular)
                            actual = sum(
                                v * q for v, q in zip(co, integral, strict=True)
                            )
                            ac, bc = ci + di * w, cj + dj * w
                            expected = ac * bc + f * (
                                ac * products[lj] + bc * products[li]
                            )
                            expected += (
                                angular * products[li] * products[lj] + trans * ll
                            )
                            long_yy = angular * products[yi] * products[yj] + trans * yy
                            expected -= (w * yy - long_yy) / (4 * (D - 1))
                            if expected != actual:
                                raise ValueError(
                                    f"native cut tensor failed in sector {sec['mask']}, difference {actual - expected}"
                                )
                            checks += 1
    return checks


def kernel_cauchy():
    mp.mp.dps = 68
    ph = [mp.exp(2j * mp.pi * k / 18) for k in range(18)]
    radius = mp.mpf(".0003")
    pre = [amplitude_prefactors(*k) for k in KERNELS]
    worst = mp.mpf(0)
    count = 0
    for m, z in ((2, -3), (1, Q(7, 2)), (-2, -5), (-1, 3), (2, 2), (2, Q(1, 10000))):
        m, z = number(m), number(z)
        algebra = all_kernels(m, z, m - z, KERNELS, pre)
        ma = m - mp.j * mp.mpf("1e-62")
        for (j, n), jet in zip(KERNELS, algebra, strict=True):
            values = []
            for root in ph:
                e = radius * root
                gauss = mp.hyp2f1(2 * e - j, e - j, 2 + n - e, z / ma)
                val = (
                    e**2
                    * (-1) ** j
                    * mp.gamma(e)
                    * mp.gamma(1 - e) ** 2
                    * mp.gamma(2 * e - j)
                    * mp.gamma(2 + j + n - 2 * e)
                    / (mp.gamma(2 - 2 * e) * mp.gamma(2 + n - e))
                    * ma ** (j - 2 * e)
                    * gauss
                )
                values.append(val)
            for a, b in zip(jet, cauchy(values, ph, radius, 2), strict=True):
                worst = max(worst, relative(a, b))
                count += 1
    if worst > mp.mpf("1e-45"):
        raise ValueError(f"unexpanded physical Gauss integral differs by {worst}")
    return count, mp.nstr(worst, 12)


def pinches(table, chart, order=52):
    pre = [amplitude_prefactors(*k) for k in KERNELS[:2] + (KERNELS[3],)]
    nodes = gauss_nodes(order)
    count = 0
    worst = mp.mpf(0)
    for sec in table["sectors"]:
        a, b = sec["outer_masses_squared"]
        geo = tuple(form(v, (1, *chart)) for v in sec["u2_v2_interval"])
        u, v, s = geo
        uv = (u + v - s) / 2
        vals = integrate(
            (a, b),
            geo,
            KERNELS[:2] + (KERNELS[3],),
            {(0, 0), (1, 0), (2, 0), (2, 1)},
            nodes,
            9,
            pre,
        )
        for mass_self, sq_self, r0, rd, mass_other, sq_other in (
            (a, u, u, uv - u, b, v),
            (b, v, uv, v - uv, a, u),
        ):
            known = sunset(number(sq_other), bool(mass_other))[0]
            for i, val in enumerate(known):
                got = (
                    vals[1, 0][i]
                    + number(sq_self - mass_self) * vals[0, 0][i]
                    - 2 * number(r0) * vals[2, 0][i]
                    - 2 * number(rd) * vals[2, 1][i]
                )
                worst = max(worst, relative(val, got))
                count += 1
    return count, worst


def validate(table, physical):
    t = perf_counter()
    exact = native_checks(table)
    t1 = perf_counter()
    gauss_n, gauss_gap = kernel_cauchy()
    t2 = perf_counter()
    mp.mp.dps = 62
    graphs, _ = inputs({s["mask"] for s in table["sectors"]})
    alternative, _ = build(coincident=True)
    reference = json.loads(
        gzip.decompress((F / "two-loop-gg-coincident-two-master.json.gz").read_bytes())
    )
    counts = {
        "word_orders": 0,
        "graph_orders": 0,
        "pinch_orders": 0,
        "overlap_orders": 0,
        "reversed_parameter_scalar_orders": 0,
    }
    gaps = {k: mp.mpf(0) for k in counts}
    abs_graph = {}
    for name, chart in point_charts().items():
        seen = physical["points"][name]
        if list(map(str, chart)) != seen["chart"]:
            raise ValueError("unrecognized verification chart")
        scalars, scalar_gap = check_scalar_corners(table, chart, seen)
        counts["reversed_parameter_scalar_orders"] += scalars
        gaps["reversed_parameter_scalar_orders"] = max(
            gaps["reversed_parameter_scalar_orders"], scalar_gap
        )
        cut_n, cut_gap = pinches(table, chart)
        counts["pinch_orders"] += cut_n
        gaps["pinch_orders"] = max(gaps["pinch_orders"], cut_gap)
        ks = endpoint(table, chart, 68, 10)
        if len(ks) != 576 or len(seen["tensors"]) != 576:
            raise ValueError("incomplete tensor table")
        for row in seen["tensors"]:
            jet = ks[tuple(row["word"])]
            for val, stored in zip(jet, row["laurent"], strict=True):
                gaps["word_orders"] = max(
                    gaps["word_orders"], relative(val, mp.mpc(*stored))
                )
                counts["word_orders"] += 1
        if name == "500_GeV":
            for g, (_, _, wts) in graphs.items():
                totals = [mp.mpc(0)] * 3
                for w, weight in wts.items():
                    for i, v in enumerate(
                        jet_mul([mp.mpc(*weight[k]) for k in range(3)], ks[w])
                    ):
                        totals[i] += v
                stored = physical["signed_graphs_at_500_GeV"][g]["signed_laurent"]
                abs_graph[g] = []
                for v, y in zip(totals, stored, strict=True):
                    ref = mp.mpc(*y)
                    abs_graph[g].append(mp.nstr(abs(v - ref), 12))
                    gaps["graph_orders"] = max(gaps["graph_orders"], relative(v, ref))
                    counts["graph_orders"] += 1
        common = endpoint(alternative, chart, 52, 9)
        _, previous = point_kernels(reference, (Q(1), *chart))
        if set(previous) != set(common):
            raise ValueError("different overlap word sets")
        for w, jet in previous.items():
            for v, ref in zip(common[w], jet, strict=True):
                gaps["overlap_orders"] = max(gaps["overlap_orders"], relative(v, ref))
                counts["overlap_orders"] += 1
    if max(gaps.values()) > mp.mpf("5e-12"):
        raise ValueError("physical verification failed " + str(gaps))
    return {
        "exact_native_tensor_comparisons": exact,
        "native_charts": [list(map(str, c)) for c in CHARTS],
        "unexpanded_Gauss_orders": gauss_n,
        "unexpanded_Gauss_max_scaled_difference": gauss_gap,
        "quadrature_refinement": {
            "original_order_power": [48, 8],
            "refined_order_power": [68, 10],
        },
        "physical_counts": counts,
        "max_scaled_differences": {k: mp.nstr(v, 12) for k, v in gaps.items()},
        "absolute_signed_refinement_by_order": abs_graph,
        "exact_seconds": t1 - t,
        "unexpanded_kernel_seconds": t2 - t1,
        "physical_refinement_pinches_and_overlap_seconds": perf_counter() - t2,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument("physical", type=Path)
    a = p.parse_args()
    print(
        json.dumps(
            validate(
                json.loads(gzip.decompress(a.table.read_bytes())),
                json.loads(gzip.decompress(a.physical.read_bytes())),
            ),
            indent=2,
        )
    )
