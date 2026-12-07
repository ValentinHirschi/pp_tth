"""Check the complete double-light complex coefficients against independent inputs.

Requires mpmath and numpy. The native JSON comes from the two_loop_light_squared example.
"""

import argparse
import csv
import json
import math
import os
import platform
import runpy
from pathlib import Path
import statistics

import mpmath as mp
import numpy as np


BENCH = Path(__file__).resolve().parent
POWERS = tuple(range(-4, 2))
STRIPPED = (16 * math.pi**2) ** 2
CLIFFORD = runpy.run_path(str(BENCH / "oracle/two_loop_gg/light_squared_spin.py"))[
    "epsilon_overlaps"
]


def rows(relative):
    with (BENCH / "oracle" / relative).open() as stream:
        return list(csv.DictReader(stream))


def z(pair):
    if isinstance(pair, dict):
        return complex(pair["re"], pair["im"])
    return complex(*pair)


def cauchy(x, mu, radius, count):
    """Project the exact complex-dimension functions on a Laurent circle."""
    with mp.workdps(72):
        x, mu, r = mp.mpf(x), mp.mpf(mu), mp.mpf(radius)
        sums = [[mp.mpc(0) for _ in POWERS] for _ in range(5)]
        ell = mp.log(mu / x) + mp.euler + mp.j * mp.pi
        k = 1 / (32 * mp.pi**2)
        for j in range(count):
            e = r * mp.exp(2 * mp.pi * mp.j * j / count)
            d = 4 - 2 * e
            scaled_bubble = (
                k
                * mp.gamma(e)
                * mp.gamma(1 - e) ** 2
                * mp.exp(e * ell)
                / mp.gamma(2 - 2 * e)
            )
            p = -2 * (d - 2) / (d - 1) * scaled_bubble
            w = 2 * (d - 4) / ((d - 2) * (d - 1)) * scaled_bubble
            ct = 4 * k / (3 * e)
            for accum, amplitude in zip(
                sums, (p**2, (p + ct) ** 2, p * w, (p + 2 * ct) * w, ct**2)
            ):
                for i, power in enumerate(POWERS):
                    accum[i] += amplitude / (e**power)
        return [[complex(k / count) for k in ser] for ser in sums]


def scalar_and_helicity(point, mg5):
    x, mu = point["s_over_mt_squared"], point["mu_squared_over_mt_squared"]
    analytic = cauchy(x, mu, "0.061", 48)
    independent_contour = cauchy(x, mu, "0.031", 64)
    contour_difference = max(
        abs(a - b)
        for aa, bb in zip(analytic, independent_contour)
        for a, b in zip(aa, bb)
    )
    assert contour_difference < 1e-33, (point["point"], contour_difference)
    # The exact W/P ratio eliminates every nontrivial gamma coefficient
    # from the renormalized commutator through the finite term. At order
    # epsilon only the finite, renormalized one-loop polarization survives.
    c = 1 / (24 * math.pi**2)
    a = 5 / 3 + math.log(mu / x) + 1j * math.pi
    simple = [0j, 0j, 0j, -c * c / 2, -c * c, c * c * (a * a - 3) / 2]
    actual = point["gg"]["renormalized_weights_per_nl_squared"]["commutator"]
    simple_error = max(abs(z(v) - w) for v, w in zip(actual, simple))
    assert simple_error < 2e-16
    scalar = 0.0
    for channel, blocks in (
        ("qqbar", ((0, None), (1, None))),
        ("gg", ((None, 2), (4, 3))),
    ):
        q = point[channel]
        for scheme, (tree, current) in zip(("bare", "renormalized"), blocks):
            weights = q[f"{scheme}_weights_per_nl_squared"]
            for basis, index in (("born", tree), ("commutator", current)):
                for n in range(6):
                    expected = 0 if index is None else analytic[index][n]
                    error = abs(z(weights[basis][n]) - expected)
                    scalar = max(scalar, error)
                    assert error < 2e-15 + 3e-14 * abs(expected), (
                        point["point"],
                        channel,
                        scheme,
                        basis,
                        n,
                        error,
                    )
    helicity = {
        "complex_checks": 0,
        "max_absolute": 0.0,
        "max_stripped_absolute_over_sum_born": 0.0,
    }
    for channel, dataset in mg5.items():
        q = point[channel]
        lookup = {
            "".join("+" if s > 0 else "-" for s in row["helicities"]): row
            for row in q["helicities"]
        }
        lookup["sum"] = q
        selected = [r for r in dataset if r["point"] == point["point"]]
        if selected:
            assert len(selected) == 17 and len(lookup) == 17
        for r in selected:
            h = lookup[r["helicity"]]
            tree = 2 * float(r["born"])
            if channel == "gg":
                # Recover the signed commutator overlap from the finite MadLoop
                # one-flavour amplitude. Its scalar coefficient is W[0].
                finite = complex(
                    float(r["light_bare_re_eps_0"]), float(r["light_bare_im_eps_0"])
                )
                current = finite * (-3 * 16 * math.pi**2)
            for n in range(6):
                if channel == "qqbar":
                    values = (tree * analytic[0][n], tree * analytic[1][n])
                else:
                    values = (
                        current * analytic[2][n],
                        current * analytic[3][n] + tree * analytic[4][n],
                    )
                for scheme, expected in zip(("bare", "renormalized"), values):
                    delta = abs(expected - z(h[f"{scheme}_interference"][n]))
                    relative = delta * STRIPPED / point[f"{channel}_born"]
                    assert relative < 4e-8, (
                        point["point"],
                        channel,
                        r["helicity"],
                        scheme,
                        POWERS[n],
                        relative,
                    )
                    helicity["complex_checks"] += 1
                    helicity["max_absolute"] = max(delta, helicity["max_absolute"])
                    helicity["max_stripped_absolute_over_sum_born"] = max(
                        relative, helicity["max_stripped_absolute_over_sum_born"]
                    )
    ward = {}
    overlaps = CLIFFORD(
        point["momenta"], point["top_mass"], extra_check=True, ward=ward
    )
    spin = {"complex_checks": 0, "max_stripped_absolute_over_own_sum_born": 0.0}
    for channel in ("qqbar", "gg"):
        for ren in (False, True):
            if channel == "qqbar":
                factors = ((0, 1 if ren else 0),)
            else:
                factors = ((1, 4), (2, 3)) if ren else ((2, 2),)
            for cdr in (False, True):
                prefix = ("cdr_" if cdr else "") + ("renormalized" if ren else "bare")
                for n in range(6):
                    expected = sum(
                        overlaps[o][k] * analytic[f][n - k]
                        for o, f in factors
                        for k in range(min(2 if cdr else 0, n) + 1)
                    )
                    actual = z(point[channel][prefix + "_interference"][n])
                    difference = (
                        abs(expected - actual) * STRIPPED / point[channel + "_born"]
                    )
                    assert difference < 3e-9, (
                        point["point"],
                        channel,
                        prefix,
                        POWERS[n],
                        difference,
                    )
                    spin["max_stripped_absolute_over_own_sum_born"] = max(
                        spin["max_stripped_absolute_over_own_sum_born"], difference
                    )
                    spin["complex_checks"] += 1
    spin["max_absolute_gg_closed_formula_residual"] = simple_error
    spin.update(ward)
    return scalar, contour_difference, helicity, spin


def real_comparisons(point, tables):
    name = point["point"]
    refs = []

    def record(source, scheme, power, computed, target, rounding, allowed):
        error = abs(computed - target)
        assert error <= allowed, (
            name,
            source,
            scheme,
            power,
            computed,
            target,
            error,
            allowed,
        )
        refs.append(
            {
                "source": source,
                "scheme": scheme,
                "epsilon_power": power,
                "native_in_reference_convention": computed,
                "published": target,
                "published_absolute_uncertainty": rounding,
                "absolute_difference": error,
            }
        )

    for row in tables["agarwal"]:
        if row["point"] != name or row["structure"] != "ll":
            continue
        power = int(row["epsilon_power"])
        i = power + 4
        bare = row["scheme"] == "bare"
        q = point["qqbar"][
            "cdr_bare_interference" if bare else "cdr_renormalized_interference"
        ]
        shift = 2 * (
            math.log(4 * math.pi)
            - float(mp.euler)
            - math.log(point["mu_squared_over_mt_squared"])
        )
        val = (
            sum(shift**k / math.factorial(k) * z(q[i - k]).real for k in range(i + 1))
            if bare
            else z(q[i]).real
        )
        val *= (8 * math.pi**2) ** 2
        err = float(row["absolute_error"])
        # Point 1's bare and renormalized finite estimates differ from the
        # analytic result by 3.32 quoted uncertainties; retain the residuals.
        record(
            "Agarwal qqbar C_ll",
            row["scheme"],
            power,
            val,
            float(row["value"]),
            err,
            4 * err + 5e-12,
        )
    for key in ("chen", "wang"):
        for row in tables[key]:
            if row["point"] != name or row["evaluation"] != "exact":
                continue
            power = int(row["epsilon_power"])
            val = (
                z(point["gg"]["cdr_renormalized_interference"][power + 4]).real
                * STRIPPED
            )
            scale = tables["boost_factors"].get(name, 1.0)
            target = float(row["nl2"]) * scale
            err = float(row["rounding_nl2"]) * scale
            # Wang provides angles rounded to its printed precision.
            kin_error = (2e-6 if key == "wang" else 1e-12) * point["gg_born"]
            record(
                key + " gg n_l²",
                "UV CDR",
                power,
                val,
                target,
                err,
                err + kin_error + 3e-14,
            )
    for row in tables["chen_qq"]:
        if (
            row["point"] == name
            and row["channel"] == "qqbar"
            and row["structure"] == "F_l"
        ):
            power = int(row["epsilon_power"])
            # All four renormalized poles vanish; the QQ colour projector is immaterial at zero.
            assert float(row["value"]) == 0.0
            v = (
                z(point["qqbar"]["cdr_renormalized_interference"][power + 4]).real
                * STRIPPED
            )
            record(
                "Chen qqbar F_l",
                "UV CDR",
                power,
                v,
                0.0,
                float(row["absolute_error"]),
                1e-12 * point["qqbar_born"],
            )
    return refs


def dimensional_ward_summary(points):
    dimensions = {}
    total_checks = 0
    total_extra = 0
    for d in (4, 6, 8, 10):
        data = [
            p["independent_clifford_spin"]["ward_by_dimension"][str(d)] for p in points
        ]
        modes = {}
        for key in ("axial_partner", "gauge_shifted_partner"):
            runs = [row[key] for row in data]
            checks = sum(r["checks"] for r in runs)
            extra = sum(r["checks_with_extra_dimensional_partner"] for r in runs)
            assert checks == len(points) * 6 * (d - 2) and extra == len(points) * 6 * (
                d - 4
            )
            total_checks += checks
            total_extra += extra
            modes[key] = {
                "checks": checks,
                "checks_with_extra_dimensional_partner": extra,
                "max_relative_residual": max(r["max_relative_residual"] for r in runs),
                "max_relative_extra_dimensional_partner_residual": max(
                    r["max_relative_extra_dimensional_partner_residual"] for r in runs
                )
                if extra
                else None,
                "max_relative_by_replaced_leg_and_structure": np.max(
                    [r["max_relative_by_replaced_leg_and_structure"] for r in runs],
                    axis=0,
                ).tolist(),
                "wall_seconds": sum(r["wall_seconds"] for r in runs),
                "process_cpu_seconds": sum(r["process_cpu_seconds"] for r in runs),
            }
            if key == "gauge_shifted_partner":
                modes[key]["min_abs_commutator_projector_term"] = min(
                    r["min_abs_commutator_projector_term"] for r in runs
                )
        wall = sum(row["reference_norm_wall_seconds"] for row in data)
        cpu = sum(row["reference_norm_process_cpu_seconds"] for row in data)
        dimensions[str(d)] = {
            **modes,
            "reference_norm_wall_seconds": wall,
            "reference_norm_process_cpu_seconds": cpu,
            "incremental_wall_seconds": wall
            + sum(m["wall_seconds"] for m in modes.values()),
            "incremental_process_cpu_seconds": cpu
            + sum(m["process_cpu_seconds"] for m in modes.values()),
        }
    assert total_checks == len(points) * 240 and total_extra == len(points) * 144
    extended_wall = dimensions["4"]["gauge_shifted_partner"]["wall_seconds"] + sum(
        dimensions[str(d)]["incremental_wall_seconds"] for d in (6, 8, 10)
    )
    extended_cpu = dimensions["4"]["gauge_shifted_partner"][
        "process_cpu_seconds"
    ] + sum(dimensions[str(d)]["incremental_process_cpu_seconds"] for d in (6, 8, 10))
    return {
        "all_checks": total_checks,
        "checks_added_to_original_D4_axial": total_checks
        - dimensions["4"]["axial_partner"]["checks"],
        "wall_seconds_added_to_original_D4_axial": extended_wall,
        "process_cpu_seconds_added_to_original_D4_axial": extended_cpu,
        "checks_with_extra_dimensional_partner": total_extra,
        "structures": ["T^a T^b tree", "T^b T^a tree", "commutator current"],
        "replaced_legs": ["gluon 1", "gluon 2"],
        "partner_gauge_shift": "e_other + (3/8) p_other/E_other",
        "residual": "Frobenius norm of (slash(pt)+mt) M (slash(ptbar)-mt), divided by the largest physical chain norm at the same event and D",
        "timing": "Ward replacements plus the physical reference norm, excluding tree and Clifford work common to the original spin trace check",
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "thread_environment": {
                k: os.environ.get(k)
                for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
            },
        },
        "incremental_wall_seconds": sum(
            r["incremental_wall_seconds"] for r in dimensions.values()
        ),
        "incremental_process_cpu_seconds": sum(
            r["incremental_process_cpu_seconds"] for r in dimensions.values()
        ),
        "dimensions": dimensions,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("native", type=Path)
    args = ap.parse_args()
    native = json.loads(args.native.read_bytes())
    mg5 = {"gg": rows("gg_light.csv"), "qqbar": rows("qqbar_madloop.csv")}
    for source in (
        "two_loop/chen_gg_one_loop.csv",
        "two_loop_gg/boosted_gg_one_loop.csv",
    ):
        for r in rows(source):
            # A five-minus-zero flavour difference at mu=mt isolates the
            # light HV finite term. The massless MS-bar Born counterterm
            # is a pure pole and has no finite term for physical helicities.
            mg5["gg"].append(
                {
                    "point": r["point"],
                    "helicity": r["helicity"],
                    "born": r["born"],
                    **{
                        "light_bare_" + part + "_eps_0": (
                            float(r["five_light_one_top_" + part + "_0"])
                            - float(r["zero_light_one_top_" + part + "_0"])
                        )
                        / 5
                        for part in ("re", "im")
                    },
                }
            )
    tables = {
        "agarwal": rows("two_loop/agarwal_components.csv"),
        "chen": rows("two_loop_gg/chen_poles.csv"),
        "wang": rows("two_loop_gg/boosted_interferences.csv"),
        "chen_qq": rows("two_loop/chen_components.csv"),
        "boost_factors": {
            q["point"]: q["table_sum_to_chen_common"]
            for q in json.loads(
                (BENCH / "oracle/two_loop_gg/boosted_born.json").read_bytes()
            )["events"]
        },
    }
    published_born = {p["point"]: float(p["A0"]) for p in rows("published.csv")}
    paper_finite = []
    points = []
    for q in native["points"]:
        scalar, contour, helicity, spin = scalar_and_helicity(q, mg5)
        checks = real_comparisons(q, tables)
        if q["point"] in published_born:
            expected = (
                published_born[q["point"]]
                * 4
                / 9
                * ((5 / 3 - math.log(4)) ** 2 - math.pi**2)
            )
            actual = (
                z(q["qqbar"]["cdr_renormalized_interference"][4]).real
                * (8 * math.pi**2) ** 2
            )
            assert abs(expected - actual) < 2e-11
            paper_finite.append(
                {
                    "point": q["point"],
                    "exact_from_published_born": expected,
                    "native": actual,
                    "absolute_difference": abs(actual - expected),
                }
            )
        spectra = {}
        for channel in ("qqbar", "gg"):
            spectra[channel] = {
                "born": q[channel + "_born"],
                **{
                    spin + scheme: [
                        [z(v).real, z(v).imag]
                        for v in q[channel][spin + scheme + "_interference"]
                    ]
                    for spin in ("", "cdr_")
                    for scheme in ("bare", "renormalized")
                },
            }
        points.append(
            {
                "point": q["point"],
                "s_over_mt_squared": q["s_over_mt_squared"],
                "mu_squared_over_mt_squared": q["mu_squared_over_mt_squared"],
                "spectra": spectra,
                "scalar_weight_max_abs_difference": scalar,
                "cauchy_circle_max_abs_difference": contour,
                "independent_madloop_spin": helicity,
                "independent_clifford_spin": spin,
                "published_cdr": checks,
                "seconds": q["seconds"],
                **{k: v for k, v in q.items() if k.startswith("max_")},
            }
        )
    approximate = []
    for row in tables["wang"]:
        if row["evaluation"] != "semi_massive" or row["epsilon_power"] != "0":
            continue
        point = next(p for p in points if p["point"] == row["point"])
        exact = point["spectra"]["gg"]["cdr_renormalized"][4][0] * STRIPPED
        approx = float(row["nl2"]) * tables["boost_factors"][row["point"]]
        approximate.append(
            {
                "point": row["point"],
                "exact_cdr_finite_this_work": exact,
                "published_semi_massive_finite": approx,
                "relative_difference_to_exact": (approx - exact) / exact,
            }
        )
    assert len(approximate) == 3
    source_groups = {}
    for p in points:
        for r in p["published_cdr"]:
            stats = source_groups.setdefault(
                r["source"],
                {
                    "rows": 0,
                    "max_absolute_difference": 0.0,
                    "max_fraction_of_nonzero_printed_uncertainty": 0.0,
                },
            )
            stats["rows"] += 1
            stats["max_absolute_difference"] = max(
                stats["max_absolute_difference"], r["absolute_difference"]
            )
            if r["published_absolute_uncertainty"]:
                stats["max_fraction_of_nonzero_printed_uncertainty"] = max(
                    stats["max_fraction_of_nonzero_printed_uncertainty"],
                    r["absolute_difference"] / r["published_absolute_uncertainty"],
                )
    assert len(points) == 15
    assert sum(p["independent_madloop_spin"]["complex_checks"] for p in points) == 3468
    assert {k: v["rows"] for k, v in source_groups.items()} == {
        "Agarwal qqbar C_ll": 18,
        "chen gg n_l²": 16,
        "Chen qqbar F_l": 16,
        "wang gg n_l²": 12,
    }
    summary = {
        "native_events": len(points),
        "explicit_ward_replacements": dimensional_ward_summary(points),
        "max_absolute_gg_renormalized_closed_formula_residual": max(
            p["independent_clifford_spin"]["max_absolute_gg_closed_formula_residual"]
            for p in points
        ),
        "coherent_input_error_disc_complex_comparisons": len(points) * 1008,
        "renormalized_qq_finite_from_published_born": paper_finite,
        "analytic_current_coefficients": len(points) * 48,
        "native_against_gg_ir_operator_complex_poles": len(points) * 17 * 4,
        "ordered_tree_and_commutator_ward_checks": sum(
            p["independent_clifford_spin"]["ward_checks"] for p in points
        ),
        "max_relative_ward_residual": max(
            p["independent_clifford_spin"]["max_relative_ward_residual"] for p in points
        ),
        "independent_gamma_and_clifford_hv_cdr_complex_sums": sum(
            p["independent_clifford_spin"]["complex_checks"] for p in points
        ),
        "clifford_max_stripped_absolute_over_sum_born": max(
            p["independent_clifford_spin"]["max_stripped_absolute_over_own_sum_born"]
            for p in points
        ),
        "madloop_spin_complex_interferences": sum(
            p["independent_madloop_spin"]["complex_checks"] for p in points
        ),
        "madloop_max_stripped_absolute_over_sum_born": max(
            p["independent_madloop_spin"]["max_stripped_absolute_over_sum_born"]
            for p in points
        ),
        "max_absolute_native_vs_independent_scalar_weight": max(
            p["scalar_weight_max_abs_difference"] for p in points
        ),
        "published_cdr": source_groups,
        "boosted_finite_approximation_comparison": approximate,
        "seconds_median": {
            k: statistics.median(p["seconds"][k] for p in points)
            for k in points[0]["seconds"]
        },
        **{k: max(p[k] for p in points) for k in points[0] if k.startswith("max_")},
    }
    print(
        json.dumps(
            {
                "schema": "pp-tth-double-light-two-loop-check-v1",
                "epsilon_powers": list(POWERS),
                "normalization": "g_s=y_t=1, coefficient per n_l² at T_F=1/2 with both 1/(16π²), positive-energy Feynman +i0",
                "observable": "Signed complex unaveraged 2<B|M2>. Unprefixed spin sums use HV and the cdr_ fields use CDR.",
                "source": native["source"],
                "source_s_over_mt_squared": native["source_s_over_mt_squared"],
                "source_precision": "archived RustFlow timelike native AMF, transported to x=63/4. Amplitude arithmetic is binary64.",
                "independent_weights": "72-decimal gamma functions on 48/64 complex-epsilon samples, radii 0.061 and 0.031",
                "independent_hv_cdr_spin": "Dirac spin traces and explicit SU(3) generators at D=4,6,8 with D=10 verification, all 15 events",
                "independent_hv_spin": "MadLoop tree and one-loop finite gg light differences at 12 events, qqbar Born at 5 events, all 16 helicities and their sum",
                "weight_preparation_seconds": native["weight_preparation_seconds"],
                "summary": summary,
                "points": points,
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
