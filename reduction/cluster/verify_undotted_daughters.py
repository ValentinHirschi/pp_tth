"""Rebuild the symbolic four-line tensor rules and check the 112 massive undotted daughter kernels."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import fractional_triangle_four_line
import mpmath as mp
import null_pair_tensor
from evaluate_fractional_triangle import endpoint, point_charts
from light_box_direct import fixture
from null_pair_four_line import gauss, moments
from project_undotted_daughters import (
    archived_kernels,
    induced_weights,
    run,
    select_words,
)
from verify_fractional_triangle import native_checks
from verify_null_pair_tensor import exact_checks


def subset(table, words):
    sectors = []
    for sector in table["sectors"]:
        rows = [row for row in sector["rows"] if tuple(row["word"]) in words]
        if rows:
            sectors.append({**sector, "rows": rows})
    return {**table, "sectors": sectors}


def probe(tables, chart):
    e, t = Q(1, 9), Q(3, 7)
    dim = 4 - 2 * e
    data = []
    for table, count, denominator in (
        (tables[0], 4, dim),
        (tables[1], 6, 4 * dim * (dim - 1)),
    ):
        for sector in table["sectors"]:
            for row in sector["rows"]:
                vals = [Q(0)] * count
                for (kernel, ep, tp), v in null_pair_tensor.polynomial(
                    row, chart
                ).items():
                    vals[kernel] += v * e**ep * t**tp / denominator
                data.append((row["word"], list(map(str, vals))))
    encoded = json.dumps(sorted(data), separators=(",", ":")).encode()
    return {
        "coefficients": sum(len(v) for _, v in data),
        "sha256": hashlib.sha256(encoded).hexdigest(),
    }


def verify(output, signed_output=None):
    start = perf_counter()
    words, _, _ = select_words(*induced_weights())
    charts = point_charts()
    ready = perf_counter()
    null, null_times = null_pair_tensor.build()
    triangle, triangle_times = fractional_triangle_four_line.build()
    tables = [subset(table, words) for table in (null, triangle)]
    built = perf_counter()
    matched = 0
    for current, path in zip(
        tables,
        ("null-pair-complete.json.gz", "fractional-triangle-four-line.json.gz"),
        strict=True,
    ):
        original = subset(fixture(path), words)
        if json.loads(json.dumps(current)) != original:
            raise ValueError(
                "symbolic tensor projector differs from its reference table"
            )
        matched += sum(len(s["rows"]) for s in current["sectors"])
    if matched != len(words):
        raise ValueError("symbolic tables have incomplete coverage")
    before_probe = perf_counter()
    sample = probe(tables, charts["fixed_mass_paper1"])
    after_probe = perf_counter()
    exact = {
        "null_pair": exact_checks(tables[0]),
        "fractional_triangle": native_checks(tables[1]),
    }
    validated = perf_counter()
    times = {
        "select_induced_words_and_read_charts": ready - start,
        "build_both_full_tables_and_select_112": built - ready,
        "full_288_row_null_pair_build": null_times,
        "full_576_row_fractional_triangle_build": triangle_times,
        "check_rebuilt_rows_against_symbolic_archives": before_probe - built,
        "exact_rational_probe_evaluation": after_probe - before_probe,
        "determining_chart_native_angular_checks": validated - after_probe,
    }
    points = {}
    mp.mp.dps = 82
    for name, chart in charts.items():
        reference = archived_kernels(name, chart, words)
        # Give each endpoint its own cold hypergeometric cache, including the two close 500 GeV mass ratios.
        gauss.cache_clear()
        moments.cache_clear()
        tic = perf_counter()
        phases = [mp.expj(2 * mp.pi * j / 24) for j in range(24)]
        radius = mp.mpf(".0003")
        first = null_pair_tensor.point(
            tables[0], chart, [p * radius for p in phases], phases, radius
        )
        mid = perf_counter()
        second = endpoint(tables[1], chart, order=68, power=10)
        evaluated = perf_counter()
        if first.keys() & second.keys() or first.keys() | second.keys() != words:
            raise ValueError("numerical kernels have different support")
        if name == "500_GeV":
            physical_refinement = first | second
        gaps = {}
        for group, values, tolerance in (
            ("null_pair", first, "1e-35"),
            ("fractional_triangle", second, "1e-17"),
        ):
            errors = [
                abs(a - mp.mpc(*b)) / max(1, abs(a))
                for w, series in values.items()
                for a, b in zip(series, reference[w], strict=True)
            ]
            if max(errors) > mp.mpf(tolerance):
                raise ValueError(
                    f"regulator or physical-parameter refinement failed at {name}, {group}"
                )
            gaps[group] = mp.nstr(max(errors), 14)
        times[name] = {
            "cold_null_pair_evaluation": mid - tic,
            "fractional_triangle_evaluation": evaluated - mid,
            "112_kernels_at_point": evaluated - tic,
        }
        points[name] = {
            "chart": list(map(str, chart)),
            "Laurent_values_checked": 3 * len(words),
            "maximum_scaled_difference_from_archived_values": gaps,
        }
    doc = {
        "scope": "Both tensor projectors are obtained by exact algebra at symbolic h and five scattering invariants. The angular checks use independent projected moments at 28 determining rational charts. The numerical refinements use the same analytic kernels as the archived values.",
        "undotted_symbolic_rows_verified": matched,
        "reconstruction_probes": 0,
        "symbolic_cells_in_selected_rules": sum(
            len(r["cells"]) for tab in tables for s in tab["sectors"] for r in s["rows"]
        ),
        "fixed_mass_paper1_epsilon_1_9_parameter_3_7_probe": sample,
        "exact_angular_checks": exact,
        "points": points,
    }
    if signed_output:
        signed_times = run(signed_output, physical_refinement)
        doc["effect_of_refined_112_scalars_on_110_new_contributions"] = (
            signed_times.pop("scalar_refinement_effect")
        )
        times["signed_reduction_from_packed_numerators"] = signed_times
    output.write_text(json.dumps(doc, indent=2) + "\n")
    times["total_in_process_seconds"] = perf_counter() - start
    return times


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--signed-output",
        type=Path,
        help="also reduce the graph inputs and propagate the scalar refinement",
    )
    a = p.parse_args()
    print(json.dumps(verify(a.output, a.signed_output), indent=2))
