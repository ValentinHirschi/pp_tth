"""Generate the two light-box fits, reverse their loop routing and sum all helicities in the scalar basis."""

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

from reproduce_light_box_pair import CLUSTER, IDS, NAMES, ROOT, fit

sys.path.insert(0, str(CLUSTER))
import numpy as np
from project_light_box_pair import sum_numerators
from shared_triangle_chain import native_weights
from verify_light_box_reversal import (
    affine_cartesian,
    check_routings,
    check_spin,
    colour_check,
    light_box,
)


def check_colours(paths):
    maps, raw_quadratic = zip(*(affine_cartesian(p) for p in paths), strict=True)
    if maps[0].keys() != maps[1].keys():
        raise ValueError("Cartesian supports differ")
    residual = np.zeros((3, 16))
    scale = residual.copy()
    reversal = np.zeros((3, 16, 3))
    norm = reversal.copy()
    for word, a in maps[0].items():
        b = maps[1][word]
        for v in (a, b):
            residual = np.maximum(
                residual, abs(v[:, :, :2] + 6 * v[:, :, 2:3]).max(axis=2)
            )
            scale = np.maximum(scale, abs(v).max(axis=2))
        sign = (-1) ** (sum(word[4:8]) + word[9])
        reversal = np.maximum(reversal, abs(a - sign * b))
        norm = np.maximum(norm, np.maximum(abs(a), abs(b)))
    colour_error = (residual / np.maximum(1, scale)).max(axis=1)
    reversal_error = (reversal / np.maximum(1, norm)).max(axis=(1, 2))
    if max(max(colour_error), max(reversal_error)) > 1e-8:
        raise ValueError("native colours or charge reversal fail the full spin check")
    comparisons_per_order = len(maps) * len(maps[0]) * 16 * 2
    return {
        "monomials_per_graph": len(maps[0]),
        "quadratic_input_maximum_before_conversion": raw_quadratic,
        "ordered_colour_multipliers_from_singlet": [-6, -6, 1],
        "colour_comparisons_complex": 3 * comparisons_per_order,
        "colour_comparisons_at_affine_orders": 2 * comparisons_per_order,
        "colour_comparisons_zero_by_degree_certificate": comparisons_per_order,
        "max_colour_absolute_error_by_epsilon": residual.max(axis=1).tolist(),
        "max_colour_scaled_per_helicity_by_epsilon": colour_error.tolist(),
        "max_reversal_scaled_per_component_by_epsilon": reversal_error.tolist(),
    }


def build(binary, scratch, native, output):
    start = perf_counter()
    scratch.mkdir(parents=True, exist_ok=False)
    reports = []
    times = {}
    for i, (g, gid) in enumerate(zip(NAMES, IDS, strict=True)):
        if native:
            reports.append(native[2 * i : 2 * i + 2])
        else:
            paths, elapsed = fit(binary, scratch, g, gid)
            reports.append(paths)
            times[g + "_native_fit"] = elapsed
    graphs = [
        light_box(graph, name) for (graph, _), name in zip(reports, NAMES, strict=True)
    ]
    order = check_routings(*graphs)
    validate_start = perf_counter()
    validation = check_colours([weights for _, weights in reports])
    validation.update(
        closed_loop_orders=order,
        explicit_colour_trace_checks=colour_check(order),
        exact_spin_trace_comparisons=check_spin(),
    )
    times["Cartesian_spin_colour_validation_seconds"] = perf_counter() - validate_start
    anchors = []
    for name in NAMES:
        doc = json.loads(
            gzip.decompress(
                (
                    ROOT
                    / "benchmarks"
                    / ("two-loop-" + name + "-uncut-scalar-numerator.json.gz")
                ).read_bytes()
            )
        )
        anchors.append(doc)
    chart = anchors[0]["exact_kinematic_chart"]
    all_rows = {}
    refs, timings = [], []
    for h in range(16):
        ws = []
        for i, ((graph, weights), anchor) in enumerate(
            zip(reports, anchors, strict=True)
        ):
            t = perf_counter()
            key = f"{NAMES[i]}-h{h}"
            spec = scratch / (key + "-chart.json")
            out = scratch / (key + ".json")
            spec.write_text(json.dumps({**anchor["input_chart"], "helicity": h}) + "\n")
            with out.open("w") as stream:
                subprocess.run(
                    [binary, "two-loop-scalar-requests", graph, weights, spec],
                    cwd=ROOT,
                    env={**os.environ, "PP_TTH_POINT_INDEX": "0"},
                    stdout=stream,
                    check=True,
                )
            doc = json.loads(out.read_bytes())
            timings.append(
                {
                    "helicity": h,
                    "graph": NAMES[i],
                    "native_substitution_seconds": doc["substitution_seconds"],
                    "conversion_and_readback_seconds": perf_counter() - t,
                }
            )
            for k in (
                "point",
                "model_fingerprint",
                "physical_edge_order",
                "isp_forms",
                "isp_constants",
                "exact_kinematic_chart",
                "native_id",
            ):
                if doc[k] != anchor[k] or (
                    k == "exact_kinematic_chart" and doc[k] != chart
                ):
                    raise ValueError(f"{key} differs from the reference {k}")
            if (doc["helicity_index"], doc["ordered_colour_index"]) != (h, 2) or doc[
                "cubic_spin_degree_certificate"
            ]["maximum_degree"] != 1:
                raise ValueError(f"{key} has a different spin or regulator degree")
            if h == 11 and doc["rows"] != anchor["rows"]:
                raise ValueError(
                    f"{key} differs from the independently stored H11 projection"
                )
            ws.append(native_weights(doc))
        summed = sum_numerators(*ws)
        if (
            ws[0].keys() != ws[1].keys()
            or ws[0].keys() != summed.keys()
            or (h and all_rows.keys() != summed.keys())
        ):
            raise ValueError(
                "the scalar support changes between orientations or helicities"
            )
        for word, values in summed.items():
            if any(any(p) for p in values[2:]):
                raise ValueError("non-affine native regulator dependence")
            (ar, ai), (br, bi) = (values + [(Q(0), Q(0))] * 2)[:2]
            all_rows.setdefault(word, []).extend((ar, ai, br, bi))
        refs.append([len(ws[0]), len(ws[1]), len(summed)])
    packed = []
    for word, vals in sorted(all_rows.items()):
        den = max(v.denominator for v in vals)
        if len(vals) != 64 or den & (den - 1):
            raise ValueError(
                "expected binary-rational coefficients for all sixteen helicities"
            )
        packed.append(
            [
                word,
                den.bit_length() - 1,
                [v.numerator * (den // v.denominator) for v in vals],
            ]
        )
    doc = {
        "schema": "ttH-D0937-D0939-all-spin-singlet-numerator-v1",
        "point": anchors[0]["point"],
        "chart": chart,
        "native_graphs": list(IDS),
        "model_fingerprint": anchors[0]["model_fingerprint"],
        "Cartesian_sha256": [
            hashlib.sha256(p.read_bytes()).hexdigest() for _, p in reports
        ],
        "spin_order": "h=8i1+4i2+2it+itbar, with bit 0 for negative helicity and 1 for positive.",
        "regulator_degree": 1,
        "flavour": "n_l^1",
        "colour_multipliers": [-6, -6, 1],
        "row_encoding": "[canonical integral, b, integers]. Divide integers by 2^b. Each of the 16 helicities stores Re N0, Im N0, Re N1, Im N1 in order.",
        "word_counts_left_right_sum_per_helicity": refs,
        "words": packed,
    }
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    output.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
    return {
        "from_existing_Cartesian_fits": bool(native),
        "logical_sha256": hashlib.sha256(raw).hexdigest(),
        "native_checks": validation,
        "phases_seconds": times,
        "scalar_conversion_measurements": timings,
        "end_to_end_driver_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--binary", type=Path, default=ROOT / "target/release/examples/contract_graph"
    )
    p.add_argument("--native-inputs", nargs=4, type=Path)
    p.add_argument(
        "--physical-output",
        type=Path,
        help="also reduce every spin and the Born interference",
    )
    a = p.parse_args()
    start = perf_counter()
    binary = a.binary.resolve()
    result = build(
        binary,
        a.new_directory.resolve(),
        [x.resolve() for x in a.native_inputs] if a.native_inputs else None,
        a.output,
    )
    if a.physical_output:
        direct = json.loads(
            subprocess.check_output(
                [binary, "gg-born-colours"],
                env={**os.environ, "PP_TTH_POINT_INDEX": "0"},
                cwd=ROOT,
            )
        )
        if direct != json.loads(
            (ROOT / "reduction/fixtures/two-loop-gg-light-box-born.json").read_bytes()
        ):
            raise ValueError("direct ordered Born disagrees with the reference")
        result["all_helicity_integration"] = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    "-B",
                    CLUSTER / "project_light_box_helicities.py",
                    a.output.resolve(),
                    a.physical_output.resolve(),
                ],
                cwd=ROOT,
            )
        )
    result["full_driver_seconds"] = perf_counter() - start
    print(json.dumps(result, indent=2))
