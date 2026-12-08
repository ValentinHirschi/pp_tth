"""Replay the three signed scalar maps and the matched rational-mass T1 master transport."""

import argparse
import fcntl
import gzip
import json
import os
import subprocess
from collections import Counter
from decimal import Decimal, localcontext
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "reduction/fixtures"


def read(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as handle:
        return json.load(handle)


def compare_rows(value, reference, keys):
    for key in keys:
        if value[key] != reference[key]:
            raise ValueError(f"regenerated scalar algebra differs for {key}")


def verify_endpoint(value, reference):
    compare_rows(
        value,
        reference,
        ("native_event", "top_crossed_paper_chart", "native_routing_witness"),
    )
    if not value["mass_shell_and_chart_checked"] or not all(
        s["all_physical_destination_sheets_checked"] for s in value["sources"]
    ):
        raise ValueError("unchecked physical T1 endpoint or sheet")
    counts = Counter()
    with localcontext() as ctx:
        ctx.prec = 100
        for row, stored in zip(value["canonical"], reference["canonical"], strict=True):
            if row["published_row"] != stored["published_row"]:
                raise ValueError("canonical master order changed")
            for a, b in zip(row["coefficients"], stored["coefficients"], strict=True):
                if a["weight"] != b["weight"]:
                    raise ValueError("canonical weight order changed")
                for re, im, err in (
                    ("re", "im", "primary_error"),
                    ("alternate_re", "alternate_im", "alternate_error"),
                ):
                    distance = sum(
                        (Decimal(a[k]) - Decimal(b[k])) ** 2 for k in (re, im)
                    )
                    bound = Decimal(a[err]) + Decimal(b[err])
                    if distance > bound**2:
                        raise ValueError(
                            f"T1 row {row['published_row']} weight {a['weight']} exceeds its stored error"
                        )
                    counts[re] += 1
    if (
        counts != {"re": 190, "alternate_re": 190}
        or value["max_difference_over_combined_errors"] > 1
    ):
        raise ValueError("incomplete or inconsistent two-boundary transport")
    return dict(counts)


def pipeline(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    family = ROOT / "benchmarks/two-loop-eight-line-classification.json"
    points = ROOT / "benchmarks/oracle/two_loop/amplitude_points.json"
    upper = FIXTURES / "two-loop-gg-d0937-complete-native-physical.json.gz"
    numerator = ROOT / "benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz"
    mask = args.reduction_examples.resolve() / "two_loop_mask223"
    fibre = args.reduction_examples.resolve() / "two_loop_s95_fibre"
    times = {}

    def run(name, command):
        t = perf_counter()
        with (out / (name + ".log")).open("w") as log:
            subprocess.run(
                command,
                cwd=ROOT,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
                env={
                    **os.environ,
                    "RAYON_NUM_THREADS": "1",
                    "SYMBOLICA_HIDE_BANNER": "1",
                },
            )
        times[name] = perf_counter() - t

    start = perf_counter()
    seven = out / "triangle.json"
    run(
        "triangle_modular",
        [mask, family, upper, numerator, seven, points, "parametric"],
    )
    run(
        "triangle_exact_proof",
        [mask, "verify-polynomial", family, seven, out / "triangle-proof.json"],
    )
    gen = read(seven)
    compare_rows(
        gen,
        read(FIXTURES / "two-loop-gg-mask223-all-five-reduction.json.gz"),
        ("global_denominator", "ordered_six_line_labels", "ordered_targets", "rows"),
    )
    six = out / "three-six-line.json"
    packed = FIXTURES / "two-loop-gg-mask223-six-to-five-reduction.json.gz"
    run("three_six_line_build", [mask, "six-line", family, upper, numerator, six])
    run(
        "three_six_line_packed_polynomial_proof",
        [mask, "verify-polynomial", family, packed, out / "packed-proof.json"],
    )
    run(
        "three_six_line_packed_native_proof",
        [mask, "verify-six-line", family, packed, points, out / "packed-native.json"],
    )
    built, stored = read(six)["tables"], read(packed)["tables"]
    if set(built) != set(stored) or any(
        built[k]["exact"]["transfer"] != stored[k] for k in stored
    ):
        raise ValueError("six-to-five scalar table differs from its archive")
    s95 = out / "s95.json"
    run(
        "S95_build_and_seven_native_controls",
        [
            fibre,
            family,
            FIXTURES / "two-loop-gg-d0496-complete-native-physical.json.gz",
            FIXTURES / "two-loop-gg-d0496-mask223-physical.json.gz",
            points,
            s95,
            "native",
        ],
    )
    tensor = read(s95)
    compare_rows(
        tensor,
        read(FIXTURES / "two-loop-gg-s95-all-five-outer-reduction.json.gz"),
        (
            "variables",
            "ordered_targets",
            "outer_powers",
            "circuit",
            "ordered_rows_column_and_expression",
            "fractional_outer",
        ),
    )
    endpoint = FIXTURES / "two-loop-gg-d0937-fixed-mass-paper1-point.json"
    h, *invariants = read(endpoint)["mt2_normalized_chart_h_s_t13_t14_t23_t24"]
    if (
        h != tensor["rationalized_mass_ratio"]
        or invariants != read(points)["points"]["paper1"]["native_chart"]
    ):
        raise ValueError(
            "the scalar circuit and transported physical point use different kinematics"
        )
    digest = out / "point-coefficients.json"
    run(
        "S95_fixed_point_rational_coefficients",
        [fibre, "digest", s95, "23/5", *invariants, digest],
    )
    reference_digests = read(FIXTURES / "two-loop-gg-s95-all-five-campaign.json")[
        "independent_persisted_circuit_replays"
    ]
    point = read(digest)
    expected = next(
        r
        for r in reference_digests
        if r["coordinates_D_s_t13_t14_t23_t24"]
        == point["coordinates_D_s_t13_t14_t23_t24"]
    )
    for a, b in zip(point["point_results"], expected["point_results"], strict=True):
        compare_rows(
            a, b, ("matrix", "targets", "nonzero", "ordered_exact_coefficient_blake3")
        )
    t = perf_counter()
    with (out / "T1.json").open("w") as target, (out / "T1.log").open("w") as log:
        subprocess.run(
            [
                args.master_bank.resolve(),
                "d0937-daughters",
                args.ancillaries.resolve(),
                endpoint,
                family,
            ],
            stdout=target,
            stderr=log,
            cwd=ROOT,
            check=True,
            env={**os.environ, "RAYON_NUM_THREADS": "1", "SYMBOLICA_HIDE_BANNER": "1"},
        )
    times["T1_both_boundaries_process"] = perf_counter() - t
    transport = read(out / "T1.json")
    comparisons = verify_endpoint(
        transport, read(ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json")
    )
    return {
        "scope": "Starting from stored graph projections, numerical momentum-point ancillaries and built executables. Rebuild the three scalar maps, check their coefficients and transport 38 T1 canonical masters. Remaining proper integrals and the two graph amplitudes are outside this replay.",
        "fixed_mass_ratio": h,
        "kinematics": invariants,
        "validation_D_for_rational_coefficients": "23/5",
        "stage_wall_seconds": times,
        "triangle_internal": gen["metrics"],
        "S95_internal": tensor["metrics"],
        "T1_boundaries": transport["sources"],
        "stored_T1_complex_comparisons": comparisons,
        "T1_max_scaled_source_difference": transport["max_scaled_source_difference"],
        "end_to_end_seconds_after_admission": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("ancillaries", type=Path, help="2312.08131v2 anc directory")
    parser.add_argument(
        "--reduction-examples",
        type=Path,
        default=ROOT / "reduction/target/release/examples",
    )
    parser.add_argument(
        "--master-bank", type=Path, default=ROOT / "target/release/examples/master_bank"
    )
    args = parser.parse_args()
    queued = perf_counter()
    with open(f"/tmp/pp-tth-symbolica-{os.getuid()}.lock", "a") as permit:
        fcntl.flock(permit, fcntl.LOCK_EX)
        wait = perf_counter() - queued
        report = pipeline(args)
    report["queue_seconds"] = wait
    (args.output / "timings.json").write_text(json.dumps(report, indent=2) + "\n")
    print(
        json.dumps(
            {
                k: report[k]
                for k in (
                    "stage_wall_seconds",
                    "end_to_end_seconds_after_admission",
                    "queue_seconds",
                )
            },
            indent=2,
        )
    )
