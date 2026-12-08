"""Time the available S126 inner reduction from stored graph inputs on one worker."""

import argparse
import gzip
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "fixtures"


def replay(output):
    output.mkdir(exist_ok=True, parents=True)
    table = output / "inner.json.gz"
    phases = output / "build.json"
    start = perf_counter()
    subprocess.run(
        [
            sys.executable,
            "-B",
            HERE / "reduce_s126_tensor_triangle.py",
            "build",
            table,
            "--timings",
            phases,
        ],
        check=True,
    )
    built = perf_counter()
    generated = gzip.decompress(table.read_bytes())
    if generated != gzip.decompress(
        (FIXTURES / "two-loop-gg-s126-complete-inner.json.gz").read_bytes()
    ):
        raise ValueError("the regenerated symbolic rows differ from the stored table")
    proof = output / "validation.json"
    tick = perf_counter()
    with proof.open("w") as file:
        subprocess.run(
            [sys.executable, "-B", HERE / "verify_s126_tensor_triangle.py", table],
            stdout=file,
            check=True,
        )
    validated = perf_counter()
    point = output / "rational-point.json"
    with point.open("w") as file:
        subprocess.run(
            [
                sys.executable,
                "-B",
                HERE / "reduce_s126_tensor_triangle.py",
                "evaluate",
                table,
                "--",
                "1/5",
                "778/21",
                "-376063/14448",
                "-159/25",
                "-103/16",
                "-134237/8925",
                "-3",
                "2",
                "-5",
                "3/2",
                "-7/3",
            ],
            stdout=file,
            check=True,
        )
    evaluated = perf_counter()
    values = json.loads(point.read_bytes())["bubble_coefficients_in_row_order"]
    if len(values) != 105 or any(len(row) != 2 for row in values):
        raise ValueError(
            "the point evaluation is missing a rule or a bubble coefficient"
        )
    return {
        "scope": "Build the symbolic S126 inner map from stored H11 singlet projections, verify independently and evaluate the coefficients at one outer-loop sample. Outer integration and graph assembly remain open.",
        "python": platform.python_version(),
        "exact_table_uncompressed_sha256": hashlib.sha256(generated).hexdigest(),
        "point_values": 2 * len(values),
        "point_file_sha256": hashlib.sha256(point.read_bytes()).hexdigest(),
        "symbolic_build_process_seconds": built - start,
        "independent_validation_process_seconds": validated - tick,
        "exact_point_coefficient_process_seconds": evaluated - validated,
        "build_phases": json.loads(phases.read_bytes()),
        "validation": json.loads(proof.read_bytes()),
        "end_to_end_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.output), indent=2))
