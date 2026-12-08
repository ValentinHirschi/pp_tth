"""Rebuild the three five-line reductions, signed weights, and massless-sector amplitudes."""

import argparse
import gzip
import hashlib
import json
import subprocess
from pathlib import Path
from time import perf_counter

from replay_massless_four_line import FX, run

MATRIX = "two-loop-gg-five-to-four-triangle-reduction.json.gz"
WEIGHTS = "two-loop-gg-five-to-four-triangle-weights.json.gz"
PHYSICAL = "two-loop-gg-massless-five-line-sector-31.json.gz"
DOTTED = "two-loop-gg-five-line-dotted-null-pair-scalars.json.gz"


def replay_dotted(directory):
    directory.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    destination = directory / DOTTED
    physical = run("dotted_null_pair_scalars.py", FX / WEIGHTS, destination)
    built = perf_counter()
    checks = run("verify_dotted_null_pair_scalars.py", FX / WEIGHTS, destination)
    verified = perf_counter()
    payload = gzip.decompress(destination.read_bytes())
    if payload != gzip.decompress((FX / DOTTED).read_bytes()):
        raise ValueError("different dotted null-pair result")
    return {
        "physical": physical,
        "checks": checks,
        "physical_process_seconds": built - start,
        "verification_process_seconds": verified - built,
        "output_logical_sha256": hashlib.sha256(payload).hexdigest(),
        "end_to_end_driver_seconds": perf_counter() - start,
    }


def replay(directory, binary):
    directory.mkdir(parents=True, exist_ok=False)
    root = FX.parents[1]
    clock = perf_counter()
    steps = {}

    def measure(name, action, *args):
        start = perf_counter()
        steps[name] = action(*args)
        steps[name + "_wall_seconds"] = perf_counter() - start

    matrix = FX / MATRIX
    if binary:
        matrix = directory / MATRIX
        demand = directory / "demand.json"
        raw = directory / "five-to-four-rust.json"
        measure("native_demand", run, "reduce_five_line_triangles.py", "demand", demand)
        start = perf_counter()
        subprocess.run(
            [
                str(binary.resolve()),
                "five-to-four",
                str(root / "benchmarks/two-loop-eight-line-classification.json"),
                str(demand),
                str(raw),
            ],
            check=True,
        )
        steps[
            "Rust_symbolic_build_with_polynomial_and_off_shell_checks_wall_seconds"
        ] = perf_counter() - start
        measure(
            "pack_matrices",
            run,
            "reduce_five_line_triangles.py",
            "pack-matrix",
            matrix,
            "--rust-report",
            raw,
        )
    measure(
        "signed_reduction",
        run,
        "reduce_five_line_triangles.py",
        "project",
        directory / WEIGHTS,
    )
    measure(
        "determining_comparisons",
        run,
        "verify_five_line_triangles.py",
        matrix,
        directory / WEIGHTS,
    )
    measure(
        "independent_tensor_check",
        run,
        "verify_massless_triangle_daughters.py",
        directory / WEIGHTS,
    )
    measure(
        "physical",
        run,
        "evaluate_massless_five_line.py",
        directory / WEIGHTS,
        directory / PHYSICAL,
    )
    checks = {}
    for path in [
        *([matrix] if binary else []),
        directory / WEIGHTS,
        directory / PHYSICAL,
    ]:
        data = gzip.decompress(path.read_bytes())
        if data != gzip.decompress((FX / path.name).read_bytes()):
            raise ValueError(f"different regenerated output {path.name}")
        checks[path.name] = hashlib.sha256(data).hexdigest()
    return {
        "scope": "Two archived native 500 GeV graph fits and crossing, prior five-line weights for the independent comparison, and two pre-existing T1 endpoint transports. A supplied Rust executable additionally rebuilds and certifies the generic five-to-four matrices. No compile, queue wait, or RustRed fresh-prime run is included.",
        "generic_matrices_regenerated": bool(binary),
        "stages": steps,
        "output_logical_sha256": checks,
        "end_to_end_driver_seconds": perf_counter() - clock,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--dotted-null-pair",
        action="store_true",
        help="replay and verify the fourteen massive scalar daughter terms",
    )
    mode.add_argument(
        "--binary",
        type=Path,
        help="release two_loop_mask223 executable for regeneration of the generic scalar matrices",
    )
    a = p.parse_args()
    result = (
        replay_dotted(a.new_directory)
        if a.dotted_null_pair
        else replay(a.new_directory, a.binary)
    )
    print(json.dumps(result, indent=2))
