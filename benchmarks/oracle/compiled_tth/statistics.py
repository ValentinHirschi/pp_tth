"""Read the official rescue counters in dedicated serial processes built with collect_statistics=true."""

import argparse
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from comparison import compare, gz, mp, points, require


def measure(executable, precision, names):
    registry = points()
    frozen = gz(HERE / "compiled-values.json.gz")
    out = {}
    # Upstream counters use ordinary size_t fields. One worker avoids concurrent counter increments.
    for name in names:
        k = registry[name]
        with tempfile.TemporaryDirectory() as tmp:
            start = time.perf_counter()
            p = subprocess.run(
                [str(executable.resolve()), precision, "1", "1", "0", *k["input"]],
                cwd=tmp,
                text=True,
                capture_output=True,
                check=True,
            )
            wall = time.perf_counter() - start
            counters = {}
            for fname in Path(tmp).glob("pentagon_functions_run_statistics.*.dat"):
                values = list(map(int, fname.read_text().split()))
                require(len(values) == 6, "Incomplete official statistics record")
                counters[fname.name.split(".")[1]] = dict(
                    zip(
                        (
                            "function_evaluator_calls",
                            "whole_function_high_precision_recomputes",
                            "high_precision_failed",
                            "phase_space_points",
                            "invisible_points",
                            "monte_carlo_attempts",
                        ),
                        values,
                        strict=True,
                    )
                )
        require(counters, "Rebuild with collect_statistics=true")
        emitted = {
            ",".join(data[1:3]): mp.mpc(*data[3:])
            for line in p.stdout.splitlines()
            if (data := line.split()) and data[0] == "F"
        }
        reference = frozen[f"{name}.{precision}.{8 if precision == 'dp' else 32}"][
            "functions"
        ]
        require(emitted.keys() == reference.keys(), "Incomplete full vector")
        match = compare(
            {j: (val, mp.mpc(*reference[j])) for j, val in emitted.items()},
            "original fresh-process functional measurement",
        )
        out[name] = {
            "working_precision": precision,
            "workers": 1,
            "process_wall_instrumented_only": wall,
            "official_counters_by_Cpp_type": counters,
            "functions_vs_original_record": match,
            "library_stderr": p.stderr,
        }
    return out


def paths(executable, names, timeout):
    source = points()
    result = {}
    for n in names:
        with tempfile.TemporaryDirectory() as tmp:
            start = time.perf_counter()
            try:
                process = subprocess.run(
                    [
                        str(executable.resolve().with_name("path_probe")),
                        *source[n]["input"],
                    ],
                    cwd=tmp,
                    text=True,
                    capture_output=True,
                    check=True,
                    timeout=timeout,
                )
            except subprocess.TimeoutExpired:
                result[n] = {
                    "status": "timed_out_before_path_returned",
                    "time_limit_seconds": timeout,
                    "wall_seconds": time.perf_counter() - start,
                }
                continue
        segments, *branches = map(int, process.stdout.split())
        require(len(branches) == 1 + segments, "Official path output is incomplete")
        result[n] = {
            "status": "complete",
            "wall_seconds": time.perf_counter() - start,
            "geometric_straight_line_segments": segments,
            "branches_at_vertices": branches,
        }
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable", type=Path)
    p.add_argument("--precision", choices=["dp", "dd"], default="dp")
    p.add_argument(
        "--points",
        nargs="+",
        choices=points(),
        default=["s4", "archived", "paper1", "fresh"],
    )
    p.add_argument(
        "--paths-only",
        action="store_true",
        help="query geometric path segments, including points which have no completed function vector",
    )
    p.add_argument(
        "--path-timeout",
        type=float,
        default=20,
        help="wall limit per geometric path probe, in seconds",
    )
    a = p.parse_args()
    if not a.paths_only and not set(a.points) <= {"s4", "archived", "paper1", "fresh"}:
        p.error(
            "The counter replay supports s4, archived, paper1 and fresh. Use --paths-only for the scale stress point."
        )
    data = (
        paths(a.executable, a.points, a.path_timeout)
        if a.paths_only
        else measure(a.executable, a.precision, a.points)
    )
    print(json.dumps(data, indent=2, sort_keys=True))
