"""Call the compiled official functions at a checked rational event, retaining full complex values and costs."""

import argparse
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from points import MT2, Q, from_native, physical, points, require


def evaluate(
    executable,
    event,
    precision,
    workers,
    repeats,
    profile,
    geometry=None,
    timeout=None,
    validation_seconds=0,
):
    begun = time.perf_counter()
    k = (points() if geometry is None else geometry)[event]
    inputs = k["input"]
    chart_seconds = time.perf_counter() - begun + validation_seconds
    command = [
        str(executable.resolve()),
        precision,
        str(workers),
        str(repeats),
        str(int(profile)),
        *inputs,
    ]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    result = subprocess.run(
        command, capture_output=True, text=True, check=False, timeout=timeout
    )
    elapsed = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if result.returncode:
        raise RuntimeError(
            f"Compiled evaluator exited {result.returncode}: {result.stderr[-1200:]} {result.stdout[-1200:]}"
        )
    functions, roots, stages, repeat_errors = {}, {}, {}, {}
    for line in result.stdout.splitlines():
        v = line.split()
        if not v:
            continue
        if v[0] == "F":
            key = ",".join(v[1:3])
            require(key not in functions, "Repeated function output")
            functions[key] = v[3:]
        elif v[0] == "ROOT":
            roots[v[1]] = v[2:]
        elif v[0] == "TIME":
            stages[v[1]] = float(v[2])
        elif v[0] == "REPEAT":
            repeat_errors[v[1]] = {"function": v[2:4], "max_scaled": v[4]}
        else:
            raise ValueError(f"Unexpected public-library output {line}")
    require(
        len(functions) == 211 and len(roots) == 14 and "full_0" in stages,
        "Incomplete evaluator output",
    )
    require(all(len(z) == 2 for z in functions.values()), "Incomplete complex result")
    return {
        "point": event,
        "input": inputs,
        "native_to_library_scale": str(k["scale"]),
        "precision": precision,
        "workers": workers,
        "repeats": repeats,
        "weights_profiled": profile,
        "roots": roots,
        "functions": functions,
        "repeated_evaluation": repeat_errors,
        "timings_seconds": {
            "all_python_event_checks": chart_seconds,
            "fresh_process_including_output": elapsed,
            "child_user": after.ru_utime - before.ru_utime,
            "child_system": after.ru_stime - before.ru_stime,
            **stages,
        },
        "process_peak_rss_kib_linux": after.ru_maxrss,
        "library_stderr": result.stderr,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable", type=Path)
    start = time.perf_counter()
    registry = points()
    validation_seconds = time.perf_counter() - start
    p.add_argument("event", choices=[*registry, "custom"])
    p.add_argument("--precision", choices=["dp", "dd", "qd"], default="dp")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--repeats", type=int, default=1)
    p.add_argument("--profile", action="store_true")
    p.add_argument(
        "--timeout",
        type=float,
        help="optional wall limit for the compiled subprocess, in seconds",
    )
    p.add_argument(
        "--native",
        metavar="H,S,T13,T14,T23,T24",
        help="six comma-separated rational native chart coordinates in top-mass units for custom",
    )
    p.add_argument(
        "--scale",
        type=Q,
        help="positive uniform factor from native units to library input for custom, default (1733/10)^2",
    )
    args = p.parse_args()
    if args.event == "custom":
        if args.native is None:
            p.error("custom requires all six exact --native coordinates")
        factor = MT2 if args.scale is None else args.scale
        require(factor > 0, "The homogeneous scale must be positive")
        start = time.perf_counter()
        coords = list(map(Q, args.native.split(",")))
        require(len(coords) == 6, "Six native coordinates required")
        chart = from_native(coords, True)
        registry["custom"] = {
            "native": coords,
            "chart": chart,
            "scale": factor,
            "physical": physical(chart),
            "input": [str(v * factor) for v in chart],
        }
        validation_seconds += time.perf_counter() - start
    elif args.native is not None or args.scale is not None:
        p.error("explicit native and scale inputs are available for custom points")
    print(
        json.dumps(
            evaluate(
                args.executable,
                args.event,
                args.precision,
                args.workers,
                args.repeats,
                args.profile,
                geometry=registry,
                timeout=args.timeout,
                validation_seconds=validation_seconds,
            ),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )
