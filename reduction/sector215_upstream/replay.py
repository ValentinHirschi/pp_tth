"""Rebuild the 500 GeV native mask-215 coefficients and run the signed Born entry."""

import argparse
import gzip
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

import mpmath

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new or empty output directory")
    parser.add_argument("plan", nargs="?", choices=("tracked", "fresh"), default="tracked")
    parser.add_argument("jobs", nargs="?", type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        parser.error(f"Output directory must be empty: {out}")
    work = out / "work"
    work.mkdir()
    target = Path(os.environ.get("CARGO_TARGET_DIR", out / "cargo-target")).resolve()
    env = dict(os.environ, CARGO_TARGET_DIR=str(target), PYTHONDONTWRITEBYTECODE="1", SECTOR215_CHECK_JOBS=str(args.jobs))
    binaries = target / "release/examples"
    py = [sys.executable, "-B"]
    pipeline = [*py, HERE / "pipeline.py"]
    checks = [*py, HERE / "checks.py"]
    manifest = [*py, HERE / "manifest.py"]
    stages = [
        ("inputs", [*manifest, "inputs"]),
        ("provenance", [*py, HERE / "provenance.py", work / "provenance.json"]),
        ("build", ["cargo", "build", "--release", "--locked", "--offline", "-j", str(args.jobs),
                   "--manifest-path", "reduction/Cargo.toml", "--example", "sector215_outer",
                   "--example", "d0409_s95_input", "--example", "d0409_deep"]),
        ("weights", [*py, HERE / "weights.py", work]),
        ("outer", [*pipeline, "outer", work, binaries, args.jobs]),
        ("merge", [*pipeline, "merge", work]),
        ("sources", [*pipeline, "sources", work, binaries, args.jobs]),
        ("plan", [*pipeline, "plan", work, binaries, args.plan]),
        ("plan_mode_control", [*checks, "planner", work, binaries, work / "check-planner.json"]),
        ("fits", [*pipeline, "fits", work, binaries, args.jobs]),
        ("handoff", [*pipeline, "handoff", work, work / "coefficients.json.gz"]),
        ("check_outer", [*checks, "outer", work, work / "check-outer.json"]),
        ("check_zero_support", [*checks, "zero_support", work, binaries, work / "check-zero-support.json"]),
        ("check_anchor", [*checks, "anchor", work, work / "check-anchor.json"]),
        ("check_fresh", [*checks, "fresh", work, binaries, work / "check-fresh.json"]),
        ("check_support", [*checks, "support", work, work / "check-support.json"]),
        ("negative", [*checks, "negative", work, binaries, work / "check-negative.json"]),
        ("handoff_controls", [*checks, "handoff", work, work / "check-handoff.json"]),
        ("downstream", [*pipeline, "downstream", work, work / "check-downstream.json"]),
        ("verify", [*manifest, "verify", work]),
    ]
    start = time.perf_counter()
    initial = resource.getrusage(resource.RUSAGE_CHILDREN)
    measured = {}
    for name, command in stages:
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        t0 = time.perf_counter()
        log = out / f"{name}.log"
        with log.open("w") as f:
            proc = subprocess.run(list(map(str, command)), cwd=ROOT, env=env, stdout=f, stderr=subprocess.STDOUT)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        measured[name] = {
            "wall_seconds": time.perf_counter() - t0, "user_cpu_seconds": after.ru_utime - before.ru_utime,
            "system_cpu_seconds": after.ru_stime - before.ru_stime, "exit_status": proc.returncode,
        }
        (out / "stages.json").write_text(json.dumps(measured, indent=2) + "\n")
        if proc.returncode:
            raise SystemExit(f"Stage {name} exited {proc.returncode}; see {log}")
        print(f"{name}  {measured[name]['wall_seconds']:.3f} s", flush=True)
    expected = json.loads(gzip.decompress((HERE / "fixtures/coefficients.json.gz").read_bytes()))
    actual = json.loads(gzip.decompress((work / "coefficients.json.gz").read_bytes()))
    if actual != expected:
        raise ValueError("Rebuilt sector-215 input differs from its portable fixture")
    final = resource.getrusage(resource.RUSAGE_CHILDREN)
    doc = {
        "plan_mode": args.plan, "jobs": args.jobs, "python": platform.python_version(), "mpmath": mpmath.__version__,
        "cargo": subprocess.check_output(["cargo", "--version"], text=True).strip(),
        "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(), "logical_cpus": os.cpu_count(),
        "loadavg_at_end": os.getloadavg(), "end_to_end_wall_seconds": time.perf_counter() - start,
        "user_cpu_seconds": final.ru_utime - initial.ru_utime, "system_cpu_seconds": final.ru_stime - initial.ru_stime,
        "cpu_scope": "sum of reaped subprocesses and descendants; includes parallel jobs, excludes the driver",
        "stages": measured, "outer_seconds_per_group": json.loads((work / "outer-seconds.json").read_bytes()),
        "fit_seconds_per_column": json.loads((work / "fit-seconds.json").read_bytes()),
        "weight_detail_seconds": json.loads((work / "weights-receipt.json").read_bytes())["seconds"],
    }
    (out / "stage-seconds.json").write_text(json.dumps(doc, indent=2) + "\n")
    print(f"Verified 13 exact columns and signed Born replay in {doc['end_to_end_wall_seconds']:.3f} s")


if __name__ == "__main__":
    main()
