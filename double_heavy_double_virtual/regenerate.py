"""Build and time the licensed native replay, leaving all generated evidence in OUT."""

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--no-build", action="store_true", help="use compiled examples in CARGO_TARGET_DIR"
    )
    args = parser.parse_args()
    out = args.out.resolve()
    target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
    target = (ROOT / target).resolve()
    if out == target or target in out.parents or "target" in out.parts:
        parser.error("choose an output directory outside Cargo target/")
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        parser.error("choose a fresh output directory")
    environment = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "RAYON_NUM_THREADS": "1"}
    started = time.monotonic()
    timings = {}

    def run(name, command):
        stage = time.monotonic()
        with (out / (name + ".log")).open("w") as log:
            subprocess.run(
                command, cwd=ROOT, env=environment, stdout=log, stderr=subprocess.STDOUT, check=True
            )
        timings[name] = time.monotonic() - stage
        (out / "timing.json").write_text(
            json.dumps(
                {"wall_seconds": timings, "end_to_end_seconds": time.monotonic() - started}, indent=2
            )
            + "\n"
        )
        print(f"{name} {timings[name]:.3f} s", flush=True)

    if not args.no_build:
        run(
            "build",
            [
                "cargo",
                "build",
                "--locked",
                "--release",
                "--example",
                "double_heavy_born_and_square",
                "--example",
                "double_heavy_qqbar_census",
            ],
        )
    bin_dir = target / "release/examples"
    launcher = ROOT / "benchmarks/with-symbolica"
    census = bin_dir / "double_heavy_qqbar_census"
    qq = out / "qqbar-routes.json"
    gg = out / "gg-routes.json"
    run("qqbar_census", [launcher, census, qq])
    run("gg_census", [launcher, census, gg, "--gg"])
    run("route_comparison", [sys.executable, "-B", HERE / "census.py", "--qqbar", qq, "--gg", gg])
    run(
        "native_double_virtual", [launcher, bin_dir / "double_heavy_born_and_square", out / "result.json"]
    )
    run(
        "independent_sewing",
        [
            sys.executable,
            "-B",
            HERE / "check.py",
            "--check",
            out / "result.json",
            "--report",
            out / "reconstructed.json",
        ],
    )
    run(
        "independent_currents",
        [
            sys.executable,
            "-B",
            HERE / "independent.py",
            "--check",
            out / "result.json",
            "--report",
            out / "physical_currents.json",
        ],
    )
    run(
        "six_box_scalar_replacement",
        [
            sys.executable,
            "-B",
            HERE / "box_masters.py",
            "--check",
            out / "result.json",
            "--report",
            out / "six_box_masters.json",
        ],
    )
    print(f"Both channels reproduced in {out}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f"native replay failed: {exc}")
