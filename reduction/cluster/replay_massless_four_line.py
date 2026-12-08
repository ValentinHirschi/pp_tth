"""Time the exact symbolic four-line reductions and reproduce both signed native graph projections."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
FX = HERE.parent / "fixtures"


def run(name, *args):
    return json.loads(
        subprocess.check_output(
            [sys.executable, "-B", str(HERE / name), *map(str, args)]
        )
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    args = p.parse_args()
    dest = args.new_directory
    dest.mkdir(parents=True, exist_ok=False)
    census = dest / "two-loop-gg-d0937-d0496-scaleless.json"
    sym = dest / "two-loop-gg-direct-four-line-massless.json.gz"
    phys = dest / "two-loop-gg-direct-four-line-massless-physical.json"
    t = perf_counter()
    scale = run("nonplanar_scaleless_sectors.py", census)
    census_done = perf_counter()
    build = run("build_massless_four_line.py", sym)
    built = perf_counter()
    proof = run("verify_massless_four_line.py", sym, "--census", census)
    checked = perf_counter()
    results = run("evaluate_massless_four_line.py", sym, phys)
    evaluated = perf_counter()
    hashes = {}
    for path in (census, sym, phys):
        actual, archive = path.read_bytes(), (FX / path.name).read_bytes()
        if path.suffix == ".gz":
            actual, archive = gzip.decompress(actual), gzip.decompress(archive)
        if actual != archive:
            raise ValueError(f"archived {path.name} differs")
        hashes[path.name] = hashlib.sha256(actual).hexdigest()
    print(
        json.dumps(
            {
                "scope": "From the stored native numerator weights, routed denominators and two transported T1 comparison endpoints. Four local Python processes including I/O.",
                "scaleless": {k: v for k, v in scale.items() if k.endswith("seconds")},
                "symbolic": build,
                "independent_Symanzik_derivatives": proof,
                "physical": results,
                "logical_sha256": hashes,
                "census_process_seconds": census_done - t,
                "symbolic_process_seconds": built - census_done,
                "exact_validation_process_seconds": checked - built,
                "physical_and_scalar_checks_process_seconds": evaluated - checked,
                "end_to_end_seconds": perf_counter() - t,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
