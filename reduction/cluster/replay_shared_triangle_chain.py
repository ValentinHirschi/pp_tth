"""Rebuild the shared rational functions and the two-boundary five-line graph subtotals."""

import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter

from replay_massless_four_line import FX, run


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    p.add_argument(
        "--ancillary",
        type=Path,
        help="verify the twelve literal T1 basis entries and Gram roots in the published v2 ancillary directory",
    )
    args = p.parse_args()
    out = args.new_directory
    out.mkdir(parents=True, exist_ok=False)
    weights = out / "two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz"
    physical = out / "two-loop-gg-shared-five-line-T1-physical.json"
    start = perf_counter()
    build = run("reduce_shared_triangle_chain.py", weights)
    built = perf_counter()
    verify = run("verify_shared_triangle_chain.py", weights)
    verified = perf_counter()
    extra = ["--ancillary", args.ancillary] if args.ancillary else []
    point = run("evaluate_shared_five_masters.py", weights, physical, *extra)
    evaluated = perf_counter()
    if (
        gzip.decompress(weights.read_bytes())
        != gzip.decompress((FX / weights.name).read_bytes())
        or physical.read_bytes() != (FX / physical.name).read_bytes()
    ):
        raise ValueError(
            "regenerated rational weights or signed physical archive changed"
        )
    print(
        json.dumps(
            {
                "scope": "Start with the two raw high-plus-low numerators, the ordinary upper equations, the published scalar matrices for proof and two archived T1 endpoint transports. Rebuild both signed projections, verify the regulator functions, evaluate the twelve five-line integrals and compare both output files.",
                "build": build,
                "independent_validation": verify,
                "physical": point,
                "build_process_seconds": built - start,
                "validation_process_seconds": verified - built,
                "physical_process_seconds": evaluated - verified,
                "end_to_end_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
