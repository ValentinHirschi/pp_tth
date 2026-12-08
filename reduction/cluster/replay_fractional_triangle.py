"""Rebuild, evaluate and independently check the last sixteen direct four-line sectors."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from time import perf_counter

from replay_massless_four_line import FX, run


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    directory = p.parse_args().new_directory
    directory.mkdir(parents=True, exist_ok=False)
    table = directory / "two-loop-gg-fractional-triangle-four-line.json.gz"
    physical = directory / "two-loop-gg-fractional-triangle-four-line-physical.json.gz"
    started = perf_counter()
    symbolic = run("fractional_triangle_four_line.py", "build", table)
    built = perf_counter()
    numerical = run("evaluate_fractional_triangle.py", table, physical)
    evaluated = perf_counter()
    proof = run("verify_fractional_triangle.py", table, physical)
    checked = perf_counter()
    hashes = {}
    for path in (table, physical):
        raw = gzip.decompress(path.read_bytes())
        if raw != gzip.decompress((FX / path.name).read_bytes()):
            raise ValueError(f"difference from archived {path.name}")
        hashes[path.name] = hashlib.sha256(raw).hexdigest()
    print(
        json.dumps(
            {
                "scope": "Existing graph weights, routing and three charts through all 576 symbolic integrals, their Laurent coefficients, both signed 500 GeV sums, their combination with three previous four-line results, independent validation and output verification. The overlap control uses the previous two-master projector.",
                "build": symbolic,
                "physical": numerical,
                "validation": proof,
                "build_process_seconds": built - started,
                "physical_process_seconds": evaluated - built,
                "validation_process_seconds": checked - evaluated,
                "logical_sha256": hashes,
                "end_to_end_seconds": perf_counter() - started,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
