"""Time the 64-word null-pair reduction from the native graphs to both signed results."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from time import perf_counter

from replay_massless_four_line import FX, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new_directory", type=Path)
    directory = parser.parse_args().new_directory
    directory.mkdir(parents=True, exist_ok=False)
    table = directory / "two-loop-gg-null-pair-four-line.json.gz"
    physical = directory / "two-loop-gg-null-pair-four-line-physical.json"
    start = perf_counter()
    build = run("null_pair_four_line.py", "build", table)
    built = perf_counter()
    evaluation = run("null_pair_four_line.py", "evaluate", table, "--output", physical)
    evaluated = perf_counter()
    validation = run("verify_null_pair_four_line.py", table, physical)
    checked = perf_counter()
    hashes = {}
    for path in (table, physical):
        data, ref = path.read_bytes(), (FX / path.name).read_bytes()
        if path.suffix == ".gz":
            data, ref = gzip.decompress(data), gzip.decompress(ref)
        if data != ref:
            raise ValueError(f"{path.name} differs from the archived result")
        hashes[path.name] = hashlib.sha256(data).hexdigest()
    print(
        json.dumps(
            {
                "scope": "Two pre-existing native H11 singlet numerators, graph routing and rational endpoint charts through symbolic rules, 128 point tensors, both signed 500 GeV results, independent validation and output checks.",
                "build": build,
                "physical": evaluation,
                "validation": validation,
                "logical_sha256": hashes,
                "build_process_seconds": built - start,
                "evaluation_process_seconds": evaluated - built,
                "validation_process_seconds": checked - evaluated,
                "end_to_end_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
