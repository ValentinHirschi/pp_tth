"""Time the null-pair reduction from the native graphs to both signed results."""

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
    parser.add_argument(
        "--all",
        action="store_true",
        help="include all direct tensor numerators through Lorentz rank four",
    )
    args = parser.parse_args()
    directory = args.new_directory
    directory.mkdir(parents=True, exist_ok=False)
    kind = "complete" if args.all else "four-line"
    producer = "null_pair_tensor.py" if args.all else "null_pair_four_line.py"
    verifier = "verify_" + producer
    table = directory / f"two-loop-gg-null-pair-{kind}.json.gz"
    physical = directory / f"two-loop-gg-null-pair-{kind}-physical.json"
    start = perf_counter()
    build = run(producer, "build", table)
    built = perf_counter()
    evaluation = run(producer, "evaluate", table, "--output", physical)
    evaluated = perf_counter()
    validation = run(verifier, table, physical)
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
                "scope": (
                    "Two pre-existing native H11 singlet numerators, graph routing and rational endpoint charts through symbolic rules, 576 point tensors, both signed 500 GeV results, independent validation and output checks. The verifier also reads the previous 64-word physical results."
                    if args.all
                    else "Two pre-existing native H11 singlet numerators, graph routing and rational endpoint charts through symbolic rules, 128 point tensors, both signed 500 GeV results, independent validation and output checks."
                ),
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
