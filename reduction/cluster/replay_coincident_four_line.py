"""Time the complete 144-word four-line calculation from its two native input tables."""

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
    table = directory / "two-loop-gg-coincident-four-line.json.gz"
    physical = directory / "two-loop-gg-coincident-four-line-physical.json"
    start = perf_counter()
    build = run("on_shell_four_line.py", "build", table)
    built = perf_counter()
    verified = run("verify_coincident_four_line.py", table)
    checked = perf_counter()
    evaluate = run("on_shell_four_line.py", "evaluate", table, "--output", physical)
    evaluated = perf_counter()
    hashes = {}
    for p in (table, physical):
        actual, reference = p.read_bytes(), (FX / p.name).read_bytes()
        if p.suffix == ".gz":
            actual, reference = gzip.decompress(actual), gzip.decompress(reference)
        if actual != reference:
            raise ValueError(f"replay differs from {p.name}")
        hashes[p.name] = hashlib.sha256(actual).hexdigest()
    print(
        json.dumps(
            {
                "scope": "From the existing native H11 singlet numerators, routing, scaleless census and T1 endpoint inputs. All three processes, file I/O, integration and validation included.",
                "build": build,
                "derivative_checks": verified,
                "physical": evaluate,
                "logical_sha256": hashes,
                "build_process_seconds": built - start,
                "derivative_process_seconds": checked - built,
                "physical_process_seconds": evaluated - checked,
                "end_to_end_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
