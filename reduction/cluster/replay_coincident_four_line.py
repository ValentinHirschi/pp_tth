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
    p.add_argument(
        "--projector", action="store_true", help="use the two-master tensor reduction"
    )
    args = p.parse_args()
    directory = args.new_directory
    directory.mkdir(parents=True, exist_ok=False)
    if args.projector:
        stem = "two-loop-gg-coincident-two-master"
        producer, verifier = "project_bubble_tensors.py", "verify_bubble_projector.py"
    else:
        stem = "two-loop-gg-coincident-four-line"
        producer, verifier = "on_shell_four_line.py", "verify_coincident_four_line.py"
    table = directory / (stem + ".json.gz")
    physical = directory / (stem + "-physical.json")
    start = perf_counter()
    build = run(producer, "build", table)
    built = perf_counter()
    probe = {}
    if args.projector:
        probe = run(
            producer,
            "probe",
            table,
            "--chart=5/9,37,-26,-6,-13/2,-15",
            "--epsilon",
            "1/9",
            "--output",
            directory / "probe.json",
        )
    probed = perf_counter()
    verified = run(verifier, table)
    checked = perf_counter()
    evaluate = run(producer, "evaluate", table, "--output", physical)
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
                "scope": (
                    "From the native H11 singlet numerators, routing, census and two endpoint charts. The independent tensor verifier reads the previous parameter table. The signed evaluation reads and checks the previous signed graph result. Build, exact rational probe, validation, integration, file I/O and hash comparisons included."
                    if args.projector
                    else "From the existing native H11 singlet numerators, routing, scaleless census and T1 endpoint inputs. All three processes, file I/O, integration and validation included."
                ),
                "build": build,
                **(
                    {"exact_probe": probe, "probe_process_seconds": probed - built}
                    if args.projector
                    else {}
                ),
                (
                    "independent_parameter_checks"
                    if args.projector
                    else "derivative_checks"
                ): verified,
                "physical": evaluate,
                "logical_sha256": hashes,
                "build_process_seconds": built - start,
                (
                    "validation_process_seconds"
                    if args.projector
                    else "derivative_process_seconds"
                ): checked - probed,
                "physical_process_seconds": evaluated - checked,
                "end_to_end_seconds": perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
