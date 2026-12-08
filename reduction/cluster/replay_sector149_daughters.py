"""Rebuild the sector-149 table, three physical points and signed 500 GeV contributions."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
POINTS = ("500_GeV", "rational_mass_500_GeV", "fixed_mass_paper1")


def replay(directory, reference_directory, point_workers, verification_workers):
    start = perf_counter()
    directory = directory.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    table = directory / "five-invariants.json.gz"

    def execute(label, script, *args):
        clock = perf_counter()
        log = directory / (label + ".log")
        with log.open("w") as stream:
            subprocess.run(
                [sys.executable, "-B", str(HERE / script), *map(str, args)],
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True,
            )
        return perf_counter() - clock

    symbolic_wall = execute("symbolic", "sector149_daughters.py", "build", table)
    symbolic = json.loads((directory / "symbolic.log").read_bytes())

    def physical(point):
        path = directory / (point + ".json")
        args = () if point == "500_GeV" else ("--table", table)
        wall = execute(
            point, "sector149_daughters.py", "point", path, "--point", point, *args
        )
        doc = json.loads(path.read_bytes())
        timing = doc.pop("timing")
        return point, doc, {"command_wall_seconds": wall, **timing}

    clock = perf_counter()
    with ThreadPoolExecutor(max_workers=point_workers) as pool:
        evaluated = list(pool.map(physical, POINTS))
    points_wall = perf_counter() - clock
    signed = directory / "signed.json"
    signed_wall = execute(
        "signed",
        "project_sector85_daughters.py",
        directory / "500_GeV.json",
        signed,
        "--sector149",
    )
    signed_report = json.loads((directory / "signed.log").read_bytes())
    combined = {name: doc for name, doc, _ in evaluated}
    payload = json.dumps(combined, separators=(",", ":"), allow_nan=False).encode()
    (directory / "scalars.json.gz").write_bytes(gzip.compress(payload, mtime=0))
    production = perf_counter() - start

    checks = {}
    for name in POINTS:
        work = directory / ("independent-" + name)
        source_dir = reference_directory or work
        reference = source_dir / f"laurent-{name}-A-induced-dps50.json"
        elapsed = None
        if reference_directory is None:
            elapsed = execute(
                "reference-" + name,
                "verify_sector149_daughters.py",
                work,
                "--stage",
                "laurent",
                "--point",
                name,
                "--procs",
                verification_workers,
            )
        producer = directory / (name + ".json")
        validation_wall = execute(
            "compare-" + name,
            "verify_sector149_daughters.py",
            work,
            "--stage",
            "verify",
            "--point",
            name,
            "--input",
            producer,
            "--reference",
            reference,
            "--tol",
            "1e-20",
        )
        report = json.loads((work / ("verify-" + name + ".json")).read_bytes())
        oracle = json.loads(reference.read_bytes())
        doc = combined[name]
        if (
            report["orders"] != list(range(-4, 2))
            or report["words_compared"] != 394
            or report["comparisons"] != 2364
            or report["unexpected_in_input"]
            or report["missing_from_input"]
            or not report["passed"]
            or any(
                oracle[k] != doc[k] for k in ("chart", "point", "source_weights_digest")
            )
            or {tuple(r["word"]) for r in oracle["words_laurent"]}
            != {tuple(r["word"]) for r in doc["words"]}
            or len(oracle["words_laurent"]) != 394
            or len(doc["words"]) != 394
        ):
            raise ValueError("independent Laurent verification incomplete at " + name)
        comparison = {
            k: v
            for k, v in report.items()
            if k not in ("input", "reference", "failures")
        }
        checks[name] = {
            "reference_calculation_in_this_run_seconds": elapsed,
            "reference_node_wall_seconds_when_generated": oracle["wall_seconds_nodes"],
            "reference_parameters": oracle["parameters"],
            "compare_process_seconds": validation_wall,
            "comparison": comparison,
        }
    return {
        "logical_sha256": {
            "generic_table": hashlib.sha256(
                gzip.decompress(table.read_bytes())
            ).hexdigest(),
            "scalar_points": hashlib.sha256(payload).hexdigest(),
            "signed": hashlib.sha256(signed.read_bytes()).hexdigest(),
        },
        "point_workers": point_workers,
        "symbolic_process_seconds": symbolic_wall,
        "symbolic": symbolic,
        "three_point_wall_seconds": points_wall,
        "points": {n: t for n, _, t in evaluated},
        "signed_process_seconds": signed_wall,
        "signed": signed_report,
        "production_through_signed_and_compressed_points_seconds": production,
        "independent_reference_mode": "precomputed"
        if reference_directory
        else "regenerated",
        "independent_validation": checks,
        "end_to_end_driver_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--independent-directory",
        type=Path,
        help="reuse the independently generated momentum-space Laurent series",
    )
    parser.add_argument("--point-workers", type=int, choices=(1, 2, 3), default=1)
    parser.add_argument("--verification-workers", type=int, default=4)
    args = parser.parse_args()
    print(
        json.dumps(
            replay(
                args.directory,
                args.independent_directory,
                args.point_workers,
                args.verification_workers,
            ),
            indent=2,
            allow_nan=False,
        )
    )
