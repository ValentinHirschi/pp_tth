"""Rebuild the five-invariant sector-85 table, three scalar points, Born projection and independent checks."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent


def replay(directory, null_pair=False):
    directory.mkdir(parents=True, exist_ok=False)
    directory = directory.resolve()
    start = perf_counter()
    times = {}
    reports = {}

    def run(name, script, *args, report=True):
        clock = perf_counter()
        with (directory / f"{name}.log").open("w") as log:
            subprocess.run(
                [sys.executable, "-B", str(HERE / script), *map(str, args)],
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        times[name] = perf_counter() - clock
        if report:
            reports[name] = json.loads(
                (directory / f"{name}.log").read_text().splitlines()[-1]
            )

    table = directory / "five-invariants.json.gz"
    if null_pair:
        run("symbolic", "evaluate_induced_null_pair.py", "build", table)
    else:
        run(
            "symbolic",
            "generic_sector85_daughters.py",
            table,
            "--fixed-mass",
            "1562500/3003289",
        )
    points = {}
    for name in ("500_GeV", "rational_mass_500_GeV", "fixed_mass_paper1"):
        path = directory / f"{name}.json"
        extra = () if name == "500_GeV" else ("--table", table)
        script = (
            ("evaluate_induced_null_pair.py", "point")
            if null_pair
            else ("sector85_daughters.py",)
        )
        run(name, *script, path, "--point", name, *extra)
        points[name] = path
    signed = directory / "signed.json"
    selection = ("--null-pair",) if null_pair else ()
    run(
        "signed", "project_sector85_daughters.py", points["500_GeV"], signed, *selection
    )
    run(
        "independent",
        "verify_induced_null_pair.py" if null_pair else "verify_sector85_daughters.py",
        *points.values(),
        "--output",
        directory / "validation.json",
        report=False,
    )
    reports["independent"] = json.loads((directory / "validation.json").read_bytes())
    payload = json.dumps(
        {k: json.loads(p.read_bytes()) for k, p in points.items()},
        separators=(",", ":"),
    ).encode()
    (directory / "scalars.json.gz").write_bytes(gzip.compress(payload, mtime=0))
    digests = {
        k: hashlib.sha256(v).hexdigest()
        for k, v in (
            ("generic_table", gzip.decompress(table.read_bytes())),
            ("scalar_points", payload),
            ("signed", signed.read_bytes()),
        )
    }
    return {
        "logical_sha256": digests,
        "stage_process_seconds": times,
        "measurement": reports,
        "end_to_end_driver_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--null-pair",
        action="store_true",
        help="replay the 714 integrals in sectors 92 and 156",
    )
    args = parser.parse_args()
    print(json.dumps(replay(args.directory, args.null_pair), indent=2, allow_nan=False))
