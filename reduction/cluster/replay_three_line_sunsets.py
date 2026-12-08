"""Rebuild, integrate and validate the direct D0937 / D0496 three-propagator reductions."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "fixtures"


def run(script, *args):
    return json.loads(subprocess.check_output([sys.executable, "-B", str(HERE/script), *map(str,args)]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    args = p.parse_args()
    args.new_directory.mkdir(parents=True, exist_ok=False)
    table = args.new_directory / "two-loop-gg-direct-three-line-sunsets.json.gz"
    physical = args.new_directory / "two-loop-gg-direct-three-line-physical.json"
    start = perf_counter()
    build = run("three_line_sunsets.py",table)
    built = perf_counter()
    evaluate = run("evaluate_three_line_sunsets.py",physical,"--table",table)
    evaluated = perf_counter()
    verify = run("verify_three_line_sunsets.py",physical,"--table",table)
    checked = perf_counter()
    for path in (table,physical):
        actual, archive = path.read_bytes(), (FIXTURES/path.name).read_bytes()
        if path.suffix == ".gz":
            actual, archive = gzip.decompress(actual), gzip.decompress(archive)
        if actual != archive:
            raise ValueError(f"replay differs from archived {path.name}")
    report = {
        "scope": "From the two archived physical numerator tables, native routing, and previously transported T1 comparison inputs; includes file I/O and three Python processes.",
        "build":build, "physical":evaluate,"checks":verify,
        "table_sha256":hashlib.sha256(table.read_bytes()).hexdigest(),"physical_sha256":hashlib.sha256(physical.read_bytes()).hexdigest(),
        "build_process_seconds":built-start,"evaluation_process_seconds":evaluated-built,
        "validation_process_seconds":checked-evaluated,"end_to_end_seconds":perf_counter()-start,
    }
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
