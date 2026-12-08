"""Time the S126 outer ISP reduction, validation and two signed word projections."""

import argparse
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "fixtures"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=False)
    transfer = args.directory / "outer.json.gz"
    integrals = args.directory / "integrals.json"
    start = perf_counter()
    stats = json.loads(subprocess.check_output(
        [sys.executable, "-B", str(HERE / "reduce_s126_outer_isp.py"), str(transfer)]
    ))
    built = perf_counter()
    with integrals.open("xb") as output:
        subprocess.run([sys.executable, "-B", str(HERE / "evaluate_s126_isp_corner.py")], stdout=output, check=True)
    evaluated = perf_counter()
    symbolic = gzip.decompress(transfer.read_bytes())
    if symbolic != gzip.decompress((FIXTURES / "two-loop-gg-s126-outer-isp.json.gz").read_bytes()):
        raise ValueError("symbolic table differs from the archived reduction")
    measured = integrals.read_bytes()
    if measured != (FIXTURES / "two-loop-gg-s126-two-word-physical.json").read_bytes():
        raise ValueError("signed scalar coefficients differ from the archived results")
    finished = perf_counter()
    print(json.dumps({"reduction": stats, "build_and_validate_process_seconds": built - start,
                      "two_endpoint_and_graph_contraction_process_seconds": evaluated - built,
                      "output_comparison_seconds": finished - evaluated, "end_to_end_seconds": finished - start,
                      "scope": "From the archived inner table, transported T1 masters and signed numerator weights. The master transports have separate timings.",
                      "symbolic_json_sha256": hashlib.sha256(symbolic).hexdigest(),
                      "signed_physical_json_sha256": hashlib.sha256(measured).hexdigest()}, indent=2))


if __name__ == "__main__":
    main()
