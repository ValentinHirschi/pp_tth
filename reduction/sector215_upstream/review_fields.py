"""Repeat the independent review's two additional ordinary-field checks on a completed full replay."""

import argparse
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from checks import EARLIER_CHECK_PRIMES, FRESH, REPLAY, SOURCE, at, fit_at, is_prime
from pipeline import RELEASED

FIELDS = ((1900000043, "41/107", False), (2000000011, "-53/127", True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="work directory of a successful numerator-to-Born replay")
    parser.add_argument("binaries", type=Path, help="Cargo release/examples directory")
    parser.add_argument("output", type=Path, help="new directory for the two-field comparison")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    work, bins, out = (p.resolve() for p in (args.work, args.binaries, args.output))
    if args.jobs < 1:
        parser.error("jobs must be positive")
    out.mkdir(parents=True, exist_ok=False)
    old_fields = EARLIER_CHECK_PRIMES | {p for p, _, _ in FRESH}
    if any(not is_prime(p) or p in old_fields for p, _, _ in FIELDS):
        raise ValueError("Independent review field has already been used or is composite")

    def check(task):
        col, (p, e, reverse) = task
        fit = work / "fits" / f"{col}-fit.json"
        probe_path = out / f"{col}-{p}.json"
        log_path = out / f"{col}-{p}.log"
        probe = at(bins, work, col, p, e, probe_path)
        values = [v % p for v in probe["weights_real_imaginary"]]
        if len(values) != 34 or values != fit_at(json.loads(fit.read_bytes()), probe["names"], p, e):
            raise ValueError(f"Fresh e9 probe differs from the 34 fitted components of {col}")
        with log_path.open("w") as log:
            command = [sys.executable, "-B", str(REPLAY), "--reference", str(probe_path),
                       "--fit", str(fit), "--unused-prime"]
            if reverse:
                command.append("--reverse")
            command.extend(["--", str(SOURCE), str(work / "dots" / f"{col}-dot11.json"),
                            str(work / "plan/plan.json"), str(p), e])
            subprocess.run(command, cwd=REPLAY.parent, check=True, stdout=log, stderr=subprocess.STDOUT)
        return {"column": col, "prime": p, "epsilon": e, "reverse_equations": reverse,
                "fit_matches_e9": len(values), "e11_original_rows_and_fit_match": True}

    tasks = [(c, field) for c in RELEASED for field in FIELDS]
    with ThreadPoolExecutor(args.jobs) as pool:
        result = list(pool.map(check, tasks))
    receipt = {"columns": len(RELEASED), "e11_original_row_replays": len(result),
               "ordinary_components_at_two_extra_fields": sum(r["fit_matches_e9"] for r in result),
               "results": result}
    (out / "review-fields.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(f"Verified {len(result)} original-row reductions and {receipt['ordinary_components_at_two_extra_fields']} coefficients")


if __name__ == "__main__":
    main()
