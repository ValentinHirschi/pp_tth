"""Independent fixed-prime elimination of an exported momentum-space IBP matrix."""

import argparse
import hashlib
import json
import os
import resource
import sys
import time
from pathlib import Path


def sparse(pairs, width, prime):
    result = {}
    for column, value in pairs:
        if type(column) is not int or not 0 <= column < width:
            raise ValueError(f"invalid column {column!r}")
        if type(value) is not int or not 0 < value < prime or column in result:
            raise ValueError(f"noncanonical or duplicate coefficient at column {column}")
        result[column] = value
    return result


def subtract_multiple(row, pivot, factor, prime):
    for column, value in pivot.items():
        updated = (row.get(column, 0) - factor * value) % prime
        if updated:
            row[column] = updated
        else:
            row.pop(column, None)


def insert_rows(pivots, rows, width, prime):
    row_updates = 0
    for pairs in rows:
        row = sparse(pairs, width, prime)
        while row:
            column = min(row)
            factor = row[column]
            if column not in pivots:
                inverse = pow(factor, -1, prime)
                pivots[column] = {j: v * inverse % prime for j, v in row.items()}
                break
            subtract_multiple(row, pivots[column], factor, prime)
            row_updates += 1
    return row_updates


def normal_form(row, pivots, prime):
    for column, pivot in pivots:
        factor = row.get(column)
        if factor is not None:
            subtract_multiple(row, pivot, factor, prime)
    return row


def check_solution(system, ordered, columns, prime, heldout):
    width = len(columns)
    if sorted(system["pivot_columns"]) != [j for j, _ in ordered] or len(ordered) != system["rank"]:
        raise ValueError("independent elimination and the exported fixture disagree on pivots")
    targets = []
    for target in system["targets"]:
        column = target["column"]
        if type(column) is not int or not 0 <= column < width:
            raise ValueError(f"invalid target column {column!r}")
        actual = normal_form({column: 1}, ordered, prime)
        expected = sparse(target["free"], width, prime)
        if actual != expected:
            raise ValueError(f"reference coefficient mismatch for target {columns[column]}")
        targets.append({"column": column, "indices": columns[column],
                        "free_coefficients": sorted(actual.items())})
    for pairs in heldout:
        if normal_form(sparse(pairs, width, prime), ordered, prime):
            raise ValueError("an independent check identity has a nonzero remainder")
    return targets


def run(path):
    started = time.perf_counter()
    cpu = time.process_time()
    payload = path.read_bytes()
    fixture = json.loads(payload)
    prime = fixture["prime"]
    columns = fixture["columns"]
    width = len(columns)
    if type(prime) is not int or prime < 2 or width == 0:
        raise ValueError("expected a prime and a nonempty column basis")
    powers = {tuple(column) for column in columns}
    if len(powers) != width or any(len(column) != 11 for column in powers):
        raise ValueError("expected unique eleven-index two-loop integrals")
    if any(type(v) is not int for column in powers for v in column):
        raise ValueError("integral indices must be signed integers")
    read_seconds = time.perf_counter() - started
    begin = time.perf_counter()
    pivots = {}
    updates = insert_rows(pivots, fixture["rows"], width, prime)
    elimination_seconds = time.perf_counter() - begin
    ordered = sorted(pivots.items())
    heldout = fixture.get("heldout_rows", [])
    targets = check_solution(fixture, ordered, columns, prime, heldout)
    result = {
        "fixture": path.name, "source_schema": fixture.get("schema"),
        "fixture_sha256": hashlib.sha256(payload).hexdigest(), "prime": prime,
        "dimension": fixture["dimension"], "targets": targets, "rows": len(fixture["rows"]),
        "columns": width, "rank": len(ordered), "heldout_rows_checked": len(heldout),
        "input_nonzeros": sum(len(row) for row in fixture["rows"]),
        "echelon_nonzeros": sum(len(row) for _, row in ordered), "row_updates": updates,
        "read_seconds": read_seconds, "elimination_seconds": elimination_seconds,
        "slurm": {k: os.environ.get(k) for k in ("SLURM_JOB_ID", "SLURM_JOB_ACCOUNT",
                                                  "SLURM_JOB_QOS", "SLURM_CPUS_PER_TASK")},
    }
    if "fixed_column_extension" in fixture:
        extension = fixture["fixed_column_extension"]
        extra = extension["extra_rows"]
        begin = time.perf_counter()
        extra_updates = insert_rows(pivots, extra, width, prime)
        extra_seconds = time.perf_counter() - begin
        controls = heldout + extension["heldout_rows"]
        maps = check_solution(extension, sorted(pivots.items()), columns, prime, controls)
        result["fixed_column_extension"] = {
            "rank": len(pivots), "rows": result["rows"] + len(extra),
            "input_nonzeros": result["input_nonzeros"] + sum(len(row) for row in extra),
            "additional_row_updates": extra_updates, "additional_elimination_seconds": extra_seconds,
            "heldout_rows_checked": len(controls), "targets": maps,
        }
    result["wall_seconds"] = time.perf_counter() - started
    result["cpu_seconds"] = time.process_time() - cpu
    result["peak_rss_KiB_linux"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    args = parser.parse_args()
    try:
        json.dump(run(args.fixture), sys.stdout, indent=2)
        print()
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
