"""Cancel the common integer content and dimension factors of a symbolic triangle matrix."""

import argparse
import json
from collections import defaultdict
from math import gcd
from pathlib import Path
from time import perf_counter

from reduce_five_line_triangles import MATRIX_SCHEMA, write_gzip
from shared_triangle_chain import read_gzip


def divide_at_zero(poly, root):
    """Divide by D-root if the remainder vanishes, using ascending integer coefficients."""
    q = []
    tail = 0
    for coefficient in reversed(poly[1:]):
        tail = coefficient + root * tail
        q.append(tail)
    if poly[0] + root * tail:
        return None
    return tuple(reversed(q))


def compact(table):
    start = perf_counter()
    spec = table["global_denominator"]
    content = spec["factor"]
    groups = []
    polynomials = set()
    for _, _, terms in table["rows"]:
        by_kinematics = defaultdict(dict)
        for degree, x, y, coefficient in terms:
            if degree in by_kinematics[x, y] or not coefficient:
                raise ValueError("duplicate or zero matrix monomial")
            by_kinematics[x, y][degree] = coefficient
            content = gcd(content, coefficient)
        cell = {}
        for xy, values in by_kinematics.items():
            p = tuple(values.get(i, 0) for i in range(max(values) + 1))
            polynomials.add(p)
            cell[xy] = p
        groups.append(cell)
    reduced = {p: tuple(c // content for c in p) for p in polynomials}
    remaining = {}
    cancelled = []
    for key, mult in spec["D_plus_shift_multiplicities"].items():
        root = -int(key)
        for _ in range(mult):
            quotients = {p: divide_at_zero(q, root) for p, q in reduced.items()}
            if any(q is None for q in quotients.values()):
                break
            reduced = quotients
            cancelled.append(root)
        count = mult - cancelled.count(root)
        if count:
            remaining[key] = count
    rows = []
    for (parent, daughter, _), cell in zip(table["rows"], groups, strict=True):
        terms = sorted(
            [i, x, y, c]
            for (x, y), p in cell.items()
            for i, c in enumerate(reduced[p])
            if c
        )
        rows.append([parent, daughter, terms])
    denominator = {
        "factor": spec["factor"] // content,
        "D_plus_shift_multiplicities": remaining,
    }
    return {**table, "global_denominator": denominator, "rows": rows}, {
        "cancelled_integer": content,
        "cancelled_dimension_roots": sorted(cancelled),
        "denominator": denominator,
        "nonzero_cells": len(rows),
        "monomials_before": sum(len(r[2]) for r in table["rows"]),
        "monomials_after": sum(len(r[2]) for r in rows),
        "seconds": perf_counter() - start,
    }


def run(source, output):
    start = perf_counter()
    doc, digest = read_gzip(source)
    if doc["schema"] != MATRIX_SCHEMA:
        raise ValueError("expected a five-to-four triangle matrix")
    tables, timings = {}, {}
    for key, table in doc["tables"].items():
        tables[key], timings[key] = compact(table)
    identity = write_gzip(output, {**doc, "tables": tables})
    return {
        "input_compressed_sha256": digest,
        "output_logical_sha256": identity,
        "sectors": timings,
        "seconds_including_io": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.matrix, args.output), indent=2))
