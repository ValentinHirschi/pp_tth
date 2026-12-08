"""Compile the native-sector Schwinger coefficients in rational kinematic variables."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import prod
from pathlib import Path
from time import perf_counter
import argparse, gzip, json

from sector85_daughters import (
    ORDER,
    DaughterExpansion,
    Sources,
    forms,
    induced_weights,
    mask,
    point_charts,
)


class Generic(DaughterExpansion):
    def __init__(self, mass, order=ORDER, symmetric_tail=True):
        self.order = order
        self.symmetric_tail = symmetric_tail
        chart = [Q(0)] * 6
        active = range(6) if mass is None else range(1, 6)
        if mass is not None:
            chart[0] = mass
        base = forms(order, chart)
        self.labels = base[2]
        shifts = [
            forms(order, tuple(v + int(i == axis) for i, v in enumerate(chart)))
            for axis in active
        ]
        self.atoms = []
        inputs = []
        for i in range(2):
            parts = defaultdict(dict)
            for mon in sorted(set(base[i]).union(*(r[i] for r in shifts))):
                marker = tuple(j for j in mon if j >= 4)
                if not marker:
                    continue
                params = tuple(j for j in mon if j < 4)
                offset = base[i].get(mon, 0)
                vec = (Q(offset), *(Q(r[i].get(mon, 0) - offset) for r in shifts))
                if not any(vec):
                    continue
                coefficient = next(v for v in vec if v)
                if any(vec[1:]):
                    atom = tuple(v / coefficient for v in vec)
                    if atom not in self.atoms:
                        self.atoms.append(atom)
                    params += (4 + self.atoms.index(atom),)
                parts[marker][params] = coefficient
            inputs.append(parts)
        super().__init__(inputs)

    def rule(self, word):
        return [
            (key, atoms, value)
            for (key, atoms), value in sorted(self.integral(word).items())
        ]


def specialize(atoms, words, chart):
    vals = [
        sum(v * x for v, x in zip(atom, (1, *chart), strict=True)) for atom in atoms
    ]
    mon = cache(lambda indices: prod(vals[i] for i in indices))
    out = []
    for row in words:
        accum = Counter()
        for key, idx, c in row:
            accum[key] += c * mon(idx)
        out.append({k: v for k, v in accum.items() if v})
    return out


def read_specialized(path, chart, words):
    doc = json.loads(gzip.decompress(path.read_bytes()))
    expected = ["h", "s", "t13", "t14", "t23", "t24"]
    if doc["fixed_h"] is not None:
        if Q(doc["fixed_h"]) != chart[0]:
            raise ValueError("the symbolic table uses a different Higgs mass")
        chart = chart[1:]
        expected = expected[1:]
    if doc["chart"] != expected or [tuple(w) for w, _ in doc["rows"]] != words:
        raise ValueError("incompatible chart ordering or integral labels")
    atoms = [tuple(map(Q, atom)) for atom in doc["affine_factors"]]
    rules = [
        [(tuple(key), tuple(indices), Q(c)) for key, indices, c in row]
        for _, row in doc["rows"]
    ]
    return specialize(atoms, rules, chart)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--fixed-mass", type=Q)
    args = p.parse_args()
    start = perf_counter()
    data, _ = induced_weights()
    words = sorted(
        tuple(row[0]) for row in data["four_line_induced"] if mask(row[0]) == 85
    )
    read = perf_counter()
    g = Generic(args.fixed_mass)
    formed = perf_counter()
    rules = [g.rule(w) for w in words]
    built = perf_counter()
    print(
        "atoms",
        len(g.atoms),
        "entries",
        sum(map(len, rules)),
        "setup",
        formed - read,
        "build",
        built - formed,
        flush=True,
    )
    timings = {}
    for label, chart in point_charts().items():
        if args.fixed_mass is not None and chart[0] != args.fixed_mass:
            continue
        before = perf_counter()
        hs = specialize(g.atoms, rules, chart if args.fixed_mass is None else chart[1:])
        after = perf_counter()
        reference = Sources(chart)
        if hs != [reference.rule(w) for w in words]:
            raise ValueError("symbolic specialization differs from exact native rows")
        timings[label] = [after - before, perf_counter() - after, sum(map(len, hs))]
    out = {
        "fixed_h": None if args.fixed_mass is None else str(args.fixed_mass),
        "chart": ["h", "s", "t13", "t14", "t23", "t24"]
        if args.fixed_mass is None
        else ["s", "t13", "t14", "t23", "t24"],
        "affine_factors": [list(map(str, a)) for a in g.atoms],
        "rows": [
            [w, [[key, a, str(v)] for key, a, v in row]]
            for w, row in zip(words, rules, strict=True)
        ],
    }
    before_write = perf_counter()
    args.output.write_bytes(
        gzip.compress(json.dumps(out, separators=(",", ":")).encode(), mtime=0)
    )
    print(
        json.dumps(
            {
                "read_weights_seconds": read - start,
                "affine_source_construction_seconds": formed - read,
                "exact_symbolic_composition_seconds": built - formed,
                "construction_chart_evaluations": len(out["chart"]) + 1,
                "symbolic_cells": sum(map(len, rules)),
                "distinct_affine_factors": len(g.atoms),
                "specialization_and_independent_validation": timings,
                "write_compressed_seconds": perf_counter() - before_write,
                "total_seconds": perf_counter() - start,
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
