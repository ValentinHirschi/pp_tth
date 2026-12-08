"""Integrate every rank-zero to rank-four numerator in the nonzero massless four-line sectors."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from four_line_moments import ratio, simplify
from three_line_sunsets import (
    CHART,
    EDGES,
    F,
    LINES,
    P2,
    T,
    TB,
    ZERO,
    check_routing,
    dot,
)

# Sparse integer/rational polynomials; indices 0..3 label Feynman parameters,
# 4..9 label h,s,t13,t14,t23,t24, and 10 labels the space-time dimension.
ONE = {(): 1}
DIM = {(10,): 1}
KIN = CHART[1:]
DIR = {"k": (1, 0), "l": (0, 1), "k-l": (1, -1)}
VECTORS = [(*DIR[k], r) for k, r, _ in LINES] + [
    (1, 0, ZERO),
    (0, 1, ZERO),
    (0, 0, T),
    (0, 0, TB),
    (0, 0, P2),
]
FACTORS = [(i, i, m) for i, (_, _, m) in enumerate(LINES)] + [
    (8, 10, 0),
    (8, 11, 0),
    (9, 12, 0),
]


def linear(*pieces):
    out = Counter()
    for c, p in pieces:
        if not c:
            continue
        for key, x in p.items():
            out[key] += c * x
    return {k: v for k, v in out.items() if v}


def mul(a, b):
    out = Counter()
    for i, x in a.items():
        for j, y in b.items():
            out[tuple(sorted(i + j))] += x * y
    return {k: v for k, v in out.items() if v}


def inputs(selected_masks=None):
    data = {}
    targets = defaultdict(set)
    for g in ("d0937", "d0496"):
        path = F / f"two-loop-gg-{g}-complete-native-physical.json.gz"
        raw = path.read_bytes()
        doc = json.loads(gzip.decompress(raw))
        if tuple(doc["native_edge_order"]) != EDGES or (
            doc["helicity"],
            doc["colour"],
        ) != (11, 2):
            raise ValueError("incompatible direct graph projection")
        src = doc["exact_uncut"]["uncut_physical_laurent"]
        weights = {}
        for w, cs in src["top_and_proper_laurent_weights_binary64"]:
            slots = tuple(i for i, n in enumerate(w[:8]) if n > 0)
            if len(slots) != 4:
                continue
            if selected_masks is None:
                if any(i >= 6 for i in slots):
                    continue
            elif sum(1 << i for i in slots) not in selected_masks:
                continue
            if (
                max(w) != 1
                or -sum(min(n, 0) for n in w) > 2
                or any(n > 0 for n in w[8:])
            ):
                raise ValueError(
                    "unsupported request in the massless four-line projection"
                )
            if any(any(x) for i, x in enumerate(cs, src["min_laurent_order"]) if i < 0):
                raise ValueError("unexpected numerator pole")
            weights[tuple(w)] = dict(enumerate(cs, src["min_laurent_order"]))
            targets[slots].add(tuple(w))
        data[g] = (doc["chart"], sha256(raw).hexdigest(), weights)
    return data, targets


class Sector:
    def __init__(self, slots):
        from verify_d0409_scaleless import external_gram, symanzik

        groups = Counter(LINES[i][0] for i in slots)
        self.shape = None
        if len(groups) < 3:
            return
        group = next(k for k, n in groups.items() if n == 2)
        order = sorted(slots, key=lambda i: LINES[i][0] != group)
        edges = [
            {"loops": DIR[LINES[i][0]], "shift": LINES[i][1], "massless": True}
            for i in order
        ]
        u, f = symanzik(edges, external_gram([Q(2, 3), 1, -1, -2, -3, -4]))
        if not f:
            return
        if tuple(sorted(u)) != ((0, 2), (0, 3), (1, 2), (1, 3), (2, 3)) or set(
            f.values()
        ) != {-1}:
            raise ValueError("unexpected one-scale massless U or F")
        ab = {(0, 1, 2), (0, 1, 3)}
        af = {(0, 2, 3)}
        bf = {(1, 2, 3)}
        shapes = {
            frozenset(ab): "AB",
            frozenset(af): "A",
            frozenset(bf): "B",
            frozenset(ab | af): "A(B+1)",
            frozenset(ab | bf): "B(A+1)",
        }
        self.shape = shapes[frozenset(f)]
        self.prepare_tensors(order, edges, u)

    def prepare_tensors(self, order, edges, u):
        self.order = order
        un = {q: int(v) for q, v in u.items()}
        xx, xy, yy = [
            linear(
                *[
                    (e["loops"][i] * e["loops"][j], {(a,): 1})
                    for a, e in enumerate(edges)
                ]
            )
            for i, j in ((0, 0), (0, 1), (1, 1))
        ]
        adj = ((yy, linear((-1, xy))), (linear((-1, xy)), xx))
        b = [
            [
                linear(
                    *[
                        (e["loops"][i] * e["shift"][j], {(a,): 1})
                        for a, e in enumerate(edges)
                    ]
                )
                for j in range(4)
            ]
            for i in range(2)
        ]
        means = []
        for f0, f1, r in VECTORS:
            fv = (f0, f1)
            means.append(
                [
                    linear(
                        (r[j], un),
                        *[
                            (-fv[i], mul(adj[i][k], b[k][j]))
                            for i in range(2)
                            for k in range(2)
                            if fv[i]
                        ],
                    )
                    for j in range(4)
                ]
            )
        axes = [tuple(int(i == j) for j in range(4)) for i in range(4)]
        gram = [
            [
                {(() if q == 0 else (3 + q,)): x for q, x in enumerate(dot(a, d)) if x}
                for a in axes
            ]
            for d in axes
        ]
        self.md = {}
        self.cov = {}
        for i, va in enumerate(VECTORS):
            for j, vb in enumerate(VECTORS[: i + 1]):
                self.cov[i, j] = linear(
                    *[(va[k] * vb[l], adj[k][l]) for k in range(2) for l in range(2)]
                )
                self.md[i, j] = linear(
                    *[
                        (1, mul(gram[k][l], mul(means[i][k], means[j][l])))
                        for k in range(4)
                        if means[i][k]
                        for l in range(4)
                        if gram[k][l] and means[j][l]
                    ]
                )
        self.unit2 = mul(un, un)

    def pair(self, table, a, b):
        return table[max(a, b), min(a, b)]

    def wick(self, word):
        factors = [
            factor
            for f, power in zip(FACTORS, word, strict=True)
            for factor in [f] * max(0, -power)
        ]
        if not factors:
            return [(0, 0, ONE)]
        a, b, mass = factors[0]
        md = lambda i, j: self.pair(self.md, i, j)
        cv = lambda i, j: self.pair(self.cov, i, j)
        first = linear((1, md(a, b)), (-mass, self.unit2))
        if len(factors) == 1:
            return [(0, 2, first), (1, 0, mul(DIM, cv(a, b)))]
        c, d, mass = factors[1]
        second = linear((1, md(c, d)), (-mass, self.unit2))
        cross = linear(
            *[
                (1, mul(cv(i, j), md(k, l)))
                for i, j, k, l in (
                    (a, c, b, d),
                    (a, d, b, c),
                    (b, c, a, d),
                    (b, d, a, c),
                )
            ]
        )
        single = linear(
            (
                1,
                mul(DIM, linear((1, mul(cv(a, b), second)), (1, mul(cv(c, d), first)))),
            ),
            (1, cross),
        )
        double = mul(
            DIM,
            linear(
                (1, mul(DIM, mul(cv(a, b), cv(c, d)))),
                (1, mul(cv(a, c), cv(b, d))),
                (1, mul(cv(a, d), cv(b, c))),
            ),
        )
        return [(0, 4, mul(first, second)), (1, 2, single), (2, 0, double)]

    def reduction(self, word):
        cells = defaultdict(Counter)
        for p, r, poly in self.wick(word):
            for monomial, value in poly.items():
                powers = tuple(monomial.count(z) for z in range(4))
                pref, factors = ratio(self.shape, p, r, powers, monomial.count(10))
                # Kinematic variable 1 is the normalized invariant s.
                coords = tuple(
                    sorted(
                        [v - 4 for v in monomial if 4 <= v < 10]
                        + ([1] * p if self.shape != "A²" else [])
                    )
                )
                cells[coords][factors] += value * pref
        out = []
        for k, terms in sorted(cells.items()):
            cell = simplify(terms)
            if cell:
                out.append({"kinematic_monomial": k, **cell})
        return out


def build():
    start = perf_counter()
    check_routing()
    graphs, targets = inputs()
    loaded = perf_counter()
    sectors = []
    for slots, words in sorted(targets.items()):
        sect = Sector(slots)
        rows = [
            {"word": w, "coefficient": sect.reduction(w) if sect.shape else []}
            for w in sorted(words)
        ]
        sectors.append(
            {
                "mask": sum(1 << i for i in slots),
                "slots": slots,
                "shape": sect.shape,
                "parameter_order": sect.order if sect.shape else None,
                "rows": rows,
            }
        )
    if sum(bool(s["shape"]) for s in sectors) != 8 or len(sectors) != 15:
        raise ValueError("massless support census changed")
    return {
        "schema": "ttH-direct-four-line-massless-one-scale-v1",
        "kinematic_variables": KIN,
        "rule": "Signed scalar word = coefficient times this sector's unit integral, exact in epsilon. Kinematic monomials use zero-based indices.",
        "graphs": {
            g: {"source_sha256": rec[1], "direct_massless_four_line_words": len(rec[2])}
            for g, rec in graphs.items()
        },
        "sectors": sectors,
    }, {
        "source_and_routing_seconds": loaded - start,
        "symbolic_integration_and_cancellation_seconds": perf_counter() - loaded,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    start = perf_counter()
    result, times = build()
    raw = (json.dumps(result, indent=2) + "\n").encode()
    args.output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    print(
        json.dumps(
            {
                **times,
                "build_and_write_seconds": perf_counter() - start,
                "uncompressed_sha256": sha256(raw).hexdigest(),
                "graphs": result["graphs"],
                "nonzero_rational_cells": sum(
                    len(r["coefficient"]) for s in result["sectors"] for r in s["rows"]
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
