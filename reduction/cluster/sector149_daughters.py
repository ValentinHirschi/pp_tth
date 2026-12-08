"""Repeated-propagator daughters of native sector 149 via reduced Appell F1 periods.

Order (A,B,K,C) = native edges (0,7,4,2): A=(l-P)^2, B the massive line 7,
K=(k-p1)^2, C=(k-l)^2.  The Schwinger-source expansion and the fixed-mass
five-invariant table reuse DaughterExpansion and Generic from sector 85.  The
kernels are evaluated by sector149_appell on the physical upper lip X+i0.

    build  OUT.json.gz            symbolic fixed-mass table + exact row checks
    point  OUT.json --point NAME  Laurent series eps^-4..eps^1 of all 394 words
    compare A.json B.json         scaled differences between two point runs
"""

from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter
import argparse
import gzip
import hashlib
import json
import resource

import mpmath as mp
from dotted_null_pair_scalars import contour
from evaluate_fractional_triangle import RATIONAL_H, point_charts
from evaluate_three_line_sunsets import text_pair
from generic_sector85_daughters import Generic, read_specialized, specialize
from light_box_direct import fixture
from project_undotted_daughters import induced_weights
from sector85_daughters import DaughterExpansion
from sector149_appell import (
    EulerFamily,
    Reducer,
    contour_period,
    euler_vector,
    masters,
    node_values,
)
from shared_nonplanar_requests import mask
from sunset_integrals import number
from verify_massless_four_line import forms
from verify_three_line_sunsets import relative

ORDER = (0, 7, 4, 2)
MASK = 149
CHART = ["h", "s", "t13", "t14", "t23", "t24"]


def invariants(chart):
    h, s, t13, t14, t23, t24 = chart
    return s + t13 + t23 - 1, t13


class Sources(DaughterExpansion):
    order = ORDER
    symmetric_tail = True  # B(1+p+H, 1+q+H) is symmetric in the K and C exponents

    def __init__(self, chart):
        u, f, self.labels = forms(ORDER, chart)
        if {t: v for t, v in u.items() if max(t) < 4} != dict.fromkeys(
            [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 1
        ):
            raise ValueError("unexpected sector-149 first Symanzik polynomial")
        X, Y = invariants(chart)
        expected = {
            (1, 1, 2): 1,
            (1, 1, 3): 1,
            (0, 1, 2): 1 - X,
            (0, 1, 3): 1 - X,
            (1, 2, 3): 1 - Y,
        }
        if {t: v for t, v in f.items() if max(t) < 4} != {
            t: v for t, v in expected.items() if v
        }:
            raise ValueError("native F is not B[B+(1-X)A+(1-Y)KC]")
        super().__init__(self.source_terms(u, f))


def sector_words():
    data, digest = induced_weights()
    words = sorted(
        tuple(row[0]) for row in data["four_line_induced"] if mask(row[0]) == MASK
    )
    if len(words) != 394 or sum(max(w) > 1 for w in words) != 366:
        raise ValueError("unexpected sector-149 daughter support")
    return words, digest


def sha(data):
    return hashlib.sha256(data).hexdigest()


# ----------------------------------------------------------------- build
def build(args):
    start = perf_counter()
    words, digest = sector_words()
    read = perf_counter()
    g = Generic(RATIONAL_H, order=ORDER)
    formed = perf_counter()
    rules = [g.rule(w) for w in words]
    built = perf_counter()
    timings = {}
    for label, chart in point_charts().items():
        if chart[0] != RATIONAL_H:
            continue
        before = perf_counter()
        hs = specialize(g.atoms, rules, chart[1:])
        after = perf_counter()
        reference = Sources(chart)
        if hs != [reference.rule(w) for w in words]:
            raise ValueError("symbolic specialization differs from exact native rows")
        timings[label] = {
            "specialize_seconds": after - before,
            "independent_rows_and_compare_seconds": perf_counter() - after,
            "nonzero_coefficients": sum(map(len, hs)),
            "distinct_kernels": len(set().union(*hs)),
        }
    out = {
        "sector": MASK,
        "order_ABKC": list(ORDER),
        "fixed_h": str(RATIONAL_H),
        "chart": CHART[1:],
        "affine_factors": [list(map(str, a)) for a in g.atoms],
        "rows": [
            [w, [[key, a, str(v)] for key, a, v in row]]
            for w, row in zip(words, rules, strict=True)
        ],
    }
    before_write = perf_counter()
    raw = json.dumps(out, separators=(",", ":")).encode()
    args.output.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        "source_weights_digest": digest,
        "table_sha256_decompressed": sha(raw),
        "read_weights_seconds": read - start,
        "affine_probe_construction_seconds": formed - read,
        "construction_probes": len(out["chart"]) + 1,
        "exact_symbolic_composition_seconds": built - formed,
        "symbolic_cells": sum(map(len, rules)),
        "distinct_affine_factors": len(g.atoms),
        "specialization_and_independent_validation": timings,
        "write_compressed_seconds": perf_counter() - before_write,
        "total_seconds": perf_counter() - start,
    }
    print(json.dumps(report, indent=1), flush=True)
    return report


# ----------------------------------------------------------------- point
def read_table(path, chart, words):
    doc = json.loads(gzip.decompress(path.read_bytes()))
    if doc.get("sector") != MASK or doc["order_ABKC"] != list(ORDER):
        raise ValueError("not a sector-149 table")
    # read_specialized checks the fixed mass, chart order and word list
    return read_specialized(path, chart, words)


def run_point(args):
    mp.mp.dps = args.digits
    start = perf_counter()
    known = point_charts()
    chart = known[args.point]
    X, Y = invariants(chart)
    words, digest = sector_words()
    ready = perf_counter()
    if args.table:
        rules = read_table(args.table, chart, words)
    else:
        graph = Sources(chart)
        rules = [graph.rule(w) for w in words]
    keys = sorted(set().union(*(row.keys() for row in rules)))
    positions = {k: i for i, k in enumerate(keys)}
    matrix = [[(positions[k], number(x)) for k, x in row.items()] for row in rules]
    family = EulerFamily(X, Y)
    vectors = sorted({euler_vector(k) for k in keys})
    for n in vectors:
        for u in (Q(3, 7), Q(-5, 3), Q(11, 2)):
            if not family.check_decomposition(n, u):
                raise ValueError(("partial fractions", n))
    built = perf_counter()
    Xm, Ym = number(X), number(Y)
    kappa = mp.mpf(args.kappa)

    # Holdout control at a finite regulator: IBP-reduced periods against direct
    # quadrature along the upper bulge, for every convergent Euler vector.
    hold = mp.mpc(args.holdout_re, args.holdout_im)
    saved = mp.mp.dps
    mp.mp.dps = 40
    red = Reducer(family, hold)
    mv = masters(hold, Xm, Ym, kappa)
    gauss_gap = max(
        abs(mv[0] - contour_period(hold, Xm, Ym, lambda u, w: 1, kappa)),
        abs(mv[1] - contour_period(hold, Xm, Ym, lambda u, w: u, kappa)),
    )
    period_gaps = []
    for n in vectors:
        if n[0] + 2 * hold.real <= -0.75 or n[1] - 3 * hold.real <= -0.75:
            continue
        direct = contour_period(
            hold,
            Xm,
            Ym,
            lambda u, w, n=n: u ** n[0] * w ** n[1] * (1 - Xm * u) ** n[2] * (1 - Ym * u) ** n[3],
            kappa,
        )
        reduced = mp.fsum(a * b for a, b in zip(red.period(n), mv))
        period_gaps.append(relative(direct, reduced))
    mp.mp.dps = saved
    checked = perf_counter()

    radius = mp.mpf(args.radius)
    phases = [
        mp.expj(2 * mp.pi * (j + mp.mpf(".17")) / args.nodes) for j in range(args.nodes)
    ]
    node_table = []
    master_seconds = reduce_seconds = 0.0
    for ph in phases:
        e = radius * ph
        t0 = perf_counter()
        mvals = masters(e, Xm, Ym, kappa)
        t1 = perf_counter()
        node_table.append(node_values(keys, e, family, Xm, Ym, kappa, mvals))
        master_seconds += t1 - t0
        reduce_seconds += perf_counter() - t1
    integrated = perf_counter()
    orders = tuple(range(-6, 2))
    jets = [
        [contour(column, phases, radius, n) for n in orders]
        for column in zip(*node_table)
    ]
    results = [
        [mp.fsum(v * jets[i][j] for i, v in row) for j in range(len(orders))]
        for row in matrix
    ]
    spurious = max(abs(x) for row in results for x in row[:2])
    if spurious > mp.mpf("1e-38"):
        raise ValueError(("unexpected fifth/sixth-order pole", mp.nstr(spurious, 5)))
    previous = fixture("fractional-triangle-four-line-physical.json.gz")["points"][
        args.point
    ]
    if tuple(map(Q, previous["chart"])) != tuple(chart):
        raise ValueError("archived chart differs")
    reference = {tuple(r["word"]): r["laurent"] for r in previous["tensors"]}
    comparisons = [
        relative(a, mp.mpc(*map(mp.mpf, b)))
        for w, row in zip(words, results, strict=True)
        if max(w) == 1
        for a, b in zip(row[4:7], reference[w], strict=True)
    ]
    if len(comparisons) != 84:
        raise ValueError("expected 28 archived unit-power words through eps^0")
    if max(comparisons) > mp.mpf("1e-17"):
        raise ValueError(("unit-power regression", mp.nstr(max(comparisons), 5)))
    done = perf_counter()
    out = {
        "sector": MASK,
        "point": args.point,
        "chart": list(map(str, chart)),
        "X_Y": [str(X), str(Y)],
        "source_weights_digest": digest,
        "scalar_orders": list(orders[2:]),
        "normalization": "raw d^Dk/(i pi^(D/2)) per loop, m_t=1, F-i0 (X+i0 upper lip)",
        "words": [
            {"word": w, "laurent": list(map(text_pair, row[2:]))}
            for w, row in zip(words, results, strict=True)
        ],
        "checks": {
            "euler_vectors": len(vectors),
            "holdout_epsilon": mp.nstr(hold, 6),
            "holdout_reduced_vs_direct_periods": len(period_gaps),
            "max_relative_period_gap": mp.nstr(max(period_gaps), 6),
            "gauss_master_vs_contour": mp.nstr(gauss_gap, 6),
            "archived_unit_power_orders": len(comparisons),
            "max_scaled_unit_power": mp.nstr(max(comparisons), 6),
            "max_abs_eps^-6_eps^-5": mp.nstr(spurious, 6),
        },
        "parameters": {
            "digits": args.digits,
            "nodes": args.nodes,
            "radius": args.radius,
            "kappa": args.kappa,
        },
        "distinct_kernels": len(keys),
        "nonzero_cells": sum(map(len, matrix)),
    }
    timing = {
        "read_and_route": ready - start,
        "rules_and_partial_fractions": built - ready,
        "holdout_period_control": checked - built,
        "masters_at_nodes": master_seconds,
        "reduce_and_kernels_at_nodes": reduce_seconds,
        "laurent_and_archive_checks": done - integrated,
        "total": done - start,
        "peak_rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    }
    out["timing"] = timing
    args.output.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({"timing": timing, "checks": out["checks"]}), flush=True)


def compare(args):
    mp.mp.dps = 60
    a, b = (json.loads(p.read_text()) for p in (args.first, args.second))
    if a["point"] != b["point"] or [w["word"] for w in a["words"]] != [
        w["word"] for w in b["words"]
    ]:
        raise ValueError("different points or words")
    gaps = []
    for x, y in zip(a["words"], b["words"], strict=True):
        for p, q in zip(x["laurent"], y["laurent"], strict=True):
            gaps.append(
                relative(mp.mpc(*map(mp.mpf, p)), mp.mpc(*map(mp.mpf, q)))
            )
    worst = max(gaps)
    nz = sum(
        1 for x in a["words"] for p in x["laurent"] if p != ["0", "0"]
    )
    report = {
        "point": a["point"],
        "parameters": [a["parameters"], b["parameters"]],
        "compared_coefficients": len(gaps),
        "nonzero_coefficients": nz,
        "max_scaled_difference": mp.nstr(worst, 6),
    }
    print(json.dumps(report), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("output", type=Path)
    q = sub.add_parser("point")
    q.add_argument("output", type=Path)
    q.add_argument("--point", choices=tuple(point_charts()), default="500_GeV")
    q.add_argument("--table", type=Path)
    q.add_argument("--nodes", type=int, default=24)
    q.add_argument("--digits", type=int, default=90)
    q.add_argument("--radius", default="0.00042")
    q.add_argument("--kappa", default="0.5")
    q.add_argument("--holdout-re", default="0.06")
    q.add_argument("--holdout-im", default="0.04")
    c = sub.add_parser("compare")
    c.add_argument("first", type=Path)
    c.add_argument("second", type=Path)
    args = p.parse_args()
    {"build": build, "point": run_point, "compare": compare}[args.cmd](args)


if __name__ == "__main__":
    main()
