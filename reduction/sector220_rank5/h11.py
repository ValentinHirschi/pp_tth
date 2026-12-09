"""Native mask-220 five-line weights of D0496, D0937 and D0939 after the shared ordinary chain.

All three graphs use the 500 GeV helicity-11 ordered colour singlet (common
projection).  D0939 enters through its own native numerator after the checked
reversal of the second loop; it is a separate n_l^1 column, never merged with
D0937 here.  The 81 eight-line, 312 seven-line and three 396-row six-line
ordinary equations are exactly the ones of NONPLANAR_FIVE_LINE_T1.md.  The
D0496 and D0937 columns must reproduce the archived shared-chain fixture
row by row as rational functions of epsilon.
"""

import gzip
import hashlib
import json
import sys

from common import CLUSTER

sys.path.append(str(CLUSTER))

from time import perf_counter

from project_light_box_pair import check_basis
from reduce_shared_triangle_chain import convolve, reduce
from shared_nonplanar_requests import mask
from shared_triangle_chain import (
    ROOT,
    chain,
    load_sources,
    native_weights,
    path_denominator,
)
from verify_shared_triangle_chain import check_source_degree

MASK = 220
COLUMNS = (
    ("n_l^0", "D0496"),
    ("n_l^1", "D0937"),
    ("n_l^1", "D0939"),
)
ARCHIVE = (
    ROOT / "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz"
)
D0937 = ROOT / "benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz"
D0939 = ROOT / "benchmarks/two-loop-D0939-uncut-scalar-numerator.json.gz"


def _gz(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw)), hashlib.sha256(raw).hexdigest()


def parts(row, factors):
    """[(numerator, denominator)] integer ascending polynomials per real component."""
    _, powers, *cols = row
    den = [1]
    for (a, b), n in zip(factors, powers, strict=True):
        for _ in range(n):
            den = convolve(den, [a, b])
    out = []
    for col in cols:
        for scale, poly in col:
            out.append((list(poly), [scale * x for x in den]))
    return out


def same_function(a, b):
    (pa, da), (pb, db) = a, b
    left, right = convolve(pa or [0], db), convolve(pb or [0], da)
    n = max(len(left), len(right))
    return left + [0] * (n - len(left)) == right + [0] * (n - len(right))


def build():
    """Return (rows, factors, metadata, timings) for mask 220 with six real columns."""
    t0 = perf_counter()
    individual, chart, upper, meta = load_sources()  # D0496 (n_l^0), D0937 (n_l^1)
    original, _ = _gz(D0937)
    right_doc, right_sha = _gz(D0939)
    check_basis(original, right_doc)
    d0939 = native_weights(right_doc)
    sources = [*individual, d0939]
    check_source_degree(sources)
    t1 = perf_counter()
    equations, daughters, counts = chain(sources, chart, upper)
    roots = path_denominator(equations)
    seven_end = len(upper) + counts[223]["triangular_equations"]
    _, five, timing = reduce(sources, equations, daughters, roots, seven_end)
    t2 = perf_counter()
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    rows = [r for r in five if mask(r[0]) == MASK]

    # Exact comparison of the two archived columns.
    archive, archive_sha = _gz(ARCHIVE)
    if archive["chart"] != chart:
        raise ValueError("archived chain uses another event")
    old = {
        tuple(r[0]): r
        for r in archive["five_line_weights_after_95_159_221"]
        if mask(r[0]) == MASK
    }
    old_factors = archive["epsilon_factors_constant_then_linear"]
    compared = 0
    for r in rows:
        w = tuple(r[0])
        new = parts(r, factors)
        if w not in old:
            if any(p for p, _ in new[:4]):
                raise ValueError(f"D0496/D0937 weight for {w} absent from the archive")
            continue
        ref = parts(old[w], old_factors)
        for a, b in zip(new[:4], ref, strict=True):
            if not same_function(a, b):
                raise ValueError(f"archived D0496/D0937 weight differs at {w}")
            compared += 1
    if set(old) - {tuple(r[0]) for r in rows}:
        raise ValueError("archived mask-220 word missing from the three-graph chain")
    t3 = perf_counter()
    metadata = {
        "chart": chart,
        "columns": [
            {"flavour": f, "graph": g, "components": ["Re", "Im"]} for f, g in COLUMNS
        ],
        "sources": {
            **{v["graph"].upper(): v for v in meta.values()},
            "D0939": {
                "graph": "d0939",
                "native_id": right_doc["native_id"],
                "raw_numerator_sha256": right_sha,
                "reversal": "second native loop reversed; ISP signs checked by project_light_box_pair.check_basis",
            },
        },
        "archived_chain_sha256": archive_sha,
        "archived_columns_compared_exactly": compared,
        "chain_counts": counts,
        "words": len(rows),
        "archived_words": len(old),
    }
    timings = {
        "read_sources_seconds": t1 - t0,
        "three_graph_chain_seconds": t2 - t1,
        "archive_comparison_seconds": t3 - t2,
        **timing,
    }
    return rows, factors, metadata, timings
