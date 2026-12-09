"""Points and native box data, from definitions only (no T1 values).

* Paper charts: the two repo charts (top-crossed paper chart of the archived
  500 GeV event and of fixed-mass paper1, read from the tracked banks) and the
  four published points s1..s4 of anc/points.m (pinned in published_pins.json,
  validated against the full ancillary files by pins.py when present).
* Native boxes: native lines of the canonical D0937 family ordering
  (reduction/cluster/three_line_sunsets.py LINES, restated here):
      0: (l-p1-p2)^2   1: l^2   6: (l-p1-p2+ptb)^2-1   7: (l-pt)^2-1
      bubble: 4: (k-p1)^2, 2: (k-l)^2  ->  Ft = -(l-p1)^2
  with an independently built Gram matrix of the native chart
  (h, s, t13, t14, t23, t24): p1, p2 massless incoming, s = 2 p1.p2,
  t1j = (p1-p_j)^2, t2j = (p2-p_j)^2, mt = 1, h = (p1+p2-pt-ptb)^2.
"""

from __future__ import annotations

import json
from fractions import Fraction as Q
from pathlib import Path

import pins

ROOT = Path(__file__).resolve().parents[2]
BANKS = {
    "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
}
KEYS = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")


def bank_chart(point):
    b = json.loads(BANKS[point].read_bytes())
    if list(b["ordering"]) != ["v12", "v23", "v34", "v45", "v15", "mt²", "q²"]:
        raise ValueError("unexpected ordering")
    paper = dict(zip(KEYS, map(Q, b["top_crossed_paper_chart"])))
    native = list(map(Q, b["native_event"]["coordinates"]))
    if b["native_event"]["chart"] != ["h", "s", "t13", "t14", "t23", "t24"]:
        raise ValueError("unexpected native chart")
    return paper, native


def published_points():
    """Exact s1..s4 coordinates, from the pinned published entries (pins.py)."""
    return pins.points()


def published_rows(n):
    """{row: [weights 0..4]} at published point s<n>, from the pinned 30-digit entries."""
    return {r: pins.benchmark(f"s{n}", r) for r in pins.ROWS}


# --------------------------------------------------------------------------
# Native boxes
# --------------------------------------------------------------------------

NATIVE_SHIFT = {  # l + r over (p1, p2, pt, ptb)
    0: (-1, -1, 0, 0),
    1: (0, 0, 0, 0),
    6: (-1, -1, 0, 1),
    7: (0, 0, -1, 0),
    "F": (-1, 0, 0, 0),
}
NATIVE_MASS = {0: 0, 1: 0, 6: 1, 7: 1, "F": 0}
NATIVE_SECTORS = {87: (0, 1, 6), 213: (0, 6, 7), 151: (0, 1, 7)}


def native_gram(chart):
    h, s, t13, t14, t23, t24 = map(Q, chart)
    m = Q(1)
    g = [[Q(0)] * 4 for _ in range(4)]
    g[0][1] = g[1][0] = s / 2
    g[0][2] = g[2][0] = (m - t13) / 2
    g[0][3] = g[3][0] = (m - t14) / 2
    g[1][2] = g[2][1] = (m - t23) / 2
    g[1][3] = g[3][1] = (m - t24) / 2
    g[2][2] = g[3][3] = m
    # (p1+p2-pt-ptb)^2 = h fixes pt.ptb
    vec = (1, 1, -1, -1)
    rest = sum(vec[i] * vec[j] * g[i][j] for i in range(4) for j in range(4))
    g[2][3] = g[3][2] = (h - rest) / 2  # pt.ptb enters twice with (+1)(+1)
    check = sum(vec[i] * vec[j] * g[i][j] for i in range(4) for j in range(4))
    if check != h:
        raise ValueError("native Gram does not reproduce h")
    return g


def native_box(chart, sector):
    g = native_gram(chart)
    labels = (*NATIVE_SECTORS[sector], "F")

    def sq(a, b):
        d = [x - y for x, y in zip(NATIVE_SHIFT[a], NATIVE_SHIFT[b])]
        return sum(d[i] * d[j] * g[i][j] for i in range(4) for j in range(4))

    dist = {(a, b): sq(a, b) for a in labels for b in labels}
    return {x: NATIVE_MASS[x] for x in labels}, dist, NATIVE_SECTORS[sector]


def box_signature(mass, dist, box):
    """Invariant data of a box with the bubble line F: for each permutation of
    the three ordinary lines, the tuple of masses and all six distances."""
    import itertools

    sigs = {}
    for perm in itertools.permutations(box):
        lab = (*perm, "F")
        sig = tuple(mass[x] for x in lab) + tuple(dist[lab[i], lab[j]] for i in range(4) for j in range(i + 1, 4))
        sigs[perm] = sig
    return sigs
