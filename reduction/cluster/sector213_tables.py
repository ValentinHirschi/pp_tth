"""Exact reduction tables c_{J,m}(eps) for sector 213 at one rational event.

Every requested one-loop integral J is reduced by exact Laporta elimination at
finite rational regulator values.  Each coefficient on the nine masters is then
reconstructed as an exact rational function of eps by Thiele interpolation and
accepted only after it reproduces further samples it was not built from.
"""

import argparse
import gzip
import hashlib
import json
import os
import time
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path

from sector213_family import ROOT, BubbleMap, Kinematics, scaleless
from sector213_laporta import Laporta, generate, seeds, weight
from sector213_masters import row_terms
from sector213_rational import Thiele, ptrim

BANKS = {
    "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
}
# Deterministic table statistics (timings and worker counts go to --timing).
STABLE_STATS = ("points", "divisions", "pivots", "targets", "seeds", "max_numerator_or_denominator_degree", "coefficients")

MASTERS = (
    (1, 1, 1, 0, 0),
    (1, 1, 1, 1, 0),
    (0, 1, 1, 0, 0),
    (0, 1, 1, 1, 0),
    (1, 0, 1, 0, 0),
    (0, 1, 0, 0, 0),
    (0, 1, 0, 1, 0),
    (0, 0, 1, 0, 0),
    (0, 0, 1, 1, 0),
)


def targets_for(kin, words):
    bm = BubbleMap(kin)
    out = set()
    for w in words:
        for (idx, _), _ in bm.structure(w).items():
            if not scaleless(idx):
                out.add(idx)
    return out


_STATE = {}


def _init(chart, seed_list, target_list):
    _STATE["kin"] = Kinematics(chart)
    _STATE["seeds"] = seed_list
    _STATE["targets"] = target_list


def table_at(eps):
    t0 = time.perf_counter()
    lap = Laporta(_STATE["kin"], eps)
    lap.run(_STATE["seeds"])
    out = {}
    masters = set()
    for j in _STATE["targets"]:
        r = lap.solve(j)
        out[j] = r
        masters.update(r)
    if not masters <= set(MASTERS):
        raise ValueError(f"unexpected masters at eps={eps}: {sorted(masters - set(MASTERS))}")
    return eps, out, time.perf_counter() - t0, lap.divisions, len(lap.pivots)


def sample_points(n, start=0):
    # Generic small rationals away from integers and half-integers.
    return [Q(1009 + 97 * i, 3001 + 13 * i) for i in range(start, start + n)]


def build(chart, words, workers=16, batch=16, extra=3, max_points=400, log=None):
    kin = Kinematics(chart)
    targets = sorted(targets_for(kin, words), key=weight)
    seed_set = sorted(generate(seeds(targets)), key=weight)
    fits = {(j, m): Thiele() for j in targets for m in MASTERS}
    streak = {k: 0 for k in fits}
    done = {}
    stats = {"points": 0, "elimination_seconds": [], "divisions": None, "pivots": None}
    ctx = get_context("fork")
    t0 = time.perf_counter()
    with ctx.Pool(workers, initializer=_init, initargs=(chart, seed_set, targets)) as pool:
        used = 0
        while len(done) < len(fits):
            if used >= max_points:
                raise RuntimeError("rational reconstruction did not converge")
            pts = sample_points(batch, used)
            used += batch
            for eps, table, secs, divs, piv in pool.imap(table_at, pts):
                stats["points"] += 1
                stats["elimination_seconds"].append(secs)
                stats["divisions"], stats["pivots"] = divs, piv
                for key, fit in fits.items():
                    if key in done:
                        continue
                    j, m = key
                    y = table[j].get(m, Q(0))
                    if fit.add(eps, y):
                        streak[key] = 0
                    else:
                        streak[key] += 1
                        if streak[key] >= extra:
                            done[key] = fit.rational()
            if log:
                log(f"points={used} reconstructed={len(done)}/{len(fits)}")
    wall = time.perf_counter() - t0
    table = {}
    for (j, m), (num, den) in done.items():
        num, den = ptrim(num), ptrim(den)
        if num:
            table.setdefault(j, {})[m] = (num, den)
    degrees = [max(len(n), len(d)) - 1 for row in table.values() for n, d in row.values()]
    stats.update(
        {
            "targets": len(targets),
            "seeds": len(seed_set),
            "reconstruction_wall_seconds": wall,
            "max_numerator_or_denominator_degree": max(degrees),
            "coefficients": len(degrees),
            "workers": workers,
        }
    )
    return table, stats, targets


def encode(table):
    def poly(p):
        return [str(x) for x in p]

    return [
        [list(j), [[list(m), poly(n), poly(d)] for m, (n, d) in sorted(row.items())]]
        for j, row in sorted(table.items())
    ]


def decode(rows):
    return {
        tuple(j): {tuple(m): ([Q(x) for x in n], [Q(x) for x in d]) for m, n, d in ms}
        for j, ms in rows
    }


def point_chart(point, sup=None):
    if point == "500_GeV":
        return (sup or {})["chart"]
    return json.loads(BANKS[point].read_bytes())["native_event"]["coordinates"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path, help="deterministic .json.gz (gzip mtime 0, no timings)")
    ap.add_argument("--point", choices=sorted(BANKS), default="500_GeV")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--timing", type=Path)
    args = ap.parse_args()
    from sector213_support import support

    sup = support()
    chart = point_chart(args.point, sup)
    words = sup["daughters"] + sup["direct_only"]
    t1_words = [w for _, terms in row_terms(chart).values() for _, w in terms]
    table, stats, targets = build(chart, words + t1_words, workers=args.workers, log=print)
    out = {
        "schema": "ttH-sector213-one-loop-fractional-reduction-v2",
        "point": args.point,
        "chart": [str(Q(x)) for x in chart],
        "support_sha256": sup["sha256"],
        "sector213_words": len(words),
        "masters": [list(m) for m in MASTERS],
        "family": "J[aA,aB,aC,f,aN]=int (l^2)^(-aN)/(A^aA B^aB C^aC Ft^(f+eps)), Ft=-(l-p1)^2-i0",
        "reconstruction": (
            "exact Laporta at rational eps samples 1009+97i / 3001+13i of this fixed chart; Thiele interpolation "
            "in eps, each coefficient accepted after 3 further samples"
        ),
        "stats": {k: stats[k] for k in STABLE_STATS},
        "targets": [list(j) for j in targets],
        "table": encode(table),
    }
    data = json.dumps(out, separators=(",", ":")).encode()
    args.output.write_bytes(gzip.compress(data, mtime=0))
    if args.timing:
        args.timing.write_text(json.dumps({k: v for k, v in stats.items() if k not in STABLE_STATS}, indent=1) + "\n")
    print(json.dumps(out["stats"] | {"reconstruction_wall_seconds": stats["reconstruction_wall_seconds"]}))


if __name__ == "__main__":
    main()
