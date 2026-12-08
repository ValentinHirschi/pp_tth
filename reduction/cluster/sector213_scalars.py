"""Scalar Laurent series of sector-213-family words from the archived T1 masters.

Runs the exact reduction (tables) at one rational event, expresses every word
through the nine canonical T1 rows and returns eps^-4..eps^upto for both
boundary transports, with an L1 propagation of the transport error estimates.
"""

import argparse
import gzip
import hashlib
import json
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

from sector213_evaluate import Reduction, load_bank, row_roots, scalar_series
from sector213_family import ROOT, mask
from sector213_masters import row_terms
from sector213_rational import Laurent
from sector213_tables import BANKS, build, encode, point_chart  # noqa: F401  (BANKS re-exported)


def tables_doc(chart, words, workers):
    t1 = [w for _, terms in row_terms(chart).values() for _, w in terms]
    table, stats, targets = build(chart, list(words) + t1, workers=workers)
    return {
        "chart": [str(Q(x)) for x in chart],
        "targets": [list(j) for j in targets],
        "table": encode(table),
        "stats": stats,
    }


def run_point(chart, words, bank_path, workers=16, upto=1, tables=None):
    clock = {}
    t0 = time.perf_counter()
    doc = tables if tables is not None else tables_doc(chart, words, workers)
    t1 = time.perf_counter()
    red = Reduction(chart, doc)
    bank, bank_sha = load_bank(bank_path, chart)
    rv, radicands = row_roots(chart)
    t2 = time.perf_counter()
    series = {}
    S_all = {}
    for w in words:
        S = red.word_series(w)
        S_all[w] = S
        ser, known = scalar_series(S, bank, rv, upto)
        if known < upto:
            raise ValueError(f"{w}: canonical depth gives eps^{known} only")
        series[w] = ser
    t3 = time.perf_counter()
    clock = {
        "tables_seconds": t1 - t0,
        "master_matrix_and_bank_seconds": t2 - t1,
        "word_series_seconds": t3 - t2,
    }
    return series, S_all, red, {"bank_sha256": bank_sha, "radicands": radicands, "timing": clock, "tables": doc}


def text(z):
    return [mp.nstr(z.real, 40), mp.nstr(z.imag, 40)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tables", type=Path, help="reduction tables of this point (sector213_tables.py)")
    ap.add_argument("output", type=Path, help="deterministic .json.gz (gzip mtime 0, no timings)")
    ap.add_argument("--point", choices=sorted(BANKS), default="500_GeV")
    ap.add_argument("--timing", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    from sector213_support import support

    sup = support()
    chart = point_chart(args.point, sup)
    tables_raw = args.tables.read_bytes()
    tables = json.loads(gzip.decompress(tables_raw))
    if tables.get("point") != args.point or tables["support_sha256"] != sup["sha256"]:
        raise ValueError("reduction tables belong to another point or support")
    words = sup["daughters"] + sup["direct_only"]
    t0 = time.perf_counter()
    series, S_all, red, info = run_point(chart, words, BANKS[args.point], tables=tables)
    out = {
        "schema": "ttH-sector213-scalar-points-v2",
        "point": args.point,
        "chart": [str(Q(x)) for x in chart],
        "support_sha256": sup["sha256"],
        "reduction_tables_sha256": hashlib.sha256(tables_raw).hexdigest(),
        "direct_only_words": [list(w) for w in sup["direct_only"]],
        "T1_bank_sha256": info["bank_sha256"],
        "root_radicands": info["radicands"],
        "measure": "d^Dk/(i pi^(D/2)) per loop, D=4-2eps, mt^2=mu^2=1, no exp(gamma_E eps)",
        "scalar_orders": list(range(-4, 2)),
        "words": [
            {
                "word": list(w),
                "S_valuation": min(s.v for s in S_all[w] if s.c),
                **{
                    b: {
                        "laurent": [text(z) for z in [mp.mpc(0)] * (lo + 4) + vals],
                        "L1_transport_error": [mp.nstr(e, 6) for e in [mp.mpf(0)] * (lo + 4) + errs],
                    }
                    for b, (lo, vals, errs) in series[w].items()
                },
            }
            for w in words
        ],
    }
    args.output.write_bytes(gzip.compress(json.dumps(out, separators=(",", ":")).encode(), mtime=0))
    clock = info["timing"] | {"total_seconds": time.perf_counter() - t0}
    if args.timing:
        args.timing.write_text(json.dumps(clock, indent=1) + "\n")
    print(json.dumps({"point": args.point, "words": len(words), "timing": clock}))


if __name__ == "__main__":
    main()
