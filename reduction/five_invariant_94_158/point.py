"""Evaluate a complete symbolic block at one rational point."""

import argparse
import time
from fractions import Fraction
from pathlib import Path

from evalobj import load
from shared import MASKS, PAPER, ROOT_ROW, features, object_path, write_json


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mask", type=int, choices=MASKS, default=94)
    ap.add_argument(
        "--chart",
        default="3/7,41,-23,-6,-5,-14",
        help="comma-separated h,s,t13,t14,t23,t24 in units of m_t^2",
    )
    ap.add_argument("--eps", type=Fraction, default=Fraction(7, 19))
    ap.add_argument("--rank", type=int, choices=(1, 2), default=2)
    ap.add_argument("--out", type=Path, help="write all retained entries evaluated at this point")
    a = ap.parse_args()
    chart = list(map(Fraction, a.chart.split(",")))
    if len(chart) != 6:
        ap.error("--chart requires h,s,t13,t14,t23,t24")
    start = time.perf_counter()
    obj = load(object_path(a.mask), rank=a.rank)
    loaded = time.perf_counter()
    values = obj.at_Q(a.eps, chart[1:], chart[0])
    elapsed = time.perf_counter() - loaded
    # Show a dotted word carrying the other top momentum in every numerator power.
    word = next(
        w for w in sorted(obj.words) if features(w, a.mask)[0] and features(w, a.mask)[1:] == (a.rank, a.rank)
    )
    print(f"native {a.mask} / T1 sector {PAPER[a.mask]}, {len(obj.words)} words, {len(values)} entries")
    print(f"h,s,t13,t14,t23,t24 = {','.join(map(str, chart))}; eps = {a.eps}")
    print(f"word {word} = sum_r b_r T1[r]/root_r")
    root_row, root = ROOT_ROW[a.mask]
    for (w, r), value in values.items():
        if w == word:
            print(f"  r={r:<2} root={root if r == root_row else '1':6} b={value}")
    print(f"load {loaded - start:.3f} s, evaluate {elapsed:.3f} s")
    if a.out:
        write_json(
            a.out,
            {
                "mask": a.mask,
                "T1_sector": PAPER[a.mask],
                "rank_max": a.rank,
                "chart_h_s_t13_t14_t23_t24": list(map(str, chart)),
                "epsilon": str(a.eps),
                "root_by_row": {root_row: root},
                "default_root": "1",
                "coefficients_word_row_b": [[w, r, str(v)] for (w, r), v in values.items()],
            },
        )


if __name__ == "__main__":
    main()
