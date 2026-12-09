"""Evaluate rank-3 maps exactly at one rational point (h, s, t13, t14, t23, t24, eps).

By default one word is evaluated; --all evaluates all 171 words of the mask.  --restrict prints
b_{w,r}(eps) as exact rational functions of eps at the given kinematics instead.

usage: python -B point3.py --mask 158 --chart 3/7,41,-23,-6,-5,-14 --eps 7/19 [--word 0,1,2,1,2,0,-1,1,0,0,-2] [--all] [--out F]
"""

import argparse
import time
from fractions import Fraction
from pathlib import Path

import evalobj3
from shared3 import MASKS, ROOT_ROW, T1_SECTOR, write_json

DEFAULT_WORD = {158: (0, 1, 2, 1, 2, 0, -1, 1, 0, 0, -2), 94: (0, 1, 2, 1, 2, 0, 1, -1, 0, 0, -2)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mask", type=int, choices=MASKS, default=158)
    ap.add_argument("--chart", default="3/7,41,-23,-6,-5,-14", help="h,s,t13,t14,t23,t24 in units of m_t^2")
    ap.add_argument("--eps", type=Fraction, default=Fraction(7, 19))
    ap.add_argument("--word", help="comma-separated native word (11 slots)")
    ap.add_argument("--all", action="store_true", help="evaluate every rank-3 word of the mask")
    ap.add_argument("--restrict", action="store_true", help="print b(eps) as rational functions of eps")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    chart = list(map(Fraction, a.chart.split(",")))
    if len(chart) != 6:
        ap.error("--chart requires h,s,t13,t14,t23,t24")
    word = tuple(map(int, a.word.split(","))) if a.word else DEFAULT_WORD[a.mask]
    t = time.perf_counter()
    block = evalobj3.Block(a.mask, None if a.all else [word])
    loaded = time.perf_counter() - t
    t = time.perf_counter()
    values = block.at_Q(a.eps, chart[1:], chart[0])
    evaluated = time.perf_counter() - t
    root_row, root = ROOT_ROW[a.mask]
    print(f"native {a.mask} / T1 sector {T1_SECTOR[a.mask]}: {len(block.words)} rank-3 word(s), {len(values)} entries")
    print(f"h,s,t13,t14,t23,t24 = {','.join(map(str, chart))}; eps = {a.eps}")
    print(f"word {word} = sum_r b_r T1[r]/root_r")
    for (w, r), v in sorted(values.items()):
        if w == word:
            print(f"  r={r:<2} root={root if r == root_row else '1':6} b={v}")
    if a.restrict:
        for r, (num, den, kd) in block.maps[word].restrict(chart[0], chart[1:]).items():
            print(f"  r={r:<2} b(eps) = ({' + '.join(f'({c})*eps^{j}' for j, c in enumerate(num) if c)})")
            print(f"        / (({kd}) * ({' + '.join(f'({c})*eps^{j}' for j, c in enumerate(den) if c)}))")
    print(f"load {loaded:.3f} s, evaluate {evaluated:.3f} s")
    if a.out:
        write_json(
            a.out,
            {
                "mask": a.mask,
                "T1_sector": T1_SECTOR[a.mask],
                "chart_h_s_t13_t14_t23_t24": list(map(str, chart)),
                "epsilon": str(a.eps),
                "root_by_row": {root_row: root},
                "default_root": "1",
                "coefficients_word_row_b": [[list(w), r, str(v)] for (w, r), v in sorted(values.items())],
                "seconds": {"load": loaded, "evaluate": evaluated},
            },
        )


if __name__ == "__main__":
    main()
