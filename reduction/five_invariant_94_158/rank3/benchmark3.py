"""Time fresh-point use of the rank-3 maps only (single thread, pure Python, no oracle).

Measured per mask: block load (gzip + JSON + parse); exact evaluation of all b_{w,r} at one fresh
rational (h, x, eps); restriction to exact rational functions of eps at the same kinematics; one
modular evaluation; then the same three on a second fresh point with the loaded block (warm).
Not included and not measured here: new graph/helicity numerator weights at a new event, and the
canonical T1 master transport to that event.

usage: python -B benchmark3.py OUT.json [--mask 158|94]
"""

import argparse
import platform
import time
from fractions import Fraction as Q
from pathlib import Path

import evalobj3
from shared3 import MASKS, write_json

POINTS = (
    {"h": Q(-19, 37), "x": (Q(43, 11), Q(-29, 7), Q(17, 13), Q(-31, 19), Q(53, 23)), "eps": Q(-23, 97)},
    {"h": Q(701, 1511), "x": (Q(97, 5), Q(-13, 3), Q(-7, 2), Q(-11, 6), Q(-5, 4)), "eps": Q(41, 113)},
)
PRIME = 2147482409


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--mask", type=int, choices=MASKS, action="append")
    a = ap.parse_args()
    out = {"python": platform.python_version(), "prime": PRIME, "masks": {}}
    for mask in a.mask or MASKS:
        rec = {}
        t = time.perf_counter()
        block = evalobj3.Block(mask)
        rec["load_seconds"] = time.perf_counter() - t
        rec["words"], rec["entries"] = len(block.words), len(block.keys)
        for tag, p in zip(("cold_first_point", "warm_second_point"), POINTS):
            r = {"h": str(p["h"]), "x": list(map(str, p["x"])), "eps": str(p["eps"])}
            t = time.perf_counter()
            block.at_Q(p["eps"], p["x"], p["h"])
            r["exact_Q_all_entries_seconds"] = time.perf_counter() - t
            t = time.perf_counter()
            block.restrict(p["x"], p["h"])
            r["restrict_to_Q(eps)_all_entries_seconds"] = time.perf_counter() - t
            t = time.perf_counter()
            block.at_mod(p["eps"], p["x"], PRIME, p["h"])
            r["mod_p_all_entries_seconds"] = time.perf_counter() - t
            rec[tag] = r
        out["masks"][str(mask)] = rec
        write_json(a.out, out)
        print(mask, rec, flush=True)


if __name__ == "__main__":
    main()
