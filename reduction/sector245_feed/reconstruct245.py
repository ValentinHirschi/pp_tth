"""Reconstruct every spin/control coefficient over Q(ε) directly from the routed native packets."""

import argparse
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut245 import Plan, load
from pack import dump
from sector213_rational import peval, pmul
from source245 import Source

FIT_POINTS = 12
POINTS = tuple(Q(19 + 2 * i, 113 + 7 * i) for i in range(16))
# The default 245 fit measured one common monic regulator denominator for its physical sources.
# Its numerator degree is bounded by 11 on the sampled fixed chart.
STATE = {}


def prepare():
    STATE["cut"] = Plan(load("plans.json.gz"), "default")
    STATE["source"] = Source()


def point(e):
    result = STATE["cut"].kernels(e)
    return STATE["source"].evaluate(result.native, e)


def linear_maps(den):
    xs = POINTS[:FIT_POINTS]
    cols = []
    for i, x in enumerate(xs):
        poly = [Q(1)]
        for j, y in enumerate(xs):
            if j != i:
                poly = pmul(poly, [-y, Q(1)])
        factor = peval(den, x) / peval(poly, x)
        cols.append([v * factor for v in poly])
    return list(zip(*cols, strict=True))


def reconstruct(samples, fits):
    primary = fits["default"]
    i = primary["rows"]["n_l1-16-total"][0][1]
    den = list(map(Q, primary["denominators"][i]))
    if len(den) != 11 or den[-1] != 1:
        raise ValueError("Wrong fixed-chart measured regulator denominator")
    weights = linear_maps(den)
    rows = {}
    for f, c, kind in sorted(samples[0]):
        key = (f, c, kind)
        label = f"{f}-{c}-{kind}"
        cols = []
        for part in range(4):
            ys = [s[key][part] for s in samples]
            num = [
                sum(a * b for a, b in zip(row, ys[:FIT_POINTS], strict=True))
                for row in weights
            ]
            while num and num[-1] == 0:
                num.pop()
            for x, y in zip(POINTS[FIT_POINTS:], ys[FIT_POINTS:], strict=True):
                if peval(num, x) != y * peval(den, x):
                    raise ValueError(
                        f"Rational source holdout failed at {label}/{part}"
                    )
            cols.append(list(map(str, num)))
        rows[label] = cols
    # Compare the two independent reconstructions over Q(ε), including the separate c' chain.
    for name in ("default", "curvature"):
        fit = fits[name]
        for label, pairs in fit["rows"].items():
            f, c, k = label.split("-")
            col = int(c) if name == "default" else 19 + int(c)
            actual = rows[f"{f}-{col}-{k}"]
            for a, (n, d) in zip(actual, pairs, strict=True):
                if pmul(list(map(Q, a)), list(map(Q, fit["denominators"][d]))) != pmul(
                    list(map(Q, n)), den
                ):
                    raise ValueError(f"Class or component differs from {name}/{label}")
    return {
        "denominator": list(map(str, den)),
        "rows": rows,
        "training": [str(x) for x in POINTS[:FIT_POINTS]],
        "holdouts": [str(x) for x in POINTS[FIT_POINTS:]],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if args.jobs < 1:
        p.error("--jobs must be positive")
    fits = load("native-fits.json.gz")
    if args.jobs == 1:
        prepare()
        samples = [point(x) for x in POINTS]
    else:
        # Each worker initializes its own immutable plan and input packets.
        with ProcessPoolExecutor(
            max_workers=args.jobs,
            initializer=prepare,
            mp_context=multiprocessing.get_context("spawn"),
        ) as pool:
            samples = list(pool.map(point, POINTS))
    result = reconstruct(samples, fits)
    if args.output:
        dump(args.output, result)
    elif result != load("all-spins.json.gz"):
        raise ValueError("Exact helicity reconstruction differs")
    else:
        print(
            "All 328 exact real/imaginary scalar coefficients and four Q holdouts agree."
        )


if __name__ == "__main__":
    main()
