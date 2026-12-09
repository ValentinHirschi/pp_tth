"""Recover and factor the univariate common denominators on six coordinate lines."""

import argparse
import random
import time
from pathlib import Path

import numpy as np
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import gf_factor

import factors
import ff
import vfield
from shared import VARS, write_json


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mask", type=int, choices=(94, 158))
    ap.add_argument("out", type=Path)
    ap.add_argument("--fixed", type=Path, required=True)
    a = ap.parse_args()
    p, n = 2147483399, 128
    rng = random.Random(8813 + a.mask)
    x0 = [rng.randrange(2, p) for _ in VARS]
    e0 = rng.randrange(2, p)
    nodes = rng.sample(range(2, p), n)
    axes = [*VARS, "eps"]
    charts = np.tile(x0, (len(axes), n, 1))
    eps = np.full((len(axes), n), e0)
    for i in range(len(VARS)):
        charts[i, :, i] = nodes
    eps[-1] = nodes
    start = time.perf_counter()
    _, _, vals, good, _, _ = vfield.batch(a.mask, charts.reshape(-1, 5), eps.ravel(), p, fixed=a.fixed)
    if not good.all():
        raise ValueError("singular exploratory coordinate-line point")
    probe_seconds = time.perf_counter() - start
    flat = vals.reshape(-1, len(axes) * n)
    weight = np.array([rng.randrange(1, p) for _ in flat], dtype=object)
    mixed = ((weight[:, None] * flat).sum(axis=0) % p).reshape(len(axes), n)
    eps_factors = factors.load_eps(a.mask, a.fixed)
    result = {}
    for i, axis in enumerate(axes):
        fit = ff.ratrec(nodes, mixed[i].tolist(), p, check=8)
        if fit is None:
            raise ValueError(f"incomplete univariate rational reconstruction on axis {axis}")
        num, den = fit
        den = [int(v * pow(den[-1], -1, p) % p) for v in den]
        # Compare the recovered monic denominator against the candidate LCM on the
        # line, up to a constant; independent reconstruction is above this point.
        pred = []
        for x, e in zip(charts[i].tolist(), eps[i].tolist()):
            q = 1
            for poly, k in factors.KIN[a.mask].values():
                q = q * pow(factors.ev(poly, x, p), k, p) % p
            for (u, v), k in eps_factors:
                q = q * pow((u + v * e) % p, k, p) % p
            pred.append(q)
        observed = [ff.pev(den, t, p) for t in nodes]
        if not all(a * pred[0] % p == b * observed[0] % p for a, b in zip(observed, pred)):
            raise ValueError(f"coordinate-line factors differ on {axis}")
        _, irreducibles = gf_factor(list(reversed(den)), p, ZZ)
        result[axis] = {
            "degree_numerator": len(num) - 1,
            "degree_denominator": len(den) - 1,
            "monic_factor_coefficients_ascending_and_multiplicity": [
                [list(map(int, reversed(f))), int(k)] for f, k in irreducibles
            ],
        }
    write_json(
        a.out,
        {
            "prime": p,
            "mask": a.mask,
            "x0": x0,
            "eps0": e0,
            "seed": 8813 + a.mask,
            "points_per_line": n,
            "held_out_per_line": 8,
            "directions": result,
            "probe_seconds": probe_seconds,
            "total_seconds": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
