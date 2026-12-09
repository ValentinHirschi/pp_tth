"""Check polynomiality in h for all word/row entries on a separate 60-point line."""

import argparse
import json
import random
import time
from pathlib import Path

import numpy as np

import ff
import vfield
from cert import horner_np, newton_np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mask", type=int, choices=(94, 158))
    ap.add_argument("out", type=Path)
    ap.add_argument("--fixed", type=Path, required=True)
    a = ap.parse_args()
    prime, n = 2147483399, 60
    rng = random.Random(77 + a.mask)
    x0 = [rng.randrange(2, prime) for _ in range(5)]
    e0 = rng.randrange(2, prime)
    hs = [rng.randrange(2, prime) for _ in range(n)]
    start = time.perf_counter()
    rows, wl, vals, good, _, _ = vfield.batch(
        a.mask, np.tile(x0, (n, 1)), np.full(n, e0), prime, fixed=a.fixed, Hs=np.array(hs)
    )
    if not good.all():
        raise ValueError("non-generic point on the h line")
    seconds = time.perf_counter() - start
    flat = vals.reshape(-1, n)
    nz = flat.any(axis=1)
    c = np.array([rng.randrange(1, prime) for _ in flat], dtype=object)
    comb = [int(v) for v in ((c[:, None] * flat.astype(object)).sum(axis=0) % prime)]
    num, den = ff.ratrec(hs, comb, prime, check=6)
    coeffs = newton_np(hs[:-6], flat[:, :-6], prime)
    if len(den) != 1 or not all(
        np.array_equal(horner_np(coeffs, hs[j], prime), flat[:, j]) for j in range(n - 6, n)
    ):
        raise ValueError("h polynomial or held-out values differ")
    degrees = [int(np.flatnonzero(r)[-1]) for r in coeffs[nz]]
    keys = [(list(w), r) for w in wl for r in rows]
    doc = {
        "mask": a.mask,
        "prime": prime,
        "points": n,
        "probe_seconds": seconds,
        "lcm_den_degree_in_h": len(den) - 1,
        "lcm_num_degree_in_h": len(num) - 1,
        "entries_nonzero": len(degrees),
        "entries_polynomial_in_h": len(degrees),
        "max_h_degree": max(degrees),
        "h_degree_histogram": {str(k): degrees.count(k) for k in sorted(set(degrees))},
        "entries_h_degree": [
            [w, r, d] for (w, r), d in zip((k for k, keep in zip(keys, nz) if keep), degrees, strict=True)
        ],
    }
    a.out.write_text(json.dumps(doc) + "\n")


if __name__ == "__main__":
    main()
