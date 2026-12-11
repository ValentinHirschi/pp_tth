"""Randomised rank-1 Korobov lattice QMC driver (reviewer code)."""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import model as Mo  # noqa: E402
import secdec as SD  # noqa: E402

ORDS = list(range(SD.ORD_MIN, SD.ORD_MAX + 1))


def is_prime(n):
    if n < 2:
        return False
    for p in range(2, int(n ** 0.5) + 1):
        if n % p == 0:
            return False
    return True


def korobov_vector(n, N, ncand=60, seed=7):
    """search a in Korobov form (1, a, a^2, ...) mod N minimising P_2 (B_2 based) on a random candidate set."""
    if n == 1:
        return np.array([1])
    rng = np.random.default_rng(seed + 1000 * n + N)
    k = np.arange(N, dtype=np.int64)
    best = None
    for a in rng.integers(2, N - 1, size=ncand):
        z = [1]
        for _ in range(n - 1):
            z.append((z[-1] * int(a)) % N)
        prod = np.ones(N)
        for zj in z:
            x = (k * zj % N) / N
            prod *= 1 + 2 * math.pi ** 2 * (x * x - x + 1.0 / 6)
        P2 = prod.mean() - 1
        if best is None or P2 < best[0]:
            best = (P2, z)
    return np.array(best[1], dtype=np.int64)


def next_prime(N):
    while not is_prime(N):
        N += 1
    return N


_BS = {}


def b_series(nterms=8):
    """b'(eps) = -8 Gamma(eps) Gamma(2-eps)^2 / (16 pi^2 Gamma(4-2eps)), orders -1.."""
    if nterms not in _BS:
        _BS[nterms] = _b_series(nterms)
    return _BS[nterms]


def _b_series(nterms=8):
    f = lambda e: -8 * mp.gamma(e) * mp.gamma(2 - e) ** 2 / (16 * mp.pi ** 2 * mp.gamma(4 - 2 * e))
    c = SD.laurent(f, 1, nterms)
    return {k - 1: v for k, v in enumerate(c)}


def b_readme_series(nterms=8):
    def f(e):
        D = 4 - 2 * e
        c = -2 * (D - 2) / (D - 1)
        G = mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
        return c * G / (16 * mp.pi ** 2)
    c = SD.laurent(f, 1, nterms)
    return {k - 1: v for k, v in enumerate(c)}


def smul(a, b, lo=-6, hi=4):
    out = {}
    for i, x in a.items():
        for k, y in b.items():
            o = i + k
            if lo <= o <= hi:
                out[o] = out.get(o, 0) + x * y
    return out
