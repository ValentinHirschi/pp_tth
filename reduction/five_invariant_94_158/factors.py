"""Derived denominator factors of b_{w,r}(eps; s,t13,t14,t23,t24) at h = m_H^2/m_t^2 fixed.

Kinematic candidates came from univariate finite-field factorizations and nullspace fits
(factorfit.py). The regulator factors come from the prior fixed-chart survey. cert.py
checks the resulting products on 11 sampled lines at fixed h.
Exponents here are the LCM (maximum over entries); per-entry exponents are in
cert-MASK.json.  Every factor is a polynomial with integer coefficients.

Variables x = (s, t13, t14, t23, t24); m_t^2 = 1.
"""

from shared import read_json


# name -> (coefficient dict over monomials (es, e13, e14, e23, e24) -> int, LCM exponent)
def _p(terms):
    return {tuple(k): v for k, v in terms}


KIN = {
    94: {
        "s": (_p([((1, 0, 0, 0, 0), 1)]), 3),
        "G3=(1-t14)(1-t24)-s": (
            _p(
                [
                    ((0, 0, 0, 0, 0), 1),
                    ((0, 0, 1, 0, 0), -1),
                    ((0, 0, 0, 0, 1), -1),
                    ((0, 0, 1, 0, 1), 1),
                    ((1, 0, 0, 0, 0), -1),
                ]
            ),
            4,
        ),
        "s+t14+t24-1": (
            _p([((1, 0, 0, 0, 0), 1), ((0, 0, 1, 0, 0), 1), ((0, 0, 0, 0, 1), 1), ((0, 0, 0, 0, 0), -1)]),
            4,
        ),
        "s+t14+t24-2": (
            _p([((1, 0, 0, 0, 0), 1), ((0, 0, 1, 0, 0), 1), ((0, 0, 0, 0, 1), 1), ((0, 0, 0, 0, 0), -2)]),
            1,
        ),
        "lam=(t14+t24-2)^2-4s": (
            _p(
                [
                    ((0, 0, 2, 0, 0), 1),
                    ((0, 0, 0, 0, 2), 1),
                    ((0, 0, 1, 0, 1), 2),
                    ((0, 0, 1, 0, 0), -4),
                    ((0, 0, 0, 0, 1), -4),
                    ((0, 0, 0, 0, 0), 4),
                    ((1, 0, 0, 0, 0), -4),
                ]
            ),
            5,
        ),
        "t24": (_p([((0, 0, 0, 0, 1), 1)]), 5),
        "1-t24": (_p([((0, 0, 0, 0, 0), 1), ((0, 0, 0, 0, 1), -1)]), 4),
        "s+t14-1": (_p([((1, 0, 0, 0, 0), 1), ((0, 0, 1, 0, 0), 1), ((0, 0, 0, 0, 0), -1)]), 7),
        "s+t24-1": (_p([((1, 0, 0, 0, 0), 1), ((0, 0, 0, 0, 1), 1), ((0, 0, 0, 0, 0), -1)]), 7),
        # 2*U4 = (1-t24)(2-t14-t24) - s(2-t24)
        "U4=(1-t24)(2-t14-t24)-s(2-t24)": (
            _p(
                [
                    ((0, 0, 0, 0, 0), 2),
                    ((0, 0, 0, 0, 1), -3),
                    ((0, 0, 0, 0, 2), 1),
                    ((0, 0, 1, 0, 0), -1),
                    ((0, 0, 1, 0, 1), 1),
                    ((1, 0, 0, 0, 0), -2),
                    ((1, 0, 0, 0, 1), 1),
                ]
            ),
            4,
        ),
    },
    158: {
        "s": (_p([((1, 0, 0, 0, 0), 1)]), 2),
        "G3=(1-t13)(1-t23)-s": (
            _p(
                [
                    ((0, 0, 0, 0, 0), 1),
                    ((0, 1, 0, 0, 0), -1),
                    ((0, 0, 0, 1, 0), -1),
                    ((0, 1, 0, 1, 0), 1),
                    ((1, 0, 0, 0, 0), -1),
                ]
            ),
            4,
        ),
        "s+t13+t23-1": (
            _p([((1, 0, 0, 0, 0), 1), ((0, 1, 0, 0, 0), 1), ((0, 0, 0, 1, 0), 1), ((0, 0, 0, 0, 0), -1)]),
            5,
        ),
        "s+t13+t23-2": (
            _p([((1, 0, 0, 0, 0), 1), ((0, 1, 0, 0, 0), 1), ((0, 0, 0, 1, 0), 1), ((0, 0, 0, 0, 0), -2)]),
            2,
        ),
        "lam=(t13+t23-2)^2-4s": (
            _p(
                [
                    ((0, 2, 0, 0, 0), 1),
                    ((0, 0, 0, 2, 0), 1),
                    ((0, 1, 0, 1, 0), 2),
                    ((0, 1, 0, 0, 0), -4),
                    ((0, 0, 0, 1, 0), -4),
                    ((0, 0, 0, 0, 0), 4),
                    ((1, 0, 0, 0, 0), -4),
                ]
            ),
            5,
        ),
        "t13": (_p([((0, 1, 0, 0, 0), 1)]), 5),
        "1-t13": (_p([((0, 0, 0, 0, 0), 1), ((0, 1, 0, 0, 0), -1)]), 3),
        "1-t23": (_p([((0, 0, 0, 0, 0), 1), ((0, 0, 0, 1, 0), -1)]), 7),
        "1-t23-s": (_p([((0, 0, 0, 0, 0), 1), ((0, 0, 0, 1, 0), -1), ((1, 0, 0, 0, 0), -1)]), 4),
    },
}

RATIONAL_VARS = {94: ("s", "t14", "t24"), 158: ("s", "t13", "t23")}
POLY_VARS = {94: ("t13", "t23"), 158: ("t14", "t24")}


def ev(poly, x, p=None):
    """Evaluate integer polynomial at x (ints mod p, Fractions if p is None)."""
    acc = 0
    for (a, b, c, d, e), coef in poly.items():
        t = coef
        for v, k in zip(x, (a, b, c, d, e)):
            if k:
                t = t * (pow(v, k, p) if p else v**k)
        acc += t
    return acc % p if p else acc


def ev_np(poly, X, p):
    """Vectorised evaluation on an (N,5) int64 array mod p (p < 2^31)."""
    import numpy as np

    acc = np.zeros(len(X), dtype=np.int64)
    for mon, coef in poly.items():
        t = np.full(len(X), coef % p, dtype=np.int64)
        for i, k in enumerate(mon):
            for _ in range(k):
                t = t * X[:, i] % p
        acc = (acc + t) % p
    return acc


def load_eps(mask, fixed):
    # Use the two fixed-chart regulator surveys regenerated by the prior release.
    structure = read_json(fixed / f"structure-{mask}-500.json")
    return [(tuple(f), k) for f, k in structure["denominator_factors_a_plus_b_eps_with_max_multiplicity"]]
