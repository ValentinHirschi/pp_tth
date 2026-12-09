"""Explicit Dirac matrices in even integer dimension D and external spin sums.

The Euclidean generators come from a Jordan-Wigner tensor product. With
gamma^0 = e_1 and gamma^j = i e_{j+1}, {gamma^mu, gamma^nu} = 2 g^{mu nu} with
g = diag(+,-,...,-). Traces are normalized to Tr 1 = 4 in every D, which is the
CDR convention. All external momenta lie in the first four components.
"""

import math
from functools import cache

from series import ordered_sum


def trace_sum(terms):
    values = list(terms)
    return complex(math.fsum(x.real for x in values), math.fsum(x.imag for x in values))


I2 = ((1, 0), (0, 1))
S1 = ((0, 1), (1, 0))
S2 = ((0, -1j), (1j, 0))
S3 = ((1, 0), (0, -1))


def kron(a, b):
    n, m = len(a), len(b)
    return tuple(
        tuple(a[i // m][j // m] * b[i % m][j % m] for j in range(n * m))
        for i in range(n * m)
    )


def kron_all(ms):
    out = ((1,),)
    for m in ms:
        out = kron(out, m)
    return out


def matmul(a, b):
    n = len(a)
    bt = list(zip(*b))
    return tuple(
        tuple(ordered_sum(a[i][k] * bt[j][k] for k in range(n)) for j in range(n))
        for i in range(n)
    )


def madd(*ms, coeffs=None):
    n = len(ms[0])
    coeffs = coeffs or [1] * len(ms)
    return tuple(
        tuple(ordered_sum(c * m[i][j] for c, m in zip(coeffs, ms)) for j in range(n))
        for i in range(n)
    )


def mscale(c, m):
    return tuple(tuple(c * x for x in row) for row in m)


def identity(n):
    return tuple(tuple(1 if i == j else 0 for j in range(n)) for i in range(n))


def zero(n):
    return tuple(tuple(0 for _ in range(n)) for _ in range(n))


def dagger(m):
    return tuple(
        tuple(complex(m[j][i]).conjugate() for j in range(len(m)))
        for i in range(len(m))
    )


@cache
def gammas(dim):
    if dim % 2 or dim < 4:
        raise ValueError("even dimension >= 4 required")
    half = dim // 2
    euclid = []
    for k in range(half):
        for s in (S1, S2):
            euclid.append(kron_all([S3] * k + [s] + [I2] * (half - k - 1)))
    g = [euclid[0]] + [mscale(1j, e) for e in euclid[1:]]
    return tuple(g)


def metric(mu):
    return 1 if mu == 0 else -1


def slash(p, dim):
    g = gammas(dim)
    n = len(g[0])
    out = zero(n)
    for mu, x in enumerate(p):
        if x:
            out = madd(out, g[mu], coeffs=[1, metric(mu) * x])
    return out


def trace(m):
    n = len(m)
    return trace_sum(m[i][i] for i in range(n)) * 4 / n


def trace_product(a, b):
    """Tr(a b) with the CDR normalization."""
    n = len(a)
    return trace_sum(a[i][k] * b[k][i] for i in range(n) for k in range(n)) * 4 / n


def bar(m, dim):
    """Dirac conjugate gamma^0 m^dagger gamma^0."""
    g0 = gammas(dim)[0]
    return matmul(g0, matmul(dagger(m), g0))


def check_algebra(dim):
    g = gammas(dim)
    n = len(g[0])
    worst = 0.0
    for a in range(dim):
        for b in range(dim):
            ac = madd(matmul(g[a], g[b]), matmul(g[b], g[a]))
            want = 2 * metric(a) if a == b else 0
            for i in range(n):
                for j in range(n):
                    e = want if i == j else 0
                    worst = max(worst, abs(ac[i][j] - e))
    return worst
