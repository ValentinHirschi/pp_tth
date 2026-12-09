"""Massless scalar bubble, spin-colour ordered Born and exact D substitution."""
from fractions import Fraction
import mpmath as mp
import kin

NMAX=8
ORDERS=range(-6,3)

def binom(n, k):
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r

def to_eps(pD):
    """Polynomial in D -> polynomial in eps with D = 4 - 2 eps (list of Fractions)."""
    deg = max(pD) if pD else 0
    out = [Fraction(0)] * (deg + 1)
    for d, c in pD.items():
        for k in range(d + 1):
            out[k] += c * binom(d, k) * 4 ** (d - k) * (-2) ** k
    return out

def i2_series(s, mu2, normalised):
    """I2(s) mu^{2 eps} [x e^{gamma_E eps}] as {order: mpc}, from the exact Gamma functions."""
    g = mp.taylor(lambda e: mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e), 0, NMAX + 2)
    L = mp.log(mp.mpf(s) / mp.mpf(mu2)) - 1j * mp.pi  # (-s - i0)^{-eps} mu^{2eps} = exp(-eps L)
    if normalised:
        L -= mp.euler
    ex = [(-L) ** k / mp.factorial(k) for k in range(NMAX + 3)]
    ser = {}
    for i in range(NMAX + 2):
        for j in range(NMAX + 2 - i):
            ser[i + j - 1] = ser.get(i + j - 1, 0) + g[i] * ex[j]
    return {k: v for k, v in ser.items() if k <= max(ORDERS) + 2}

def born_ordered(point, st):
    """Born amplitude in the ordered colour basis (T^aT^b, T^bT^a, delta)."""
    b = [mp.mpc(0)] * 3
    for name, col, amp in kin.born(point, st):
        if name == "s":
            b[0] += -1j * amp
            b[1] += 1j * amp
        elif col is kin.TT_AB:
            b[0] += amp
        else:
            b[1] += amp
    return b
