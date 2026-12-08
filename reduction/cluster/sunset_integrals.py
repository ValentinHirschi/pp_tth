"""Finite Laurent coefficients of the massless and single-mass sunsets, m_t²=mu²=1."""
from fractions import Fraction

import mpmath as mp


def number(x):
    q = Fraction(x)
    return mp.mpf(q.numerator) / q.denominator


def log1minus(z):
    if z > 1:
        return mp.log(z - 1) - mp.j * mp.pi
    return mp.log1p(-z)


def dilog(z):
    if z > 1:
        return mp.zeta(2) - mp.log(z) * log1minus(z) - mp.polylog(2, 1 - z)
    return mp.polylog(2, z)


def log_moment(n, u):
    """Integral from 0 to 1 of t^n log(1-u*t-i0)."""
    p = n + 1
    if u == 0:
        return mp.mpf(0)
    if u == 1:
        return -mp.harmonic(p) / p
    # The power-series limit avoids cancellation of up to p inverse powers near zero.
    if abs(u) < mp.mpf('0.1'):
        return -mp.nsum(lambda k: u**k / (k * (p + k)), [1, mp.inf])
    return ((1 - u**(-p)) * log1minus(u)
            - sum(u**(k-p) / k for k in range(1, p+1))) / p


def sunset(z, massive):
    """Return scalar J and first vector moment V, in powers epsilon^(-2,-1,0)."""
    if not massive:
        if z == 0:
            return [(0, 0, 0)] * 2
        cut_log = mp.log(abs(z)) - (mp.j * mp.pi if z > 0 else 0)
        scalar = (0, -z / 4, -z / 4 * (mp.mpf(13)/2 - 2*mp.euler - 2*cut_log))
        return scalar, tuple(x / 3 for x in scalar)
    a = 4 - 2 * mp.euler
    b = mp.zeta(2) + 4 + a*a/2
    finite0 = 1 + 3*z/4
    finite1 = -mp.mpf(3)/4 + 5*z/36
    for u in [mp.mpf(1), z]:
        l0, l1, l2 = (log_moment(n, u) for n in range(3))
        finite0 -= 2 * (-dilog(u) - (1+z)*l0 + z*l1)
        finite1 -= 2 * (l0 - (1+z)*l1 + z*l2)
    scalar0 = -1 - z/2
    vector0 = mp.mpf(1)/2 - z/6
    finite_scalar = (finite0 + a*scalar0 + b)/2
    finite_vector = (finite1 + a*vector0)/2
    if z > 1:
        # The discontinuities start at (z-1)^3. Forming them by subtracting
        # separate logarithms loses relative precision just above threshold.
        t = mp.log1p(z-1)
        difference = (-t**3/6 * mp.hyper([1], [2, mp.mpf(5)/2], t*t/4)
                      if t < mp.mpf("0.5") else t-mp.sinh(t))
        finite_scalar = mp.mpc(mp.re(finite_scalar), mp.pi*difference)
        finite_vector = mp.mpc(mp.re(finite_vector), -mp.pi*(z-1)**3/(6*z*z))
    return ((mp.mpf(1)/2, (scalar0+a)/2, finite_scalar),
            (0, vector0/2, finite_vector))
