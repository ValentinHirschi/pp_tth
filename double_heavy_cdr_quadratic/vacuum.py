"""Massive one-loop vacuum polarization per heavy flavour, new tanh-sinh evaluation.

P(q^2) = -c exp(eps gamma_E) Gamma(1+eps)/eps * 6 int_0^1 dx x(1-x) [(m^2 - x(1-x) q^2 - i0)/mu^2]^(-eps)

with c = (4/3) T_F/(16 pi^2). The Lorentz numerator is exact in D for a
fermion loop, so P carries no further epsilon dependence. P(0) = -z_h exactly.
Above threshold Delta = r m^2 (x-x_-)(x-x_+) is evaluated from endpoint
distances supplied by the quadrature, so the logarithmic end singularities at
the cut lose no digits. The imaginary sign follows Delta - i0.
"""

import cmath
import math

from series import gamma_factor, mul

TF = 0.5
C_HEAVY = (4 / 3) * TF / (16 * math.pi**2)


def tanh_sinh(level, tmax=4.0):
    """Nodes on (0,1): (x, 1-x, weight) with both distances accurate."""
    h = 2.0**-level
    out = []
    k = -int(tmax / h)
    while k * h <= tmax:
        t = k * h
        # Evaluate sinh/cosh from the same expm1 primitive on every supported
        # CPython. Native libm hyperbolic functions differ by ulps across builds.
        em, ep = math.expm1(-t), math.expm1(t)
        sinh_t, cosh_t = 0.5 * (ep - em), 1.0 + 0.5 * (ep + em)
        u = 0.5 * math.pi * sinh_t
        # x = (1+tanh u)/2 = 1/(1+e^{-2u}); 1-x = 1/(1+e^{2u})
        if u > 0:
            e = math.exp(-2 * u)
            x, y = 1 / (1 + e), e / (1 + e)
        else:
            e = math.exp(2 * u)
            x, y = e / (1 + e), 1 / (1 + e)
        w = h * 0.5 * math.pi * cosh_t * x * y * 2
        if w > 1e-300 and x > 0 and y > 0:
            out.append((x, y, w))
        k += 1
    return out


def log_moments(r, level=7, order=3):
    """J_k = 6 int x(1-x) [ln(Delta/m^2)]^k for k=0..order, Delta-i0 sheet."""
    nodes = tanh_sinh(level)
    J = [0j] * (order + 1)

    def acc(x, w, logd):
        f = 6 * x * (1 - x) * w
        v = 1.0 + 0j
        for k in range(order + 1):
            J[k] += f * v
            v *= logd

    if r > 4:
        root = math.sqrt(1 - 4 / r)
        xm = (1 - root) / 2
        xp = (1 + root) / 2
        gap = xp - xm
        # [0, x_-]: x = xm*a, distance to x_- is xm*b. Delta > 0.
        for a, b, w in nodes:
            x = xm * a
            dm = xm * b  # x_- - x
            d = r * dm * (gap + dm)
            acc(x, 2 * xm * w, complex(math.log(d), 0.0))
        # [x_-, 1/2]: Delta < 0, ln|Delta| - i pi.
        half = 0.5 - xm
        for a, b, w in nodes:
            x = xm + half * a
            dm = half * a  # x - x_-
            d = r * dm * (gap - dm)
            acc(x, 2 * half * w, complex(math.log(d), -math.pi))
    elif r <= 0 or r < 4:
        for a, b, w in nodes:
            x = 0.5 * a
            acc(x, 2 * 0.5 * w, complex(math.log1p(-r * x * (1 - x)), 0.0))
    else:
        raise ValueError("threshold point r=4 excluded")
    return J


def polarization(q2, m2, mu2, level=7, order=2):
    """Laurent coefficients of P at eps^-1..eps^order."""
    J = log_moments(q2 / m2, level, order + 1)
    # 6 int x(1-x) e^{-eps ln Delta} = sum_k (-eps)^k J_k / k!
    inner = {k: (-1) ** k * J[k] / math.factorial(k) for k in range(order + 2)}
    g = gamma_factor(math.log(mu2 / m2), order + 1)
    prod = mul(g, inner, 0, order + 1)
    coefficients = {k - 1: -C_HEAVY * v for k, v in prod.items()}
    # J0 is a real normalization integral. The cut starts at the finite term.
    coefficients[-1] = complex(coefficients[-1].real, 0.0)
    return coefficients


def z_heavy(m2, mu2, order=2):
    g = gamma_factor(math.log(mu2 / m2), order + 1)
    return {k - 1: C_HEAVY * g[k] for k in range(order + 2)}


def analytic_J1(r):
    """Closed form of J_1 for r<0 or r>4, independent of the quadrature."""
    beta = cmath.sqrt(1 - 4 / r)
    if r > 4:
        lg = cmath.log((1 + beta) / (1 - beta)) - 1j * math.pi
    else:
        lg = cmath.log((beta + 1) / (beta - 1))
    return -5 / 3 - 4 / r + (1 + 2 / r) * beta * lg
