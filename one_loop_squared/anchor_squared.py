"""Independent Feynman-parameter anchors for transported positive orders (eps^0, eps^1, eps^2).

Raw measure d^Dk/(i pi^(D/2)), D = 4 - 2 eps, m_t^2 = mu^2 = 1, Feynman +i0 (Delta - i0):
  I_3(eps) = -Gamma(1+eps) int_simplex dx [Delta(x) - i0]^(-1-eps),
  Delta = sum_i x_i m_i^2 - sum_{i<j} x_i x_j p_ij^2.
Pairs are ordered (01, 02, 12) as in the master intervals; p_ij^2 = interval . [1, h, s, t13, t14, t23, t24].

Two families are anchored, both by NumPy-only quadrature that converges to binary64 accuracy:
  * Euclidean triangles (every p_ij^2 < (m_i + m_j)^2): x1 = u t, x2 = u (1 - t), x0 = 1 - u. With a
    massless line put at x0 the corner singularity factors out exactly, Delta = u Q(u, t), and
    u^(-eps) Q^(-1-eps) is integrated with tanh-sinh in u and Gauss-Legendre in t.
  * The timelike all-top triangle (0, 0, s; m_t, m_t, m_t), s > 4: the u integral is exact,
      I_3 = -Gamma(1+eps)/2 int_0^1 dt [(1 - a - i0)^(-eps) - 1] / (eps a),  a = s t (1 - t),
    and the remaining t integral is split at the thresholds a = 1 and done by tanh-sinh. The +i0
    sheet enters only through ln(1 - a - i0) = ln|1 - a| - i pi for a > 1.
The quadrature error is estimated from two step sizes. These anchors share nothing with the
native transport, OneLOop or the elementary tables.
"""
import math
from fractions import Fraction

import numpy as np

EULER = 0.5772156649015329
ZETA2 = math.pi ** 2 / 6
GAMMA1 = (1.0, -EULER, 0.5 * (EULER ** 2 + ZETA2))   # Gamma(1 + eps) through eps^2
ORDERS = (0, 1, 2)


def tanh_sinh(h, tmax=3.4):
    """Nodes on (0, 1) as (x, 1 - x, weight), both offsets computed without cancellation."""
    tau = np.arange(-tmax, tmax + h / 2, h)
    y = 0.5 * math.pi * np.sinh(tau)
    x = 1.0 / (1.0 + np.exp(-2.0 * y))
    xc = 1.0 / (1.0 + np.exp(2.0 * y))
    w = h * 0.5 * math.pi * np.cosh(tau) / (2.0 * np.cosh(y) ** 2)
    keep = (x > 0) & (xc > 0) & (w > 0)
    return x[keep], xc[keep], w[keep]


def gauss(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (t + 1), 0.5 * w


def chart_values(chart):
    """[1, h, s, t13, t14, t23, t24] as exact fractions from the stored binary64 chart."""
    return [Fraction(1), Fraction(chart["h"])] + [Fraction(c) for c in chart["coordinates"]]


def invariants(master, chart):
    inv = chart_values(chart)
    return [float(sum(Fraction(c) * x for c, x in zip(iv, inv))) for iv in master["intervals"]]


def mass2(m):
    return {"zero": 0.0, "top": 1.0}[m]


def classify(master, chart):
    """'euclidean', 'timelike_00s_ttt' or None (not anchored)."""
    if len(master["masses"]) != 3:
        return None
    p = invariants(master, chart)
    m = [math.sqrt(mass2(x)) for x in master["masses"]]
    thresholds = [(m[0] + m[1]) ** 2, (m[0] + m[2]) ** 2, (m[1] + m[2]) ** 2]
    if sum(1 for x in master["masses"] if x == "zero") <= 1 and all(a < b - 1e-6 for a, b in zip(p, thresholds)):
        return "euclidean"
    if master["masses"] == ["top", "top", "top"] and p[0] == 0.0 and p[1] == 0.0 and p[2] > 4.0:
        return "timelike_00s_ttt"
    return None


def _gamma_fold(J):
    return [-sum(GAMMA1[j] * J[k - j] for j in range(k + 1)) for k in ORDERS]


def euclidean_triangle(masses, p, h=1 / 48, nt=48):
    """Coefficients eps^0..2 of a Euclidean triangle; p = (p01, p02, p12)."""
    m = [mass2(x) for x in masses]
    pair = {(0, 1): p[0], (0, 2): p[1], (1, 2): p[2]}
    order = [0, 1, 2]
    if 0.0 in m:
        z = m.index(0.0)
        order = [z] + [i for i in range(3) if i != z]
    mm = [m[i] for i in order]
    pp = lambda i, j: pair[tuple(sorted((order[i], order[j])))]
    u, uc, wu = tanh_sinh(h)
    t, wt = gauss(nt)
    U, T = np.meshgrid(u, t, indexing="ij")
    UC = np.meshgrid(uc, t, indexing="ij")[0]
    W = np.outer(wu, wt)
    if mm[0] == 0.0:
        # Delta = u Q exactly; integrand u * Delta^(-1-eps) = u^(-eps) Q^(-1-eps)
        Q = mm[1] * T + mm[2] * (1 - T) - UC * (T * pp(0, 1) + (1 - T) * pp(0, 2)) - U * T * (1 - T) * pp(1, 2)
        if np.any(Q <= 0):
            raise ValueError("not Euclidean")
        lg = np.log(U) + np.log(Q)
        base = 1.0 / Q
    else:
        x0, x1, x2 = UC, U * T, U * (1 - T)
        D = mm[0] * x0 + mm[1] * x1 + mm[2] * x2 - x0 * x1 * pp(0, 1) - x0 * x2 * pp(0, 2) - x1 * x2 * pp(1, 2)
        if np.any(D <= 0):
            raise ValueError("not Euclidean")
        lg = np.log(D)
        base = U / D
    J = [float(np.sum(W * base * (-lg) ** k / math.factorial(k))) for k in ORDERS]
    return [complex(c) for c in _gamma_fold(J)]


def timelike_00s_ttt(s, h=1 / 48):
    """Coefficients eps^0..2 of the (0, 0, s; m_t, m_t, m_t) triangle above threshold."""
    tm = 0.5 * (1 - math.sqrt(1 - 4 / s))
    tp = 1 - tm
    x, xc, w = tanh_sinh(h)
    J = [0j, 0j, 0j]
    # [0, tm]: a < 1, 1 - a = s (tm - t)(tp - t) > 0; [tm, 1/2]: a > 1, 1 - a = -s (t - tm)(tp - t)
    for lo, hi, above in ((0.0, tm, False), (tm, 0.5, True)):
        L = hi - lo
        tt = lo + L * x
        d_lo, d_hi = L * x, L * xc            # distances to the segment ends, no cancellation
        a = s * tt * (1 - tt)
        if above:
            ell = np.log(s * d_lo * (tp - tt)) - 1j * math.pi
        else:
            prod = s * d_hi * (tp - tt)
            with np.errstate(divide="ignore", invalid="ignore"):
                ell = np.where(a < 0.5, np.log1p(-np.minimum(a, 0.5)), np.log(np.maximum(prod, 1e-300))).astype(complex)
        for k in ORDERS:
            # coefficient of eps^k of [(1-a)^(-eps) - 1]/(eps a) is (-ell)^(k+1) / ((k+1)! a)
            f = (-ell) ** (k + 1) / (math.factorial(k + 1) * a)
            J[k] += 2 * L * np.sum(w * f)      # symmetric in t <-> 1 - t
    J = [0.5 * j for j in J]
    return _gamma_fold(J)


def anchor(master, chart, kind, fine=True):
    p = invariants(master, chart)
    h = 1 / 96 if fine else 1 / 48
    if kind == "euclidean":
        return euclidean_triangle(master["masses"], p, h=h, nt=64 if fine else 48)
    return timelike_00s_ttt(p[2], h=h)


def anchors_for(solution):
    """[(column, kind, [eps^0, eps^1, eps^2] coarse, fine)] for every anchorable column."""
    out = []
    for j, m in enumerate(solution["masters"]):
        kind = classify(m, solution["point"])
        if kind:
            out.append((j, kind, anchor(m, solution["point"], kind, False), anchor(m, solution["point"], kind, True)))
    return out
