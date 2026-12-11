"""Route C (new code for this review): one-loop triangle with a dressed massless line (index 0, power nu0 = n0 + eps),
a massless undressed line (shift s_u, s_u^2 = 0) and a massive top line (shift s_t, mass m), any tensor numerator
given as WP3/public reduce_loop tables N_r(w) (w over the lines in the order [top, undressed]).

    I = sum_r (-1/2)^r Gamma(nu-r-D/2)/Gamma(nu0) int dx delta(1-sum x) x0^{nu0-1} F^{D/2-nu+r} N_r(x),   U = 1
    F = x_t [ x_t m^2 + 2 A_0t x0 + 2 A_ut x_u ] (exact: A_00 = A_uu = A_0u = 0)

Parametrisation x_t = t, x0 = (1-t) y, x_u = (1-t)(1-y), Jacobian (1-t);  g(y) = 2 A_0t y + 2 A_ut (1-y),
zeta(y) = g(y)/m^2 (linear).  The collinear variable t is integrated in closed form (Euler):
    int_0^1 t^{alpha-1} (1-t)^{beta-1} [t m^2 + (1-t) g]^a dt = m^{2a} B(beta, alpha) 2F1(-a, beta; alpha+beta; 1-zeta)
alpha = a + i + 1, beta = nu0 + j + 1, a = D/2 - nu + r, for the numerator monomial w_t^i w_u^j
(w_t = t, w_u = (1-t)(1-y)); the collinear poles come out of B(beta, alpha) by analytic continuation in alpha.
The remaining y-integral of y^{nu0-1} (1-y)^j 2F1(..; 1 - zeta(y)) with the Feynman prescription zeta - i0:
  * soft endpoint y0 (zeta(y0) = 0 exactly, on-shell adjacent top): on [y0, y0 +- delta] (|zeta| <= 1/2) the
    connection formula z -> 1 - z splits 2F1 into G1 2F1(..; zeta) + G2 (zeta - i0)^p 2F1(..; zeta),
    p = C - A - B; both series and the endpoint powers are integrated term by term exactly;
  * the rest by a tanh-sinh rule in s, on the contour y(s) = ya + (yb - ya) s - i sigma kappa (yb - ya) s (1 - s),
    sigma = sign(zeta1 - zeta0) so that Im zeta <= 0 (used only when zeta < 0 somewhere on the piece).
Values are returned per eps (complex); Laurent coefficients by a discrete Cauchy circle (done by the caller).
"""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 24


def ts_rule(level, tmax=3.3):
    """tanh-sinh nodes/weights on (0, 1): step h = 2^-level"""
    h = 2.0 ** (-level)
    ks = np.arange(-int(tmax / h), int(tmax / h) + 1)
    out = []
    for k in ks:
        x = k * h
        u = math.pi / 2 * math.sinh(x)
        s = 0.5 * (1 + math.tanh(u))
        w = 0.5 * h * math.pi / 2 * math.cosh(x) / math.cosh(u) ** 2
        if s <= 0 or s >= 1 or w < 1e-300:
            continue
        # keep 1 - s accurately
        sm = 0.5 * (1 - math.tanh(u)) if u < 0 else 1.0 / (math.exp(2 * u) + 1)
        out.append((s, sm, w))
    return out


def poch_series(a, b, c, n):
    """coefficients (a)_k (b)_k / ((c)_k k!) , k < n"""
    out = [mp.mpc(1)]
    for k in range(1, n):
        out.append(out[-1] * (a + k - 1) * (b + k - 1) / ((c + k - 1) * k))
    return out


def binom_series(e, n):
    """(1 - u)^e = sum c_k u^k"""
    out = [mp.mpc(1)]
    for k in range(1, n):
        out.append(out[-1] * (-(e - k + 1)) / k)
    return out


def series_mul(a, b, n):
    out = [mp.mpc(0)] * n
    for i, x in enumerate(a[:n]):
        if x == 0:
            continue
        for j, y in enumerate(b[:n - i]):
            out[i + j] += x * y
    return out


class Triangle:
    def __init__(self, A, m2):
        """A: 3x3 matrix (WP3 integA.A_matrix) over lines [dressed, top, undressed]."""
        assert A[0, 0] == 0 and A[2, 2] == 0 and A[0, 2] == 0, A
        assert abs(A[1, 1] - m2) < 1e-9 * m2
        self.m2 = m2
        self.z0 = 2 * A[1, 2] / m2          # zeta(y = 0): x0 = 0 (undressed end)
        self.z1 = 2 * A[0, 1] / m2          # zeta(y = 1)
        self.soft = [y for y, z in ((0, self.z0), (1, self.z1)) if z == 0]
        assert len(self.soft) <= 1

    def zeta(self, y):
        return self.z0 + (self.z1 - self.z0) * y


def y_integral(tri, nu0, j, A, B, Cc, level, kappa, nser=80):
    """int_0^1 y^{nu0-1} (1-y)^j 2F1(A, B; Cc; 1 - zeta(y) [zeta - i0]) dy  (mp numbers in, mp out)"""
    z0, z1 = tri.z0, tri.z1
    dz = z1 - z0
    sigma = 1.0 if dz >= 0 else -1.0
    total = mp.mpc(0)
    pieces = []
    if tri.soft:
        y0 = tri.soft[0]
        zp = z1 if y0 == 0 else z0             # zeta = zp * u, u = distance from y0
        delta = min(0.5, 0.5 / abs(zp))
        p = Cc - A - B
        G1 = mp.gamma(Cc) * mp.gamma(p) * mp.rgamma(Cc - A) * mp.rgamma(Cc - B)
        G2 = mp.gamma(Cc) * mp.gamma(-p) * mp.rgamma(A) * mp.rgamma(B)
        a_n = poch_series(A, B, 1 - p, nser)
        b_n = poch_series(Cc - A, Cc - B, 1 + p, nser)
        zpow = [mp.mpf(zp) ** k for k in range(nser)]
        s1 = [a_n[k] * zpow[k] for k in range(nser)]
        s2 = [b_n[k] * zpow[k] for k in range(nser)]
        phase = mp.exp(-1j * mp.pi * p) if zp < 0 else mp.mpc(1)
        zpp = mp.power(abs(zp), p) * phase
        if y0 == 0:
            # y^{nu0-1} (1-y)^j ; (1-y)^j polynomial
            poly = [mp.mpc(math.comb(j, l) * (-1) ** l) for l in range(j + 1)]
            c1 = series_mul(poly, s1, nser); c2 = series_mul(poly, s2, nser)
            base = nu0 - 1
        else:
            # u = 1 - y: (1-u)^{nu0-1} u^j
            bs = binom_series(nu0 - 1, nser)
            c1 = series_mul(bs, s1, nser); c2 = series_mul(bs, s2, nser)
            base = j
        d = mp.mpf(delta)
        acc = mp.mpc(0)
        for k in range(nser):
            e1 = base + k + 1
            acc += G1 * c1[k] * mp.power(d, e1) / e1
            e2 = base + p + k + 1
            acc += G2 * zpp * c2[k] * mp.power(d, e2) / e2
        total += acc
        pieces.append((delta, 1.0) if y0 == 0 else (0.0, 1.0 - delta))
    else:
        pieces.append((0.0, 1.0))
    for (ya, yb) in pieces:
        za, zb = tri.zeta(ya), tri.zeta(yb)
        deform = (min(za, zb) < 0) and kappa > 0
        L = yb - ya
        acc = mp.mpc(0)
        for (s, sm, w) in RULES[level]:
            # y and 1 - y accurately; contour y(s) = ya + L s - i sigma kappa L s (1 - s)
            y = ya + L * s
            omy = (1 - yb) + L * sm
            if deform:
                im = -sigma * kappa * L * s * sm
                jac = mp.mpc(L, -sigma * kappa * L * (1 - 2 * s))
            else:
                im = 0.0
                jac = mp.mpf(L)
            yc = mp.mpc(y, im)
            omc = mp.mpc(omy, -im)
            zeta = tri.z0 + (tri.z1 - tri.z0) * yc
            f = mp.power(yc, nu0 - 1) * (omc ** j) * mp.hyp2f1(A, B, Cc, 1 - zeta)
            acc += w * jac * f
        total += acc
    return total


RULES = {L: ts_rule(L) for L in (4, 5, 6, 7)}


def integrate(tri, tables, n0, eps_list, level=5, kappa=0.5):
    """tables: {name: {r: {(i, j): arr(D-poly)}}} -> {name: np.array over eps}"""
    res = {name: np.zeros(len(eps_list), complex) for name in tables}
    m2 = mp.mpf(tri.m2)
    for ke, e in enumerate(eps_list):
        e = mp.mpc(e)
        D = 4 - 2 * e
        nu0 = n0 + e
        nu = nu0 + 2
        cache = {}
        for name, tab in tables.items():
            acc = mp.mpc(0)
            for r, d in tab.items():
                a = D / 2 - nu + r
                pre = (mp.mpf(-0.5) ** r) * mp.gamma(nu - r - D / 2) / mp.gamma(nu0)
                for (i, j), arr in d.items():
                    cD = sum(mp.mpc(complex(c)) * D ** k for k, c in enumerate(arr))
                    if cD == 0:
                        continue
                    key = (r, i, j)
                    if key not in cache:
                        alpha = a + i + 1
                        beta = nu0 + j + 1
                        Y = y_integral(tri, nu0, j, -a, beta, alpha + beta, level, kappa)
                        cache[key] = mp.power(m2, a) * mp.beta(beta, alpha) * Y
                    acc += pre * cD * cache[key]
            res[name][ke] = complex(acc)
    return res
