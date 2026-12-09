"""Numerical evaluation of the closed-top atoms

    G[N|a,b|n|p] = Gamma(eps) * int_simplex prod_i x_i^{n_i} ((M - x_a x_b s - i0)/mu^2)^{-eps} (M - x_a x_b s - i0)^p

as truncated Laurent series in eps (mu^{2eps} included).  The simplex integral is reduced exactly to one
variable: u = x_a x_b = (1 - v^2)/4, with
    N = 2: int_0^1 dx x^i (1-x)^j f(x(1-x)) = int_0^1 dv/2 [x+^i x-^j + x-^i x+^j] f,   x+- = (1 +- v)/2
    N = 3: (1-x_a-x_b)^{n_c} expanded; int_{x_a+x_b<=1} x_a^I x_b^J f(x_a x_b)
           = int_0^1 dv (v/2) u^J h_{I-J}(v) f,  h_k = (x+^k - x-^k)/k,  h_0 = log(x+/x-).
Delta(v) = M - s u = s (v^2 - beta^2)/4.  The Feynman -i0 is implemented by the contour
v = t - i lam t (1 - t), on which Im Delta < 0 strictly inside (0,1); endpoints are fixed.
Quadrature: double-exponential (tanh-sinh) in mpmath, all log powers from one set of nodes.
"""
from functools import lru_cache

import mpmath as mp

mp.mp.dps = 34
KMAX = 8          # log powers 0..KMAX-1 -> G known through eps^{KMAX-2}
LAM = mp.mpf("0.5")
H_STEP = mp.mpf(1) / 64
X_MAX = mp.mpf("3.6")


def _nodes(step=H_STEP):
    out = []
    n = int(X_MAX / step)
    for i in range(-n, n + 1):
        x = i * step
        sh = mp.pi / 2 * mp.sinh(x)
        t = (1 + mp.tanh(sh)) / 2
        w = step * mp.pi / 4 * mp.cosh(x) / mp.cosh(sh) ** 2
        if 0 < t < 1:
            out.append((t, w))
    return out


NODES = _nodes()


def logm(z):
    """log(z - i0) for z on or below the real axis."""
    if mp.im(z) >= 0 and mp.re(z) < 0:
        return mp.log(-z) - 1j * mp.pi
    return mp.log(z)


def multinomial(n, ks):
    r = mp.factorial(n)
    for k in ks:
        r /= mp.factorial(k)
    return r


def weight_terms(N, a, b, n):
    """W(v) as a list of (coefficient, kind, args): kind 'b2' (i,j) for N=2, 'r3' (I,J) for N=3."""
    if N == 2:
        return [(mp.mpf(1), "b2", (n[a], n[b]))]
    c = [i for i in range(3) if i not in (a, b)][0]
    na, nb, nc = n[a], n[b], n[c]
    out = []
    for i in range(nc + 1):
        for j in range(nc + 1 - i):
            l = nc - i - j
            out.append((multinomial(nc, (i, j, l)) * (-1) ** (i + j), "r3", (na + i, nb + j)))
    return out


def basis_value(kind, args, v):
    xp, xm = (1 + v) / 2, (1 - v) / 2
    if kind == "b2":
        i, j = args
        return (xp**i * xm**j + xm**i * xp**j) / 2
    I, J = args
    k = I - J
    u = (1 - v * v) / 4
    h = mp.log(xp / xm) if k == 0 else (xp**k - xm**k) / k
    return v / 2 * u**J * h


class AtomEvaluator:
    def __init__(self, s, M, mu2, lam=LAM, conj_i0=False, nodes=None):
        self.s, self.M, self.mu2 = mp.mpf(s), mp.mpf(M), mp.mpf(mu2)
        self.lam = mp.mpf(lam)
        self.conj = conj_i0
        self.cache = {}
        # nodes on the contour with Delta, log(Delta/mu2) and the Jacobian
        self.pts = []
        for t, w in (NODES if nodes is None else nodes):
            z = t - 1j * self.lam * t * (1 - t)
            dz = 1 - 1j * self.lam * (1 - 2 * t)
            if self.conj:
                z, dz = mp.conj(z), mp.conj(dz)
            delta = self.M - self.s * (1 - z * z) / 4
            L = (mp.conj(logm(mp.conj(delta))) if self.conj else logm(delta)) - mp.log(self.mu2)
            self.pts.append((z, w * dz, delta, L))

    def basis_integrals(self, kind, args, p):
        key = (kind, args, p)
        if key not in self.cache:
            acc = [mp.mpc(0)] * KMAX
            for z, w, delta, L in self.pts:
                f = w * basis_value(kind, args, z) * delta**p
                lk = mp.mpc(1)
                for k in range(KMAX):
                    acc[k] += f * lk
                    lk *= L
            self.cache[key] = acc
        return self.cache[key]

    def simplex_logs(self, N, a, b, n, p):
        """[int_simplex x^n Delta^p log^k(Delta/mu^2)  for k < KMAX]"""
        tot = [mp.mpc(0)] * KMAX
        for c, kind, args in weight_terms(N, a, b, n):
            bi = self.basis_integrals(kind, args, p)
            for k in range(KMAX):
                tot[k] += c * bi[k]
        return tot

    @lru_cache(maxsize=None)
    def atom_series(self, name, gamma_e=False):
        """{order: mpc} of G (Gamma(eps) included; optional e^{gamma_E eps})."""
        Ns, ab, ns, ps = name.split("|")
        N = int(Ns[1:])
        a, b = map(int, ab.split(","))
        n = tuple(map(int, ns.split(",")))
        p = int(ps)
        I = self.simplex_logs(N, a, b, n, p)
        ser = [(-1) ** k * I[k] / mp.factorial(k) for k in range(KMAX)]  # sum_k eps^k ...
        g = mp.taylor(lambda e: mp.gamma(1 + e) * (mp.exp(mp.euler * e) if gamma_e else 1), 0, KMAX)
        out = {}
        for i in range(KMAX):
            for j in range(KMAX - i):
                out[i + j - 1] = out.get(i + j - 1, 0) + g[i] * ser[j]  # Gamma(eps) = Gamma(1+eps)/eps
        return out
