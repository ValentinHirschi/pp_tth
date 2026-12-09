"""(Ported unchanged in its physics from the producer's route2.py; run as  python -B route2.py OUT.json.)
Route 2 (independent of algebra.py / graphs.py / ibp.py): sewing of the analytic light-quark vacuum
polarisation into the one-loop g g g incoming vertex, hand-written from the diagram, with
  * Dirac algebra from explicit Clifford matrices in d = 4,6,8,10,12 (numpy), fitted to a polynomial in
    (l^2, l.p1, l.p2) and interpolated in d  -> exact rationals,
  * one-loop integrals with propagator powers 1+eps (and 2+eps) from the closed Feynman-parameter
    formula (no IBP),
  * colour by hand: T^c T^b f^{bca} = -(i/2) C_A T^a, bubble Tr = T_F.

Diagram (hand derivation): internal quark momentum l from the q vertex to the qbar vertex,
gluon g1 = p1 - l (q side, colour b, index rho), g2 = l + p2 (qbar side, colour c, index nu), both into the
g g g vertex; g* leaves with q = p1 + p2 (incoming -q, colour a, index mu).
  Lambda^mu = int_l  vbar(p2) (i gamma^nu T^c) (i lslash / l^2) (i gamma^rho T^b) u(p1)
              * P1_{rho rho'} * P2_{nu nu'} * f^{bca} V^{rho' nu' mu}(g1, g2, -q)
  V^{abc}(k,p,r) = g^{ab}(k-p)^c + g^{bc}(p-r)^a + g^{ca}(r-k)^b
  bare gluon:    P = -i g / k^2
  dressed gluon: P = -i (g - k k / k^2) / k^2 * Pi(k^2),  Pi(k^2) = -T_F 2(D-2)/(D-1) r_G/(eps(1-2eps)) (-k^2)^-eps m
c = Pr[Lambda] / Pr[i gamma^mu],  Pr[X] = Tr[p2slash X^mu p1slash gamma_mu].
"""
from fractions import Fraction as Fr
import itertools
import json
import sys
import time

import numpy as np
import mpmath as mp

# ------------------------------------------------------------------ explicit Clifford algebra
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


def euclid_gammas(n):
    """2n Hermitian anticommuting matrices of size 2^n (Jordan-Wigner)"""
    out = []
    for j in range(n):
        pre = [SZ] * j
        post = [I2] * (n - j - 1)
        out.append(kron(*(pre + [SX] + post)))
        out.append(kron(*(pre + [SY] + post)))
    return out


def minkowski_gammas(d):
    e = euclid_gammas(d // 2)
    g = [e[0]] + [1j * x for x in e[1:d]]  # g0^2 = 1, gi^2 = -1
    return g


class Cl:
    def __init__(self, d):
        self.d = d
        self.g = minkowski_gammas(d)
        self.eta = np.diag([1.0] + [-1.0] * (d - 1))
        self.n = self.g[0].shape[0]
        for a in range(d):
            for b in range(d):
                ac = self.g[a] @ self.g[b] + self.g[b] @ self.g[a]
                assert np.allclose(ac, 2 * self.eta[a, b] * np.eye(self.n))

    def sl(self, p):
        return sum(self.eta[m, m] * p[m] * self.g[m] for m in range(self.d))

    def tr(self, M):
        return np.trace(M) * 4 / self.n  # Tr 1 = 4

    def trace_table(self, l, p1, p2):
        key = (id(p1), id(p2))
        if getattr(self, "_key", None) != key:
            p2s, p1s = self.sl(p2), self.sl(p1)
            self._X = np.array([p2s @ self.g[n] for n in range(self.d)])
            self._Y = np.array([[self.g[r] @ p1s @ (self.eta[m, m] * self.g[m]) for m in range(self.d)]
                                for r in range(self.d)])
            self._key = key
        XL = self._X @ self.sl(l)
        return np.einsum("nij,rmji->nrm", XL, self._Y) * 4 / self.n

    def dot(self, a, b):
        return a @ self.eta @ b


def numerator_tensors(cl, l, p1, p2, dressed):
    """Return (N_g, N_kk): projected numerators for the g part and the -k k/k^2 part (k = dressed momentum,
    the 1/k^2 of the projector is NOT included).  Bare propagators' -i and the dressed -i*Pi are stripped
    (handled in the prefactor); metric factors from propagators are applied here."""
    d = cl.d
    q = p1 + p2
    g1, g2 = p1 - l, l + p2
    eta = cl.eta
    # V^{rho' nu' mu}(g1, g2, -q) as array [rho', nu', mu] (upper indices)
    k, p, r = g1, g2, -q
    V = (np.einsum("ab,c->abc", np.linalg.inv(eta), k - p) + np.einsum("bc,a->abc", np.linalg.inv(eta), p - r)
         + np.einsum("ca,b->abc", np.linalg.inv(eta), r - k))
    # propagator numerators with lower indices: P_{rho rho'}:  g  or  k_rho k_rho'
    dk = g1 if dressed == 1 else g2
    lower = lambda v: eta @ v
    Pg = eta  # g_{ab}
    Pkk = np.outer(lower(dk), lower(dk))
    out = []
    for part in ("g", "kk"):
        P1 = Pkk if (dressed == 1 and part == "kk") else Pg
        P2 = Pkk if (dressed == 2 and part == "kk") else Pg
        # T^{rho nu mu} = P1_{rho rho'} P2_{nu nu'} V^{rho' nu' mu}  (lower rho, nu; upper mu)
        Tt = np.einsum("ar,bn,rnm->abm", P1, P2, V)
        # t[nu, rho, m] = Tr(p2s gamma^nu lslash gamma^rho p1s gamma_m)
        t = cl.trace_table(l, p1, p2)
        tot = np.einsum("rnm,nrm->", Tt, t)
        out.append(tot)
    return out


MONOS = [(a, b, c) for a in range(3) for b in range(5) for c in range(5) if 2 * a + b + c <= 4]


def fit_numerators(d, dressed, rng):
    cl = Cl(d)
    p1 = np.zeros(d)
    p2 = np.zeros(d)
    p1[0], p1[3] = 0.5, 0.5
    p2[0], p2[3] = 0.5, -0.5
    rows, yg, ykk = [], [], []
    for _ in range(3 * len(MONOS)):
        l = rng.normal(size=d)
        x, y, z = cl.dot(l, l), cl.dot(l, p1), cl.dot(l, p2)
        rows.append([x ** a * y ** b * z ** c for a, b, c in MONOS])
        ng, nk = numerator_tensors(cl, l, p1, p2, dressed)
        yg.append(ng)
        ykk.append(nk)
    A = np.array(rows)
    out = []
    for y in (yg, ykk):
        sol, res, *_ = np.linalg.lstsq(A, np.array(y), rcond=None)
        resid = np.abs(A @ sol - np.array(y)).max()
        assert resid < 1e-8, resid
        assert np.abs(sol.imag).max() < 1e-9
        out.append(sol.real)
    return out


def exact_in_d(dressed, ds=(4, 6, 8, 10, 12), check_d=14):
    rng = np.random.default_rng(12345 + dressed)
    fits = {d: fit_numerators(d, dressed, rng) for d in ds + (check_d,)}
    polys = []
    for part in (0, 1):
        coeffs = []
        for i in range(len(MONOS)):
            ys = [Fr(fits[d][part][i]).limit_denominator(1000) for d in ds]
            # Newton interpolation in d (degree <= 4), exact
            P = _interp([Fr(d) for d in ds], ys)
            # check at d = 14
            v = sum(c * Fr(check_d) ** k for k, c in enumerate(P))
            assert abs(float(v) - fits[check_d][part][i]) < 1e-6 * max(1, abs(float(v))), (part, i, v)
            coeffs.append(P)
        polys.append(coeffs)
    return polys  # [part][monomial] -> poly coefficients in d (low first)


def _interp(xs, ys):
    n = len(xs)
    # solve Vandermonde exactly
    M = [[x ** k for k in range(n)] + [y] for x, y in zip(xs, ys)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    P = [M[r][n] for r in range(n)]
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    return P


# ------------------------------------------------------------------ integration (closed form, no IBP)
def tri(aB, aA, aC, D):
    """int d^Dl/(i pi^{D/2}) 1/((-B)^aB (-A)^aA (-C)^aC), B = (l-p1)^2, A = l^2, C = (l+p2)^2, s = 1:
    (-s-i0)^{D/2-a} G(a-D/2) G(D/2-a+aB) G(D/2-a+aC) / (G(aB) G(aC) G(D-a))"""
    a = aA + aB + aC
    x = D / 2 - a
    return (mp.gamma(a - D / 2) * mp.gamma(x + aB) * mp.gamma(x + aC) * mp.rgamma(aB) * mp.rgamma(aC)
            * mp.rgamma(D - a) * mp.expj(-mp.pi * x))


def integrate(polys, dressed, eps, bubble_power=None):
    """chat contribution: sum_monomials coef(D) * int N / (l^2 g1^2 g2^2) with the dressed line carrying the
    extra (-k^2)^{-eps} (or (-k^2)^{-bp} if bubble_power given); returns (g part, kk part) integrals
    in Minkowski-propagator normalisation 1/(l^2 g1^2 g2^2)."""
    D = 4 - 2 * eps
    bp = eps if bubble_power is None else bubble_power
    res = []
    for part in (0, 1):
        tot = mp.mpc(0)
        for (a, b, c), P in zip(MONOS, polys[part]):
            coef = sum(mp.mpf(k.numerator) / k.denominator * D ** i for i, k in enumerate(P))
            if coef == 0:
                continue
            # x = A, y = (A - B)/2, z = (C - A)/2  (A, B, C Minkowski squares);  expand in A, B, C
            # 1/(A B C) Minkowski = -1/((-A)(-B)(-C)); write A = -EA etc.
            terms = {(0, 0, 0): mp.mpf(1)}

            def mul(t, lin):
                out = {}
                for k, v in t.items():
                    for dk, w in lin:
                        kk = tuple(x + y for x, y in zip(k, dk))
                        out[kk] = out.get(kk, 0) + v * w
                return out
            for _ in range(a):
                terms = mul(terms, [((1, 0, 0), 1)])
            for _ in range(b):
                terms = mul(terms, [((1, 0, 0), mp.mpf(1) / 2), ((0, 1, 0), -mp.mpf(1) / 2)])
            for _ in range(c):
                terms = mul(terms, [((0, 0, 1), mp.mpf(1) / 2), ((1, 0, 0), -mp.mpf(1) / 2)])
            for (nA, nB, nC), w in terms.items():
                # numerator A^nA B^nB C^nC (Minkowski) = (-1)^{n} EA^nA ...
                sgn = (-1) ** (nA + nB + nC)
                # denominators (Minkowski) A B C (and extra B or C for the kk part) -> (-1)^{#} E...
                pA, pB, pC = 1 - nA, 1 - nB, 1 - nC
                extra = 1 if part == 1 else 0
                if dressed == 1:
                    pB += extra
                else:
                    pC += extra
                ndeno = 3 + extra
                sgn *= (-1) ** ndeno
                # dressed: (-k^2)^{-bp}, Euclidean already
                if dressed == 1:
                    pB = pB + bp
                else:
                    pC = pC + bp
                tot += coef * w * sgn * tri(pB, pA, pC, D)
        res.append(tot)
    return res


def chat_route2(dressed, polys, eps):
    """chat (c = m^2 s^-2eps chat) for the dressed g g g vertex graph, colour included."""
    D = 4 - 2 * eps
    TF, CA = mp.mpf(1) / 2, mp.mpf(3)
    rG = mp.gamma(1 + eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(1 - 2 * eps)
    Pi_hat = -TF * 2 * (D - 2) / (D - 1) * rG / (eps * (1 - 2 * eps))  # times (-k^2)^-eps m
    Ig, Ikk = integrate(polys, dressed, eps)
    # vertices i^3 (q q g twice -> i^2, quark prop i) -> i^3 ; ggg vertex 1; propagators: bare -i, dressed -i Pi
    # measure i m ; loop sign none; colour -(i/2) C_A (for f^{bca} T^c T^b) ; P = g - kk/k^2
    pref = (1j) ** 3 * (-1j) * (-1j) * (1j) * (-0.5j) * CA
    tree = 4 - 2 * D  # Pr[gamma^mu]
    val = mp.mpc(pref.real, pref.imag) * Pi_hat * (Ig - Ikk) / (1j * tree)
    return val


def main(outp):
    t0 = time.perf_counter()
    mp.mp.dps = 30
    polys = {dr: exact_in_d(dr) for dr in (1, 2)}
    t_fit = time.perf_counter() - t0
    out = {"schema": "qqbar-coupled-incoming-route2/1",
           "numerator_polys": {str(dr): [[[str(c) for c in P] for P in part] for part in polys[dr]] for dr in polys},
           "monomials": MONOS}
    from common import write_json
    write_json(outp, out, {"fit_seconds": t_fit})
    print("fit seconds", t_fit)


if __name__ == "__main__":
    main(sys.argv[1])
