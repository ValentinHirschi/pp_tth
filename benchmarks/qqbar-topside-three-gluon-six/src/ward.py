"""Ward reduction of the longitudinal (k k) part of the dressed gluon in the six top-side 3g graphs.

Integrand level (4-dim numerics, real k): with the 3g vertex contracted with the dressed momentum,
  k^mu V^alpha_{mu nu}(Q, k, -Q-k) gamma^nu = X^alpha(k) = k^alpha (Qs - ks) + (Q + 2k)^alpha ks - gamma^alpha (2Q.k + k^2),
and the dressed line's top-line end carrying ks, the top-line Ward identity telescopes: for fixed relative order
of H and the undressed gluon, the sum over the three insertion points of the dressed end vanishes,
  N(dHu) + N(Hdu) + N(Hud) = 0,   N(uHd) + N(udH) + N(duH) = 0,
and with the colour weights (+, +, -) [sign of f^{abc} T^b T^c, b dressed before c undressed] the colour-weighted
sum is -2 x the outermost insertion, whose loop top propagator cancels (S(-p4-k) ks v(p4) -> v(p4)):
  Z_A(k) = sum_alpha Tr[ (qA + m)/(m^2 - qA^2) X^alpha(k) R_alpha ]   (H next to t: Born ordering A),
  Z_B(k) = sum_alpha Tr[ X^alpha(k) (qB + m)/(m^2 - qB^2) R_alpha ]   (H next to tbar: ordering B).
Integrated with 1/((-k^2)^{2+eps} (-(Q+k)^2)) (massless two-point functions), Q^alpha terms vanish against the
conserved q qbar current, and
  int Z_X = [ s B(2+eps, 1) + C3 ] x T_X ,  T_X = sum_alpha Tr[ born string X with gamma^alpha ] (no c_X factor i),
  C3 = -( B(1+eps, 1) + [B(eps, 1) + s^2 B(2+eps, 1) - 2 s B(1+eps, 1)] / (4 s) ) / (D - 1),
  B(a, b) = int d^Dk/(i pi^{D/2}) 1/((-k^2)^a (-(k+Q)^2)^b) = (-s - i0)^{D/2-a-b} G(a, b).
"""
import os, sys
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import setup as S, kernel
from dirac import GAM, slash, mdot, METRIC

I4 = np.eye(4)


def X_alpha(k, Q):
    """upper-alpha list of 4x4 matrices"""
    ks, Qs = slash(k), slash(Q)
    kup, Qup = k, Q
    c = 2 * mdot(Q, k) + mdot(k, k)
    return [kup[a] * (Qs - ks) + (Qup[a] + 2 * kup[a]) * ks - c * GAM[a] for a in range(4)]


def N_long(seq, k, ev, mt, Ra):
    """closed integrand numerator x all top propagators (loop and tree), 4-dim, colour stripped, no gluon
    denominators (common to the six graphs)"""
    P = np.asarray(ev, float)
    Q = P[0] + P[1]
    props = kernel.walk(seq)
    Xa = X_alpha(k, Q)
    out = 0
    for a in range(4):
        slots = {'H': I4, 'd': slash(k), 'u': Xa[a]}
        M = I4
        it = iter(props)
        for j, s in enumerate(seq):
            M = M @ slots[s]
            if j < len(seq) - 1:
                sig, c = next(it)
                q = sig * k + kernel.vec(c, P)
                M = M @ (slash(q) + mt * I4) / (mt * mt - mdot(q, q))
        out += np.trace(M @ Ra[a])
    return out


def Z(order, k, K, R=None):
    R = K.Ra if R is None else R
    m = K.m
    Xa = X_alpha(k, K.Q)
    if order == 'A':
        Sx = (slash(K.qA) + m * I4) / (m * m - mdot(K.qA, K.qA))
        return sum(np.trace(Sx @ Xa[a] @ R[a]) for a in range(4))
    Sx = (slash(K.qB) + m * I4) / (m * m - mdot(K.qB, K.qB))
    return sum(np.trace(Xa[a] @ Sx @ R[a]) for a in range(4))


def T_born(order, K, R=None):
    R = K.Ra if R is None else R
    m = K.m
    if order == 'A':
        Sx = (slash(K.qA) + m * I4) / (m * m - mdot(K.qA, K.qA))
        return complex(sum(np.trace(Sx @ GAM[a] @ R[a]) for a in range(4)))
    Sx = (slash(K.qB) + m * I4) / (m * m - mdot(K.qB, K.qB))
    return complex(sum(np.trace(GAM[a] @ Sx @ R[a]) for a in range(4)))


def Gab(a, b, D):
    return mp.gamma(a + b - D / 2) * mp.gamma(D / 2 - a) * mp.gamma(D / 2 - b) / (
        mp.gamma(a) * mp.gamma(b) * mp.gamma(D - a - b))


def Bab(a, b, eps, s):
    D = 4 - 2 * eps
    return mp.exp((D / 2 - a - b) * (mp.log(s) - 1j * mp.pi)) * Gab(a, b, D)


def two_point(eps, s):
    """s B(2+eps,1) + C3 (complex)"""
    eps = mp.mpc(eps)
    D = 4 - 2 * eps
    b21, b11, b01 = Bab(2 + eps, 1, eps, s), Bab(1 + eps, 1, eps, s), Bab(eps, 1, eps, s)
    C3 = -(b11 + (b01 + s * s * b21 - 2 * s * b11) / (4 * s)) / (D - 1)
    return complex(s * b21 + C3)


def remainder_kin(order, eps_list, K, R=None):
    """colour-stripped kin of the colour-weighted longitudinal remainder of one ordering triple, normalised so
    that value = (+3i/2) x this; equals kin(dHu) + kin(Hdu) - kin(Hud) (A) or kin(uHd)... see C5b."""
    T = T_born(order, K, R)
    pref = S.pref('3g', eps_list)
    return np.array([-2 * 2 / K.s ** 2 * p * two_point(e, K.s) * T for e, p in zip(eps_list, pref)])


def integrand_test(evn, nk=20, seed=7, closure='qq', drop=None):
    """drop: a sequence tuple left out of the colour-weighted sum (negative control n4)"""
    ev, K = S.event(evn)
    if closure == 'gg':
        import gg
        R = gg.R_gg(evn)
    else:
        R = K.Ra
    P, m = ev['P'], ev['mt']
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(nk):
        k = rng.normal(size=4) * np.sqrt(K.s) * 0.3
        NA = {sq: N_long(list(sq), k, P, m, R) for sq in (('d', 'H', 'u'), ('H', 'd', 'u'), ('H', 'u', 'd')) if sq != drop}
        NB = {sq: N_long(list(sq), k, P, m, R) for sq in (('u', 'H', 'd'), ('u', 'd', 'H'), ('d', 'u', 'H')) if sq != drop}
        scA = max(abs(v) for v in NA.values()); scB = max(abs(v) for v in NB.values())
        sumA = sum(NA.values()); sumB = sum(NB.values())
        cw = lambda N: sum(kernel.colour_order(list(sq)) * v for sq, v in N.items())
        rows.append(dict(sumA=abs(sumA) / scA, sumB=abs(sumB) / scB,
                         cwA=abs(cw(NA) + 2 * Z('A', k, K, R)) / scA, cwB=abs(cw(NB) + 2 * Z('B', k, K, R)) / scB,
                         scale=[scA, scB]))
    return rows


if __name__ == '__main__':
    for evn, cl in [(e, c) for c in ('qq', 'gg') for e in S.EVENTS]:
        r = integrand_test(evn, closure=cl)
        print(cl, evn, 'n_k', len(r), 'worst sum-rule A %.1e B %.1e; colour-weighted = -2Z: A %.1e B %.1e' % (
            max(x['sumA'] for x in r), max(x['sumB'] for x in r), max(x['cwA'] for x in r), max(x['cwB'] for x in r)))
