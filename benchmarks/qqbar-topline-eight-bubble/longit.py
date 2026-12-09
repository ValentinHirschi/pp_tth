"""Longitudinal (k_mu k_nu/(-k^2)^{2+eps}) part: Ward-Takahashi reduction (route 2) and checks."""
import numpy as np
from dirac import slash, mdot, GAM
import integ

I4 = np.eye(4, dtype=complex)
# WT signs, in units of the pinched string Pi_X = int (q_X+k)slash+m / ((-k^2)^{2+eps} D_q(k)):
#   ordering A:  Pi_A gamma^alpha ;  ordering B:  gamma^alpha Pi_B
WT_SIGN = {'Vg_A': -1, 'BOX_A': +1, 'VH_A': -1, 'SE_A': +1,
           'Vg_B': -1, 'BOX_B': +1, 'VH_B': -1, 'SE_B': +1}
ORD = {'Vg_A': 'A', 'BOX_A': 'A', 'VH_A': 'A', 'SE_A': 'A', 'Vg_B': 'B', 'BOX_B': 'B', 'VH_B': 'B', 'SE_B': 'B'}


def heavy_pinched(K, which, a, b):
    """sum_alpha Tr[(string) R_alpha] with string = (a + b qslash) gamma^alpha (A) or gamma^alpha (a + b qslash) (B)"""
    q = K.qA if which == 'A' else K.qB
    Pi = a * I4 + b * slash(q)
    if which == 'A':
        return sum(np.trace(Pi @ GAM[al] @ K.Ra[al]) for al in range(4))
    return sum(np.trace(GAM[al] @ Pi @ K.Ra[al]) for al in range(4))


def route2(K, name, eps, prec=30):
    which = ORD[name]
    q = K.qA if which == 'A' else K.qB
    a, b = integ.pinched_closed(K.m, mdot(q, q), eps, prec)
    return WT_SIGN[name] * heavy_pinched(K, which, a, b)


def integrand_identity(K, rng, nsamp=20):
    """explicit 4x4 check at random real k of the unpinched k-slash..k-slash integrands against the
    WT-reduced form (incl. the scaleless k-independent piece), closed with R_alpha (on-shell projectors)."""
    m = K.m
    S = lambda p: (slash(p) + m * I4)
    Dn = lambda p: m * m - mdot(p, p)
    worst = 0.0
    for _ in range(nsamp):
        k = rng.normal(size=4) * 150
        ks = slash(k)
        res = {}
        qA, qB, p3, mp4 = K.qA, K.qB, K.p3, -K.p4
        strings = {
            'BOX_A': [ks, S(p3 + k), S(qA + k), None, S(mp4 + k), ks], 'den_BOX_A': Dn(p3 + k) * Dn(qA + k) * Dn(mp4 + k),
            'Vg_A': [S(qA), ks, S(qA + k), None, S(mp4 + k), ks], 'den_Vg_A': Dn(qA) * Dn(qA + k) * Dn(mp4 + k),
            'VH_A': [ks, S(p3 + k), S(qA + k), ks, S(qA), None], 'den_VH_A': Dn(p3 + k) * Dn(qA + k) * Dn(qA),
            'SE_A': [S(qA), ks, S(qA + k), ks, S(qA), None], 'den_SE_A': Dn(qA) ** 2 * Dn(qA + k),
            'BOX_B': [ks, S(p3 + k), None, S(qB + k), S(mp4 + k), ks], 'den_BOX_B': Dn(p3 + k) * Dn(qB + k) * Dn(mp4 + k),
            'Vg_B': [ks, S(p3 + k), None, S(qB + k), ks, S(qB)], 'den_Vg_B': Dn(p3 + k) * Dn(qB + k) * Dn(qB),
            'VH_B': [None, S(qB), ks, S(qB + k), S(mp4 + k), ks], 'den_VH_B': Dn(qB) * Dn(qB + k) * Dn(mp4 + k),
            'SE_B': [None, S(qB), ks, S(qB + k), ks, S(qB)], 'den_SE_B': Dn(qB) ** 2 * Dn(qB + k),
        }
        for name in ORD:
            seq = strings[name]
            val = 0j
            for al in range(4):
                M = I4
                for x in seq:
                    M = M @ (GAM[al] if x is None else x)
                val += np.trace(M @ K.Ra[al])
            res[name] = val / strings['den_' + name]
        # WT prediction: sign * pinched(k) + k-independent remainder (scaleless after integration)
        for name in ORD:
            which = ORD[name]
            q = qA if which == 'A' else qB
            pin = heavy_pinched(K, which, m, 1.0) if False else None
            Pi = (slash(q + k) + m * I4) / Dn(q + k)
            P0 = (slash(q) + m * I4) / Dn(q)
            def h(X):
                if which == 'A':
                    return sum(np.trace(X @ GAM[al] @ K.Ra[al]) for al in range(4))
                return sum(np.trace(GAM[al] @ X @ K.Ra[al]) for al in range(4))
            pred = WT_SIGN[name] * h(Pi)
            # k-independent pieces (scaleless): Vg, VH: -sign*P0 ; SE: S(q) k S(q)/.. (odd) + P0 terms
            rest = res[name] - pred
            res[name + '_rest'] = rest
        # the k-independent remainders must be: Vg_A,VH_A: +h(P0) ; SE_A: -h(P0) + odd-in-k ; BOX: 0
        for name in ['BOX_A', 'BOX_B']:
            worst = max(worst, abs(res[name + '_rest']) / abs(res[name]))
        for name in ['Vg_A', 'Vg_B', 'VH_A', 'VH_B']:
            which = ORD[name]; q = qA if which == 'A' else qB
            P0 = (slash(q) + m * I4) / Dn(q)
            hh = sum(np.trace((P0 @ GAM[al] if which == 'A' else GAM[al] @ P0) @ K.Ra[al]) for al in range(4))
            worst = max(worst, abs(res[name + '_rest'] - hh) / abs(res[name]))
        res_pair = {X: abs(res['BOX_' + X] + res['Vg_' + X] - (res['Vg_' + X + '_rest'])) / abs(res['BOX_' + X]) for X in 'AB'}
        worst = max(worst, *res_pair.values())
    return worst
