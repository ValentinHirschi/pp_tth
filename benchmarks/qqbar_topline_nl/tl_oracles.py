#!/usr/bin/env python3
"""Local oracles for the C_F T_F n_l top-line class (test agent, independent of producer code).

1. Longitudinal (k_mu k_nu) Ward identity of the dressed gluon, integrand level.
   The Feynman-rule identity  -i kslash = S^{-1}(p) - S^{-1}(p-k)  telescopes the four insertions
   (SE, two vertices, box) on each Born line X in {A, B} into
       L_X(k) = B_X(0) - X_X(k),   B_X(0) = Born line,  X_X(k) = u G1 S(q) (-i kslash) S(q) G2 v,
   i.e. a k-independent constant plus a term linear in k.  Multiplied by the longitudinal gluon
   factor f(k^2) (any power, 2+eps for the bubble, 2 for its MS-bar counterterm) both integrate to zero
   (scaleless / odd).  The test evaluates the projected sum at random complex D-dimensional k
   (d = 4, 6, 8, including extra-dimensional components) against this prediction, and also tests
   the self-energy identity  (-ik)S(q-k)(-ik) = S^-1 S(q-k) S^-1 - S^-1(q) + i kslash.
   Negative controls: drop one graph; weight Vg/box by the full colour (C_F - C_A/2)/C_F = -1/8.

2. On-shell Z_m and Z_2, n_l part, from an independent momentum-space reduction:
   Sigma = pslash Sigma_V + m Sigma_S with traces, 2k.p = B - A + delta, k^2 = -A, B = m^2-(p-k)^2,
   on-shell master I_os(nu,lam) = Gamma(nu+lam-D/2) Gamma(D-2nu-lam) / (Gamma(lam) Gamma(D-nu-lam)),
   and d/dp^2 from  p.d_p I(nu,lam) = lam [2m^2 I(nu,lam+1) - I(nu,lam) + I(nu-1,lam+1)].
   Exact in eps with mpmath; Laurent by mpmath taylor (no circle).  Also the longitudinal Sigma_L
   with gluon power 2+eps: delta m_L and Z2_L must vanish identically.
   Literature anchor: n_l term of m_pole/mbar = -(71/144 + pi^2/18)(alpha_s/pi)^2 (Gray, Broadhurst,
   Grafe, Schilcher 1990), i.e. Z_m^OS finite = +C_F T_F (71/6 + 4 pi^2/3) in a = alpha_s/(4 pi).
"""
import json, math, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tl_env  # noqa: F401
import numpy as np
import mpmath as mp
import tl_projective as E

mp.mp.dps = 40


# ------------------------------------------------------------------------------------------ 1. Ward
def line_ops(kin, cl, which, k, a, b, kslash_vertex=True):
    """Projected chain for gluon segments (a,b) with both gluon vertices replaced by -i kslash,
    full loop propagators S(p_j - k) (denominators included)."""
    d = cl.d
    m = kin.m
    seg, verts = kin.segments(which)
    ks = cl.sl(k)
    G = -1j * ks

    def S(p):  # p is a d-vector
        P = np.zeros(d, complex); P[:len(p)] = p
        p2 = P[0] ** 2 - np.sum(P[1:] ** 2)
        return 1j * (cl.sl(P) + m * cl.one) / (p2 - m * m)

    def vert(v, mu):
        return -1j * cl.one if v == 'Y' else -1j * cl.g[mu]
    P = [E.ext(p, d).astype(complex) for p in seg]
    out = []
    for mu in range(4):
        M = []
        if a == 0:
            M += [G, S(P[0] - k)]
        M.append(vert(verts[0], mu))
        if a == 1 and b == 1:
            M += [S(P[1]), G, S(P[1] - k), G, S(P[1])]
        elif a == 1:
            M += [S(P[1]), G, S(P[1] - k)]
        elif b == 1:
            M += [S(P[1] - k), G, S(P[1])]
        elif a < 1 < b:
            M += [S(P[1] - k)]
        else:
            M += [S(P[1])]
        M.append(vert(verts[1], mu))
        if b == 2:
            M += [S(P[2] - k), G]
        X = M[0]
        for Y in M[1:]:
            X = X @ Y
        out.append(X)
    return out


def proj(cl, W, X):
    return sum(cl.tr(X[mu] @ W[mu]) for mu in range(4))


def ward_oracle(kin, ntest=6, seed=7):
    rng = np.random.default_rng(seed)
    rows = []
    for d in (4, 6, 8):
        cl = E.Cliff(d)
        W, _ = E.projector(kin, cl)
        for which in ('A', 'B'):
            seg, verts = kin.segments(which)
            q = E.ext(seg[1], d).astype(complex)
            graphs = {(1, 1): 'SE', (0, 1): 'V_left', (1, 2): 'V_right', (0, 2): 'BOX'}
            colour_full = {}
            for (a, b) in graphs:
                nm = [n for n, v in E.DIAG.items() if v == (which, a, b)][0]
                colour_full[(a, b)] = -1 / 8 if nm.startswith(('Vg', 'BOX')) else 1.0
            for t in range(ntest):
                k = (rng.normal(size=d) + 1j * rng.normal(size=d)) * 120.0
                vals = {g: proj(cl, W, line_ops(kin, cl, which, k, *g)) for g in graphs}
                L = sum(vals.values())
                # prediction B(0) - X(k)
                def S(p):
                    p2 = p[0] ** 2 - np.sum(p[1:] ** 2)
                    return 1j * (cl.sl(p) + kin.m * cl.one) / (p2 - kin.m ** 2)
                Bo, Xk = [], []
                for mu in range(4):
                    V1 = -1j * cl.one if verts[0] == 'Y' else -1j * cl.g[mu]
                    V2 = -1j * cl.one if verts[1] == 'Y' else -1j * cl.g[mu]
                    Bo.append(V1 @ S(q) @ V2)
                    Xk.append(V1 @ S(q) @ (-1j * cl.sl(k)) @ S(q) @ V2)
                pred = proj(cl, W, Bo) - proj(cl, W, Xk)
                Lm = sum(proj(cl, W, line_ops(kin, cl, which, -k, *g)) for g in graphs)
                scale = max(abs(v) for v in vals.values())
                drop_se = L - vals[(1, 1)]
                fullcol = sum(colour_full[g] * vals[g] for g in graphs)
                rows.append(dict(d=d, line=which, test=t,
                                 rel_resid_L_minus_prediction=abs(L - pred) / scale,
                                 rel_resid_symmetrised=abs(L + Lm - 2 * proj(cl, W, Bo)) / scale,
                                 largest_single_graph=scale,
                                 neg_control_drop_SE_rel=abs(drop_se - pred) / scale,
                                 neg_control_full_colour_rel=abs(fullcol - pred) / scale))
            # self-energy identity
            for t in range(3):
                k = (rng.normal(size=d) + 1j * rng.normal(size=d)) * 120.0
                def S(p):
                    p2 = p[0] ** 2 - np.sum(p[1:] ** 2)
                    return 1j * (cl.sl(p) + kin.m * cl.one) / (p2 - kin.m ** 2)
                Si = lambda p: -1j * (cl.sl(p) - kin.m * cl.one)
                lhs = (-1j * cl.sl(k)) @ S(q - k) @ (-1j * cl.sl(k))
                rhs = Si(q) @ S(q - k) @ Si(q) - Si(q) + 1j * cl.sl(k)
                rows.append(dict(d=d, line=which, test='SE_identity',
                                 rel_resid=float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(lhs)))))
    return rows


# ------------------------------------------------------------------------------------------ 2. Z factors
def I_os(nu, lam, D):
    """int d^Dk/(i pi^{D/2}) 1/((-k^2)^nu (m^2-(p-k)^2)^lam) at p^2 = m^2 = 1."""
    if lam == 0 or (isinstance(lam, int) and lam < 0):
        return mp.mpf(0)  # scaleless
    if isinstance(nu, int) and nu <= 0:
        # polynomial in k: massive tadpole-type; use general formula which is valid (1/Gamma(nu) poles cancel)
        pass
    return mp.gamma(nu + lam - D / 2) * mp.gamma(D - 2 * nu - lam) / (mp.gamma(lam) * mp.gamma(D - nu - lam))


def I_os_safe(nu, lam, D):
    # the formula already has the right 1/Gamma(lam) zero; for nu a non-positive integer it is regular
    return I_os(nu, lam, D)


def dI(nu, lam, D):
    """d/dp^2 I(nu, lam) at p^2 = m^2 = 1."""
    return lam * (2 * I_os(nu, lam + 1, D) - I_os(nu, lam, D) + I_os(nu - 1, lam + 1, D)) / 2


def poly_mul(p, q):
    r = {}
    for (a1, b1, c1), v1 in p.items():
        for (a2, b2, c2), v2 in q.items():
            k = (a1 + a2, b1 + b2, c1 + c2)
            r[k] = r.get(k, 0) + v1 * v2
    return r


def integrate(numpoly, nu, lam, D):
    """numpoly in (A, B, delta) monomials -> value and d/dp^2 at delta = 0 of int num/(A^nu B^lam)."""
    val, der = mp.mpf(0), mp.mpf(0)
    for (i, j, kd), c in numpoly.items():
        if kd == 0:
            val += c * I_os(nu - i, lam - j, D)
            der += c * dI(nu - i, lam - j, D)
        elif kd == 1:
            der += c * I_os(nu - i, lam - j, D)
    return val, der


def sigma_parts(nu, D, longitudinal=False):
    """Return (Sigma_S, Sigma_V, Sigma_S', Sigma_V') at p^2 = m^2 = 1 for numerator
    g:  gamma^a (p-k+m) gamma_a = -(D-2)(p-k) + D m
    L:  kslash (p-k+m) kslash  = 2(k.p) kslash - k^2 kslash - k^2 pslash + m k^2
    with traces Sigma_S = Tr[Sigma]/(4m), Sigma_V = Tr[pslash Sigma]/(4 p^2), p^2 = 1 + delta.
    Monomials (A, B, delta): k.p = (B - A + delta)/2, k^2 = -A, p^2 = 1 + delta."""
    kp = {(0, 1, 0): 0.5, (1, 0, 0): -0.5, (0, 0, 1): 0.5}
    k2 = {(1, 0, 0): -1}
    p2 = {(0, 0, 0): 1, (0, 0, 1): 1}
    one = {(0, 0, 0): 1}
    if not longitudinal:
        S_num = {(0, 0, 0): D}                                    # Tr[D m]/(4m)
        # Tr[pslash(-(D-2)(pslash - kslash))]/4 = -(D-2)(p^2 - k.p)
        V_num = {k: -(D - 2) * v for k, v in p2.items()}
        for k_, v in kp.items():
            V_num[k_] = V_num.get(k_, 0) + (D - 2) * v
    else:
        # Tr[...]/(4m): only m k^2 survives
        S_num = dict(k2)
        # Tr[pslash(2 k.p kslash - k^2 kslash - k^2 pslash)]/4 = 2 (k.p)^2 - k^2 k.p - k^2 p^2
        V_num = {}
        for poly in (poly_mul({k: 2 * v for k, v in kp.items()}, kp), poly_mul({k: -v for k, v in k2.items()}, kp),
                     poly_mul({k: -v for k, v in k2.items()}, p2)):
            for k_, v in poly.items():
                V_num[k_] = V_num.get(k_, 0) + v
    sS, dS = integrate(S_num, nu, 1, D)
    vN, vD = integrate(V_num, nu, 1, D)
    # Sigma_V = V_num-integral / p^2 ; d/dp^2 (X/p^2) = X' - X at p^2 = 1
    return sS, vN, dS, vD - vN


def z_oracle(nterms=4):
    gam = mp.euler

    def dres(eps):
        D = 4 - 2 * eps
        return mp.mpf(1) / 2 * (-2 * (D - 2) / (D - 1)) * mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)

    def zfun(eps, which):
        D = 4 - 2 * eps
        S1, V1, dS1, dV1 = sigma_parts(mp.mpf(1), D)
        S2, V2, dS2, dV2 = sigma_parts(1 + eps, D)
        if which == 'm':
            z1, z2 = -(S1 + V1), -(S2 + V2)
        else:
            z1, z2 = V1 + 2 * (dS1 + dV1), V2 + 2 * (dS2 + dV2)
        e1 = mp.exp(eps * gam)
        # n_l part per C_F T_F a^2 (n_l = 1, T_F = 1/2): two-loop dressed + MS-bar coupling CT x one-loop
        return (z2 * dres(eps) * e1 ** 2 + (mp.mpf(4) / 3 * mp.mpf(1) / 2 / eps) * z1 * e1) / (mp.mpf(1) / 2)

    def zL(eps, which):
        D = 4 - 2 * eps
        S, V, dS, dV = sigma_parts(2 + eps, D, longitudinal=True)
        return -(S + V) if which == 'm' else V + 2 * (dS + dV)
    out = {}
    for which in ('m', '2'):
        # Laurent via mpmath taylor of eps^2 f(eps)
        c = mp.taylor(lambda e: e ** 2 * zfun(e, which), mp.mpf('1e-30'), nterms - 1, method='step', h=mp.mpf('1e-12')) if False else None
        # robust: evaluate on an mp circle (40 digits) -> Cauchy coefficients
        K, rho = 64, mp.mpf('0.05')
        pts = [rho * mp.expj(2 * mp.pi * (k + mp.mpf(1) / 2) / K) for k in range(K)]
        vals = [zfun(e, which) for e in pts]
        coeff = {j: mp.fsum(v * e ** (-j) for v, e in zip(vals, pts)) / K for j in range(-3, 2)}
        out['Z' + which] = {j: [float(mp.re(v)), float(mp.im(v))] for j, v in coeff.items()}
        Lv = [zL(e, which) for e in pts[:8]]
        out['Z' + which + '_longitudinal_max_abs_over_circle'] = float(max(abs(v) for v in Lv))
        # ratio test at finite eps against the closed-form of the producer (gauge: g only)
    out['expected_Zm'] = dict(eps_m2=-2.0, eps_m1=5 / 3, finite=71 / 6 + 4 * math.pi ** 2 / 3,
                              source='-(71/144+pi^2/18)(alpha_s/pi)^2 n_l in m_pole/mbar (Gray-Broadhurst-Grafe-Schilcher 1990); poles from gamma_m and beta0')
    out['candidate_Z2_finite_113_6_plus_4pi2_3'] = 113 / 6 + 4 * math.pi ** 2 / 3
    return out


def z_negative_controls():
    """(a) undressed gluon power 1 at two loops (bubble ignored in the integral), (b) dressing sign flipped."""
    gam = mp.euler
    res = {}
    for tag in ('power1', 'sign_flip'):
        def f(eps):
            D = 4 - 2 * eps
            S1, V1, _, _ = sigma_parts(mp.mpf(1), D)
            nu = mp.mpf(1) if tag == 'power1' else 1 + eps
            S2, V2, _, _ = sigma_parts(nu, D)
            dr = mp.mpf(1) / 2 * (-2 * (D - 2) / (D - 1)) * mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)
            if tag == 'sign_flip':
                dr = -dr
            e1 = mp.exp(eps * gam)
            return (-(S2 + V2) * dr * e1 ** 2 + (mp.mpf(2) / 3 / eps) * (-(S1 + V1)) * e1) / (mp.mpf(1) / 2)
        K, rho = 64, mp.mpf('0.05')
        pts = [rho * mp.expj(2 * mp.pi * (k + mp.mpf(1) / 2) / K) for k in range(K)]
        vals = [f(e) for e in pts]
        res[tag] = {j: float(mp.re(mp.fsum(v * e ** (-j) for v, e in zip(vals, pts)) / K)) for j in (-2, -1, 0)}
    return res


if __name__ == '__main__':
    t0 = time.perf_counter()
    out = {}
    for evt in (0, 3):
        ev = E.load_event(evt)
        kin = E.Kin(ev['mom'], ev['mt'])
        t = time.perf_counter()
        rows = ward_oracle(kin)
        main = [r for r in rows if r['test'] != 'SE_identity']
        se = [r for r in rows if r['test'] == 'SE_identity']
        out[f'ward_event{evt}'] = dict(
            sqrt_s=ev['sqrt_s'], mt=ev['mt'], mh=ev['mh'],
            max_rel_resid_L_minus_prediction=max(r['rel_resid_L_minus_prediction'] for r in main),
            max_rel_resid_symmetrised=max(r['rel_resid_symmetrised'] for r in main),
            max_rel_resid_SE_identity=max(r['rel_resid'] for r in se),
            min_neg_control_drop_SE=min(r['neg_control_drop_SE_rel'] for r in main),
            min_neg_control_full_colour=min(r['neg_control_full_colour_rel'] for r in main),
            rows=rows, seconds=time.perf_counter() - t)
    t = time.perf_counter()
    out['z_oracle'] = z_oracle()
    out['z_negative_controls'] = z_negative_controls()
    out['z_seconds'] = time.perf_counter() - t
    out['total_seconds'] = time.perf_counter() - t0
    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results'), exist_ok=True)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'oracles.json'), 'w'), indent=1)
    for k, v in out.items():
        if k.startswith('ward'):
            print(k, {kk: vv for kk, vv in v.items() if kk != 'rows'})
    print(json.dumps(out['z_oracle'], indent=1))
    print(out['z_negative_controls'])
    print('total %.1f s' % out['total_seconds'])
