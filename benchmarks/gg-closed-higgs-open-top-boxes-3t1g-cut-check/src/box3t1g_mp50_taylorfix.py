# POST-PROTOCOL CORRECTED COPY of src/box3t1g_mp50.py (the frozen module, kept unchanged). Only the five Taylor-coefficient
# lines of eval_phi_psi differ: Python int/int division (binary64) replaced by mpmath division. See README sec. 7.
#!/usr/bin/env python3
"""
Completely independent Python/mpmath (dps=50, 166-bit) implementation of the 3t1g Class-D
open-top box (Method B: complex-wb polygonal contour avoiding wb_crit + i0 pinch), plus:
  - Explicit 16-helicity spinor/polarization verification of the Born-contracted trace projector
  - Explicit Furry reversal verification of the closed-top triangle F0, F1
  - Exact 50-digit check of the 4th precision rung against C++ float128.
Zero dependence on OneLOop, COLLIER, Passarino-Veltman, or producer code.
"""
import json
import pathlib
import time
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 50

G_METRIC = [mp.mpf(1), mp.mpf(-1), mp.mpf(-1), mp.mpf(-1)]


def f2mp(x):
    """Exact binary64 rational Fraction(x) -> mp.mpf at current working dps."""
    fr = Fraction(x)
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def vadd(a, b):
    return [a[i] + b[i] for i in range(4)]


def vsub(a, b):
    return [a[i] - b[i] for i in range(4)]


def vneg(a):
    return [-a[i] for i in range(4)]


# ---------- 4x4 Complex Matrix Helpers ----------
def mzero():
    return [[mp.mpc(0)] * 4 for _ in range(4)]


def meye():
    M = mzero()
    for i in range(4):
        M[i][i] = mp.mpc(1)
    return M


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(4)] for i in range(4)]


def mscale(A, s):
    return [[A[i][j] * s for j in range(4)] for i in range(4)]


def mmul(A, B):
    C = mzero()
    for i in range(4):
        Ai = A[i]
        Ci = C[i]
        for k in range(4):
            aik = Ai[k]
            if aik:
                Bk = B[k]
                for j in range(4):
                    Ci[j] += aik * Bk[j]
    return C


def mdag(A):
    return [[mp.conj(A[j][i]) for j in range(4)] for i in range(4)]


def mtr_mul(A, B):
    s = mp.mpc(0)
    for i in range(4):
        for j in range(4):
            s += A[i][j] * B[j][i]
    return s


# Weyl gamma matrices
def build_gammas():
    g_up = [mzero() for _ in range(4)]
    I1, M1, Ii, Mi = mp.mpc(1), mp.mpc(-1), mp.mpc(0, 1), mp.mpc(0, -1)
    g_up[0][0][2] = g_up[0][1][3] = g_up[0][2][0] = g_up[0][3][1] = I1
    g_up[1][0][3] = g_up[1][1][2] = I1
    g_up[1][2][1] = g_up[1][3][0] = M1
    g_up[2][0][3] = g_up[2][3][0] = Mi
    g_up[2][1][2] = g_up[2][2][1] = Ii
    g_up[3][0][2] = g_up[3][3][1] = I1
    g_up[3][1][3] = g_up[3][2][0] = M1
    g_lo = [mscale(g_up[mu], G_METRIC[mu]) for mu in range(4)]
    return g_up, g_lo


G_UP, G_LO = build_gammas()
I4 = meye()


def slash(p):
    S = mzero()
    for mu in range(4):
        c = p[mu]
        if c:
            gl = G_LO[mu]
            for i in range(4):
                for j in range(4):
                    S[i][j] += gl[i][j] * c
    return S


def gl01_mp(n):
    xs = [mp.mpf(0)] * n
    ws = [mp.mpf(0)] * n
    tol = mp.mpf(10) ** (-(mp.mp.dps - 3))
    m = (n + 1) // 2
    for k in range(1, m + 1):
        u = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (n + mp.mpf("0.5")))
        dP = mp.mpf(1)
        for _ in range(25):
            P0, P1 = mp.mpf(1), u
            for j in range(2, n + 1):
                P0, P1 = P1, ((2 * j - 1) * u * P1 - (j - 1) * P0) / j
            dP = n * (u * P1 - P0) / (u * u - 1)
            du = P1 / dP
            u -= du
            if abs(du) < tol:
                break
        w = 2 / ((1 - u * u) * dP * dP)
        xs[k - 1] = (1 - u) / 2
        xs[n - k] = (1 + u) / 2
        ws[k - 1] = w / 2
        ws[n - k] = w / 2
    return xs, ws


def clog_neg_i0(z):
    if z.imag == 0 and z.real < 0:
        return mp.mpc(mp.log(-z.real), -mp.pi)
    return mp.log(z)


def eval_closed_top_mp(mh2, q2, mt2, mu2, n_gl=64):
    mt = mp.sqrt(mt2)
    pa_q = (q2 - mh2) / 2
    xs, ws = gl01_mp(n_gl)

    def sdot(up, uq, vp, vq):
        return (up * vq + uq * vp) * pa_q + uq * vq * q2

    M1 = [[mp.mpf(0)] * 3 for _ in range(5)]
    M2 = [[mp.mpf(0)] * 3 for _ in range(5)]
    for ix in range(n_gl):
        x, wx = xs[ix], ws[ix]
        jac = 1 - x
        for it in range(n_gl):
            t, w = xs[it], wx * ws[it]
            y = jac * t
            z = jac * (1 - t)
            Delta = mt2 - x * z * mh2 - x * y * q2
            invD = 1 / Delta
            L = mp.log(mu2 * invD)
            ap, aq = x + y, -x
            bp, bq = x + y - 1, 1 - x
            cp, cq = x + y - 1, -x
            cg1 = sdot(ap, aq, bp, bq) - sdot(ap, aq, cp, cq) - sdot(bp, bq, cp, cq) + mt2
            cpp1 = 2 * ap * cp + 2 * bp * cp
            cqq1 = 2 * aq * cq + 2 * bq * cq
            cpq1 = (ap * bq - aq * bp) + (ap * cq + aq * cp) + (bp * cq + bq * cp)
            cqp1 = (aq * bp - ap * bq) + (aq * cp + ap * cq) + (bq * cp + bp * cq)

            ap2, aq2, bp2, bq2, cp2, cq2 = -ap, -aq, -bp, -bq, -cp, -cq
            cg2 = sdot(bp2, bq2, ap2, aq2) - sdot(cp2, cq2, ap2, aq2) - sdot(cp2, cq2, bp2, bq2) + mt2
            cpp2 = 2 * cp2 * bp2 + 2 * cp2 * ap2
            cqq2 = 2 * cq2 * bq2 + 2 * cq2 * aq2
            cpq2 = (cp2 * bq2 + cq2 * bp2) + (cp2 * aq2 + cq2 * ap2) + (ap2 * bq2 - bp2 * aq2)
            cqp2 = (cq2 * bp2 + cp2 * bq2) + (cq2 * ap2 + cp2 * aq2) + (bp2 * aq2 - ap2 * bq2)

            w1 = [jac * (1 - cg1 * invD), jac * (-cpp1 * invD), jac * (-cpq1 * invD), jac * (-cqp1 * invD), jac * (-cqq1 * invD)]
            w2 = [jac * (1 - cg2 * invD), jac * (-cpp2 * invD), jac * (-cpq2 * invD), jac * (-cqp2 * invD), jac * (-cqq2 * invD)]
            Lk = [mp.mpf(1), L, L * L / 2]
            for k in range(3):
                fac = w * Lk[k]
                for c in range(5):
                    M1[c][k] += fac * w1[c]
                    M2[c][k] += fac * w2[c]

    ge = mp.euler
    gam = [mp.mpf(1), -ge, (ge * ge + mp.pi**2 / 6) / 2]
    pref = 4 * mt / (16 * mp.pi**2)
    ser1 = [[pref * sum(M1[c][k] * gam[n - k] for k in range(n + 1)) for n in range(3)] for c in range(5)]
    ser2 = [[pref * sum(M2[c][k] * gam[n - k] for k in range(n + 1)) for n in range(3)] for c in range(5)]
    F = [ser1[0][k] / pa_q for k in range(3)]
    max_ward = max(
        max(abs(ser1[0][k] + ser1[3][k] * pa_q), abs(ser1[4][k]), abs(ser1[1][k] * pa_q + ser1[2][k] * q2))
        for k in range(3)
    )
    furry_diff = max(abs(ser1[0][k] - ser2[0][k]) / abs(ser1[0][k]) for k in range(3))
    return F, max_ward, furry_diff


def build_born_and_poly_mp(p1, p2, p3, p4, p5, mt, r1_ref, r2_ref, placement, ord_):
    mt2 = mt * mt
    Ii, Mi = mp.mpc(0, 1), mp.mpc(0, -1)

    def SF(p):
        den = mdot(p, p) - mt2
        return mscale(madd(slash(p), mscale(I4, mt)), mp.mpc(0, 1 / den))

    vh = mscale(I4, Mi)
    sf_35 = SF(vadd(p3, p5))
    sf_35_1 = SF(vsub(vadd(p3, p5), p1))
    sf_35_2 = SF(vsub(vadd(p3, p5), p2))
    sf_3_1 = SF(vsub(p3, p1))
    sf_3_2 = SF(vsub(p3, p2))
    sf_3_1_5 = SF(vadd(vsub(p3, p1), p5))
    sf_3_2_5 = SF(vadd(vsub(p3, p2), p5))
    sf_m45 = SF(vneg(vadd(p4, p5)))

    k = vadd(p1, p2)
    kk = mdot(k, k)
    mk = vneg(k)
    d12, d23, d31 = vsub(p1, p2), vsub(p2, mk), vsub(mk, p1)
    J_low = [madd(mmul(mmul(vh, sf_35), G_LO[r]), mmul(mmul(G_LO[r], sf_m45), vh)) for r in range(4)]

    B1 = [[None] * 4 for _ in range(4)]
    B2 = [[None] * 4 for _ in range(4)]
    for mu in range(4):
        gmu = mscale(G_UP[mu], Ii)
        for nu in range(4):
            gnu = mscale(G_UP[nu], Ii)
            m1 = madd(
                mmul(mmul(mmul(mmul(vh, sf_35), gmu), sf_35_1), gnu),
                madd(
                    mmul(mmul(mmul(mmul(gmu, sf_3_1), vh), sf_3_1_5), gnu),
                    mmul(mmul(mmul(mmul(gmu, sf_3_1), gnu), sf_m45), vh),
                ),
            )
            m2 = madd(
                mmul(mmul(mmul(mmul(vh, sf_35), gnu), sf_35_2), gmu),
                madd(
                    mmul(mmul(mmul(mmul(gnu, sf_3_2), vh), sf_3_2_5), gmu),
                    mmul(mmul(mmul(mmul(gnu, sf_3_2), gmu), sf_m45), vh),
                ),
            )
            ms = mzero()
            for r in range(4):
                v3 = (G_METRIC[mu] * d12[r] if mu == nu else mp.mpf(0)) \
                   + (G_METRIC[nu] * d23[mu] if nu == r else mp.mpf(0)) \
                   + (G_METRIC[r] * d31[nu] if r == mu else mp.mpf(0))
                if v3:
                    ms = madd(ms, mscale(J_low[r], mp.mpc(0, -v3 / kk)))
            B1[mu][nu] = madd(m1, ms)
            B2[mu][nu] = msub(m2, ms)

    P3 = madd(slash(p3), mscale(I4, mt))
    P4 = msub(slash(p4), mscale(I4, mt))

    def pol_low(p, r):
        pr = mdot(p, r)
        out = [[mp.mpf(0)] * 4 for _ in range(4)]
        for m in range(4):
            for n in range(4):
                pu = (-G_METRIC[m] if m == n else mp.mpf(0)) + (p[m] * r[n] + r[m] * p[n]) / pr
                out[m][n] = G_METRIC[m] * G_METRIC[n] * pu
        return out

    P1_low = pol_low(p1, r1_ref)
    P2_low = pol_low(p2, r2_ref)

    if ord_ == 1:
        ov1 = mp.mpf(1) / 18 if placement == 1 else mp.mpf(5) / 9
        ov2 = mp.mpf(5) / 9 if placement == 1 else mp.mpf(1) / 18
    else:
        ov1 = mp.mpf(5) / 9 if placement == 1 else mp.mpf(1) / 18
        ov2 = mp.mpf(1) / 18 if placement == 1 else mp.mpf(5) / 9

    S_bar = [[None] * 4 for _ in range(4)]
    for m in range(4):
        for n in range(4):
            Bb1 = mmul(mmul(G_UP[0], mdag(B1[m][n])), G_UP[0])
            Bb2 = mmul(mmul(G_UP[0], mdag(B2[m][n])), G_UP[0])
            Btot = madd(mscale(Bb1, ov1), mscale(Bb2, ov2))
            S_bar[m][n] = mmul(mmul(P4, Btot), P3)

    pa, pb = (p1, p2) if placement == 1 else (p2, p1)
    q = vsub(pa, p5)
    pa_q, q2 = mdot(pa, q), mdot(q, q)
    neg_q2 = -q2
    Kmat = [[((pa_q if r == a else mp.mpf(0)) - (G_METRIC[r] * pa[r]) * q[a]) / q2 for a in range(4)] for r in range(4)]

    W = [[mzero() for _ in range(4)] for _ in range(4)]
    if placement == 1:
        P_br = [[sum(P1_low[m][a] * Kmat[r][a] for a in range(4)) for r in range(4)] for m in range(4)]
        for r in range(4):
            for l in range(4):
                for m in range(4):
                    for n in range(4):
                        fac = P_br[m][r] * P2_low[n][l]
                        if fac:
                            W[r][l] = madd(W[r][l], mscale(S_bar[m][n], fac))
    else:
        P_br = [[sum(P2_low[n][a] * Kmat[r][a] for a in range(4)) for r in range(4)] for n in range(4)]
        for r in range(4):
            for l in range(4):
                for m in range(4):
                    for n in range(4):
                        fac = P1_low[m][l] * P_br[n][r]
                        if fac:
                            W[r][l] = madd(W[r][l], mscale(S_bar[m][n], fac))

    Wtilde = [[mzero() for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            Wab = W[a][b] if ord_ == 1 else W[b][a]
            acc = mzero()
            for g in range(4):
                acc = madd(acc, mmul(mmul(G_UP[g], Wab), G_LO[g]))
            Wtilde[a][b] = acc

    r1, r3 = p3, vneg(p4)
    s_tt = mdot(vadd(p3, p4), vadd(p3, p4))
    if ord_ == 1:
        r2 = vsub(p3, q)
        c24 = 2 * mdot(pb, p4)
        neg_pv1, neg_pv2 = neg_q2, mp.mpf(0)
    else:
        r2 = vsub(p3, pb)
        c24 = 2 * mdot(pb, p3)
        neg_pv1, neg_pv2 = mp.mpf(0), neg_q2

    A1 = madd(slash(r1), mscale(I4, mt))
    A2 = madd(slash(r2), mscale(I4, mt))
    A3 = madd(slash(r3), mscale(I4, mt))

    def eval_triple(X1, X2, X3):
        acc = mp.mpc(0)
        for a in range(4):
            X1gaX2 = mmul(mmul(X1, G_UP[a]), X2)
            for b in range(4):
                acc += mtr_mul(Wtilde[a][b], mmul(mmul(X1gaX2, G_UP[b]), X3))
        return acc

    c0 = eval_triple(A1, A2, A3)
    c1 = [eval_triple(G_LO[m], A2, A3) + eval_triple(A1, G_LO[m], A3) + eval_triple(A1, A2, G_LO[m]) for m in range(4)]
    raw2 = [[eval_triple(G_LO[m], G_LO[n], A3) + eval_triple(G_LO[m], A2, G_LO[n]) + eval_triple(A1, G_LO[m], G_LO[n])
             for n in range(4)] for m in range(4)]
    c2 = [[(raw2[m][n] + raw2[n][m]) / 2 for n in range(4)] for m in range(4)]
    raw3 = [[[eval_triple(G_LO[m], G_LO[n], G_LO[l]) for l in range(4)] for n in range(4)] for m in range(4)]
    c3 = [[[(raw3[m][n][l] + raw3[m][l][n] + raw3[n][m][l] + raw3[n][l][m] + raw3[l][m][n] + raw3[l][n][m]) / 6
            for l in range(4)] for n in range(4)] for m in range(4)]
    tr_c2 = sum(c2[m][m] * G_METRIC[m] for m in range(4))
    tr_c3 = [sum(c3[m][m][r] * G_METRIC[m] for m in range(4)) for r in range(4)]

    return (c0, c1, c2, c3, tr_c2, tr_c3), (r1, r2, r3, s_tt, c24, neg_pv1, neg_pv2), (B1, B2, W)


def verify_16_helicity_sum_mp(p1, p2, p3, p4, p5, mt, r1_ref, r2_ref, placement, ord_, poly, r1, r2, r3, B1, B2):
    """
    Explicit 16-helicity spinor/polarization verification of S(l) at a test loop momentum l!
    Builds explicit transverse gluon polarization vectors eps_+(p; r), eps_-(p; r) satisfying
    p.eps = r.eps = 0, eps_+.eps_+^* = -1, sum_pol eps^*_mu eps_nu = P_{mu nu},
    and explicit positive/negative-energy Dirac spinors u(p3,s), v(p4,s') satisfying
    sum_s u ubar = sl(p3)+mt, sum_s' v vbar = sl(p4)-mt!
    """
    def make_pols(p, r):
        # Construct two real orthonormal spacelike transverse vectors e1, e2 orthogonal to p and r
        # In the frame where p = (E, 0, 0, +/-E) and r = (E, 0, 0, -/+E): e1 = (0,1,0,0), e2 = (0,0,1,0)!
        # General Gram-Schmidt for any lightlike p, r:
        # Build e1, e2 with e_i . p = e_i . r = 0, e_i . e_j = -delta_{ij}
        pr = mdot(p, r)
        vecs = []
        for cand in ([mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(0)],
                     [mp.mpf(0), mp.mpf(0), mp.mpf(1), mp.mpf(0)],
                     [mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(1)]):
            v = list(cand)
            vp, vr = mdot(v, p), mdot(v, r)
            v = [v[i] - (vr * p[i] + vp * r[i]) / pr for i in range(4)]
            for u in vecs:
                uv = mdot(u, v)
                v = [v[i] + uv * u[i] for i in range(4)]  # since u.u = -1
            n2 = -mdot(v, v)
            if n2 > mp.mpf("1e-10"):
                n = mp.sqrt(n2)
                vecs.append([x / n for x in v])
                if len(vecs) == 2:
                    break
        e1, e2 = vecs
        # Circular polarizations (upper components): (e1 +/- i e2)/sqrt(2)
        s2 = mp.sqrt(2)
        ep = [mp.mpc(e1[i], e2[i]) / s2 for i in range(4)]
        em = [mp.mpc(e1[i], -e2[i]) / s2 for i in range(4)]
        return [ep, em]

    def make_spinors_u(p, m):
        # In Weyl rep: u(p, s) = [[sqrt(p.sigma) xi_s], [sqrt(p.sigmabar) xi_s]]
        # Even simpler: extract 2 linearly independent columns of (sl(p)+m), orthonormalize under ubar u = 2m!
        P = madd(slash(p), mscale(I4, m))
        cols = []
        for j in range(4):
            v = [P[i][j] for i in range(4)]
            # bar(v) = v^\dagger gamma^0
            def ubar_w(a, b):
                # sum_k conj(a_k) (g0 b)_k
                gb = [b[2], b[3], b[0], b[1]]
                return sum(mp.conj(a[k]) * gb[k] for k in range(4))
            for u in cols:
                c = ubar_w(u, v) / (2 * m)
                v = [v[i] - c * u[i] for i in range(4)]
            nrm = ubar_w(v, v).real
            if nrm > mp.mpf("1e-10"):
                s = mp.sqrt(2 * m / nrm)
                cols.append([x * s for x in v])
                if len(cols) == 2:
                    break
        return cols

    def make_spinors_v(p, m):
        P = msub(slash(p), mscale(I4, m))
        cols = []
        for j in range(4):
            v = [P[i][j] for i in range(4)]
            def vbar_w(a, b):
                gb = [b[2], b[3], b[0], b[1]]
                return sum(mp.conj(a[k]) * gb[k] for k in range(4))
            for u in cols:
                c = vbar_w(u, v) / (-2 * m)
                v = [v[i] - c * u[i] for i in range(4)]
            nrm = (-vbar_w(v, v)).real
            if nrm > mp.mpf("1e-10"):
                s = mp.sqrt(2 * m / nrm)
                cols.append([x * s for x in v])
                if len(cols) == 2:
                    break
        return cols

    ep1 = make_pols(p1, r1_ref)
    ep2 = make_pols(p2, r2_ref)
    us = make_spinors_u(p3, mt)
    vs = make_spinors_v(p4, mt)

    # Test loop momentum l
    lt = [mp.mpf("0.73") * mt, mp.mpf("-1.19") * mt, mp.mpf("0.41") * mt, mp.mpf("-0.87") * mt]
    K1 = madd(slash(vadd(lt, r1)), mscale(I4, mt))
    K2 = madd(slash(vadd(lt, r2)), mscale(I4, mt))
    K3 = madd(slash(vadd(lt, r3)), mscale(I4, mt))

    # Build M_box[rho][lam] directly
    Mbox = [[mzero() for _ in range(4)] for _ in range(4)]
    for r in range(4):
        for l in range(4):
            gr = G_UP[r] if ord_ == 1 else G_UP[l]
            gl = G_UP[l] if ord_ == 1 else G_UP[r]
            mid = mmul(mmul(mmul(mmul(K1, gr), K2), gl), K3)
            acc = mzero()
            for a in range(4):
                acc = madd(acc, mmul(mmul(G_LO[a], mid), G_UP[a]))
            Mbox[r][l] = acc

    pa = p1 if placement == 1 else p2
    q = vsub(pa, p5)
    pa_q, q2 = mdot(pa, q), mdot(q, q)

    if ord_ == 1:
        ov1 = mp.mpf(1) / 18 if placement == 1 else mp.mpf(5) / 9
        ov2 = mp.mpf(5) / 9 if placement == 1 else mp.mpf(1) / 18
    else:
        ov1 = mp.mpf(5) / 9 if placement == 1 else mp.mpf(1) / 18
        ov2 = mp.mpf(1) / 18 if placement == 1 else mp.mpf(5) / 9

    def ubar_M_v(u, M, v):
        # ubar = u^\dagger g0 = [u2^*, u3^*, u0^*, u1^*]
        ub = [mp.conj(u[2]), mp.conj(u[3]), mp.conj(u[0]), mp.conj(u[1])]
        Mv = [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
        return sum(ub[i] * Mv[i] for i in range(4))

    total_16 = mp.mpc(0)
    for e1 in ep1:
        e1_lo = [G_METRIC[i] * e1[i] for i in range(4)]
        for e2 in ep2:
            e2_lo = [G_METRIC[i] * e2[i] for i in range(4)]
            # Bridge E_a (lower): [(pa.q)*eps_a_lo - pa_lo*(eps_a . q)] / q^2
            ea, eb_lo = (e1, e2_lo) if placement == 1 else (e2, e1_lo)
            ea_lo = e1_lo if placement == 1 else e2_lo
            ea_q = sum(ea_lo[i] * q[i] for i in range(4))
            Ea_lo = [(pa_q * ea_lo[i] - (G_METRIC[i] * pa[i]) * ea_q) / q2 for i in range(4)]

            # Contract B1, B2 with e1_lo, e2_lo and Mbox with Ea_lo, eb_lo
            Bc1 = mzero(); Bc2 = mzero(); Mc = mzero()
            for m in range(4):
                for n in range(4):
                    c12 = e1_lo[m] * e2_lo[n]
                    if c12:
                        Bc1 = madd(Bc1, mscale(B1[m][n], c12))
                        Bc2 = madd(Bc2, mscale(B2[m][n], c12))
                    cab = Ea_lo[m] * eb_lo[n]
                    if cab:
                        Mc = madd(Mc, mscale(Mbox[m][n], cab))
            for u in us:
                for v in vs:
                    b1v = ubar_M_v(u, Bc1, v)
                    b2v = ubar_M_v(u, Bc2, v)
                    mv = ubar_M_v(u, Mc, v)
                    total_16 += (ov1 * mp.conj(b1v) + ov2 * mp.conj(b2v)) * mv

    c0, c1, c2, c3, _, _ = poly
    poly_val = c0
    for a in range(4):
        poly_val += c1[a] * lt[a]
        for b in range(4):
            poly_val += c2[a][b] * lt[a] * lt[b]
            for c in range(4):
                poly_val += c3[a][b][c] * lt[a] * lt[b] * lt[c]
    return abs(total_16 - poly_val) / abs(poly_val)


def integrate_3t1g_methodB_mp(mt2, s_tt, c24, neg_pv1, neg_pv2, mu2, poly, r1, r2, r3, n_wb=56, n_u=56):
    c0_p, c1_p, c2_p, c3_p, tr_c2, tr_c3 = poly
    neg_q2 = neg_pv1 + neg_pv2
    sqrt_s = mp.sqrt(s_tt)
    mt = mp.sqrt(mt2)
    beta_tt = mp.sqrt(1 - 4 * mt2 / s_tt)
    wb_crit = sqrt_s * (sqrt_s - 2 * mt) / (s_tt + neg_q2)
    wb1 = mp.mpf("0.5") * wb_crit
    t_split = min(mp.mpf("0.45"), max(wb_crit * mp.mpf("1.5"), wb_crit * 3))
    eta_w = mp.mpf("0.8") * wb_crit
    eta_u = mp.mpf("0.8")
    um_crit = (mt / ((1 - wb_crit) * sqrt_s)) if neg_pv1 > 0 else (1 - mt / ((1 - wb_crit) * sqrt_s))

    xw, ww = gl01_mp(n_wb)
    xu, wu = gl01_mp(n_u)

    I0_at_0 = mp.mpc(mp.log((1 - beta_tt) / (1 + beta_tt)), mp.pi) * (2 / (s_tt * beta_tt))
    I0_f0 = I0_at_0 / c24
    a0 = c0_p

    log_mu2 = mp.log(mu2)
    log_c24 = mp.log(c24)
    ge = mp.euler
    I0_f1 = mp.mpc(0)
    for iu in range(n_u):
        x, wx = xu[iu], wu[iu]
        for side in (0, 1):
            if side == 0:
                u = mp.mpc(x / 2, eta_u * x * (1 - x) / 2)
                du = mp.mpc(mp.mpf("0.5"), eta_u * (1 - 2 * x) / 2)
            else:
                u = mp.mpc(mp.mpf("0.5") + x / 2, -eta_u * x * (1 - x) / 2)
                du = mp.mpc(mp.mpf("0.5"), -eta_u * (1 - 2 * x) / 2)
            Q0 = mt2 - u * (1 - u) * s_tt
            L0 = (log_mu2 - 2 * log_c24 - ge) + clog_neg_i0(Q0)
            I0_f1 += (wx * du) * L0 / (Q0 * c24)

    c_m1 = -a0 * I0_f0 / 2
    c_0 = -a0 * I0_f1 / 2

    def eval_phi_psi(A, Q):
        B = Q - A
        z = B / A
        if abs(z) < mp.mpf("0.05"):
            s1 = s2 = s3 = t0 = t1 = mp.mpc(0)
            zm = mp.mpc(1)
            for m in range(44):
                sgn = 1 if (m % 2 == 0) else -1
                mp1 = m + 1
                s1 += zm * (mp.mpf(sgn * mp1) / (m + 2))
                s2 += zm * (mp.mpf(sgn * mp1) / (m + 3))
                s3 += zm * (mp.mpf(sgn * mp1) / (m + 4))
                t0 += zm * (mp.mpf(sgn) / (m + 2))
                t1 += zm * (mp.mpf(sgn) / (m + 3))
                zm *= z
            invA = 1 / A
            invA2 = invA * invA
            return s1 * invA2, s2 * invA2, s3 * invA2, t0 * invA, t1 * invA
        else:
            L = clog_neg_i0(Q) - clog_neg_i0(A)
            invB = 1 / B
            invB2 = invB * invB
            invB3 = invB2 * invB
            invB4 = invB2 * invB2
            BoQ = B / Q
            p1 = (L - BoQ) * invB2
            p2 = (B - 2 * A * L + A * BoQ) * invB3
            p3 = (B * B / 2 - 2 * A * B + 3 * A * A * L - A * A * BoQ) * invB4
            q0 = (B - A * L) * invB2
            q1 = (B * B / 2 - A * B + A * A * L) * invB3
            return p1, p2, p3, q0, q1

    def eval_F_wb(wb, use_split_u, um_split, use_exact_wb0_sub):
        w = 1 - wb
        A = wb * c24
        cc0 = mt2 + w * wb * neg_pv2
        cc1 = w * wb * (neg_pv1 - neg_pv2) - w * w * s_tt
        cc2 = w * w * s_tt
        sum_sub = sum_k = sum_b = mp.mpc(0)
        omum = 1 - um_split

        # Precompute u-polynomial coefficients of s1, s2, s3, b1 ONCE per wb (exact algebra, 15x faster!)
        U0 = [wb * r2[m] + w * r3[m] for m in range(4)]
        U1 = [w * (r1[m] - r3[m]) for m in range(4)]
        s1_0 = sum(c1_p[a] * U0[a] for a in range(4))
        s1_1 = sum(c1_p[a] * U1[a] for a in range(4))
        s2_0 = s2_1 = s2_2 = mp.mpc(0)
        s3_0 = s3_1 = s3_2 = s3_3 = mp.mpc(0)
        for a in range(4):
            u0a, u1a = U0[a], U1[a]
            for b in range(4):
                u0b, u1b = U0[b], U1[b]
                c2ab = c2_p[a][b]
                u00 = u0a * u0b; u01 = u0a * u1b; u11 = u1a * u1b
                s2_0 += c2ab * u00
                s2_1 += c2ab * (2 * u01)
                s2_2 += c2ab * u11
                c3ab = c3_p[a][b]
                for c in range(4):
                    c3abc = c3ab[c]
                    u0c, u1c = U0[c], U1[c]
                    s3_0 += c3abc * (u00 * u0c)
                    s3_1 += c3abc * (3 * u00 * u1c)
                    s3_2 += c3abc * (3 * u01 * u1c)
                    s3_3 += c3abc * (u11 * u1c)
        b1_0 = -3 * sum(tr_c3[m] * U0[m] for m in range(4))
        b1_1 = -3 * sum(tr_c3[m] * U1[m] for m in range(4))

        def acc(u, wdu):
            nonlocal sum_sub, sum_k, sum_b
            Q = cc0 + u * (cc1 + u * cc2)
            omu = 1 - u
            if use_exact_wb0_sub:
                Q0 = mt2 - u * omu * s_tt
                num = mt2 + w * (u * neg_pv1 + omu * neg_pv2 + u * omu * s_tt)
                sum_sub -= wdu * num / (Q * Q0)
            else:
                sum_sub += wdu / Q
            s1 = s1_0 + u * s1_1
            s2 = s2_0 + u * (s2_1 + u * s2_2)
            s3 = s3_0 + u * (s3_1 + u * (s3_2 + u * s3_3))
            b1 = b1_0 + u * b1_1
            p1, p2, p3, q0, q1 = eval_phi_psi(A, Q)
            sum_k += wdu * (-s1 * p1 + s2 * p2 - s3 * p3)
            sum_b += wdu * (tr_c2 * q0 + b1 * q1)

        if use_split_u:
            for iu in range(n_u):
                x, wx = xu[iu], wu[iu]
                acc(mp.mpc(um_split * x, eta_u * um_split * x * (1 - x)),
                    wx * mp.mpc(um_split, eta_u * um_split * (1 - 2 * x)))
                acc(mp.mpc(um_split + omum * x, -eta_u * omum * x * (1 - x)),
                    wx * mp.mpc(omum, -eta_u * omum * (1 - 2 * x)))
        else:
            for iu in range(n_u):
                x, wx = xu[iu], wu[iu]
                acc(mp.mpc(um_split * x), mp.mpc(wx * um_split))
                acc(mp.mpc(um_split + omum * x), mp.mpc(wx * omum))

        term_sub = (a0 * sum_sub / c24) if use_exact_wb0_sub else (a0 * (w * sum_sub / c24 - I0_f0) / wb)
        return term_sub + w * (sum_k - sum_b / 2)

    def get_um_real(wb_r):
        w_r = 1 - wb_r
        c1_r = w_r * wb_r * (neg_pv1 - neg_pv2) - w_r * w_r * s_tt
        c2_r = w_r * w_r * s_tt
        return max(mp.mpf("0.05"), min(mp.mpf("0.95"), -c1_r / (2 * c2_r)))

    # Seg 1: [0, wb1] via wb = wb1 * exp(-s), s in [0, 6] U [6, 22] U [22, 120]
    for sa, sb in [(mp.mpf(0), mp.mpf(6)), (mp.mpf(6), mp.mpf(22)), (mp.mpf(22), mp.mpf(120))]:
        ds = sb - sa
        for i in range(n_wb):
            s = sa + ds * xw[i]
            wb_r = wb1 * mp.exp(-s)
            c_0 += (ww[i] * ds * wb_r) * eval_F_wb(mp.mpc(wb_r), True, get_um_real(wb_r), True)

    # Seg 2: vertical wb1 -> wb1 - i*eta_w
    um1 = get_um_real(wb1)
    for i in range(n_wb):
        wb = mp.mpc(wb1, -eta_w * xw[i])
        c_0 += (ww[i] * mp.mpc(0, -eta_w)) * eval_F_wb(wb, True, um1, False)

    # Seg 3: horizontal wb1 - i*eta_w -> t_split - i*eta_w (REAL u)
    len3 = t_split - wb1
    for i in range(n_wb):
        wb = mp.mpc(wb1 + len3 * xw[i], -eta_w)
        c_0 += (ww[i] * len3) * eval_F_wb(wb, False, um_crit, False)

    # Seg 4: vertical t_split - i*eta_w -> t_split (REAL u)
    for i in range(n_wb):
        wb = mp.mpc(t_split, -eta_w * (1 - xw[i]))
        c_0 += (ww[i] * mp.mpc(0, eta_w)) * eval_F_wb(wb, False, um_crit, False)

    # Seg 5: real [t_split, 1] (REAL u)
    len5 = 1 - t_split
    for i in range(n_wb):
        wb = mp.mpc(t_split + len5 * xw[i], 0)
        c_0 += (ww[i] * len5) * eval_F_wb(wb, False, um_crit, False)

    norm = 16 * mp.pi**2
    return c_m1 / norm, c_0 / norm


def run_mp50_verification(pt_json, out_json_path, n_wb=64, n_u=64, pairs_to_run=None):
    t0 = time.time()
    p1, p2, p3, p4, p5 = [[f2mp(c) for c in v] for v in pt_json["momenta_GeV"]]
    mt = f2mp(pt_json["mt_GeV"])
    mh = f2mp(pt_json["mh_GeV"])
    mt2, mh2 = mt * mt, mh * mh

    # Compute closed-top triangles for g1H and g2H
    tris = {}
    for pl, pa in [(1, p1), (2, p2)]:
        q = vsub(pa, p5)
        q2 = mdot(q, q)
        F, ward, furry = eval_closed_top_mp(mh2, q2, mt2, mt2, n_gl=72)
        tris[pl] = {"F": F, "ward": ward, "furry": furry}

    all_pairs = [
        ("D4813", "D4836", 1, 1),
        ("D4819", "D4842", 1, 2),
        ("D4794", "D4838", 2, 1),
        ("D4800", "D4846", 2, 2),
    ]
    if pairs_to_run is not None:
        all_pairs = [x for x in all_pairs if x[0] in pairs_to_run]

    results = {"dps": mp.mp.dps, "n_wb": n_wb, "n_u": n_u, "pairs": {}}
    for gid, partner, pl, ord_ in all_pairs:
        tp0 = time.time()
        poly, kin, (B1, B2, _) = build_born_and_poly_mp(p1, p2, p3, p4, p5, mt, p2, p1, pl, ord_)
        r1, r2, r3, s_tt, c24, neg_pv1, neg_pv2 = kin
        hel16_rel = verify_16_helicity_sum_mp(p1, p2, p3, p4, p5, mt, p2, p1, pl, ord_, poly, r1, r2, r3, B1, B2)
        I_m1, I_0 = integrate_3t1g_methodB_mp(mt2, s_tt, c24, neg_pv1, neg_pv2, mt2, poly, r1, r2, r3, n_wb=n_wb, n_u=n_u)
        phase2 = mp.mpc(0, 2)
        J_m1 = phase2 * I_m1
        J_0 = phase2 * I_0
        F = tris[pl]["F"]
        M_m1 = F[0] * J_m1
        M_0 = F[0] * J_0 + F[1] * J_m1
        results["pairs"][gid] = {
            "ids": [gid, partner],
            "placement": "g1H" if pl == 1 else "g2H",
            "ord": ord_,
            "F0": mp.nstr(F[0], 45),
            "F1": mp.nstr(F[1], 45),
            "tri_ward_resid": mp.nstr(tris[pl]["ward"], 6),
            "tri_furry_diff": mp.nstr(tris[pl]["furry"], 6),
            "hel16_projector_rel_diff": mp.nstr(hel16_rel, 6),
            "M_m1": [mp.nstr(M_m1.real, 45), mp.nstr(M_m1.imag, 45)],
            "M_0": [mp.nstr(M_0.real, 45), mp.nstr(M_0.imag, 45)],
            "J_m1": [mp.nstr(J_m1.real, 45), mp.nstr(J_m1.imag, 45)],
            "J_0": [mp.nstr(J_0.real, 45), mp.nstr(J_0.imag, 45)],
            "wall_s": round(time.time() - tp0, 3),
        }
        print(f"  [mp50] {gid}/{partner}: M_0=({mp.nstr(M_0.real, 35)}, {mp.nstr(M_0.imag, 35)}) | hel16_diff={mp.nstr(hel16_rel, 5)} | {results['pairs'][gid]['wall_s']}s", flush=True)

    results["total_wall_s"] = round(time.time() - t0, 3)
    if out_json_path:
        pathlib.Path(out_json_path).write_text(json.dumps(results, indent=2) + "\n")
    return results


if __name__ == "__main__":
    # Portable entry point (the private original read host paths here; see fixtures/investigation/PINS.json).
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import inputs
    ev = sys.argv[1] if len(sys.argv) > 1 else "authors1TeV"
    n_q = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    print(json.dumps(run_mp50_verification(inputs.point(ev), None, n_wb=n_q, n_u=n_q), indent=2))
