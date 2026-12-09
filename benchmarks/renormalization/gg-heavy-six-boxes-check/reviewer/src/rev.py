"""Independent reviewer re-derivation of the six closed-top Higgs-on-loop boxes in gg -> t tbar H.

Written from scratch by the reviewer; it imports nothing from the producer campaign.

Differences from the producer route (gg-heavy-six-boxes-independent-20261209T0500/src/boxes.py):
  * Weyl (chiral) gamma representation; NO external spinors: the top/antitop spin sums are taken as Dirac traces
    with (pslash_t + m) and (pslash_tbar - m), the open-line current is replaced by the spin-summed Born-weighted
    vector w_rho = Tr[Bbar (pt+m) gamma_rho (ptb-m)].
  * Gluon polarisations: an arbitrary orthonormal basis of the lab-transverse plane (linear by default; helicity
    vectors only for the per-gluon-helicity comparison).  sum_h conj(B_h) M_h is basis invariant.
  * D-dimensional algebra: explicit 6-dimensional Clifford algebra (8x8); the coefficient of (D-4) is read off from
    [f(6) - f(4)]/2 (exact, since the extra-dimensional contraction is linear in the number of extra dimensions).
  * Integration: primary sector decomposition of the projective Feynman-parameter integral onto [0,1]^3
    (x_l = 1), SecDec-style contour z_j = t_j - i lam t_j (1-t_j) dF/dt_j, composite Gauss-Legendre, with
    log F and log U kept separate (F - i0 sheet).
  * Mass derivative: analytic d/dM of the integrand AND true reintegration at displaced internal mass M with
    fixed external momenta, fixed spin sums (physical m), unit Yukawa and fixed mu.
Conventions (re-derived): Peskin-Schroeder rules, unit g_s and unit Yukawa (-i), fermion loop -1,
measure i*l*e^{eps gE} mu^{2eps} int d^Dk/(i pi^{D/2}), l = 1/(16 pi^2), HV with Tr 1 = 4.
R = sum_{pol,spin,col} conj(B) M / sum |B|^2.
"""
import itertools
import math
import os

import numpy as np
import multiprocessing as mp

PI = math.pi
GE = 0.5772156649015328606
Z2 = PI ** 2 / 6
Z3 = 1.2020569031595942854
LOOP = 1 / (16 * PI ** 2)
NO = 4  # eps orders 0..3
ETA = np.array([1., -1, -1, -1, -1, -1])

# ------------------------------------------------------------------ Clifford algebra (Weyl rep, then 6D)
s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]], complex)
sz = np.array([[1, 0], [0, -1]], complex)
z2 = np.zeros((2, 2), complex)
g4 = [np.block([[z2, s0], [s0, z2]])] + [np.block([[z2, s], [-s, z2]]) for s in (sx, sy, sz)]
g5 = 1j * g4[0] @ g4[1] @ g4[2] @ g4[3]
I4 = np.eye(4, dtype=complex)
# 6D: Gamma^mu = gamma^mu x 1 (mu<4), Gamma^4 = gamma5 x i sx, Gamma^5 = gamma5 x i sy
G6 = [np.kron(g, s0) for g in g4] + [np.kron(g5, 1j * sx), np.kron(g5, 1j * sy)]
I8 = np.eye(8, dtype=complex)


def check_clifford():
    err = 0
    for a in range(6):
        for b in range(6):
            ac = G6[a] @ G6[b] + G6[b] @ G6[a]
            err = max(err, np.max(np.abs(ac - 2 * (ETA[a] if a == b else 0) * I8)))
    return float(err)


def dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def sl(v):
    return g4[0] * v[0] - g4[1] * v[1] - g4[2] * v[2] - g4[3] * v[3]


def emb(X):
    return np.kron(X, s0)


def bar(G):
    return g4[0] @ G.conj().T @ g4[0]


# ------------------------------------------------------------------ colour (own construction)
def su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][[0, 1], [1, 0]] = 1
    l[1][0, 1], l[1][1, 0] = -1j, 1j
    l[2][0, 0], l[2][1, 1] = 1, -1
    l[3][[0, 2], [2, 0]] = 1
    l[4][0, 2], l[4][2, 0] = -1j, 1j
    l[5][[1, 2], [2, 1]] = 1
    l[6][1, 2], l[6][2, 1] = -1j, 1j
    l[7] = np.diag([1, 1, -2]) / math.sqrt(3)
    return l / 2


T = su3()
# [T^a,T^b] = i f^{abc} T^c  ->  f^{abc} = -2i Tr([T^a,T^b] T^c)
F3 = np.real(-2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T)))
CB = {'ab': np.einsum('aij,bjk->abik', T, T), 'ba': np.einsum('bij,ajk->abik', T, T),
      'f': np.einsum('abc,cik->abik', F3, T)}


def loop_col(gl_order):
    """gl_order: gluon labels along the trace in matrix order, e.g. ['c','a','b'] -> Tr(T^c T^a T^b) T^c_{ik}."""
    lab = {'a': 0, 'b': 1, 'c': 2}
    tr = np.zeros((8, 8, 8), complex)
    for A, Bc, C in itertools.product(range(8), repeat=3):
        idx = [0, 0, 0]
        idx[lab[gl_order[0]]], idx[lab[gl_order[1]]], idx[lab[gl_order[2]]] = A, Bc, C
        tr[tuple(idx)] = np.trace(T[A] @ T[Bc] @ T[C])
    return np.einsum('abc,cik->abik', tr, T)


def ov(X, Y):
    return complex(np.sum(np.conj(X) * Y))


# ------------------------------------------------------------------ kinematics, pols
class Ev:
    def __init__(self, mom, m, mu2, pol='linear'):
        self.p1, self.p2, self.pt, self.ptb, self.pH = [np.array(p, float) for p in mom]
        self.m, self.mu2 = m, mu2
        self.Q = self.pt + self.ptb
        self.Q2 = dot(self.Q, self.Q)
        self.s = dot(self.p1 + self.p2, self.p1 + self.p2)
        self.pols1 = self.transverse(self.p1, pol)
        self.pols2 = self.transverse(self.p2, pol)

    @staticmethod
    def transverse(p, pol):
        k = p[1:] / np.linalg.norm(p[1:])
        th, ph = math.acos(max(-1, min(1, k[2]))), math.atan2(k[1], k[0])
        et = np.array([0, math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
        ep = np.array([0, -math.sin(ph), math.cos(ph), 0.])
        if pol == 'gaugeshift':  # control: physical states shifted by multiples of the gluon momentum
            a = 0.3711
            b = [math.cos(a) * et + math.sin(a) * ep, -math.sin(a) * et + math.cos(a) * ep]
            pn = p / np.linalg.norm(p[1:])
            return [b[0] + 0.37 * pn, b[1] - 0.21 * pn]
        if pol == 'linear':
            # rotate the basis by an arbitrary angle (basis independence of the spin sum)
            a = 0.3711
            return [math.cos(a) * et + math.sin(a) * ep, -math.sin(a) * et + math.cos(a) * ep]
        return [(et + 1j * h * ep) / math.sqrt(2) for h in (-1, 1)]


def born_dirac(ev, e1, e2, m):
    """Dirac matrices (between ubar(pt) and v(ptb)) of i*M_Born per colour structure ab, ba, f."""
    q = {'a': ev.p1, 'b': ev.p2, 'H': -ev.pH}
    V = {'a': sl(e1), 'b': sl(e2), 'H': I4}
    out = {'ab': np.zeros((4, 4), complex), 'ba': np.zeros((4, 4), complex), 'f': np.zeros((4, 4), complex)}
    for X, Y, Z in itertools.permutations('abH'):
        P1 = ev.pt - q[X]
        P2 = P1 - q[Y]
        mat = V[X] @ (sl(P1) + m * I4) @ V[Y] @ (sl(P2) + m * I4) @ V[Z] / ((dot(P1, P1) - m * m) * (dot(P2, P2) - m * m))
        key = 'ab' if [c for c in (X, Y, Z) if c != 'H'] == ['a', 'b'] else 'ba'
        out[key] += -1j * mat
    qq = -(ev.p1 + ev.p2)
    V3 = dot(e1, e2) * (ev.p1 - ev.p2) + e2 * dot(ev.p2 - qq, e1) + e1 * dot(qq - ev.p1, e2)
    Ps, Ph = ev.pt - ev.p1 - ev.p2, ev.pt + ev.pH
    out['f'] += (sl(V3) @ (sl(Ps) + m * I4) / (dot(Ps, Ps) - m * m) + (sl(Ph) + m * I4) @ sl(V3) / (dot(Ph, Ph) - m * m)) / ev.s
    return out


def jc_dirac(ev, e1, e2, m):
    trans = dot(e1, e2) - 2 * dot(e1, ev.p2) * dot(e2, ev.p1) / ev.s
    G = sl(trans * (ev.p1 - ev.p2) / ev.s)
    Ps, Ph = ev.pt - ev.p1 - ev.p2, ev.pt + ev.pH
    return {'f': G @ (sl(Ps) + m * I4) / (dot(Ps, Ps) - m * m) + (sl(Ph) + m * I4) @ G / (dot(Ph, Ph) - m * m)}


def spin_trace(ev, Gk, Gl):
    """sum_spins conj(ubar Gk v) (ubar Gl v) = Tr[bar(Gk) (pt+m) Gl (ptb-m)]."""
    return np.trace(bar(Gk) @ (sl(ev.pt) + ev.m * I4) @ Gl @ (sl(ev.ptb) - ev.m * I4))


def w_vec(ev, Gk):
    """w_rho (lower index) = Tr[bar(Gk)(pt+m) gamma_rho (ptb-m)]; returns slash-ready matrix sum_rho w_rho gamma^rho."""
    A = (sl(ev.ptb) - ev.m * I4) @ bar(Gk) @ (sl(ev.pt) + ev.m * I4)
    wl = np.array([np.trace(A @ g4[r]) * (1 if r == 0 else -1) for r in range(4)])  # gamma_rho = eta gamma^rho
    return sum(wl[r] * g4[r] for r in range(4))


GRAPHS = [('c',) + p for p in itertools.permutations('abH')]


def graph_name(g):
    return ''.join(g)


def setup(ev, target='born', pols=None, colour='physical'):
    """Return per graph: (rvec, list over pol combos of vertex matrices) and the target norm sum|target|^2.
    target='born' projects on the Born; 'jc' projects on J_c."""
    combos = list(itertools.product(range(2), range(2))) if pols is None else pols
    cols = {graph_name(g): loop_col([x for x in g if x != 'H']) for g in GRAPHS}
    if colour == 'uniform_f':  # Furry control: same colour structure for every graph -> colour-stripped kinematics
        cols = {k: CB['f'] for k in cols}
    qin = {'c': -ev.Q, 'a': ev.p1, 'b': ev.p2, 'H': -ev.pH}
    data = {}
    norm = 0.0
    bnorm = 0.0
    for g in GRAPHS:
        q = [qin[x] for x in g]
        # k_3 = k, k_j = k_{j+1} + q_{j+1}
        r = [None] * 4
        r[3] = np.zeros(4)
        for j in (2, 1, 0):
            r[j] = r[j + 1] + q[j + 1]
        data[graph_name(g)] = {'r': r, 'V': []}
    for (i1, i2) in combos:
        e1, e2 = ev.pols1[i1], ev.pols2[i2]
        Bd = born_dirac(ev, e1, e2, ev.m)
        Td = Bd if target == 'born' else jc_dirac(ev, e1, e2, ev.m)
        for k1, k2 in itertools.product(Td, Td):
            norm += (ov(CB[k1], CB[k2]) * spin_trace(ev, Td[k1], Td[k2])).real
        for k1, k2 in itertools.product(Bd, Bd):
            bnorm += (ov(CB[k1], CB[k2]) * spin_trace(ev, Bd[k1], Bd[k2])).real
        ws = {k: w_vec(ev, Td[k]) for k in Td}
        for g in GRAPHS:
            col = cols[graph_name(g)]
            Vc = sum(ov(CB[k], col) * ws[k] for k in Td) / ev.Q2
            Vm = {'c': Vc, 'a': sl(e1), 'b': sl(e2), 'H': I4}
            data[graph_name(g)]['V'].append([Vm[x] for x in g])
    return data, norm, bnorm


# ------------------------------------------------------------------ numerator coefficient tensors
def numerators(V, r, M):
    """For vertex matrices V[0..3] and shifts r: coefficient tensors
       C0[i0,i1,i2,i3]: N0(xh) = sum C0 xh_i0 xh_i1 xh_i2 xh_i3   (rank-0 trace, xh on simplex)
       dC0: d/dM of the same (numerator mass only)
       C2[pair](ia,ib): 4-dim contraction of l^mu l^nu -> g^{mu nu} at the pair; E2: coefficient of (D-4)
       dC2, dE2: their numerator-mass derivatives."""
    K = [[sl(r[j] - r[i]) + M * I4 for i in range(4)] for j in range(4)]
    C0 = np.zeros((4,) * 4, complex)
    dC0 = np.zeros((4,) * 4, complex)
    # prefix products for efficiency
    for ix in itertools.product(range(4), repeat=4):
        mats = [K[j][ix[j]] for j in range(4)]
        C0[ix] = np.trace(V[0] @ mats[0] @ V[1] @ mats[1] @ V[2] @ mats[2] @ V[3] @ mats[3])
        d = 0
        for jj in range(4):
            mm = list(mats)
            mm[jj] = I4
            d += np.trace(V[0] @ mm[0] @ V[1] @ mm[1] @ V[2] @ mm[2] @ V[3] @ mm[3])
        dC0[ix] = d
    V8 = [emb(v) for v in V]
    K8 = [[emb(K[j][i]) for i in range(4)] for j in range(4)]
    pairs = list(itertools.combinations(range(4), 2))
    C2 = np.zeros((6, 4, 4), complex)
    E2 = np.zeros((6, 4, 4), complex)
    dC2 = np.zeros((6, 4, 4), complex)
    dE2 = np.zeros((6, 4, 4), complex)
    for pi_, (j, jp) in enumerate(pairs):
        oth = [k for k in range(4) if k not in (j, jp)]
        for ia, ib in itertools.product(range(4), repeat=2):
            def contr(slotmat):
                f4 = f6 = 0
                for mu in range(6):
                    seq = []
                    for k in range(4):
                        seq.append(V8[k])
                        if k == j:
                            seq.append(G6[mu])
                        elif k == jp:
                            seq.append(G6[mu] * ETA[mu])
                        else:
                            seq.append(slotmat[k])
                    P = I8
                    for s_ in seq:
                        P = P @ s_
                    t = np.trace(P) / 2
                    f6 += t
                    if mu < 4:
                        f4 += t
                return f4, (f6 - f4) / 2
            sm = {oth[0]: K8[oth[0]][ia], oth[1]: K8[oth[1]][ib]}
            a, b = contr(sm)
            C2[pi_, ia, ib] = a
            E2[pi_, ia, ib] = b
            da = db = 0
            for kk in oth:
                sm2 = dict(sm)
                sm2[kk] = I8
                x, y = contr(sm2)
                da += x
                db += y
            dC2[pi_, ia, ib] = da
            dE2[pi_, ia, ib] = db
    # collapse pairs: N2(xh) = sum_{ia,ib} xh_ia xh_ib sum_pair C2
    return C0, dC0, C2.sum(0), E2.sum(0), dC2.sum(0), dE2.sum(0)


# ------------------------------------------------------------------ sector-decomposed parametric integration
def comp_rule(panels, k):
    t = 0.5 - 0.5 * np.cos(np.pi * np.linspace(0, 1, panels + 1))
    x, w = np.polynomial.legendre.leggauss(k)
    xs = np.concatenate([a + (b - a) * (x + 1) / 2 for a, b in zip(t[:-1], t[1:])])
    ws = np.concatenate([(b - a) * w / 2 for a, b in zip(t[:-1], t[1:])])
    return xs, ws


def _sector_chunk(args):
    (A, M, mu2, lam, sector, u1, w1, t, w, nums, sheet) = args
    # nums: list of (C0, dC0, C2, E2, dC2, dE2) per numerator set
    t2, t3 = np.meshgrid(t, t, indexing='ij')
    W = (w1 * w[:, None] * w[None, :]).ravel()
    tt = np.stack([np.full(t2.size, u1), t2.ravel(), t3.ravel()], 1)  # real cube point
    n = len(W)
    free = [i for i in range(4) if i != sector]
    x = np.ones((n, 4))
    x[:, free] = tt
    g = 2 * x @ A  # dF/dx
    gf = g[:, free]
    h = tt * (1 - tt)
    zf = tt - 1j * sheet * lam * h * gf
    # Jacobian dz_j/dt_k = delta_jk - i lam [ (1-2t_j) g_j delta_jk + h_j 2 A_jk ]
    Af = A[np.ix_(free, free)]
    J = -1j * sheet * lam * (h[:, :, None] * 2 * Af[None])
    J[:, range(3), range(3)] += 1 - 1j * sheet * lam * (1 - 2 * tt) * gf
    det = (J[:, 0, 0] * (J[:, 1, 1] * J[:, 2, 2] - J[:, 1, 2] * J[:, 2, 1])
           - J[:, 0, 1] * (J[:, 1, 0] * J[:, 2, 2] - J[:, 1, 2] * J[:, 2, 0])
           + J[:, 0, 2] * (J[:, 1, 0] * J[:, 2, 1] - J[:, 1, 1] * J[:, 2, 0]))
    z = np.ones((n, 4), complex)
    z[:, free] = zf
    U = z.sum(1)
    Fz = np.einsum('pi,ij,pj->p', z, A, z)
    imF_max = float(np.max(Fz.imag * sheet))  # should be <= 0 (sheet=+1 means -i0)
    xh = z / U[:, None]
    logD = np.log(Fz) - 2 * np.log(U) - math.log(mu2)  # log(Delta/mu^2) with Delta = F/U^2 on the F - i0 sheet
    D = np.exp(logD) * mu2
    base = W * det / U ** 4  # simplex measure (projective, degree -4)
    ser = np.empty((n, NO), complex)
    ser[:, 0] = 1
    for k in range(1, NO):
        ser[:, k] = ser[:, k - 1] * (-logD) / k
    pw = np.empty((n, 4, 5), complex)
    pw[:, :, 0] = 1
    for k in range(1, 5):
        pw[:, :, k] = pw[:, :, k - 1] * xh
    x4 = pw[:, 0, E4[:, 0]] * pw[:, 1, E4[:, 1]] * pw[:, 2, E4[:, 2]] * pw[:, 3, E4[:, 3]]
    x2 = pw[:, 0, E2x[:, 0]] * pw[:, 1, E2x[:, 1]] * pw[:, 2, E2x[:, 2]] * pw[:, 3, E2x[:, 3]]
    # fields: Delta^{-2}, Delta^{-3}, Delta^{-1}, Delta^{-2} for rank-2
    w2 = base / D ** 2
    w3 = base / D ** 3
    w1_ = base / D
    out = []
    for (C0, dC0, C2, E2, dC2, dE2) in nums:
        n0 = x4 @ sym4(C0)
        dn0 = x4 @ sym4(dC0)
        n2 = x2 @ sym2(C2)
        e2 = x2 @ sym2(E2)
        dn2 = x2 @ sym2(dC2)
        de2 = x2 @ sym2(dE2)
        cols = np.stack([n0 * w2, n2 * w1_, e2 * w1_, dn0 * w2, n0 * w3, dn2 * w1_, de2 * w1_, n2 * w2, e2 * w2], 1)
        out.append(cols.T @ ser)  # (9, NO)
    return np.array(out), imF_max


_POOL = None

# symmetric monomial bases (exponent vectors) and symmetrisation of full index tensors
E4 = np.array([e for e in itertools.product(range(5), repeat=4) if sum(e) == 4])
E2x = np.array([e for e in itertools.product(range(3), repeat=4) if sum(e) == 2])
_I4 = {tuple(e): i for i, e in enumerate(E4)}
_I2 = {tuple(e): i for i, e in enumerate(E2x)}
_MAP4 = np.array([_I4[tuple(np.bincount(ix, minlength=4))] for ix in itertools.product(range(4), repeat=4)])
_MAP2 = np.array([_I2[tuple(np.bincount(ix, minlength=4))] for ix in itertools.product(range(4), repeat=2)])


def sym4(C):
    out = np.zeros(len(E4), complex)
    np.add.at(out, _MAP4, C.ravel())
    return out


def sym2(C):
    out = np.zeros(len(E2x), complex)
    np.add.at(out, _MAP2, C.ravel())
    return out


def pool(n):
    global _POOL
    if _POOL is None:
        _POOL = mp.get_context('fork').Pool(n)
    return _POOL


def Amat(r, M):
    s = np.array([[dot(r[i] - r[j], r[i] - r[j]) for j in range(4)] for i in range(4)])
    return M * M - 0.5 * s


def integrate(r, M, mu2, nums, panels, k, lam0, nproc, sheet=1):
    A = Amat(r, M)
    lam = lam0 / np.max(np.abs(A))
    t, w = comp_rule(panels, k)
    jobs = [(A, M, mu2, lam, sec, t[i], w[i], t, w, nums, sheet) for sec in range(4) for i in range(len(t))]
    res = pool(nproc).map(_sector_chunk, jobs, chunksize=1)
    tot = sum(r_[0] for r_ in res)
    return tot, max(r_[1] for r_ in res)


def smul(a, b):
    return np.array([sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(NO)])


def shift(a):  # multiply series by eps
    return np.concatenate([[0], a[:-1]])


# e^{eps gE} Gamma(1+eps) = 1 + z2/2 eps^2 - z3/3 eps^3 + O(eps^4)
GP = np.array([1.0, 0.0, Z2 / 2, -Z3 / 3])


def assemble(I, M):
    """I: (9, NO) parametric series -> (central, analytic dM, rational(-2eps) part of central, numerator-dM part)."""
    P0, P2, Q2, dP0, P0_3, dP2, dQ2, P2_2, Q2_2 = I
    # central: (1+eps) P0 - 1/2 (P2 - 2 eps Q2)
    cen_4 = P0 + shift(P0) - 0.5 * P2
    cen_rat = shift(Q2)  # -1/2 * (-2 eps Q2) = + eps Q2
    cen = cen_4 + cen_rat
    # d/dM: numerator part + denominator part: d Delta^{-n-eps}/dM = -(n+eps) 2M Delta^{-n-1-eps}
    num = dP0 + shift(dP0) - 0.5 * (dP2 - 2 * shift(dQ2))
    # (1+eps) * d/dM Delta^{-2-eps} = (1+eps) * (-(2+eps) 2M) Delta^{-3-eps}
    t3 = -2 * M * (2 * P0_3 + shift(P0_3))
    den = t3 + shift(t3)
    # -1/2 * d/dM Delta^{-1-eps} (N2 - 2 eps E2) = -1/2 * (-(1+eps) 2M) Delta^{-2-eps} (...)
    t2 = -2 * M * (P2_2 + shift(P2_2)) - 2 * M * (-2) * (shift(Q2_2) + shift(shift(Q2_2)))
    den = den - 0.5 * t2
    pref = 1j * LOOP
    return {k: pref * smul(GP, v) for k, v in (('central', cen), ('central_rational_eps_dim', cen_rat),
                                                ('central_4dim', cen_4), ('dM', num + den),
                                                ('dM_numerator', num), ('dM_denominator', den))}
