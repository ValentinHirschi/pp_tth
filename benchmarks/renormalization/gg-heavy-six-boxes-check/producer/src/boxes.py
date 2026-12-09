"""Independent one-loop gg -> t tbar H closed-top boxes with the Higgs on the loop.

Six graphs: closed top loop with vertices {g1, g2, H, g*}, g* -> t tbar on the open line.
Method (no reduction, no master integrals):
  * Dirac-representation 4x4 gamma matrices, helicity spinors, explicit SU(3) colour arrays.
  * Feynman parameters for the four loop propagators, analytic l-integration in D = 4 - 2 eps:
        int_norm N / prod D_j = e^{eps gE} Gamma(1+eps) (mu^2)^eps
            * int_simplex [ (1+eps) N0 Delta^{-2-eps} - 1/2 N2_D Delta^{-1-eps} ]
    with N2_D the D-dimensional contraction l^mu l^nu -> l^2 g^{mu nu}/D (the 1/D cancels);
    the (-2eps)-dimensional part of g^{mu nu} is evaluated exactly by anticommutation
    (gamma_eps X gamma_eps = (-2eps) * gamma5 X gamma5 for 4-dim X).  HV: external states 4-dim,
    Tr 1 = 4.  The rational terms come out of the (1+eps) and the -2eps pieces exactly.
  * Physical sheet: M^2 -> M^2 - i0, i.e. Delta - i0, implemented by the projective contour
        z_j = x_j - i lam x_j (g_j - x.g),   g = grad Delta,
    for which Im Delta = -lam * Var_x(g) <= 0 exactly (Delta quadratic); lam is varied.
  * Mass derivative D = m d/dM at M = m with external states, momenta, Yukawa (unit), mu fixed:
    analytic d/dM of the parametric integrand (numerator M and Delta), cross-checked by
    true reintegration at displaced masses.
Measure: amplitude = i l (l = 1/16pi^2) * e^{eps gE} mu^{2eps} int d^Dk/(i pi^{D/2}) ..., unit g_s,
unit Yukawa (vertex -i), Feynman rules of Peskin-Schroeder (quark vertex +i g gamma T, triple
gluon g f [..]), fermion loop -1.  All projections are sum_{hel,col} conj(B) M / sum |B|^2.
"""
import itertools
import math

import numpy as np

PI = math.pi
GE = 0.57721566490153286061
Z2 = PI**2 / 6
Z3 = 1.2020569031595942854
LOOP = 1.0 / (16 * PI**2)
NORD = 4  # eps orders kept in parametric series (0..3)

# ---------------------------------------------------------------- Dirac algebra
I2 = np.eye(2, dtype=complex)
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex),
       np.array([[1, 0], [0, -1]], complex)]
Z22 = np.zeros((2, 2), complex)
G0 = np.block([[I2, Z22], [Z22, -I2]])
GAM = [G0] + [np.block([[Z22, s], [-s, Z22]]) for s in SIG]  # gamma^mu (upper index)
G5 = 1j * GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
ID4 = np.eye(4, dtype=complex)
METRIC = np.array([1.0, -1.0, -1.0, -1.0])


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash(v):
    """gamma^mu v_mu for a contravariant 4-vector v (complex allowed)."""
    return GAM[0] * v[0] - GAM[1] * v[1] - GAM[2] * v[2] - GAM[3] * v[3]


def helicity_chi(p, lam):
    px, py, pz = p[1], p[2], p[3]
    pa = math.sqrt(px * px + py * py + pz * pz)
    th = math.acos(max(-1.0, min(1.0, pz / pa)))
    ph = math.atan2(py, px)
    if lam > 0:
        return np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)], complex)
    return np.array([-np.exp(-1j * ph) * math.sin(th / 2), math.cos(th / 2)], complex)


def u_spinor(p, m, lam):
    E = p[0]
    chi = helicity_chi(p, lam)
    return np.concatenate([math.sqrt(E + m) * chi, (1 if lam > 0 else -1) * math.sqrt(E - m) * chi])


def v_spinor(p, m, lam):
    # gamma5 u(p) solves (pslash + m) v = 0; spin label is a convention (summed over).
    return G5 @ u_spinor(p, m, lam)


def gluon_pol(p, lam):
    px, py, pz = p[1], p[2], p[3]
    pa = math.sqrt(px * px + py * py + pz * pz)
    th = math.acos(max(-1.0, min(1.0, pz / pa)))
    ph = math.atan2(py, px)
    e1 = np.array([0, math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
    e2 = np.array([0, -math.sin(ph), math.cos(ph), 0.0])
    return (e1 + 1j * lam * e2) / math.sqrt(2)


# ---------------------------------------------------------------- colour
def gell_mann():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / math.sqrt(3)
    return l / 2


T = gell_mann()
FABC = np.real(-2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T)))
COL_AB = np.einsum('aij,bjk->abik', T, T)       # (T^a T^b)_{ik}
COL_BA = np.einsum('bij,ajk->abik', T, T)       # (T^b T^a)_{ik}
COL_F = np.einsum('abc,cik->abik', FABC, T)     # f^{abc} T^c_{ik}


def loop_colour(order):
    """order: tuple of gluon labels along the trace starting with 'c' (g*), e.g. ('c','a','b')."""
    idx = {'a': 'a', 'b': 'b', 'c': 'c'}
    sub = ','.join(f'{idx[o]}{"pqrs"[k]}{"pqrs"[(k + 1) % len(order)]}' for k, o in enumerate(order))
    tr = np.einsum(sub + '->' + ''.join(order), *([T] * len(order)))
    # reorder axes to (a,b,c)
    perm = [order.index(x) for x in 'abc']
    tr = np.transpose(tr, perm)
    return np.einsum('abc,cik->abik', tr, T)


# ---------------------------------------------------------------- event and states
class Event:
    def __init__(self, mom, m, mu2):
        self.p1, self.p2, self.pt, self.ptb, self.pH = [np.array(p, float) for p in mom]
        self.m = m
        self.mu2 = mu2
        self.Q = self.pt + self.ptb
        self.hels = list(itertools.product((-1, 1), repeat=4))  # (g1, g2, t, tbar)
        self.states = []
        for h1, h2, ht, htb in self.hels:
            e1 = gluon_pol(self.p1, h1)
            e2 = gluon_pol(self.p2, h2)
            u = u_spinor(self.pt, m, ht)
            v = v_spinor(self.ptb, m, htb)
            ubar = u.conj() @ G0
            self.states.append((e1, e2, ubar, v))

    def checks(self):
        out = {}
        out['p_cons'] = float(np.max(np.abs(self.p1 + self.p2 - self.pt - self.ptb - self.pH)))
        e1, e2, ubar, v = self.states[5]
        out['dirac_u'] = float(np.max(np.abs(ubar @ (slash(self.pt) - self.m * ID4))))
        out['dirac_v'] = float(np.max(np.abs((slash(self.ptb) + self.m * ID4) @ v)))
        out['transverse'] = float(abs(mdot(e1, self.p1)) + abs(mdot(e2, self.p2)))
        return out


# ---------------------------------------------------------------- Born
def born(ev, M=None, eps1_override=None):
    """Return list over helicities of colour arrays (8,8,3,3) of i*M_Born (unit couplings)."""
    M = ev.m if M is None else M
    res = []
    for hidx, (e1, e2, ubar, v) in enumerate(ev.states):
        if eps1_override is not None:
            e1 = eps1_override
        Vs = {'a': (slash(e1), ev.p1), 'b': (slash(e2), ev.p2), 'H': (ID4, -ev.pH)}
        amp = np.zeros((8, 8, 3, 3), complex)
        for order in itertools.permutations(['a', 'b', 'H']):
            mat = ID4.copy()
            P = ev.pt.copy()
            for k, lab in enumerate(order):
                V, q = Vs[lab]
                mat = mat @ V
                P = P - q
                if k < 2:
                    mat = mat @ (slash(P) + M * ID4) / (mdot(P, P) - M * M)
            val = ubar @ mat @ v
            gl = [o for o in order if o != 'H']
            col = COL_AB if gl == ['a', 'b'] else COL_BA
            amp += -1j * val * col
        # s-channel: triple-gluon vertex (a,mu,p1),(b,nu,p2),(c,rho,-(p1+p2))
        q = -(ev.p1 + ev.p2)
        V3 = mdot(e1, e2) * (ev.p1 - ev.p2) + e2 * mdot(ev.p2 - q, e1) + e1 * mdot(q - ev.p1, e2)
        s = mdot(ev.p1 + ev.p2, ev.p1 + ev.p2)
        G = slash(V3)  # gamma^sigma g_{sigma rho} V3^rho
        Ps = ev.pt - (ev.p1 + ev.p2)  # g* first then H
        val1 = ubar @ G @ (slash(Ps) + M * ID4) @ v / (mdot(Ps, Ps) - M * M)
        Ph = ev.pt + ev.pH  # H first then g*
        val2 = ubar @ (slash(Ph) + M * ID4) @ G @ v / (mdot(Ph, Ph) - M * M)
        # factors: (i g)(g f)(-i/s)(-i)(i) = 1 ; the -i/s: (-i)*... collected -> 1/s
        amp += (val1 + val2) / s * COL_F
        res.append(amp)
    return res


def born_schannel(ev, M=None):
    M = ev.m if M is None else M
    res = []
    for (e1, e2, ubar, v) in ev.states:
        q = -(ev.p1 + ev.p2)
        V3 = mdot(e1, e2) * (ev.p1 - ev.p2) + e2 * mdot(ev.p2 - q, e1) + e1 * mdot(q - ev.p1, e2)
        s = mdot(ev.p1 + ev.p2, ev.p1 + ev.p2)
        G = slash(V3)
        Ps = ev.pt - (ev.p1 + ev.p2)
        val1 = ubar @ G @ (slash(Ps) + M * ID4) @ v / (mdot(Ps, Ps) - M * M)
        Ph = ev.pt + ev.pH
        val2 = ubar @ (slash(Ph) + M * ID4) @ G @ v / (mdot(Ph, Ph) - M * M)
        res.append((val1 + val2) / s * COL_F)
    return res


# ---------------------------------------------------------------- parametric integrals
def gauss_legendre(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


MONO4 = [a for a in itertools.product(range(5), repeat=4) if sum(a) == 4]
MONO2 = [a for a in itertools.product(range(3), repeat=4) if sum(a) == 2]
IDX4 = {a: i for i, a in enumerate(MONO4)}
IDX2 = {a: i for i, a in enumerate(MONO2)}


def multiset(ix):
    a = [0, 0, 0, 0]
    for i in ix:
        a[i] += 1
    return tuple(a)


def param_integrals(rvec, M, mu2, n=64, lam0=0.5, sheet=-1, chunk=200000):
    """Return F[(npow, deg)] -> array (nmono, NORD) of
        int_simplex z^alpha Delta^{-npow} (-log(Delta/mu2))^k / k!   (Delta - i0 if sheet=-1)
    for (npow,deg) in (2,4),(1,2),(3,4),(2,2)."""
    r = np.array(rvec)
    s = np.array([[mdot(r[i] - r[j], r[i] - r[j]) for j in range(4)] for i in range(4)])
    A = M * M - 0.5 * s
    np.fill_diagonal(A, M * M)
    lam = lam0 / np.max(np.abs(A)) * (-sheet)
    t, w = gauss_legendre(n)
    U1, U2, U3 = np.meshgrid(t, t, t, indexing='ij')
    W = (w[:, None, None] * w[None, :, None] * w[None, None, :]).ravel()
    U1, U2, U3 = U1.ravel(), U2.ravel(), U3.ravel()
    x1 = U1
    x2 = (1 - U1) * U2
    x3 = (1 - U1) * (1 - U2) * U3
    x4 = (1 - U1) * (1 - U2) * (1 - U3)
    jac_u = (1 - U1) ** 2 * (1 - U2)
    X = np.stack([x1, x2, x3, x4], axis=1)
    keys = [(2, 4), (1, 2), (3, 4), (2, 2)]
    F = {k: np.zeros((len(MONO4) if k[1] == 4 else len(MONO2), NORD), complex) for k in keys}
    E = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]], float)
    m4 = np.array(MONO4)
    m2 = np.array(MONO2)
    for c0 in range(0, len(W), chunk):
        x = X[c0:c0 + chunk]
        g = 2 * x @ A
        D0 = np.einsum('pi,pi->p', x, g) / 2  # Delta(x)
        xg = 2 * D0
        v = x * (g - xg[:, None])
        z = x - 1j * lam * v
        # dv/dx
        dv = np.zeros((len(x), 4, 4))
        for j in range(4):
            dv[:, j, j] += g[:, j] - xg
        dv += x[:, :, None] * (2 * A[None, :, :] - 2 * g[:, None, :])
        dz = np.eye(4)[None] - 1j * lam * dv
        J = (dz @ E)[:, :3, :]
        detJ = np.linalg.det(J)
        Dz = np.einsum('pi,ij,pj->p', z, A, z)
        wt = W[c0:c0 + chunk] * jac_u[c0:c0 + chunk] * detJ
        L = -np.log(Dz / mu2)
        series = [np.ones_like(L)]
        for k in range(1, NORD):
            series.append(series[-1] * L / k)
        series = np.stack(series, axis=1)  # (p, NORD)
        z4 = np.prod(z[:, None, :] ** m4[None], axis=2)
        z2 = np.prod(z[:, None, :] ** m2[None], axis=2)
        for (npow, deg) in keys:
            base = wt * Dz ** (-npow)
            zz = z4 if deg == 4 else z2
            F[(npow, deg)] += np.einsum('pm,pk->mk', zz * base[:, None], series)
    return F


# ---------------------------------------------------------------- box numerators
def box_diagrams():
    """Six graphs: trace order (g*, X, Y, Z) with (X,Y,Z) a permutation of (a, b, H)."""
    return [('c',) + perm for perm in itertools.permutations(['a', 'b', 'H'])]


def numerator_coeffs(Vmats, rvec, M):
    """Coefficients of N0 (deg 4) and N2 (deg 2; 4-dim part and eps-part coefficient) and dM.
    Trace Tr[V0 S0 V1 S1 V2 S2 V3 S3], S_j = sum_i x_i (Rslash_ji + M)."""
    r = np.array(rvec)
    Smat = np.zeros((4, 4, 4, 4), complex)  # [j][i]
    for j in range(4):
        for i in range(4):
            Smat[j, i] = slash(r[j] - r[i]) + M * ID4
    c4 = np.zeros(len(MONO4), complex)
    dc4 = np.zeros(len(MONO4), complex)
    for ix in itertools.product(range(4), repeat=4):
        mats = [Smat[j, ix[j]] for j in range(4)]
        prod = Vmats[0] @ mats[0] @ Vmats[1] @ mats[1] @ Vmats[2] @ mats[2] @ Vmats[3] @ mats[3]
        c4[IDX4[multiset(ix)]] += np.trace(prod)
        d = 0
        for jj in range(4):
            mm = list(mats)
            mm[jj] = ID4
            d += np.trace(Vmats[0] @ mm[0] @ Vmats[1] @ mm[1] @ Vmats[2] @ mm[2] @ Vmats[3] @ mm[3])
        dc4[IDX4[multiset(ix)]] += d
    # rank-2: l at propagators j<jp
    c2a = np.zeros(len(MONO2), complex)
    c2b = np.zeros(len(MONO2), complex)  # coefficient of eps
    dc2a = np.zeros(len(MONO2), complex)
    dc2b = np.zeros(len(MONO2), complex)
    for j, jp in itertools.combinations(range(4), 2):
        others = [k for k in range(4) if k not in (j, jp)]
        for ia, ib in itertools.product(range(4), repeat=2):
            assign = {others[0]: Smat[others[0], ia], others[1]: Smat[others[1], ib]}

            def chain(slot_j, slot_jp, ass):
                seq = []
                for k in range(4):
                    seq.append(Vmats[k])
                    if k == j:
                        seq.append(slot_j)
                    elif k == jp:
                        seq.append(slot_jp)
                    else:
                        seq.append(ass[k])
                return seq

            def four_dim(ass):
                tot = 0
                for mu in range(4):
                    seq = chain(GAM[mu], GAM[mu] * METRIC[mu], ass)
                    p = ID4
                    for s_ in seq:
                        p = p @ s_
                    tot += np.trace(p)
                return tot

            def eps_part(ass):
                # gamma_eps at j ... gamma_eps at jp: the block strictly between gets gamma5-conjugated
                seq = chain(None, None, ass)
                pos_j = 2 * j + 1
                pos_jp = 2 * jp + 1
                p = ID4
                for k, s_ in enumerate(seq):
                    if k in (pos_j, pos_jp):
                        continue
                    if pos_j < k < pos_jp:
                        s_ = G5 @ s_ @ G5
                    p = p @ s_
                return -2.0 * np.trace(p)

            key = IDX2[multiset((ia, ib))]
            c2a[key] += four_dim(assign)
            c2b[key] += eps_part(assign)
            for kk in others:
                ass2 = dict(assign)
                ass2[kk] = ID4
                dc2a[key] += four_dim(ass2)
                dc2b[key] += eps_part(ass2)
    return c4, dc4, c2a, c2b, dc2a, dc2b


def ser_mul(a, b, n=NORD):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(n)]


def gamma_pref(n=NORD):
    # e^{eps gE} Gamma(1+eps) = exp(sum_{k>=2} (-1)^k zeta_k eps^k / k)
    z4 = PI**4 / 90
    lg = [0, 0, Z2 / 2, -Z3 / 3, z4 / 4][:n]
    out = [1.0] + [0.0] * (n - 1)
    term = [1.0] + [0.0] * (n - 1)
    for p in range(1, n):
        term = ser_mul(term, lg, n)
        term = [t / p for t in term]
        out = [o + t for o, t in zip(out, term)]
    return out


GPREF = gamma_pref()


def box_series(c, F, M):
    """Return (central series, dM series) of int_norm N/prod D for one graph/helicity."""
    c4, dc4, c2a, c2b, dc2a, dc2b = c
    a4 = c4 @ F[(2, 4)]          # int N0 Delta^{-2-eps}  (series in eps)
    a2 = c2a @ F[(1, 2)]
    b2 = c2b @ F[(1, 2)]
    # central: (1+eps) a4 - 1/2 (a2 + eps b2)
    cen = [0j] * NORD
    for k in range(NORD):
        cen[k] += a4[k] + (a4[k - 1] if k else 0)
        cen[k] += -0.5 * (a2[k] + (b2[k - 1] if k else 0))
    # derivative
    da4 = dc4 @ F[(2, 4)]
    e4 = c4 @ F[(3, 4)]  # Delta^{-3-eps}
    da2 = dc2a @ F[(1, 2)]
    db2 = dc2b @ F[(1, 2)]
    e2a = c2a @ F[(2, 2)]
    e2b = c2b @ F[(2, 2)]
    # d/dM Delta^{-n-eps} = -(n+eps) 2M Delta^{-n-1-eps}
    t4 = [da4[k] - 2 * M * (2 * e4[k] + (e4[k - 1] if k else 0)) for k in range(NORD)]
    t2a = [da2[k] - 2 * M * (e2a[k] + (e2a[k - 1] if k else 0)) for k in range(NORD)]
    t2b = [db2[k] - 2 * M * (e2b[k] + (e2b[k - 1] if k else 0)) for k in range(NORD)]
    der = [0j] * NORD
    for k in range(NORD):
        der[k] += t4[k] + (t4[k - 1] if k else 0)
        der[k] += -0.5 * (t2a[k] + (t2b[k - 1] if k else 0))
    return ser_mul(GPREF, cen), ser_mul(GPREF, der)


def box_amplitudes(ev, M, n=64, lam0=0.5, sheet=-1, graphs=None, want_deriv=True):
    """Return dict graph -> (central[hel][order] colour arrays, deriv[...] ) for i*M (incl. i*LOOP)."""
    graphs = box_diagrams() if graphs is None else graphs
    qin = {'c': -ev.Q, 'a': ev.p1, 'b': ev.p2, 'H': -ev.pH}
    Q2 = mdot(ev.Q, ev.Q)
    out = {}
    for gr in graphs:
        # propagator after vertex k carries P_k = k_loop + r_k; r_3 = 0 (between V3 and V0)
        qs = [qin[x] for x in gr]
        r = [-qs[0], -qs[0] - qs[1], -qs[0] - qs[1] - qs[2], np.zeros(4)]
        F = param_integrals(r, M, ev.mu2, n=n, lam0=lam0, sheet=sheet)
        order = tuple(x for x in gr if x != 'H')
        col = loop_colour(order)
        cen_h, der_h = [], []
        for (e1, e2, ubar, v) in ev.states:
            J = np.array([ubar @ GAM[mu] @ v for mu in range(4)])
            Vm = {'c': slash(J) / Q2, 'a': slash(e1), 'b': slash(e2), 'H': ID4}
            c = numerator_coeffs([Vm[x] for x in gr], r, M)
            cs, ds = box_series(c, F, M)
            pref = 1j * LOOP
            cen_h.append([pref * cs[k] for k in range(NORD)])
            der_h.append([pref * ds[k] for k in range(NORD)])
        out[''.join(gr)] = (col, cen_h, der_h)
    return out
