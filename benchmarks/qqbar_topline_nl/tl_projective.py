#!/usr/bin/env python3
"""Independent second route for the q qbar -> t tbar H  C_F T_F n_l top-line class (test agent).

Nothing here imports the producer's topline.py.  Shared inputs: only the archived phase-space chart
(reduction/fixtures/point-table-campaign.json) and the physical conventions stated in the producer
README (projector, raw measure d^Dk/(i pi^{D/2}), m_t = 173.3 GeV, gluon power 1 + nu_s*eps).

Differences from the producer route (radial x_g = 1-r sectors, partial-fractioned box with an
analytic soft triangle, composite Gauss-Legendre, d = 4,6,8 product-expanded numerators):
  * numerator: own recursive Clifford construction; N(k) evaluated directly from the Feynman-rule
    chain at sampled loop momenta; N2 = (1/2) box_k N from exact second central differences; the
    x-polynomial is obtained by least-squares fit with held-out residuals;
  * parametrisation: Cheng-Wu projective primary sectors (x_l = 1) followed by explicit iterated
    sector substitutions (t1 = t0 u, t0 = u tau, ...) so that F = monomial * P;
  * soft singularity: no partial fractioning; the y^{-1+b eps} endpoint is removed by a local
    endpoint subtraction  int y^{-1+b eps} H = H(0)/(b eps) + int y^{-1+b eps} (H - H(0));
  * contour: per-variable gradient deformation normalised by the maximal gradient on the grid;
  * quadrature: tanh-sinh (double exponential) per sub-interval, Coulomb roots as breakpoints.

Release copy (benchmarks/qqbar_topline_nl/tl_projective.py) of the independent test engine
checks/native-campaign/qqbar-topline-nl-independent-test/indep_engine.py (sha256 7c5557a3...26e9e).
Unchanged apart from the repository root and the mpmath locator; it still imports nothing from
tl_radial.py.
"""
import itertools, json, math, os, time
import tl_env  # noqa: F401  (mpmath locator, single-thread BLAS)
import numpy as np
import mpmath as mp

HERE = tl_env.HERE
ROOT = tl_env.ROOT
MT = 173.3
CF, TF = 4.0 / 3.0, 0.5
A_LOOP = 1 / (16 * math.pi ** 2)
G4 = np.array([1.0, -1.0, -1.0, -1.0])


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ------------------------------------------------------------------ kinematics (validated, see check_kinematics)
def load_event(idx, mt=None):
    """Momenta of archived event idx.  Reconstructed here from the chart invariants by an
    independent solver (light-cone + transverse), then checked against all six chart coordinates."""
    pt = json.load(open(os.path.join(ROOT, 'reduction/fixtures/point-table-campaign.json')))
    ev = [e for e in pt['events'] if e['archive_index'] == idx][0]
    c = [int(a) / int(b) for a, b in (x.split('/') for x in ev['point']['coordinates'])]
    h, s, t13, t14, t23, t24 = c
    m = mt or MT
    mh = m * math.sqrt(h)
    S = s * m * m
    E = math.sqrt(S) / 2
    p1 = np.array([E, 0, 0, E])
    p2 = np.array([E, 0, 0, -E])
    # t_ij = (p_i - p_j)^2 / m^2 ;  (p1-p3)^2 = m^2 - 2 p1.p3  ->  p1.p3 = (m^2 - t13 m^2)/2
    def solve(t1x, t2x):
        a = (m * m - t1x * m * m) / 2  # p1.p
        b = (m * m - t2x * m * m) / 2  # p2.p
        # p1.p = E (p0 - pz), p2.p = E (p0 + pz)
        p0 = (a + b) / (2 * E)
        pz = (b - a) / (2 * E)
        pT2 = p0 * p0 - pz * pz - m * m
        return p0, pz, pT2
    e3, z3, T3 = solve(t13, t23)
    e4, z4, T4 = solve(t14, t24)
    # Higgs mass fixes p3.p4:  mh^2 = (P - p3 - p4)^2
    P = p1 + p2
    # (P-p3-p4)^2 = S - 2P.p3 - 2P.p4 + 2m^2 + 2 p3.p4
    Pp3 = 2 * E * e3
    Pp4 = 2 * E * e4
    p34 = (mh * mh - S + 2 * Pp3 + 2 * Pp4 - 2 * m * m) / 2
    # p3.p4 = e3 e4 - z3 z4 - pT3.pT4
    dotT = e3 * e4 - z3 * z4 - p34
    rT3, rT4 = math.sqrt(T3), math.sqrt(T4)
    # orientation convention of the archive: larger pT along +x, the other with y <= 0
    if rT3 >= rT4:
        x4 = dotT / rT3
        p3 = np.array([e3, rT3, 0.0, z3])
        p4 = np.array([e4, x4, -math.sqrt(max(T4 - x4 * x4, 0.0)), z4])
    else:
        x3 = dotT / rT4
        p4 = np.array([e4, rT4, 0.0, z4])
        p3 = np.array([e3, x3, math.sqrt(max(T3 - x3 * x3, 0.0)), z3])
    p5 = P - p3 - p4
    mom = np.array([p1, p2, p3, p4, p5])
    chk = dict(h=mdot(p5, p5) / m ** 2 - h, s=mdot(P, P) / m ** 2 - s,
               t13=mdot(p1 - p3, p1 - p3) / m ** 2 - t13, t14=mdot(p1 - p4, p1 - p4) / m ** 2 - t14,
               t23=mdot(p2 - p3, p2 - p3) / m ** 2 - t23, t24=mdot(p2 - p4, p2 - p4) / m ** 2 - t24,
               mt3=mdot(p3, p3) / m ** 2 - 1, mt4=mdot(p4, p4) / m ** 2 - 1)
    return dict(mom=mom, mt=m, mh=mh, sqrt_s=math.sqrt(S), chart_residuals=chk, archive_id=ev['archive_id'])


class Kin:
    def __init__(self, mom, m):
        self.p1, self.p2, self.pt, self.ptb, self.pH = [np.array(x, float) for x in mom]
        self.m = m
        self.P = self.p1 + self.p2
        self.s = mdot(self.P, self.P)

    def segments(self, which):
        """Fermion-line segment momenta (flowing towards u-bar(pt)) and the two vertices."""
        if which == 'A':
            return [self.pt, self.pt + self.pH, -self.ptb], ('Y', 'V')
        return [self.pt, self.pt - self.P, -self.ptb], ('V', 'Y')


DIAG = {  # name: (topology, left gluon segment, right gluon segment)
    'SE_A': ('A', 1, 1), 'SE_B': ('B', 1, 1), 'VH_A': ('A', 0, 1), 'VH_B': ('B', 1, 2),
    'Vg_A': ('A', 1, 2), 'Vg_B': ('B', 0, 1), 'BOX_A': ('A', 0, 2), 'BOX_B': ('B', 0, 2)}


# ------------------------------------------------------------------ Clifford algebra (recursive construction)
def gammas(d):
    s1 = np.array([[0, 1], [1, 0]], complex)
    s2 = np.array([[0, -1j], [1j, 0]], complex)
    s3 = np.array([[1, 0], [0, -1]], complex)
    g = [s1, 1j * s2]  # d = 2: g0^2 = 1, g1^2 = -1
    dd = 2
    while dd < d:
        I = np.eye(g[0].shape[0], dtype=complex)
        g = [np.kron(x, s3) for x in g] + [np.kron(I, 1j * s1), np.kron(I, 1j * s2)]
        dd += 2
    met = np.array([1.0] + [-1.0] * (d - 1))
    n = g[0].shape[0]
    for a in range(d):
        for b in range(d):
            assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (met[a] if a == b else 0) * np.eye(n))
    return g, met


class Cliff:
    def __init__(self, d):
        self.d = d
        self.g, self.met = gammas(d)
        self.n = self.g[0].shape[0]
        self.one = np.eye(self.n, dtype=complex)

    def sl(self, p):  # p is a d-vector (upper components) ; pslash = p^mu g_mu = sum met p gamma
        out = np.zeros((self.n, self.n), complex)
        for a in range(len(p)):
            if p[a] != 0:
                out = out + self.met[a] * p[a] * self.g[a]
        return out

    def tr(self, M):
        return 4.0 * np.trace(M) / self.n

    def bar(self, M):
        return self.g[0] @ M.conj().T @ self.g[0]


def ext(p, d):
    out = np.zeros(d)
    out[:4] = p
    return out


def projector(kin, cl):
    """W_mu such that P[X] = sum_mu Tr[X^mu W_mu] = (1/s^2) L_{mu nu} sum_spins (u X^mu v)(u O^nu v)^*.
    O^nu = Y S(qA) V^nu + V^nu S(qB) Y is the Born operator (Feynman rules: V^nu = -i g^nu, Y = -i)."""
    m = kin.m
    d = cl.d

    def S(p):
        return 1j * (cl.sl(ext(p, d)) + m * cl.one) / (mdot(p, p) - m * m)
    qA = kin.segments('A')[0][1]
    qB = kin.segments('B')[0][1]
    O = [(-1j * cl.one) @ S(qA) @ (-1j * cl.g[n]) + (-1j * cl.g[n]) @ S(qB) @ (-1j * cl.one) for n in range(4)]
    p1, p2 = kin.p1, kin.p2
    lo1, lo2 = G4 * p1, G4 * p2   # lower-index components
    L = 4 * (np.outer(lo1, lo2) + np.outer(lo2, lo1) - np.diag(G4) * mdot(p1, p2))  # L_{mu nu}
    A = cl.sl(ext(kin.ptb, d)) - m * cl.one
    B = cl.sl(ext(kin.pt, d)) + m * cl.one
    W = []
    for mu in range(4):
        acc = np.zeros_like(cl.one)
        for nu in range(4):
            acc = acc + L[mu, nu] * (A @ cl.bar(O[nu]) @ B)
        W.append(acc / kin.s ** 2)
    return W, O


def born(kin):
    cl = Cliff(4)
    W, O = projector(kin, cl)
    return sum(cl.tr(O[mu] @ W[mu]) for mu in range(4)).real


def chain_mats(kin, cl, which, a, b, k, mu, al):
    """Feynman-rule chain u-bar(pt) ... v(ptb) without loop denominators.  Gluon k flows from the
    right attachment (segment b) to the left one (segment a); loop segments carry p_j - k."""
    d = cl.d
    m = kin.m
    seg, verts = kin.segments(which)
    G = -1j * cl.g[al]
    def S(p):
        return 1j * (cl.sl(ext(p, d)) + m * cl.one) / (mdot(p, p) - m * m)
    def Lp(p):  # numerator of i (p-k + m)/((p-k)^2-m^2) = -i (pslash - kslash + m)/A
        return -1j * (cl.sl(ext(p, d) - k) + m * cl.one)
    def vert(v):
        return -1j * cl.one if v == 'Y' else -1j * cl.g[mu]
    M = []
    # segment 0 (external, u-bar side)
    if a == 0:
        M += [G, Lp(seg[0])]
    M.append(vert(verts[0]))
    # segment 1 (internal)
    p = seg[1]
    if a == 1 and b == 1:
        M += [S(p), G, Lp(p), G, S(p)]
    elif a == 1:
        M += [S(p), G, Lp(p)]
    elif b == 1:
        M += [Lp(p), G, S(p)]
    elif a < 1 < b:
        M += [Lp(p)]
    else:
        M += [S(p)]
    M.append(vert(verts[1]))
    if b == 2:
        M += [Lp(seg[2]), G]
    out = M[0]
    for X in M[1:]:
        out = out @ X
    return out


def loop_momenta(kin, which, a, b):
    seg, _ = kin.segments(which)
    return [seg[j] for j in range(a, b + 1)]


def projected_numerator(kin, cl, W, which, a, b, k):
    """P[ sum_alpha g_{alpha alpha} (+i) chain(alpha, alpha) ]  (the +i is the gluon numerator)."""
    tot = 0j
    for mu in range(4):
        X = np.zeros((cl.n, cl.n), complex)
        for al in range(cl.d):
            X = X + cl.met[al] * chain_mats(kin, cl, which, a, b, k, mu, al)
        tot += cl.tr(1j * X @ W[mu])
    return tot


def monos(nv, deg):
    return [e for e in itertools.product(range(deg + 1), repeat=nv) if sum(e) <= deg]


def fit_numerator(kin, name, dims=(4, 6, 8), check_dim=10, nsamp=None, seed=1):
    """N0(xhat) = P[N(k = Qhat)], N2(xhat) = (1/2) sum_rho g_rho d^2 P[N]/dk_rho^2 at Qhat, fitted as
    polynomials in xhat (deg 3 / 1) and in D (deg 2, exact through d = 4,6,8; d = 10 held out)."""
    which, a, b = DIAG[name]
    loop = loop_momenta(kin, which, a, b)
    nF = len(loop)
    rng = np.random.default_rng(seed)
    E0, E2 = monos(nF, 3), monos(nF, 1)
    ns = nsamp or (len(E0) + 8)
    X = rng.uniform(-1.5, 1.5, size=(ns, nF))
    h = 80.0
    res = {}
    for d in tuple(dims) + ((check_dim,) if check_dim else ()):
        cl = Cliff(d)
        W, _ = projector(kin, cl)
        n0, n2 = [], []
        for xs in X:
            Q = ext(sum(x * p for x, p in zip(xs, loop)), d)
            f0 = projected_numerator(kin, cl, W, which, a, b, Q)
            lap = 0j
            for r in range(d):
                e = np.zeros(d)
                e[r] = h
                lap += cl.met[r] * (projected_numerator(kin, cl, W, which, a, b, Q + e)
                                    + projected_numerator(kin, cl, W, which, a, b, Q - e) - 2 * f0) / h ** 2
            n0.append(f0)
            n2.append(0.5 * lap)
        res[d] = (np.array(n0), np.array(n2))
    def lsq(E, y, ntrain, scale):
        V = np.array([[np.prod(xs ** np.array(e)) for e in E] for xs in X])
        c = np.linalg.lstsq(V[:ntrain], y[:ntrain], rcond=None)[0]
        resid = np.max(np.abs(V[ntrain:] @ c - y[ntrain:])) / scale
        return c, resid
    ntrain = ns - 6
    coef = {}
    resid = 0.0
    for d, (y0, y2) in res.items():
        sc = np.max(np.abs(y0))
        c0, r0 = lsq(E0, y0, ntrain, sc)
        c2, r2 = lsq(E2, y2, ntrain, sc)
        coef[d] = (c0, c2)
        resid = max(resid, r0, r2)
    ds = list(dims)
    V = np.vander(np.array(ds, float), 3, increasing=True)
    N0 = np.linalg.solve(V, np.array([coef[d][0] for d in ds]))   # (3, nmono): D^0, D^1, D^2
    N2 = np.linalg.solve(V, np.array([coef[d][1] for d in ds]))
    held = 0.0
    if check_dim:
        Dv = np.array([1, check_dim, check_dim ** 2], float)
        sc = np.max(np.abs(coef[check_dim][0]))
        for fit, samp in ((N0, coef[check_dim][0]), (N2, coef[check_dim][1])):
            held = max(held, np.max(np.abs(Dv @ fit - samp)) / sc)
    return dict(loop=loop, E0=E0, E2=E2, N0=N0, N2=N2, x_fit_residual=resid, heldout_D10=held)


# ------------------------------------------------------------------ sparse polynomials
class Poly:
    def __init__(self, nv, t=None):
        self.nv = nv
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    @staticmethod
    def var(nv, i):
        return Poly(nv, {tuple(int(j == i) for j in range(nv)): 1.0})

    @staticmethod
    def const(nv, c):
        return Poly(nv, {(0,) * nv: c})

    def __add__(self, o):
        o = o if isinstance(o, Poly) else Poly.const(self.nv, o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return Poly(self.nv, r)
    __radd__ = __add__

    def __mul__(self, o):
        if not isinstance(o, Poly):
            return Poly(self.nv, {k: v * o for k, v in self.t.items()})
        r = {}
        for ka, va in self.t.items():
            for kb, vb in o.t.items():
                kk = tuple(x + y for x, y in zip(ka, kb))
                r[kk] = r.get(kk, 0) + va * vb
        return Poly(self.nv, r)
    __rmul__ = __mul__

    def subst(self, i, j):
        """x_i -> x_i * x_j"""
        r = {}
        for k, v in self.t.items():
            kk = list(k)
            kk[j] += k[i]
            r[tuple(kk)] = r.get(tuple(kk), 0) + v
        return Poly(self.nv, r)

    def d(self, i):
        r = {}
        for k, v in self.t.items():
            if k[i]:
                kk = list(k)
                kk[i] -= 1
                r[tuple(kk)] = r.get(tuple(kk), 0) + v * k[i]
        return Poly(self.nv, r)

    def min_mono(self):
        return tuple(min(k[i] for k in self.t) for i in range(self.nv))

    def div_mono(self, e):
        return Poly(self.nv, {tuple(a - b for a, b in zip(k, e)): v for k, v in self.t.items()})

    def __call__(self, Z):
        dt = complex if any(np.iscomplexobj(z) for z in Z) or any(isinstance(v, complex) for v in self.t.values()) else float
        out = np.zeros(Z[0].shape, dt)
        pw = {}
        def power(i, e):
            if (i, e) not in pw:
                pw[(i, e)] = Z[i] if e == 1 else power(i, e - 1) * Z[i]
            return pw[(i, e)]
        for k, v in self.t.items():
            term = None
            for i, e in enumerate(k):
                if e:
                    term = power(i, e) if term is None else term * power(i, e)
            out += v if term is None else v * term
        return out


def clog(z):
    return np.log(np.abs(z)) + 1j * np.arctan2(z.imag, z.real)


# ------------------------------------------------------------------ sectors
def sector_list(nF):
    """(primary sector, substitution list) ; substitutions (i, j): slot_i := slot_i * slot_j.
    Slots are the non-unit projective variables in the order [x_g, x_1, ..., x_nF] minus x_l."""
    out = []
    if nF == 3:   # box: loop [on, off, on]; primary g slots (t0, t1, t2)
        out += [('g', [(0, 1), (2, 1)]),                 # t1 largest
                ('g', [(1, 0), (2, 0), (0, 1)]),         # t0 largest, t0 = u tau
                ('g', [(1, 0), (2, 0), (1, 0)]),         # t0 largest, u = t0 w
                ('g', [(1, 2), (0, 2), (2, 1)]),         # t2 largest, t2 = u tau
                ('g', [(1, 2), (0, 2), (1, 2)])]         # t2 largest, u = t2 w
        out += [(l, []) for l in (0, 1, 2)]
    elif nF == 2:  # vertex: loop [p_a, p_b] with exactly one on shell
        out += [('g', None)]  # filled in by vertex_sectors
        out += [(l, []) for l in (0, 1)]
    else:
        out += [('g', []), (0, [])]
    return out


def vertex_sectors(on, off):
    # slots (t_0, t_1) in loop order; on/off are slot indices
    return [('g', [(on, off)]),                    # t_off largest
            ('g', [(off, on), (off, on)]),         # t_on largest, t_off = t_on^2 w
            ('g', [(off, on), (on, off)]),         # t_on largest, t_on = u tau
            (0, []), (1, [])]


class Sector:
    def __init__(self, loop, m, primary, subs):
        nF = len(loop)
        c = [m * m - mdot(p, p) for p in loop]
        # on-shell legs: snap m^2 - p^2 to exactly 0 (round-off of order 1e-12 GeV^2 otherwise spoils the
        # monomial factorisation F = M * P), and use p^2 = m^2 exactly in the Gram matrix
        c = [0.0 if abs(x) < 1e-9 * m * m else x for x in c]
        G = [[mdot(a, b) for b in loop] for a in loop]
        for i in range(nF):
            if c[i] == 0.0:
                G[i][i] = m * m
        nv = nF
        names = ['g'] + list(range(nF))
        free = [x for x in names if x != primary]
        X = {}
        for x in names:
            X[x] = Poly.const(nv, 1.0) if x == primary else Poly.var(nv, free.index(x))
        J = Poly.const(nv, 1.0)
        for (i, j) in subs:
            for x in names:
                X[x] = X[x].subst(i, j)
            J = J.subst(i, j) * Poly.var(nv, j)
        U = Poly.const(nv, 0.0)
        for x in names:
            U = U + X[x]
        Q2 = Poly.const(nv, 0.0)
        for i in range(nF):
            for j in range(nF):
                Q2 = Q2 + X[i] * X[j] * G[i][j]
        Fc = Poly.const(nv, 0.0)
        for i in range(nF):
            Fc = Fc + X[i] * c[i]
        F = Q2 + U * Fc
        self.Mexp = F.min_mono()
        self.P = F.div_mono(self.Mexp)
        assert len(J.t) == 1 and len(X['g'].t) == 1
        self.Jexp, self.Jc = list(J.t.items())[0]
        self.gexp = list(X['g'].t.keys())[0]
        self.U, self.X, self.nv, self.nF = U, X, nv, nF
        self.primary, self.subs, self.loop = primary, subs, loop
        self.dP = [self.P.d(i) for i in range(nv)]
        self.ddP = [[g.d(j) for j in range(nv)] for g in self.dP]

    def exponents(self, nu_s):
        """integer and eps parts of the monomial exponent of every slot, for terms A (N0) and B (N2)."""
        nF = self.nF
        out = {}
        for term, shift in (('A', 0), ('B', 1)):
            ia, ea = [], []
            for i in range(self.nv):
                ia.append(self.Jexp[i] + self.Mexp[i] * (1 - nF + shift))
                ea.append(-self.Mexp[i] * (1 + nu_s) + self.gexp[i] * nu_s)
            out[term] = (ia, ea)
        return out


def ts_nodes(h, tmax=3.1):
    """tanh-sinh nodes on [0,1]: returns x, 1-x, w (accurate near both ends)."""
    t = np.arange(-tmax, tmax + 1e-12, h)
    u = 0.5 * math.pi * np.sinh(t)
    x = 1 / (1 + np.exp(-2 * u))
    xm = 1 / (1 + np.exp(2 * u))
    w = h * 0.5 * math.pi * np.cosh(t) / (2 * np.cosh(u) ** 2)
    keep = (x > 0) & (xm > 0) & (w > 1e-300)
    return x[keep], xm[keep], w[keep]


def nodes01(h, breaks):
    br = sorted(set([0.0, 1.0] + [b for b in breaks if 1e-6 < b < 1 - 1e-6]))
    xs, ws = [], []
    x0, xm0, w0 = ts_nodes(h)
    for a, b in zip(br[:-1], br[1:]):
        xs.append(a + (b - a) * x0)
        ws.append((b - a) * w0)
    return np.concatenate(xs), np.concatenate(ws)


KAPPA = float(os.environ.get("INDEP_KAPPA", "0.02"))


class Grid:
    """Deformed tensor grid for one sector."""

    def __init__(self, S, g1, lam):
        nv = S.nv
        self.shape = [len(g[0]) for g in g1]
        self.y1 = [g[0] for g in g1]
        self.w1 = [g[1] for g in g1]
        mesh = np.meshgrid(*[g[0] for g in g1], indexing='ij')
        wm = np.ones_like(mesh[0])
        for ww in np.meshgrid(*[g[1] for g in g1], indexing='ij'):
            wm = wm * ww
        Y = [g.ravel() for g in mesh]
        self.w = wm.ravel()
        self.y = Y
        grad = [d(Y) for d in S.dP]
        Mj = S.gradmax
        npts = self.w.size
        Jm = np.zeros((npts, nv, nv), complex)
        Z = []
        phi = []
        # saturating deformation: delta_j = lam y(1-y) g_j / sqrt(g_j^2 + k_j^2), k_j = KAPPA * max|g_j|
        for i in range(nv):
            y = Y[i]
            k2 = (KAPPA * Mj[i]) ** 2
            g = grad[i]
            r = np.sqrt(g * g + k2)
            sat = g / r                       # d sat/dg = k2 / r^3
            dsat = k2 / r ** 3
            Z.append(y - 1j * lam * y * (1 - y) * sat)
            phi.append(1 - 1j * lam * (1 - y) * sat)
            for j in range(nv):
                Jm[:, i, j] = -1j * lam * y * (1 - y) * dsat * S.ddP[i][j](Y)
            Jm[:, i, i] += 1 - 1j * lam * (1 - 2 * y) * sat
        self.detJ = np.linalg.det(Jm) if nv > 1 else Jm[:, 0, 0]
        self.Z, self.phi = Z, phi
        Pz = S.P(Z)
        bad = (Pz.real < 0) & (Pz.imag > 1e-12 * np.abs(Pz))
        self.bad = int(np.sum(bad))
        self.zero = float(np.min(np.abs(Pz)) / max(np.max(np.abs(Pz)), 1e-300))
        fix = (Pz.real < 0) & (Pz.imag >= 0)
        lp = clog(Pz)
        self.logP = np.where(fix, lp.real - 1j * np.pi, lp)
        U = S.U(Z)
        self.logU = clog(U)
        self.xhat = [S.X[i](Z) / U for i in range(S.nF)]
        with np.errstate(divide='ignore'):
            self.logZ = [clog(z) for z in Z]
        self.logphi = [clog(p) for p in phi]


def eval_poly_coeffs(E, coef, xhat):
    """coef: (3, nmono) D-polynomial coefficients -> list of 3 arrays."""
    out = []
    mons = []
    for e in E:
        v = np.ones(xhat[0].shape, complex)
        for i, k in enumerate(e):
            for _ in range(k):
                v = v * xhat[i]
        mons.append(v)
    for r in range(coef.shape[0]):
        out.append(sum(cc * mm for cc, mm in zip(coef[r], mons)))
    return out


def set_gradmax(S, breaks):
    g1 = [nodes01(0.125, breaks.get(i, [])) for i in range(S.nv)]
    mesh = np.meshgrid(*[g[0] for g in g1], indexing='ij')
    Y = [g.ravel() for g in mesh]
    S.gradmax = [max(np.max(np.abs(d(Y))), 1e-300) for d in S.dP]


CHUNK = 300000


def sector_integral(S, num, eps_list, nu_s, h, lam, breaks, Jsign=1.0):
    """Returns array over eps of the sector contribution (raw measure) and an audit dict."""
    ex = S.exponents(nu_s)
    iaA, eaA = ex['A']
    iaB, eaB = ex['B']
    sub = [i for i in range(S.nv) if iaA[i] == -1]
    assert all(v >= 0 for i, v in enumerate(iaA) if i not in sub), (iaA, S.primary, S.subs)
    assert all(v >= 0 for v in iaB), iaB
    assert len(sub) <= 1
    s = sub[0] if sub else None
    if getattr(S, 'gradmax', None) is None:
        set_gradmax(S, breaks)
    nF = S.nF
    g1 = [nodes01(h, breaks.get(i, [])) for i in range(S.nv)]
    cv = 0 if s != 0 else 1
    if S.nv == 1:
        cv = 0
    other = int(np.prod([len(g[0]) for i, g in enumerate(g1) if i != cv]))
    step = max(1, CHUNK // max(other, 1))
    ncv = len(g1[cv][0])
    pref = []
    for eps in eps_list:
        D = 4 - 2 * eps
        nu = 1 + nu_s * eps
        N = nu + nF
        pref.append((eps, D, N, complex(mp.gamma(N - D / 2) / mp.gamma(nu)),
                     complex(mp.gamma(N - 1 - D / 2) / mp.gamma(nu))))
    tot = np.zeros(len(eps_list), complex)
    bad, zmin, npts = 0, 1.0, 0
    for c0 in range(0, ncv, step):
        gc = list(g1)
        gc[cv] = (g1[cv][0][c0:c0 + step], g1[cv][1][c0:c0 + step])
        gr = Grid(S, gc, lam)
        bad += gr.bad
        zmin = min(zmin, gr.zero)
        npts += gr.w.size
        N0 = eval_poly_coeffs(num['E0'], num['N0'], gr.xhat)
        N2 = eval_poly_coeffs(num['E2'], num['N2'], gr.xhat)
        base = gr.w * gr.detJ * S.Jc * Jsign
        if s is not None:
            gz = list(gc)
            gz[s] = (np.array([0.0]), np.array([1.0]))
            g0 = Grid(S, gz, lam)
            N00 = eval_poly_coeffs(num['E0'], num['N0'], g0.xhat)
            base0 = g0.w * g0.detJ * S.Jc * Jsign
            shp = gr.shape
            sw = gr.w1[s].reshape([shp[s] if i == s else 1 for i in range(S.nv)])
            ys = gr.y1[s].reshape([shp[s] if i == s else 1 for i in range(S.nv)])
            lys = np.log(ys)
        for k, (eps, D, N, gA, gB) in enumerate(pref):
            b = D / 2 - N
            n0 = N0[0] + D * N0[1] + D * D * N0[2]
            n2 = N2[0] + D * N2[1] + D * D * N2[2]
            lmB = sum((iaB[i] + eaB[i] * eps) * gr.logZ[i] for i in range(S.nv) if iaB[i] or eaB[i])
            tB = -0.5 * gB * n2 * np.exp(lmB + (N - D - 2) * gr.logU + (b + 1) * gr.logP)
            acc = np.sum(tB * base)
            if s is None:
                lmA = sum((iaA[i] + eaA[i] * eps) * gr.logZ[i] for i in range(S.nv) if iaA[i] or eaA[i])
                tA = gA * n0 * np.exp(lmA + (N - D) * gr.logU + b * gr.logP)
                acc += np.sum(tA * base)
            else:
                es = -1 + eaA[s] * eps
                beta = eaA[s]
                def H(g, nn):
                    lm = sum((iaA[i] + eaA[i] * eps) * g.logZ[i] for i in range(S.nv) if i != s and (iaA[i] or eaA[i]))
                    lm = lm + es * g.logphi[s]
                    return gA * nn * np.exp(lm + (N - D) * g.logU + b * g.logP)
                Hf = (H(gr, n0) * base).reshape(shp)
                n00 = N00[0] + D * N00[1] + D * D * N00[2]
                H0 = H(g0, n00) * base0
                H0r = H0.reshape([1 if i == s else shp[i] for i in range(S.nv)])
                acc += np.sum(np.exp(es * lys) * (Hf - H0r * sw))
                acc += np.sum(H0) / (beta * eps)
            tot[k] += acc
    aud = dict(primary=str(S.primary), subs=S.subs, bad_sign_points=bad, min_absP_rel=zmin,
               subtraction_var=s, npts=int(npts))
    return tot, aud


# ------------------------------------------------------------------ diagram driver
def coulomb_root(kin):
    w = mdot(kin.pt, kin.ptb) / kin.m ** 2
    return w - math.sqrt(w * w - 1)


def diagram_sectors(kin, name):
    which, a, b = DIAG[name]
    loop = loop_momenta(kin, which, a, b)
    m = kin.m
    nF = len(loop)
    out = []
    if nF == 3:
        b0 = coulomb_root(kin)
        brk = {}
        for (prim, subs) in sector_list(3):
            if prim == 'g' and subs[0] == (1, 0):
                bk = {2: [b0]}
            elif prim == 'g' and subs[0] == (1, 2):
                bk = {0: [b0]}
            elif prim == 0:
                bk = {2: [b0]}
            elif prim == 2:
                bk = {1: [b0]}
            else:
                bk = {}
            out.append((Sector(loop, m, prim, subs), bk))
    elif nF == 2:
        c = [m * m - mdot(p, p) for p in loop]
        on = 0 if abs(c[0]) < 1e-9 * m * m else 1
        assert abs(c[on]) < 1e-9 * m * m and abs(c[1 - on]) > 1e-6 * m * m
        for prim, subs in vertex_sectors(on, 1 - on):
            out.append((Sector(loop, m, prim, subs), {}))
    else:
        for prim, subs in sector_list(1):
            out.append((Sector(loop, m, prim, subs), {}))
    return out


def diagram_value(kin, name, num, eps_list, nu_s, h, lam):
    tot = np.zeros(len(eps_list), complex)
    auds = []
    for S, bk in diagram_sectors(kin, name):
        v, a = sector_integral(S, num, eps_list, nu_s, h, lam, bk)
        tot += v
        auds.append(a)
    return tot, auds


def circle(K, rho, phase=0.5):
    return [rho * complex(math.cos(2 * math.pi * (k + phase) / K), math.sin(2 * math.pi * (k + phase) / K))
            for k in range(K)]


def laurent(eps_list, vals, jmin=-3, jmax=2):
    e = np.array(eps_list)
    return {j: complex(np.mean(np.array(vals) * e ** (-j))) for j in range(jmin, jmax + 1)}


def dressing(eps):
    """T_F n_l c(D) G(eps), n_l = 1: massless bubble Pi = T_F n_l c(D) G(eps) (-k^2)^-eps (raw measure).
    Own derivation: Tr[g^mu l (l+k) g^nu]-loop -> -(D-2)/(D-1) * 2 * B0-type Gamma structure."""
    eps = mp.mpc(eps)
    D = 4 - 2 * eps
    Gm = mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)
    return complex(TF * (-2 * (D - 2) / (D - 1)) * Gm)
