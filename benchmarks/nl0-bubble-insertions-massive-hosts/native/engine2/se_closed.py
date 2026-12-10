"""Second evaluation of the two-point (top self-energy) host families, sharing no code with engine/.

Host: top self energy with the massless (dressed) gluon at power nu = 1+eps (metric g_{mn}) or 2+eps (longitudinal
k_m k_n), one massive top line.  Closed form (hand derivation, Feynman parameter x on the massless line):
   Delta = (1-x)(m^2 - x q^2 - i0),  moments  int x^(al-1) (1-x)^(be-1) (1 - z x)^(-ga) = B(al,be) 2F1(ga,al;al+be;z),
   z = q^2/m^2 + i0.
   metric: Num = gamma^mu (qslash + kslash + m) gamma_mu = (2-D)(qslash+kslash) + D m
   long:   Num = kslash (qslash + kslash + m) kslash
Laurent coefficients from a Cauchy contour in eps at 40 digits (mpmath).
Tree assembly: explicit helicity amplitudes (chiral representation, massive spinors u = (sqrt(p.sigma) xi,
sqrt(p.sigmabar) xi)), gluon polarisations transverse to both beams (= physical sum with the opposite-beam
reference), explicit SU(3) colour sums.  Graph structures (tree ordering and the dressed propagator) are transcribed
by hand from the native routes into SE_GRAPHS below and checked against the host-family legs.
Output: 2 sum B^* M per light flavour, raw measure, mu^2 = 1 GeV^2, eps^-2..eps^1 (metric, long, colour 'CF' =
C_F T_F part, which is the full colour for self energies)."""
import itertools
import json
import os
import sys
import mpmath as mp
import numpy as np

mp.mp.dps = 40
REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))

# tree orderings along the top line from ubar(pt) to v(ptb); 'SE' marks the self-energy position between two vertices
SE_GRAPHS = {
    # gg (one-flavour gg generation names)
    'D1065': ('gg', ['H', 'e1', 'SE', 'e2'], 'H6037574668'),
    'D1071': ('gg', ['e1', 'H', 'SE', 'e2'], 'H6037574668'),
    'D1066': ('gg', ['e1', 'SE', 'H', 'e2'], 'H1b8439e16c'),
    'D1095': ('gg', ['e1', 'SE', 'e2', 'H'], 'H1b8439e16c'),
    'D1077': ('gg', ['e2', 'SE', 'H', 'e1'], 'H4b2e84b31d'),
    'D1089': ('gg', ['e2', 'SE', 'e1', 'H'], 'H4b2e84b31d'),
    'D1078': ('gg', ['H', 'e2', 'SE', 'e1'], 'Hb17eb79836'),
    'D1082': ('gg', ['e2', 'H', 'SE', 'e1'], 'Hb17eb79836'),
    'D0444': ('gg', ['H', 'SE', 'A'], 'Heed7a958c3'),
    'D1072': ('gg', ['H', 'SE', 'e1', 'e2'], 'Heed7a958c3'),
    'D1083': ('gg', ['H', 'SE', 'e2', 'e1'], 'Heed7a958c3'),
    'D0450': ('gg', ['A', 'SE', 'H'], 'H8afd416e74'),
    'D1090': ('gg', ['e1', 'e2', 'SE', 'H'], 'H8afd416e74'),
    'D1094': ('gg', ['e2', 'e1', 'SE', 'H'], 'H8afd416e74'),
    # q qbar
    'D144': ('qq', ['H', 'SE', 'A'], 'Heed7a958c3'),
    'D156': ('qq', ['A', 'SE', 'H'], 'H8afd416e74'),
}

# ---------------------------------------------------------------- chiral representation
s0 = np.eye(2, dtype=complex)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
GAM = np.zeros((4, 4, 4), complex)
GAM[0][:2, 2:] = s0; GAM[0][2:, :2] = s0
for i in range(3):
    GAM[i + 1][:2, 2:] = sig[i]; GAM[i + 1][2:, :2] = -sig[i]
MET = np.array([1.0, -1, -1, -1])


def dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash(p):
    return sum(MET[m] * p[m] * GAM[m] for m in range(4))


def msqrt(M):
    w, V = np.linalg.eigh(M)
    return V @ np.diag(np.sqrt(w.astype(complex))) @ V.conj().T


def spinors_u(p):
    ps = p[0] * s0 - sum(p[i + 1] * sig[i] for i in range(3))
    pb = p[0] * s0 + sum(p[i + 1] * sig[i] for i in range(3))
    A, B = msqrt(ps), msqrt(pb)
    return [np.concatenate([A @ xi, B @ xi]) for xi in (np.array([1, 0], complex), np.array([0, 1], complex))]


def spinors_v(p):
    ps = p[0] * s0 - sum(p[i + 1] * sig[i] for i in range(3))
    pb = p[0] * s0 + sum(p[i + 1] * sig[i] for i in range(3))
    A, B = msqrt(ps), msqrt(pb)
    return [np.concatenate([A @ eta, -B @ eta]) for eta in (np.array([1, 0], complex), np.array([0, 1], complex))]


def ubar(u):
    return u.conj() @ GAM[0]


def lam_su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return l / 2


T = lam_su3()
F = np.zeros((8, 8, 8))
for a, b, c in itertools.product(range(8), repeat=3):
    F[a, b, c] = (-2j * np.trace((T[a] @ T[b] - T[b] @ T[a]) @ T[c])).real


# ---------------------------------------------------------------- closed-form self-energy form factors
def moment(al, be, ga, z):
    return mp.beta(al, be) * mp.hyp2f1(ga, al, al + be, z)


def selfenergy_AB(e, q2, m, part):
    """int d^Dk/(i pi^{D/2}) Num / ((-k^2)^nu (m^2 - (q+k)^2)) = A qslash + B m  (mu^2 = 1)"""
    D = 4 - 2 * e
    z = mp.mpc(q2 / m ** 2, mp.mpf('1e-35'))
    m2 = mp.mpf(m) ** 2
    if part == 'metric':
        nu = 1 + e
        N = nu + 1
        c = D / 2 - N          # Delta^c, Delta = (1-x) m^2 (1 - z x)
        g = mp.gamma(N - D / 2) / mp.gamma(nu)
        # int x^(nu-1) x^j (1-x)^c (1-zx)^c
        Ix1 = moment(nu + 1, c + 1, -c, z) * m2 ** c
        Ix0 = moment(nu, c + 1, -c, z) * m2 ** c
        return g * (2 - D) * Ix1, g * D * Ix0
    nu = 2 + e
    N = nu + 1
    c = D / 2 - N
    c1 = D / 2 + 1 - N
    g0 = mp.gamma(N - D / 2) / mp.gamma(nu)
    g1 = -(D / 2) * mp.gamma(N - 1 - D / 2) / mp.gamma(nu)
    q2m = mp.mpf(q2)
    # k = l + a q, a = x - 1.  Num even part: qslash [ l^2 ((1+2/D) x - 2) + q^2 a^2 (1+a) ] + m [ l^2 + q^2 a^2 ]
    # a^2 (1+a) = (1-x)^2 x ; a^2 = (1-x)^2 ; int l^2 -> g1 Delta^(c1)
    A = (g0 * q2m * moment(nu + 1, c + 3, -c, z) * m2 ** c
         + g1 * ((1 + 2 / D) * moment(nu + 1, c1 + 1, -c1, z) - 2 * moment(nu, c1 + 1, -c1, z)) * m2 ** c1)
    B = (g0 * q2m * moment(nu, c + 3, -c, z) * m2 ** c
         + g1 * moment(nu, c1 + 1, -c1, z) * m2 ** c1)
    return A, B


def Gbub(e):
    return mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)


def cq(e):
    D = 4 - 2 * e
    return -2 * (D - 2) / (D - 1)


def laurent(fun, lo=-2, hi=1, radius=mp.mpf('0.05'), K=64):
    """coefficients of eps^lo..eps^hi of fun(eps) (pole order <= -lo) by the trapezoidal Cauchy rule at high precision"""
    out = {}
    vals = [fun(radius * mp.expjpi(2 * mp.mpf(j) / K)) for j in range(K)]
    for n in range(lo, hi + 1):
        s = 0
        for j in range(K):
            w = mp.expjpi(2 * mp.mpf(j) / K)
            s += vals[j] * w ** (-n)
        out[n] = s / K / radius ** n
    return out


# ---------------------------------------------------------------- tree assembly
class Ev:
    def __init__(self, P, mt, channel):
        self.p1, self.p2, self.pt, self.ptb, self.pH = [np.array(x, float) for x in P]
        self.m = mt
        self.ch = channel
        self.s = dot(self.p1 + self.p2, self.p1 + self.p2)
        assert abs(self.p1[1]) + abs(self.p1[2]) < 1e-12 and abs(self.p2[1]) + abs(self.p2[2]) < 1e-12
        self.pols = [np.array([0, 1, 0, 0], complex), np.array([0, 0, 1, 0], complex)]   # transverse to both beams
        self.us = spinors_u(self.pt)
        self.vs = spinors_v(self.ptb)
        if channel == 'qq':
            self.ul = spinors_u(self.p1)
            self.vl = spinors_v(self.p2)

    def S(self, q):
        return 1j * (slash(q) + self.m * np.eye(4)) / (dot(q, q) - self.m ** 2)

    def chain(self, items, ext, SE=None):
        """Dirac matrix of the top line for the given item list; ext: dict kind -> 4x4 vertex matrix;
        SE: 4x4 insertion (-i Sigma) at the 'SE' position; returns (matrix, q at SE)"""
        q = -self.ptb
        M = np.eye(4, dtype=complex)
        qse = None
        seq = list(reversed(items))
        for n, it in enumerate(seq):
            if it == 'SE':
                M = self.S(q) @ SE(q) @ self.S(q) @ M
                qse = q
                continue
            M = ext[it] @ M
            q = q + {'e1': self.p1, 'e2': self.p2, 'H': -self.pH, 'A': self.p1 + self.p2}[it]
            if n < len(seq) - 1 and seq[n + 1] != 'SE':
                M = self.S(q) @ M
        assert np.allclose(q, self.pt, atol=1e-8)
        return M, qse


def colour_tensor(items, channel):
    """colour of the tree ordering (self-energy colour C_F handled separately)"""
    gl = [i for i in items if i in ('e1', 'e2', 'A')]
    if channel == 'gg':
        if gl == ['A']:
            return np.einsum('abc,cij->abij', F, T)
        return np.einsum('aij,bjk->abik', T, T) if gl == ['e1', 'e2'] else np.einsum('bij,ajk->abik', T, T)
    return np.einsum('ckl,cij->klij', T, T)


BORN_GG = [list(o) for o in itertools.permutations(['e1', 'e2', 'H'])] + [['A', 'H'], ['H', 'A']]
BORN_QQ = [['A', 'H'], ['H', 'A']]


def amplitudes(ev, items, SEfun=None):
    """helicity amplitudes (colour stripped) list over helicity configurations"""
    out = []
    for hel in itertools.product(range(2), repeat=4):
        if ev.ch == 'gg':
            e1, e2 = ev.pols[hel[0]], ev.pols[hel[1]]
            Vs = {'e1': 1j * slash(e1), 'e2': 1j * slash(e2), 'H': -1j * np.eye(4)}
            # s-channel: f^{abc} V(p1,p2,-p1-p2)^{m n r} e1_m e2_n (-i g_{r s}/s) i gamma^s
            k1, k2, k3 = ev.p1, ev.p2, -(ev.p1 + ev.p2)
            Vr = dot(e1, e2) * (k1 - k2) + dot(e1, k2 - k3) * e2 + dot(e2, k3 - k1) * e1   # upper r component vector
            Vs['A'] = 1j * slash(Vr) * (-1j / ev.s)
            pre = 1.0
        else:
            L = np.array([ubar_v(ev.vl[hel[1]]) @ GAM[m] @ ev.ul[hel[0]] for m in range(4)])  # vbar(p2) g^m u(p1)
            Vs = {'H': -1j * np.eye(4), 'A': 1j * slash(L) * (-1j / ev.s) * 1j}
        M, _ = ev.chain(items, Vs, SEfun)
        out.append(ubar(ev.us[hel[2]]) @ M @ ev.vs[hel[3]])
    return np.array(out)


def ubar_v(v):
    return v.conj() @ GAM[0]


def born2(ev):
    borns = BORN_GG if ev.ch == 'gg' else BORN_QQ
    A = [amplitudes(ev, b) for b in borns]
    C = [colour_tensor(b, ev.ch) for b in borns]
    tot = 0
    for i in range(len(borns)):
        for j in range(len(borns)):
            tot += np.sum(np.conj(C[j]) * C[i]) * np.sum(np.conj(A[j]) * A[i])
    return tot.real


def graph_value(ev, name, part, e):
    """2 sum B^* M for one SE graph at complex eps e (mpmath), raw, mu^2 = 1 (C_F T_F colour)"""
    ch, items, fam = SE_GRAPHS[name]
    borns = BORN_GG if ch == 'gg' else BORN_QQ
    m = ev.m

    memo = {}

    def SEfun(q):
        q2 = dot(q, q)
        key = round(q2, 9)
        if key not in memo:
            memo[key] = tuple(complex(v) for v in selfenergy_AB(e, q2, m, part))
        A, B = memo[key]
        # -i Sigma = (i/16pi^2)^2 * i * T_F C_F G c(D) * (A qslash + B m)   [T_F C_F in colour below]
        return (1j / (16 * np.pi ** 2)) ** 2 * 1j * complex(Gbub(e) * cq(e)) * (A * slash(q) + B * m * np.eye(4))
    tree_items = [i for i in items if i != 'SE']
    AG = amplitudes(ev, items, SEfun)
    CG = colour_tensor(tree_items, ch) * (0.5 * 4 / 3)
    tot = 0
    for b in borns:
        Ab = amplitudes(ev, b)
        Cb = colour_tensor(b, ch)
        tot += np.sum(np.conj(Cb) * CG) * np.sum(np.conj(Ab) * AG)
    return 2 * tot


def se_momentum(name, ev):
    ch, items, fam = SE_GRAPHS[name]
    q = -ev.ptb
    for it in reversed(items):
        if it == 'SE':
            return q
        q = q + {'e1': ev.p1, 'e2': ev.p2, 'H': -ev.pH, 'A': ev.p1 + ev.p2}[it]


def load_events():
    d = json.load(open(os.path.join(REPO, 'benchmarks/two-loop-complete-mixed-gg.json')))
    p = next(x for x in d['points'] if x['point'] == 'archived')
    a = json.load(open(os.path.join(REPO, 'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json')))
    return {'archived500': (p['momenta_GeV'], p['mt_GeV']), 'authors1tev': (a['momenta_GeV'], a['mt_GeV'])}


def main():
    out = sys.argv[1]
    names = sys.argv[2].split(',') if len(sys.argv) > 2 else list(SE_GRAPHS)
    evs = load_events()
    res = {}
    for evn, (P, mt) in evs.items():
        for ch in ('gg', 'qq'):
            ev = Ev(P, mt, ch)
            res.setdefault('born2', {})['%s/%s' % (evn, ch)] = born2(ev)
        for nm in names:
            ch = SE_GRAPHS[nm][0]
            ev = Ev(P, mt, ch)
            q = se_momentum(nm, ev)
            rec = {'q2': dot(q, q)}
            for part in ('metric', 'long'):
                L = laurent(lambda e: graph_value(ev, nm, part, e))
                rec[part] = {str(k): [float(mp.re(v)), float(mp.im(v))] for k, v in L.items()}
            res.setdefault(evn, {})[nm] = rec
            print(evn, nm, flush=True)
    json.dump(res, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
