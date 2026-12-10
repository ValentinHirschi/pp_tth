"""Events, Dirac matrices (Dirac representation), polarisation sums, SU(3), Born diagrams and closings.

Own code: shares nothing with the public packages' kin.py / common.py / dirac.py.
Conventions (Peskin-Schroeder; g_s = |y_t| = 1): quark-gluon vertex i gamma^mu T^a, t t H vertex -i,
three-gluon vertex f^{abc}[g^{mn}(k-p)^r + g^{nr}(p-q)^m + g^{rm}(q-k)^n] (momenta incoming),
gluon propagator -i g^{mn}/(k^2+i0), quark propagator i(qslash+m)/(q^2-m^2+i0); iM = sum of diagrams.
Observable: 2 sum_{helicities, colours} B^* M (unaveraged).  Gluon polarisation sums: physical, reference vector
= the other beam:  sum eps^m eps*^n = -g^{mn} + (p^m n^n + n^m p^n)/(p.n).
External spinors enter through Sum u ubar = pslash + m, Sum v vbar = pslash - m (four-dimensional, HV)."""
import json
import math
import os
import itertools
import numpy as np

REPO = os.environ.get('PPTTH_REPO', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                     '..', '..', '..', '..')))
ETA = np.diag([1.0, -1.0, -1.0, -1.0])

# Dirac representation
_s = [np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex),
      np.array([[1, 0], [0, -1]], complex)]
G4 = np.zeros((4, 4, 4), complex)
G4[0][:2, :2] = np.eye(2); G4[0][2:, 2:] = -np.eye(2)
for i in (1, 2, 3):
    G4[i][:2, 2:] = _s[i]; G4[i][2:, :2] = -_s[i]
G5 = 1j * G4[0] @ G4[1] @ G4[2] @ G4[3]
I4 = np.eye(4, dtype=complex)


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def sl(p):
    return G4[0] * p[0] - G4[1] * p[1] - G4[2] * p[2] - G4[3] * p[3]


def bar(M):
    return G4[0] @ M.conj().T @ G4[0]


def polsum(p, n):
    """upper-index tensor P^{mn}"""
    return -np.linalg.inv(ETA) + (np.outer(p, n) + np.outer(n, p)) / mdot(p, n)


# ------------------------------------------------------------------ events
def load_events():
    """archived500: benchmarks/two-loop-complete-mixed-gg.json point 'archived' (m_t = 173.3, m_H = 125);
    authors1tev: benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json (m_t, m_H as stored)."""
    ev = {}
    d = json.load(open(os.path.join(REPO, 'benchmarks/two-loop-complete-mixed-gg.json')))
    p = next(x for x in d['points'] if x['point'] == 'archived')
    ev['archived500'] = dict(P=np.array(p['momenta_GeV'], float), mt=float(p['mt_GeV']), mh=float(p['mh_GeV']),
                             source='benchmarks/two-loop-complete-mixed-gg.json points[archived]')
    a = json.load(open(os.path.join(REPO, 'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json')))
    ev['authors1tev'] = dict(P=np.array(a['momenta_GeV'], float), mt=float(a['mt_GeV']), mh=float(a['mh_GeV']),
                             source='benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json')
    return ev


EVENT_FILES = ['benchmarks/two-loop-complete-mixed-gg.json',
               'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json']


# ------------------------------------------------------------------ colour
def su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / math.sqrt(3)
    T = l / 2
    f = np.zeros((8, 8, 8))
    for a, b, c in itertools.product(range(8), repeat=3):
        f[a, b, c] = (-2j * np.trace((T[a] @ T[b] - T[b] @ T[a]) @ T[c])).real
    return T, f


TSU, FSU = su3()


def ggg_lorentz(k1, k2, k3):
    """V^{m n r} (upper indices) for incoming momenta k1 (m), k2 (n), k3 (r)"""
    gi = np.linalg.inv(ETA)
    V = (np.einsum('mn,r->mnr', gi, k1 - k2) + np.einsum('nr,m->mnr', gi, k2 - k3) +
         np.einsum('rm,n->mnr', gi, k3 - k1))
    return V


class Event:
    """Momenta p1, p2 (incoming), pt, ptb, pH (outgoing); channel 'gg' or 'qq'."""

    def __init__(self, e, channel):
        P = e['P']
        self.p1, self.p2, self.pt, self.ptb, self.pH = [np.array(x, float) for x in P]
        self.m = e['mt']
        self.mh = e['mh']
        self.channel = channel
        self.s = mdot(self.p1 + self.p2, self.p1 + self.p2)
        self.basis = dict(p1=self.p1, p2=self.p2, pt=self.pt, ptb=self.ptb)
        if channel == 'gg':
            self.P1 = polsum(self.p1, self.p2)
            self.P2 = polsum(self.p2, self.p1)
            self.nE = 16       # (alpha, beta)
        else:
            # light current: v(p2)bar gamma^s u(p1); sum over light spins Tr[p2 g^s p1 g^s'] (upper indices)
            gi = np.linalg.inv(ETA)
            self.W = 4 * (np.outer(self.p2, self.p1) + np.outer(self.p1, self.p2) - gi * mdot(self.p1, self.p2))
            self.nE = 4
        self._born()

    def vec(self, c):
        """coefficient vector on (p1, p2, pt, ptb) -> 4-vector"""
        return c[0] * self.p1 + c[1] * self.p2 + c[2] * self.pt + c[3] * self.ptb

    def topprop(self, q):
        return 1j * (sl(q) + self.m * I4) / (mdot(q, q) - self.m ** 2)

    # --- external-vertex factors for an external index value E ---
    def eidx(self, E):
        if self.channel == 'gg':
            return divmod(E, 4)      # (alpha, beta)
        return (E,)

    def gamma_lower(self, mu):
        return ETA[mu, mu] * G4[mu]

    def vertex_matrix(self, kind, E):
        """colour-stripped Dirac factor of a top-line vertex for external index value E.
        e1: i gamma_alpha (contracted with eps1^alpha: lower index slot), e2: i gamma_beta,
        H: -i, A: s-channel gluon: gg: i gamma_s (-i g^{s s'}/s) V_{s'}..(eps1, eps2) (colour f^{abc} T^c)
                                   qq: i gamma_s (-i/s) times the light current index (colour T^c x T^c)"""
        if kind == 'H':
            return -1j * I4
        if self.channel == 'gg':
            al, be = divmod(E, 4)
            if kind == 'e1':
                return 1j * self.gamma_lower(al)
            if kind == 'e2':
                return 1j * self.gamma_lower(be)
            if kind == 'A':
                return 1j * sum(self.Jgg[s, al, be] * self.gamma_lower(s) for s in range(4))
        else:
            if kind == 'A':
                s = E
                return 1j * self.gamma_lower(s) * (-1j / self.s) * 1j   # light vertex i gamma (current in W)
        raise ValueError(kind)

    def _born(self):
        m = self.m
        if self.channel == 'gg':
            # s-channel current J^s_{al be}: the gluon of index s attaching to the top line, lower indices al, be for eps
            # amplitude part: eps1_al eps2_be f^{abc} V^{al be r}(p1, p2, -(p1+p2)) (-i g_{r s}/s) -> J^{s}
            V = ggg_lorentz(self.p1, self.p2, -(self.p1 + self.p2))   # upper m n r
            # lower al, be to contract with eps upper: V_{al be}^{r} = eta V
            Vl = np.einsum('am,bn,mnr->abr', ETA, ETA, V)
            # propagator -i g_{rs}/s : J^s (upper) = -i/s * V_{al be}^{s}
            self.Jgg = np.einsum('abs->sab', -1j / self.s * Vl)
        # Born diagrams: list of (items, colour tensor) ; items left (ubar pt) -> right (v ptb)
        self.born = []
        if self.channel == 'gg':
            T, f = TSU, FSU
            for order in itertools.permutations(['e1', 'e2', 'H']):
                ga = [o for o in order if o != 'H']
                col = np.einsum('aij,bjk->abik', T, T) if ga == ['e1', 'e2'] else np.einsum('bij,ajk->abik', T, T)
                self.born.append((list(order), col))
            colA = np.einsum('abc,cij->abij', f, T)
            for order in (['A', 'H'], ['H', 'A']):
                self.born.append((order, colA))
        else:
            T = TSU
            colA = np.einsum('ckl,cij->klij', T, T)      # light (k: ... index order (q, qbar)) x top
            for order in (['A', 'H'], ['H', 'A']):
                self.born.append((order, colA))
        # tree strings per E
        self.born_mats = []
        for items, col in self.born:
            mats = [self.tree_string(items, E) for E in range(self.nE)]
            self.born_mats.append(mats)

    def absorbed(self, kind):
        return {'e1': self.p1, 'e2': self.p2, 'H': -self.pH, 'A': self.p1 + self.p2}[kind]

    def tree_string(self, items, E):
        """ubar(pt) [items with tree propagators] v(ptb), colour stripped, external index E"""
        q = -self.ptb
        M = I4.copy()
        R = I4.copy()
        # build from the right
        for n, it in enumerate(reversed(items)):
            R = self.vertex_matrix(it, E) @ R
            q = q + self.absorbed(it)
            if n < len(items) - 1:
                R = self.topprop(q) @ R
        assert np.allclose(q, self.pt, atol=1e-9)
        return R

    def ext_weight(self, E, Ep):
        """sum over external polarisations / light spins of (index E of M) x (index E' of B)^*"""
        if self.channel == 'gg':
            a, b = divmod(E, 4)
            ap, bp = divmod(Ep, 4)
            return self.P1[a, ap] * self.P2[b, bp]
        return self.W[E, Ep]

    def closing(self, colour_overlaps):
        """C^E = sum_d <C_d|C_G> sum_E' w(E,E') (ptb - m) Bbar_d^{E'} (pt + m) ;
        2 sum B^* M = 2 sum_E Tr[M^E C^E] for a colour-stripped graph string M^E (ubar ... v)."""
        m = self.m
        A = sl(self.ptb) - m * I4
        Bp = sl(self.pt) + m * I4
        C = []
        for E in range(self.nE):
            acc = np.zeros((4, 4), complex)
            for d, ov in enumerate(colour_overlaps):
                if ov == 0:
                    continue
                for Ep in range(self.nE):
                    w = self.ext_weight(E, Ep)
                    if w == 0:
                        continue
                    acc += ov * w * (A @ bar(self.born_mats[d][Ep]) @ Bp)
            C.append(acc)
        return C

    def born_colours(self):
        return [c for _, c in self.born]

    def born2(self):
        """sum_{h,c} |B|^2"""
        cols = self.born_colours()
        tot = 0
        for d, (items, cd) in enumerate(self.born):
            ov = [np.sum(np.conj(c2) * cd) for c2 in cols]
            C = self.closing(ov)
            tot += sum(np.trace(self.born_mats[d][E] @ C[E]) for E in range(self.nE))
        return tot

    def gauge_check(self):
        """sum_{colour, spins} |M(eps1 -> p1, physical eps2)|^2 / Born^2 (must vanish)"""
        if self.channel != 'gg':
            return None
        cols = self.born_colours()
        Mp = []
        for d in range(len(self.born)):
            Mp.append([sum(self.p1[al] * self.born_mats[d][al * 4 + be] for al in range(4)) for be in range(4)])
        A = sl(self.ptb) - self.m * I4
        Bp = sl(self.pt) + self.m * I4
        tot = 0
        for d in range(len(self.born)):
            for dp in range(len(self.born)):
                ov = np.sum(np.conj(cols[dp]) * cols[d])
                for be in range(4):
                    for bp in range(4):
                        tot += ov * self.P2[be, bp] * np.trace(Bp @ Mp[d][be] @ A @ bar(Mp[dp][bp]))
        return abs(tot) / abs(self.born2())
