"""Events, Born, closing matrices R_alpha, explicit SU(3) colour.
Inputs are read-only public files of this repository, located relative to this package
(override with $PPTTH_REPO for an out-of-tree replica); their sha256 are pinned in PINS."""
import json, math, os
from fractions import Fraction
import numpy as np
from dirac import slash, mdot, GAM, METRIC

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get('PPTTH_REPO', os.path.normpath(os.path.join(HERE, '..', '..')))
CHARTS = os.path.join(REPO, 'reduction/fixtures/point-table-campaign.json')
AUTH = os.path.join(REPO, 'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json')
PINS = {
    'reduction/fixtures/point-table-campaign.json': 'fe4daa1355148af960c5ea1bfa4f1b191c2bc34609138e1ad52f05076252e5c5',
    'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json': '12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7',
    'benchmarks/qqbar-topline-nl.json': 'bfc8c596124ebfb7c0b1927518f3405cc91775d674bbb38d7bb874f4f8b1b87c',
    'benchmarks/qqbar-topline-nl-graphs.jsonl': 'aa20edbf2dc427ec7e120702701dcb178f19e6a9e70e527f16b88a4e4b6dbb82',
    'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz': 'cc463b2921e846b3d2723a3739f3341add6abe2435a638ee53398230d7076832',
}


def check_pins():
    import hashlib
    for p, h in PINS.items():
        got = hashlib.sha256(open(os.path.join(REPO, p), 'rb').read()).hexdigest()
        if got != h:
            raise SystemExit('input pin mismatch: %s %s != %s' % (p, got, h))


def frac(s):
    a, b = s.split('/')
    return int(a) / int(b)


def point_from_chart(coords, mt):
    """Same geometric map as PhaseSpacePoint::from_invariants (Orientation::Positive)."""
    h, s, t13, t14, t23, t24 = coords
    rs = math.sqrt(s)

    def longitudinal(t1, t2):
        minus = (1 - t1) / rs
        plus = (1 - t2) / rs
        return (plus + minus) / 2, (plus - minus) / 2, plus * minus - 1

    et, zt, rt2 = longitudinal(t13, t23)
    eu, zu, ru2 = longitudinal(t14, t24)
    dot_tu = (h + 2 - s - t13 - t14 - t23 - t24) / 2
    tdot = et * eu - zt * zu - dot_tu
    rt, ru = math.sqrt(max(rt2, 0)), math.sqrt(max(ru2, 0))
    if rt >= ru:
        xu = tdot / rt
        xt, yt, yu = rt, 0.0, -math.sqrt(max(ru2 - xu * xu, 0))
    else:
        xt = tdot / ru
        yt, xu, yu = math.sqrt(max(rt2 - xt * xt, 0)), ru, 0.0
    beam = rs / 2
    P = np.array([[beam, 0, 0, beam], [beam, 0, 0, -beam], [et, xt, yt, zt], [eu, xu, yu, zu],
                  [rs - et - eu, -xt - xu, -yt - yu, -zt - zu]]) * mt
    return P


def events():
    d = json.load(open(CHARTS))
    ev = {}
    for e in d['events']:
        if e['archive_index'] in (0, 3):
            P = point_from_chart([frac(c) for c in e['point']['coordinates']], 173.3)
            name = {0: 'archived500', 3: 'archived750'}[e['archive_index']]
            ev[name] = dict(P=P, mt=173.3, mh=173.3 * math.sqrt(frac(e['point']['coordinates'][0])),
                            source='point-table-campaign archive_index %d' % e['archive_index'])
    a = json.load(open(AUTH))
    ev['authors1tev'] = dict(P=np.array(a['momenta_GeV']), mt=a['mt_GeV'], mh=a['mh_GeV'],
                             source='qqbar-bridge-partners/fixtures/authors1tev-point.json')
    return ev


class Kin:
    def __init__(self, e):
        P = e['P']
        self.p1, self.p2, self.p3, self.p4, self.pH = [np.array(x, float) for x in P]
        self.m = e['mt']
        self.Q = self.p1 + self.p2
        self.s = mdot(self.Q, self.Q)
        self.qA = self.p3 + self.pH          # internal top, ordering A (H on the top side)
        self.qB = self.p3 - self.Q           # internal top, ordering B (= -p4 - pH)
        m = self.m
        self.cA = 1j / (m * m - mdot(self.qA, self.qA))
        self.cB = 1j / (m * m - mdot(self.qB, self.qB))
        lo = lambda p: METRIC @ p
        p1l, p2l = lo(self.p1), lo(self.p2)
        L = 4 * (np.outer(p1l, p2l) + np.outer(p2l, p1l) - METRIC * mdot(self.p1, self.p2))
        self.L = L
        I4 = np.eye(4)
        # conjugated Born string (bar): cA* gamma^beta (qA+m) + cB* (qB+m) gamma^beta
        bar = [np.conj(self.cA) * GAM[b] @ (slash(self.qA) + m * I4) +
               np.conj(self.cB) * (slash(self.qB) + m * I4) @ GAM[b] for b in range(4)]
        self.Ra = [sum(L[a, b] * (slash(self.p4) - m * I4) @ bar[b] @ (slash(self.p3) + m * I4)
                       for b in range(4)) for a in range(4)]
        # Born top strings (gamma^alpha explicit)
        self.borntop = [self.cA * (slash(self.qA) + m * I4) @ GAM[a] + self.cB * GAM[a] @ (slash(self.qB) + m * I4)
                        for a in range(4)]

    def heavy(self, Gam):
        """sum_alpha Tr[Gam^alpha R_alpha]"""
        return sum(np.trace(Gam[a] @ self.Ra[a]) for a in range(4))

    def born2(self):
        return (2.0 / self.s ** 2 * self.heavy(self.borntop)).real

    def vecs(self):
        return dict(p3=self.p3, p4=self.p4, mp4=-self.p4, qA=self.qA, qB=self.qB)


# ------------------------- colour -------------------------
def gellmann():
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


def colour_factors():
    T = gellmann()
    # checks
    CF = np.einsum('aij,ajk->ik', T, T)
    trTT = np.einsum('aij,bji->ab', T, T)
    f = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            comm = T[a] @ T[b] - T[b] @ T[a]
            for c in range(8):
                f[a, b, c] = (-2j * np.trace(comm @ T[c])).real
    CA = np.einsum('acd,bcd->ab', f, f)
    born = np.einsum('aji,akl->ijkl', T, T)          # light (j <- i) x top (k <- l)
    nborn = np.sum(np.abs(born) ** 2).real
    # bubble: Tr(T^b T^b') on the light loop, per flavour
    bub = trTT
    span = np.einsum('aji,bc,bkm,amn,cnl->ijkl', T, bub, T, T, T)   # T^b T^a T^c Tr(T^b T^c)
    side_left = np.einsum('aji,bc,bkm,cmn,anl->ijkl', T, bub, T, T, T)   # T^b T^c T^a
    side_right = np.einsum('aji,bc,akm,bmn,cnl->ijkl', T, bub, T, T, T)  # T^a T^b T^c
    proj = lambda X: np.sum(np.conj(born) * X)
    return dict(CF=CF[0, 0].real, CF_offdiag=float(np.max(np.abs(CF - CF[0, 0] * np.eye(3)))),
                TF=trTT[0, 0].real, CA=CA[0, 0].real,
                born_colour_sum=nborn,
                spanning=proj(span).real, spanning_imag=proj(span).imag,
                side_left=proj(side_left).real, side_right=proj(side_right).real)
