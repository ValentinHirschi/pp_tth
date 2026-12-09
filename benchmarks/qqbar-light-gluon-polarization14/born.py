"""Exact Born overlaps <B|B_k> from the pinned binary64 event momenta (standard library only).

The formula is the one of benchmarks/qqbar-bridge-partners/analytic.py (born_overlaps): sum over spins and
colours, unaveraged, GeV^-2, colour factor Tr(T^a T^b) Tr(T^a T^b) = 2, k = 0 Higgs next to t, k = 1 next to
tbar:
    <B|B_k> = 2/s^2 sum_{kk, a, b} g_aa g_bb conj(L_ab) H_{k kk}^{ab},   L_ab = Tr(p2 g^a p1 g^b),
    H = Tr((p3 + m) N_k^a (p4 - m) bar(N_kk^b)),  N_0 = (P0 + m) g^mu / D0,  N_1 = g^mu (P1 + m) / D1,
    P0 = p3 + p5, P1 = -(p4 + p5), D = P^2 - m^2.
Here every binary64 input (momenta, m_t) is converted exactly to a rational number and the traces are done
with explicit Dirac matrices over Q(i): the result is the exact value for the given binary64 inputs (real;
the imaginary part is exactly zero).  The shared upstream value used by the producer and reviewer is the
binary64 numpy evaluation of the same formula; the difference is the 'shared Born precision' component of
the error model.
"""
from fractions import Fraction as Fr

import common as K


class Q:
    """Gaussian rational"""
    __slots__ = ("r", "i")

    def __init__(self, r, i=0):
        self.r, self.i = Fr(r), Fr(i)

    def __add__(self, o):
        return Q(self.r + o.r, self.i + o.i)

    def __sub__(self, o):
        return Q(self.r - o.r, self.i - o.i)

    def __mul__(self, o):
        if isinstance(o, Q):
            return Q(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)
        return Q(self.r * o, self.i * o)

    def conj(self):
        return Q(self.r, -self.i)


Z = Q(0)


def mat(rows):
    return [[x if isinstance(x, Q) else Q(x) for x in r] for r in rows]


def mmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(4)), Z) for j in range(4)] for i in range(4)]


def madd(A, B, c=1):
    return [[A[i][j] + B[i][j] * c for j in range(4)] for i in range(4)]


def mscale(A, c):
    return [[A[i][j] * c for j in range(4)] for i in range(4)]


def trace(A):
    return sum((A[i][i] for i in range(4)), Z)


def dagger(A):
    return [[A[j][i].conj() for j in range(4)] for i in range(4)]


I_, J_ = Q(0, 1), Q(0, -1)
G0 = mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
G1 = mat([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])
G2 = mat([[0, 0, 0, J_], [0, 0, I_, 0], [0, I_, 0, 0], [J_, 0, 0, 0]])
G3 = mat([[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]])
GAM = [G0, G1, G2, G3]
MET = [1, -1, -1, -1]
ONE = mat([[1 if i == j else 0 for j in range(4)] for i in range(4)])


def sl(p):
    out = mat([[0] * 4 for _ in range(4)])
    for m in range(4):
        out = madd(out, GAM[m], MET[m] * p[m])
    return out


def bar(M):
    return mmul(mmul(G0, dagger(M)), G0)


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def exact_inputs(event):
    p = [[Fr(x) for x in v] for v in event["momenta_GeV"]]
    return p, Fr(event["mt_GeV"])


def born_overlaps_exact(event, mt=None):
    """(<B|B_0>, <B|B_1>, s) as Fractions (imaginary parts checked to vanish)"""
    (p1, p2, p3, p4, p5), m = exact_inputs(event)
    if mt is not None:
        m = Fr(mt)
    s = mdot([a + b for a, b in zip(p1, p2)], [a + b for a, b in zip(p1, p2)])
    P = [[a + b for a, b in zip(p3, p5)], [-(a + b) for a, b in zip(p4, p5)]]
    D = [mdot(x, x) - m * m for x in P]
    mI = mscale(ONE, m)

    def N(k, mu):
        if k == 0:
            return mscale(mmul(madd(sl(P[0]), mI), GAM[mu]), 1 / D[0])
        return mscale(mmul(GAM[mu], madd(sl(P[1]), mI)), 1 / D[1])
    S1, S2 = sl(p1), sl(p2)
    L = [[trace(mmul(mmul(mmul(S2, GAM[a]), S1), GAM[b])) for b in range(4)] for a in range(4)]
    A3 = madd(sl(p3), mI)
    A4 = madd(sl(p4), mI, -1)
    Ns = {(k, mu): N(k, mu) for k in (0, 1) for mu in range(4)}
    Nb = {(k, mu): bar(Ns[(k, mu)]) for k in (0, 1) for mu in range(4)}
    out = []
    for k in (0, 1):
        tot = Z
        for kk in (0, 1):
            for a in range(4):
                left = mmul(mmul(A3, Ns[(k, a)]), A4)
                for b in range(4):
                    H = trace(mmul(left, Nb[(kk, b)]))
                    tot = tot + L[a][b].conj() * H * (MET[a] * MET[b])
        val = tot * (Fr(2) / (s * s))
        assert val.i == 0, "Born overlap not real"
        out.append(val.r)
    return out[0], out[1], s


def load_event(name):
    e = K.load_json(K.EVENTS[name])
    return {"name": e["name"], "mt_GeV": e["mt_GeV"], "mh_GeV": e["mh_GeV"], "momenta_GeV": e["momenta_GeV"]}


if __name__ == "__main__":
    for n in K.EVENTS:
        b0, b1, s = born_overlaps_exact(load_event(n))
        print(n, float(b0), float(b1), float(b0 + b1), float(s))
