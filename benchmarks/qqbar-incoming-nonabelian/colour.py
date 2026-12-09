"""Exact SU(3) colour factors (standard library only).

Gaussian rationals (re, im as Fractions) and an exact basis of sl(3):
  t_A = E_ij (i != j, 6 elements), H1 = diag(1,-1,0), H2 = diag(1,1,-2);
  dual basis under Tr(XY):  E_ij -> E_ji,  H1 -> H1/2,  H2 -> H2/6.
Completeness  sum_a T^a_ij T^a_kl = (1/2)(d_il d_jk - d_ij d_kl/3)  =  (1/2) sum_A (t_A)_ij (t^A)_kl,
so every contracted adjoint index becomes a sum over A with weight 1/2, t_A at its first occurrence and
the dual t^A at its second.  f^{abc} = -2i Tr([T^a, T^b] T^c) exactly.
"""
from fractions import Fraction as Fr
import itertools


class GQ:
    """Gaussian rational"""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(self, o):
        o = _g(o)
        return GQ(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = _g(o)
        return GQ(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return GQ(-self.re, -self.im)

    def __mul__(self, o):
        o = _g(o)
        return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = _g(o)
        n = o.re * o.re + o.im * o.im
        return GQ((self.re * o.re + self.im * o.im) / n, (self.im * o.re - self.re * o.im) / n)

    def __eq__(self, o):
        o = _g(o)
        return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def __bool__(self):
        return bool(self.re or self.im)

    def __complex__(self):
        return complex(float(self.re), float(self.im))

    def __repr__(self):
        return "GQ(%s, %s)" % (self.re, self.im)

    def to_json(self):
        return [str(self.re), str(self.im)]

    @staticmethod
    def from_json(v):
        return GQ(Fr(v[0]), Fr(v[1]))

    def text(self):
        if not self.im:
            return str(self.re)
        if not self.re:
            return "%si" % self.im
        return "%s%+si" % (self.re, self.im) if self.im.denominator == 1 else "%s + (%s)i" % (self.re, self.im)


I = GQ(0, 1)


def _g(x):
    return x if isinstance(x, GQ) else GQ(x)


def ipow(k):
    return [GQ(1), GQ(0, 1), GQ(-1), GQ(0, -1)][k % 4]


# ------------------------------------------------------------------ 3x3 matrices over GQ (tuples of rows)
def mzero():
    return [[GQ() for _ in range(3)] for _ in range(3)]


def meye():
    m = mzero()
    for i in range(3):
        m[i][i] = GQ(1)
    return m


def mmul(a, b):
    out = mzero()
    for i in range(3):
        for k in range(3):
            if a[i][k]:
                for j in range(3):
                    if b[k][j]:
                        out[i][j] = out[i][j] + a[i][k] * b[k][j]
    return out


def mscale(a, c):
    return [[x * c for x in row] for row in a]


def madd(a, b, c=1):
    return [[x + y * c for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def mtrace(a):
    return a[0][0] + a[1][1] + a[2][2]


def _E(i, j):
    m = mzero()
    m[i][j] = GQ(1)
    return m


def _diag(d):
    m = mzero()
    for i, x in enumerate(d):
        m[i][i] = GQ(x)
    return m


BASIS, DUAL = [], []
for i, j in itertools.permutations(range(3), 2):
    BASIS.append(_E(i, j))
    DUAL.append(_E(j, i))
BASIS.append(_diag([1, -1, 0]))
DUAL.append(_diag([Fr(1, 2), Fr(-1, 2), 0]))
BASIS.append(_diag([1, 1, -2]))
DUAL.append(_diag([Fr(1, 6), Fr(1, 6), Fr(-1, 3)]))
for A in range(8):
    for B in range(8):
        assert mtrace(mmul(BASIS[A], DUAL[B])) == (GQ(1) if A == B else GQ(0))


def f_abc(X, Y, Z):
    """f^{abc} with generators X, Y, Z substituted: -2i Tr([X,Y] Z)"""
    comm = madd(mmul(X, Y), mmul(Y, X), -1)
    return GQ(0, -2) * mtrace(mmul(comm, Z))


def colour_factor(open_line, loops, fs, labels, gstar):
    """Exact C with  (graph colour)^a = C T^a.

    open_line: gluon labels of the T's along the open quark line (matrix order, left to right)
    loops:     list of closed fermion loops, each a list of gluon labels (trace order)
    fs:        list of (la, lb, lc) for f^{la lb lc}
    labels:    internal gluon labels (each occurs exactly twice among open_line, loops, fs)
    gstar:     label of g* (occurs once inside; closed here with T^{g*} and a trace)
    C = sum_a Tr(G^a T^a) / Tr(T^a T^a) with Tr(T^a T^a) = C_F N = 4.
    """
    slots = [("o", i, l) for i, l in enumerate(open_line)]
    slots += [("l%d" % n, i, l) for n, lp in enumerate(loops) for i, l in enumerate(lp)]
    slots += [("f%d" % n, i, l) for n, f in enumerate(fs) for i, l in enumerate(f)]
    allabels = list(labels) + [gstar]
    occ = {l: [] for l in allabels}
    for s in slots:
        occ[s[2]].append(s)
    for l in labels:
        assert len(occ[l]) == 2, (l, occ[l])
    assert len(occ[gstar]) == 1
    first = {l: occ[l][0] for l in allabels}
    total = GQ()
    for assign in itertools.product(range(8), repeat=len(allabels)):
        A = dict(zip(allabels, assign))

        def gen(slot):
            l = slot[2]
            return BASIS[A[l]] if slot == first[l] else DUAL[A[l]]
        w = GQ(1)
        for n, f in enumerate(fs):
            w = w * f_abc(*(gen(("f%d" % n, i, l)) for i, l in enumerate(f)))
            if not w:
                break
        if not w:
            continue
        for n, lp in enumerate(loops):
            M = meye()
            for i, l in enumerate(lp):
                M = mmul(M, gen(("l%d" % n, i, l)))
            w = w * mtrace(M)
            if not w:
                break
        if not w:
            continue
        M = meye()
        for i, l in enumerate(open_line):
            M = mmul(M, gen(("o", i, l)))
        M = mmul(M, DUAL[A[gstar]])  # closing T^{g*}: second occurrence of the g* index
        w = w * mtrace(M)
        total = total + w * Fr(1, 2) ** len(allabels)
    return total / 4
