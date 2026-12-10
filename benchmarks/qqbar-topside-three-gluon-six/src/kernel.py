"""Reusable kernel: the light-bubble-dressed one-loop top current with an OPEN s-channel index alpha.

A graph is given by its top-line slot sequence (topo.py), written from the ubar(p3) end to the v(p4) end:
  'H' Higgs (injects -pH), 'u' undressed gluon to the 3g vertex (injects Q+k), 'd' dressed gluon to the
  3g vertex (injects -k), 'S' s-channel gluon on the line (injects Q), 'd1'/'d2' dressed gluon with both
  ends on the line (inject -k / +k).
k is the momentum of the dressed line (x0 line, power nu0).  Other loop lines are k + r_i (mass m_i).
Momenta are integer tuples over (p1, p2, p3, p4); pH = p1 + p2 - p3 - p4, Q = p1 + p2.

Numerator strings use the tokens of the public D-dim Dirac engine (dirac.py): 'L' (loop l, k = l - P),
'P' (Feynman shift), 'A' (4-dim gamma_alpha, the open s-channel index), named fixed 4-vectors, ints
(D-dim indices).  A momentum-carried alpha, v_alpha, is written as {vslash, gamma_alpha}/2 inserted at the
left end of the string (it is proportional to the unit matrix), so every string has exactly one 'A'.

3g vertex (Peskin-Schroeder, all momenta incoming, colour f^{a b c}, a = s-channel, b = dressed, c = undressed):
  V_{alpha mu nu}(Q, k, -Q-k) = g_{alpha mu}(Q-k)_nu + g_{mu nu}(Q+2k)_alpha + g_{nu alpha}(-2Q-k)_mu .
Metric part: dressed slot gamma_mu, undressed slot gamma_nu, contracted with V.
Longitudinal part: dressed slot kslash and the 3g index mu contracted with k.
All strings are generated with an overall factor 2 (the anticommutator halves); HALF = 0.5 restores it.
"""
from dirac import Expr, MASS, reduce_loop, evaluate_tables
import numpy as np

HALF = 0.5
E = Expr.tok
P1, P2, P3, P4 = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
Qv = (1, 1, 0, 0)
PH = (1, 1, -1, -1)


def vadd(a, b, s=1):
    return tuple(x + s * y for x, y in zip(a, b))


def vname(c):
    return 'v' + '_'.join(str(x) for x in c)


def vec(c, ev):
    """numeric 4-vector of an integer tuple over (p1, p2, p3, p4) for event momenta ev (5 x 4 array)"""
    return sum(ci * np.asarray(ev[i], float) for i, ci in enumerate(c))


def ks():
    return E('L') - E('P')


def slash(c):
    return E(vname(c))


INJ = {'H': (0, tuple(-x for x in PH)), 'u': (1, Qv), 'd': (-1, (0, 0, 0, 0)), 'S': (0, Qv), 'd1': (-1, (0, 0, 0, 0)),
       'd2': (1, (0, 0, 0, 0))}
# injection (k coefficient, vector):  mom_right = mom_left - injection


def walk(seq):
    """propagators between consecutive slots: list of (sigma, c) with momentum sigma*k + c."""
    sig, c = 0, P3
    props = []
    for j, s in enumerate(seq):
        a, v = INJ[s]
        sig, c = sig - a, vadd(c, v, -1)
        if j < len(seq) - 1:
            props.append((sig, c))
    assert sig == 0 and c == vadd((0, 0, 0, 0), P4, -1), (seq, sig, c)
    return props


def lines_of(seq, kind):
    """loop lines other than the dressed one, as (r tuple, massive?), in a fixed order, and the props"""
    props = walk(seq)
    lines = []
    if kind == '3g':
        lines.append((Qv, False))          # undressed gluon: momentum Q + k
    for sig, c in props:
        if sig:
            r = c if sig == 1 else tuple(-x for x in c)
            lines.append((r, True))
    return lines, props


def prop_expr(sig, c):
    if sig == 0:
        return slash(c) + Expr.scalar(MASS)
    e = slash(c) + Expr.scalar(MASS)
    return e + ks() if sig == 1 else e - ks()


def numerator(seq, kind, part, ggg_sign=1):
    """Expr (times 2 for '3g') of the open-alpha top string; part in {'metric','long'}"""
    props = walk(seq)
    P = [prop_expr(s, c) for s, c in props]
    MU = 1   # D-dim index label

    def string(slots, prefix=None):
        it = iter(P)
        e = Expr.scalar() if prefix is None else prefix
        for j, s in enumerate(seq):
            e = e * slots[s]
            if j < len(seq) - 1:
                e = e * next(it)
        return e

    one = Expr.scalar()
    A = E('A')
    Qs = slash(Qv)
    k = ks()
    if kind == 'abelian':
        if part == 'metric':
            slots = {'H': one, 'S': A, 'd1': E(MU), 'd2': E(MU)}
        else:
            slots = {'H': one, 'S': A, 'd1': k, 'd2': k}
        return string(slots)
    assert kind == '3g'
    two = Expr.scalar({(0, 0): 2})
    anti = lambda a, b: a * b + b * a
    if part == 'metric':
        t1 = string({'H': one, 'd': A, 'u': Qs - k}) * two
        t2 = string({'H': one, 'd': E(MU), 'u': E(MU)}, prefix=anti(Qs + k + k, A))
        t3 = string({'H': one, 'd': -(Qs + Qs + k), 'u': A}) * two
    elif part == 'long':
        t1 = string({'H': one, 'd': k, 'u': Qs - k}, prefix=anti(k, A))
        t2 = string({'H': one, 'd': k, 'u': k}, prefix=anti(Qs + k + k, A))
        t3 = string({'H': one, 'd': k, 'u': A}, prefix=anti(-(Qs + Qs + k), k))
    else:
        raise ValueError(part)
    tot = t1 + t2 + t3
    return tot if ggg_sign == 1 else -tot


def colour_order(seq):
    """+1 if the dressed gluon (b) precedes the undressed one (c) along the line from ubar(p3): f^{abc} T^b T^c"""
    return 1 if seq.index('d') < seq.index('u') else -1


class Kernel:
    """Numerator tables of one graph closed with a closing matrix R_alpha (lower alpha), ready for integ2."""

    def __init__(self, seq, kind, ev, mt, R_alpha, ggg_sign=1):
        self.seq, self.kind = seq, kind
        self.lines, self.props = lines_of(seq, kind)
        self.mt = mt
        self.ev = ev
        vecs = {}
        tok = set()
        for s, c in self.props:
            tok.add(c)
        for r, _ in self.lines:
            tok.add(r)
        tok.add(Qv)
        for c in tok:
            vecs[vname(c)] = vec(c, ev)
        self.vecs = vecs
        self.rlist = [vname(r) for r, _ in self.lines]
        self.rvecs = [vec(r, ev) for r, _ in self.lines]
        self.masses = [mt if mass else 0.0 for _, mass in self.lines]
        self.tree = 1.0
        for s, c in self.props:
            if s == 0:
                q = vec(c, ev)
                self.tree /= (mt * mt - (q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2))
        self.R = R_alpha
        self.ggg_sign = ggg_sign
        self._tabs = {}

    def red(self, part):
        return reduce_loop(numerator(self.seq, self.kind, part, self.ggg_sign))

    def tab(self, part):
        if part not in self._tabs:
            self._tabs[part] = evaluate_tables(self.red(part), self.vecs, self.rlist, self.R, self.mt)
        return self._tabs[part]

    @property
    def half(self):
        return HALF if self.kind == '3g' else 1.0
