"""Numerators of the WP4 hosts: three-gluon vertex inside the loop (new code for this review).

Host (from my WP3 host walk, graphsA.host_string): top-line string with a dressed slot 'd' (dressed gluon,
momentum k entering the top line), an undressed slot ('u', sigma_u = -1, r_u = p_b: momentum p_b - k entering
the top line), one loop top 'T', and the beam b at the loop gluon vertex.

Three-gluon vertex (Peskin-Schroeder, the convention of the public kin.ggg_current, colour f stripped, no i):
    f^{a b c} V^{mu nu rho}(pA, pB, pC),  V = g^{mu nu}(pA - pB)^rho + g^{nu rho}(pB - pC)^mu + g^{rho mu}(pC - pA)^nu
all momenta incoming.  Legs: beam (a_b, mu, +p_b), dressed (b, nu, -k), undressed (c, rho, k - p_b).
Dressed propagator (WP3 numA): [g/(-k^2)^{1+eps} + k k/(-k^2)^{2+eps}] -> metric part: dressed vertex index
contracted with the d-slot gamma; longitudinal part: the d-slot gets kslash and the vertex index gets k.
The vertex is built generically from the leg list (any order) so that the relabelling control (C3b) can use a
cyclic and an odd order (odd order with f sign flipped).
Scalars (e.k, k.v, k.k) are written as Dirac anticommutators {a, b}/2 prefixed to the string (as WP3 numA).
"""
import numpy as np
import wp4common as W
C = W.C
import numA as N
from numA import E, ONE, kslash, vtok, _string

LEG_ORDERS = {'ref': ('beam', 'd', 'u'), 'cyclic': ('d', 'u', 'beam'), 'odd': ('d', 'beam', 'u')}
ODD = {'ref': 1, 'cyclic': 1, 'odd': -1}


def beam_of(info):
    ext = info['loop_vertex_ext']
    assert len(ext) == 1 and ext[0] in ('g1', 'g2'), ext
    return ext[0]


def pb_coef(info):
    return (1, 0, 0, 0) if beam_of(info) == 'g1' else (0, 1, 0, 0)


class Mom:
    """linear combination c_k k + external vector (coefficients over p1, p2, pt, ptb)"""
    def __init__(self, ck, ext):
        self.ck = int(ck); self.ext = tuple(int(x) for x in ext)

    def __sub__(self, o):
        return Mom(self.ck - o.ck, tuple(a - b for a, b in zip(self.ext, o.ext)))

    def slash(self):
        e = Expr0()
        if self.ck:
            e = e + kslash().scale({(0, 0): self.ck})
        if any(self.ext):
            e = e + E(vtok(self.ext))
        return e


def Expr0():
    return N.Expr()


def check_items(items, info):
    kinds = [y[0] for y in items]
    assert info['kind'] == 'loopvertex' and info['loop_vertex'] == 'ggg', info
    assert kinds.count('d') == 1 and kinds.count('u') == 1 and kinds.count('T') == 1, kinds
    u = [y for y in items if y[0] == 'u'][0]
    assert u[1] == -1 and tuple(u[2]) == pb_coef(info), (u, info)


def ext_vectors(info):
    """external vector tokens used by the vertex"""
    pb = pb_coef(info)
    return {vtok(pb): pb}


def v3_terms(legs, mom):
    """The three-gluon vertex V(pA, pB, pC) for legs (A, B, C), momenta incoming (mom[leg] supports '-'):
    returns [((X, Y), v, Z)] meaning g^{XY} v^Z, summed.  Used by the loop numerator and by the C3 Born control."""
    A, B, Cc = legs
    return [((A, B), mom[A] - mom[B], Cc), ((B, Cc), mom[B] - mom[Cc], A), ((Cc, A), mom[Cc] - mom[A], B)]


def numerators(items, info, part, order='ref'):
    """list of (label, Expr, scale); graph numerator = sum scale * Expr, colour f^{a_b b c} T-string (label 'f')."""
    check_items(items, info)
    beam = beam_of(info)
    etok = {'g1': 'e1', 'g2': 'e2'}[beam]
    pb = pb_coef(info)
    zero = (0, 0, 0, 0)
    mom = {'beam': Mom(0, pb), 'd': Mom(-1, zero), 'u': Mom(1, tuple(-x for x in pb))}
    # slot kinds: 'e' (polarisation vector, a fixed token), 'open' (top-line gamma), 'k' (index contracted with k)
    kind = {'beam': 'e', 'd': 'open' if part == 'metric' else 'k', 'u': 'open'}
    terms = v3_terms(LEG_ORDERS[order], mom)
    out = []
    for n, ((X, Y), v, Z) in enumerate(terms):
        slots = {'d': None, 'u': None}
        prefix = []          # list of (Expr a, Expr b): scalar a.b = {a, b}/2
        # metric g^{XY}
        kx, ky = kind[X], kind[Y]
        pair = {X: kx, Y: ky}
        if kx == 'open' and ky == 'open':
            slots[X] = E(N.GL); slots[Y] = E(N.GL)
        elif 'e' in (kx, ky):
            other = Y if kx == 'e' else X
            if kind[other] == 'open':
                slots[other] = E(etok)
            elif kind[other] == 'k':
                prefix.append((E(etok), kslash()))
            else:
                raise ValueError('e.e')
        elif 'k' in (kx, ky):
            other = Y if kx == 'k' else X
            assert kind[other] == 'open'
            slots[other] = kslash()
        else:
            raise ValueError(pair)
        # vector v^Z
        vz = v.slash()
        if kind[Z] == 'e':
            prefix.append((E(etok), vz))
        elif kind[Z] == 'open':
            slots[Z] = vz
        elif kind[Z] == 'k':
            prefix.append((kslash(), vz))
        # longitudinal: the d-slot of the top line always carries kslash
        if part != 'metric':
            assert slots['d'] is None
            slots['d'] = kslash()
        assert slots['d'] is not None and slots['u'] is not None, (n, slots)
        s = _string(items, {'d': slots['d'], 'u': slots['u'], 'e1': E('e1'), 'e2': E('e2'), 'A': E('A')})
        scale = float(ODD[order])
        for (a, b) in prefix:
            s = (a * b + b * a) * s
            scale *= 0.5
        out.append(('f', s, scale))
    return out


def colour_f(items, info):
    """{ 'f': C[a1,a2,i,j] } = T_F sum_{b,c} f^{a_b b c} (string with T^b at d, T^c at u, T^{a} at beams)"""
    kin = N.kin
    T = kin.TG; F = kin.FABC
    beam = beam_of(info)
    toks = [y[0] for y in items if y[0] in ('d', 'u', 'e1', 'e2', 'A')]
    assert 'A' not in toks
    Cc = np.zeros((8, 8, 3, 3), complex)
    for a1 in range(8):
        for a2 in range(8):
            ab = a1 if beam == 'g1' else a2
            acc = np.zeros((3, 3), complex)
            for b in range(8):
                for c in range(8):
                    fv = F[ab, b, c]
                    if fv == 0:
                        continue
                    M = np.eye(3, dtype=complex)
                    for t in toks:
                        M = M @ {'d': T[b], 'u': T[c], 'e1': T[a1], 'e2': T[a2]}[t]
                    acc += fv * M
            Cc[a1, a2] = C.TF * acc
    return {'f': Cc}


def i_factor(items):
    """i-factors: top-line vertices i (ttg, beam), ttH -i, loop/tree top propagators -i(p+m)/(m^2-p^2) -> -i,
    undressed massless gluon +i g/(-q^2) -> +i (its top-line vertex i counted with 'u'), dressed: the i of the
    dressed propagator is in pref (2 i c G ...), its top-line vertex i with 'd'; ggg vertex: 1 (P&S, no i)."""
    f = 1 + 0j
    for y in items:
        t = y[0]
        if t in ('d', 'e1', 'e2'):
            f *= 1j
        elif t == 'u':
            f *= 1j * 1j
        elif t == 'H':
            f *= -1j
        elif t in ('T', 't'):
            f *= -1j
    return f


class GraphC(N.GraphA):
    """WP3 GraphA with the ggg loop vertex numerators and colour of this module."""

    def __init__(self, g, ev, clos=None, order='ref'):
        self.order = order
        items, info = g['items'], g['info']
        check_items(items, info)
        self.g = g
        self.items, self.info = items, info
        self.ev = ev
        self.m = ev['mt']
        P = ev['P']
        self.clos = clos or N.Closing(ev)
        self.lines = N.lines(items)
        self.rlist = [l['token'] for l in self.lines]
        self.ifac = i_factor(items)
        self.has_A = False
        self.tree = N.tree_factor(items, P, self.m)
        vecs = {}
        for y in items:
            if y[0] in ('T', 't'):
                r = y[2] if y[0] == 'T' else y[1]
                vecs[vtok(r)] = C.vec_of(r, P)
        for l in self.lines:
            vecs[l['token']] = C.vec_of(l['shift'], P)
        for tok, c in ext_vectors(info).items():
            vecs[tok] = C.vec_of(c, P)
        self.vecs = vecs
        self.colour = colour_f(items, info)
        self.gamma = {}
        for lab, Cc in self.colour.items():
            g_, fr, res = N.decompose(Cc)
            assert res < 1e-12, res
            self.gamma[lab] = (g_, fr)

    def tables(self, part):
        out = {k: {} for k in N.COMPS}
        for lab, ex, scale in numerators(self.items, self.info, part, self.order):
            red = N.reduce_loop(ex)
            for r_, strings in red.items():
                for s_ in strings:
                    for x in s_:
                        if isinstance(x, str) and x.startswith('v') and x not in self.vecs:
                            self.vecs[x] = C.vec_of(tuple(int(z) for z in x[1:].split('_')), self.ev['P'])
            gam = self.gamma[lab][0]
            per_hel = []
            for ih, H in enumerate(self.clos.hel):
                st = H['st']
                wts = {k: self.clos.w[k][ih] * gam[ik] * scale for ik, k in enumerate(N.COMPS)}
                per_hel.append((wts, {'e1': st['e1'], 'e2': st['e2']}, np.outer(st['v'], st['ubar'])))
            tabs = N.evaluate(red, self.vecs, self.rlist, self.m, per_hel)
            for k in N.COMPS:
                for r, d in tabs[k].items():
                    o = out[k].setdefault(r, {})
                    for mono, arr in d.items():
                        a = o.get(mono, np.zeros(0, complex))
                        n = max(len(a), len(arr)); b = np.zeros(n, complex)
                        b[:len(a)] += a; b[:len(arr)] += arr
                        o[mono] = b
        return out
