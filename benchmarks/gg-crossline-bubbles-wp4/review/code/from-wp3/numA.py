"""Route A numerators: public D-dimensional Dirac engine (benchmarks/qqbar-topline-eight-bubble/dirac.py),
gg closing with the public Born and helicity states (benchmarks/gg-factorized-top-current/kin.py), explicit SU(3).

Conventions (as the released top-line package and the gg kin.py): Peskin-Schroeder rules, g_s = |g_Htt| = 1,
i M = sum of diagrams, B = M_Born; HV (4-dim external states, D-dim loop algebra); Feynman gauge; physical
gluon polarisations with the opposite beam as reference (kin basis 'helicity').
Dressed gluon (light-quark bubble, one flavour, raw measure, mu^2 = 1):
    i c(D) T_F G(eps)/(16 pi^2) [ g_{mu nu}/(-k^2)^{1+eps} + k_mu k_nu/(-k^2)^{2+eps} ]  delta^{b b'}
Outer loop (i/16pi^2) d^Dk/(i pi^{D/2}).  Hence  M_G = i c G/(16 pi^2)^2 * PI_i * tree * colour * I  with
    I = int d^Dk/(i pi^{D/2}) N(k) / [ (-k^2)^{nu0} prod_j ( -(k+s_j)^2 + m_j^2 ) ],
PI_i the product of the i-factors (i gamma vertices i; ttH -i; top propagators i(p+m)/(p^2-m^2) = -i(p+m)/(m^2-p^2);
massless gluon -i g/q^2 = +i g/(-q^2); four-gluon vertex -i), tree = prod 1/(m^2 - q^2) of tree tops.
Value stored: 2 sum_{hel, colour} B^* M_G (complex; Re is the signed '2 Re' coefficient).

Colour: every graph colour tensor C[a1,a2,i,j] is decomposed exactly on the basis
    c_AB = (T^a1 T^a2)_ij,  c_BA = (T^a2 T^a1)_ij,  c_d = delta^{a1 a2} delta_ij
(gamma coefficients, exact SU(3) rationals); the graph value is split into the three colour components
value_k = gamma_k * 2 sum B^* M[c_k]; full colour = sum_k value_k.
"""
import os, sys, importlib.util
from fractions import Fraction
from itertools import product
import numpy as np
import wp3common as C

if C.EIGHT not in sys.path:
    sys.path.insert(0, C.EIGHT)
from dirac import Expr, MASS, reduce_loop      # public engine (representation free)

_spec = importlib.util.spec_from_file_location('ggkin_public', os.path.join(C.GGPUB, 'kin.py'))
kin = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(kin)

E = Expr.tok
GL = 1                    # D-dim index label of the dressed gluon
ONE = Expr.scalar()
COMPS = ('c_AB', 'c_BA', 'c_d')
BASIS = {'c_AB': kin.COL_AB, 'c_BA': kin.COL_BA,
         'c_d': np.einsum('ab,ij->abij', np.eye(8), np.eye(3)).astype(complex)}


def vtok(c):
    return 'v' + '_'.join(str(int(x)) for x in c)


def kslash():
    return E('L') - E('P')


def two():
    return Expr.scalar({(0, 0): 2})


def half_anti(v, k):
    """(v.k) as {vslash, kslash}/2 ; returned WITHOUT the 1/2 (caller multiplies the 1/2 back)"""
    return v * k + k * v


# ------------------------------------------------------------------ lines and numerators
def lines(items):
    """non-dressed loop lines in a fixed order: tops then the undressed gluon.
    Returns list of dict(shift (int 4-tuple over p1,p2,pt,ptb), mass ('mt'|'0'), token)."""
    out = []
    for y in items:
        if y[0] == 'T':
            s = tuple(y[1] * z for z in y[2])
            out.append(dict(shift=s, mass='mt', token=vtok(s), kind='top'))
    for y in items:
        if y[0] == 'u':
            s = tuple(y[1] * z for z in y[2])
            out.append(dict(shift=s, mass='0', token=vtok(s), kind='gluon'))
    return out


def _prop(y):
    if y[0] == 'T':
        sig, r = y[1], y[2]
        e = E(vtok(r)) + Expr.scalar(MASS)
        return e + kslash() if sig == 1 else e - kslash()
    return E(vtok(y[1])) + Expr.scalar(MASS)          # tree top


def _string(items, slots):
    e = ONE
    for y in items:
        t = y[0]
        if t in ('T', 't'):
            e = e * _prop(y)
        elif t == 'H':
            continue
        else:
            e = e * slots[t]
    return e


def numerators(items, part):
    """list of (label, Expr, lorentz_scale) terms; the graph numerator is sum scale*Expr (colour per label).
    Abelian: one term.  gggg loop vertex: three Lorentz structures S1, S2, S3 (see below)."""
    kinds = set(y[0] for y in items)
    k = kslash()
    if 'G' in kinds:
        g = E(GL) if part == 'metric' else k
        return [('abelian', _string(items, {'G': g, 'e1': E('e1'), 'e2': E('e2'), 'A': E('A')}), 1.0)]
    assert 'd' in kinds and 'u' in kinds
    e1, e2 = E('e1'), E('e2')
    # four-gluon vertex (a1,mu1,p1)(a2,mu2,p2)(b,beta' dressed)(c,gamma' undressed), contracted with e1, e2:
    #  S1 = e1^beta' e2^gamma',  S2 = e1^gamma' e2^beta',  S3 = (e1.e2) g^{beta' gamma'}
    if part == 'metric':
        S1 = _string(items, {'d': e1, 'u': e2})
        S2 = _string(items, {'d': e2, 'u': e1})
        S3 = _string(items, {'d': E(GL), 'u': E(GL)}, )
        return [('S1', S1, 1.0), ('S2', S2, 1.0), ('S3e', half_anti(e1, e2) * S3, 0.5)]
    # longitudinal: dressed slot kslash, vertex index beta' contracted with k
    S1 = half_anti(e1, k) * _string(items, {'d': k, 'u': e2})
    S2 = half_anti(e2, k) * _string(items, {'d': k, 'u': e1})
    S3 = half_anti(e1, e2) * _string(items, {'d': k, 'u': k})
    return [('S1', S1, 0.5), ('S2', S2, 0.5), ('S3e', S3, 0.5)]


# ------------------------------------------------------------------ colour
def colour_terms(items, info):
    """{label: C[a1,a2,i,j]} including T_F of the bubble."""
    T = kin.TG
    F = kin.FABC
    toks = [y[0] for y in items if y[0] in ('G', 'e1', 'e2', 'd', 'u', 'A')]
    if info['kind'] == 'abelian':
        # 'A': s-channel gluon on the top line, colour sum_c f^{a1 a2 c} T^c (three-gluon vertex colour)
        Cc = np.zeros((8, 8, 3, 3), complex)
        for a1 in range(8):
            for a2 in range(8):
                acc = np.zeros((3, 3), complex)
                for c in (range(8) if 'A' in toks else [None]):
                    fc = F[a1, a2, c] if c is not None else 1.0
                    if fc == 0:
                        continue
                    for b in range(8):
                        M = np.eye(3, dtype=complex)
                        for t in toks:
                            M = M @ {'G': T[b], 'e1': T[a1], 'e2': T[a2], 'A': T[c] if c is not None else None}[t]
                        acc += fc * M
                Cc[a1, a2] = C.TF * acc
        return {'abelian': Cc}
    # gggg: X1 = f^{a1 a2 e} f^{b c e}, X2 = f^{a1 b e} f^{a2 c e}, X3 = f^{a1 c e} f^{a2 b e}
    X1 = np.einsum('xye,bce->xybc', F, F)
    X2 = np.einsum('xbe,yce->xybc', F, F)
    X3 = np.einsum('xce,ybe->xybc', F, F)
    # vertex = -i [ S1 (X1 - X3) + S2 (-X1 - X2) + S3 (X2 + X3) ]   (the -i goes to PI_i)
    Xs = {'S1': X1 - X3, 'S2': -X1 - X2, 'S3e': X2 + X3}
    line = np.zeros((8, 8, 3, 3), complex)       # [b, c, i, j] string T^b ... T^c in line order
    for b in range(8):
        for c in range(8):
            M = np.eye(3, dtype=complex)
            for t in toks:
                M = M @ {'d': T[b], 'u': T[c]}[t]
            line[b, c] = M
    return {lab: C.TF * np.einsum('xybc,bcij->xyij', X, line) for lab, X in Xs.items()}


def decompose(Cc):
    """exact decomposition on (c_AB, c_BA, c_d); returns (gamma (np), Fractions, residual)"""
    B = [BASIS[k] for k in COMPS]
    G = np.array([[np.sum(np.conj(a) * b) for b in B] for a in B])
    rhs = np.array([np.sum(np.conj(a) * Cc) for a in B])
    g = np.linalg.solve(G, rhs)
    res = np.abs(Cc - sum(gi * b for gi, b in zip(g, B))).max()
    fr = []; val = []
    for x in g:
        re_ = Fraction(x.real).limit_denominator(1000); im_ = Fraction(x.imag).limit_denominator(1000)
        assert abs(float(re_) - x.real) < 1e-12 and abs(float(im_) - x.imag) < 1e-12, x
        fr.append(str(re_) if im_ == 0 else '(%s)+(%s)i' % (re_, im_))
        val.append(complex(float(re_), float(im_)))
    return np.array(val), fr, res


# ------------------------------------------------------------------ i-factors, tree
def i_factor(items, info):
    f = 1 + 0j
    for y in items:
        t = y[0]
        if t in ('G', 'd', 'e1', 'e2', 'A'):
            f *= 1j
        elif t == 'u':
            f *= 1j * 1j            # i gamma vertex  x  massless gluon propagator +i g/(-q^2)
        elif t == 'H':
            f *= -1j
        elif t in ('T', 't'):
            f *= -1j
    if info['kind'] == 'loopvertex':
        f *= -1j                    # four-gluon vertex
    return f


def tree_factor(items, P, m):
    f = 1.0
    for y in items:
        if y[0] == 't':
            q = C.vec_of(y[1], P)
            f /= (m * m - C.mdot(q, q))
    return f


# ------------------------------------------------------------------ gg closing (chiral representation)
class Closing:
    def __init__(self, ev):
        P = ev['P']
        self.P = P
        self.m = ev['mt']
        self.pt = kin.custom_point(P, ev['mt'], ev['mh'])
        self.s = C.mdot(P[0] + P[1], P[0] + P[1])
        self.hel = []
        for h in kin.HELICITIES:
            st = kin.states(self.pt, h, 'helicity')
            self.hel.append(dict(h=h, st=st, terms=kin.born_terms(self.pt, st)))
        self.w = {k: np.array([sum(np.conj(b) * kin.cdot(c, BASIS[k]) for _, c, b in H['terms'])
                               for H in self.hel]) for k in COMPS}

    def born_sq(self):
        return float(sum(np.sum(np.abs(kin.born_colour_vector(H['terms'])) ** 2) for H in self.hel))


def evaluate(red, vecs, rlist, m, per_hel):
    """reduce_loop output -> {comp: {r: {mono: D-poly array}}} summed over helicities with weights.
    per_hel: list of (weights {comp: w}, extra vecs e1, e2, closing matrix R = v ubar)"""
    sl = kin.slash
    n = len(rlist)
    out = {k: {} for k in COMPS}
    for (wts, ev, R) in per_hel:
        V = dict(vecs); V.update(ev)
        mats = {t: sl(v) for t, v in V.items()}
        rm = [sl(V[t]) for t in rlist]
        for r, strings in red.items():
            for s, coef in strings.items():
                if not coef:
                    continue
                dmax = max(dp for (_, dp) in coef)
                cD = np.zeros(dmax + 1, complex)
                for (mp_, dp), c in coef.items():
                    cD[dp] += c * m ** mp_
                if not np.any(cD):
                    continue
                ppos = [i for i, x in enumerate(s) if x == 'P']
                for assign in product(range(n), repeat=len(ppos)):
                    mono = [0] * n
                    for t in assign:
                        mono[t] += 1
                    it = iter(assign)
                    M = np.eye(4, dtype=complex)
                    for x in s:
                        M = M @ (rm[next(it)] if x == 'P' else mats[x])
                    val = np.trace(M @ R)
                    key = tuple(mono)
                    for k in COMPS:
                        w = wts[k]
                        if w == 0:
                            continue
                        tab = out[k].setdefault(r, {})
                        arr = tab.get(key)
                        if arr is None or len(arr) < len(cD):
                            na = np.zeros(len(cD) if arr is None else max(len(arr), len(cD)), complex)
                            if arr is not None:
                                na[:len(arr)] += arr
                            arr = na
                        arr[:len(cD)] += w * val * cD
                        tab[key] = arr
    return out


class GraphA:
    """Born-projected numerator tables of one light-quark graph (gg channel), per colour component and part."""

    def __init__(self, g, ev, clos=None):
        self.g = g
        self.items, self.info = g['items'], g['info']
        self.ev = ev
        self.m = ev['mt']
        P = ev['P']
        self.clos = clos or Closing(ev)
        self.lines = lines(self.items)
        self.rlist = [l['token'] for l in self.lines]
        self.ifac = i_factor(self.items, self.info)
        self.has_A = any(y[0] == 'A' for y in self.items)
        if self.has_A:
            # s-channel gluon: three-gluon vertex current u (kin.ggg_current, colour f^{a1 a2 c} stripped)
            # and its propagator -i g/s; the top-line vertex i is in i_factor
            self.ifac *= -1j / self.clos.s
        self.tree = tree_factor(self.items, P, self.m)
        vecs = {}
        for y in self.items:
            if y[0] in ('T', 't'):
                r = y[2] if y[0] == 'T' else y[1]
                vecs[vtok(r)] = C.vec_of(r, P)
        for l in self.lines:
            vecs[l['token']] = C.vec_of(l['shift'], P)
        self.vecs = vecs
        self.colour = colour_terms(self.items, self.info)
        self.gamma = {}
        for lab, Cc in self.colour.items():
            g_, fr, res = decompose(Cc)
            assert res < 1e-12, res
            self.gamma[lab] = (g_, fr)

    def tables(self, part):
        """{comp: {r: {mono: arr}}} including gamma_k and the Lorentz scale of each term."""
        out = {k: {} for k in COMPS}
        for lab, ex, scale in numerators(self.items, part):
            red = reduce_loop(ex)
            gam = self.gamma[lab][0]
            per_hel = []
            for ih, H in enumerate(self.clos.hel):
                st = H['st']
                wts = {k: self.clos.w[k][ih] * gam[ik] * scale for ik, k in enumerate(COMPS)}
                hv = {'e1': st['e1'], 'e2': st['e2']}
                if self.has_A:
                    hv['A'] = kin.ggg_current(self.clos.pt, st)
                per_hel.append((wts, hv, np.outer(st['v'], st['ubar'])))
            tabs = evaluate(red, self.vecs, self.rlist, self.m, per_hel)
            for k in COMPS:
                for r, d in tabs[k].items():
                    o = out[k].setdefault(r, {})
                    for mono, arr in d.items():
                        a = o.get(mono, np.zeros(0, complex))
                        n = max(len(a), len(arr)); b = np.zeros(n, complex)
                        b[:len(a)] += a; b[:len(arr)] += arr
                        o[mono] = b
        return out

    def pref(self, eps_list):
        """2 * i c G/(16 pi^2)^2 * PI_i * tree per eps"""
        return np.array([2 * 1j * C.cG(e) / (16 * np.pi ** 2) ** 2 for e in eps_list]) * self.ifac * self.tree
