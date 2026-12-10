"""g g -> t tbar H: closing of top-line strings with the full gg Born, explicit helicities and SU(3) colour.

Conventions (identical to benchmarks/gg-factorized-top-current/kin.py at b078495, whose functions are used):
  Peskin-Schroeder rules, g_s = |g_Htt| = 1, i M = sum of diagrams, B = M_Born (16 helicities, explicit colour),
  HV: four-dimensional external states and s-channel index, D-dimensional loop algebra, Feynman gauge,
  physical gluon polarizations with the opposite beam as reference ('helicity'), varied to the top momentum
  ('helicity_ref_top').
  Observable: the Laurent coefficients of 2 sum_{h,c} B^* M_G  (GeV^-2), per light flavour, unaveraged;
  we store the complex coefficient; its real part is the signed '2 Re' coefficient of the public sets.

Two-loop graph value for an Abelian top-line string (light bubble on a gluon with both ends on the top line):
  weight x dressed gluon = i c(D) T_F G(eps)/(16 pi^2) [g/(-k^2)^{1+eps} + k k/(-k^2)^{2+eps}]   (raw measure,
  mu^2 = 1; derived from the massless bubble with the fermion-loop sign -1; identical to 5623f7e),
  outer loop (i/16pi^2) d^Dk/(i pi^{D/2}),  vertices i gamma (ttg, beam, s-channel), -i (ttH), top propagators
  -i (qslash+m)/(m^2-q^2), s-channel gluon -i g/s with the tree ggg current u = V(p1,p2,-Q) e1 e2 (colour f).
  M_G = -i (i M_G):  2 B^* M_G = 2 * [i c G/(16pi^2)^2] * PI_i * tree * sum_h w_h I_h
  with PI_i the product of the i's of vertices/propagators/s-channel, tree = prod 1/(m^2-q^2) of tree tops,
  w_h = sum_d conj(B_d(h)) <C_d|C_G> and I_h = int d^Dk/(i pi^{D/2}) ubar_h N v_h / dens (colour-stripped)."""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, '..', '..'))   # the repository's benchmarks/ directory (public inputs)
sys.path.insert(0, os.path.join(SRC, 'qqbar-topline-eight-bubble'))
sys.path.insert(0, os.path.join(SRC, 'gg-factorized-top-current'))
import kin                      # noqa: E402  (public gg conventions, chiral representation)
from dirac import Expr, MASS, reduce_loop   # noqa: E402  (public D-dim Dirac engine, representation free)
import integ                    # noqa: E402  (public dressed one-loop integrators)

GL = 1          # D-dim index label of the dressed gluon
TF = 0.5
MT = 173.3
MH = 125.0


def load_event(name='archived'):
    d = json.load(open(os.path.join(SRC, 'two-loop-complete-mixed-gg.json')))
    p = next(x for x in d['points'] if x['point'] == name)
    assert p['mt_GeV'] == MT and p['mh_GeV'] == MH
    mom = [np.array(v, dtype=float) for v in p['momenta_GeV']]
    return {'name': name, 'momenta': mom, 'mt': MT, 'mh': MH, 'born_reference': p.get('born')}


def vname(coef):
    return 'v' + ','.join(str(int(c)) for c in coef[2:6])


def vvec(coef, P):
    return sum(int(c) * np.asarray(P[i], float) for c, i in zip(coef[2:6], range(4)))


# ------------------------------------------------------------------ colour
def colour_tensor(items):
    """C[a1,a2,i,j] = T_F sum_b prod_{string} T^x  (x = b for the dressed pair, a1/a2 for beams, c for the
    s-channel gluon contracted with f^{a1 a2 c})."""
    T = kin.TG
    toks = [x[0] for x in items if x[0] in ('G', 'e1', 'e2', 'A')]
    C = np.zeros((8, 8, 3, 3), complex)
    for a1 in range(8):
        for a2 in range(8):
            acc = np.zeros((3, 3), complex)
            cs = range(8) if 'A' in toks else [None]
            for c in cs:
                fc = kin.FABC[a1, a2, c] if c is not None else 1.0
                if fc == 0:
                    continue
                for b in range(8):
                    M = np.eye(3, dtype=complex)
                    for t in toks:
                        M = M @ {'G': T[b], 'e1': T[a1], 'e2': T[a2], 'A': T[c] if c is not None else None}[t]
                    acc += fc * M
            C[a1, a2] = TF * acc
    return C


# ------------------------------------------------------------------ i-factors, tree factors, numerators
def i_factor(items, s):
    f = 1 + 0j
    for x in items:
        t = x[0]
        if t in ('G', 'e1', 'e2', 'A'):
            f *= 1j
        elif t == 'H':
            f *= -1j
        elif t in ('T', 't'):
            f *= -1j
    if any(x[0] == 'A' for x in items):
        f *= -1j / s
    return f


def tree_factor(items, P, m):
    f = 1.0
    for x in items:
        if x[0] == 't':
            q = vvec(x[1], P)
            f /= (m * m - kin.mdot(q, q))
    return f


def tops_of(items):
    return [vname(x[1]) for x in items if x[0] == 'T']


def numerator(items, kind):
    """kind: 'metric' (gamma^mu .. gamma_mu), 'long' (kslash .. kslash), 'metric0' (metric, k = 0 in loop tops)"""
    E = Expr.tok
    e = Expr.scalar()
    for x in items:
        t = x[0]
        if t == 'G':
            f = E(GL) if kind in ('metric', 'metric0') else (E('L') - E('P'))
        elif t == 'T':
            f = E(vname(x[1])) + Expr.scalar(MASS)
            if kind != 'metric0':
                f = f + E('L') - E('P')
        elif t == 't':
            f = E(vname(x[1])) + Expr.scalar(MASS)
        elif t == 'H':
            continue
        elif t in ('e1', 'e2', 'A'):
            f = E(t)
        else:
            raise ValueError(t)
        e = e * f
    return e


# ------------------------------------------------------------------ closing
class Closing:
    """Per-helicity spinors, polarizations and Born weights for a given colour tensor."""

    def __init__(self, ev, basis='helicity'):
        self.ev = ev
        self.basis = basis
        P = ev['momenta']
        self.P = P
        self.m = ev['mt']
        self.s = kin.mdot(P[0] + P[1], P[0] + P[1])
        self.hel = []
        for h in kin.HELICITIES:
            st = kin.states(ev, h, basis)
            terms = kin.born_terms(ev, st)
            u = kin.ggg_current(ev, st)
            self.hel.append(dict(h=h, st=st, terms=terms, u=u))

    def born_sq(self):
        tot = 0.0
        for H in self.hel:
            B = kin.born_colour_vector(H['terms'])
            tot += np.sum(np.abs(B) ** 2)
        return tot

    def weights(self, C):
        return [sum(np.conj(b) * kin.cdot(c, C) for _, c, b in H['terms']) for H in self.hel]

    def vecs_base(self):
        P = self.P
        return {}


def evaluate(red, vecs, rlist, close, m, gam=kin.GAM):
    """Chiral-representation analogue of dirac.evaluate_tables.
    close: ('A', [R_0..R_3]) -> sum_a Tr[left gamma^a right R_a]; ('S', R) -> Tr[string R]."""
    from itertools import product
    sl = kin.slash
    n = len(rlist)
    mats = {k: sl(v) for k, v in vecs.items()}
    rm = [sl(vecs[t]) for t in rlist]
    out = {}
    for r, strings in red.items():
        tab = out.setdefault(r, {})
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
            apos = s.index('A') if close[0] == 'A' else None
            for assign in product(range(n), repeat=len(ppos)):
                mono = [0] * n
                for t in assign:
                    mono[t] += 1
                it = iter(assign)
                seq = []
                for x in s:
                    if x == 'P':
                        seq.append(rm[next(it)])
                    elif x == 'A':
                        seq.append(None)
                    else:
                        seq.append(mats[x])
                if apos is None:
                    M = np.eye(4, dtype=complex)
                    for X in seq:
                        M = M @ X
                    val = np.trace(M @ close[1])
                else:
                    left = np.eye(4, dtype=complex)
                    for X in seq[:apos]:
                        left = left @ X
                    right = np.eye(4, dtype=complex)
                    for X in seq[apos + 1:]:
                        right = right @ X
                    val = 0j
                    for a in range(4):
                        val += np.trace(left @ gam[a] @ right @ close[1][a])
                key = tuple(mono)
                arr = tab.get(key)
                if arr is None or len(arr) < len(cD):
                    na = np.zeros(max(len(cD), 0 if arr is None else len(arr)), complex)
                    if arr is not None:
                        na[:len(arr)] += arr
                    arr = na
                arr[:len(cD)] += val * cD
                tab[key] = arr
    return out


def merge(tabs_list):
    out = {}
    for tab in tabs_list:
        for r, d in tab.items():
            o = out.setdefault(r, {})
            for mono, arr in d.items():
                a = o.get(mono, np.zeros(0, complex))
                n = max(len(a), len(arr)); b = np.zeros(n, complex)
                b[:len(a)] += a; b[:len(arr)] += arr
                o[mono] = b
    return out


def scale_tab(tab, f):
    return {r: {mono: arr * f for mono, arr in d.items()} for r, d in tab.items()}


class GraphEval:
    """Helicity- and colour-summed numerator tables of one string, closed with the gg Born."""

    def __init__(self, s, clos):
        self.s = s
        self.items = s['items']
        self.clos = clos
        P = clos.P
        self.m = clos.m
        self.C = colour_tensor(self.items)
        self.w = clos.weights(self.C)
        self.ifac = i_factor(self.items, clos.s)
        self.tree = tree_factor(self.items, P, self.m)
        self.tops = tops_of(self.items)
        self.rvecs = [vvec(x[1], P) for x in self.items if x[0] == 'T']
        self.base_vecs = {vname(x[1]): vvec(x[1], P) for x in self.items if x[0] in ('T', 't')}
        self.has_A = any(x[0] == 'A' for x in self.items)
        self.has_e = any(x[0] in ('e1', 'e2') for x in self.items)
        weight = s.get('weight')
        assert weight == 'InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(1)/AutG(1)', weight

    def close_red(self, red):
        tabs = []
        if not self.has_e:
            if self.has_A:
                R = [sum(w * (kin.METRIC @ H['u'])[a] * np.outer(H['st']['v'], H['st']['ubar'])
                         for w, H in zip(self.w, self.clos.hel)) for a in range(4)]
                return evaluate(red, self.base_vecs, self.tops, ('A', R), self.m)
            R = sum(w * np.outer(H['st']['v'], H['st']['ubar']) for w, H in zip(self.w, self.clos.hel))
            return evaluate(red, self.base_vecs, self.tops, ('S', R), self.m)
        for w, H in zip(self.w, self.clos.hel):
            if w == 0:
                continue
            vecs = dict(self.base_vecs)
            vecs['e1'] = H['st']['e1']; vecs['e2'] = H['st']['e2']
            if self.has_A:
                R = [w * (kin.METRIC @ H['u'])[a] * np.outer(H['st']['v'], H['st']['ubar']) for a in range(4)]
                tabs.append(evaluate(red, vecs, self.tops, ('A', R), self.m))
            else:
                R = w * np.outer(H['st']['v'], H['st']['ubar'])
                tabs.append(evaluate(red, vecs, self.tops, ('S', R), self.m))
        return merge(tabs)

    def table(self, kind):
        return self.close_red(reduce_loop(numerator(self.items, kind)))

    def pref(self, eps_list):
        """2 * i c G/(16 pi^2)^2 * PI_i * tree, per eps"""
        return np.array([2 * 1j * integ.cG(e) / (16 * np.pi ** 2) ** 2 for e in eps_list]) * self.ifac * self.tree


def transport(c, l):
    """c: {n: complex} Laurent coefficients; multiply by exp(l eps).  Returns new dict over the same orders."""
    ns = sorted(c)
    out = {}
    for n in ns:
        acc = 0j
        for k in range(0, n - ns[0] + 1):
            acc += l ** k / math.factorial(k) * c[n - k]
        out[n] = acc
    return out


GAMMA_E = 0.57721566490153286


def chart_l(chart, mt):
    l = 0.0
    if chart.endswith('mu=mt'):
        l += 2 * math.log(mt * mt)
    if chart.startswith('exp'):
        l += 2 * GAMMA_E
    return l
