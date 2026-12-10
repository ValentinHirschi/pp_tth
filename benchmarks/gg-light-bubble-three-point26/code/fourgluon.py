"""Four-gluon-vertex graphs: both beams enter a g g g g vertex whose other two legs are loop gluons ending on the
open top line; one of them carries the light bubble (dressed), the other is bare (Feynman gauge).

  4g vertex (Peskin-Schroeder, g_s = 1), legs (a1, mu1=eps1), (a2, mu2=eps2), (x, alpha) dressed, (y, beta) bare:
    -i [ f^{a1 a2 e} f^{x y e} (g^{mu1 alpha} g^{mu2 beta} - g^{mu1 beta} g^{mu2 alpha})
       + f^{a1 x e} f^{a2 y e} (g^{mu1 mu2} g^{alpha beta} - g^{mu1 beta} g^{mu2 alpha})
       + f^{a1 y e} f^{a2 x e} (g^{mu1 mu2} g^{alpha beta} - g^{mu1 alpha} g^{mu2 beta}) ]
  Lorentz structures after contraction with eps1, eps2:  S1 = eps1^alpha eps2^beta, S2 = eps2^alpha eps1^beta,
  S3 = (eps1.eps2) g^{alpha beta}.   term1 = S1 - S2, term2 = S3 - S2, term3 = S3 - S1.
  Dressed metric part: alpha contracted into the top line (D-dim); longitudinal part: K^alpha K^alpha' with
  K the dressed momentum, giving (K.eps) or K^beta on the 4g side and Kslash on the top line.
  Scalars (eps1.eps2), (K.eps) are written as anticommutators 1/2 {a-slash, b-slash} in front of the string.
Loop lines: dressed gluon k (power 1+eps), loop top r_t + k (mass m), bare gluon k + r_g (mass 0).
i-factors: ttg vertices i, ttH -i, top propagators -i, bare gluon +i (with denominator -(k+r_g)^2), 4g vertex -i."""
import numpy as np
import ggcore as gc
import kin
from dirac import Expr, MASS
import routes_describe as rd
import strings as st

GL = 1


def parse(r):
    """returns dict(items, sigma, rg) ; items from ubar(p3): ('Gd',), ('Gb',), ('T', rcoef), ('t', qcoef), ('H',)."""
    seq, ext, E = st.walk(r)
    ferm = [f for f in r['fermions'] if f['pdg'] == 6][0]
    fedges = set(e for e in ferm['edges'] if e >= 5)
    vk = {int(k): rd.KIND[v] for k, v in r['vertices'].items()}
    v4 = [v for v, k in vk.items() if k == 'gggg']
    assert len(v4) == 1 and ext['g1'] == v4[0] and ext['g2'] == v4[0], r['name']
    raw = []
    for v, e, c in seq:
        kind, att = st.attachments(r, v, E, ext, fedges)
        if kind == 'ttH':
            raw.append(('H',))
        else:
            assert kind == 'ttg' and len(att) == 1 and att[0][0] == 'edge', (r['name'], att)
            g = E[att[0][1]]
            other = g['target'] if g['source'] == v else g['source']
            s = 1 if g['target'] == v else -1
            mom_in = np.array(g['coeff']) * s
            if vk[other] == 'gggg':
                raw.append(('Gb', mom_in))
            else:
                assert vk[other] == 'qqg', r['name']
                raw.append(('Gd', mom_in))
        if e is not None:
            raw.append(('P', e, c))
    gd = [x for x in raw if x[0] == 'Gd'][0]
    gb = [x for x in raw if x[0] == 'Gb'][0]
    K = gd[1]                                    # dressed momentum into the line
    Q = np.array([0, 0, 1, 1, 0, 0])
    assert np.array_equal(gd[1] + gb[1], Q), r['name']
    # loop top: c = r + sigma*K... choose k so that top = r + k
    loop_tops = [x for x in raw if x[0] == 'P' and st.is_loop(x[2])]
    assert len(loop_tops) == 1
    c = loop_tops[0][2]
    if st.is_loop(c - K) is False:
        sigma = 1
    elif st.is_loop(c + K) is False:
        sigma = -1
    else:
        raise ValueError(r['name'])
    k = sigma * K
    # the top between the two gluon vertices carries r + k; bare gluon momentum into line = Q - K = Q - sigma k
    # denominator -(Q - sigma k)^2 = -(k - sigma Q)^2  -> r_g = -sigma Q
    items = []
    for x in raw:
        if x[0] == 'P':
            cc = x[2]
            if st.is_loop(cc):
                items.append(('T', tuple(int(z) for z in cc - k)))
            else:
                items.append(('t', tuple(int(z) for z in cc)))
        else:
            items.append((x[0],))
    rg = tuple(int(z) for z in (-sigma * Q))
    return dict(items=items, sigma=sigma, rg=rg, name=r['name'], id=r['id'], weight=r['weight'])


def colour_terms(items):
    """three colour tensors C_t[a1,a2,i,j] (with T_F of the bubble), line order of Gd/Gb along the string."""
    T = kin.TG; f = kin.FABC
    order = [x[0] for x in items if x[0] in ('Gd', 'Gb')]
    out = []
    for t in range(3):
        C = np.zeros((8, 8, 3, 3), complex)
        for a1 in range(8):
            for a2 in range(8):
                acc = np.zeros((3, 3), complex)
                for x in range(8):
                    for y in range(8):
                        if t == 0:
                            cf = sum(f[a1, a2, e] * f[x, y, e] for e in range(8))
                        elif t == 1:
                            cf = sum(f[a1, x, e] * f[a2, y, e] for e in range(8))
                        else:
                            cf = sum(f[a1, y, e] * f[a2, x, e] for e in range(8))
                        if cf == 0:
                            continue
                        M = np.eye(3, dtype=complex)
                        for o in order:
                            M = M @ (T[x] if o == 'Gd' else T[y])
                        acc += cf * M
                C[a1, a2] = gc.TF * acc
        out.append(C)
    return out


def lorentz(items, struct, kind):
    """numerator Expr for structure S1/S2/S3 and dressed part 'metric' or 'long'."""
    E = Expr.tok
    Ks = E('L') - E('P')
    if kind == 'metric':
        dres = {'S1': E('e1'), 'S2': E('e2'), 'S3': E(GL)}[struct]
        bare = {'S1': E('e2'), 'S2': E('e1'), 'S3': E(GL)}[struct]
        pre = Expr.scalar() if struct != 'S3' else (E('e1') * E('e2') + E('e2') * E('e1')).scale({(0, 0): 1})
        half = struct == 'S3'
    else:
        dres = Ks
        bare = {'S1': E('e2'), 'S2': E('e1'), 'S3': Ks}[struct]
        if struct == 'S1':
            pre = Ks * E('e1') + E('e1') * Ks; half = True
        elif struct == 'S2':
            pre = Ks * E('e2') + E('e2') * Ks; half = True
        else:
            pre = E('e1') * E('e2') + E('e2') * E('e1'); half = True
    e = pre
    for x in items:
        t = x[0]
        if t == 'Gd':
            f = dres
        elif t == 'Gb':
            f = bare
        elif t == 'T':
            f = E(gc.vname(x[1])) + Expr.scalar(MASS) + E('L') - E('P')
        elif t == 't':
            f = E(gc.vname(x[1])) + Expr.scalar(MASS)
        elif t == 'H':
            continue
        else:
            raise ValueError(t)
        e = e * f
    return e, (0.5 if half else 1.0)


class FourGluonEval:
    """helicity/colour-summed tables for the three 4g colour-Lorentz terms combined."""
    TERMS = [(0, {'S1': 1, 'S2': -1}), (1, {'S3': 1, 'S2': -1}), (2, {'S3': 1, 'S1': -1})]

    def __init__(self, g, clos):
        self.gr = g
        self.items = g['items']
        self.clos = clos
        P = clos.P
        self.m = clos.m
        self.Cs = colour_terms(self.items)
        self.ws = [clos.weights(C) for C in self.Cs]
        # i-factors: 2 ttg vertices, ttH, tops, bare gluon, 4g vertex
        f = 1 + 0j
        for x in self.items:
            if x[0] in ('Gd', 'Gb'):
                f *= 1j
            elif x[0] == 'H':
                f *= -1j
            elif x[0] in ('T', 't'):
                f *= -1j
        f *= 1j       # bare gluon propagator, denominator -(k + r_g)^2
        f *= -1j      # four-gluon vertex
        self.ifac = f
        self.tree = gc.tree_factor([x for x in self.items if x[0] in ('t',)], P, self.m)
        tops = [x for x in self.items if x[0] == 'T']
        assert len(tops) == 1
        self.lines = [gc.vname(tops[0][1]), 'rg']
        self.rvecs = [gc.vvec(tops[0][1], P), gc.vvec(g['rg'], P)]
        self.masses = [self.m, 0.0]
        self.base_vecs = {gc.vname(x[1]): gc.vvec(x[1], P) for x in self.items if x[0] in ('T', 't')}
        self.base_vecs['rg'] = gc.vvec(g['rg'], P)
        assert g['weight'] == 'InternalFermionLoopSign(-1)*ExternalFermionOrderingSign(1)/AutG(1)'

    def table(self, kind):
        from dirac import reduce_loop
        reds = {}
        for S in ('S1', 'S2', 'S3'):
            e, h = lorentz(self.items, S, kind)
            reds[S] = (reduce_loop(e), h)
        tabs = []
        for H, *ws in zip(self.clos.hel, *self.ws):
            vecs = dict(self.base_vecs)
            vecs['e1'] = H['st']['e1']; vecs['e2'] = H['st']['e2']
            R0 = np.outer(H['st']['v'], H['st']['ubar'])
            for (ti, comb), w in zip(self.TERMS, ws):
                if w == 0:
                    continue
                for S, sgn in comb.items():
                    red, h = reds[S]
                    tabs.append(gc.evaluate(red, vecs, self.lines, ('S', sgn * h * w * R0), self.m))
        return gc.merge(tabs)

    def pref(self, eps_list):
        return np.array([2 * 1j * gc.integ.cG(e) / (16 * np.pi ** 2) ** 2 for e in eps_list]) * self.ifac * self.tree
