"""Engine 2: second evaluation of the one-loop host with a dressed massless line, for two- and three-point hosts
(Abelian, three-gluon and four-gluon hosts).  Shares no code with engine/ (engine B).

Method (different from engine B's global contour deformation in Feynman-parameter space):
  * own reader of the native routes -> ordered top-line items (e1, e2, H, A, L/R dressed ends, D/U for gluon hosts);
    the loop propagators derived from the items are checked against the study's host-leg strings;
  * numerator: symbolic tokens (slashed vectors, loop momentum l, D-dimensional indices, dot products);
    l^{2j} -> (-1/2)^j sum over pairings of g;  D-dimensional index pairs reduced with
    gamma^mu X a gamma_mu = 2 a X - (gamma^mu X gamma_mu) a,  gamma^mu gamma_mu = D;
    final 4-dimensional strings evaluated as chiral-representation matrices between helicity spinors;
  * denominators: 1/((-k^2)^nu A1 A2) with A_i = m_i^2 - (k+q_i)^2; y joins A1, A2; x the dressed line;
    shift k = l - t P_y (t = 1-x, P_y = y q1 + (1-y) q2); Delta = t (Q1(y) + t P_y^2);
    t-integral in closed form:  Q1^C B(n+b+C, nu) 2F1(-C, n+b+C; n+b+C+nu; -P_y^2/Q1), with the -i0 carried by
    Q1 -> Q1 - i0 and the 2F1 argument displaced by sign(Q1) i0;  y-integral by tanh-sinh (mpmath) split at
    the zeros of Q1 and of Q1 + P_y^2;
  * Laurent coefficients from a Cauchy circle in eps.
Normalisation: 2 sum_{hel,col} B^* M per light flavour, raw measure, mu^2 = 1 GeV^2 (as engine B and the public files)."""
import gzip
import itertools
import json
import os
import sys
import time
import resource
import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import se_closed as K  # noqa: E402  (engine-2 kinematics, spinors, Borns, colour generators)

REPO = K.REPO
FIX = {'gg': 'benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz',
       'qq': 'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz'}
LEGS = ('p1', 'p2', 'pt', 'ptb', 'pH')
PI16 = 16 * np.pi ** 2


# =============================================================== routes -> items
NL0_QQ = 'checks/native-campaign/grouped-family-scoping-8ec70e2d/inputs/qqbar-full-inventory-nl1active.json'


def read_routes(ch, source='partners'):
    if source == 'qq-full':
        d = json.load(open(os.path.join(REPO, NL0_QQ)))
    else:
        d = json.load(gzip.open(os.path.join(REPO, FIX[ch])))
    return {r['name']: r for r in d['routes']}


WEIGHT_OF_BUBBLE = {'quark': 'InternalFermionLoopSign(-1)', 'ghost': 'InternalFermionLoopSign(-1)', 'gluon': 'AutG(2)'}


def items_of(route, ch):
    """ordered top-line items from the pt end; type in {'abelian','3g','4g'}"""
    edges = {e['edge']: e for e in route['edges']}
    extv = dict(zip(LEGS, route['external_vertices']))
    adj = {}
    for e in route['edges']:
        adj.setdefault(e['source'], set()).add(e['edge'])
        adj.setdefault(e['target'], set()).add(e['edge'])
    vk = route['vertices']
    topf = next(f for f in route['fermions'] if f['pdg'] == 6)
    tops = set(x for x in topf['edges'] if x in edges)
    # bubble = the edges carrying the second loop momentum; cross-checked against the closed fermion/ghost loop
    bube = sorted(x for x, e in edges.items() if e['coeff'][1] != 0)
    assert len(bube) == 2, (route['name'], bube)
    loopf = [f for f in route['fermions'] if f['pdg'] != 6 and not f['external']]
    ghosts = route.get('ghosts', [])
    if loopf:
        assert len(loopf) == 1 and sorted(x for x in loopf[0]['edges'] if x in edges) == bube
        bubble = 'quark'
    elif ghosts:
        assert len(ghosts) == 1 and sorted(ghosts[0]['edges']) == bube
        bubble = 'ghost'
    else:
        assert all(edges[x]['pdg'] == 21 for x in bube)
        bubble = 'gluon'
    bubv = set()
    for x in bube:
        bubv |= {edges[x]['source'], edges[x]['target']}
    beamv = extv['p1'] if extv['p1'] == extv['p2'] else None
    if ch == 'qq':
        assert beamv is not None
    # walk
    path = [extv['pt']]
    seen_e = set()
    while path[-1] != extv['ptb']:
        nxt = [x for x in adj[path[-1]] if x in tops and x not in seen_e]
        assert len(nxt) == 1
        x = nxt[0]
        seen_e.add(x)
        e = edges[x]
        path.append(e['target'] if e['source'] == path[-1] else e['source'])
    items = []
    kind = 'abelian'
    for v in path:
        att = [n for n in ('p1', 'p2', 'pH') if extv[n] == v]
        for x in adj[v]:
            if x in tops:
                continue
            e = edges[x]
            assert e['pdg'] == 21 and x not in bube, e
            u = e['target'] if e['source'] == v else e['source']
            if u in bubv:
                att.append('B')
            elif vk[str(u)] == 'V_37':
                att.append('U')
                kind = '4g'
            elif u == beamv:
                att.append('A')
            else:
                att.append('U')
                kind = '4g' if (vk[str(u)] == 'V_37') else '3g'
        assert len(att) == 1, (route['name'], v, att)
        items.append({'p1': 'e1', 'p2': 'e2', 'pH': 'H'}.get(att[0], att[0]))
    nb = items.count('B')
    if kind == 'abelian':
        assert nb == 2
        i0 = items.index('B')
        items[i0] = 'L'
        items[items.index('B')] = 'R'
    else:
        assert nb == 1 and items.count('U') == 1
        items[items.index('B')] = 'D'
    return items, kind, bubble


# =============================================================== kinematics of the graph
def momenta(ev):
    P = {'p1': ev.p1, 'p2': ev.p2, 'pt': ev.pt, 'ptb': ev.ptb, 'pH': ev.pH}
    P['Ps'] = ev.p1 + ev.p2
    return P


def segments(items, ev):
    """momentum of the top line between item i and i+1 as (a_k, c): a k + c; k = dressed momentum"""
    P = momenta(ev)
    inc = {'e1': (0, P['p1']), 'e2': (0, P['p2']), 'H': (0, -P['pH']), 'A': (0, P['Ps']),
           'R': (-1, 0 * P['p1']), 'L': (1, 0 * P['p1']), 'D': (-1, 0 * P['p1']), 'U': (1, P['Ps'])}
    a, c = 0, -P['ptb']
    seg = [None] * (len(items) - 1)
    for i in range(len(items) - 1, -1, -1):
        da, dc = inc[items[i]]
        a, c = a + da, c + dc
        if i > 0:
            seg[i - 1] = (a, c.copy())
    assert a == 0 and np.allclose(c, P['pt'], atol=1e-8)
    return seg


SYM = {'p1': (1, 0, 0, 0), 'p2': (0, 1, 0, 0), 'pt': (0, 0, 1, 0), 'ptb': (0, 0, 0, 1), 'pH': (1, 1, -1, -1)}


def seg_symbolic(items):
    """integer coefficients of the constant part of each segment over (p1, p2, pt, ptb), pH eliminated by
    momentum conservation (pH = p1 + p2 - pt - ptb)"""
    s = lambda n: np.array(SYM[n])
    inc = {'e1': s('p1'), 'e2': s('p2'), 'H': -s('pH'), 'A': s('p1') + s('p2'), 'R': 0 * s('p1'), 'L': 0 * s('p1'),
           'D': 0 * s('p1'), 'U': s('p1') + s('p2')}
    c = -s('ptb')
    seg = [None] * (len(items) - 1)
    for i in range(len(items) - 1, -1, -1):
        c = c + inc[items[i]]
        if i > 0:
            seg[i - 1] = c.copy()
    assert tuple(c) == SYM['pt']
    return seg


def on_shell(c, massive):
    """momentum identity: c equals +-pt or +-ptb (top) or +-p1, +-p2 (massless)"""
    names = ('pt', 'ptb') if massive else ('p1', 'p2')
    return any(tuple(c) == tuple(sg * np.array(SYM[n])) for n in names for sg in (1, -1))


def loop_props(items, kind, ev):
    """[(q, m2, power, onshell)] in the form m^2 - (k+q)^2, dressed first; onshell from the momentum identity"""
    seg = segments(items, ev)
    sym = seg_symbolic(items)
    out = [(np.zeros(4), 0.0, 'nu', None)]
    for (a, c), cs in zip(seg, sym):
        if a != 0:
            out.append((a * c, ev.m ** 2, 1, on_shell(cs, True)))
    if kind != 'abelian':
        out.append((momenta(ev)['Ps'], 0.0, 1, on_shell(SYM_PS, False)))
    return out


SYM_PS = np.array(SYM['p1']) + np.array(SYM['p2'])


def parse_host(host, ev):
    P = momenta(ev)
    out = []
    for tok in host.split():
        mom, rest = tok.split('[')
        mass, pw = rest.split(']')
        v = np.zeros(4)
        s = mom[1:]
        assert mom[0] == 'k'
        for term in s.replace('-', ' -').replace('+', ' +').split():
            v = v + (1 if term[0] == '+' else -1) * P[term[1:]]
        out.append((v, 0.0 if mass == '0' else ev.m ** 2, 'nu' if 'eps' in pw else 1, None))
    return out


def same_host(a, b):
    def norm(h):
        qd = [q for (q, m2, p, o) in h if p == 'nu']
        assert len(qd) == 1
        return [(q - qd[0], m2, p) for (q, m2, p, o) in h]
    a, b = norm(a), norm(b)
    for s in (1, -1):
        rest = list(b)
        ok = True
        for (q, m2, p) in a:
            hit = [i for i, (q2, mm, pp) in enumerate(rest)
                   if pp == p and abs(mm - m2) < 1e-6 and np.allclose(s * q, q2, atol=1e-7)]
            if not hit:
                ok = False
                break
            rest.pop(hit[0])
        if ok and not rest:
            return True
    return False


# =============================================================== token algebra
class Lin:
    """linear combination of vector tokens: list of (ycoef dict{(ya): c}, tpow, token); token ('l',) or ('v',name)"""
    def __init__(self, terms):
        self.t = terms


def poly_mul(a, b):
    out = {}
    for (ya, da), x in a.items():
        for (yb, db), y in b.items():
            k = (ya + yb, da + db)
            out[k] = out.get(k, 0) + x * y
    return out


ONE = {(0, 0): 1.0 + 0j}


def P_y_lin(sign=1.0):
    """t * P_y with P_y = y q1 + (1-y) q2 ; returns Lin of -sign t P_y pieces (used in K = l - t P_y)"""
    return [({(1, 0): -sign}, 1, ('v', 'q1')), ({(0, 0): -sign, (1, 0): sign}, 1, ('v', 'q2'))]


def K_lin(a=1.0):
    """a * (l - t P_y)"""
    return Lin([({(0, 0): a}, 0, ('l',))] + [({k: a * v for k, v in c.items()}, b, tok) for c, b, tok in P_y_lin()])


def V_lin(name, a=1.0):
    return Lin([({(0, 0): a}, 0, ('v', name))])


def add_lin(*ls):
    return Lin([t for l in ls for t in l.t])


class Factor:
    """alternatives for one slot: list of (coef dict, tpow, string tokens tuple, dots tuple)"""
    def __init__(self, alts):
        self.alts = alts


def F_slash(lin, mass=None):
    alts = [(c, b, (tok,), ()) for c, b, tok in lin.t]
    if mass is not None:
        alts.append(({(0, 0): mass}, 0, (), ()))
    return Factor(alts)


def F_gamma(idx):
    return Factor([(ONE, 0, (('i', idx),), ())])


def F_const(c):
    return Factor([({(0, 0): c}, 0, (), ())])


def F_dot(l1, l2):
    alts = []
    for c1, b1, t1 in l1.t:
        for c2, b2, t2 in l2.t:
            alts.append((poly_mul(c1, c2), b1 + b2, (), ((t1, t2),)))
    return Factor(alts)


def expand(factors):
    """product of factors -> dict key (tpow, toks, dots) -> coef dict"""
    acc = {(0, (), ()): ONE}
    for f in factors:
        new = {}
        for (b, toks, dots), c in acc.items():
            for c2, b2, t2, d2 in f.alts:
                k = (b + b2, toks + t2, dots + d2)
                pc = poly_mul(c, c2)
                if k in new:
                    for kk, vv in pc.items():
                        new[k][kk] = new[k].get(kk, 0) + vv
                else:
                    new[k] = pc
        acc = new
    return acc


def matchings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i + 1:]
        for m in matchings(rest):
            yield [(a, lst[i])] + m


_fresh = itertools.count()


def pair_l(toks, dots):
    """yield (j, toks, dots) with all l's replaced by paired fresh indices"""
    pos = [('s', i) for i, t in enumerate(toks) if t == ('l',)]
    for di, (x, y) in enumerate(dots):
        if x == ('l',):
            pos.append(('d', di, 0))
        if y == ('l',):
            pos.append(('d', di, 1))
    if len(pos) % 2:
        return
    j = len(pos) // 2
    for m in matchings(pos):
        T = list(toks)
        Dd = [list(d) for d in dots]
        for (p, q) in m:
            n = ('i', 'L%d' % next(_fresh))
            for r in (p, q):
                if r[0] == 's':
                    T[r[1]] = n
                else:
                    Dd[r[1]][r[2]] = n
        yield j, tuple(T), tuple(tuple(d) for d in Dd)


def contract_dots(toks, dots):
    """remove indices from dot products; returns (Dpow, toks, dots) or raises"""
    toks = list(toks)
    dots = [list(d) for d in dots]
    dpow = 0
    changed = True
    while changed:
        changed = False
        for di, d in enumerate(dots):
            for side in (0, 1):
                x = d[side]
                if x[0] != 'i':
                    continue
                other = d[1 - side]
                if other == x:                         # g^mu_mu
                    dots.pop(di)
                    dpow += 1
                    changed = True
                    break
                # partner in string?
                hit = [i for i, t in enumerate(toks) if t == x]
                if hit:
                    toks[hit[0]] = other
                    dots.pop(di)
                    changed = True
                    break
                hit = [(dj, s) for dj, e in enumerate(dots) for s in (0, 1) if dj != di and e[s] == x]
                assert hit, ('dangling index', x)
                dj, s = hit[0]
                dots[dj][s] = other
                dots.pop(di)
                changed = True
                break
            if changed:
                break
    return dpow, tuple(toks), tuple(tuple(d) for d in dots)


_dirac_memo = {}


def dirac_reduce(toks):
    """toks with index pairs -> dict{toks without pairs: Dpoly dict{d: c}}"""
    if toks in _dirac_memo:
        return _dirac_memo[toks]
    first = {}
    best = None
    for i, t in enumerate(toks):
        if t[0] == 'i':
            if t in first:
                span = i - first[t]
                if best is None or span < best[1] - best[0]:
                    best = (first[t], i)
            else:
                first[t] = i
    if best is None:
        res = {toks: {0: 1.0}}
    else:
        p, q = best
        pre, S, post = toks[:p], toks[p + 1:q], toks[q + 1:]
        res = {}

        def add(dct, mult, shift):
            for kk, poly in dct.items():
                tgt = res.setdefault(kk, {})
                for d, c in poly.items():
                    tgt[d + shift] = tgt.get(d + shift, 0) + mult * c
        if not S:
            add(dirac_reduce(pre + post), 1.0, 1)
        else:
            a = S[-1]
            Sp = S[:-1]
            add(dirac_reduce(pre + (a,) + Sp + post), 2.0, 0)
            add(dirac_reduce(pre + (toks[p],) + Sp + (toks[q],) + (a,) + post), -1.0, 0)
    _dirac_memo[toks] = res
    return res


def reduce_terms(expanded):
    """-> dict (j, b, toks, dots) -> coef dict{(ya, d)}"""
    out = {}
    for (b, toks, dots), c in expanded.items():
        for j, T, Dd in pair_l(toks, dots):
            dpow, T2, D2 = contract_dots(T, Dd)
            cj = {(ya, d + dpow): v * (-0.5) ** j for (ya, d), v in c.items()}
            # canonical rename of remaining string indices
            for Tr, dpoly in dirac_reduce(canon(T2)).items():
                key = (j, b, Tr, tuple(sorted(D2)))
                tgt = out.setdefault(key, {})
                for (ya, d), v in cj.items():
                    for dd, w in dpoly.items():
                        tgt[(ya, d + dd)] = tgt.get((ya, d + dd), 0) + v * w
    return out


def canon(toks):
    names = {}
    out = []
    for t in toks:
        if t[0] == 'i':
            if t not in names:
                names[t] = ('i', 'c%d' % len(names))
            out.append(names[t])
        else:
            out.append(t)
    return tuple(out)


# =============================================================== graph numerator construction
def build(items, kind, ev, part):
    """returns list of pieces: (colour_key, prefix_info, loop factor list, const) ; and vector-name map builder"""
    seg = segments(items, ev)
    loopi = [i for i, it in enumerate(items) if it in ('L', 'R', 'D', 'U')]
    i0, i1 = min(loopi), max(loopi)
    props = loop_props(items, kind, ev)[1:]
    # the two non-dressed loop propagators: q1, q2 (order as in props); top segments inside the loop
    qs = [p[0] for p in props]
    if len(qs) == 1:
        qs = [qs[0], qs[0]]
    vec = {'q1': qs[0], 'q2': qs[1]}
    factors = []
    const = (1j / PI16) * (1j / PI16)      # loop measure, dressed propagator (T_F in colour, G c(D) at the end)
    idx = 'a'
    for i in range(i0, i1 + 1):
        it = items[i]
        if it in ('L', 'R'):
            const *= 1j
            factors.append(F_gamma(idx) if part == 'metric' else F_slash(K_lin()))
        elif it == 'D':
            const *= 1j
            factors.append(('D',))
        elif it == 'U':
            const *= 1j
            factors.append(('U',))
        elif it == 'H':
            const *= -1j
        elif it in ('e1', 'e2'):
            const *= 1j
            factors.append(F_slash(V_lin('eps' + it[1])))
        elif it == 'A':
            if ev.ch == 'gg':
                const *= 1j * (-1j / ev.s)
            else:
                const *= 1j * (-1j / ev.s) * 1j
            factors.append(F_slash(V_lin('JA')))
        if i < i1:
            a, c = seg[i]
            assert a != 0
            name = 'c%d' % i
            vec[name] = c
            const *= -1j                      # i(p+m)/(p^2-m^2) = -i (p+m)/A
            factors.append(F_slash(add_lin(K_lin(a), V_lin(name)), mass=ev.m))
    pieces = []
    if kind == 'abelian':
        pieces.append(('ab', factors, const))
        return pieces, vec, (i0, i1)
    const *= 1j                               # U gluon propagator -i g/p^2 = i g / A_u
    Dpos = [n for n, f in enumerate(factors) if f == ('D',)][0]
    Upos = [n for n, f in enumerate(factors) if f == ('U',)][0]
    Ps = V_lin('Ps')
    Kk = K_lin()

    def put(fd, fu, extra=()):
        fl = list(factors)
        fl[Dpos] = fd
        fl[Upos] = fu
        return fl + list(extra)
    if kind == '3g':
        # f^{c_d c_u c_s} V_{al be si}(k, -(k+Ps), Ps) J^si, J = s-channel current (incl. propagator)
        if ev.ch == 'gg':
            cj = -1j / ev.s
        else:
            cj = 1j * (-1j / ev.s)
        J = V_lin('J')
        if part == 'metric':
            terms = [put(F_gamma('al'), F_gamma('al'), [F_dot(add_lin(K_lin(2.0), Ps), J)]),
                     put(F_slash(add_lin(K_lin(-1.0), V_lin('Ps', -2.0))), F_slash(J)),
                     put(F_slash(J), F_slash(add_lin(Ps, K_lin(-1.0))))]
        else:
            terms = [put(F_slash(Kk), F_slash(Kk), [F_dot(add_lin(K_lin(2.0), Ps), J)]),
                     put(F_slash(Kk), F_slash(J), [F_dot(add_lin(K_lin(-1.0), V_lin('Ps', -2.0)), Kk)]),
                     put(F_slash(Kk), F_slash(add_lin(Ps, K_lin(-1.0))), [F_dot(J, Kk)])]
        for t in terms:
            pieces.append(('3g', t, const * cj))
        return pieces, vec, (i0, i1)
    # 4g: -i [ T1 f^{dce}f^{abe}(e1_al e2_be - e2_al e1_be) + T2 f^{d a e} f^{u b e}(g_al be e1.e2 - e2_al e1_be)
    #          + T3 f^{d b e} f^{u a e}(g_al be e1.e2 - e1_al e2_be) ]
    c4 = const * (-1j)
    e1, e2 = V_lin('eps1'), V_lin('eps2')
    if part == 'metric':
        A12 = put(F_slash(e1), F_slash(e2))
        A21 = put(F_slash(e2), F_slash(e1))
        Ag = put(F_gamma('al'), F_gamma('al'), [F_dot(e1, e2)])
    else:
        A12 = put(F_slash(Kk), F_slash(e2), [F_dot(Kk, e1)])
        A21 = put(F_slash(Kk), F_slash(e1), [F_dot(Kk, e2)])
        Ag = put(F_slash(Kk), F_slash(Kk), [F_dot(e1, e2)])
    pieces += [('4g1', A12, c4), ('4g1', A21, -c4), ('4g2', Ag, c4), ('4g2', A21, -c4),
               ('4g3', Ag, c4), ('4g3', A12, -c4)]
    return pieces, vec, (i0, i1)


# =============================================================== colour
# bubble insertions (engine/bubbles.py derivation; Feynman gauge, symmetry factor 1/2 of the gluon loop and the
# closed-loop sign of the ghost and quark loops included): colour scalar times delta^{ab}, coefficient of
# g/(-k^2)^(1+eps) and of k k/(-k^2)^(2+eps) in units of i G(eps)/(16 pi^2)
BUBBLE = {'quark': (0.5, lambda D: -2 * (D - 2) / (D - 1), lambda D: -2 * (D - 2) / (D - 1)),
          'gluon': (3.0, lambda D: (6 * D - 5) / (4 * (D - 1)), lambda D: (7 * D - 6) / (4 * (D - 1))),
          'ghost': (-3.0, lambda D: -1 / (4 * (D - 1)), lambda D: (D - 2) / (4 * (D - 1)))}


def colour(items, kind, key, ch, bubble='quark'):
    """colour tensor of the graph piece (colour scalar of the bubble included): gg [a,b,i,j], qq [k,l,i,j]"""
    T, F = K.T, K.F
    TF = BUBBLE[bubble][0]
    # top chain as einsum
    subs, ops = [], []
    letters = iter('mnopqrvwxyz')
    row = 'i'
    gl = {'e1': 'a', 'e2': 'b', 'L': 'c', 'R': 'c', 'D': 'd', 'U': 'u', 'A': 'g'}
    for n, it in enumerate(items):
        if it == 'H':
            continue
        col = next(letters)
        subs.append(gl[it] + row + col)
        ops.append(T)
        row = col
    # close: last col -> 'j'
    subs[-1] = subs[-1][:-1] + 'j'
    if ch == 'gg':
        out = 'abij'
    else:
        out = 'klij'
    if 'A' in items:
        if ch == 'gg':
            subs.append('abg'); ops.append(F)
        else:
            subs.append('gkl'); ops.append(T)
    if kind == '3g':
        subs.append('dus'); ops.append(F)
        if ch == 'gg':
            subs.append('abs'); ops.append(F)
        else:
            subs.append('skl'); ops.append(T)
    elif kind == '4g':
        if key == '4g1':
            subs += ['due', 'abe']
        elif key == '4g2':
            subs += ['dae', 'ube']
        else:
            subs += ['dbe', 'uae']
        ops += [F, F]
    expr = ','.join(subs) + '->' + out
    return TF * np.einsum(expr, *ops)


# =============================================================== x and y integrals
def tanh_sinh_mp(a, b, N, hmax):
    """nodes/weights on [a,b] (mp), with distances to both ends exact"""
    h = mp.mpf(hmax) / N
    out = []
    for kk in range(-N, N + 1):
        tau = kk * h
        s = mp.pi / 2 * mp.sinh(tau)
        u = 1 / (1 + mp.exp(2 * s))           # (1 - tanh s)/2 : distance fraction from a ... u -> 0 at tau -> inf
        if u < mp.mpf(10) ** (-(mp.mp.dps - 4)) or 1 - u < mp.mpf(10) ** (-(mp.mp.dps - 4)):
            continue                          # node would round onto an end point; its weight is below 1e-(dps-4)
        x = a + (b - a) * (1 - u)
        w = (b - a) * h * mp.pi / 2 * mp.cosh(tau) / (2 * mp.cosh(s) ** 2)
        out.append((x, w))
    return out


class Host:
    def __init__(self, items, kind, ev, part):
        self.items, self.kind, self.ev, self.part = items, kind, ev, part
        props = loop_props(items, kind, ev)[1:]
        self.n = len(props)
        assert self.n in (1, 2)
        self.q = [p[0] for p in props]
        self.m2 = [p[1] for p in props]
        self.os = [p[3] for p in props]
        if self.n == 1:
            self.q.append(self.q[0]); self.m2.append(self.m2[0]); self.os.append(self.os[0])
        self.nu0 = 1 if part == 'metric' else 2
        d = K.dot
        q1, q2 = self.q
        self.q11, self.q12, self.q22 = d(q1, q1), d(q1, q2), d(q2, q2)
        # m_i^2 - q_i^2 is set to exactly zero only where the momentum identity says the line is an external
        # on-shell momentum (no tolerance rule); the numerical residual there is recorded
        self.a1 = 0.0 if self.os[0] else self.m2[0] - self.q11
        self.a2 = 0.0 if self.os[1] else self.m2[1] - self.q22
        sc = max(abs(self.q11), abs(self.q22), ev.m ** 2)
        self.onshell_residual = max([abs(self.m2[i] - (self.q11, self.q22)[i]) / sc for i in (0, 1) if self.os[i]],
                                    default=0.0)
        for i in (0, 1):
            if not self.os[i]:
                assert abs(self.m2[i] - (self.q11, self.q22)[i]) > 1e-6 * sc, 'off-shell line numerically on shell'

    def Q1P(self, y):
        y = mp.mpf(y)
        Q1 = y * self.a1 + (1 - y) * self.a2
        P2 = y * y * self.q11 + 2 * y * (1 - y) * self.q12 + (1 - y) ** 2 * self.q22
        return Q1, P2

    def ysplits(self):
        if self.n == 1:
            return []
        pts = set()
        a, c = self.a1, self.a2
        if (a - c) != 0:
            y0 = c / (c - a)
            if 1e-12 < y0 < 1 - 1e-12:
                pts.add(float(y0))
        # M^2(y) = y m1 + (1-y) m2 - y(1-y) s12 = 0
        s12 = self.q11 - 2 * self.q12 + self.q22
        A = s12
        B = self.m2[0] - self.m2[1] - s12
        C = self.m2[1]
        if abs(A) > 0:
            disc = B * B - 4 * A * C
            if disc >= 0:
                for r in ((-B + np.sqrt(disc)) / (2 * A), (-B - np.sqrt(disc)) / (2 * A)):
                    if 1e-12 < r < 1 - 1e-12:
                        pts.add(float(r))
        return sorted(pts)

    def nodes(self, N, hmax):
        if self.n == 1:
            return [(mp.mpf(1), mp.mpf(1))]
        cuts = [0.0] + self.ysplits() + [1.0]
        out = []
        for a, b in zip(cuts[:-1], cuts[1:]):
            out += tanh_sinh_mp(mp.mpf(a), mp.mpf(b), N, hmax)
        return out

    def F(self, e, j, b, Q1, P2):
        n = self.n
        nu = self.nu0 + getattr(self, 'eps_nu', 1) * e
        D = 4 - 2 * e
        N = nu + n
        C = D / 2 + j - N
        bp = n + b + C
        sgn = 1 if Q1 > 0 else -1
        eta = mp.mpf(10) ** (-(mp.mp.dps - 3))
        Q1c = mp.mpc(Q1, -eta * abs(Q1))
        w = -P2 / Q1
        wc = mp.mpc(w, sgn * eta * (abs(w) + 1))
        pref = mp.gamma(N - j - D / 2) / mp.gamma(nu)
        return pref * mp.power(Q1c, C) * mp.beta(bp, nu) * mp.hyp2f1(-C, bp, bp + nu, wc)


# =============================================================== assembly
class Graph:
    def __init__(self, name, ch, route, ev, host_string=None):
        self.name, self.ch, self.ev = name, ch, ev
        self.items, self.kind, self.bubble = items_of(route, ch)
        if host_string is not None:
            mine = loop_props(self.items, self.kind, ev)
            theirs = parse_host(host_string, ev)
            self.host_ok = same_host(mine, theirs)
        else:
            self.host_ok = None

    def helicities(self):
        ev = self.ev
        out = []
        for hel in itertools.product(range(2), repeat=4):
            V = {}
            if ev.ch == 'gg':
                e1, e2 = ev.pols[hel[0]], ev.pols[hel[1]]
                V['eps1'], V['eps2'] = e1, e2
                k1, k2, k3 = ev.p1, ev.p2, -(ev.p1 + ev.p2)
                Vr = K.dot(e1, e2) * (k1 - k2) + K.dot(e1, k2 - k3) * e2 + K.dot(e2, k3 - k1) * e1
                V['JA'] = Vr
                V['J'] = Vr
            else:
                L = np.array([K.ubar_v(ev.vl[hel[1]]) @ K.GAM[m] @ ev.ul[hel[0]] for m in range(4)])
                V['JA'] = L
                V['J'] = L
            V['Ps'] = ev.p1 + ev.p2
            out.append((hel, V))
        return out

    def outer(self, i0, i1, V):
        """prefix (pt side, items < i0, incl. propagator to i0) and suffix matrices"""
        ev = self.ev
        seg = segments(self.items, ev)

        def vm(it):
            if it == 'H':
                return -1j * np.eye(4)
            if it in ('e1', 'e2'):
                return 1j * K.slash(V['eps' + it[1]])
            if it == 'A':
                f = 1j * (-1j / ev.s) if ev.ch == 'gg' else 1j * (-1j / ev.s) * 1j
                return f * K.slash(V['JA'])
            raise ValueError(it)
        L = np.eye(4, dtype=complex)
        for i in range(0, i0):
            a, c = seg[i]
            assert a == 0
            L = L @ vm(self.items[i]) @ ev.S(c)
        R = np.eye(4, dtype=complex)
        for i in range(len(self.items) - 1, i1, -1):
            a, c = seg[i - 1]
            assert a == 0
            R = ev.S(c) @ vm(self.items[i]) @ R
        return L, R

    def prepare(self, part):
        self.part = part
        pieces, vec, (i0, i1) = build(self.items, self.kind, self.ev, part)
        self.i0, self.i1 = i0, i1
        red = {}
        for key, fl, const in pieces:
            r = reduce_terms(expand(fl))
            tgt = red.setdefault(key, {})
            for k, c in r.items():
                t = tgt.setdefault(k, {})
                for kk, v in c.items():
                    t[kk] = t.get(kk, 0) + const * v
        self.red, self.vec = red, vec
        # numeric per helicity: coefficient arrays per (key, j, b): [hel, ya, d]
        hels = self.helicities()
        self.hels = hels
        ev = self.ev
        coef = {}
        H = []
        for h, (hel, V) in enumerate(hels):
            VV = dict(vec)
            VV.update(V)
            L, R = self.outer(i0, i1, V)
            H.append((VV, K.ubar(ev.us[hel[2]]) @ L, R @ ev.vs[hel[3]], {}))
        for key, terms in red.items():
            for (j, b, toks, dots), c in terms.items():
                arr = coef.setdefault((key, j, b), np.zeros((16, 6, 8), complex))
                cpoly = np.zeros((6, 8), complex)
                for (ya, d), v in c.items():
                    cpoly[ya, d] += v
                for h, (VV, uL, Rv, cache) in enumerate(H):
                    if toks not in cache:
                        M = np.eye(4, dtype=complex)
                        for t in toks:
                            M = M @ K.slash(VV[t[1]])
                        cache[toks] = uL @ M @ Rv
                    val = cache[toks]
                    for (x, y) in dots:
                        val = val * K.dot(VV[x[1]], VV[y[1]])
                    arr[h] += val * cpoly
        self.coef = coef

    def born_overlap(self):
        """per colour key: sum_born conj(C_b) . C_key  and Born amplitudes per helicity"""
        ev = self.ev
        borns = K.BORN_GG if ev.ch == 'gg' else K.BORN_QQ
        out = {}
        keys = sorted(set(k for (k, j, b) in self.coef))
        for key in keys:
            CG = colour(self.items, self.kind, key, ev.ch, self.bubble)
            amp = np.zeros(16, complex)
            for bb in borns:
                Cb = K.colour_tensor(bb, ev.ch)
                Ab = K.amplitudes(ev, bb)
                amp += np.sum(np.conj(Cb) * CG) * np.conj(Ab)
            out[key] = amp          # multiply with graph Lorentz amplitude per helicity and sum
        return out

    def value(self, e, nodes):
        """2 sum B^* M at complex eps (mp) for the prepared part"""
        D = 4 - 2 * e
        host = self.host
        jb = sorted(set((j, b) for (k, j, b) in self.coef))
        tot = 0
        Dpow = np.array([complex(D ** d) for d in range(8)])
        for (y, w) in nodes:
            Q1, P2 = host.Q1P(y)
            Fv = {(j, b): complex(host.F(e, j, b, Q1, P2)) for (j, b) in jb}
            ypow = np.array([float(y) ** a for a in range(6)])
            for (key, j, b), arr in self.coef.items():
                amp = np.einsum('had,a,d->h', arr, ypow, Dpow) * Fv[(j, b)] * complex(w)
                tot += np.sum(self.bov[key] * amp)
        if getattr(self, 'integer', False):
            # control: dressed line at integer power, no bubble factor G c(D) (one-loop graph, bubble colour kept)
            return 2 * tot
        cD = complex(BUBBLE[self.bubble][1 if self.part == 'metric' else 2](D))
        G = complex(mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e))
        return 2 * tot * cD * G


def laurent(f, lo=-3, hi=1, r=0.05, Kp=24):
    vals = [f(r * mp.expjpi(2 * mp.mpf(j) / Kp)) for j in range(Kp)]
    out = {}
    for n in range(lo, hi + 1):
        s = 0
        for j in range(Kp):
            s += vals[j] * complex(mp.expjpi(-2 * mp.mpf(j) * n / Kp))
        out[n] = s / Kp / r ** n
    return out


def run_graph(name, ch, evn, parts=('metric', 'long'), N=24, hmax=3.5, Kp=24, r=0.05, dps=30, source='partners',
              integer=False):
    mp.mp.dps = dps
    evs = K.load_events()
    P, mt = evs[evn]
    ev = K.Ev(P, mt, ch)
    routes = read_routes(ch, source)
    host_string = None
    try:
        G = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'inputs', 'wp2-graphs.json')))['graphs']
        hs = [g['host'] for g in G if g['channel'] == ch and name in (g['partner'], g['name'])]
        host_string = hs[0] if hs else None
    except FileNotFoundError:
        pass
    g = Graph(name, ch, routes[name], ev, host_string)
    # the bubble's symmetry factor / closed-loop sign is inside BUBBLE; the route weight must carry exactly it
    w = routes[name]['weight']
    assert WEIGHT_OF_BUBBLE[g.bubble] in w, (name, w)
    if g.bubble == 'gluon':
        assert 'InternalFermionLoopSign' not in w
    else:
        assert 'AutG(1)' in w
    rec = {'name': name, 'channel': ch, 'event': evn, 'items': g.items, 'kind': g.kind, 'bubble': g.bubble,
           'host_check': g.host_ok,
           'weight': routes[name]['weight'],
           'settings': {'N': N, 'hmax': hmax, 'K': Kp, 'r': r, 'dps': dps, 'integer_power_control': integer}}
    for part in parts:
        t0 = time.time(); c0 = time.process_time()
        g.prepare(part)
        g.host = Host(g.items, g.kind, ev, part)
        g.integer = integer
        if integer:
            g.host.eps_nu = 0
        g.bov = g.born_overlap()
        nodes = g.host.nodes(N, hmax)
        L = laurent(lambda e: g.value(e, nodes), Kp=Kp, r=r)
        rec[part] = {str(k): [v.real, v.imag] for k, v in L.items()}
        rec[part + '_cost'] = {'wall_s': time.time() - t0, 'cpu_s': time.process_time() - c0,
                               'n_nodes': len(nodes), 'ysplits': g.host.ysplits(),
                               'onshell_flags': g.host.os, 'onshell_residual': g.host.onshell_residual}
    rec['maxrss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    return rec


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('names')
    ap.add_argument('--ch', required=True)
    ap.add_argument('--ev', default='archived500')
    ap.add_argument('--N', type=int, default=24)
    ap.add_argument('--routes', default='partners')
    ap.add_argument('--integer', action='store_true')
    ap.add_argument('--hmax', type=float, default=3.5)
    ap.add_argument('--K', type=int, default=24)
    ap.add_argument('--r', type=float, default=0.05)
    ap.add_argument('--dps', type=int, default=30)
    ap.add_argument('--out', default=None)
    ap.add_argument('--tag', default='central')
    a = ap.parse_args()
    for nm in a.names.split(','):
        rec = run_graph(nm, a.ch, a.ev, N=a.N, hmax=a.hmax, Kp=a.K, r=a.r, dps=a.dps, source=a.routes,
                        integer=a.integer)
        rec['tag'] = a.tag
        if a.out:
            os.makedirs(a.out, exist_ok=True)
            json.dump(rec, open(os.path.join(a.out, '%s--%s--%s--%s.json' % (a.ev, a.ch, nm, a.tag)), 'w'), indent=1)
        print(nm, a.ev, rec['items'], rec['kind'], 'host', rec['host_check'],
              {p: rec[p + '_cost']['wall_s'] for p in ('metric', 'long')}, flush=True)
