"""Own general builder for one-loop graphs with a light-bubble-dressed gluon whose open light line AND open top line both
carry loop propagators (penta-bubbles D107-D110; also the released cross-line boxes D113-D122, used only as a builder
convention check).  Integrand for the released cross-line kernel (kernel/numer.py two-trace HV tables,
kernel/secdec.py sector decomposition); conventions as amp_tl.py (Part 1):

quark-gluon i gamma^mu, Yukawa -i, fermion i(pslash+m)/(p^2-m^2) = -i (pslash+m)/D, gluon -i g/k^2 = i g/D,
dressed gluon i b'(eps) [g/D^{1+eps} + k k/D^{2+eps}] (b' applied by the caller), D_i = -(k+q_i)^2 + m_i^2 - i0,
loop measure (i/16pi^2) d^Dk/(i pi^{D/2});  conj(Born constant) = -i/s;  quantity 2 sum_spins B^* M (colour stripped).
Light string read vbar(p2) ... u(p1) (closed with p1slash gamma^b p2slash), top string ubar(p3) ... v(p4) (closed with
(p4slash - m) Bbar_b (p3slash + m)); propagator momenta along the fermion flow (right to left).

part: 'metric' (dressed vertices gamma^nu ... gamma_nu across the traces, power 1+eps),
      'int'    (same numerator, power 1: the plain one-loop graph without the bubble; b' NOT applied),
      longitudinal: build_longW (own Ward reduction on both strings, power 2+eps).
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'kernel'))
import numer as N
from amp_tl import born_bar, bprime  # noqa: F401  (same Born and b' as Part 1)

I4 = np.eye(4, dtype=complex)
LIGHT = {1, 2, 3, 4, 5}


def parse(route, P, m):
    """-> dict with loop index, dressed gluon (aC, cC), undressed gluon (aA, cA), light/top item lists:
    ('V', tag) with tag in {'nu' (dressed), 'mu' (undressed), 'H'}; ('P', a, c, mass) fermion propagator."""
    p1, p2, p3, p4, pH = [np.array(x, float) for x in P]
    ext = [p1, p2, p3, p4]
    q, qb, t, tb, H = route['external_vertices']
    E = route['edges']
    Ed = {e['edge']: e for e in E}
    closed = [f for f in route['fermions'] if not f['external']][0]
    ce = set(closed['edges'])
    bubv = set()
    for x in ce:
        bubv |= {Ed[x]['source'], Ed[x]['target']}
    gl = [e for e in E if e['pdg'] == 21]
    dressed = [e for e in gl if e['source'] in bubv or e['target'] in bubv]
    und = [e for e in gl if e not in dressed]
    assert len(dressed) == 2 and len(und) == 1
    und = und[0]
    # pentagon loop index: the one carried by the dressed gluon copies
    cands = [i for i in (0, 1) if dressed[0]['coeff'][i] != 0]
    assert len(cands) == 1
    li = cands[0]
    for e in E:
        if e['edge'] not in ce:
            assert e['coeff'][1 - li] == 0, 'non-bubble edge depends on the bubble loop momentum'

    def mom(e, sign=1):
        c = e['coeff']
        return sign * c[li], sign * sum(c[2 + i] * ext[i] for i in range(4))
    aC, cC = mom(dressed[0])
    aA, cA = mom(und)
    assert aC in (1, -1) and aA in (1, -1)
    dverts = set()
    for e in dressed:
        for v in (e['source'], e['target']):
            if v not in bubv:
                dverts.add(v)
    assert len(dverts) == 2
    uverts = {und['source'], und['target']}
    adj = {}
    for e in E:
        for v in (e['source'], e['target']):
            adj.setdefault(v, []).append(e)

    def walk(start, end, pdgs):
        path, used = [start], []
        while path[-1] != end:
            v = path[-1]
            nx = [e for e in adj[v] if abs(e['pdg']) in pdgs and e['edge'] not in ce and e not in used]
            assert len(nx) == 1, (v, nx)
            used.append(nx[0])
            path.append(nx[0]['target'] if nx[0]['source'] == v else nx[0]['source'])
        return path, used

    def tags(v):
        out = []
        if v == H:
            out.append('H')
        if v in uverts:
            out.append('mu')
        if v in dverts:
            out.append('nu')
        return out

    def items_of(path, edges, mass):
        items = []
        for k, v in enumerate(path):
            for tg in tags(v):
                items.append(('V', tg))
            if k < len(edges):
                e = edges[k]
                sgn = 1 if e['pdg'] > 0 else -1
                src_of_flow = e['source'] if e['pdg'] > 0 else e['target']
                assert src_of_flow == path[k + 1], 'fermion flow orientation'
                a, c = mom(e, sgn)
                items.append(('P', a, c, mass))
        return items
    lpath, ledges = walk(qb, q, LIGHT)
    tpath, tedges = walk(t, tb, {6})
    light = items_of(lpath, ledges, 0.0)
    top = items_of(tpath, tedges, m)
    for its in (light, top):
        assert sum(1 for it in its if it == ('V', 'nu')) == 1 and sum(1 for it in its if it == ('V', 'mu')) == 1
    return dict(li=li, aC=aC, cC=cC, aA=aA, cA=cA, light=light, top=top, m=m,
                K=dict(p1=p1, p2=p2, p3=p3, p4=p4, pH=pH))


def _props(pr, nuC, removed=frozenset()):
    props = [dict(label='C_dressed', q=pr['aC'] * pr['cC'], m=0.0, nu=nuC),
             dict(label='A_gluon', q=pr['aA'] * pr['cA'], m=0.0, nu=(1, 0))]
    for sname in ('light', 'top'):
        for j, it in enumerate(pr[sname]):
            if it[0] == 'P' and it[1] and (sname, j) not in removed:
                props.append(dict(label='%s_%d' % ('B_light' if sname == 'light' else 'T_top', j), q=it[1] * it[2], m=it[3], nu=(1, 0)))
    return props


def _consts(pr, removed=frozenset(), long_vertices=False):
    c = 1.0 + 0j
    for sname in ('light', 'top'):
        for j, it in enumerate(pr[sname]):
            if it[0] == 'V':
                c *= (-1j if it[1] == 'H' else 1j)
            elif it[1]:
                c *= -1j                                  # loop fermion propagator -i(...)/D (kept even if removed:
            else:                                         #  the Ward factor replaces only numerator/denominator)
                c *= 1j / (N.mdot(it[2], it[2]) - it[3] ** 2)
    c *= 1j        # undressed gluon i g/D
    c *= 1j        # dressed gluon i b' [...]
    return c


def _closing(pr):
    K, m = pr['K'], pr['m']
    s1c = [N.M(N.slash(K['p1'])), N.Lab('b', N.GAM), N.M(N.slash(K['p2']))]
    s2c = [N.M(N.slash(K['p4']) - m * I4), N.Lab('b', born_bar(K, m)), N.M(N.slash(K['p3']) + m * I4)]
    return s1c, s2c


def _pref(pr, consts):
    K = pr['K']
    s = N.mdot(K['p1'] + K['p2'], K['p1'] + K['p2'])
    return 2 * (-1j / s) * consts * (1j / (16 * np.pi ** 2))


def build(route, P, m, part):
    pr = parse(route, P, m)
    nuC = {'metric': (1, 1), 'int': (1, 0)}[part]
    props = _props(pr, nuC)
    qs = [p['q'] for p in props]

    def slots(items):
        sl = []
        for it in items:
            if it[0] == 'V':
                sl.append(N.M(I4) if it[1] == 'H' else N.Idx(it[1]))
            else:
                _, a, c, mass = it
                sl.append(N.loopslot(a, c, qs, mass=mass) if a else N.M(N.slash(c) + mass * I4))
        return sl
    s1c, s2c = _closing(pr)
    return dict(props=props, s1=slots(pr['light']) + s1c, s2=slots(pr['top']) + s2c, nmono=len(props),
                pref=_pref(pr, _consts(pr)), parsed=pr, K=pr['K'],
                raw_light=[('V', 'g', it[1]) if it[0] == 'V' and it[1] != 'H' else (('V', 'H', None) if it[0] == 'V' else ('P', it[1], it[2], it[3], 'p'))
                           for it in pr['light']],
                raw_top=[('V', 'g', it[1]) if it[0] == 'V' and it[1] != 'H' else (('V', 'H', None) if it[0] == 'V' else ('P', it[1], it[2], it[3], 'p'))
                         for it in pr['top']])


def build_longW(route, P, m, nu=(2, 1)):
    """Longitudinal part, own Ward reduction on BOTH strings.  At the dressed vertex of a string with neighbours of momenta
    x (left) and y (right) along the flow, x - y = sigma k_C, kslash_C = sigma[(xslash - m) - (yslash - m)].  Left term
    next to a loop propagator numerator (xslash + m): x^2 - m^2 = -D_x, the line is removed with factor -1; right term
    -(yslash - m)(yslash + m) = +D_y: removed with factor +1 (times sigma, times the -1 of the right term: s = -sigma);
    a tree propagator gives d = x^2 - m^2; the external spinor ends give 0 (vbar(p2) (-p2)slash = 0, p1slash u(p1) = 0,
    ubar(p3)(p3slash - m) = 0, (-p4slash - m) v(p4) = 0).  Returns (pieces, info); pieces carry pref (b' not applied)."""
    pr = parse(route, P, m)
    K = pr['K']
    ends = {'light': ((0, -K['p2'], 'L_END'), (0, K['p1'], 'R_END')), 'top': ((0, K['p3'], 'L_END'), (0, -K['p4'], 'R_END'))}
    alts, info = {}, {}
    for sname in ('light', 'top'):
        items = pr[sname]
        j = [i for i, it in enumerate(items) if it == ('V', 'nu')][0]

        def nb(i):
            if i < 0:
                return ends[sname][0]
            if i >= len(items):
                return ends[sname][1]
            it = items[i]
            assert it[0] == 'P', 'dressed vertex next to a non-propagator item'
            return (it[1], it[2], i)
        x, y = nb(j - 1), nb(j + 1)
        da, dc = x[0] - y[0], x[1] - y[1]
        sg = 1 if (da == pr['aC'] and np.allclose(dc, pr['cC'])) else (-1 if (da == -pr['aC'] and np.allclose(dc, -pr['cC'])) else 0)
        assert sg, 'momentum conservation at the dressed vertex'
        lst = []
        for side, nbr in (('left', x), ('right', y)):
            s = sg * (1 if side == 'left' else -1)
            if nbr[2] in ('L_END', 'R_END'):
                continue
            it = items[nbr[2]]
            mass = it[3]
            if it[1]:
                lst.append((s * (-1), frozenset({(sname, nbr[2])}), j))
            else:
                lst.append((s * (N.mdot(it[2], it[2]) - mass * mass), frozenset({(sname, nbr[2])}), j))
        alts[sname] = lst
        info[sname] = dict(vertex=j, sigma=sg, left=str(x[2]), right=str(y[2]), terms=len(lst))
    pieces = []
    for fl, rl, jl in alts['light']:
        for ft, rt, jt in alts['top']:
            rem = rl | rt
            props = _props(pr, nu, rem)
            qs = [p['q'] for p in props]

            def slots(sname, jv):
                sl = []
                for i, it in enumerate(pr[sname]):
                    if (sname, i) in rem or i == jv:
                        continue
                    if it[0] == 'V':
                        sl.append(N.M(I4) if it[1] == 'H' else N.Idx(it[1]))
                    else:
                        _, a, c, mass = it
                        sl.append(N.loopslot(a, c, qs, mass=mass) if a else N.M(N.slash(c) + mass * I4))
                return sl
            s1c, s2c = _closing(pr)
            fac = fl * ft
            pieces.append(dict(factor=fac, removed=sorted('%s_%d' % r for r in rem), props=props,
                               s1=slots('light', jl) + s1c, s2=slots('top', jt) + s2c, nmono=len(props),
                               pref=_pref(pr, _consts(pr)) * fac))
    return pieces, dict(info, npieces=len(pieces))
