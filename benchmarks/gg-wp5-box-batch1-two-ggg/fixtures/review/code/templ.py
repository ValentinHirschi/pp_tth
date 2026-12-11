"""Template packages per topology class and exact host -> template maps (reviewer's own code).

Template of a class = the native host propagators of the class's template host, written as (k + rt_j)^2 - m_j^2
(rt over the labels p1, p2, pt, ptb).  A host h maps onto the template by a label permutation sigma (label l is the
physical momentum PERM[l]) and an affine map of its native loop momentum kN_h = s k + c (c over physical p's):
every host propagator equals +-(k + sigma(rt_j)) with the same mass and dressing.  Exact integer arithmetic.
"""
import itertools
import numpy as np

LABELS = ('p1', 'p2', 'pt', 'ptb')
PERMS = {'id': (0, 1, 2, 3), 'p12': (1, 0, 2, 3), 'tt': (0, 1, 3, 2), 'p12tt': (1, 0, 3, 2)}
KIN = ('p1p2', 'p1pt', 'p1ptb', 'p2pt', 'p2ptb', 'ptptb', 'mt2')


def template_props(H):
    out = []
    for p in H.props:
        out.append(dict(rt=tuple(p['lam'] * x for x in p['r']), mass=p['mass'], dressed=p['dressed']))
    return out


def apply_perm(rt, perm):
    """label coefficients -> physical coefficients: physical index perm[l] gets rt[l]"""
    out = [0, 0, 0, 0]
    for l, x in enumerate(rt):
        out[perm[l]] += x
    return tuple(out)


def find_maps(tprops, H):
    sols = []
    hp = H.props
    for pname, perm in PERMS.items():
        st = [dict(r=apply_perm(t['rt'], perm), mass=t['mass'], dressed=t['dressed']) for t in tprops]
        for s in (1, -1):
            for i, h in enumerate(hp):
                if h['mass'] != st[0]['mass'] or h['dressed'] != st[0]['dressed']:
                    continue
                for eta in (1, -1):
                    if h['lam'] * s != eta:
                        continue
                    c = tuple(h['lam'] * (eta * a - b) for a, b in zip(st[0]['r'], h['r']))
                    # host prop momentum: lam (s k + c) + r  -> (lam s) k + (lam c + r)
                    hs = []
                    for x in hp:
                        kc = x['lam'] * s
                        rr = tuple(x['lam'] * ci + ri for ci, ri in zip(c, x['r']))
                        if kc == -1:
                            rr = tuple(-y for y in rr)
                        hs.append((rr, x['mass'], x['dressed']))
                    ts = [(t['r'], t['mass'], t['dressed']) for t in st]
                    if sorted(hs) == sorted(ts):
                        sols.append(dict(perm=pname, s=s, c=c))
    return sols


def monomials(rank):
    return [e for d in range(rank + 1) for e in sorted((e for e in itertools.product(range(d + 1), repeat=5) if sum(e) == d), reverse=True)]


def mono_vals(x, monos):
    """x: (npts, 5) -> (npts, nmono)"""
    x = np.asarray(x)
    return np.stack([np.prod(x ** np.array(e), axis=1) for e in monos], axis=1)


def mono_string(e):
    f = []; n = 0
    for lab, p in zip(LABELS, e[:4]):
        for _ in range(p):
            n += 1; f.append('k(m%d)*%s(m%d)' % (n, lab, n))
    for _ in range(e[4]):
        n += 1; f.append('k(m%d)*k(m%d)' % (n, n))
    return '*'.join(f) if f else '1'


def lab_string(rt):
    s = ''
    for lab, x in zip(LABELS, rt):
        if x:
            s += ('+' if x > 0 else '-') + ('' if abs(x) == 1 else '%d*' % abs(x)) + lab
    return s


def propagator_strings(tprops):
    out = []
    for t in tprops:
        q = '(k%s)**2' % lab_string(t['rt'])
        out.append(q + (' - mt2' if t['mass'] else ''))
    return out


def kin_params(P4, perm):
    """package real parameters from physical 4-momenta (m_t units): label l is physical P4[perm[l]]"""
    def md(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    L = [np.asarray(P4[perm[l]], float) for l in range(4)]
    return dict(p1p2=md(L[0], L[1]), p1pt=md(L[0], L[2]), p1ptb=md(L[0], L[3]), p2pt=md(L[1], L[2]),
                p2ptb=md(L[1], L[3]), ptptb=md(L[2], L[3]), mt2=1.0,
                _checks=dict(p1sq=md(L[0], L[0]), p2sq=md(L[1], L[1]), ptsq=md(L[2], L[2]), ptbsq=md(L[3], L[3])))
