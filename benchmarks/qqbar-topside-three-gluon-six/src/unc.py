"""Uncertainty rules of protocol.md (internal-convergence allowances)."""
import json, os
ORD = ('-4', '-3', '-2', '-1', '0', '1', '2')


def ladder_delta(v1, v2, v3):
    """public rule on the last three grid steps of one real number"""
    d1, d2 = abs(v2 - v1), abs(v3 - v2)
    if d1 == 0:
        return d2 if d2 > 0 else 0.0
    r = d2 / d1
    return d2 * max(1.0, r / (1 - r)) if r < 0.8 else 4 * max(d1, d2)


def ladder(rec):
    """rec: run.py record.  -> central Laurent {order: complex}, delta {order: (dRe, dIm)}, grid keys used"""
    keys = sorted(rec['grids'], key=lambda k: [int(x) for x in k.split('x')])
    L = [rec['grids'][k]['laurent'] for k in keys]
    cen = {o: complex(*L[-1][o]) for o in L[-1]}
    dl = {}
    for o in cen:
        if len(L) >= 3:
            a, b, c = (complex(*L[i][o]) for i in (-3, -2, -1))
            dl[o] = (ladder_delta(a.real, b.real, c.real), ladder_delta(a.imag, b.imag, c.imag))
        else:
            dl[o] = (float('inf'), float('inf'))
    return cen, dl, keys


def load(root, graph, evn, part, circ='K24', lam=1, phi=0.3, integer=False):
    p = os.path.join(root, 'out', '%s_%s_%s_%s_l%g_p%g%s.json' % (graph, evn, part, circ, lam, phi, '_int' if integer else ''))
    return json.load(open(p))
