"""Host driver for route C: host string (WP3 graphsA walk) -> numerator tables (numC) -> route C integrals ->
Laurent coefficients per colour component and part -> charts -> the three bubbles (my relation coefficients).

usage: ../code/py hostC.py OUT.json HOST EVENT SETTING      (SETTING: nominal | variation)
"""
import sys, os, json, time
import numpy as np
import wp4common as W
C = W.C
import graphsA as G
import integA as IA
import numA as N
import numC
import routeC as R

SETTINGS = {
    'nominal': dict(rho=0.10, K=32, level=5, kappa=0.5),
    'variation': dict(rho=0.07, K=24, level=6, kappa=0.35),
    # added after seeing data (V2 remedy for D0498, pre-registered: 'raise the level and report')
    'raised': dict(rho=0.10, K=32, level=7, kappa=0.5),
}
PARTS = (('metric', 1), ('long', 2))


def load_hosts():
    gs = G.load_wp3()
    by = {g['name']: g for g in gs}
    return gs, by


def triangle(gc, ev):
    P = ev['P']; m = ev['mt']
    lines = gc.lines
    assert [l['kind'] for l in lines] == ['top', 'gluon'], lines
    masses2 = [0.0, m * m, 0.0]
    shifts = [(0, 0, 0, 0), lines[0]['shift'], lines[1]['shift']]
    ext = {'p1': 0.0, 'p2': 0.0, 'pt': m * m, 'ptb': m * m, 'pH': ev['mh'] ** 2}
    A, exact = IA.A_matrix(masses2, shifts, P, ext)
    return A, R.Triangle(A, m * m)


def host_values(g, ev, setting, order='ref', parts=PARTS):
    S = SETTINGS[setting]
    eps = C.circle(S['K'], S['rho'])
    gc = numC.GraphC(g, ev, order=order)
    A, tri = triangle(gc, ev)
    pref = gc.pref(eps)
    out = {'zeta0': tri.z0, 'zeta1': tri.z1, 'soft': tri.soft, 'gamma': {k: v[1] for k, v in gc.gamma.items()},
           'ifac': [gc.ifac.real, gc.ifac.imag], 'tree': gc.tree, 'parts': {}, 'timing': {}}
    for part, n0 in parts:
        t0 = time.process_time()
        tabs = gc.tables(part)
        t1 = time.process_time()
        I = R.integrate(tri, tabs, n0, eps, level=S['level'], kappa=S['kappa'])
        t2 = time.process_time()
        comps = {}
        for k in N.COMPS:
            vals = pref * I[k]
            comps[k] = C.laurent(eps, vals, -4, 3)
        full = {n: sum(comps[k][n] for k in N.COMPS) for n in range(-4, 4)}
        out['parts'][part] = {'comps': {k: {str(n): [v.real, v.imag] for n, v in c.items()} for k, c in comps.items()},
                              'full': {str(n): [v.real, v.imag] for n, v in full.items()},
                              'ncombos': int(sum(len(d) for r, d in tabs[N.COMPS[0]].items()))}
        out['timing'][part] = {'tables_cpu_s': t1 - t0, 'integrate_cpu_s': t2 - t1}
    return out


if __name__ == '__main__':
    outp, host, evname, setting = sys.argv[1:5]
    order = sys.argv[5] if len(sys.argv) > 5 else 'ref'
    gs, by = load_hosts()
    g = by[host]
    ev = C.events()[evname]
    res = host_values(g, ev, setting, order)
    res.update(host=host, event=evname, setting=setting, order=order, settings=SETTINGS[setting],
               native=g['info']['native_name'], fixed=g['fixed'], cross=g['cross'],
               inputs=W.input_hashes())
    with open(outp, 'x') as f:
        json.dump(res, f, indent=1)
