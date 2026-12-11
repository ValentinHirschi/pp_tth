"""V1-extra (not pre-registered; longitudinal at more negative eps): route C vs my WP3 sector-decomposition integrator (integA.integrate, no subtraction) on the
same numerator tables, at fixed eps where the 2-D Feynman-parameter integral converges absolutely.
metric part (n0 = 1) at eps = -0.3, -0.3+0.05i (pre-registered); longitudinal (n0 = 2) at eps = -0.7, -0.7+0.05i
(extra).  One host per cross family, archived500.
usage: ../code/py v1_validate.py OUT.json
"""
import sys, json, time
import numpy as np
import wp4common as W
C = W.C
import integA as IA
import numA as N
import numC, routeC as R, hostC as H

HOSTS = ['D0458', 'D0467']
EPS = {'long': (2, [-1.3 + 0j, -1.25 + 0.05j]), 'metric': (1, [-0.6 + 0j, -0.55 + 0.05j])}

out = {'hosts': {}, 'criterion': 'relative difference <= 1e-7 (metric, pre-registered)'}
gs, by = H.load_hosts()
ev = C.events()['archived500']
for h in HOSTS:
    g = by[h]
    gc = numC.GraphC(g, ev)
    A, tri = H.triangle(gc, ev)
    rec = {}
    for part, (n0, eps) in EPS.items():
        tabs = gc.tables(part)
        t0 = time.process_time()
        rc = R.integrate(tri, tabs, n0, eps, level=6, kappa=0.5)
        t1 = time.process_time()
        ia = {}
        for n in (64, 96):
            ia[n] = IA.integrate(A, tabs, n0, eps, n=n, p=4, lam=0.5)
        t2 = time.process_time()
        rows = []
        for k in N.COMPS:
            for ie, e in enumerate(eps):
                a = rc[k][ie]; b = ia[96][k][ie]; b2 = ia[64][k][ie]
                if a == 0 and b == 0:
                    continue
                sc = max(abs(a), abs(b))
                rows.append(dict(comp=k, eps=[e.real, e.imag], routeC=[a.real, a.imag], integA_n72=[b.real, b.imag],
                                 rel_C_vs_A72=abs(a - b) / sc, rel_A48_vs_A72=abs(b2 - b) / sc))
        rec[part] = dict(rows=rows, max_rel=max(r['rel_C_vs_A72'] for r in rows),
                         integA_internal=max(r['rel_A48_vs_A72'] for r in rows),
                         cpu_routeC=t1 - t0, cpu_integA=t2 - t1)
        print(h, part, rec[part]['max_rel'], rec[part]['integA_internal'], flush=True)
    out['hosts'][h] = dict(zeta0=tri.z0, zeta1=tri.z1, soft=tri.soft, parts=rec)
with open(sys.argv[1], 'x') as f:
    json.dump(out, f, indent=1)
