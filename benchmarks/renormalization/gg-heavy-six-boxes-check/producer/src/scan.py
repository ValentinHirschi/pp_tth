import json, sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B
from engine import BoxEngine
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
E = BoxEngine(ev)
t0 = time.time()
for g in E.graphs: E.numer(g, ev.m)
print('numerators', round(time.time()-t0,2), 's', flush=True)
res = {}
for n, lam in [(32,0.5),(48,0.5),(64,0.5),(96,0.5),(128,0.5),(96,0.25),(96,1.0),(128,1.0)]:
    t = time.time()
    tc = np.zeros(B.NORD, complex); td = np.zeros(B.NORD, complex)
    for g in E.graphs:
        c, d = E.graph_series(g, ev.m, n, lam)
        tc += E.project(g, c); td += E.project(g, d) * ev.m
    res[(n,lam)] = (tc, td)
    print(n, lam, round(time.time()-t,1), 's  C', ' '.join(f'{x.real:+.12e}{x.imag:+.12e}j' for x in tc[:3]), flush=True)
    print('            D', ' '.join(f'{x.real:+.12e}{x.imag:+.12e}j' for x in td[:2]), flush=True)
