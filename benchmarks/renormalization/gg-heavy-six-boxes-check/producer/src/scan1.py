import json, sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B
from engine import BoxEngine
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]; n = int(sys.argv[3]); lam = float(sys.argv[4]); out = sys.argv[5]
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
E = BoxEngine(ev)
t0 = time.time()
res = {'event': evn, 'n': n, 'lam0': lam, 'graphs': {}}
tc = np.zeros(B.NORD, complex); td = np.zeros(B.NORD, complex)
ts = np.zeros(B.NORD, complex)
for g in E.graphs:
    c, d = E.graph_series(g, ev.m, n, lam)
    pc = E.project(g, c); pd = E.project(g, d) * ev.m; ps = E.project(g, c, 'S')
    tc += pc; td += pd; ts += ps
    res['graphs'][g] = {'central': [[x.real, x.imag] for x in pc], 'D': [[x.real, x.imag] for x in pd],
                        'central_on_Bs': [[x.real, x.imag] for x in ps],
                        'per_hel_central_eps0': [[x.real, x.imag] for x in (E.ovB[g] * c[:, 0] / E.bb)],
                        'per_hel_D_eps0': [[x.real, x.imag] for x in (E.ovB[g] * d[:, 0] * ev.m / E.bb)]}
res['box_central'] = [[x.real, x.imag] for x in tc]
res['box_D'] = [[x.real, x.imag] for x in td]
res['box_central_on_Bs'] = [[x.real, x.imag] for x in ts]
res['sum_absB2'] = E.bb
res['time_s'] = time.time() - t0
json.dump(res, open(out, 'w'), indent=1)
print(evn, n, lam, round(res['time_s'],1), 'C', tc[:3], 'D', td[:2], flush=True)
