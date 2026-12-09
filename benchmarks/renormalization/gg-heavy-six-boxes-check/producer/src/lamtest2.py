import json, sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B, fastparam as FP
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
qin = {'c': -ev.Q, 'a': ev.p1, 'b': ev.p2, 'H': -ev.pH}
g = sys.argv[3]
qs = [qin[x] for x in g]; r = [-qs[0], -qs[0]-qs[1], -qs[0]-qs[1]-qs[2], np.zeros(4)]
for cfg in sys.argv[4:]:
    P, k, lam, gr = cfg.split(':'); t = time.time()
    F = FP.param_integrals(r, ev.m, ev.mu2, panels=int(P), k=int(k), lam0=float(lam), grade=int(gr), nproc=48)
    print(cfg, f'{time.time()-t:.1f}s F3[0,0]={F[(3,4)][0,0]*ev.m**6:.12f} F3[7,1]={F[(3,4)][7,1]*ev.m**6:.12f} F2e1={F[(2,4)][0,1]*ev.m**4:.12f}', flush=True)
