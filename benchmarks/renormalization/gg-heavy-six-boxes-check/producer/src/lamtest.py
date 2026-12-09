import json, sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B
from engine import BoxEngine
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
qin = {'c': -ev.Q, 'a': ev.p1, 'b': ev.p2, 'H': -ev.pH}
for g in ['cabH','caHb','cHab']:
    qs = [qin[x] for x in g]; r = [-qs[0], -qs[0]-qs[1], -qs[0]-qs[1]-qs[2], np.zeros(4)]
    s = np.array([[B.mdot(r[i]-r[j], r[i]-r[j]) for j in range(4)] for i in range(4)])
    print(g, 's/m^2', np.round(s/ev.m**2,3).tolist())
    for lam in [float(x) for x in sys.argv[3].split(',')]:
        row = []
        for n in [24, 40, 64]:
            F = B.param_integrals(r, ev.m, ev.mu2, n=n, lam0=lam)
            row.append((F[(3,4)][0,0]*ev.m**6, F[(2,4)][0,1]*ev.m**4))
        print(' lam', lam, ' F3[0,0]:', ' '.join(f'{x[0]:.10f}' for x in row), '| F2 eps1:', ' '.join(f'{x[1]:.10f}' for x in row), flush=True)
