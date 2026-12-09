import json, sys, time, os
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]; n = int(sys.argv[3]); lam0 = float(sys.argv[4])
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
b = B.born(ev); bb = sum(np.sum(abs(x)**2) for x in b)
t0 = time.time()
t = time.time(); F = B.param_integrals([-(-ev.Q), -(-ev.Q)-ev.p1, -(-ev.Q)-ev.p1-ev.p2, np.zeros(4)], ev.m, ev.mu2, n=n, lam0=lam0); print('param time', time.time()-t)
amps = B.box_amplitudes(ev, ev.m, n=n, lam0=lam0)
print('total', time.time()-t0)
tot_c = np.zeros(B.NORD, complex); tot_d = np.zeros(B.NORD, complex)
for g, (col, cen, der) in amps.items():
    pc = np.array([sum(np.sum(np.conj(b[h]) * col) * cen[h][k] for h in range(16)) for k in range(B.NORD)]) / bb
    pd = np.array([sum(np.sum(np.conj(b[h]) * col) * der[h][k] for h in range(16)) for k in range(B.NORD)]) / bb * ev.m
    tot_c += pc; tot_d += pd
    print(g, 'cen', np.round(pc[:3], 10), ' D', np.round(pd[:2], 10))
print('BOX central', tot_c)
print('BOX D', tot_d)
