"""Box projection on the commutator light-current structure J_c (for the mixed n_l n_h one-loop cross).
J_c = [e1.e2 - 2(e1.p2)(e2.p1)/s] (p1-p2)_rho/s contracted with the H-emitting top current, colour f^{abc}T^c.
Outputs raw sums (no Born division): <J_c|box>[eps^k] = sum_{hel,col} conj(J_c) M_box, <B|J_c>, <J_c|J_c>, <B|B>.
Usage: python -B jc.py fixture EVENT OUT [NPROC] [PANELS K LAM]"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import json, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boxes as B, fastparam as FP
from engine import BoxEngine
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]; out = sys.argv[3]
nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 48
P, K, LAM = (int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7])) if len(sys.argv) > 7 else (8, 24, 1.0)
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
E = BoxEngine(ev)
m = ev.m
s = B.mdot(ev.p1 + ev.p2, ev.p1 + ev.p2)
jc = []
for (e1, e2, ubar, v) in ev.states:
    trans = B.mdot(e1, e2) - 2 * B.mdot(e1, ev.p2) * B.mdot(e2, ev.p1) / s
    G = B.slash(trans * (ev.p1 - ev.p2) / s)
    Ps = ev.pt - (ev.p1 + ev.p2); Ph = ev.pt + ev.pH
    val = ubar @ G @ (B.slash(Ps) + m * B.ID4) @ v / (B.mdot(Ps, Ps) - m * m) + ubar @ (B.slash(Ph) + m * B.ID4) @ G @ v / (B.mdot(Ph, Ph) - m * m)
    jc.append(val * B.COL_F)
cx = lambda a: [[complex(x).real, complex(x).imag] for x in a]
BJ = sum(np.sum(np.conj(E.b[h]) * jc[h]) for h in range(16))
JJ = sum(np.sum(abs(jc[h]) ** 2) for h in range(16))
BsJ = sum(np.sum(np.conj(E.bs[h]) * jc[h]) for h in range(16))
t = time.time()
tot = np.zeros(B.NORD, complex); totd = np.zeros(B.NORD, complex)
for g in E.graphs:
    F = FP.param_integrals(E.rvec(g), m, ev.mu2, panels=P, k=K, lam0=LAM, nproc=nproc, grade=1)
    c, d = E.graph_series(g, m, None, None, F=F)
    ov = np.array([np.sum(np.conj(jc[h]) * E.col[g]) for h in range(16)])
    tot += ov @ c; totd += ov @ d * m
rep = {'event': evn, 'config': [P, K, LAM], 'mu2': ev.mu2, '<J_c|box>_central_raw': cx(tot), '<J_c|box>_D_raw': cx(totd),
       '<B|J_c>': cx([BJ]), '<J_c|J_c>': float(JJ), '<B_s|J_c>': cx([BsJ]), '<B|B>': float(E.bb), 'time_s': time.time() - t}
json.dump(rep, open(out, 'w'), indent=1)
print(json.dumps(rep))
