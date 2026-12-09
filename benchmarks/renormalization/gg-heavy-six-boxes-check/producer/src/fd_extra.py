"""Extra true mass-displaced reintegrations with small steps (threshold-safe), five-point stencils + Richardson.
Usage: python -B fd_extra.py fixture EVENT OUT NPROC h1 h2 [P K LAM]"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import json, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boxes as B, fastparam as FP
from engine import BoxEngine
fx = json.load(open(sys.argv[1])); evn = sys.argv[2]; out = sys.argv[3]; nproc = int(sys.argv[4])
h1, h2 = float(sys.argv[5]), float(sys.argv[6])
P, K, LAM = (int(sys.argv[7]), int(sys.argv[8]), float(sys.argv[9])) if len(sys.argv) > 9 else (8, 24, 1.0)
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
E = BoxEngine(ev); m = ev.m
cx = lambda a: [[complex(x).real, complex(x).imag] for x in a]
t0 = time.time()
def tot(M):
    tc = np.zeros(B.NORD, complex); td = np.zeros(B.NORD, complex)
    for g in E.graphs:
        F = FP.param_integrals(E.rvec(g), M, ev.mu2, panels=P, k=K, lam0=LAM, nproc=nproc, grade=1)
        c, d = E.graph_series(g, M, None, None, F=F)
        tc += E.project(g, c); td += E.project(g, d) * m
    return tc, td
c0, d0 = tot(m)
rep = {'event': evn, 'config': [P, K, LAM], 'analytic_D': cx(d0), 'central': cx(c0), 'fd': {}}
fds = {}
for h in (h1, h2):
    v = {k: tot(m * (1 + k * h))[0] for k in (-2, -1, 1, 2)}
    fds[h] = (v[-2] - 8 * v[-1] + 8 * v[1] - v[2]) / (12 * h)
    rep['fd'][f'h={h}'] = cx(fds[h])
    print('fd', h, fds[h][:3], flush=True)
r = (h2 / h1) ** 4
rich = (r * fds[h1] - fds[h2]) / (r - 1)
rep['richardson'] = cx(rich)
sc = max(abs(d0[0]), abs(d0[1]))
rep['analytic_minus_richardson_over_max|D|_eps0..2'] = [float(abs(d0[k] - rich[k]) / sc) for k in range(3)]
rep['step_change_over_max|D|_eps0..2'] = [float(abs(fds[h1][k] - fds[h2][k]) / sc) for k in range(3)]
rep['time_s'] = time.time() - t0
json.dump(rep, open(out, 'w'), indent=1)
print(json.dumps(rep, indent=1))
