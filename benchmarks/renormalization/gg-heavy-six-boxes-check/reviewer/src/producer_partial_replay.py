"""Partial replay of the frozen producer code (read-only import) for one configuration of one event.
Usage: python -B producer_partial_replay.py PRODUCERDIR EVENT PANELS K LAM NPROC OUT"""
import os, sys, json, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
C, evn, P, K, LAM, NP, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
sys.path.insert(0, os.path.join(C, 'src'))
import numpy as np
import boxes as B, fastparam as FP
from engine import BoxEngine
fx = json.load(open(os.path.join(C, 'fixture_events.json')))['events'][evn]
ev = B.Event(fx['momenta_g1_g2_t_tbar_H'], fx['top_mass'], fx['mu_squared'])
E = BoxEngine(ev); m = ev.m
t = time.time()
tc = np.zeros(B.NORD, complex); td = np.zeros(B.NORD, complex)
for g in E.graphs:
    F = FP.param_integrals(E.rvec(g), m, ev.mu2, panels=P, k=K, lam0=LAM, nproc=NP, grade=1)
    c, d = E.graph_series(g, m, None, None, F=F)
    tc += E.project(g, c); td += E.project(g, d) * m
el = time.time() - t
fr = json.load(open(os.path.join(C, f'out/prod_{evn}.json')))['configs'][f'{P}x{K}_lam{LAM}']
cz = lambda a: np.array([complex(*x) for x in a])
fc, fd = cz(fr['box_central']), cz(fd_ := fr['box_D'])
rep = {'event': evn, 'config': [P, K, LAM], 'elapsed_s': el, 'frozen_time_s': fr['time_s'],
       'replay_central': [[x.real, x.imag] for x in tc], 'replay_D': [[x.real, x.imag] for x in td],
       'max_abs_diff_central_vs_frozen': float(np.max(np.abs(tc - fc))), 'max_abs_diff_D_vs_frozen': float(np.max(np.abs(td - fd))),
       'bitwise_equal_central': bool(np.all(tc == fc)), 'bitwise_equal_D': bool(np.all(td == fd))}
json.dump(rep, open(OUT, 'w'), indent=1); print(json.dumps(rep, indent=1))
