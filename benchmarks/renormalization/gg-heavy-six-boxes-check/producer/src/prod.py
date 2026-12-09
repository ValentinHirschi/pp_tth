"""Production: independent box central / D=m d/dM series, convergence, reintegration and controls.
Usage: OMP_NUM_THREADS=1 python -B prod.py fixture_events.json EVENT OUT.json [NPROC]"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import json, sys, time, hashlib
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boxes as B
import fastparam as FP
from engine import BoxEngine

fx = json.load(open(sys.argv[1])); evn = sys.argv[2]; out = sys.argv[3]
nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 96
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
m = ev.m
E = BoxEngine(ev)
rep0 = json.load(open(out)) if os.path.exists(out) else None
rep = {'event': evn, 'm': m, 'mu2': ev.mu2, 'sum_absB2': E.bb, 'state_checks': ev.checks(), 'timings_s': {}, 'configs': {}}
T0 = time.time()
cx = lambda a: [[complex(x).real, complex(x).imag] for x in a]
def save():
    rep['timings_s']['elapsed'] = time.time() - T0
    json.dump(rep, open(out, 'w'), indent=1)

def run(panels, k, lam, M=None, sheet=-1, mu2=None, keep_graphs=False):
    M = m if M is None else M
    mu2 = ev.mu2 if mu2 is None else mu2
    tc = np.zeros(B.NORD, complex); td = np.zeros(B.NORD, complex); ts = np.zeros(B.NORD, complex); tds = np.zeros(B.NORD, complex)
    per = {}
    for g in E.graphs:
        F = FP.param_integrals(E.rvec(g), M, mu2, panels=panels, k=k, lam0=lam, sheet=sheet, nproc=nproc, grade=1)
        c, d = E.graph_series(g, M, None, None, F=F)
        pc, pd, ps, pds = E.project(g, c), E.project(g, d) * m, E.project(g, c, 'S'), E.project(g, d, 'S') * m
        tc += pc; td += pd; ts += ps; tds += pds
        if keep_graphs:
            per[g] = {'kin_central': c, 'kin_D': d * m, 'proj_central': pc, 'proj_D': pd}
    return tc, td, ts, tds, per

# 1. numerators
t = time.time()
for g in E.graphs: E.numer(g, m)
rep['timings_s']['numerators'] = time.time() - t
# 2. central configurations
configs = [(8, 24, 1.0), (8, 32, 1.0), (8, 24, 1.5)]
if rep0:
    rep['configs'].update(rep0.get('configs', {})); rep['resumed_from_previous_timings'] = rep0.get('timings_s')
    rep['graphs'] = rep0.get('graphs'); rep['per_helicity'] = rep0.get('per_helicity')
graphs_out = None
for (P, k, lam) in configs:
    if f'{P}x{k}_lam{lam}' in rep['configs']:
        continue
    t = time.time()
    tc, td, ts, tds, per = run(P, k, lam, keep_graphs=(P, k, lam) == (8, 24, 1.5))
    key = f'{P}x{k}_lam{lam}'
    rep['configs'][key] = {'box_central': cx(tc), 'box_D': cx(td), 'box_central_on_Bs': cx(ts), 'box_D_on_Bs': cx(tds), 'time_s': time.time() - t}
    if per:
        graphs_out = per
        rep['graphs_8x24_lam1.5'] = {g: {'central': cx(v['proj_central']), 'D': cx(v['proj_D'])} for g, v in per.items()}
        # per-helicity (colour-summed Born projections) eps0 and eps1, per graph summed
        ph_c = sum(E.ovB[g][:, None] * v['kin_central'] for g, v in per.items()) / E.bb
        ph_d = sum(E.ovB[g][:, None] * v['kin_D'] for g, v in per.items()) / E.bb
        rep['per_helicity_8x24_lam1.5'] = {'labels_g1_g2_t_tbar': E.ev.hels, 'central': [cx(r) for r in ph_c], 'D': [cx(r) for r in ph_d]}
    print(key, 'C', tc[:3], 'D', td[:2], f'{time.time()-t:.1f}s', flush=True)
    save()
# 3. Furry (colour-stripped kinematic factors) from the kept graphs
fur = {}
for g in ['cabH', 'caHb', 'cHab']:
    r = g[0] + g[1:][::-1]
    a, b = graphs_out[g], graphs_out[r]
    sc = np.max(np.abs(a['kin_central'][:, :3])); sd = np.max(np.abs(a['kin_D'][:, :2]))
    fur[g + '+' + r] = {'central_eps0..2_rel_sum': float(np.max(np.abs(a['kin_central'][:, :3] + b['kin_central'][:, :3])) / sc),
                        'D_eps0..1_rel_sum': float(np.max(np.abs(a['kin_D'][:, :2] + b['kin_D'][:, :2])) / sd),
                        'negative_control_rel_difference': float(np.max(np.abs(a['kin_central'][:, :3] - b['kin_central'][:, :3])) / sc)}
rep['furry'] = fur
# colour: Furry pair sum projects on f^{abc} only -> d^{abc} part of the sum
save()
# 4. displaced-mass reintegration (fixed states, momenta, Yukawa, mu)
t = time.time()
P, k, lam = 8, 24, 1.0
for hrel in (1e-3, 4e-3):
    vals = {}
    for kk in (-2, -1, 1, 2):
        Mk = m * (1 + kk * hrel)
        vals[kk] = run(P, k, lam, M=Mk)[0]
    fd = (vals[-2] - 8 * vals[-1] + 8 * vals[1] - vals[2]) / (12 * hrel)
    rep.setdefault('fd', {})[f'h={hrel}'] = cx(fd)
    print('fd', hrel, fd[:3], flush=True)
    save()
f1 = np.array([complex(*x) for x in rep['fd']['h=0.001']]); f4 = np.array([complex(*x) for x in rep['fd']['h=0.004']])
rich = (256 * f1 - f4) / 255   # 5-pt error O(h^4): ratio 4^4
rep['fd']['richardson'] = cx(rich)
Dan = np.array([complex(*x) for x in rep['configs']['8x24_lam1.0']['box_D']])
sc = np.max(np.abs(Dan[:2]))
rep['fd']['analytic_minus_fd_over_max|D|_eps0..2'] = [float(abs(Dan[i] - rich[i]) / sc) for i in range(3)]
rep['fd']['step_change_over_max|D|_eps0..2'] = [float(abs(f1[i] - f4[i]) / sc) for i in range(3)]
rep['timings_s']['fd'] = time.time() - t
save()
# 5. negative controls and scale check
t = time.time()
neg = {}
C0 = np.array([complex(*x) for x in rep['configs']['8x24_lam1.0']['box_central']])
Cs, Ds = run(P, k, lam, sheet=+1)[:2]
neg['wrong_sheet_plus_i0_rel_shift_central_eps0'] = float(abs(Cs[0] - C0[0]) / abs(C0[0]))
neg['wrong_sheet_plus_i0_rel_shift_D_eps0'] = float(abs(Ds[0] - Dan[0]) / abs(Dan[0]))
saved = dict(E.ncache)
for key in saved:
    E.ncache[key] = [(c4, dc4, c2a, 0 * c2b, dc2a, 0 * dc2b) for (c4, dc4, c2a, c2b, dc2a, dc2b) in saved[key]]
Cr, Dr = run(P, k, lam)[:2]
neg['drop_eps_dim_rational_central_rel_shift_eps0..2'] = [float(abs(Cr[i] - C0[i]) / abs(C0[0])) for i in range(3)]
neg['drop_eps_dim_rational_D_rel_shift_eps0..1'] = [float(abs(Dr[i] - Dan[i]) / abs(Dan[0])) for i in range(2)]
for key in saved:
    E.ncache[key] = [(c4, 0 * dc4, c2a, c2b, 0 * dc2a, 0 * dc2b) for (c4, dc4, c2a, c2b, dc2a, dc2b) in saved[key]]
Dn = run(P, k, lam)[1]
neg['drop_numerator_mass_derivative_D_rel_shift_eps0'] = float(abs(Dn[0] - Dan[0]) / abs(Dan[0]))
E.ncache.clear(); E.ncache.update(saved)
# scale: bare finite box scales as (mu'^2/mu^2)^eps exactly
mu2b = 1.0
Cm = run(4, 32, lam, mu2=mu2b)[0]
Cref = run(4, 32, lam)[0]
ell = np.log(mu2b / ev.mu2)
shift = [sum(Cref[j] * ell ** (i - j) / np.math.factorial(i - j) if hasattr(np, 'math') else 0 for j in range(i + 1)) for i in range(B.NORD)]
import math
shift = [sum(Cref[j] * ell ** (i - j) / math.factorial(i - j) for j in range(i + 1)) for i in range(B.NORD)]
rep['scale_mu2_1'] = {'direct': cx(Cm), 'transported': cx(shift), 'max_rel_diff_eps0..2': float(max(abs(Cm[i] - shift[i]) for i in range(3)) / abs(Cm[0]))}
rep['negative_controls'] = neg
rep['timings_s']['controls'] = time.time() - t
save()
print('done', time.time() - T0, flush=True)
