"""Reviewer driver.  Usage (from pp_tth root):
  python -B run.py FIXTURE EVENT OUT.json NPROC PANELS K LAM [--M rel] [--mu2 X] [--sheet -1] [--target born|jc]
      [--pol linear|helicity] [--perpol]
Writes per-graph and summed projections (central, analytic dM, pieces) as eps series 0..3, divided by the target
norm (Born: sum|B|^2; J_c: raw sums are written instead, with <B|J>, <J|J>)."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import argparse, json, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rev as R

ap = argparse.ArgumentParser()
ap.add_argument('fixture'); ap.add_argument('event'); ap.add_argument('out')
ap.add_argument('nproc', type=int); ap.add_argument('panels', type=int); ap.add_argument('k', type=int); ap.add_argument('lam', type=float)
ap.add_argument('--M', type=float, default=0.0, help='relative internal-mass displacement')
ap.add_argument('--mu2', type=float, default=None)
ap.add_argument('--sheet', type=int, default=1)
ap.add_argument('--target', default='born')
ap.add_argument('--pol', default='linear')
ap.add_argument('--perpol', action='store_true')
ap.add_argument('--colour', default='physical')
ap.add_argument('--drop', default='', help='mutation: comma list of numerator pieces to zero: E2 (eps-dim), dnum (numerator dM)')
a = ap.parse_args()
fx = json.load(open(a.fixture))
e = fx['events'][a.event]
mu2 = e['mu_squared'] if a.mu2 is None else a.mu2
ev = R.Ev(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], mu2, pol=a.pol)
M = ev.m * (1 + a.M)
t0 = time.time()
data, norm, bnorm = R.setup(ev, target=a.target, colour=a.colour)
drop = set(x for x in a.drop.split(',') if x)
tn = time.time()
nums = {}
for g, d in data.items():
    lst = []
    for V in d['V']:
        C0, dC0, C2, E2, dC2, dE2 = R.numerators(V, d['r'], M)
        if 'E2' in drop:
            E2 = 0 * E2; dE2 = 0 * dE2
        if 'dnum' in drop:
            dC0 = 0 * dC0; dC2 = 0 * dC2; dE2 = 0 * dE2
        lst.append((C0, dC0, C2, E2, dC2, dE2))
    if not a.perpol:  # numerators are linear: sum the polarisation combos before integrating
        lst = [tuple(sum(x[i] for x in lst) for i in range(6))]
    nums[g] = lst
tn = time.time() - tn
cx = lambda s: [[complex(x).real, complex(x).imag] for x in s]
rep = {'event': a.event, 'M_over_m': M / ev.m, 'mu2': mu2, 'config': [a.panels, a.k, a.lam], 'sheet': a.sheet,
       'target': a.target, 'colour': a.colour, 'pol_basis': a.pol, 'drop': sorted(drop), 'target_norm': norm, 'born_norm': bnorm,
       'graphs': {}, 'timings_s': {'numerators': tn}}
if a.target == 'jc':
    # <B|J_c> and <J_c|J_c>
    BJ = 0j
    for (i1, i2) in [(i, j) for i in range(2) for j in range(2)]:
        e1, e2 = ev.pols1[i1], ev.pols2[i2]
        Bd = R.born_dirac(ev, e1, e2, ev.m); Jd = R.jc_dirac(ev, e1, e2, ev.m)
        BJ += sum(R.ov(R.CB[k], R.CB['f']) * R.spin_trace(ev, Bd[k], Jd['f']) for k in Bd)
    rep['<B|J_c>'] = [BJ.real, BJ.imag]; rep['<J_c|J_c>'] = norm; rep['<B|B>'] = bnorm
div = 1.0 if a.target == 'jc' else norm
tot = {}
imF = -np.inf
ti = time.time()
for g in data:
    I, im = R.integrate(data[g]['r'], M, mu2, nums[g], a.panels, a.k, a.lam, a.nproc, sheet=a.sheet)
    imF = max(imF, im)
    per = [R.assemble(I[c], M) for c in range(len(nums[g]))]
    gs = {k: sum(p[k] for p in per) / div for k in per[0]}
    rep['graphs'][g] = {k: cx(v) for k, v in gs.items()}
    if a.perpol:
        rep['graphs'][g]['per_pol_central'] = [cx(p['central'] / div) for p in per]
        rep['graphs'][g]['per_pol_dM'] = [cx(p['dM'] / div) for p in per]
    for k, v in gs.items():
        tot[k] = tot.get(k, 0) + v
    print(g, 'central', np.round(gs['central'][:3], 14), f'{time.time() - t0:.1f}s', flush=True)
rep['total'] = {k: cx(v) for k, v in tot.items()}
# D = m d/dM (analytic)
rep['total']['D_analytic'] = cx(tot['dM'] * ev.m)
rep['max_sheet_signed_ImF'] = imF
rep['timings_s']['integration'] = time.time() - ti
rep['timings_s']['total'] = time.time() - t0
json.dump(rep, open(a.out, 'w'), indent=1)
print('TOTAL central', np.array(tot['central'][:3]), 'D', np.array(tot['dM'][:3]) * ev.m, f'{time.time() - t0:.1f}s')
