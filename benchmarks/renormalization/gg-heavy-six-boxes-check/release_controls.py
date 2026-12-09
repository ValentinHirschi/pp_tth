"""Release-added controls for the PRODUCER formulation (post-review, not part of the frozen producer evidence).

The frozen producer modules (producer/src/boxes.py, engine.py, fastparam.py) are imported unchanged.  This
script adds the two controls that the frozen producer campaign did not record and repeats its sheet control
at every order:

  * causal sheet: on the full 8x32 lam0=1 production grid, the projective contour gives Im Delta(z) <= 0 at
    every node of every graph (Delta quadratic => Im Delta = -lam Var(grad Delta) exactly);
  * +i0 versus -i0: at a cheap rule, the wrong-sheet class equals the complex conjugate of the physical one
    at every order for the central value and D (the polarisation- and spin-summed numerator is real);
  * gauge: shifting the lab-transverse polarisations by multiples of the gluon momenta leaves the Born
    unchanged but changes the standalone six-box class (the class is not gauge invariant on its own).

Usage (from the pp_tth root):  python -B release_controls.py OUT.json [NPROC] [PANELS K LAM]
The JSON written is deterministic (timings go to OUT.timings.json).
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import json
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'producer', 'src'))
import boxes as B  # noqa: E402  (frozen producer code)
import fastparam as FP  # noqa: E402
from engine import BoxEngine  # noqa: E402

out = sys.argv[1]
nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 2
P, K, LAM = (int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])) if len(sys.argv) > 5 else (4, 16, 1.0)
fx = json.load(open(os.path.join(HERE, 'producer', 'fixture_events.json')))
cx = lambda a: [[complex(x).real, complex(x).imag] for x in a]
rep = {'schema': 'pp_tth.gg_heavy_six_boxes.release_controls/1', 'rule_cheap': [P, K, LAM], 'grid_causal': [8, 32, 1.0],
       'producer_code': 'producer/src (frozen, imported unchanged)', 'events': {}}
tim = {}


def class_series(E, ev, sheet=-1):
    tc = np.zeros(B.NORD, complex)
    td = np.zeros(B.NORD, complex)
    for g in E.graphs:
        F = FP.param_integrals(E.rvec(g), ev.m, ev.mu2, panels=P, k=K, lam0=LAM, sheet=sheet, nproc=nproc, grade=1)
        c, d = E.graph_series(g, ev.m, None, None, F=F)
        tc += E.project(g, c)
        td += E.project(g, d) * ev.m
    return tc, td


def causal_scan(E, ev, panels=8, k=32, lam0=1.0):
    """Max of Im Delta(z)/max|A| and the number of nodes with Im Delta > 0 on the production grid."""
    t, w = FP.composite_rule(panels, k, 1)
    worst, npos, nnodes, minabs = -np.inf, 0, 0, np.inf
    for g in E.graphs:
        r = np.array(E.rvec(g))
        s = np.array([[B.mdot(r[i] - r[j], r[i] - r[j]) for j in range(4)] for i in range(4)])
        A = ev.m * ev.m - 0.5 * s
        np.fill_diagonal(A, ev.m * ev.m)
        sc = np.max(np.abs(A))
        lam = lam0 / sc
        U2, U3 = np.meshgrid(t, t, indexing='ij')
        U2, U3 = U2.ravel(), U3.ravel()
        for U1 in t:
            x = np.empty((len(U2), 4))
            x[:, 0] = U1
            x[:, 1] = (1 - U1) * U2
            x[:, 2] = (1 - U1) * (1 - U2) * U3
            x[:, 3] = (1 - U1) * (1 - U2) * (1 - U3)
            gr = 2 * x @ A
            xg = np.einsum('pi,pi->p', x, gr)
            z = x - 1j * lam * x * (gr - xg[:, None])
            Dz = np.einsum('pi,ij,pj->p', z, A, z)
            im = Dz.imag / sc
            worst = max(worst, float(im.max()))
            npos += int(np.count_nonzero(im > 1e-14))
            nnodes += len(im)
            minabs = min(minabs, float(np.min(np.abs(Dz)) / sc))
    return {'max_ImDelta_over_max|A|': worst, 'nodes_with_ImDelta_over_max|A|_gt_1e-14': npos, 'nodes': nnodes,
            'min_|Delta|_over_max|A|': minabs}


for evn in ('archived_500gev', 'authors_1tev'):
    e = fx['events'][evn]
    ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
    E = BoxEngine(ev)
    r = {}
    t0 = time.time()
    r['causal_sheet_production_grid'] = causal_scan(E, ev)
    tim[f'{evn}:causal'] = time.time() - t0
    t0 = time.time()
    c_phys, d_phys = class_series(E, ev, -1)
    c_wrong, d_wrong = class_series(E, ev, +1)
    tim[f'{evn}:sheets'] = time.time() - t0
    r['physical_central'] = cx(c_phys[:3])
    r['physical_D'] = cx(d_phys[:3])
    r['wrong_sheet_central'] = cx(c_wrong[:3])
    r['wrong_sheet_D'] = cx(d_wrong[:3])
    r['wrong_sheet_minus_conj_physical_over_|X|_eps0..2'] = {
        'central': [float(abs(c_wrong[k] - c_phys[k].conjugate()) / abs(c_phys[k])) for k in range(3)],
        'D': [float(abs(d_wrong[k] - d_phys[k].conjugate()) / abs(d_phys[k])) for k in range(3)]}
    r['wrong_sheet_minus_physical_over_|X|_eps0..2'] = {
        'central': [float(abs(c_wrong[k] - c_phys[k]) / abs(c_phys[k])) for k in range(3)],
        'D': [float(abs(d_wrong[k] - d_phys[k]) / abs(d_phys[k])) for k in range(3)]}
    # gauge: e1 -> e1 + 0.37 p1/|p1|, e2 -> e2 - 0.21 p2/|p2| for every helicity state (Born-invariant shift)
    t0 = time.time()
    n1 = ev.p1 / np.linalg.norm(ev.p1[1:])
    n2 = ev.p2 / np.linalg.norm(ev.p2[1:])
    ev.states = [(e1 + 0.37 * n1, e2 - 0.21 * n2, ub, v) for (e1, e2, ub, v) in ev.states]
    Eg = BoxEngine(ev)
    c_g, d_g = class_series(Eg, ev, -1)
    tim[f'{evn}:gauge'] = time.time() - t0
    bmax = max(float(np.max(np.abs(b))) for b in E.b)
    r['gauge_shift'] = {
        'shift': 'e1 -> e1 + 0.37 p1/|p1|, e2 -> e2 - 0.21 p2/|p2| (all 16 helicity states)',
        'born_amplitude_max_abs_change_over_max|B|': max(float(np.max(np.abs(Eg.b[h] - E.b[h]))) for h in range(16)) / bmax,
        'born_sum_rel_change': float(abs(Eg.bb / E.bb - 1)),
        'class_central_rel_change_eps0..2': [float(abs(c_g[k] - c_phys[k]) / abs(c_phys[k])) for k in range(3)],
        'class_D_rel_change_eps0..2': [float(abs(d_g[k] - d_phys[k]) / abs(d_phys[k])) for k in range(3)]}
    rep['events'][evn] = r
json.dump(rep, open(out, 'w'), indent=1, sort_keys=True)
open(out, 'a').write('\n')
json.dump({k: round(v, 2) for k, v in tim.items()}, open(out + '.timings.json', 'w'), indent=1)
print(json.dumps(rep['events'], indent=1))
