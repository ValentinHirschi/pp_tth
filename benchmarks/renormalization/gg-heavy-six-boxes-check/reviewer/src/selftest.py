"""Reviewer self-tests: Clifford, colour, Born Ward identity, Born norm vs native, simplex volume, scalar control."""
import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import rev as R
fx = json.load(open(sys.argv[1]))
inp = json.load(open('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json'))
out = {'clifford_6d_max_err': R.check_clifford()}
# colour: f antisymmetric and [T^a,T^b] = i f T^c
comm = np.einsum('aij,bjk->abik', R.T, R.T) - np.einsum('bij,ajk->abik', R.T, R.T)
out['colour_commutator_err'] = float(np.max(np.abs(comm - 1j * R.CB['f'])))
for evn, e in fx['events'].items():
    ev = R.Ev(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
    _, norm, _ = R.setup(ev)
    natb = inp['native'][evn]['born_spin_colour_sum']
    # Ward: e1 -> p1
    w = 0; sc = 0
    for e2 in ev.pols2:
        for e1, acc in ((ev.p1 / np.linalg.norm(ev.p1[1:]), 'w'), (ev.pols1[0], 'n')):
            Bd = R.born_dirac(ev, e1, e2, ev.m)
            v = sum((R.ov(R.CB[k1], R.CB[k2]) * R.spin_trace(ev, Bd[k1], Bd[k2])).real for k1 in Bd for k2 in Bd)
            if acc == 'w':
                w += v
            else:
                sc += v
    w = abs(w) / sc
    # colour-orthogonal pieces: symmetric {T^a,T^b} and f^{abc}T^c Dirac structures must vanish sandwiched
    sym = anti = 0
    for e2 in ev.pols2:
        Bd = R.born_dirac(ev, ev.p1 / np.linalg.norm(ev.p1[1:]), e2, ev.m)
        Bn = R.born_dirac(ev, ev.pols1[0], e2, ev.m)
        st = lambda G: R.spin_trace(ev, G, G).real
        sym = max(sym, abs(st(Bd['ab'] + Bd['ba'])) / st(Bn['ab'] + Bn['ba']))
        anti = max(anti, abs(st(0.5j * (Bd['ab'] - Bd['ba']) + Bd['f'])) / st(0.5j * (Bn['ab'] - Bn['ba']) + Bn['f']))
    hel = R.Ev(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'], pol='helicity')
    _, normh, _ = R.setup(hel)
    out[evn] = {'born_sum_mine': norm, 'born_sum_native': natb, 'rel': norm / natb - 1, 'ward_colour_summed_|M(e1->p1hat)|^2_over_|M|^2': w, 'ward_sym_sq_ratio': sym, 'ward_fT_sq_ratio': anti,
                'helicity_vs_linear_basis_norm_rel': normh / norm - 1,
                'Q2_over_m2': ev.Q2 / ev.m ** 2, 's_over_4m2': ev.s / (4 * ev.m ** 2)}
    # simplex volume and a scalar box control via the same integrator (N0 = 1)
    one = (np.ones((4,) * 4) * 0, np.zeros((4,) * 4), np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4)))
    C0 = np.zeros((4,) * 4); C0[0, 0, 0, 0] = 1  # xh0^4 -> int = 4!*... analytic: int simplex x0^4 = 4!/7! = 1/210
    nums = [(C0, np.zeros((4,) * 4), np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4)))]
    r = [np.zeros(4)] * 4
    I, im = R.integrate(r, 1.0, 1.0, nums, 2, 12, 0.5, 8)
    out[evn]['simplex_x0^4_Delta=1_vs_1/210'] = float(abs(I[0][0][0] - 1 / 210))
print(json.dumps(out, indent=1))
