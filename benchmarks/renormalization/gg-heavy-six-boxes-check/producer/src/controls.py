"""Furry pairs, mass-displaced reintegration, sheet / rational-term / derivative-piece negative controls."""
import json, sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B
from engine import BoxEngine

fx = json.load(open(sys.argv[1])); evn = sys.argv[2]; n = int(sys.argv[3]); lam = float(sys.argv[4]); out = sys.argv[5]
hrel = float(sys.argv[6]) if len(sys.argv) > 6 else 2e-3
e = fx['events'][evn]
ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
E = BoxEngine(ev)
m = ev.m
rep = {'event': evn, 'n': n, 'lam0': lam, 'timings_s': {}}
def tot(M, sheet=-1, which='c', target='B', graphs=None, nn=None):
    tc = np.zeros(B.NORD, complex)
    for g in (graphs or E.graphs):
        c, d = E.graph_series(g, M, nn or n, lam, sheet=sheet)
        tc += E.project(g, c if which == 'c' else d, target)
    return tc
t = time.time()
# Furry: reversed loop orientation, colour-stripped kinematic factors
rev = {}
for g in E.graphs:
    seq = list(g)
    r = ''.join([seq[0]] + seq[1:][::-1])
    rev[g] = r
furry = {}
for g in ['cabH', 'caHb', 'cHab']:
    c1, d1 = E.graph_series(g, m, n, lam)
    c2, d2 = E.graph_series(rev[g], m, n, lam)
    scale = np.max(np.abs(c1[:, :3])); dscale = np.max(np.abs(d1[:, :2]))
    furry[g + '/' + rev[g]] = {
        'max|kin+kin_rev|/max|kin| central eps0..2': float(np.max(np.abs(c1[:, :3] + c2[:, :3])) / scale),
        'max|kin-kin_rev|/max|kin| central (negative control)': float(np.max(np.abs(c1[:, :3] - c2[:, :3])) / scale),
        'max|D+D_rev|/max|D| eps0..1': float(np.max(np.abs(d1[:, :2] + d2[:, :2])) / dscale),
    }
rep['furry'] = furry
# colour: d-part cancels -> sum over pair projects only onto f^{abc}
rep['timings_s']['furry'] = time.time() - t
# central and analytic derivative
t = time.time()
C0 = np.zeros(B.NORD, complex); D0 = np.zeros(B.NORD, complex)
for g in E.graphs:
    c, d = E.graph_series(g, m, n, lam)
    C0 += E.project(g, c); D0 += E.project(g, d) * m
rep['central'] = [[x.real, x.imag] for x in C0]
rep['D_analytic'] = [[x.real, x.imag] for x in D0]
rep['timings_s']['central+D'] = time.time() - t
# mass-displaced reintegration: two 5-point stencils, Richardson
t = time.time()
vals = {}
for k in (-4, -2, -1, 1, 2, 4):
    M = m * (1 + k * hrel)
    vals[k] = tot(M)
def five(h, f):  # f(+-1,+-2 in units of h)
    return (f[-2] - 8 * f[-1] + 8 * f[1] - f[2]) / (12 * h)
d_h = five(hrel, {-2: vals[-2], -1: vals[-1], 1: vals[1], 2: vals[2]})
d_2h = five(2 * hrel, {-2: vals[-4], -1: vals[-2], 1: vals[2], 2: vals[4]})
d_rich = (16 * d_h - d_2h) / 15   # m d/dM since M = m(1+k h): dC/d(M/m)
rep['D_fd_h'] = [[x.real, x.imag] for x in d_h]
rep['D_fd_2h'] = [[x.real, x.imag] for x in d_2h]
rep['D_fd_richardson'] = [[x.real, x.imag] for x in d_rich]
sc = np.max(np.abs(D0[:3]))
rep['D_analytic_vs_fd_rel_eps0..2'] = [float(abs(D0[k] - d_rich[k]) / sc) for k in range(3)]
rep['fd_step_change_rel_eps0..2'] = [float(abs(d_h[k] - d_2h[k]) / sc) for k in range(3)]
rep['hrel'] = hrel
rep['timings_s']['fd_reintegration'] = time.time() - t
# negative controls
t = time.time()
neg = {}
Cs = tot(m, sheet=+1)
neg['wrong_sheet(+i0)_central_rel_shift_eps0..1'] = [float(abs(Cs[k] - C0[k]) / abs(C0[0])) for k in range(2)]
# drop eps-dimensional part of l^2 contraction (rational terms)
saved = {}
for key in list(E.ncache):
    saved[key] = E.ncache[key]
    E.ncache[key] = [(c4, dc4, c2a, 0 * c2b, dc2a, 0 * dc2b) for (c4, dc4, c2a, c2b, dc2a, dc2b) in saved[key]]
Cr = np.zeros(B.NORD, complex); Dr = np.zeros(B.NORD, complex)
for g in E.graphs:
    c, d = E.graph_series(g, m, n, lam)
    Cr += E.project(g, c); Dr += E.project(g, d) * m
E.ncache.update(saved)
neg['drop_eps_dim_rational_central_shift_eps0..2'] = [float(abs(Cr[k] - C0[k]) / abs(C0[0])) for k in range(3)]
neg['drop_eps_dim_rational_D_shift_eps0..1'] = [float(abs(Dr[k] - D0[k]) / abs(D0[0])) for k in range(2)]
# drop numerator mass derivative
for key in list(E.ncache):
    saved[key] = E.ncache[key]
    E.ncache[key] = [(c4, 0 * dc4, c2a, c2b, 0 * dc2a, 0 * dc2b) for (c4, dc4, c2a, c2b, dc2a, dc2b) in saved[key]]
Dn = np.zeros(B.NORD, complex)
for g in E.graphs:
    c, d = E.graph_series(g, m, n, lam)
    Dn += E.project(g, d) * m
E.ncache.update(saved)
neg['drop_numerator_dM_D_shift_eps0..1'] = [float(abs(Dn[k] - D0[k]) / abs(D0[0])) for k in range(2)]
# flip sign of one Furry partner
g = 'cHba'
c, d = E.graph_series(g, m, n, lam)
Cf = C0 - 2 * E.project(g, c)
neg['flip_one_furry_partner_central_shift_eps0'] = float(abs(Cf[0] - C0[0]) / abs(C0[0]))
rep['negative_controls'] = neg
rep['timings_s']['negative_controls'] = time.time() - t
json.dump(rep, open(out, 'w'), indent=1)
print(json.dumps(rep, indent=1))
