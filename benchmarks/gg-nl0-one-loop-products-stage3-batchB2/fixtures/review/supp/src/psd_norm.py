"""Normalisation / convention check (test package only, no values released): raw box integrals I[mono] from a pySecDec test package
vs the TIRust raw integrals already produced in the parent review (evidence/lib/io/<ev>/<g>/f<i>-tirust.out.json, OneLOop -> raw
with r_Gamma as in src/libfac.py). usage (cwd supp/): psd_norm.py <event> <graph> <spec json>"""
import sys, os, json, numpy as np, mpmath as mp
evn, gname, spec = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3]); os.chdir('..'); sys.path.insert(0, 'src')
from gg import *
from pySecDec.integral_interface import DistevalLibrary
with mp.workdps(40): RG = [complex(x) for x in mp.taylor(lambda e: mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e), 0, 3)]
ev = Event(evn); g = Graph(gname); fs = g.factors()
i = [k for k, f in enumerate(fs) if (lambda L: L.n == 4 and list(L.m2).count(0) == 2)(Factor(g, f, ev).loop)][0]
L = Factor(g, fs[i], ev).loop; rs = [np.array(r, float) for r in L.r]
T = json.load(open(f'evidence/lib/io/{evn}/{gname}/f{i}-tirust.out.json')); Ti = json.load(open(f'evidence/lib/io/{evn}/{gname}/f{i}-tirust.in.json'))
inv = Ti['groups'][0]['rows'][0]['invariants']; s = dict(zip(['s01', 's02', 's03', 's12', 's13', 's23'], inv))
par = {k: s[k] for k in ('s01', 's02', 's03', 's12')}
for jq in (1, 2, 3):
    for a in range(4): par[f'q{jq}{a}'] = float((rs[jq] - rs[0])[a])
for a in range(4): par[f'r0{a}'] = float(rs[0][a])
lib = DistevalLibrary(spec, verbose=True); res = lib(parameters=par, epsrel=float(os.environ.get('PSD_EPSREL', '1e-8')), epsabs=float(os.environ.get('PSD_EPSABS', '1e-30')), format='json'); lib.close()
gr = T['groups'][0]; row = gr['rows'][0]
tir = {}
for b, mom in zip(gr['basis'], row['moments']):
    e = tuple(b) if isinstance(b, (list, tuple)) else tuple(b['exponents']); uv1, ir1, ir2, fin = [complex(*z) for z in mom]
    ser = {-2: ir2, -1: uv1 + ir1, 0: fin}; tir[e] = {o: sum(ser.get(o - k, 0) * RG[k] for k in range(3)) for o in (-2, -1, 0)}
for name, ser in res['integrals'].items():
    m = tuple(int(c) for c in name[1:5]); ps = {int(k[0]): complex(v) for k, (v, e) in ser.items()}
    print(name, 'pattern s01', s['s01'], {o: ('%.3e%+.3ej' % (ps[o].real, ps[o].imag), '%.3e%+.3ej' % (tir[m][o].real, tir[m][o].imag), '%.1e' % (abs(ps[o] - tir[m][o]) / abs(tir[m][o]))) for o in (-2, -1, 0)})
