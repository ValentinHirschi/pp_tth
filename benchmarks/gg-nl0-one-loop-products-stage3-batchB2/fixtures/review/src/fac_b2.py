"""B2 variant (PREREG): [gttg] boxes (n = 4, two massless propagators) are skipped here (library route, src/libfac.py) and stored as NaN. omax-3 variant (factor orders eps^-2..eps^3; PREREG addendum 1). B1 variant: a3 = 0 collinear triangles (T09-T12) use src/coll0.py; everything else as in stage 3.
Compute the two loop factors of a graph at an event for a grid setting (c, n or l of evidence/grids.json).
usage: fac.py <event> <graph> <setting>; writes evidence/fac3/<event>/<graph>-<setting>.npz (+ .json meta)"""
import sys, os, time, json, numpy as np; sys.path.insert(0, 'src')
from gg import *
from engine import Numerator, integrate_poly, integrate_coll
from coll0 import classify, integrate_coll0
C0SET = {"c": dict(r=0.2, N=96), "n": dict(r=0.3, N=128), "l": dict(r=0.15, N=96)}
evn, gname, sname = sys.argv[1], sys.argv[2], sys.argv[3]
GR = json.load(open('evidence/grids.json'))
ev = Event(evn); g = Graph(gname); fs = g.factors()
os.makedirs(f'evidence/fac3/{evn}', exist_ok=True)
out = {}; meta = []
for i, f in enumerate(fs):
    t0 = time.time()
    fc = Factor(g, f, ev); num = Numerator(fc.numer, fc.rank); L = fc.loop; n = L.n
    coll = n == 3 and sorted(L.m2.tolist()) == [0.0, 0.0, 1.0] and abs(L.Rij[tuple(k for k in range(3) if L.m2[k] == 0)]) < 1e-9 * np.max(np.abs(L.Rij))
    if n == 4 and int(np.sum(L.m2 == 0)) == 2:
        res = {o: np.full(num.m, np.nan + 0j) for o in range(-2, 4)}; info = {"skipped": "gttg box: library route"}; kind = "gttg box (library route)"; st = None
    elif classify(L) is not None:
        st = C0SET[sname]; res, info = integrate_coll0(L, num, 3, omin=-2, **st); kind = 'coll0 (a3 = 0, analytic moments)'
    elif coll:
        st = GR['collinear triangle (T19-T22)'][sname]
        res, info = integrate_coll(L, num, 3, N=st['N'], kappa=st['kappa'], p=3, omin=-2); kind = 'coll'
    else:
        kind = {2: 'bubble (n=2)', 3: 'triangle (n=3)', 4: 'box (n=4)'}[n]; st = GR[kind][sname]
        res = integrate_poly(L, num, 3, N=st['N'], lam=st['lam'], p=5, omin=-2, chunk=400000); info = {'fit_residual': integrate_poly.last_fit_residual}
    arr = np.array([res[o] for o in range(-2, 4)]).reshape(6, 4 ** len(fc.open), 4, 4)
    out[f'f{i}'] = arr
    meta.append(dict(i=i, n_prop=n, rank=fc.rank, kind=kind, setting=st, open=[[int(v), str(a)] for v, a in fc.open],
                     numerator_fit_resid=num.resid, info=str(info), seconds=time.time() - t0, key=fc.key))
    print(gname, evn, sname, i, kind, 'open', len(fc.open), 'resid %.1e' % max(num.resid.values()), '%.1fs' % (time.time() - t0), flush=True)
np.savez(f'evidence/fac3/{evn}/{gname}-{sname}.npz', **out)
json.dump(meta, open(f'evidence/fac3/{evn}/{gname}-{sname}.json', 'w'), indent=1)
