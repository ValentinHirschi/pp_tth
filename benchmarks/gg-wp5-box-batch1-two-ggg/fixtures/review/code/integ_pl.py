"""Thin pySecDec driver (pylink / IntegralLibrary, QMC on CPU) for one fitted host numerator and its class template.
(disteval was abandoned: its worker rejects parameter messages with more than ~31 real parameters.)
usage: integ_pl.py FIT.json OUTDIR EPSREL WALL_LIMIT_S CPUTHREADS [DEFMAX]
Writes OUTDIR/<fitname>[_dXX].psd.json with the raw pySecDec series J (orders -> [re, im], err [re, im])."""
import sys, os, json, time
from pySecDec.integral_interface import IntegralLibrary
fitf, outdir, epsrel, wall, nth = sys.argv[1:6]
defmax = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
fit = json.load(open(fitf))
PSD = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'psd')
name = '%s_%s' % (fit['cls'], fit['part'] if fit['part'] == 'metric' else 'longs')
meta = json.load(open(os.path.join(PSD, name + '.meta.json')))
vals = [fit['kin'][k] for k in meta['kin_params']]
n = len(fit['monomials'])
dropped_rel = 0.0
if fit['part'] == 'metric':
    assert meta['monomials'] == fit['monomials']
    vals += list(fit['a'])
else:
    sup = meta['support']
    assert [fit['monomials'][i] for i in sup] == meta['monomials']
    cmax = max(abs(x) for x in fit['a'])
    dropped_rel = max([abs(x) for i, x in enumerate(fit['a']) if i not in set(sup)] + [0.0]) / cmax
    assert dropped_rel < 1e-9, dropped_rel
    vals += [fit['a'][i] for i in sup]
if fit['part'] == 'metric':
    vals += list(fit['b'])
assert len(vals) == len(meta['kin_params']) + len(meta['coefficient_params'])
lib = IntegralLibrary(os.path.join(PSD, name, name + '_pylink.so'))
lib.use_Qmc(transform='korobov3', cputhreads=int(nth), verbosity=1, minn=10 ** 4, epsrel=float(epsrel), epsabs=1e-30)
t0 = time.time()
res = lib(real_parameters=vals, epsrel=float(epsrel), epsabs=1e-30, wall_clock_limit=float(wall),
          deformation_parameters_maximum=defmax, verbose=True, format='json')
wall_s = time.time() - t0
d = res[2]
ser = list(d['sums'].values())[0]          # {(order,): (value complex, error complex)}
base = os.path.basename(fitf)[:-5] + ('' if defmax == 1.0 else '_d%g' % defmax)
out = dict(fit=os.path.basename(fitf), package=name, dropped_coefficient_max_rel=dropped_rel, interface='pylink Qmc korobov3', epsrel=float(epsrel),
           wall_limit=float(wall), deformation_parameters_maximum=defmax, wall_s=wall_s,
           J={str(k[0]): [complex(v[0]).real, complex(v[0]).imag] for k, v in ser.items()},
           J_err={str(k[0]): [complex(v[1]).real, complex(v[1]).imag] for k, v in ser.items()})
with open(os.path.join(outdir, base + '.psd.json'), 'x') as f:
    json.dump(out, f, indent=0)
print('done', base, 'wall %.1f' % wall_s, out['J'], out['J_err'], flush=True)
