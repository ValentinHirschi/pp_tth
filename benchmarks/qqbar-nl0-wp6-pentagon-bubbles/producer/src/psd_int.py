"""R-PSD: integrate a generated package (pylink, QMC korobov3, 4 CPU threads) at the kinematics and numerator
coefficients of an export.py JSON (any graph/event sharing the package's propagators and powers).
Usage (pySecDec venv python): python -B psd_int.py PKGDIR NAME EXPORT.json OUT.json EPSREL MAXEVAL [DEFMAX [MINN]]
Output: pySecDec's series {order: [value, error]} in its own convention (conversion in compare_wp6.py), CPU (rusage)."""
import ast, json, os, resource, sys, time
from pySecDec.integral_interface import IntegralLibrary

pkgdir, name, ej, out, epsrel, maxeval = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), int(float(sys.argv[6]))
defmax = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
minn = int(float(sys.argv[8])) if len(sys.argv) > 8 else 10 ** 5   # added 05:3xZ; runs before that used 1e5
exp = json.load(open(ej))
gen = json.load(open(os.path.join(pkgdir, name + '.gen.json')))
g = exp['gram']
real = [g[0][1], g[0][2], g[0][3], g[1][2], g[1][3], g[2][3], exp['mt2']]
cvals = [complex(z[0], z[1]) for term in exp['numerator'] for z in term['eps_poly']]
assert len(cvals) == len(gen['complex_parameters'])
gp = [p['power'] for p in exp['props']]
assert [('%d+eps' % n if a else str(n)) for n, a in gp] == gen['powers'], 'export powers differ from the package'
t0 = time.time()
lib = IntegralLibrary(os.path.join(pkgdir, name, name + '_pylink.so'))
lib.use_Qmc(transform='korobov3', epsrel=epsrel, epsabs=1e-30, maxeval=maxeval, cputhreads=4, minn=minn, verbosity=0)
res = lib(real_parameters=real, complex_parameters=cvals, number_of_presamples=10 ** 5, deformation_parameters_maximum=defmax,
          epsrel=epsrel, epsabs=1e-30, maxeval=maxeval, verbose=False, format='json')
raw = res[2] if isinstance(res, tuple) else res
data = json.loads(raw) if isinstance(raw, str) else raw
sums = data['sums']
nm = next(iter(sums))
ser = {}
for k, v in sums[nm].items():
    kk = ast.literal_eval(k) if isinstance(k, str) and k.startswith('(') else k
    n = kk[0] if isinstance(kk, (tuple, list)) else int(str(kk).split('^')[-1])
    val, err = v
    val = complex(*val) if isinstance(val, list) else complex(val)
    err = complex(*err) if isinstance(err, list) else complex(err)
    ser[n] = [[val.real, val.imag], [err.real, err.imag]]
ru = resource.getrusage(resource.RUSAGE_SELF)
rec = dict(package=name, export=os.path.basename(ej), graph=exp['graph'], event=exp['event'], kind=exp['kind'], epsrel=epsrel, maxeval=maxeval,
           defmax=defmax, minn=minn, series={str(n): ser[n] for n in sorted(ser)}, wall_s=time.time() - t0, cpu_s=ru.ru_utime + ru.ru_stime)
with open(out, 'x') as f:
    json.dump(rec, f, indent=1)
print(json.dumps(rec['series']), 'cpu', rec['cpu_s'])
