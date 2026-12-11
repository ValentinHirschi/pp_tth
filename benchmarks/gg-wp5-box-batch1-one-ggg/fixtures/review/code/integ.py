"""Thin pySecDec driver: integrate one fitted host numerator with its class template package (disteval).
usage: integ.py FIT.json OUTDIR EPSREL TIMEOUT_S   (disteval stderr streamed to OUTDIR/<fit>.disteval.log)
Writes OUTDIR/<fitname>.psd.json with the raw pySecDec series J (orders -> [re, im], err [re, im]) and the inputs."""
import sys, os, json, subprocess, time
fitf, outdir, epsrel, tmo = sys.argv[1:5]
fit = json.load(open(fitf))
PSD = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'psd')
name = '%s_%s' % (fit['cls'], fit['part'])
meta = json.load(open(os.path.join(PSD, name + '.meta.json')))
assert meta['monomials'] == fit['monomials']
args = []
for k in meta['kin_params']:
    args.append('%s=%.17g' % (k, fit['kin'][k]))
n = len(fit['monomials'])
# fit noise of exact zeros (|c| < 1e-10 max|c|, i.e. below the 1e-13 fit residual) is set to 0: the disteval worker's
# parameter parser failed on the long messages containing exponent-form numbers (input parsing failed, first test run)
cmax = max(abs(x) for x in fit['a'] + fit['b'])
clean = lambda x: 0.0 if abs(x) < 1e-10 * cmax else x
nzero = sum(abs(x) < 1e-10 * cmax for x in fit['a'] + (fit['b'] if fit['part'] == 'metric' else []))
for i in range(n):
    args.append('a%d=%.17g' % (i, clean(fit['a'][i])))
if fit['part'] == 'metric':
    for i in range(n):
        args.append('b%d=%.17g' % (i, clean(fit['b'][i])))
assert not any('e' in x.split('=')[1] for x in args), [x for x in args if 'e' in x.split('=')[1]]
assert len(args) == len(meta['kin_params']) + len(meta['coefficient_params'])
cmd = [sys.executable, '-B', '-m', 'pySecDec.disteval', os.path.join(PSD, name, 'disteval', name + '.json'),
       '--epsrel=%s' % epsrel, '--epsabs=1e-30', '--timeout=%s' % tmo, '--format=json'] + args
t0 = time.time()
base = os.path.basename(fitf)[:-5]
with open(os.path.join(outdir, base + '.disteval.log'), 'x') as ferr:
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=ferr, text=True)
wall = time.time() - t0
if p.returncode != 0:
    print('FAILED', base, p.returncode, 'see log', flush=True)
    sys.exit(1)
d = json.loads(p.stdout)
ser = d['sums'][name]
out = dict(fit=os.path.basename(fitf), zeroed_noise_coefficients=nzero, package=name, epsrel=float(epsrel), timeout=float(tmo), wall_s=wall,
           J={str(o[0][0]): o[1] for o in ser}, J_err={str(o[0][0]): o[2] for o in ser})
with open(os.path.join(outdir, base + '.psd.json'), 'x') as f:
    json.dump(out, f, indent=0)
print('done', base, 'wall %.1f' % wall, {k: v for k, v in out['J'].items()}, flush=True)
