"""Compare a rerun of route A (rerun-values.sh WORKDIR) with the pinned Laurent coefficients of the package
(fixtures/route-a-laurent.json.gz).  Standard library only.  GAUGE-DEPENDENT SUBSET: single graphs.
Usage: python3 -B compare-rerun.py WORKDIR"""
import glob, gzip, json, os, sys

here = os.path.dirname(os.path.abspath(__file__))
fix = json.loads(gzip.open(os.path.join(here, '..', 'fixtures', 'route-a-laurent.json.gz')).read())['entries']
work = sys.argv[1]
worst, n = 0.0, 0
for f in sorted(glob.glob(os.path.join(work, 'runs', 'A', '*.json')) + glob.glob(os.path.join(work, 'eight', 'runs', 'A', '*.json'))):
    x = json.load(open(f))
    tag = os.path.basename(f)[:-5].split('_')[-1]
    key = '%s|%s|%s|%s%s' % (x['graph'], x['event'], x['part'], tag, '|C' if x['conjugated_event'] else '')
    if key not in fix:
        continue
    a = {k: complex(*v) for k, v in x['laurent'].items()}
    b = {k: complex(*v) for k, v in fix[key]['laurent'].items()}
    sc = max(abs(b[k]) for k in b if -3 <= int(k) <= 1)
    d = max(abs(a[k] - b[k]) for k in b if -3 <= int(k) <= 1) / sc
    worst = max(worst, d); n += 1
    print('%-40s max |rerun - pinned| / max |coefficient| = %.2e' % (key, d))
print('%d runs compared; worst %.2e (bit-identical reruns give 0; a different numpy/BLAS may give ~1e-14)' % (n, worst))
