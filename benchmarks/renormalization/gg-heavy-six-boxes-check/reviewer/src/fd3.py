"""Five-point stencil at h from displaced reintegrations at +-h, +-2h (2h=H) for a given tag; compares with the analytic
D at the same rule.  Usage: python -B fd3.py OUTDIR EVENT TAG h"""
import json, os, sys
import numpy as np
d, evn, tag, h = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
cz = lambda a: np.array([complex(*x) for x in a])
ld = lambda rel: json.load(open(os.path.join(d, f'{evn}_{tag}_M{rel:+.6g}.json')))
v = {k: cz(ld(k * h)['total']['central']) for k in (-2, -1, 1, 2)}
c3h = (v[1] - v[-1]) / (2 * h); c32h = (v[2] - v[-2]) / (4 * h)
f5 = (v[-2] - 8 * v[-1] + 8 * v[1] - v[2]) / (12 * h)
an = cz(ld(0.0)['total']['D_analytic'])
sc = max(abs(an[0]), abs(an[1]))
out = {'event': evn, 'tag': tag, 'config': ld(0.0)['config'], 'h': h, 'five_point': [[x.real, x.imag] for x in f5], 'analytic': ld(0.0)['total']['D_analytic'],
       'analytic_minus_five_point_over_max|D|_eps0..2': [float(abs(an[k] - f5[k]) / sc) for k in range(3)],
       'central3(h)_minus_five_point_over_max|D|_eps0..2': [float(abs(c3h[k] - f5[k]) / sc) for k in range(3)]}
json.dump(out, open(os.path.join(d, f'fd_{evn}_{tag}.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
