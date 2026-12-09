"""Five-point stencils + Richardson from reviewer reintegrations at displaced internal mass.
Usage: python -B fd.py OUTDIR EVENT TAG h1 h2   (reads OUTDIR/{EVENT}_{TAG}_M{+-k*h}.json and _M0.json)"""
import json, sys, os
import numpy as np
d, evn, tag, h1, h2 = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
cz = lambda a: np.array([complex(*x) for x in a])
ld = lambda rel: json.load(open(os.path.join(d, f'{evn}_{tag}_M{rel:+.6g}.json')))
c0 = ld(0.0)
fds = {}
for h in (h1, h2):
    v = {k: cz(ld(k * h)['total']['central']) for k in (-2, -1, 1, 2)}
    fds[h] = (v[-2] - 8 * v[-1] + 8 * v[1] - v[2]) / (12 * h)
r = (h2 / h1) ** 4
rich = (r * fds[h1] - fds[h2]) / (r - 1)
an = cz(c0['total']['D_analytic'])
sc = max(abs(an[0]), abs(an[1]))
out = {'event': evn, 'tag': tag, 'h': [h1, h2], 'fd': {str(h): [[x.real, x.imag] for x in fds[h]] for h in fds},
       'richardson': [[x.real, x.imag] for x in rich], 'analytic': c0['total']['D_analytic'],
       'analytic_minus_richardson_over_max|D|_eps0..2': [float(abs(an[k] - rich[k]) / sc) for k in range(3)],
       'step_change_over_max|D|_eps0..2': [float(abs(fds[h1][k] - fds[h2][k]) / sc) for k in range(3)]}
json.dump(out, open(os.path.join(d, f'fd_{evn}_{tag}.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
