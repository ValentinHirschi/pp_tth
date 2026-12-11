"""Diagnostic: per-sector convergence of a PB_PERSEC=1 run series.  Usage: persec_cmp.py RUN1.json RUN2.json ...
Prints, per sector, max_eps |I_n - I_last| relative to max_eps |I_total_last|, so the sectors that carry the grid
error are visible."""
import json, sys
import numpy as np

runs = [json.load(open(f)) for f in sys.argv[1:]]
V = [[np.array([complex(*x) for x in s['values']]) for s in r['diag']['per_sector']] for r in runs]
tot = sum(V[-1])
scale = np.max(np.abs(tot))
print('npts', [r['npts'] for r in runs], 'scale', scale)
for k, s in enumerate(runs[-1]['diag']['per_sector']):
    d = [np.max(np.abs(V[i][k] - V[-1][k])) / scale for i in range(len(runs) - 1)]
    print('%2d l=%d minF %.3g  |I|/scale %.3g  diffs %s' % (k, s['l'], s['diag']['min_absF'], np.max(np.abs(V[-1][k])) / scale,
                                                         ' '.join('%.2e' % x for x in d)))
for i in range(len(runs) - 1):
    print('total diff n%d vs n%d: %.3e' % (runs[i]['npts'], runs[-1]['npts'], np.max(np.abs(sum(V[i]) - tot)) / scale))
