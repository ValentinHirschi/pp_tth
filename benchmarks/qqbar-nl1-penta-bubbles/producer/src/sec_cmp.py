"""Diagnostic: compare one sector's values across runs (relative to the D108 int n40 total scale).
Usage: sec_cmp.py SECTOR REF.json RUN.json ..."""
import json, sys
import numpy as np
SCALE = 74667.28589071619


def sec(f, k):
    d = json.load(open(f))
    ps = d['diag']['per_sector']
    for s in ps:
        if s['diag'].get('index') == k:
            return np.array([complex(*x) for x in s['values']])
    return np.array([complex(*x) for x in ps[k]['values']])


k = int(sys.argv[1]); ref = sec(sys.argv[2], k)
for f in sys.argv[3:]:
    print('%-50s %.2e' % (f.split('/')[-1], np.max(abs(sec(f, k) - ref)) / SCALE))
