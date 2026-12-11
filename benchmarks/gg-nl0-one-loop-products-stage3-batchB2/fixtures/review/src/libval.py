"""PREREG library-route validation: LT / LN vs my engine (integrate_poly / coll0, setting c) for every non-[gttg] factor,
orders eps^-2..eps^0. usage: libval.py -> evidence/libval.json"""
import json, glob, os, numpy as np
out = {}; worst = 0.0
for evn in ('archived', '1TeV'):
    for p in sorted(glob.glob(f'evidence/lib/{evn}/*.npz')):
        g = os.path.basename(p)[:-4]; fe = f'evidence/fac3/{evn}/{g}-c.npz'
        if not os.path.exists(fe): continue
        Lb = np.load(p); E = np.load(fe); M = json.load(open(p[:-4] + '.json')); ME = json.load(open(fe[:-4] + '.json'))
        for i in range(2):
            if 'library' in ME[i]['kind']: continue
            e = E[f'f{i}'][:3]; sc = np.max(np.abs(e))
            r = {rt: [float(np.max(np.abs(Lb[f'f{i}_{rt}'][k] - e[k])) / sc) for k in range(3)] for rt in ('LT', 'LN')}
            out[f'{evn}|{g}|f{i}'] = dict(kind=ME[i]['kind'], rel_by_order=r, key=M[i]['key'])
            worst = max(worst, max(max(v) for v in r.values()))
json.dump(dict(rows=out, worst=worst), open('evidence/libval.json', 'w'), indent=1)
kinds = {}
for k, v in out.items(): kinds.setdefault(v['kind'], []).append(max(max(x) for x in v['rel_by_order'].values()))
for kd, xs in kinds.items(): print('%-40s n %3d max rel %.2e' % (kd, len(xs), max(xs)))
print('worst', worst, 'n', len(out))
