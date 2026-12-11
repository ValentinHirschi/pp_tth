"""Correct the R-PSD exports written by export.py before its fix (06:4xZ): change_basis divided the coefficient of
T = prod (k.p_i)^e (k^2)^j by s^(2(sum e + 2j)) instead of s^(2(sum e + j)), with s^2 = |(p1+p2)^2| = 2|p1.p2|.
So every term with j >= 1 is multiplied here by s^(2j).  New files only (O_EXCL) in runs/export-fixed/, same basenames.
Check: the corrected polynomial against ctrl_pb.numerator_fn (D = 4, unchanged) at k = 0, the soft points -q_X and
3 random k, for each (graph, event) source.
Usage: python -B fix_export.py   (uv python with numpy)"""
import glob, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W6 = os.path.dirname(HERE)
WD = os.path.dirname(W6)
sys.path.insert(0, os.path.join(WD, 'src'))
sys.path.insert(0, os.path.join(WD, 'kernel'))
import amp_pb as A          # noqa: E402
import run_pb as R          # noqa: E402
import ctrl_pb as C         # noqa: E402

ETA = np.diag([1.0, -1.0, -1.0, -1.0])
os.makedirs(os.path.join(W6, 'runs', 'export-fixed'), exist_ok=True)
checks = {}
for f in sorted(glob.glob(os.path.join(W6, 'runs', 'export', '*.json'))):
    e = json.load(open(f))
    s2 = abs(2 * e['gram'][0][1])
    for t in e['numerator']:
        fac = s2 ** t['kk']
        t['eps_poly'] = [[z[0] * fac, z[1] * fac] for z in t['eps_poly']]
    e['fix'] = dict(what='k^2 terms multiplied by s^(2j), s^2 = 2|p1.p2| = %r (export.py change_basis unscaling bug)' % s2, source=os.path.basename(f))
    key = (e['graph'], e['event'])
    if key not in checks:
        P, m = R.event(e['event'])
        b = A.build(R.routes()[e['graph']], P, m, 'int')
        N4 = C.numerator_fn(b, 4)
        ps = [np.asarray(b['K'][x], float) for x in ('p1', 'p2', 'p3', 'p4')]

        def Ne(kv):
            kp = [kv @ ETA @ p for p in ps]
            kk = kv @ ETA @ kv
            out = 0
            for t in e['numerator']:
                v = complex(*t['eps_poly'][0])
                for i, ex in enumerate(t['kp']):
                    v *= kp[i] ** ex
                out += v * kk ** t['kk']
            return out
        pts = [np.zeros(4)] + [-np.asarray(p['q'], float) for p in b['props']] + list(np.random.default_rng(5).normal(size=(3, 4)) * 150)
        vals = [(Ne(k), N4(k)) for k in pts]
        rel = max(abs(a - b) for a, b in vals) / max(abs(b) for _, b in vals)   # relative to the largest |N| (N vanishes at one soft point)
        checks[key] = rel
        print(key, 'max rel |export_fixed - ctrl N4| over', len(pts), 'points:', rel)
    e['fix']['check_max_rel_vs_ctrl_numerator_D4'] = checks[key]
    out = os.path.join(W6, 'runs', 'export-fixed', os.path.basename(f))
    if not os.path.exists(out):      # first run (06:5xZ) wrote the files with a check field of inf (division by an exact zero); content identical
        with open(out, 'x') as g:
            json.dump(e, g, indent=1)
json.dump({'%s|%s' % k: v for k, v in checks.items()}, open(os.path.join(W6, 'runs', 'export-fixed', 'CHECK-vs-ctrl-numerator.json'), 'x'), indent=1)
assert max(checks.values()) < 1e-8, checks
print('ok', checks)
