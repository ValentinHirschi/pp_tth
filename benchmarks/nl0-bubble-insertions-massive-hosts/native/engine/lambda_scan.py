"""Engine B contour-strength scan (review finding: quote the convergence in the deformation strength per event).
usage: lambda_scan.py OUTDIR EVENT NAME[,NAME...]  -> OUTDIR/<event>--<ch>--<name>.json, lam in LAMS at N = 500,
colour 'tree' (multiply by the colour split as in run_partners), raw mu^2 = 1, eps^-3..eps^1, worst Im F/|F|."""
import json
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kin
import graph

LAMS = (0.25, 0.5, 2.0, 4.0)


def main():
    out, evn, names = sys.argv[1], sys.argv[2], sys.argv[3].split(',')
    inv = json.load(open(os.path.join(HERE, '..', 'inputs', 'wp2-graphs.json')))
    chan = {g['partner']: g['channel'] for g in inv['graphs']}
    evs = kin.load_events()
    os.makedirs(out, exist_ok=True)
    for nm in names:
        ch = chan[nm]
        fn = os.path.join(out, '%s--%s--%s.json' % (evn, ch, nm))
        if os.path.exists(fn):
            continue
        t0 = time.process_time()
        ev = kin.Event(evs[evn], ch)
        p = graph.parse(graph.load_routes(ch)[0][nm], ch)
        rec = {'name': nm, 'channel': ch, 'event': evn, 'N': 500, 'parts': {}, 'imF': {}}
        for part in ('metric', 'long'):
            rec['parts'][part] = {}
            for lam in LAMS:
                v, d = graph.evaluate(p, ev, part, colour='tree', N=500, lam=lam)
                rec['parts'][part]['lam%g' % lam] = {str(k): [v.coeff(k).real, v.coeff(k).imag] for k in range(-3, 2)}
                rec['imF']['%s/lam%g' % (part, lam)] = d['worst_imF_over_absF']
        rec['cpu_s'] = time.process_time() - t0
        json.dump(rec, open(fn, 'w'), indent=0)
        print(evn, nm, '%.1fs' % rec['cpu_s'], flush=True)


if __name__ == '__main__':
    main()
