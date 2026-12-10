"""Engine B production: n_l^1 partner pieces (metric, longitudinal), colour-stripped against the host-removed tree
colour (component 'tree'); the colour structures follow by exact factors (graph.colour_split).
Usage: run_partners.py OUTDIR EVENT NAME[,NAME...]   (channel taken from the inventory)
Writes OUTDIR/<event>--<channel>--<name>.json with raw mu^2 = 1 Laurent coefficients eps^-3..eps^3 for
variants central (N=500, lam=1.0), gridN400 (N=400, lam=1.0), lam07 (N=500, lam=0.7)."""
import json
import os
import sys
import time
import resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kin
import graph
import series as sr

VARIANTS = {'central': (500, 1.0), 'gridN400': (400, 1.0), 'lam07': (500, 0.7)}


def ser(s, lo=-3, hi=3):
    return {str(k): [s.coeff(k).real, s.coeff(k).imag] for k in range(lo, hi + 1)}


def main():
    out, evn, names = sys.argv[1], sys.argv[2], sys.argv[3].split(',')
    inv = json.load(open(os.path.join(HERE, '..', 'inputs', 'wp2-graphs.json')))
    chan = {}
    for g in inv['graphs']:
        chan[g['partner']] = g['channel']
    evs = kin.load_events()
    routes = {}
    for nm in names:
        ch = chan[nm]
        if ch not in routes:
            routes[ch] = graph.load_routes(ch)[0]
        fn = os.path.join(out, '%s--%s--%s.json' % (evn, ch, nm))
        if os.path.exists(fn):
            continue
        t0 = time.time(); c0 = time.process_time()
        ev = kin.Event(evs[evn], ch)
        p = graph.parse(routes[ch][nm], ch)
        rec = dict(name=nm, id=p.id, channel=ch, event=evn, kinds=p.kinds, type=p.type, weight=p.weight,
                   chart='raw_mu2=1', parts={}, diag={})
        if p.type == 'abelian':
            split, Ct, CG = graph.colour_split(p, ev)
            rec['colour_split'] = split
        for part in ('metric', 'long'):
            rec['parts'][part] = {}
            for vn, (N, lam) in VARIANTS.items():
                v, d = graph.evaluate(p, ev, part, colour='tree' if p.type == 'abelian' else 'full', N=N, lam=lam)
                rec['parts'][part][vn] = ser(v)
                rec['diag']['%s/%s' % (part, vn)] = d
        rec['wall_s'] = time.time() - t0
        rec['cpu_s'] = time.process_time() - c0
        rec['maxrss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
        json.dump(rec, open(fn + '.tmp', 'w'), indent=0)
        os.replace(fn + '.tmp', fn)
        print(evn, ch, nm, '%.1fs' % rec['wall_s'], flush=True)


if __name__ == '__main__':
    main()
