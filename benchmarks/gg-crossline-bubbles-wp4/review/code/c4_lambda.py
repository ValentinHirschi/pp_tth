"""C4 (pre-registered): lambda / resolution / method spreads from the producer's own run files, per graph, with the
producer's measure (max over events, charts, parts, orders of |X - primary| / S, S = max |primary coefficient| per
(event, chart, part); primary = highres A-reduced).  usage: python3 -I -B c4_lambda.py RUNS MILESTONE OUT.json"""
import json, sys, os
RUNS, MS, OUT = sys.argv[1:4]
ms = json.load(open(MS))
ORD = range(-4, 1)


def vals(d, ev, meth):
    try:
        V = d[ev]['methods'][meth]['values']
    except KeyError:
        return None
    return {(b, k.split('|', 1)[1], p): {o: complex(a, c) for o, a, c in zip(s['orders'], s['two_re'], s['two_im'])}
            for b, ch in V.items() for k, ps in ch.items() for p, s in ps.items()}


def spread(X, Pm, bub):
    worst = 0.0; at = None
    for key, pr in Pm.items():
        if key[0] != bub or X is None or key not in X:
            continue
        S = max(abs(pr[o]) for o in ORD)
        if S == 0:
            S = max(abs(Pm[(key[0], key[1], 'graph')][o]) for o in ORD)
        r = max(abs(X[key][o] - pr[o]) for o in ORD) / S
        if r > worst:
            worst, at = r, key
    return worst, at


out = {}
for g in ms['graphs']:
    h, bub = g['host'], g['bubble']
    files = {k: os.path.join(RUNS, '%s-%s.json' % (h, k)) for k in ('highres', 'nominal', 'lam4', 'lam12', 'lam4-highres', 'lastset')}
    D = {k: json.load(open(f)) for k, f in files.items() if os.path.exists(f)}
    rec = {}
    for ev in ('archived', 'authors1tev'):
        P = vals(D['highres'], ev, 'A-reduced')
        cand = {'nominal_A-reduced': vals(D['nominal'], ev, 'A-reduced'),
                'highres_A-direct': vals(D['highres'], ev, 'A-direct'),
                'highres_B-reduced': vals(D['highres'], ev, 'B-reduced'),
                'nominal_A-direct': vals(D['nominal'], ev, 'A-direct'),
                'nominal_B-reduced': vals(D['nominal'], ev, 'B-reduced')}
        for k in ('lam4', 'lam12', 'lam4-highres', 'lastset'):
            if k in D:
                cand[k + '_A-reduced'] = vals(D[k], ev, 'A-reduced')
                cand[k + '_A-direct'] = vals(D[k], ev, 'A-direct')
        for name, X in cand.items():
            if X is None:
                continue
            w, at = spread(X, P, bub)
            rec['%s|%s' % (ev, name)] = dict(spread=w, at=list(at) if at else None)
    u = g['uncertainty_relative_to_max_coefficient']
    incl = {k: v['spread'] for k, v in rec.items() if not (k.split('|')[1].startswith('lam4_'))}
    excl = {k: v['spread'] for k, v in rec.items() if k.split('|')[1].startswith('lam4_')}
    mx_incl = max(incl.values()) if incl else 0.0
    out[g['graph']] = dict(host=h, bubble=bub, u_quoted=u, spreads=rec,
                           max_spread_excluding_nominal_lam4=mx_incl,
                           max_nominal_lam4_spread=max(excl.values()) if excl else None,
                           u_covers_included_spreads=bool(u >= mx_incl * (1 - 1e-9)))
    print(g['graph'], h, '%.2e' % u, 'max(incl) %.2e' % mx_incl, 'lam4nominal %s' % ('%.2e' % max(excl.values()) if excl else '-'),
          out[g['graph']]['u_covers_included_spreads'])
with open(OUT, 'x') as f:
    json.dump(out, f, indent=1)
