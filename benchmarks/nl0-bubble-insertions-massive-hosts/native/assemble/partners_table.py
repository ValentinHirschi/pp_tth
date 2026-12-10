"""Collect every evaluation of the 54 light-quark partners (full colour, per light flavour, raw, mu^2 = 1 GeV^2,
eps^-3..eps^1 as complex numbers) and their mutual agreement:
  public split (R-public), public totals (S+L, 2Re at 500 GeV, mu = m_t), bub54 pilot, 3G6 pilot,
  engine B (central + 2 variants), engine 2 (central + v2), engine-2 closed-form self energies.
Writes out/partners-table.json."""
import glob
import gzip
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.normpath(os.path.join(HERE, '..'))
REPO = os.path.normpath(os.path.join(D, '..', '..', '..'))
sys.path.insert(0, HERE)
import laurent as Lr  # noqa: E402

EVS = ('archived500', 'authors1tev')
ORDERS = (-3, -2, -1, 0, 1)
PUB_QQ = 'benchmarks/qqbar-topline-eight-bubble/results.json'
PUB_GG = 'benchmarks/two-loop-gg-short-light-union.json.gz'
BUB54 = 'checks/native-campaign/gg-bub54-Qnzx8X50/results/results.json'
G3G6 = 'checks/native-campaign/qq-topside-3g6-b55bdb2f/out/results.json'
MT = {'archived500': 173.3, 'authors1tev': None}


def cx(v):
    return complex(v[0], v[1])


def ser(d, key=None):
    return {int(k): cx(v) for k, v in d.items() if int(k) in ORDERS}


def unc(d):
    return {int(k): (v[2], v[3]) for k, v in d.items() if int(k) in ORDERS and len(v) >= 4}


def load():
    G = json.load(open(os.path.join(D, 'inputs', 'wp2-graphs.json')))['graphs']
    partners = {}
    for g in G:
        partners.setdefault((g['channel'], g['partner']), {'mode': g['mode'], 'n_points': g['n_points'],
                                                           'family': g['fixed_family'], 'graphs': []})
        partners[(g['channel'], g['partner'])]['graphs'].append(g['name'])
    return G, partners


def main():
    G, partners = load()
    pubqq = json.load(open(os.path.join(REPO, PUB_QQ)))['results']
    pubgg = json.load(gzip.open(os.path.join(REPO, PUB_GG)))
    pubgg_by = {v['name']: v for p in ('short', 'factorized') for v in pubgg[p].values()}
    bub = json.load(open(os.path.join(REPO, BUB54)))['results']['raw_mu2=1']
    g36 = json.load(open(os.path.join(REPO, G3G6)))
    out = {}
    for (ch, nm), info in sorted(partners.items()):
        rec = {'mode': info['mode'], 'family': info['family'], 'n_points': info['n_points'], 'graphs': info['graphs'],
               'events': {}}
        for ev in EVS:
            E = {}
            # engine B
            f = os.path.join(D, 'out', 'partners', '%s--%s--%s.json' % (ev, ch, nm))
            if os.path.exists(f):
                b = json.load(open(f))
                if b['type'] == 'abelian':
                    cs = b['colour_split']
                    fac = sum(cs.values())
                    E['colour_split_tree'] = cs
                else:
                    fac = 1.0
                for part in ('metric', 'long'):
                    E['B_' + part] = {k: v * fac for k, v in ser(b['parts'][part]['central']).items()}
                    E['B_' + part + '_spread'] = {k: max(abs(cx(b['parts'][part][var][str(k)]) * fac - E['B_' + part][k])
                                                         for var in ('gridN400', 'lam07')) for k in ORDERS}
                E['B_worst_imF'] = max(v['worst_imF_over_absF'] for v in b['diag'].values())
            # engine 2
            f2 = os.path.join(D, 'out', 'engine2', '%s--%s--%s--central.json' % (ev, ch, nm))
            if os.path.exists(f2):
                a = json.load(open(f2))
                E['E2_host_check'] = a['host_check']
                for part in ('metric', 'long'):
                    E['E2_' + part] = ser(a[part])
                f3 = f2.replace('--central', '--v2')
                if os.path.exists(f3):
                    a3 = json.load(open(f3))
                    for part in ('metric', 'long'):
                        E['E2_' + part + '_spread'] = {k: abs(cx(a3[part][str(k)]) - E['E2_' + part][k]) for k in ORDERS}
            # pilots / public
            if info['mode'] == 'R-public':
                key = [k for k in pubqq[ev]['raw_mu2=1'] if k.split()[0] == nm][0]
                P = pubqq[ev]['raw_mu2=1'][key]
                for part in ('metric', 'long'):
                    E['pub_' + part] = ser(P['full_colour_' + part])
                    E['pub_' + part + '_unc'] = unc(P['full_colour_' + part])
                    E['pub_CF_' + part] = ser(P['CF_' + part])
                    if 'mCA2_' + part in P:
                        E['pub_mCA2_' + part] = ser(P['mCA2_' + part])
            if info['mode'] == 'S+L' and ev == 'archived500':
                v = pubgg_by[nm]
                E['pubtot_raw_mut_2Re'] = {k - 4: float(x) for k, x in enumerate(v['raw'])}
            if info['mode'] == 'R-pilot' and nm in bub.get(nm, {}) or (info['mode'] == 'R-pilot' and nm in bub):
                if ev == 'archived500':
                    for part in ('metric', 'long'):
                        E['bub54_' + part] = ser(bub[nm][part])
                        E['bub54_' + part + '_unc'] = unc(bub[nm][part])
            if info['mode'] == 'R-pilot' and nm not in bub:
                GG = g36[ch][ev]['raw_mu2=1']['graphs']
                k = [x for x in GG if x.split()[0] == nm]
                if k:
                    for part in ('metric', 'long'):
                        E['g3g6_' + part] = ser(GG[k[0]][part])
                        E['g3g6_' + part + '_unc'] = unc(GG[k[0]][part])
            rec['events'][ev] = E
        out['%s:%s' % (ch, nm)] = rec
    # closed-form self energies (engine 2, separate script)
    se = json.load(open(os.path.join(D, 'out', 'engine2', 'se_closed.json')))
    for ev in EVS:
        for nm, v in se[ev].items():
            ch = 'qq' if len(nm) == 4 else 'gg'
            E = out['%s:%s' % (ch, nm)]['events'][ev]
            for part in ('metric', 'long'):
                E['SE2F1_' + part] = ser(v[part])
    json.dump(out, open(os.path.join(D, 'out', 'partners-table.json'), 'w'),
              default=lambda z: [z.real, z.imag] if isinstance(z, complex) else z, indent=0)
    return out


def rel(a, b, k, scale=None):
    sc = scale if scale is not None else abs(b[k])
    return abs(a[k] - b[k]) / sc if sc > 0 else float('nan')


def report(out):
    worst = {}
    for key, rec in out.items():
        for ev, E in rec['events'].items():
            line = []
            for part in ('metric', 'long'):
                # scale: max |value| over eps^-2..eps^0 of the reference at that order
                pairs = []
                ref = E.get('E2_' + part)
                for other in ('B_', 'pub_', 'bub54_', 'g3g6_', 'SE2F1_'):
                    if other + part in E and ref is not None:
                        pairs.append((other.rstrip('_'), E[other + part]))
                if ref is None:
                    continue
                big = max(abs(ref[k]) for k in (-2, -1, 0))
                for (lab, v) in pairs:
                    # orders that vanish analytically (|value| < 1e-12 of the largest) are compared on that scale
                    r = max(abs(v[k] - ref[k]) / (abs(ref[k]) if abs(ref[k]) > 1e-12 * big else big)
                            for k in (-2, -1, 0))
                    worst.setdefault((rec['mode'], lab, part), []).append((r, key, ev))
                    line.append('%s/%s %.0e' % (lab, part[0], r))
            print(key, ev, rec['mode'], ' '.join(line))
    print('\nworst per (mode, comparison vs engine 2, part), eps^-2..eps^0 relative:')
    for k, v in sorted(worst.items()):
        v.sort()
        print(k, '%.1e' % v[-1][0], v[-1][1], v[-1][2], 'n=%d' % len(v))


if __name__ == '__main__':
    report(main())
