#!/usr/bin/env python3
# redacted copy (sha256 of the original: 1d390edb24e65ccccb01ecb64487b330f2478c9fd94593c775b9072b3b306f83); redaction rule: a path under a private file-system root -> '<private path>' | the reviewer's private working directory name -> '<review directory>' | the reviewer's crate name -> '<review crate>' | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>' | the reviewer's two-letter account label -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at ' | the reviewer's literal privacy-scan pattern -> a description
"""reviewer review comparison (verification only): producer per-graph charts vs the reviewer's assembled values, with the
pre-registered PASS/MARGINAL/FAIL rule, the flipped-sign hypothesis, structural checks on the producer's values
(bubble relation, chart transport, near-cancellation rule) and the negative controls.
usage: compare.py PRODUCER_RECORD MINE_ASSEMBLED.json [MINE_NC.json ...] --out OUT.json"""
import json, math, sys, cmath

ORD = [-4, -3, -2, -1, 0]
PARTS = ['metric', 'longitudinal', 'graph']
CH = ['mu2=1|raw', 'mu2=1|exp', 'mu=mt|raw', 'mu=mt|exp']
EG = 0.5772156649015329
MT = {'archived': 173.3, 'authors1tev': 175.00000000000017}


def cz(x):
    return complex(x[0], x[1])


def load_mine(path):
    d = json.load(open(path))
    out = {}
    for h in d['assembled']:
        for g, rec in h['graphs'].items():
            out[(g, h['event'])] = rec
    return out, d


def verdict_entry(p, m, up, um, f):
    s = math.hypot(up, um)
    D = abs(p - m)
    if D <= max(3 * s, f):
        v = 'PASS'
    elif D <= max(10 * s, 10 * f):
        v = 'MARGINAL'
    else:
        v = 'FAIL'
    return v, D, s


def compare_ge(prod, mine, ev, fitrel, sign=1.0):
    """returns per-entry list and summary for one graph-event; sign=-1 tests the flipped hypothesis"""
    entries = []
    for c in CH:
        key = f'{ev}|{c}'
        for part in PARTS:
            pv = prod['charts'][key][part]
            mv = mine['charts'][key][part]
            mvals = {n: cz(mv['value'][str(n)]) for n in ORD}
            Mm = max(abs(x) for x in mvals.values()) or 1e-300
            f = 1e-7 * Mm
            for i, n in enumerate(ORD):
                p = sign * cz(pv['value'][str(n)])
                m = mvals[n]
                up = pv['u_abs'][str(n)]
                um = 3 * mv['u'][i] + fitrel * Mm + 1e-12 * abs(m)
                v, D, s = verdict_entry(p, m, up, um, f)
                entries.append({'chart': c, 'part': part, 'order': n, 'prod': [p.real, p.imag], 'mine': [m.real, m.imag],
                                'u_prod': up, 'u_mine': um, 'Delta': D, 's': s, 'floor': f, 'verdict': v,
                                'abs_mine_over_M': abs(m) / Mm if Mm else 0.0})
    worst = 'PASS'
    for e in entries:
        if e['verdict'] == 'FAIL':
            worst = 'FAIL'
        elif e['verdict'] == 'MARGINAL' and worst == 'PASS':
            worst = 'MARGINAL'
    return entries, worst


def series_mul(a, b, lo=-4, hi=0):
    out = {}
    for n in range(lo, hi + 1):
        out[n] = sum(a.get(i, 0) * b.get(n - i, 0) for i in range(-6, 8))
    return out


def exp_series(l, hi=8):
    return {n: l ** n / math.factorial(n) for n in range(0, hi + 1)}


def relation_series(kind, part, hi=8):
    # (C_A/T_F) c_X / c_q per part, D = 4 - 2 eps (reviewer's derivation; see PREREGISTRATION.md)
    P = {('ghost', 'metric'): (1, 0), ('gluon', 'metric'): (19, -12), ('ghost', 'long'): (2, -2), ('gluon', 'long'): (-22, 14)}[(kind, part)]
    sgn = -1 if part == 'long' else 1
    geo = {n: 1.0 for n in range(0, hi + 1)}
    s = series_mul({0: P[0], 1: P[1]}, geo, 0, hi)
    return {n: -sgn * 3 / 8 * v for n, v in s.items()}


def main():
    a = sys.argv[1:]
    out = a[a.index('--out') + 1]
    prodf, minef = a[0], a[1]
    flagv = {a[i + 1] for i, x in enumerate(a) if x.startswith('--')}
    ncf = [x for x in a[2:] if not x.startswith('--') and x not in flagv and '=' in x]
    P = json.load(open(prodf))
    mine, mined = load_mine(minef)
    scope = json.load(open(a[a.index('--scope') + 1])) if '--scope' in a else None
    fitrel = json.load(open(a[a.index('--fitrel') + 1])) if '--fitrel' in a else {}
    prod = {(e['graph'], e['event']): e for e in P['per_graph']}
    res = {'graph_events': {}, 'structural': {}, 'controls': {}}
    # ---- structural checks on the producer values (all in-scope graph-events)
    hosts = scope['hosts']
    for h, H in hosts.items():
        for ev in ('archived', 'authors1tev'):
            lq = prod[(h, ev)]
            for kind in ('ghost', 'gluon'):
                g = H[kind][0]
                pe = prod[(g, ev)]
                worst = 0.0
                for c in CH:
                    key = f'{ev}|{c}'
                    for part, rp in (('metric', 'metric'), ('longitudinal', 'long')):
                        rel = relation_series(kind, rp)
                        lqs = {n: cz(lq['charts'][key][part]['value'][str(n)]) for n in ORD}
                        pred = series_mul(lqs, rel)
                        got = {n: cz(pe['charts'][key][part]['value'][str(n)]) for n in ORD}
                        M = max(abs(x) for x in got.values())
                        worst = max(worst, max(abs(pred[n] - got[n]) for n in ORD) / M)
                res['structural'][f'bubble_relation|{g}|{ev}'] = {'max_rel': worst, 'pass': worst <= 1e-12}
            for g in (h, H['ghost'][0], H['gluon'][0]):
                pe = prod[(g, ev)]
                base = pe['charts'][f'{ev}|mu2=1|raw']
                L2 = 2 * math.log(MT[ev] ** 2)
                worst = 0.0
                for c, lam in (('mu2=1|exp', 2 * EG), ('mu=mt|raw', L2), ('mu=mt|exp', L2 + 2 * EG)):
                    for part in PARTS:
                        b = {n: cz(base[part]['value'][str(n)]) for n in ORD}
                        t = series_mul(b, exp_series(lam))
                        got = {n: cz(pe['charts'][f'{ev}|{c}'][part]['value'][str(n)]) for n in ORD}
                        M = max(abs(x) for x in got.values())
                        worst = max(worst, max(abs(t[n] - got[n]) for n in ORD) / M)
                # graph = metric + longitudinal
                gm = 0.0
                for c in CH:
                    ch = pe['charts'][f'{ev}|{c}']
                    M = max(abs(cz(ch['graph']['value'][str(n)])) for n in ORD)
                    gm = max(gm, max(abs(cz(ch['graph']['value'][str(n)]) - cz(ch['metric']['value'][str(n)]) - cz(ch['longitudinal']['value'][str(n)])) for n in ORD) / M)
                # producer's near-cancellation rule recomputed
                labels = []
                for c in ('mu=mt|exp', 'mu=mt|raw'):
                    for part in PARTS:
                        e = pe['charts'][f'{ev}|{c}'][part]
                        c0 = abs(cz(e['value']['0']))
                        U = e['U_abs']
                        R = U / c0 if c0 else float('inf')
                        if R > 1e-3:
                            labels.append({'chart': f'{ev}|{c}', 'part': part, 'U_over_c0': R, 'c0_over_M': c0 / pe['M'], 'U_over_M': U / pe['M'],
                                           'chart_U_over_M_le_1e-3': U / pe['M'] <= 1e-3})
                res['structural'][f'transport|{g}|{ev}'] = {'max_rel': worst, 'pass': worst <= 1e-9, 'graph_eq_metric_plus_long_rel': gm}
                res['structural'][f'near_cancellation_rule|{g}|{ev}'] = labels
    # ---- comparisons
    for (g, ev), m in mine.items():
        if (g, ev) not in prod:
            continue
        pe = prod[(g, ev)]
        if pe.get('charts') is None:
            continue
        fr = fitrel.get(f'{m.get("host", "")}|{ev}', 0.0) if fitrel else 0.0
        fr = fitrel.get(f'{g}|{ev}', fr)
        ent, worst = compare_ge(pe, m, ev, fr)
        entf, worstf = compare_ge(pe, m, ev, fr, sign=-1.0)
        bite = [e for e in entf if e['verdict'] == 'FAIL' and abs(complex(*e['mine'])) > 10 * e['s']]
        mx = max(ent, key=lambda e: e['Delta'] / max(e['s'], e['floor']))
        res['graph_events'][f'{g}|{ev}'] = {
            'verdict': worst, 'n_entries': len(ent),
            'n_pass': sum(e['verdict'] == 'PASS' for e in ent), 'n_marginal': sum(e['verdict'] == 'MARGINAL' for e in ent),
            'n_fail': sum(e['verdict'] == 'FAIL' for e in ent),
            'max_Delta_over_s': max(e['Delta'] / e['s'] for e in ent),
            'max_Delta_over_max_s_floor': mx['Delta'] / max(mx['s'], mx['floor']),
            'max_Delta_over_u_prod': max(e['Delta'] / e['u_prod'] for e in ent if e['u_prod'] > 0),
            'frac_u_mine_gt_u_prod': sum(e['u_mine'] > e['u_prod'] for e in ent) / len(ent),
            'u_prod_understated_entries': [e for e in ent if e['Delta'] > max(3 * e['s'], e['floor']) and e['Delta'] > 3 * e['u_mine']],
            'u_prod_understated_literal_rule_entries': [{k: e[k] for k in ('chart', 'part', 'order', 'Delta', 'u_prod', 'u_mine', 'floor', 'mine', 'prod')}
                                                        for e in ent if e['Delta'] > 3 * e['s'] and e['Delta'] > 3 * e['u_mine']],
            'mine_long_eps-3_over_M_long': max(abs(complex(*e['mine'])) for e in ent if e['part'] == 'longitudinal' and e['order'] == -3) /
                                           max([1e-300] + [abs(complex(*e['mine'])) for e in ent if e['part'] == 'longitudinal']),
            'flipped_hypothesis_fails': worstf == 'FAIL', 'flipped_biting_entries': len(bite),
            'sign_confirmed': worst == 'PASS' and len(bite) > 0 or (worst == 'MARGINAL' and len(bite) > 0),
            'marginal_entries': [e for e in ent if e['verdict'] == 'MARGINAL'],
            'fail_entries': [e for e in ent if e['verdict'] == 'FAIL'][:20],
            'c0_over_M_mine': {f'{c}|{part}': abs(complex(*[e for e in ent if e['chart'] == c and e['part'] == part and e['order'] == 0][0]['mine'])) /
                               max([1e-300] + [abs(complex(*e['mine'])) for e in ent if e['chart'] == c and e['part'] == part])
                               for c in ('mu=mt|exp', 'mu=mt|raw') for part in PARTS},
            'entries': ent}
    # ---- negative controls (each file: assembled values of a deliberately wrong computation)
    for f in ncf:
        name, path = f.split('=', 1)
        ncm, _ = load_mine(path)
        r = {}
        for (g, ev), m in ncm.items():
            pe = prod.get((g, ev))
            if pe is None or pe.get('charts') is None:
                continue
            ent, worst = compare_ge(pe, m, ev, 0.0)
            r[f'{g}|{ev}'] = {'verdict': worst, 'n_fail': sum(e['verdict'] == 'FAIL' for e in ent),
                              'max_Delta_over_s': max(e['Delta'] / e['s'] for e in ent)}
        res['controls'][name] = {'per_graph_event': r, 'bites_everywhere': all(v['verdict'] == 'FAIL' for v in r.values()) and len(r) > 0}
    json.dump(res, open(out, 'w'), indent=1)
    for k, v in sorted(res['graph_events'].items()):
        print(k, v['verdict'], 'pass/marg/fail', v['n_pass'], v['n_marginal'], v['n_fail'], 'maxD/s %.3g' % v['max_Delta_over_s'],
              'maxD/u_prod %.3g' % v['max_Delta_over_u_prod'], 'flip-fails', v['flipped_hypothesis_fails'], v['flipped_biting_entries'])
    for k, v in res['controls'].items():
        print('control', k, 'bites everywhere:', v['bites_everywhere'], {g: x['verdict'] for g, x in v['per_graph_event'].items()})
    bad = {k: v for k, v in res['structural'].items() if isinstance(v, dict) and not v['pass']}
    print('structural failures:', bad)


if __name__ == '__main__':
    main()
