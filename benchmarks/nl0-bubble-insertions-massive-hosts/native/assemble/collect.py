"""Gather the evaluations into the package fixtures (no computation): engine B, engine 2 (central, v2, integer power),
closed-form self energies, the direct gluon-/ghost-loop evaluation, integer-power library controls, pilot extracts,
and the graph list.  usage: python -B collect.py <package dir>"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.normpath(os.path.join(HERE, '..'))
REPO = os.path.normpath(os.path.join(D, '..', '..', '..'))
EVS = ('archived500', 'authors1tev')
ORD = ('-3', '-2', '-1', '0', '1')
BUB54 = 'checks/native-campaign/gg-bub54-Qnzx8X50/results/results.json'
G3G6 = 'checks/native-campaign/qq-topside-3g6-b55bdb2f/out/results.json'
REVIEW160 = 'checks/native-campaign/post-maintenance-20261209T0909Z/milestones/qqbar-topside-three-gluon-six-independent.json'
REVIEW164 = 'checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-light-bubble-three-point54-independent.json'


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def ser(d, n=2):
    return {k: [float(x) for x in d[k][:n]] for k in ORD if k in d}


def main():
    pkg = sys.argv[1]
    os.makedirs(os.path.join(pkg, 'fixtures'), exist_ok=True)
    G = json.load(open(os.path.join(D, 'inputs', 'wp2-graphs.json')))
    keep = ('name', 'id', 'channel', 'bubble', 'partner', 'partner_id', 'fixed_family', 'cross_family', 'mode', 'host',
            'host_legs', 'n_points', 'ir_class')
    graphs = [{k: g[k] for k in keep} for g in G['graphs']]
    partners = {}
    sources = {}
    for g in graphs:
        partners.setdefault('%s:%s' % (g['channel'], g['partner']), {'family': g['fixed_family'], 'mode': g['mode'],
                                                                     'id': g['partner_id'], 'events': {}})
    for key, P in partners.items():
        ch, nm = key.split(':')
        for ev in EVS:
            E = {}
            f = os.path.join(D, 'out', 'partners', '%s--%s--%s.json' % (ev, ch, nm))
            if os.path.exists(f):
                b = json.load(open(f))
                P['kind'] = b['type'] if b['type'] == 'abelian' else None
                if b['type'] == 'abelian':
                    P['colour_split_tree'] = b['colour_split']
                    fac = sum(b['colour_split'].values())
                    for var in ('central', 'gridN400', 'lam07'):
                        E['B_' + var] = {part: {k: [x * fac for x in v] for k, v in ser(b['parts'][part][var]).items()}
                                         for part in ('metric', 'long')}
                    E['B_worst_imF_over_absF'] = max(v['worst_imF_over_absF'] for v in b['diag'].values())
                    fl = os.path.join(D, 'out', 'lambda-scan', '%s--%s--%s.json' % (ev, ch, nm))
                    if os.path.exists(fl):
                        ls = json.load(open(fl))
                        for lk in ls['parts']['metric']:
                            E['B_' + lk.replace('.', 'p')] = {part: {k: [x * fac for x in v] for k, v in
                                                                     ser(ls['parts'][part][lk]).items()}
                                                              for part in ('metric', 'long')}
                        E['B_lambda_scan_imF_over_absF'] = ls['imF']
                        E['B_lambda_scan_cost_s'] = ls.get('cpu_s')
                        sources['lambda-scan/%s--%s--%s.json' % (ev, ch, nm)] = sha(fl)
                    E['B_cost_s'] = {'wall': b['wall_s'], 'cpu': b['cpu_s']}
                    sources['engineB/%s--%s--%s.json' % (ev, ch, nm)] = sha(f)
            for tag in ('central', 'v2', 'int'):
                f2 = os.path.join(D, 'out', 'engine2', '%s--%s--%s--%s.json' % (ev, ch, nm, tag))
                if not os.path.exists(f2):
                    continue
                a = json.load(open(f2))
                E['E2_' + tag] = {part: ser(a[part]) for part in ('metric', 'long')}
                if tag == 'central':
                    P['items'] = a['items']
                    P['kind'] = a['kind']
                    E['E2_host_check'] = a['host_check']
                    E['E2_onshell_flags'] = a['metric_cost']['onshell_flags']
                    E['E2_ysplits'] = a['metric_cost']['ysplits']
                E['E2_%s_cost_s' % tag] = {p: a[p + '_cost']['cpu_s'] for p in ('metric', 'long')}
                sources['engine2/%s--%s--%s--%s.json' % (ev, ch, nm, tag)] = sha(f2)
            P['events'][ev] = E
    se = json.load(open(os.path.join(D, 'out', 'engine2', 'se_closed.json')))
    sources['engine2/se_closed.json'] = sha(os.path.join(D, 'out', 'engine2', 'se_closed.json'))
    for ev in EVS:
        for nm, v in se[ev].items():
            ch = 'qq' if len(nm) == 4 else 'gg'
            partners['%s:%s' % (ch, nm)]['events'][ev]['SE2F1'] = {p: ser(v[p]) for p in ('metric', 'long')}
    # pilots
    bub = json.load(open(os.path.join(REPO, BUB54)))['results']['raw_mu2=1']
    g36 = json.load(open(os.path.join(REPO, G3G6)))
    pilots = {}
    for key, P in partners.items():
        ch, nm = key.split(':')
        if P['mode'] != 'R-pilot':
            continue
        if nm in bub:
            pilots[key] = {'pilot': 'gg-light-bubble-three-point54', 'review': 'task 164: release after fixes; '
                           'the 26 triangles validated (record sha256 %s)' % sha(os.path.join(REPO, REVIEW164)),
                           'status': 'reviewed', 'supported_precision': {'metric': 5e-11, 'long': 4e-8},
                           'events': {'archived500': {p: {k: v for k, v in bub[nm][p].items()}
                                                                            for p in ('metric', 'long')}}}
        else:
            ev_ = {}
            for ev in EVS:
                GG = g36[ch][ev]['raw_mu2=1']['graphs']
                k = [x for x in GG if x.split()[0] == nm]
                assert len(k) == 1 and k[0].split()[1] == P['id'], (key, k)
                ev_[ev] = {p: GG[k[0]][p] for p in ('metric', 'long')}
            pilots[key] = {'pilot': 'qqbar-topside-three-gluon-six (with its gg twins)',
                           'review': 'task 160: release after fixes; all twelve per-graph values confirmed blind '
                                     '(record sha256 %s)' % sha(os.path.join(REPO, REVIEW160)),
                           'status': 'reviewed', 'supported_precision': {'metric': 2e-8, 'long': 2e-8}, 'events': ev_}
    sources['pilot/bub54-results.json'] = sha(os.path.join(REPO, BUB54))
    sources['pilot/3g6-results.json'] = sha(os.path.join(REPO, G3G6))
    sources['review-164-record.json'] = sha(os.path.join(REPO, REVIEW164))
    sources['review-160-record.json'] = sha(os.path.join(REPO, REVIEW160))
    # direct pair evaluation and integer-power library controls
    direct = {}
    for ev in EVS:
        for nm in ('D178', 'D077', 'D182', 'D081'):
            f = os.path.join(D, 'out', 'handcheck', '%s--qq--%s--central.json' % (ev, nm))
            a = json.load(open(f))
            direct.setdefault(ev, {})[nm] = {'bubble': a['bubble'], 'weight': a['weight'], 'items': a['items'],
                                             'host_check': a['host_check'],
                                             'metric': ser(a['metric']), 'long': ser(a['long'])}
            sources['handcheck/%s--qq--%s.json' % (ev, nm)] = sha(f)
    ip = json.load(open(os.path.join(D, 'out', 'controls-intpower.json')))
    sources['controls-intpower.json'] = sha(os.path.join(D, 'out', 'controls-intpower.json'))
    fx = {'schema': 'nl0-bubble-insertions/fixtures/1',
          'note': 'light-quark partner evaluations (full colour, per light flavour, raw measure, mu^2 = 1 GeV^2, '
                  '[Re, Im] of 2 sum B^* M per Laurent order); engine B rows are multiplied back from its colour-stripped '
                  "'tree' normalisation by the exact colour factor",
          'graphs': graphs, 'partners': partners, 'pilots': pilots, 'direct_pair_evaluation': direct,
          'integer_power_controls': ip, 'source_sha256': sources}
    json.dump(fx, open(os.path.join(pkg, 'fixtures', 'evaluations.json'), 'w'), indent=0, sort_keys=True)
    print('partners', len(partners), 'pilots', len(pilots), 'sources', len(sources))


if __name__ == '__main__':
    main()
