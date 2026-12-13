#!/usr/bin/env python3
"""Standalone verifier for benchmarks/gg-bubble-boxes-stage1-14hosts-upgrade (standard library only).

Standalone mode (only the files of this package are needed):
  MANIFEST.sha256, privacy, verbatim labels, the 42 accepted (stable_id, cell) keys with 42/42 wrong-cell
  rejections and the exact colour-zero pattern, all 12,960 entries (exact squared-magnitude test at orders
  -3 and -2 on both u_abs_35d and u_abs_producer_35d, outward binary64 u_abs, exact full = c_AB + c_BA + c_d
  serialization, separate eps^1 label), the four serialized identities (total, colour, partner Ward,
  extended transport over orders -4..+1), the 441-graph impact after-state rebuilt string for string from
  its before-state and replacement rows, and the built-in negative controls.

With-priors mode (automatic when the sibling public packages exist under --repo-root/benchmarks):
  additionally all 7,776 unrounded pulls against benchmarks/bubble-insertions-massive-boxes-stage1, the
  30278e50 before-state, the old public rows, the D0955 31-graph stability diagnostic from
  benchmarks/gg-factorized-top-current/summary.json, the prior keys and colour zeros, and the public
  two-loop graph count (+0 new graphs; 2,251 / 4,482 when the dashboard tallies are present).

Usage: python3 -B verify.py [--repo-root DIR] [--standalone] [--no-negative-controls]
"""
import argparse
import copy
import hashlib
import json
import math
import re
from decimal import Decimal as D, getcontext, localcontext, Inexact, Rounded
from pathlib import Path

getcontext().prec = 100
HERE = Path(__file__).resolve().parent
PKG = 'gg-bubble-boxes-stage1-14hosts-upgrade'
FILES = ('README.md', 'results.json', 'impact_441.json', 'verify.py')
STAGE1 = 'bubble-insertions-massive-boxes-stage1/results.json'
BASELINE = 'gg-wp5-top6-next7-13hosts-remediation/impact_441.json'
DRIVER = 'gg-factorized-top-current/summary.json'
PRIOR_SHA = {
    STAGE1: 'dd303af5369557182006126babae5ec92fda3498988416222e515f1a4ccc1b29',
    BASELINE: '15afbeff7bbca1e1426873991a3deda4220d438d9d30f560d0165387133950f8',
    DRIVER: '43b566c08dbd28b3b5f2672145a6d8336195a9ddb9abc38f9d8f126d6fbef654',
}
PRODUCER_RESULTS = ('4b5fcb8ff94726af2c7b662cbe41d5ba4dd9937151cd059c14a85bad0297a2ac',
                    '9bc9ce51a418c09b0308bb6beb5dd600c2887877204c7fae919180241c863996')
PRODUCER_IMPACT = ('bccea0cec91ed67370ccfeabc587561378d21e6c942f6cbba8e8794c10a8052b',
                   '6b06369473cc2325f9912b5b8fbfad1f292a0b8fc7cbbdb2e0348a8b74d57078')
KEYS_SHA = 'd9cd8e1c501530a7d8fe4118046e27afec82a614b5bf05b7c617da08ab746e60'
RELEASE_LABEL = ('Bare Feynman-gauge interference at fixed binary64 event kinematics. Empirical absolute allowances cover '
                 'observed numerical and numerator sensitivity, excluding common input and model errors. Orders -3 and -2 '
                 'are consistent with zero. Order +1 is separately reviewed. No channel total or cancellation is claimed.')
SEPARATE_LABEL = ('eps^1 is labelled separately as beyond the eps^-2..eps^0 science orders. Internal order -4 is preserved in '
                  '`internal_structural_order_m4` for reproducible chart transport (omitting order -4 gives published-order '
                  'transport discrepancy up to 2.0664e-23; including order -4 gives 7.1575e-28).')
SUPERSESSION = ('Replaces ONLY the 42 already-public stage1 (stable_id, cell) pairs (+0 new graphs; total public two-loop '
                'coverage remains 2,251 / 4,482). D0431 and D0432 retain their prior upgrade (2f22027a). D071, D072, D166, '
                'and D167 are unchanged. D0937 and D0939 remain open and never imputed.')
EPS1_LABEL = 'eps^1: beyond the eps^-2..eps^0 science orders, quoted separately'
REVIEW_FLOOR = 'independent-review floor (256-bit independent review precision bound)'
D0955_BOOKING_TAIL = 'not an error of the graph D0955 alone.'
EVENTS = ('archived500', 'authors1tev')
CHARTS = ('raw_mu2=1', 'exp_mu2=1', 'raw_mu=mt', 'exp_mu=mt')
COMPS = ('c_AB', 'c_BA', 'c_d')
PARTS = ('metric', 'long', 'total')
ORD = ('-3', '-2', '-1', '0', '1')
CELL1 = 'gg-two_loop_born-1'
EULER = D('0.57721566490153286060651209008240243104215933593992359880576723488486772677766467')
TOP_MASS = {'archived500': D('173.3'), 'authors1tev': D('175')}
NUM = {'ghost': {'metric': [-3], 'long': [6, -6]}, 'gluon': {'metric': [-57, 36], 'long': [-66, 42]}}
GATES = {'total': D('1e-26'), 'colour': D('1e-28'), 'partner': D('1e-26'), 'transport_extended': D('1e-26')}
SIX = {'exp|mu2=1|-2': '6.0967e-5', 'exp|mu=mt|-2': '1.1947e-6', 'exp|mu2=1|-1': '7.8688e-5',
       'exp|mu=mt|-1': '1.0892e-5', 'exp|mu2=1|0': '0.427699', 'exp|mu=mt|0': '0.427604'}
CATANI = {'exp|mu2=1': '1.177e-5', 'exp|mu=mt': '3.429e-6'}
V2_FLOOR = {'D0844': '1.0689792559275757412144000713680991E-24', 'D0942': '8.8190788614044582791985463130730707E-24'}
VALUE_RE = re.compile(r'^-?[0-9]\.[0-9]{29}e[+-][0-9]+$')
RULE = 'SHA256 sorted compact ASCII JSON excluding content_sha256 and content_sha256_rule'


class Fail(Exception):
    pass


def require(cond, name):
    if not cond:
        raise Fail(name)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def canon(d):
    return sha(json.dumps({k: v for k, v in d.items() if k not in ('content_sha256', 'content_sha256_rule')},
                          sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii'))


def norm_ws(t):
    return ' '.join(t.replace('**', '').replace('> ', ' ').split())


def sci(v, digits):
    mant, ex = ('%.*e' % (digits, float(v))).split('e')
    return mant + 'e' + str(int(ex))


def fmt30(x):
    return f'{x:.29e}'


def exact_ge_sq(u, re_, im_):
    with localcontext() as c:
        c.prec = 2000
        c.traps[Inexact] = True
        c.traps[Rounded] = True
        return D(u) * D(u) >= D(re_) * D(re_) + D(im_) * D(im_)


def cmod(a):
    return (a[0] * a[0] + a[1] * a[1]).sqrt()


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def conv(a, b, hi=1):
    w = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= hi:
                w[i + j] = cadd(w.get(i + j, (D(0), D(0))), cmul(x, y))
    return w


def transport_factor(ev, chart):
    c1 = 2 * (EULER * chart.startswith('exp') + 2 * TOP_MASS[ev].ln() * chart.endswith('=mt'))
    w = {0: D(1)}
    for i in range(1, 8):
        w[i] = w[i - 1] * c1 / i
    return {k: (v, D(0)) for k, v in w.items()}


def score(a, b, keys=None):
    keys = sorted(set(a) | set(b)) if keys is None else keys
    s = max(cmod(v) for v in list(a.values()) + list(b.values()))
    if s == 0:
        return D(0)
    z = (D(0), D(0))
    return max(cmod((a.get(k, z)[0] - b.get(k, z)[0], a.get(k, z)[1] - b.get(k, z)[1])) for k in keys) / s


# ------------------------------------------------------------------ privacy
def privacy_scan(text):
    """Strict scanner (literals split so the scanner does not flag itself)."""
    dirs = ('sha' + 'red', 'ho' + 'me', 'com' + 'mon', 'us' + 'ers', 'sc' + 'ratch', 'tm' + 'p', 'ro' + 'ot',
            'm' + 'nt', 'ni' + 'x', 'n' + 'et', 'v' + 'ar', 'o' + 'pt', 'e' + 'tc', 'sto' + 're')
    words = ('sec' + 'ret', 'to' + 'ken', 'pass' + 'w(?:or)?d', 'e' + 'mail', 'user' + '[ _-]?name', 'sl' + 'urm',
             'sba' + 'tch', 'ube' + 'lix', 'itph' + 'lies', 'vhi' + 'rschi', 'hir' + 'schi', 'job' + '[ _-]?ids?',
             'api' + '[ _-]?key', 'bear' + 'er', 'p' + 'bs', 's' + 'run', 'sque' + 'ue', 'sche' + 'duler',
             'cred' + 'entials?', 'oa' + 'uth', 'gm' + 'ail', 'host' + 'name', 'task' + 'set', 'wor' + 'ktree',
             'msg' + 'board', 't3' + 'code', 'login[0-9]', 'node[0-9]+', 'gpu[0-9]+', 'checks/nat' + 'ive', 'post-main' + 'tenance')
    pat = re.compile(
        chr(64)
        + r'|(?i:/(?:' + '|'.join(dirs) + r')\b|\b(?:' + '|'.join(words) + r')s?\b|gh[pousr]_|gith' + 'ub_pat_'
        + r'|sk-[a-z0-9]{16,}|https?:/|' + '~' + r'/)'
        + r'|(?<![A-Za-z0-9_./:-])(?:W|O|R|P|V2|V3)/'
        + r'|(?<![A-Za-z0-9_])[A-Z]{2}(?![A-Za-z0-9_])'
        + r'|(?<![A-Za-z0-9])(' + '|'.join(ch * 2 for ch in 'abcdefhijklmnorstuvwxyz') + r')(?![A-Za-z0-9])')
    # Exemption: the Catani coefficient key (B, N) copied verbatim from the public 30278e50 before-state.
    return [n for n, line in enumerate(text.splitlines(), 1) if pat.search(line.replace('"B' + 'N": ', '"x": '))]


# ------------------------------------------------------------------ loading
def detect_repo_root(arg):
    if arg:
        return Path(arg).resolve()
    cand = HERE.parent.parent
    if HERE.parent.name == 'benchmarks' and any((HERE.parent / rel).exists() for rel in PRIOR_SHA):
        return cand
    return None


def load(root=HERE, repo=None):
    raw = {f: (root / f).read_bytes() for f in FILES}
    raw['MANIFEST.sha256'] = (root / 'MANIFEST.sha256').read_bytes()
    ctx = {'raw': raw, 'priors': {}, 'repo': repo, 'ward_perturb': None}
    ctx['results'] = json.loads(raw['results.json'])
    ctx['impact'] = json.loads(raw['impact_441.json'])
    if repo is not None:
        for rel in PRIOR_SHA:
            p = repo / 'benchmarks' / rel
            if p.exists():
                ctx['priors'][rel] = json.loads(p.read_bytes()) if sha(p.read_bytes()) == PRIOR_SHA[rel] else 'HASH-MISMATCH'
        ctx['dashboard'] = repo / 'dashboard'
    return ctx


# ------------------------------------------------------------------ standalone checks
def check_manifest(ctx):
    rows = {}
    for line in ctx['raw']['MANIFEST.sha256'].decode().splitlines():
        h, name = line.split('  ', 1)
        rows[name] = h
    require(set(rows) == set(FILES), 'MANIFEST file set')
    for f in FILES:
        require(sha(ctx['raw'][f]) == rows[f], 'MANIFEST hash ' + f)
    require(canon(ctx['results']) == ctx['results']['content_sha256'], 'results.json content_sha256')
    require(canon(ctx['impact']) == ctx['impact']['content_sha256'], 'impact_441.json content_sha256')
    return '%d files hashed; results/impact content_sha256 resealed' % len(rows)


def check_privacy(ctx):
    for f in FILES:
        hits = privacy_scan(ctx['raw'][f].decode())
        require(not hits, 'privacy %s line %s' % (f, hits[:3]))
    return '0 hits in %d files' % len(FILES)


def check_labels(ctx):
    r, readme = ctx['results'], norm_ws(ctx['raw']['README.md'].decode())
    require(r['release_label'] == RELEASE_LABEL, 'release_label')
    require(r['separate_label'] == SEPARATE_LABEL, 'separate_label')
    require(r['supersession'] == SUPERSESSION, 'supersession')
    for name, text in (('release_label', RELEASE_LABEL), ('separate_label', SEPARATE_LABEL), ('supersession', SUPERSESSION),
                       ('pull_disclosure', r['pull_disclosure']), ('review_bound_disclosure', r['review_bound_disclosure'])):
        require(norm_ws(text) in readme, 'README verbatim ' + name)
    require(r['producer_results']['file_sha256'] == PRODUCER_RESULTS[0], 'producer results sha')
    require(r['producer_results']['content_sha256'] == PRODUCER_RESULTS[1], 'producer results content sha')
    require((ctx['impact']['producer_impact']['file_sha256'], ctx['impact']['producer_impact']['content_sha256']) == PRODUCER_IMPACT,
            'producer impact sha')
    require(r['producer_model'] == 'Claude Opus 5.5' and r['reviewer_model'] == 'GPT 6.3 Astra', 'models')
    return 'release, separate, supersession, pull and review-bound labels verbatim; producer v3 hashes pinned'


def check_keys(ctx):
    r = ctx['results']
    g = r['graphs']
    require(len(g) == 42 and r['n_graphs'] == 42 and r['new_graphs'] == 0 and r['new_graph_count'] == 0, 'graph count')
    keys = sorted([v['stable_id'], v['cell'], v['name']] for v in g.values())
    require(keys == r['keys'], 'keys list')
    require(sha(json.dumps([k[:2] for k in keys], separators=(',', ':')).encode()) == KEYS_SHA, 'accepted key set')
    accepted = {(k[0], k[1]): k[2] for k in keys}
    require(len(accepted) == 42, 'distinct (stable_id, cell)')
    for name, v in g.items():
        require(name == v['name'] + ' [' + v['cell'] + ']', 'display key ' + name)
        require(v['already_public'] is True and v['new_graph'] is False, 'already public ' + name)
        require(v['name'] not in ('D0937', 'D0939', 'D0431', 'D0432', 'D071', 'D072', 'D166', 'D167'), 'out-of-scope graph ' + name)
    wrong = sum(1 for v in g.values() if (v['stable_id'], v['cell'][:-1] + str(1 - int(v['cell'][-1]))) not in accepted)
    require(wrong == 42, 'wrong-cell rejections %d/42' % wrong)
    hosts = sorted(v['name'] for v in g.values() if v['role'] == 'light-quark')
    require(len(hosts) == 14 and all(g[h + ' [' + CELL1 + ']']['light_quark_graph'] == h for h in hosts), '14 hosts')
    require({'D0843', 'D0844'} <= set(hosts), 'quartic four-gluon hosts')
    empty = mism = 0
    for v in g.values():
        nz = v['nonzero_components']
        for ev in EVENTS:
            require(set(v['values'][ev]) == set(CHARTS), 'charts ' + v['name'])
            for ch in CHARTS:
                cmap = v['values'][ev][ch]
                require(set(cmap) == set(COMPS) | {'full'}, 'components ' + v['name'])
                for c in COMPS:
                    is_empty = cmap[c] == {}
                    empty += is_empty
                    mism += int(is_empty == (c in nz))
                require(cmap['full'] != {}, 'full present')
    require(empty == 480 and mism == 0, 'colour-zero pattern %d empty, %d mismatches' % (empty, mism))
    return '42 keys (+0 new), 42/42 wrong-cell rejections, 14 hosts incl. D0843/D0844, 480 empty colour channels, 0 mismatches'


def entries(r):
    for name, g in r['graphs'].items():
        for ev, chs in g['values'].items():
            for ch, cmap in chs.items():
                for c, parts in cmap.items():
                    for p, body in parts.items():
                        for o, e in body.items():
                            yield name, ev, ch, c, p, o, e


def check_entries(ctx):
    r = ctx['results']
    n = zero_tests = zero_fail = zero_fail_prod = b64_short = b64_exact_short = env = review = eps1 = 0
    for name, ev, ch, c, p, o, e in entries(r):
        n += 1
        require(o in ORD, 'order key')
        s = e['value_30d']
        require(all(VALUE_RE.match(x) and fmt30(D(x)) == x for x in s), 'value_30d format %s' % name)
        require(e['value'] == [float(x) for x in s], 'binary64 convenience copy %s' % name)
        u35, up = D(e['u_abs_35d']), D(e['u_abs_producer_35d'])
        require(len(e['u_abs_35d'].split('E')[0].replace('.', '').lstrip('0')) <= 35 or u35 == 0, '35 digits')
        env += int(u35 < up or u35 < D(e['u_abs_fixed_input']))
        b64_short += int(D(repr(e['u_abs'])) < u35)
        b64_exact_short += int(D(e['u_abs']) < u35)
        review += int(e['u_basis'] == REVIEW_FLOOR)
        if o in ('-3', '-2'):
            zero_tests += 1
            zero_fail += int(not exact_ge_sq(e['u_abs_35d'], s[0], s[1]))
            zero_fail_prod += int(not exact_ge_sq(e['u_abs_producer_35d'], s[0], s[1]))
        if o == '1':
            require(e.get('label') == EPS1_LABEL, 'eps^1 label')
            eps1 += 1
        else:
            require('label' not in e, 'label outside eps^1')
    require(n == 12960 and r['n_entries'] == 12960, 'entry count %d' % n)
    require(zero_tests == 5184 and zero_fail == 0 and zero_fail_prod == 0,
            'exact squared-magnitude zero test %d/%d, producer %d' % (zero_fail, zero_tests, zero_fail_prod))
    require(b64_short == 0 and b64_exact_short == 0, 'binary64 outward %d printed / %d exact shortfalls' % (b64_short, b64_exact_short))
    require(env == 0, 'release envelope below producer/fixed %d' % env)
    require(review == 8350, 'independent-review-bound allowances %d' % review)
    require(eps1 == 2592, 'eps^1 labelled entries %d' % eps1)
    return ('12,960 entries; 0/5,184 squared-magnitude failures (u_abs_35d and u_abs_producer_35d); 0/12,960 binary64 printed/exact '
            'shortfalls; 8,350 review-bound allowances; 2,592 eps^1 labelled')


def series(r, name, ev, ch, c, p):
    a = {int(o): (D(v['value_30d'][0]), D(v['value_30d'][1])) for o, v in r['graphs'][name]['values'][ev][ch][c][p].items()}
    z = r['internal_structural_order_m4'][name][ev][ch][c][p]
    a[-4] = (D(z[0]), D(z[1]))
    return a


def identities(ctx, only=None):
    r = ctx['results']
    mx = {'total': D(0), 'colour': D(0), 'partner': D(0), 'transport_extended': D(0), 'transport_published': D(0)}
    serial_full = 0
    for name, g in r['graphs'].items():
        if only is not None and name not in only:
            continue
        host = g['light_quark_graph'] + ' [' + CELL1 + ']'
        comps = g['nonzero_components'] + ['full']
        for ev in EVENTS:
            for ch in CHARTS:
                tf = transport_factor(ev, ch)
                for c in comps:
                    a = {p: series(r, name, ev, ch, c, p) for p in PARTS}
                    tot = {k: cadd(a['metric'][k], a['long'][k]) for k in a['total']}
                    mx['total'] = max(mx['total'], score(a['total'], tot))
                    for p in PARTS:
                        x = a[p]
                        raw = series(r, name, ev, 'raw_mu2=1', c, p)
                        mx['transport_extended'] = max(mx['transport_extended'], score(x, conv(raw, tf)))
                        xp = {k: v for k, v in x.items() if k >= -3}
                        mx['transport_published'] = max(mx['transport_published'],
                                                        score(xp, conv({k: v for k, v in raw.items() if k >= -3}, tf)))
                        if c == 'full':
                            sm = {}
                            for cmap in g['nonzero_components']:
                                for k, v in series(r, name, ev, ch, cmap, p).items():
                                    sm[k] = cadd(sm.get(k, (D(0), D(0))), v)
                            mx['colour'] = max(mx['colour'], score(x, sm))
                            for o in ORD:
                                exp_s = [fmt30(sm[int(o)][0]), fmt30(sm[int(o)][1])]
                                serial_full += int(r['graphs'][name]['values'][ev][ch]['full'][p][o]['value_30d'] != exp_s)
                        if g['role'] != 'light-quark' and p != 'total':
                            y = series(r, host, ev, ch, c, p)
                            lhs = conv(x, {0: (D(8), D(0)), 1: (D(-8), D(0))})
                            rhs = conv(y, {i: (D(v), D(0)) for i, v in enumerate(NUM[g['role']][p])})
                            if ctx['ward_perturb'] == (name, ev, ch, c, p):
                                s = max(cmod(v) for v in lhs.values())
                                lhs[1] = (lhs[1][0] + D('1e-20') * s, lhs[1][1])
                            mx['partner'] = max(mx['partner'], score(lhs, rhs, sorted(set(lhs) | set(rhs))))
    return mx, serial_full


def check_identities(ctx, only=None):
    mx, serial_full = identities(ctx, only)
    require(serial_full == 0, 'full != exact c_AB + c_BA + c_d at 30 digits: %d' % serial_full)
    for k, gate in GATES.items():
        require(mx[k] <= gate, 'identity %s %.4e > %s' % (k, mx[k], gate))
    if only is None:
        require(f"{mx['transport_published']:.4e}" == '2.0664e-23', 'published-order transport disclosure')
        require(f"{mx['transport_extended']:.4e}" == '7.1575e-28', 'extended transport disclosure')
    ctx['identity_maxima'] = {k: f'{v:.6e}' for k, v in mx.items()}
    return ('total %.3e <= 1e-26, colour %.3e <= 1e-28, partner Ward %.3e <= 1e-26, extended transport -4..+1 %.3e <= 1e-26 '
            '(published orders only: %.4e, disclosed); full = exact component sum at 30 digits'
            % (mx['total'], mx['colour'], mx['partner'], mx['transport_extended'], mx['transport_published']))


def rebuild_after(ctx, booked=None):
    imp, r = ctx['impact'], ctx['results']
    gate = D(imp['gate'])
    rows = {(x['key'], x['chart'], x['order']): x for x in imp['replacement_rows']}
    hosts = [(n, g) for n, g in r['graphs'].items() if g['role'] == 'light-quark']
    require(len(rows) == 84 and len(hosts) == 14, 'replacement rows')
    require(sorted(g['stable_id'] + '|' + g['cell'] for _, g in hosts) == imp['replaced'], 'replaced set')
    require(not set(imp['open_never_imputed']) & {g['name'] for g in r['graphs'].values()}, 'open graphs imputed')
    out = {}
    for ch, table in imp['before'].items():
        chp = ch.replace('|', '_')
        out[ch] = {}
        for k, t in table.items():
            ds = df = dp_ = dr = dq = D(0)
            for n, g in hosts:
                e = g['values']['archived500'][chp]['full']['total'][k]
                row = rows[(g['stable_id'] + '|' + g['cell'], ch, int(k))]
                require([row['new_re_30d'], row['new_u_abs_fixed_input'], row['new_u_abs_producer_35d'], row['new_u_abs_35d']]
                        == [e['value_30d'][0], e['u_abs_fixed_input'], e['u_abs_producer_35d'], e['u_abs_35d']], 'row matches results')
                x, u = (D(0), D(0)) if row['old_public'] is None else (D(row['old_public'][0]), D(row['old_public'][1]))
                ds += D(e['value_30d'][0]) - x
                df += D(e['u_abs_fixed_input']) - u
                dp_ += D(e['u_abs_producer_35d']) - u
                dr += D(e['u_abs_35d']) - u
                dq += D(e['u_abs_fixed_input']) ** 2 - u ** 2
            s, lin, rev = D(t['sum']), D(t['linear']), D(t['review_envelope_linear'])
            a = {'sum': s + ds, 'delta_sum_14hosts': ds, 'linear': lin + df, 'linear_over_gate': (lin + df) / gate,
                 'before_linear_over_gate': lin / gate, 'quadrature': (D(t['quadrature']) ** 2 + dq).sqrt(),
                 'envelope_linear_over_gate': (lin + dp_) / gate, 'review_envelope_linear': rev + dr,
                 'review_envelope_linear_over_gate': (rev + dr) / gate}
            a['quadrature_over_gate'] = a['quadrature'] / gate
            if k != '0':
                b = D(t['residual'])
                a.update(residual=b + ds, absolute_over_gate=abs(b + ds) / gate, before_abs_over_gate=abs(b) / gate)
                if k == '-1':
                    a.update(signed_residual_minus_D0937_D0939=b + ds, inferred_missing_pair_D0937_plus_D0939=-(b + ds))
            else:
                xd = D(imp['after'][ch]['0']['stability_diagnostic_31graphs_booked_at_D0955']) if booked is None else booked[ch]
                a.update(stability_diagnostic_31graphs_booked_at_D0955=xd, D0955_over_gate=xd / gate,
                         D0955_fraction=xd / (lin + df), D0955_review_fraction=xd / (rev + dr))
            out[ch][k] = {fld: str(v) for fld, v in a.items()}
    return out


def check_impact(ctx, booked=None):
    imp = ctx['impact']
    gate = D(imp['gate'])
    require(imp['graphs'] == 441 and imp['baseline'] == '30278e50', 'baseline id')
    require(imp['open_never_imputed'] == ['D0937', 'D0939'], 'open graphs')
    out = rebuild_after(ctx, booked)
    nfields = 0
    for ch in out:
        for k in out[ch]:
            require(out[ch][k] == imp['after'][ch][k], 'impact after %s %s' % (ch, k))
            nfields += len(out[ch][k])
    six = {f'{ch}|{k}': D(out[ch][k]['review_envelope_linear_over_gate']) for ch in out for k in out[ch]}
    require({k: str(v) for k, v in six.items()} == imp['six_review_linear_over_gate'], 'six ratios')
    require(len(six) == 6 and all(v < D('0.43') for v in six.values()) and imp['all_six_below_0p43'] is True, 'six ratios < 0.43')
    for k, txt in SIX.items():
        require(sci(six[k], 4) == txt if 'e' in txt else f'{six[k]:.6f}' == txt, 'headline ' + k)
    for ch, txt in CATANI.items():
        v = D(out[ch]['-2']['absolute_over_gate'])
        require(v < 1 and sci(v, 3) == txt, 'Catani eps^-2 ' + ch)
        require(str(v) == imp['eps_m2_absolute_over_gate'][ch], 'Catani field ' + ch)
        pair, signed = D(out[ch]['-1']['inferred_missing_pair_D0937_plus_D0939']), D(out[ch]['-1']['signed_residual_minus_D0937_D0939'])
        require(pair > 0 and signed == -pair, 'pair sign ' + ch)
    booked_fields = [(ch, k) for ch in imp['after'] for k in imp['after'][ch] if 'stability_diagnostic_31graphs_booked_at_D0955' in imp['after'][ch][k]]
    require(booked_fields == [('exp|mu2=1', '0'), ('exp|mu=mt', '0')], 'D0955 booked once per chart at eps^0')
    require(imp['stability_diagnostic']['booking'].endswith(D0955_BOOKING_TAIL) and imp['D0955_provenance']['new31_count'] == 31,
            'D0955 31-graph booking text')
    require(gate == D('1.100815509230439953143620527265380925032E-13'), 'gate_B')
    return ('%d after-fields rebuilt string for string; six review linear ratios %s all < 0.43x gate_B; Catani eps^-2 %s / %s; '
            'D0937+D0939 never imputed (signed residual and inferred pair separate); D0955 31-graph diagnostic booked once'
            % (nfields, ', '.join('%.6g' % v for v in six.values()), CATANI['exp|mu2=1'], CATANI['exp|mu=mt']))


# ------------------------------------------------------------------ with-priors checks
def check_priors(ctx):
    pri = ctx['priors']
    require(set(pri) == set(PRIOR_SHA), 'incomplete prior set: %s' % sorted(pri))
    require(all(v != 'HASH-MISMATCH' for v in pri.values()), 'prior hash mismatch: %s' % [k for k, v in pri.items() if v == 'HASH-MISMATCH'])
    r, imp = ctx['results'], ctx['impact']
    pub = pri[STAGE1]['graphs']
    pubkeys = {(v['graph_id'], v['cell']): n for n, v in pub.items()}
    # keys, wrong cells and colour zeros against the prior public package
    wrong = mism = 0
    for name, g in r['graphs'].items():
        require(pubkeys.get((g['stable_id'], g['cell'])) == name, 'not already public: ' + name)
        wrong += int(pubkeys.get((g['stable_id'], g['cell'][:-1] + str(1 - int(g['cell'][-1])))) != name)
        for ev in EVENTS:
            for ch in CHARTS:
                for c in COMPS:
                    mism += int((g['values'][ev][ch][c] == {}) != (not any(pub[name]['values'][ev][ch][c].get(p) for p in PARTS)))
    require(wrong == 42 and mism == 0, 'prior wrong-cell %d / colour mismatches %d' % (wrong, mism))
    require(sorted(pub[n]['name'] for n in set(pub) - set(r['graphs'])) == ['D0431', 'D0432', 'D071', 'D072', 'D166', 'D167'],
            'untouched prior rows are exactly D0431, D0432, D071, D072, D166, D167')
    # unrounded pulls
    pulls_q, pulls_m = [], []
    for name, ev, ch, c, p, o, e in entries(r):
        if o not in ('-1', '0', '1'):
            continue
        old = pub[name]['values'][ev][ch][c][p][o]
        dz = cmod((D(e['value_30d'][0]) - D(repr(old[0])), D(e['value_30d'][1]) - D(repr(old[1]))))
        dp, u = D(repr(old[2])), D(e['u_abs_35d'])
        pulls_q.append((dz / (dp * dp + u * u).sqrt(), (name, ev, ch, c, p, o)))
        pulls_m.append((dz / max(dp, u), (name, ev, ch, c, p, o)))
    require(len(pulls_q) == 7776, 'pull count')
    max_q, max_m = max(pulls_q), max(pulls_m)
    gt = lambda L, t: sum(1 for v, _ in L if v > D(t))
    require(gt(pulls_q, '1') == 0 and gt(pulls_q, '0.15') == 0 and gt(pulls_m, '1') == 0 and gt(pulls_m, '0.15') == 0, 'pull thresholds')
    require(gt(pulls_q, '0.124') == 2 and gt(pulls_m, '0.124') == 2, 'historical 0.124 crossings')
    require(f'{max_q[0]:.8f}' == '0.12411604' and f'{max_m[0]:.8f}' == '0.12411607', 'exact pull maxima')
    where = sorted(w for v, w in pulls_q if v > D('0.124'))
    require([w[0] for w in where] == ['D1075 [gg-two_loop_born-1]'] * 2 and {w[3] for w in where} == {'c_BA', 'full'}
            and all(w[1:3] == ('authors1tev', 'raw_mu2=1') and w[4:] == ('metric', '1') for w in where), 'crossing location')
    # impact: before-state, old rows, D0955 diagnostic
    base = pri[BASELINE]
    require(imp['before'] == {ch: base['after'][ch] for ch in ('exp|mu2=1', 'exp|mu=mt')} and D(base['gate']) == D(imp['gate']), '30278e50 before-state')
    for row in imp['replacement_rows']:
        name = row['graph'] + ' [' + CELL1 + ']'
        o = pub[name]['values']['archived500'][row['chart'].replace('|', '_')]['full']['total'].get(str(row['order']))
        require(row['old_public'] == (None if o is None else [repr(o[0]), repr(o[2])]), 'old public row ' + name)
    summ = pri[DRIVER]
    new31 = summ['membership']['new31_ids']
    require(len(set(new31)) == 31 and new31[0] == imp['D0955_provenance']['new31_first'], 'new31 membership')
    booked = {}
    for ch in ('exp|mu2=1', 'exp|mu=mt'):
        q = summ['configurations']['archived' if ch.endswith('mt') else 'archived_mu1']
        booked[ch] = max(D(str(q[blk]['exp'][w][4])) for blk in ('stability_new31', 'stability_2Im_new31')
                         for w in ('subtotal_sum_of_absolute_variations', 'N52_lambda6_minus_N44_production_abs'))
    check_impact(ctx, booked)
    counts = 'dashboard tallies not present'
    data = ctx.get('dashboard')
    if data is not None and (data / 'data.json').exists():
        dj = json.loads((data / 'data.json').read_bytes())
        cells = dj['remaining']['cells']
        complete = sum(c['tally']['complete'] for c in cells)
        total = sum(c['total']['count'] for c in cells)
        require((complete, total) == (2251, 4482), 'dashboard count %d / %d' % (complete, total))
        status = {}
        for f in (data / 'remaining').glob('*-items.jsonl'):
            cell = f.name[:-len('-items.jsonl')]
            for line in f.read_text().splitlines():
                it = json.loads(line)
                status[(it['graph_id'], cell)] = it['status']
        require(all(status.get((g['stable_id'], g['cell'])) == 'complete' for g in r['graphs'].values()), 'dashboard complete')
        counts = '2,251 / 4,482 with all 42 keys already complete'
    ctx['pulls'] = {'quadrature_max': str(max_q[0]), 'max_denominator_max': str(max_m[0])}
    return ('7,776 unrounded pulls: max %.8f sigma (quadrature) / %.8f sigma (max-denominator), 2 > 0.124, 0 > 0.15, 0 > 1; '
            '42/42 keys already public, 0 colour mismatches; 30278e50 before-state, 84 old rows and D0955 31-graph booking reproduced; '
            '+0 new graphs; %s' % (max_q[0], max_m[0], counts))


# ------------------------------------------------------------------ driver
def run(ctx, quiet=False, priors=False, only_ids=None):
    steps = [('manifest', check_manifest), ('privacy', check_privacy), ('labels', check_labels), ('keys', check_keys),
             ('entries', check_entries), ('identities', lambda c: check_identities(c, only_ids)), ('impact', check_impact)]
    if priors:
        steps.append(('priors', check_priors))
    out = {}
    for name, fn in steps:
        out[name] = fn(ctx)
        if not quiet:
            print('PASS %-10s %s' % (name, out[name]))
    return out


def reseal(ctx, which):
    obj = ctx[which]
    obj['content_sha256'] = canon(obj)
    f = {'results': 'results.json', 'impact': 'impact_441.json'}[which]
    ctx['raw'][f] = (json.dumps(obj, indent=1) + '\n').encode()
    lines = [l.split('  ', 1) for l in ctx['raw']['MANIFEST.sha256'].decode().splitlines()]
    ctx['raw']['MANIFEST.sha256'] = ''.join('%s  %s\n' % (sha(ctx['raw'][n]) if n == f else h, n) for h, n in lines).encode()


def find(r, name, ev, ch, c, p, o):
    return r['graphs'][name]['values'][ev][ch][c][p][o]


def negative_controls(base, priors):
    """Each perturbation is applied in memory, resealed where needed, and must be rejected."""
    key = {'D0844': ('D0844 [gg-two_loop_born-1]', 'archived500', 'exp_mu=mt', 'full', 'long', '-2'),
           'D0942': ('D0942 [gg-two_loop_born-0]', 'archived500', 'exp_mu=mt', 'full', 'long', '-2')}

    def revert(g):
        def f(c):
            e = find(c['results'], *key[g])
            e['u_abs_35d'] = e['u_abs_producer_35d'] = V2_FLOOR[g]
            reseal(c, 'results')
        return f

    def truncate(c):
        g = c['results']['graphs']['D1075 [gg-two_loop_born-1]']
        for ev, chs in g['values'].items():
            for ch, cmap in chs.items():
                for cn, parts in cmap.items():
                    for p, body in parts.items():
                        for o, e in body.items():
                            e['value_30d'] = [fmt30(D(float(x))) for x in e['value_30d']]
        reseal(c, 'results')

    def outward(c):
        e = find(c['results'], 'D1075 [gg-two_loop_born-1]', 'authors1tev', 'raw_mu2=1', 'c_BA', 'metric', '1')
        f = e['u_abs']
        while D(repr(f)) >= D(e['u_abs_35d']):
            f = math.nextafter(f, 0.0)
        e['u_abs'] = f
        reseal(c, 'results')

    def wrong_cell(c):
        g = c['results']['graphs']['D0843 [gg-two_loop_born-1]']
        g['cell'] = 'gg-two_loop_born-0'
        c['results']['keys'] = sorted([v['stable_id'], v['cell'], v['name']] for v in c['results']['graphs'].values())
        reseal(c, 'results')

    def ward(c):
        c['ward_perturb'] = ('D0393 [gg-two_loop_born-0]', 'archived500', 'raw_mu2=1', 'full', 'metric')

    def catani(ch):
        def f(c):
            a = c['impact']['after'][ch]['-2']
            a['residual'] = str(D(a['residual']) + 10 * D(c['impact']['gate']))
            a['absolute_over_gate'] = str(abs(D(a['residual'])) / D(c['impact']['gate']))
            reseal(c, 'impact')
        return f

    def label(c):
        c['results']['release_label'] = c['results']['release_label'].replace('No channel total', 'A channel total')
        reseal(c, 'results')

    def new_graph(c):
        c['results']['graphs']['D1093 [gg-two_loop_born-1]']['new_graph'] = True
        reseal(c, 'results')

    def manifest(c):
        c['raw']['results.json'] = c['raw']['results.json'].replace(b'"new_graphs": 0', b'"new_graphs": 1', 1)

    def eps0_ratio(c):
        c['impact']['six_review_linear_over_gate']['exp|mu2=1|0'] = '0.43'
        reseal(c, 'impact')

    def impute(c):
        c['impact']['open_never_imputed'] = ['D0939']
        reseal(c, 'impact')

    def eps1_label(c):
        find(c['results'], 'D0844 [gg-two_loop_born-1]', 'authors1tev', 'exp_mu2=1', 'full', 'total', '1').pop('label')
        reseal(c, 'results')

    controls = [
        ('revert D0844 post-serialization ULP floor', revert('D0844'), None),
        ('revert D0942 post-serialization ULP floor', revert('D0942'), None),
        ('binary64 truncation of value_30d (D1075)', truncate, {'D1075 [gg-two_loop_born-1]'}),
        ('outward-rounding violation of u_abs', outward, None),
        ('wrong-cell injection (D0843)', wrong_cell, None),
        ('1e-20 partner Ward perturbation (D0393)', ward, {'D0393 [gg-two_loop_born-0]', 'D0844 [gg-two_loop_born-1]'}),
        ('10x gate_B Catani perturbation exp|mu2=1', catani('exp|mu2=1'), None),
        ('10x gate_B Catani perturbation exp|mu=mt', catani('exp|mu=mt'), None),
        ('release label edit', label, None),
        ('new-graph flag', new_graph, None),
        ('tampered file vs MANIFEST', manifest, None),
        ('eps^0 review ratio at 0.43', eps0_ratio, None),
        ('open-graph list edit', impute, None),
        ('missing eps^1 label', eps1_label, None),
    ]
    results = []
    for name, fn, only in controls:
        c = copy.deepcopy(base)
        fn(c)
        try:
            run(c, quiet=True, priors=False, only_ids=only if only is not None else set())
        except Fail as exc:
            results.append((name, 'REJECTED', str(exc)))
            print('PASS negative control rejected: %-48s -> %s' % (name, exc))
            continue
        raise SystemExit('FAIL negative control NOT rejected: ' + name)
    if priors:
        c = copy.deepcopy(base)
        row = next(x for x in c['impact']['replacement_rows'] if x['old_public'] is not None)
        row['old_public'] = [repr(float(row['old_public'][0]) * (1 + 2 ** -40)), row['old_public'][1]]
        reseal(c, 'impact')
        try:
            check_priors(c)
        except Fail as exc:
            results.append(('old public row edit (priors)', 'REJECTED', str(exc)))
            print('PASS negative control rejected: %-48s -> %s' % ('old public row edit (priors)', exc))
        else:
            raise SystemExit('FAIL negative control NOT rejected: old public row edit (priors)')
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--repo-root', help='repository root holding benchmarks/ (auto-detected)')
    ap.add_argument('--standalone', action='store_true', help='ignore sibling packages even if present')
    ap.add_argument('--no-negative-controls', action='store_true')
    a = ap.parse_args()
    repo = None if a.standalone else detect_repo_root(a.repo_root)
    ctx = load(HERE, repo)
    priors = repo is not None and bool(ctx['priors'])
    print('mode: %s' % ('with-priors' if priors else 'standalone'))
    try:
        run(ctx, priors=priors)
        ncs = [] if a.no_negative_controls else negative_controls(load(HERE, repo), priors)
    except Fail as exc:
        raise SystemExit('FAIL ' + str(exc))
    print('ALL PASS (%s mode, %d negative controls rejected)' % ('with-priors' if priors else 'standalone', len(ncs)))


if __name__ == '__main__':
    main()
