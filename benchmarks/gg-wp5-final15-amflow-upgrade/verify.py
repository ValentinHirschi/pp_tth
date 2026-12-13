"""Offline verifier for benchmarks/gg-wp5-final15-amflow-upgrade (Python 3.8+, standard library only).

python3 -B verify.py                      run all checks
python3 -B verify.py --negative-control   also run the in-memory negative controls (all must be detected)

Prior files are optional. If both required priors are present at their repository locations
(benchmarks/mcd5435b3bd-amflow-precision-upgrade/impact_441.json and
benchmarks/gg-wp5-8hosts-precision-upgrade/results.json) the verifier also checks the 441-graph
baseline and the 8hosts supersession against them. Exactly one present is an incomplete prior set
and fails. Other older WP5 packages are cross-checked when present.
"""
import copy
import gzip
import hashlib
import json
import re
import sys
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 80
ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parent
FILES = ('README.md', 'results.json', 'impact_441.json', 'manifest.json', 'verification_summary.json', 'verify.py')
LABEL_SHA = '1060ff521ade100bc1798da741eb83bc7480e3fe6b569fd4d16536f4a177d986'
ERRATUM_SHA = '4043bd34ce145963d2b5fef82c3037a008d29c900f99becefd09039d6cae88e8'
SUPERSEDED_SHA = '9f793d8206a5009e18cc12aa5572fe54cefee8da8a2bde3562e003609b3d2c5f'
ROSTER_SHA = '442e291acc2ca42e30593e5868721ba3d393c72c3b207f9adb8dccb9153b84e9'
PRIOR_REQUIRED = {
    'mcd5435b3bd-amflow-precision-upgrade/impact_441.json': '4234d2d8b61a2515ea4963648b36a6111b295d16561f51c7ed82ef64cab218bb',
    'gg-wp5-8hosts-precision-upgrade/results.json': '1d9dd5b26cb5d77954d2268d0c2a2bd44ebf16772c6a4b26d9bab145f7f25aaf',
}
PRIOR_OPTIONAL = {
    'gg-wp5-third-order-9hosts': ('fixtures/release-values.json.gz', '53e86f77b154384e80e3de3dac03c9d7599d12c520e37350502d8b42d608e86b'),
    'gg-wp5-x9e7ebc6e72-3hosts': ('results.json', '51c5641fb4a4ea8d7b9fa59f60b6099f02f1648f4c0b4dfa4db3750ec4a59aac'),
    'gg-wp5-box-batch1-one-ggg': ('fixtures/release-values.json.gz', '5f383343561c0688398c359908c65de2fa60d07e26dfc87b16917998b2a05efd'),
}
EIGHT = 'gg-wp5-8hosts-precision-upgrade'
EXPECTED_TRACE = {  # event: entries, entries above fixed-input u_abs, graphs above
    'archived500': (2700, 120, 27),
    'authors1tev': (2700, 2193, 45),
}
TWO15 = D('2e-15')


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(cond, name):
    if not cond:
        raise ValueError(name)


def cabs(a, b):
    return (D(a) ** 2 + D(b) ** 2).sqrt()


def rel_close(a, b, tol):
    a, b = D(a), D(b)
    return abs(a - b) <= tol * max(abs(a), abs(b), D('1e-300'))


def norm_ws(t):
    return ' '.join(t.split())


# ---------------------------------------------------------------- loading
def load(root=ROOT, bench=BENCH):
    raw = {f: (root / f).read_bytes() for f in FILES}
    raw['MANIFEST.sha256'] = (root / 'MANIFEST.sha256').read_bytes()
    ctx = {'raw': raw, 'priors': {}, 'optional': {}}
    for f in ('results.json', 'impact_441.json', 'manifest.json', 'verification_summary.json'):
        ctx[f] = json.loads(raw[f])
    for rel in PRIOR_REQUIRED:
        p = bench / rel
        if p.exists():
            ctx['priors'][rel] = p.read_bytes()
    for pkg, (rel, h) in PRIOR_OPTIONAL.items():
        p = bench / pkg / rel
        if p.exists():
            ctx['optional'][pkg] = p.read_bytes()
    return ctx


# ---------------------------------------------------------------- checks
def check_manifest(ctx):
    rows = {}
    for line in ctx['raw']['MANIFEST.sha256'].decode().splitlines():
        h, name = line.split('  ', 1)
        rows[name] = h
    require(set(rows) == set(FILES), 'MANIFEST file set')
    for f in FILES:
        require(sha(ctx['raw'][f]) == rows[f], 'MANIFEST hash ' + f)
    return '%d files hashed' % len(rows)


def privacy_scan(text):
    banned = ('sha' + 'red', 'ho' + 'me', 'com' + 'mon', 'us' + 'ers', 'sc' + 'ratch', 'tm' + 'p', 'ro' + 'ot', 'm' + 'nt')
    words = ('sec' + 'ret', 'to' + 'ken', 'pass' + 'word', 'e' + 'mail', 'user' + 'name', 'sl' + 'urm', 'sba' + 'tch',
             'ube' + 'lix', 'itph' + 'lies', 'vhi' + 'rschi', 'hir' + 'schi', 'job' + '[ _-]?id', 'api' + '[ _-]?key',
             'bear' + 'er', 's' + 'run', 'sque' + 'ue', 'sche' + 'duler', 'cred' + 'ential', 'gm' + 'ail')
    pat = re.compile(chr(64) + r'|(?i:/(?:' + '|'.join(banned) + r')\b|\b(?:' + '|'.join(words) +
                     r')s?\b|(?:neon|astra)-v\d|gh[pousr]_|sk-[a-z0-9]{16,}|https?:/)'
                     r'|(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])'
                     r'|(?<![A-Za-z0-9])(' + '|'.join(ch * 2 for ch in 'abcdefhijklmnorstuvwxyz') + r')(?![A-Za-z0-9])')
    hits = []
    for n, line in enumerate(text.splitlines(), 1):
        if pat.search(line):
            hits.append(n)
    return hits


def check_privacy(ctx):
    total = 0
    for f in FILES:
        hits = privacy_scan(ctx['raw'][f].decode())
        require(not hits, 'privacy %s line %s' % (f, hits[:3]))
        total += 1
    return '0 hits in %d files' % total


def check_identity(ctx):
    res, man, vs = ctx['results.json'], ctx['manifest.json'], ctx['verification_summary.json']
    for d in (res, man, vs):
        require(d.get('new_graph_count') == 0, 'new_graph_count')
        require(d.get('public_counts') == [2188, 4482], 'public_counts')
    gs = res['graphs']
    require(len(gs) == 90, 'graph-event count')
    seen = set()
    for g in gs:
        require(g['key'] == g['stable_id'] + '|' + g['cell'], 'key = stable_id|cell')
        require(g['cell'] in ('gg-two_loop_born-0', 'gg-two_loop_born-1'), 'cell')
        require(g['cell'].endswith('-1') == (g['bubble'] == 'light-quark loop'), 'cell/bubble')
        require(g['already_public'] is True and g['new_graph'] is False, 'already public')
        require(g['graph'] not in ('D0937', 'D0939'), 'D0937/D0939 never imputed')
        require(g['ruling'] == 'release-with-label', 'ruling')
        require((g['event'], g['event_name']) in (('archived', 'archived500'), ('authors1tev', 'authors1tev')), 'event')
        k = (g['key'], g['event'])
        require(k not in seen, 'duplicate key/event')
        seen.add(k)
    roster = sorted({'|'.join((g['key'], g['graph'], g['host'], g['bubble'])) for g in gs})
    require(len(roster) == 45 and sha('\n'.join(roster).encode()) == ROSTER_SHA, 'roster digest')
    mro = sorted('|'.join((r['stable_id'] + '|' + r['cell'], r['display_name'], r['host'], r['bubble'])) for r in man['graphs'])
    require(mro == roster, 'manifest roster')
    for ev in ('archived', 'authors1tev'):
        require(sum(g['event'] == ev for g in gs) == 45, 'events')
    require(len({g['host'] for g in gs}) == 15, 'hosts')
    disp = {'release': 0, 'release-with-label': 45, 'withheld': 0}
    for d in (res, vs, man):
        require({k: d['dispositions'][k] for k in disp} == disp, 'dispositions')
    return '45 graphs x 2 events, 15 hosts, keyed on (stable_id, cell)'


def check_label(ctx):
    res, man, vs = ctx['results.json'], ctx['manifest.json'], ctx['verification_summary.json']
    lab = res['release_label']
    require(sha(lab.encode()) == LABEL_SHA, 'label digest')
    require(man['release_label'] == lab and vs['release_label'] == lab, 'label verbatim in manifest/summary')
    require(norm_ws(lab) in norm_ws(ctx['raw']['README.md'].decode()), 'label verbatim in README')
    for d in (man, vs):
        s = d['strict_2e-15_fixed_input_claim']
        require(s['met'] is False and s['advertised'] is False, 'strict 2e-15 claim must be unmet and not advertised')
    return 'reviewer label verbatim in 4 files; strict 2e-15 claim not advertised'


def check_envelopes(ctx):
    stats = {}
    for g in ctx['results.json']['graphs']:
        st = stats.setdefault(g['event_name'], {'n': 0, 'above': 0, 'graphs': set(), 'sup': D(0), 'pos': D(0), 'umenv': D(0)})
        for c, parts in g['charts'].items():
            for p, obj in parts.items():
                O = obj['orders']
                require(sorted(map(int, O)) == list(range(-4, 2)), 'orders -4..1')
                tmag = {}
                for k, e in O.items():
                    if int(k) >= -3:
                        tmag[int(k)] = cabs(*e['review_trace_value'])
                vmag = {int(k): cabs(*e['value_30d']) for k, e in O.items()}
                for k, e in O.items():
                    ki = int(k)
                    fixed = D(repr(e['u_abs_fixed_input']))
                    u = D(e['u_abs'])
                    mag = vmag[ki]
                    if e['u_rel'] is None:
                        require(mag == 0, 'u_rel null only for zero value')
                    else:
                        require(rel_close(e['u_rel'], u / mag, D('1e-12')), 'u_rel')
                    if ki == -4:
                        require(u == fixed and 'review_trace_value' not in e, 'eps^-4 keeps structural fixed-input allowance')
                        continue
                    shift = D(e['review_trace_shift_abs'])
                    tr = e['review_trace_value']
                    require(abs(cabs(D(e['value_30d'][0]) - D(tr[0]), D(e['value_30d'][1]) - D(tr[1])) - shift)
                            <= D('1e-60') * max(mag, tmag[ki], D('1e-300')), 'shift = |value - trace|')
                    env = max(fixed, shift + TWO15 * tmag[ki])
                    require(rel_close(u, env, D('1e-60')), 'u_abs = review envelope')
                    require(u >= shift and u >= fixed * (1 - D('1e-60')), 'envelope covers trace shift and fixed-input bound')
                    require(('positive_order' in e) == (ki == 1), 'positive order labelled separately')
                    st['n'] += 1
                    if shift > fixed:
                        st['above'] += 1
                        st['graphs'].add(g['key'])
                    M = max(tmag[j] for j in tmag if -3 <= j <= max(0, ki))
                    if ki == 1:
                        st['pos'] = max(st['pos'], shift / M)
                    else:
                        st['sup'] = max(st['sup'], shift / M)
                        Mv = max(vmag[j] for j in vmag if -3 <= j <= 0)
                        st['umenv'] = max(st['umenv'], u / Mv)
    vs = ctx['verification_summary.json']['upstream_trace_shift']
    for ev, (n, above, ng) in EXPECTED_TRACE.items():
        st = stats[ev]
        require((st['n'], st['above'], len(st['graphs'])) == (n, above, ng), 'trace shift counts ' + ev)
        require((vs[ev]['entries'], vs[ev]['above_fixed_input_u_abs'], vs[ev]['graphs_above_fixed_input_u_abs']) == (n, above, ng),
                'summary trace counts ' + ev)
        require(rel_close(vs[ev]['max_shift_supported_over_M'], st['sup'], D('1e-12')), 'summary max shift ' + ev)
        require(rel_close(vs[ev]['max_shift_positive_order_over_M'], st['pos'], D('1e-12')), 'summary eps^1 shift ' + ev)
        require(rel_close(vs[ev]['max_published_U_over_M_supported'], st['umenv'], D('1e-12')), 'summary U/M ' + ev)
        require(st['umenv'] > TWO15, 'strict 2e-15 is indeed unmet')
    return '5400 envelope entries rebuilt; above fixed-input u_abs 120/2700 (27 graphs) and 2193/2700 (45 graphs)'


def check_supersession(ctx):
    vs, man = ctx['verification_summary.json'], ctx['manifest.json']
    sup = vs['supersession']
    keys = sorted(sup['superseded_keys'])
    require(sup['package'] == EIGHT and sup['superseded_by'] == 'gg-wp5-final15-amflow-upgrade', 'supersession package')
    require(len(keys) == 24 and sha('\n'.join(keys).encode()) == SUPERSEDED_SHA, 'superseded key set')
    require(sup['event'] == 'archived500' and sup['authors1tev_published_by_8hosts'] is False, 'supersession event')
    require(sup['average_versions'] is False, 'do not average')
    require(sup['structural_zero_eps_m3_pulls_above_3'] == 96 and sup['nonstructural_eps_m3_pulls_above_3'] == 192 and
            sup['eps_m3_pulls_above_3'] == 288, 'third-pole accounting')
    require(sup['retain_physical_third_poles'] is True, 'retain physical third poles')
    require(sha(vs['erratum_verbatim'].encode()) == ERRATUM_SHA, 'erratum digest')
    require(norm_ws(vs['erratum_verbatim']) in norm_ws(ctx['raw']['README.md'].decode()), 'erratum verbatim in README')
    require(man['supersedes'] == {'package': EIGHT, 'event': 'archived500', 'graphs': 24}, 'manifest supersedes')
    arch = {g['key'] for g in ctx['results.json']['graphs'] if g['event'] == 'archived'}
    require(set(keys) <= arch, 'superseded keys are in this package')
    hosts8 = {g['host'] for g in ctx['results.json']['graphs'] if g['key'] in set(keys)}
    require(hosts8 == {'D0156', 'D0157', 'D0159', 'D0464', 'D0487', 'D0490', 'D0494', 'D0499'}, '8hosts host set')
    if EIGHT + '/results.json' in ctx['priors']:
        e8 = json.loads(ctx['priors'][EIGHT + '/results.json'])
        require(sorted(g['key'] for g in e8['graphs']) == keys, 'supersession vs prior 8hosts keys')
        require({g['event'] for g in e8['graphs']} == {'archived'}, '8hosts published no authors1tev')
    return '24 archived500 graphs of %s superseded, not averaged' % EIGHT


def recompute_after(imp):
    gate = D(imp['gate'])
    out = {}
    for c, co in imp['before'].items():
        out[c] = {}
        for k, t in co.items():
            sel = [r for r in imp['replaced'] if r['chart'] == c and str(r['order']) == k]
            require(len(sel) == 15 and len({r['host'] for r in sel}) == 15, 'replace 15 hosts once each')
            delta = sum(D(r['new_value_re']) - D(r['old_value_re']) for r in sel)
            lin = D(t['linear']) + sum(D(r['new_u_abs_fixed_input']) - D(r['old_u_abs']) for r in sel)
            quad = (D(t['quadrature']) ** 2 + sum(D(r['new_u_abs_fixed_input']) ** 2 - D(r['old_u_abs']) ** 2 for r in sel)).sqrt()
            le = D(t['linear']) + sum(D(r['new_u_abs_review_envelope']) - D(r['old_u_abs']) for r in sel)
            qe = (D(t['quadrature']) ** 2 + sum(D(r['new_u_abs_review_envelope']) ** 2 - D(r['old_u_abs']) ** 2 for r in sel)).sqrt()
            td = sum(D(r['review_trace_value_re']) - D(r['old_value_re']) for r in sel)
            a = {'sum': D(t['sum']) + delta, 'linear': lin, 'quadrature': quad, 'linear_over_gate': lin / gate,
                 'quadrature_over_gate': quad / gate, 'review_envelope_linear': le, 'review_envelope_linear_over_gate': le / gate,
                 'review_envelope_quadrature_over_gate': qe / gate, 'fully_recomputed_trace_sum': D(t['sum']) + td}
            if k != '0':
                r_ = D(t['residual']) + delta
                a.update(residual=r_, absolute_over_gate=abs(r_) / gate, before_abs_over_gate=D(t['absolute_over_gate']))
                if k == '-1':
                    a.update(inferred_missing_pair_D0937_plus_D0939=-r_, signed_residual_minus_D0937_D0939=r_)
                else:
                    e8 = sum(D(r['new_value_re']) - D(r['old_value_re']) for r in sel if r['old_package'] == EIGHT)
                    a.update(only_eight_8hosts_abs_over_gate=abs(D(t['residual']) + e8) / gate,
                             fully_recomputed_trace_absolute_over_gate=abs(D(t['residual']) + td) / gate)
            else:
                a.update({j: D(t[j]) + delta for j in ('BN', 'Catani')})
            out[c][k] = a
    return out


def load_old(raw, pkg, rel, sid, cell):
    if rel.endswith('.gz'):
        d = json.loads(gzip.decompress(raw), parse_float=D)
        rows = list(d.get('graph_events', d.get('graphs')).values())
    else:
        rows = json.loads(raw, parse_float=D).get('graphs', [])
    out = {}
    for r in rows:
        if r.get('graph_id', r.get('stable_id')) != sid:
            continue
        if 'gg-two_loop_born-' + str(int(r['bubble'] == 'light-quark loop')) != cell:
            continue
        for ch, ps in r['charts'].items():
            e, mu, mode = ch.split('|')
            if e == 'archived' and mode == 'exp':
                for k, v in ps['graph']['value'].items():
                    out[(mode + '|' + mu, k)] = (D(v[0]), D(ps['graph']['u_abs'][k]))
    return out


def check_impact(ctx):
    imp, res, vs = ctx['impact_441.json'], ctx['results.json'], ctx['verification_summary.json']
    require(imp['open_never_imputed'] == ['D0937', 'D0939'], 'open pair')
    require(imp['baseline']['science_revision'] == 'af9c6947bb65bae4bd091baa92b1c445ad27459e' and
            imp['baseline']['sha256'] == PRIOR_REQUIRED['mcd5435b3bd-amflow-precision-upgrade/impact_441.json'], 'baseline pin')
    byk = {(g['key'], g['event']): g for g in res['graphs']}
    for r in imp['replaced']:
        require(r['graph'] not in ('D0937', 'D0939'), 'never impute D0937/D0939')
        g = byk[(r['key'], 'archived')]
        require(g['cell'] == 'gg-two_loop_born-1' and g['host'] == r['host'], 'replacement is a cell-1 host')
        e = g['charts'][r['chart']]['total']['orders'][str(r['order'])]
        require(r['new_value_re'] == e['value_30d'][0] and D(r['new_u_abs_fixed_input']) == D(repr(e['u_abs_fixed_input'])) and
                r['new_u_abs_review_envelope'] == e['u_abs'] and r['review_trace_value_re'] == e['review_trace_value'][0],
                'replacement rows match results.json')
    require(len(imp['replaced']) == 90, 'replacement rows')
    after = recompute_after(imp)
    for c in after:
        for k, a in after[c].items():
            require(set(a) == set(imp['after'][c][k]), 'impact fields ' + c + k)
            for j, v in a.items():
                require(D(imp['after'][c][k][j]) == v, 'impact value %s %s %s' % (c, k, j))
    for c in after:
        m1 = after[c]['-1']
        require(m1['inferred_missing_pair_D0937_plus_D0939'] > 0 and m1['signed_residual_minus_D0937_D0939'] < 0 and
                m1['inferred_missing_pair_D0937_plus_D0939'] == -m1['signed_residual_minus_D0937_D0939'], 'pair sign')
        require(m1['linear_over_gate'] < D('0.1') and m1['review_envelope_linear_over_gate'] < D('0.1'), 'eps^-1 linear < 0.1 gate')
        m2 = after[c]['-2']
        require(m2['absolute_over_gate'] < m2['before_abs_over_gate'] < m2['only_eight_8hosts_abs_over_gate'],
                'eps^-2 residual: 15 together improve, 8 alone worsen')
    head = vs['impact_441_headline']
    for c in after:
        h = head[c]
        for (k, j), hk in {('-2', 'linear_over_gate'): 'eps-2_u_lin_fixed_input', ('-2', 'review_envelope_linear_over_gate'): 'eps-2_u_lin_review_envelope',
                           ('-2', 'absolute_over_gate'): 'eps-2_catani_abs_residual', ('-2', 'before_abs_over_gate'): 'eps-2_catani_abs_residual_before',
                           ('-2', 'only_eight_8hosts_abs_over_gate'): 'eps-2_catani_abs_residual_only_8hosts_replaced',
                           ('-1', 'linear_over_gate'): 'eps-1_u_lin_fixed_input', ('-1', 'review_envelope_linear_over_gate'): 'eps-1_u_lin_review_envelope',
                           ('-1', 'inferred_missing_pair_D0937_plus_D0939'): 'eps-1_inferred_missing_pair_plus_D0937_D0939',
                           ('-1', 'signed_residual_minus_D0937_D0939'): 'eps-1_signed_residual_minus_D0937_D0939',
                           ('0', 'linear_over_gate'): 'eps0_u_lin_fixed_input', ('0', 'review_envelope_linear_over_gate'): 'eps0_u_lin_review_envelope'}.items():
            require(rel_close(h[hk], after[c][k][j], D('1e-12')), 'headline %s %s' % (c, hk))
    # priors
    present = [r for r in PRIOR_REQUIRED if r in ctx['priors']]
    require(len(present) in (0, len(PRIOR_REQUIRED)), 'incomplete prior set: %s' % present)
    notes = []
    if present:
        for rel, h in PRIOR_REQUIRED.items():
            require(sha(ctx['priors'][rel]) == h, 'prior hash ' + rel)
        mcd = json.loads(ctx['priors']['mcd5435b3bd-amflow-precision-upgrade/impact_441.json'])
        require(mcd['after'] == imp['before'] and mcd['gate'] == imp['gate'], 'baseline = public af9c6947 after')
        notes.append('baseline matched')
    checked = 0
    for r in imp['replaced']:
        pkg = r['old_package']
        if pkg == EIGHT and present:
            raw, rel = ctx['priors'][EIGHT + '/results.json'], 'results.json'
        elif pkg in ctx['optional']:
            raw, rel = ctx['optional'][pkg], PRIOR_OPTIONAL[pkg][0]
            require(sha(raw) == PRIOR_OPTIONAL[pkg][1], 'optional prior hash ' + pkg)
        else:
            continue
        sid, cell = r['key'].split('|')
        old = load_old(raw, pkg, rel, sid, cell)[(r['chart'], str(r['order']))]
        require(old == (D(r['old_value_re']), D(r['old_u_abs'])), 'old public value ' + r['graph'])
        checked += 1
    notes.append('%d/90 old public entries cross-checked' % checked)
    ctx.setdefault('mode', 'with priors' if present else 'standalone')
    return 'after-state rebuilt exactly; ' + '; '.join(notes)


def check_audit(ctx):
    vs = ctx['verification_summary.json']
    a = {x['package']: x['uses_6912e854'] for x in vs['program_wide_6912e854_audit']['packages']}
    want = {'gg-wp5-8hosts-precision-upgrade': 'yes', 'gg-wp4-top5-precision-upgrade': 'no', 'gg-wp6-14hosts-amflow-upgrade': 'no',
            'wp3-soft-fivepoint-amflow-upgrade': 'no', 'gg-topside6-wp5-top6-precision-upgrade': 'WP5 only',
            'gg-threepoint26-wp5-next7-precision-upgrade': 'WP5 only', 'gg-wp4-rem19-d0431-d0432-precision-upgrade': 'no',
            'mcd5435b3bd-amflow-precision-upgrade': 'no'}
    require(a == want, '6912e854 audit table')
    return '8 packages audited'


CHECKS = [check_manifest, check_privacy, check_identity, check_label, check_envelopes, check_supersession, check_impact, check_audit]


def run(ctx, quiet=False):
    out = []
    for f in CHECKS:
        msg = f(ctx)
        out.append((f.__name__, msg))
        if not quiet:
            print('PASS %-20s %s' % (f.__name__[6:], msg))
    return out


def reseal(ctx, name):
    ctx['raw'][name] = (json.dumps(ctx[name], indent=1, ensure_ascii=True) + '\n').encode()
    lines = ['%s  %s' % (sha(ctx['raw'][f]), f) for f in FILES]
    ctx['raw']['MANIFEST.sha256'] = ('\n'.join(lines) + '\n').encode()


def negative_controls(base):
    def nc_tamper(c):
        c['raw']['results.json'] = c['raw']['results.json'].replace(b'"release-with-label"', b'"release-with-lab3l"', 1)

    def nc_swap_key(c):
        g = c['results.json']['graphs']
        a = next(x for x in g if x['cell'].endswith('-1'))
        b = next(x for x in g if x['cell'].endswith('-0') and x['host'] == a['host'])
        a['stable_id'], b['stable_id'] = b['stable_id'], a['stable_id']
        reseal(c, 'results.json')

    def nc_count(c):
        c['manifest.json']['new_graph_count'] = 1
        reseal(c, 'manifest.json')

    def nc_envelope(c):
        for g in c['results.json']['graphs']:
            if g['event'] == 'authors1tev':
                e = g['charts']['raw|mu2=1']['long']['orders']['0']
                u = D(e['review_trace_shift_abs']) / 2
                e['u_abs'] = str(u)
                e['u_rel'] = float(u / cabs(*e['value_30d']))  # keep u_rel consistent: only the envelope rule may catch it
                break
        reseal(c, 'results.json')

    def nc_supersession(c):
        c['verification_summary.json']['supersession']['superseded_keys'].pop()
        reseal(c, 'verification_summary.json')

    def nc_average(c):
        c['verification_summary.json']['supersession']['average_versions'] = True
        reseal(c, 'verification_summary.json')

    def nc_pair_sign(c):
        for chart_after in c['impact_441.json']['after'].values():
            p = chart_after['-1']['inferred_missing_pair_D0937_plus_D0939']
            chart_after['-1']['inferred_missing_pair_D0937_plus_D0939'] = chart_after['-1']['signed_residual_minus_D0937_D0939']
            chart_after['-1']['signed_residual_minus_D0937_D0939'] = p
        reseal(c, 'impact_441.json')

    def nc_impact_value(c):
        a = c['impact_441.json']['after']['exp|mu2=1']['-1']
        a['linear_over_gate'] = str(D(a['linear_over_gate']) * (1 + D('1e-9')))
        reseal(c, 'impact_441.json')

    def nc_priors(c):
        if c['priors']:
            c['priors'].pop(EIGHT + '/results.json')
        else:
            c['priors']['mcd5435b3bd-amflow-precision-upgrade/impact_441.json'] = b'{}'

    def nc_label(c):
        c['manifest.json']['release_label'] = c['manifest.json']['release_label'].replace('Retain central values. ', '')
        reseal(c, 'manifest.json')

    def nc_strict_claim(c):
        c['verification_summary.json']['strict_2e-15_fixed_input_claim']['met'] = True
        reseal(c, 'verification_summary.json')

    def nc_privacy(c):
        c['raw']['README.md'] = c['raw']['README.md'] + ('\nContact: someone' + chr(64) + 'example.org\n').encode()
        lines = ['%s  %s' % (sha(c['raw'][f]), f) for f in FILES]
        c['raw']['MANIFEST.sha256'] = ('\n'.join(lines) + '\n').encode()

    def nc_structural(c):
        c['verification_summary.json']['supersession']['nonstructural_eps_m3_pulls_above_3'] = 0
        reseal(c, 'verification_summary.json')

    ncs = [nc_tamper, nc_swap_key, nc_count, nc_envelope, nc_supersession, nc_average, nc_pair_sign, nc_impact_value,
           nc_priors, nc_label, nc_strict_claim, nc_privacy, nc_structural]
    detected = 0
    for nc in ncs:
        c = copy.deepcopy(base)
        nc(c)
        try:
            run(c, quiet=True)
            print('MISSED %s' % nc.__name__)
        except (ValueError, KeyError, StopIteration) as e:
            detected += 1
            print('DETECTED %-18s (%s)' % (nc.__name__[3:], str(e)[:70]))
    return detected, len(ncs)


def main():
    ctx = load()
    try:
        out = run(ctx)
    except (ValueError, KeyError) as e:
        print('VERIFY: FAIL (%s)' % e)
        return 1
    msg = 'VERIFY: PASS, %d/%d checks, mode=%s' % (len(out), len(CHECKS), ctx.get('mode'))
    if '--negative-control' in sys.argv:
        base = load()
        d, n = negative_controls(base)
        msg += ', %d/%d negative controls detected' % (d, n)
        if d != n:
            print(msg.replace('PASS', 'FAIL'))
            return 1
    print(msg)
    return 0


if __name__ == '__main__':
    sys.exit(main())
