"""Offline verifier for benchmarks/gg-wp5-top6-next7-13hosts-remediation (Python 3.8+, standard library only).

python3 -B verify.py                      run all checks
python3 -B verify.py --negative-control   also run the in-memory negative controls (all must be detected)

Prior files are optional. If all four required priors are present at their repository locations
(benchmarks/gg-wp5-final15-amflow-upgrade/impact_441.json and results.json,
benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json and
benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json) the verifier also checks the
441-graph baseline, every replaced old public entry, the partial supersession key sets, the 24
previously withheld columns and the 28-host WP5 coverage against them. A partial prior set fails.
"""
import copy
import hashlib
import json
import re
import sys
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 90
ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parent
PKG = 'gg-wp5-top6-next7-13hosts-remediation'
TOP6 = 'gg-topside6-wp5-top6-precision-upgrade'
NEXT7 = 'gg-threepoint26-wp5-next7-precision-upgrade'
F15 = 'gg-wp5-final15-amflow-upgrade'
FILES = ('README.md', 'results.json', 'impact_441.json', 'manifest.json', 'verification_summary.json', 'verify.py')
LABEL_SHA = 'eafb5889b3c9fba5a44a2e0835b193a44dd6594d33cb9c8559b3184c8e4cbb64'
ERRATUM_SHA = '923b93aa81676419321e41782dadb1b7e0f7fbcd1a3452d2f574c3875389bdc1'
ROSTER_SHA = '2f503235112106998d84a67ea540534f0e0da1c698a10f240946501667278366'
RELEASE_SHA = 'c67d2f3082ac0a671bba75f8ecf2dc2fed62815a4bc60d72af61fe0719a41fc2'
SUPERSEDED_SHA = {TOP6: '2db6f90cb3610afab5dd3b7ea1866b613d85ee1941cca7b007f5dd87fbbc9def', NEXT7: '44d9dbf18163b3c6b9a344366222034e1a97969f825d5ba1f673f2dc8113215d'}
UNWITHHELD_SHA = '66c5862af82ab61b05c27674283fe80027bbc2a564320010cff3f7dc60801b9c'
PRIOR_REQUIRED = {
    F15 + '/impact_441.json': 'b187899a7d7e3bdcf203426012328c36a627b2fb7948ba551656c781e5917737',
    F15 + '/results.json': '0051bec781e7b4cdccea95a4a106b1e5770856637aef018fd693af7a7c044959',
    TOP6 + '/results.json': 'a42d4b24a239fd1c106bc7ae52aa437b44355d8a61026f7b501959fd1fbdadee',
    NEXT7 + '/results.json': 'acb9cddff64c89a29b2f1bb0546e1ba0116660abeb771fb13b62d1b95df041a7',
}
BASELINE_REV = '179b5d90735f8e4786558971b92add175983835a'
PUBLIC = [2251, 4482]
LONG_PHYSICAL_HOSTS = ('D0160', 'D0165', 'D0166')
HEADLINE_4G = {
    "exp|mu2=1": {
        "eps-1_inferred_missing_pair_plus_D0937_D0939": "1.186e-07",
        "eps-1_signed_residual_minus_D0937_D0939": "-1.186e-07",
        "eps-1_u_lin_fixed_input": "0.09258",
        "eps-1_u_lin_review_release": "0.09258",
        "eps-2_catani_abs_residual": "1.177e-05",
        "eps-2_catani_abs_residual_before": "0.0002377",
        "eps-2_independent_flow_abs_residual": "1.18e-05",
        "eps-2_shrink_central": "20.19",
        "eps-2_shrink_independent_flow": "20.15",
        "eps-2_u_lin_fixed_input": "6.092e-05",
        "eps-2_u_lin_review_release": "6.097e-05",
        "eps-2_u_quad_fixed_input": "1.148e-05",
        "eps0_u_lin_fixed_input": "1.618",
        "eps0_u_lin_review_release": "1.618"
    },
    "exp|mu=mt": {
        "eps-1_inferred_missing_pair_plus_D0937_D0939": "1.186e-07",
        "eps-1_signed_residual_minus_D0937_D0939": "-1.186e-07",
        "eps-1_u_lin_fixed_input": "0.09251",
        "eps-1_u_lin_review_release": "0.09251",
        "eps-2_catani_abs_residual": "3.429e-06",
        "eps-2_catani_abs_residual_before": "2.814e-05",
        "eps-2_independent_flow_abs_residual": "3.431e-06",
        "eps-2_shrink_central": "8.207",
        "eps-2_shrink_independent_flow": "8.203",
        "eps-2_u_lin_fixed_input": "1.183e-06",
        "eps-2_u_lin_review_release": "1.195e-06",
        "eps-2_u_quad_fixed_input": "2.026e-07",
        "eps0_u_lin_fixed_input": "3.525",
        "eps0_u_lin_review_release": "3.525"
    }
}
ONE = D(1)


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
    ctx = {'raw': raw, 'priors': {}}
    for f in ('results.json', 'impact_441.json', 'manifest.json', 'verification_summary.json'):
        ctx[f] = json.loads(raw[f])
    for rel in PRIOR_REQUIRED:
        p = bench / rel
        if p.exists():
            ctx['priors'][rel] = p.read_bytes()
    return ctx


def prior(ctx, rel):
    cache = ctx.setdefault('_prior_json', {})
    if rel not in cache:
        cache[rel] = json.loads(ctx['priors'][rel])
    return cache[rel]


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
    """Union of the strict scanners of the af9c6947 and 179b5d90 packages (literals split)."""
    banned = ('sha' + 'red', 'ho' + 'me', 'com' + 'mon', 'us' + 'ers', 'sc' + 'ratch', 'tm' + 'p', 'ro' + 'ot', 'm' + 'nt')
    words = ('sec' + 'ret', 'to' + 'ken', 'pass' + 'word', 'licen' + '[cs]e', 'e' + 'mail', 'user' + 'name', 'sl' + 'urm',
             'sba' + 'tch', 'ube' + 'lix', 'itph' + 'lies', 'vhi' + 'rschi', 'hir' + 'schi', 'job' + '[ _-]?id',
             'api' + '[ _-]?key', 'bear' + 'er', 'p' + 'bs', 's' + 'run', 'sque' + 'ue', 'sche' + 'duler',
             'cred' + 'ential', 'oa' + 'uth', 'gm' + 'ail')
    pat = re.compile(chr(64) + r'|(?i:/(?:' + '|'.join(banned) + r')\b|\b(?:' + '|'.join(words) +
                     r')s?\b|(?:neon|astra|op[0-9])-v|gh[pousr]_|gith' + 'ub_pat_|sk-[a-z0-9]{16,}|https?:/)'
                     r'|(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])'
                     r'|(?<![A-Za-z0-9])(' + '|'.join(ch * 2 for ch in 'abcdefhijklmnorstuvwxyz') + r')(?![A-Za-z0-9])')
    return [n for n, line in enumerate(text.splitlines(), 1) if pat.search(line)]


def check_privacy(ctx):
    for f in FILES:
        hits = privacy_scan(ctx['raw'][f].decode())
        require(not hits, 'privacy %s line %s' % (f, hits[:3]))
    return '0 hits in %d files' % len(FILES)


def check_priors(ctx):
    present = [r for r in PRIOR_REQUIRED if r in ctx['priors']]
    require(len(present) in (0, len(PRIOR_REQUIRED)), 'incomplete prior set: %s' % present)
    for rel in present:
        require(sha(ctx['priors'][rel]) == PRIOR_REQUIRED[rel], 'prior hash ' + rel)
    ctx['mode'] = 'with priors' if present else 'standalone'
    return '%d/%d required priors present (%s)' % (len(present), len(PRIOR_REQUIRED), ctx['mode'])


def check_identity(ctx):
    res, man, vs = ctx['results.json'], ctx['manifest.json'], ctx['verification_summary.json']
    for d in (res, man, vs):
        require(d.get('new_graph_count') == 0, 'new_graph_count')
        require(d.get('public_counts') == PUBLIC, 'public_counts')
    gs = res['graphs']
    require(len(gs) == 78, 'graph-event count')
    seen = set()
    for g in gs:
        require(g['key'] == g['stable_id'] + '|' + g['cell'], 'key = stable_id|cell')
        require(g['cell'] in ('gg-two_loop_born-0', 'gg-two_loop_born-1'), 'cell')
        require(g['cell'].endswith('-1') == (g['bubble'] == 'light-quark loop'), 'cell/bubble')
        require(g['already_public'] is True and g['new_graph'] is False, 'already public')
        require(g['graph'] not in ('D0937', 'D0939'), 'D0937/D0939 never imputed')
        require(g['ruling'] == 'release-with-label', 'ruling')
        require((g['event'], g['event_name']) in (('archived', 'archived500'), ('authors1tev', 'authors1tev')), 'event')
        require(g['previous_public_package'] in (TOP6, NEXT7), 'previous package')
        k = (g['key'], g['event'])
        require(k not in seen, 'duplicate key/event')
        seen.add(k)
        trace_src = g['host'] == 'D0166' and g['event'] == 'authors1tev'
        require(g['numerator_source'] == ('independent 256-bit trace bank' if trace_src else 'native 224-bit'),
                'numerator source (D0166 authors1tev 256-bit trace replacement only)')
    roster = sorted({'|'.join((g['key'], g['graph'], g['host'], g['bubble'])) for g in gs})
    require(len(roster) == 39 and sha('\n'.join(roster).encode()) == ROSTER_SHA, 'roster digest')
    mro = sorted('|'.join((r['stable_id'] + '|' + r['cell'], r['display_name'], r['host'], r['bubble'])) for r in man['graphs'])
    require(mro == roster, 'manifest roster')
    for ev in ('archived', 'authors1tev'):
        require(sum(g['event'] == ev for g in gs) == 39, 'events')
    require(len({g['host'] for g in gs}) == 13, 'hosts')
    disp = {'release': 0, 'release-with-label': 39, 'withheld': 0}
    for d in (res, vs, man):
        require({k: d['dispositions'][k] for k in disp} == disp, 'dispositions')
    return '39 graphs x 2 events, 13 hosts, keyed on (stable_id, cell); D0166 authors1tev on the 256-bit trace'


def check_label(ctx):
    res, man, vs = ctx['results.json'], ctx['manifest.json'], ctx['verification_summary.json']
    readme = norm_ws(ctx['raw']['README.md'].decode())
    lab = res['release_label']
    require(sha(lab.encode()) == LABEL_SHA, 'label digest')
    require(man['release_label'] == lab and vs['release_label'] == lab, 'label verbatim in manifest/summary')
    require(norm_ws(lab) in readme, 'label verbatim in README')
    err = vs['erratum_verbatim']
    require(sha(err.encode()) == ERRATUM_SHA, 'erratum digest')
    require(man['erratum'] == err and res['erratum'] == err, 'erratum verbatim in manifest/results')
    require(norm_ws(err) in readme, 'erratum verbatim in README')
    return 'reviewer label verbatim in 4 files, erratum verbatim in 4 files'


def check_release_bounds(ctx):
    res, vs = ctx['results.json'], ctx['verification_summary.json']
    lines, six, umax = [], [], {}
    sz_c = sz_t = 0
    tol = D('1e-17')
    for g in res['graphs']:
        for c, parts in g['charts'].items():
            for p, obj in parts.items():
                O = obj['orders']
                require(sorted(map(int, O)) == list(range(-4, 2)), 'orders -4..1')
                for k, e in O.items():
                    ki = int(k)
                    u = D(e['u_abs'])
                    v = e['value_30d']
                    y = cabs(*v)
                    tr, fl = e['review_trace_value'], e['review_independent_flow_value']
                    prod = D(e['u_abs_producer'])
                    m = max(prod, D(repr(e['u_abs_fixed_input'])), D(e['review_suggested_u_abs']), D(e['review_full_u_abs']))
                    if e['structural_zero']:
                        m = max(m, y, cabs(*tr), cabs(*fl))
                    require(m <= u, 'release_u_abs below the review bound')
                    require(u <= m * (ONE + tol) and len(u.normalize().as_tuple().digits) <= 18,
                            'release_u_abs is the 18-digit outward rounding')
                    require(u > prod, 'release_u_abs above the producer allowance')
                    sf = cabs(D(v[0]) - D(fl[0]), D(v[1]) - D(fl[1]))
                    st = cabs(D(v[0]) - D(tr[0]), D(v[1]) - D(tr[1]))
                    require(u >= sf and u >= st, 'release_u_abs covers both independent shifts')
                    if e['u_rel'] is None:
                        require(y == 0, 'u_rel null only for zero value')
                    else:
                        require(rel_close(e['u_rel'], u / y, D('1e-12')), 'u_rel')
                    require(('positive_order' in e) == (ki == 1), 'positive order labelled separately')
                    if sf > prod:
                        six.append('|'.join((g['graph'], g['event_name'], c, p, k)))
                    if e['structural_zero']:
                        sz_c += y > prod
                        sz_t += cabs(*tr) > prod
                    if ki >= -3:
                        evkey = g['event_name'] + '|' + ('eps1' if ki == 1 else 'supported')
                        umax[evkey] = max(umax.get(evkey, D(0)), u / D(e['review_M']))
                    lines.append('|'.join((g['key'], g['event'], c, p, k, e['u_abs'])))
    require(len(lines) == 5616 and sha('\n'.join(sorted(lines)).encode()) == RELEASE_SHA, 'release_u_abs digest (26 review files)')
    rb = vs['release_u_abs']
    want6 = sorted('|'.join((gr, 'authors1tev', c, 'long', '-3')) for gr in ('D0492', 'D0372', 'D0863') for c in ('raw|mu2=1', 'exp|mu2=1'))
    require(sorted(six) == want6, 'six independent shifts above producer allowances')
    require(sorted('|'.join((s['graph'], s['event'], s['chart'], s['part'], str(s['order']))) for s in rb['six_shifts']) == want6,
            'summary six shifts')
    require((sz_c, sz_t) == (45, 36) and (rb['structural_central_above_producer'], rb['structural_trace_above_producer']) == (45, 36),
            'structural-zero rounding shortfalls 45/36')
    require(rb['entries'] == 5616 and rb['raised_above_producer'] == 5616, 'summary entry counts')
    for evkey, val in umax.items():
        require(rel_close(rb['max_U_over_M'][evkey], val, D('1e-12')), 'summary release U/M ' + evkey)
    return '5616 release_u_abs entries rebuilt; 6 shifts and 45/36 structural shortfalls covered'


def check_third_poles(ctx):
    res, vs = ctx['results.json'], ctx['verification_summary.json']
    n = {'structural': 0, 'physical': 0}
    for g in res['graphs']:
        for c, parts in g['charts'].items():
            for p, obj in parts.items():
                e = obj['orders']['-3']
                cls = e['third_pole']
                require(cls == ('structural' if e['structural_zero'] else 'physical'), 'third-pole class matches flag')
                if cls == 'structural':
                    require(p == 'long' and g['host'] not in LONG_PHYSICAL_HOSTS, 'structural only in identified long parts')
                    require(D(e['u_abs']) >= cabs(*e['value_30d']), 'structural zero covered by u_abs')
                n[cls] += 1
    tp = vs['third_poles']
    require((n['structural'], n['physical']) == (240, 696), 'third-pole count 240/696')
    require((tp['entries'], tp['structural'], tp['physical']) == (936, 240, 696), 'summary third-pole count')
    require((tp['restored_structural'], tp['restored_physical']) == (12, 12) and tp['retain_physical'] is True, 'restored third poles')
    return '936 eps^-3 entries: 240 structural, 696 physical (retained)'


def check_unwithholding(ctx):
    res, vs = ctx['results.json'], ctx['verification_summary.json']
    uw = vs['previously_withheld_columns_released']
    cols = sorted('|'.join((x['key'], x['chart'], x['part'])) for x in uw['columns'])
    require(len(cols) == 24 and sha('\n'.join(cols).encode()) == UNWITHHELD_SHA, 'un-withheld column set')
    require(sorted(uw['graphs']) == ['D0372', 'D0492', 'D0863'] and uw['event'] == 'authors1tev' and uw['remaining_withheld'] == 0,
            'un-withholding summary')
    byk = {(g['key'], g['event']): g for g in res['graphs']}
    for x in uw['columns']:
        g = byk[(x['key'], 'authors1tev')]
        require(g['graph'] in ('D0492', 'D0372', 'D0863') and g['ruling'] == 'release-with-label', 'released graph')
        require(sorted(g['charts'][x['chart']][x['part']]['orders']) == sorted(str(k) for k in range(-4, 2)),
                'released column has orders -4..1 (eps^1 separately reviewed)')
    for g in res['graphs']:
        want = ['long', 'total'] if (g['graph'] in ('D0492', 'D0372', 'D0863') and g['event'] == 'authors1tev') else []
        require(g['previously_withheld_parts_now_released'] == want, 'withheld parts per graph')
    if ctx['mode'] == 'with priors':
        n7 = prior(ctx, NEXT7 + '/results.json')
        ours = {g['key'] for g in res['graphs']}
        st = []
        for pkg in (TOP6, NEXT7):
            for t in prior(ctx, pkg + '/results.json')['graphs']:
                if t['key'] not in ours:
                    continue
                for ev, v in t['events'].items():
                    for c, parts in v['charts'].items():
                        for p, b in parts.items():
                            if 'orders' not in b:
                                require(ev == 'authors1tev', 'withheld only at authors1tev')
                                st.append('|'.join((t['key'], c, p)))
        require(sorted(st) == cols, 'prior next7 withheld columns = released columns')
        require(n7['schema'].startswith(NEXT7), 'next7 prior schema')
    return '24 authors1tev long/total columns of D0492, D0372, D0863 released, 0 withheld'


def check_supersession(ctx):
    res, vs, man = ctx['results.json'], ctx['verification_summary.json'], ctx['manifest.json']
    sup = vs['supersession']
    require(sup['average_versions'] is False and sup['events'] == ['archived500', 'authors1tev'], 'supersession events, no averaging')
    want = {TOP6: (18, 12), NEXT7: (21, 26)}
    ours = {}
    for g in res['graphs']:
        ours.setdefault(g['previous_public_package'], set()).add(g['key'])
    for pkg, (ns, nu) in want.items():
        s = sup['packages'][pkg]
        keys = sorted(s['superseded_keys'])
        require(len(keys) == ns and sha('\n'.join(keys).encode()) == SUPERSEDED_SHA[pkg], 'superseded keys ' + pkg)
        require(s['unchanged_graphs'] == nu and set(keys) == ours.get(pkg, set()), 'supersession counts ' + pkg)
        require(man['supersedes'][pkg] == {'superseded_graphs': ns, 'unchanged_graphs': nu}, 'manifest supersedes ' + pkg)
        if ctx['mode'] == 'with priors':
            pk = [t['key'] for t in prior(ctx, pkg + '/results.json')['graphs']]
            require(len(pk) == ns + nu and set(keys) <= set(pk), 'prior package key set ' + pkg)
    cov = vs['wp5_6912e854_coverage']
    require((cov['box_hosts'], cov['graphs'], cov['remaining_on_6912e854']) == (28, 84, 0), 'WP5 coverage 28 hosts / 84 graphs')
    if ctx['mode'] == 'with priors':
        f15 = prior(ctx, F15 + '/results.json')
        h15 = {g['host'] for g in f15['graphs']}
        k15 = {g['key'] for g in f15['graphs']}
        h13 = {g['host'] for g in res['graphs']}
        k13 = {g['key'] for g in res['graphs']}
        require(len(h15) == 15 and not (h15 & h13) and len(h15 | h13) == 28, 'final15 + 13 hosts = 28 WP5 box hosts')
        require(len(k15) == 45 and not (k15 & k13) and len(k15 | k13) == 84, 'final15 + 39 graphs = 84')
    return 'top6 18/30 and next7 21/47 graphs superseded, not averaged; 28 WP5 box hosts (84 graphs) off 6912e854'


def recompute_after(imp):
    gate = D(imp['gate'])
    out = {}
    for c, co in imp['before'].items():
        out[c] = {}
        for k, v in co.items():
            sel = [r for r in imp['replaced'] if r['chart'] == c and str(r['order']) == k]
            require(len(sel) == 13 and len({r['host'] for r in sel}) == 13, 'replace 13 hosts once each')
            ds = dt = df = du = dr = dp = dq = D(0)
            for r in sel:
                x, u = D(r['old_value_re']), D(r['old_u_abs'])
                ds += D(r['new_value_re']) - x
                dt += D(r['review_trace_value_re']) - x
                df += D(r['review_independent_flow_value_re']) - x
                du += D(r['new_u_abs_fixed_input']) - u
                dr += D(r['new_u_abs_release']) - u
                dp += D(r['new_u_abs_producer']) - u
                dq += D(r['new_u_abs_fixed_input']) ** 2 - u ** 2
            s, lin, rv = D(v['sum']), D(v['linear']), D(v['review_envelope_linear'])
            quad = (D(v['quadrature']) ** 2 + dq).sqrt()
            a = dict(sum=s + ds, delta_sum_13hosts=ds, trace_numerator_sum=s + dt, independent_flow_sum=s + df, linear=lin + du,
                     linear_over_gate=(lin + du) / gate, quadrature=quad, quadrature_over_gate=quad / gate,
                     envelope_linear_over_gate=(lin + dp) / gate, review_envelope_linear_over_gate=(rv + dr) / gate,
                     review_envelope_linear=rv + dr)
            if k != '0':
                b = D(v['residual'])
                a.update(residual=b + ds, absolute_over_gate=abs(b + ds) / gate, before_abs_over_gate=abs(b) / gate,
                         trace_numerator_absolute_over_gate=abs(b + dt) / gate, independent_flow_absolute_over_gate=abs(b + df) / gate)
                if k == '-1':
                    a.update(inferred_missing_pair_D0937_plus_D0939=-(b + ds), signed_residual_minus_D0937_D0939=b + ds)
                else:
                    a.update(shrink=abs(b / (b + ds)), trace_shrink=abs(b / (b + df)))
            else:
                a.update(BN=D(v['BN']) + ds, Catani=D(v['Catani']) + ds)
            out[c][k] = a
    return out


HEAD_MAP = {
    'eps-2_catani_abs_residual_before': ('-2', 'before_abs_over_gate'),
    'eps-2_catani_abs_residual': ('-2', 'absolute_over_gate'),
    'eps-2_shrink_central': ('-2', 'shrink'),
    'eps-2_shrink_independent_flow': ('-2', 'trace_shrink'),
    'eps-2_independent_flow_abs_residual': ('-2', 'independent_flow_absolute_over_gate'),
    'eps-2_u_lin_fixed_input': ('-2', 'linear_over_gate'),
    'eps-2_u_quad_fixed_input': ('-2', 'quadrature_over_gate'),
    'eps-2_u_lin_review_release': ('-2', 'review_envelope_linear_over_gate'),
    'eps-1_u_lin_fixed_input': ('-1', 'linear_over_gate'),
    'eps-1_u_lin_review_release': ('-1', 'review_envelope_linear_over_gate'),
    'eps-1_inferred_missing_pair_plus_D0937_D0939': ('-1', 'inferred_missing_pair_D0937_plus_D0939'),
    'eps-1_signed_residual_minus_D0937_D0939': ('-1', 'signed_residual_minus_D0937_D0939'),
    'eps0_u_lin_fixed_input': ('0', 'linear_over_gate'),
    'eps0_u_lin_review_release': ('0', 'review_envelope_linear_over_gate'),
}


def check_impact(ctx):
    imp, res, vs = ctx['impact_441.json'], ctx['results.json'], ctx['verification_summary.json']
    require(imp['open_never_imputed'] == ['D0937', 'D0939'], 'open pair')
    require(imp['baseline']['science_revision'] == BASELINE_REV and imp['baseline']['sha256'] == PRIOR_REQUIRED[F15 + '/impact_441.json'],
            'baseline pin')
    byk = {(g['key'], g['event']): g for g in res['graphs']}
    require(len(imp['replaced']) == 78, 'replacement rows')
    for r in imp['replaced']:
        require(r['graph'] not in ('D0937', 'D0939'), 'never impute D0937/D0939')
        g = byk[(r['key'], 'archived')]
        require(g['cell'] == 'gg-two_loop_born-1' and g['host'] == r['host'] == g['graph'], 'replacement is a cell-1 host')
        require(r['old_package'] == g['previous_public_package'], 'old package')
        e = g['charts'][r['chart']]['total']['orders'][str(r['order'])]
        require(r['new_value_re'] == e['value_30d'][0] and r['new_u_abs_release'] == e['u_abs'] and
                r['review_trace_value_re'] == e['review_trace_value'][0] and
                r['review_independent_flow_value_re'] == e['review_independent_flow_value'][0] and
                rel_close(r['new_u_abs_fixed_input'], repr(e['u_abs_fixed_input']), D('1e-70')) and
                rel_close(r['new_u_abs_producer'], e['u_abs_producer'], D('1e-70')), 'replacement rows match results.json')
    after = recompute_after(imp)
    for c in after:
        for k, a in after[c].items():
            require(set(a) == set(imp['after'][c][k]), 'impact fields ' + c + k)
            for j, v in a.items():
                require(D(imp['after'][c][k][j]) == v, 'impact value %s %s %s' % (c, k, j))
        m1 = after[c]['-1']
        require(m1['inferred_missing_pair_D0937_plus_D0939'] > 0 and m1['signed_residual_minus_D0937_D0939'] < 0 and
                m1['inferred_missing_pair_D0937_plus_D0939'] == -m1['signed_residual_minus_D0937_D0939'], 'pair sign')
        require(m1['linear_over_gate'] < D('0.1') and m1['review_envelope_linear_over_gate'] < D('0.1'), 'eps^-1 linear < 0.1 gate')
        m2 = after[c]['-2']
        require(m2['absolute_over_gate'] < m2['before_abs_over_gate'] and m2['shrink'] > 8, 'eps^-2 Catani residual shrinks')
    head = vs['impact_441_headline']
    for c in after:
        for hk, (k, j) in HEAD_MAP.items():
            require(rel_close(head[c][hk], after[c][k][j], D('1e-12')), 'headline %s %s' % (c, hk))
            require('%.4g' % after[c][k][j] == HEADLINE_4G[c][hk], 'pinned headline %s %s' % (c, hk))
    notes = []
    if ctx['mode'] == 'with priors':
        f15 = prior(ctx, F15 + '/impact_441.json')
        require(f15['after'] == imp['before'] and f15['gate'] == imp['gate'], 'baseline = public 179b5d90 after')
        old = {}
        want = {r['key'] for r in imp['replaced']}
        for pkg in (TOP6, NEXT7):
            for t in prior(ctx, pkg + '/results.json')['graphs']:
                if t['key'] not in want:
                    continue
                ev = t['events']['archived500']
                for c in ('exp|mu2=1', 'exp|mu=mt'):
                    o = ev['charts'][c]['total']['orders']
                    for k, x in o.items():
                        old[(t['key'], c, int(k))] = (x['value_30d'][0], str(x['u_abs']), pkg)
        for r in imp['replaced']:
            require(old[(r['key'], r['chart'], r['order'])] == (r['old_value_re'], r['old_u_abs'], r['old_package']),
                    'old public value ' + r['graph'])
        notes.append('baseline matched; 78/78 old public entries cross-checked')
    return 'after-state rebuilt exactly' + ('; ' + '; '.join(notes) if notes else '')


CHECKS = [check_manifest, check_privacy, check_priors, check_identity, check_label, check_release_bounds, check_third_poles,
          check_unwithholding, check_supersession, check_impact]


def run(ctx, quiet=False):
    out = []
    for f in CHECKS:
        msg = f(ctx)
        out.append((f.__name__, msg))
        if not quiet:
            print('PASS %-18s %s' % (f.__name__[6:], msg))
    return out


def reseal(ctx, name):
    ctx['raw'][name] = (json.dumps(ctx[name], indent=1, ensure_ascii=True) + '\n').encode()
    ctx['raw']['MANIFEST.sha256'] = ''.join('%s  %s\n' % (sha(ctx['raw'][f]), f) for f in FILES).encode()


def negative_controls(base):
    def first(c, pred):
        return next(g for g in c['results.json']['graphs'] if pred(g))

    def nc_tamper(c):
        c['raw']['results.json'] = c['raw']['results.json'].replace(b'"release-with-label"', b'"release-with-lab3l"', 1)

    def nc_swap_key(c):
        a = first(c, lambda x: x['cell'].endswith('-1'))
        b = first(c, lambda x: x['cell'].endswith('-0') and x['host'] == a['host'] and x['event'] == a['event'])
        a['stable_id'], b['stable_id'] = b['stable_id'], a['stable_id']
        reseal(c, 'results.json')

    def nc_count(c):
        c['manifest.json']['new_graph_count'] = 1
        reseal(c, 'manifest.json')

    def nc_release_below(c):
        e = first(c, lambda x: x['event'] == 'authors1tev')['charts']['raw|mu2=1']['long']['orders']['0']
        u = D(e['review_full_u_abs']) * (1 - D('1e-6'))
        e['u_abs'] = str(u)
        e['u_rel'] = float(u / cabs(*e['value_30d']))
        reseal(c, 'results.json')

    def nc_third_count(c):
        tp = c['verification_summary.json']['third_poles']
        tp['structural'], tp['physical'] = 239, 697
        reseal(c, 'verification_summary.json')

    def nc_third_flag(c):
        for g in c['results.json']['graphs']:
            e = g['charts']['exp|mu2=1']['long']['orders']['-3']
            if e['structural_zero']:
                e['structural_zero'] = False
                e['third_pole'] = 'physical'
                break
        reseal(c, 'results.json')

    def nc_unwithheld_missing(c):
        c['verification_summary.json']['previously_withheld_columns_released']['columns'].pop()
        reseal(c, 'verification_summary.json')

    def nc_unwithheld_graph(c):
        first(c, lambda x: x['graph'] == 'D0863' and x['event'] == 'authors1tev')['previously_withheld_parts_now_released'] = []
        reseal(c, 'results.json')

    def nc_catani_shrink(c):
        a = c['impact_441.json']['after']['exp|mu2=1']['-2']
        a['shrink'] = str(D(a['shrink']) * D('1.01'))
        reseal(c, 'impact_441.json')

    def nc_catani_residual(c):
        a = c['impact_441.json']['after']['exp|mu=mt']['-2']
        a['absolute_over_gate'] = a['before_abs_over_gate']
        reseal(c, 'impact_441.json')

    def nc_headline(c):
        h = c['verification_summary.json']['impact_441_headline']['exp|mu2=1']
        h['eps-2_shrink_independent_flow'] = h['eps-2_shrink_independent_flow'] * 1.001
        reseal(c, 'verification_summary.json')

    def nc_pair_sign(c):
        for ca in c['impact_441.json']['after'].values():
            m = ca['-1']
            m['inferred_missing_pair_D0937_plus_D0939'], m['signed_residual_minus_D0937_D0939'] = \
                m['signed_residual_minus_D0937_D0939'], m['inferred_missing_pair_D0937_plus_D0939']
        reseal(c, 'impact_441.json')

    def nc_priors(c):
        if c['priors']:
            c['priors'].pop(NEXT7 + '/results.json')
        else:
            c['priors'][F15 + '/impact_441.json'] = b'{}'

    def nc_label(c):
        c['manifest.json']['release_label'] = c['manifest.json']['release_label'].replace('Retain physical third poles. ', '')
        reseal(c, 'manifest.json')

    def nc_erratum(c):
        v = c['verification_summary.json']
        v['erratum_verbatim'] = v['erratum_verbatim'].replace('Do not average versions. ', '')
        reseal(c, 'verification_summary.json')

    def nc_supersession(c):
        c['verification_summary.json']['supersession']['packages'][NEXT7]['superseded_keys'].pop()
        reseal(c, 'verification_summary.json')

    def nc_average(c):
        c['verification_summary.json']['supersession']['average_versions'] = True
        reseal(c, 'verification_summary.json')

    def nc_privacy(c):
        c['raw']['README.md'] = c['raw']['README.md'] + ('\nContact: someone' + chr(64) + 'example.org\n').encode()
        c['raw']['MANIFEST.sha256'] = ''.join('%s  %s\n' % (sha(c['raw'][f]), f) for f in FILES).encode()

    ncs = [nc_tamper, nc_swap_key, nc_count, nc_release_below, nc_third_count, nc_third_flag, nc_unwithheld_missing,
           nc_unwithheld_graph, nc_catani_shrink, nc_catani_residual, nc_headline, nc_pair_sign, nc_priors, nc_label,
           nc_erratum, nc_supersession, nc_average, nc_privacy]
    detected = 0
    for nc in ncs:
        c = copy.deepcopy(base)
        nc(c)
        try:
            run(c, quiet=True)
            print('MISSED %s' % nc.__name__)
        except (ValueError, KeyError, StopIteration) as e:
            detected += 1
            print('DETECTED %-20s (%s)' % (nc.__name__[3:], str(e)[:70]))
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
        base.pop('_prior_json', None)
        d, n = negative_controls(base)
        msg += ', %d/%d negative controls detected' % (d, n)
        if d != n:
            print(msg.replace('PASS', 'FAIL'))
            return 1
    print(msg)
    return 0


if __name__ == '__main__':
    sys.exit(main())
