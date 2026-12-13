"""Verify the Mcd5435b3bd AMFlow precision upgrade offline with Python 3.9+ (standard library only)."""
import copy
import hashlib
import json
import re
from decimal import Decimal as D, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 90
ROOT = Path(__file__).resolve().parent
MANIFEST = 'd9fec6ef1f04104e39876f9958203b8bd666a2e135c9556b18baec27d52e8a01'
ORIGINAL_LABELS = 'ac86ad03f5eeeb3b80ac77f7d0a35f95856e77086c15890d25d0ba479589807d'
CELL = 'gg-two_loop_born-1'
CONVS = ['raw|mu=m_t', 'exp|mu=m_t', 'raw|mu^2=1GeV^2', 'exp|mu^2=1GeV^2']
ORDERS = ['-4', '-3', '-2', '-1', '0']
BANKS = ['bank50-amflow/Mcd5435b3bd-fam_id.json', 'bank50-amflow/Mcd5435b3bd-fam_beam.json',
         'bank50-amflow/Mcd5435b3bd-fam_heavy.json', 'bank50-amflow/Mcd5435b3bd-fam_beam_heavy.json']
NAMES = ['E-amflow50.json', 'README.md'] + BANKS + ['impact_441.json', 'manifest.json', 'results.json',
                                                   'verification_summary.json', 'verify.py']
GAMMA_E = D('0.57721566490153286060651209008240243104215933593992')
RETAINED = ['1 GAUGE-DEPENDENT', '2 SINGLE POINT', '8 EXACT INPUTS', '9 IDENTITY']
RETIRED = ['4 SINGLE-ROUTE BOUNDARIES', '5 DEGRADED 02011011', '6 SECTOR-180 SD', '7 PARTIAL-RUN SD']
PRIOR16 = 'benchmarks/mcd5435b3bd-16-gg-nl1/results.json'
PRIOR441 = 'benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/impact_441.json'
EXPECTED = {'exp|mu2=1': {'-2': (0.025452, 0.009948, 0.000785), '-1': (1.060985, 0.335825)},
            'exp|mu=mt': {'-2': (0.025387, 0.009945, 0.000557), '-1': (1.442118, 0.472389)}}
BEFORE = {'exp|mu2=1': (0.235934, 0.084328, 0.001111), 'exp|mu=mt': (0.235344, 0.084117, 0.000883)}


def require(condition, name):
    if not condition:
        raise ValueError(name)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def unique(items):
    row = dict(items)
    require(len(row) == len(items), 'duplicate field')
    return row


def privacy(text):
    # Literals are split so the scanner can also inspect its own source.
    forbidden = ('sha'+'red', 'ho'+'me', 'com'+'mon', 'us'+'ers', 'sc'+'ratch',
                 'tm'+'p', 'ro'+'ot', 'm'+'nt')
    words = ('sec'+'ret', 'to'+'ken', 'pass'+'word', 'licen'+'[cs]e', 'e'+'mail',
             'user'+'name', 'sl'+'urm', 'sba'+'tch', 'ube'+'lix', 'itph'+'lies',
             'vhi'+'rschi', 'job'+'[ _-]?id', 'api'+'[ _-]?key', 'bear'+'er',
             'p'+'bs', 's'+'run', 'sche'+'duler', 'cred'+'ential', 'oa'+'uth')
    pattern = re.compile(chr(64) + r'|(?i:/(?:' + '|'.join(forbidden) +
                         r')\b|\b(?:' + '|'.join(words) +
                         r')s?\b|(?:neon|astra|op[0-9])-v|gh[pousr]_|gith' + 'ub_pat' +
                         r'_|sk-[a-z0-9]{16,}|https?://)|(?<![a-zA-Z0-9])([A-Z])\1(?![a-zA-Z0-9])')
    for number, line in enumerate(text.splitlines(), 1):
        require(not pattern.search(line), 'privacy line ' + str(number))


def logs():
    mt = Fraction(3048725841497293, 17592186044416)
    lnmt = D(mt.numerator).ln() - D(mt.denominator).ln()
    return {'raw|mu=m_t': D(0), 'exp|mu=m_t': 2*GAMMA_E,
            'raw|mu^2=1GeV^2': -4*lnmt, 'exp|mu^2=1GeV^2': 2*GAMMA_E-4*lnmt}


LOGS = logs()


def factorial(k):
    out = 1
    for i in range(2, k+1):
        out *= i
    return out


def check_graph(g):
    require(g['cell'] == CELL and g['key'] == g['stable_id']+'|'+CELL, 'identity')
    require(g['disposition'] == 'release-with-label' and g['already_public'] and not g['new_graph'], 'disposition')
    vals = {c: {n: D(g['values_GeV-2'][c][n]) for n in ORDERS} for c in CONVS}
    require(set(g['values_GeV-2']) == set(CONVS) and all(set(g['values_GeV-2'][c]) == set(ORDERS) for c in CONVS), 'orders')
    raw = vals['raw|mu=m_t']
    worst_pub = worst_pre = 0
    for c in CONVS:
        v = vals[c]
        require(v['-4'] == 0, 'eps^-4')
        for i, n in enumerate(ORDERS):
            terms = [raw[m]*(LOGS[c]**(i-j) if i > j else 1)/factorial(i-j) for j, m in enumerate(ORDERS[:i+1])]
            scale = max(abs(t) for t in terms) or D(1)
            require(abs(v[n]-sum(terms)) <= D('1e-30')*scale, 'transport')
        M = max(abs(x) for x in v.values())
        require(abs(D(g['M_GeV-2'][c])-M) <= D('1e-15')*M, 'scale')
        us, pres = [], []
        for n in ORDERS:
            u, pre = D(g['u_abs_GeV-2'][c][n]), D(g['u_abs_pre_floor_GeV-2'][c][n])
            require(u >= 0 and pre >= 0 and u >= D('2e-15')*abs(v[n])*(1-D('1e-6')), 'floor')
            require(abs(u-D('2e-15')*abs(v[n])-pre) <= D('1e-6')*u, 'floor')
            us.append(u)
            pres.append(pre)
        rel, rel_pre = float(max(us)/M), float(max(pres)/M)
        require(abs(rel/float(g['max_rel_published_by_convention'][c])-1) < 1e-6, 'ratio')
        require(abs(rel_pre/float(g['max_rel_pre_floor_by_convention'][c])-1) < 1e-5, 'ratio')
        worst_pub, worst_pre = max(worst_pub, rel), max(worst_pre, rel_pre)
    require(worst_pub <= 2.000001e-15 and worst_pre <= 3.0018e-25*(1+1e-4), 'precision')
    require(abs(worst_pub/g['max_rel_published_all_4']-1) < 1e-6, 'ratio')
    pulls = []
    for c in CONVS:
        for n in ORDERS:
            p = g['historical_pulls'][c][n]
            ob = float(p['old_bound'])
            require(abs(p['pull']-(p['diff_abs']/ob if ob else 0)) <= 1e-12*max(1, p['pull']), 'history')
            pulls.append((p['pull'], g['display_name'], n))
    require(abs(max(pulls)[0]-g['max_historical_pull']) <= 1e-9*max(1, g['max_historical_pull']), 'history')
    return pulls


def check_labels(labels):
    texts = [x['text'] for x in labels['original_public_labels']]
    require(len(texts) == 9 and digest(json.dumps(texts).encode()) == ORIGINAL_LABELS, 'labels')
    require(labels['retained_verbatim'] == RETAINED, 'labels')
    require(list(labels['retired']) == RETIRED and labels['retired_count'] == len(labels['retired']) == 4, 'labels')
    require(list(labels['retained_rewritten']) == ['3 UNCERTAINTY MODEL'], 'labels')
    new3 = labels['retained_rewritten']['3 UNCERTAINTY MODEL']
    require(labels['labels_required'] == [texts[0], texts[1], new3, texts[7], texts[8]], 'labels')
    require(all(s in new3 for s in ('2e-15', '3.0018e-25', '4.39e-25', '82/320', '18.6x', '8.7e7', '1.3e-28')), 'labels')
    require('pySecDec 1-SD' not in texts[2] or 'no longer a pySecDec 1-SD box' in new3, 'labels')
    require(not any('CROSSING-COPY' in t for t in texts) and 'CROSSING-COPY' in labels['not_an_original_public_label'], 'labels')


def check_attribution(att, pulls):
    gt1 = [p for p in pulls if p[0] > 1]
    top = max(pulls)
    at = sorted({p[1] for p in pulls if abs(p[0]-top[0]) < 1e-6})
    require(len(pulls) == 320 and len(gt1) == att['n_gt_1_sigma'] == 80, 'history')
    require(top[0] == att['max_pull'] == 2.230640399889022 and at == att['max_pull_at']['graphs'] == ['D0985', 'D0991']
            and top[2] == att['max_pull_at']['order'] == '-2', 'history')
    rc = att['root_cause_verified_by_reviewer']
    dom, sec, nope = rc['dominant_boundary'], rc['secondary_boundary'], rc['not_the_cause']
    require((dom['word'], dom['order'], dom['share_of_D0985_D0991_eps-2_shift'], dom['prior_pySecDec_pull_sigma'])
            == ('02011011', -1, '~88%', 2.668), 'attribution')
    require((sec['word'], sec['order'], sec['share_of_D0985_D0991_eps-2_shift']) == ('10101001', -1, '~10%'), 'attribution')
    require(nope['word'] == '00101101' and nope['enters_jacobian_of_7_line_graphs'] is False and
            nope['share_on_gt_1_rows'] == 0 and rc['jacobian_prediction_ratio_minus_1_max'] == 0, 'attribution')


def check_bank(bank, boundary, charts):
    vals = boundary['values']
    require(boundary['n_masters'] == len(vals) == 50 and boundary['point_tag'] == 'E', 'bank')
    require(all(v['r2_source'] and not v['from_partial'] and '2-route' in v['engine'] for v in vals), 'bank')
    require(max(float(e) for v in vals for e in v['err']) < 1e-26, 'bank')
    require(bank['files'] == BANKS and bank['n_master_x_chart'] == 200, 'bank')
    n3, eps3 = 0, []
    for name, b in zip(BANKS, charts):
        require(b['chart'] == Path(name).stem.split('-', 1)[1] and b['family'] == 'Mcd5435b3bd', 'bank')
        require(len(b['masters']) == 50 and all(m['through_eps2'] for m in b['masters']), 'bank')
        n3 += sum(bool(m['through_eps3']) for m in b['masters'])
        eps3 += [{'chart': b['chart'], 'word': m['word']} for m in b['masters'] if m['word'] in ('00201111', '01011111')]
    require(n3 == bank['n_through_eps3'] == 184 and eps3 == bank['do_not_rely_eps3_entries'] and len(eps3) == 8, 'bank')
    cond = ' '.join(bank['readiness_conditions'])
    require(all(s in cond for s in ('2e-15', '1.3e-28', '4.4e-25', '00201111', '01011111', 'eps^3')), 'bank')


def verify_tables(data, manifest, summary, boundary, charts):
    require(data['new_graph_count'] == 0 and data['public_counts'] == [2188, 4482], 'counts')
    require(data['dispositions'] == {'release': 0, 'release-with-label': 16, 'withheld': 0}, 'dispositions')
    roster = [{k: g[k] for k in ('stable_id', 'cell', 'display_name', 'chart', 'lines')} for g in data['graphs']]
    require(roster == manifest['graphs'], 'roster')
    keys = {(g['stable_id'], g['cell']) for g in data['graphs']}
    require(len(keys) == len(data['graphs']) == 16, 'identity')
    pulls = []
    for g in data['graphs']:
        pulls += check_graph(g)
    check_labels(data['labels'])
    check_attribution(data['historical_attribution'], pulls)
    check_bank(data['bank50_amflow'], boundary, charts)
    t = data['transport_zero_threshold_systematic']
    require(t['graph_max_over_published_bound']*8.7e7 < 1 and t['n_entries_over_u_pre_floor'] == 82, 'threshold')
    require(summary['historical']['n_gt_1_sigma'] == 80 and summary['labels']['retired_count'] == 4 and
            summary['scope']['new_graph_count'] == 0 and summary['producer'] == 'Gemini 4 Neon' and
            summary['independent_reviewer'] == summary['release_steward'] == 'Claude Opus 5.5', 'summary')
    return pulls


def impact(report):
    gate = D(report['gate'])
    require(report['open_never_imputed'] == ['D0937', 'D0939'] and len(report['replaced_keys']) == 16, 'impact')
    for ch in ('exp|mu2=1', 'exp|mu=mt'):
        for side in ('before', 'after'):
            for n in ('-2', '-1', '0'):
                row = report[side][ch][n]
                for field, ratio in [('linear', 'linear_over_gate'), ('quadrature', 'quadrature_over_gate'),
                                     ('residual', 'absolute_over_gate')]:
                    if field in row:
                        require(abs(abs(D(row[field]))/gate/D(row[ratio])-1) < D('1e-25'), 'normalization')
        b, a = report['before'][ch]['-2'], report['after'][ch]['-2']
        got = [float(b[k]) for k in ('linear_over_gate', 'quadrature_over_gate', 'absolute_over_gate')]
        require(all(abs(x-y) < 5e-7 for x, y in zip(got, BEFORE[ch])), 'impact')
        for n, exp in EXPECTED[ch].items():
            row = report['after'][ch][n]
            got = [float(row[k]) for k in ('linear_over_gate', 'quadrature_over_gate', 'absolute_over_gate')[:len(exp)]]
            require(all(abs(x-y) < 5e-7 for x, y in zip(got, exp)), 'impact')
        require(float(a['linear_over_gate']) < .026 and float(report['after'][ch]['-1']['quadrature_over_gate']) < 1, 'impact')
        h = report['headline'][ch]
        require(h['eps-2']['linear_over_gate'] == [float(b['linear_over_gate']), float(a['linear_over_gate'])], 'impact')
        require(h['eps-1']['quadrature_below_gate'] is True, 'impact')


def history(data, manifest):
    sources = {}
    for name, sha in manifest['prior_sha256'].items():
        path = ROOT.parent.parent/name
        if path.is_file():
            raw = path.read_bytes()
            require(digest(raw) == sha, 'prior digest')
            sources[name] = json.loads(raw)
    if not sources:
        return 'standalone'
    require(len(sources) == 2, 'incomplete priors')
    old = {(g['stable_id'], g['cell']): g for g in sources[PRIOR16]['graphs']}
    require(set(old) == {(g['stable_id'], g['cell']) for g in data['graphs']}, 'prior key')
    require(sources[PRIOR16]['labels_required'] == [x['text'] for x in data['labels']['original_public_labels']], 'prior labels')
    pulls = []
    for g in data['graphs']:
        o = old[(g['stable_id'], g['cell'])]
        require(o['display_name'] == g['display_name'] and o['chart'] == g['chart'], 'prior key')
        for c in CONVS:
            for n in ORDERS:
                ub = D(o['primary_bound_GeV-2'][c][n])
                p = float(abs(D(g['values_GeV-2'][c][n])-D(o['values_GeV-2'][c][n]))/ub) if ub else 0.0
                require(abs(p-g['historical_pulls'][c][n]['pull']) <= 1e-9*max(1, p), 'historical pull')
                pulls.append(p)
    require(sum(p > 1 for p in pulls) == 80 and abs(max(pulls)-2.230640399889022) < 1e-12, 'historical pull')
    report = data['impact_441']
    base = sources[PRIOR441]
    require(report['before'] == base['after'] and report['gate'] == base['gate'], 'baseline')
    gate = D(base['gate'])
    conv = {'exp|mu2=1': 'exp|mu^2=1GeV^2', 'exp|mu=mt': 'exp|mu=m_t'}
    for ch, c in conv.items():
        for n in ('-2', '-1', '0'):
            b, a = base['after'][ch][n], report['after'][ch][n]
            dv = sum(D(g['values_GeV-2'][c][n])-D(old[(g['stable_id'], CELL)]['values_GeV-2'][c][n]) for g in data['graphs'])
            bo = [D(old[(g['stable_id'], CELL)]['primary_bound_GeV-2'][c][n]) for g in data['graphs']]
            bn = [D(g['u_abs_GeV-2'][c][n]) for g in data['graphs']]
            want = {'sum': D(b['sum'])+dv, 'linear': D(b['linear'])-sum(bo)+sum(bn),
                    'quadrature': (D(b['quadrature'])**2-sum(x*x for x in bo)+sum(x*x for x in bn)).sqrt()}
            for k in ('residual', 'BN', 'Catani'):
                if k in b:
                    want[k] = D(b[k])+dv
            for k, v in want.items():
                scale = abs(want['sum']) if k == 'residual' else abs(v)
                require(abs(D(a[k])-v) <= D('1e-32')*scale, 'impact delta')
            require(abs(D(a['linear_over_gate'])-want['linear']/gate) <= D('1e-32')*want['linear']/gate, 'impact delta')
    return '2f22027a baseline, 16 replacements and 320 historical pulls, maximum %.9f' % max(pulls)


def load(files):
    expected = ''.join(digest(files[name])+'  '+name+'\n' for name in NAMES)
    require(files['MANIFEST.sha256'].decode() == expected, 'checksums')
    for raw in files.values():
        privacy(raw.decode())
    require(digest(files['manifest.json']) == MANIFEST, 'reviewed manifest')
    payload = {n: json.loads(files[n], object_pairs_hook=unique) for n in NAMES if n.endswith('.json')}
    for name, sha in payload['manifest.json']['files_sha256'].items():
        require(digest(files[name]) == sha, 'reviewed payload')
    return payload


def controls(files, payload):
    data, manifest, summary = payload['results.json'], payload['manifest.json'], payload['verification_summary.json']
    boundary, charts = payload['E-amflow50.json'], [payload[n] for n in BANKS]

    def tables(d=None, e=None):
        verify_tables(d or data, manifest, summary, e or boundary, charts)

    def expect(name, action):
        try:
            action()
        except ValueError as exc:
            require(str(exc) == name, 'unexpected rejection '+str(exc)+' for '+name)
            print('Rejected perturbation:', name)
        else:
            raise ValueError('accepted corruption '+name)

    def tampered_file():
        bad = dict(files)
        bad['bank50-amflow/Mcd5435b3bd-fam_heavy.json'] = files['bank50-amflow/Mcd5435b3bd-fam_heavy.json'] + b' '
        load(bad)

    def mutate(edit, check=tables):
        d = copy.deepcopy(data)
        edit(d)
        check(d)

    def swap_keys(d):
        a, b = d['graphs'][0], d['graphs'][1]
        a['stable_id'], b['stable_id'] = b['stable_id'], a['stable_id']

    def swap_cell(d):
        d['graphs'][4]['cell'] = 'gg-two_loop_born-0'

    def retire_five(d):
        d['labels']['retired']['10 CROSSING-COPY 01011110'] = 'producer count'
        d['labels']['retired_count'] = 5

    def blame_00101101(d):
        d['historical_attribution']['root_cause_verified_by_reviewer']['dominant_boundary']['word'] = '00101101'

    def tamper_value(d):
        row = d['graphs'][3]['values_GeV-2']['exp|mu^2=1GeV^2']
        row['0'] = str(D(row['0'])*(1+D('1e-20')))

    def partial_boundary():
        e = copy.deepcopy(boundary)
        e['values'][17]['from_partial'] = True
        tables(e=e)

    def tamper_impact():
        r = copy.deepcopy(data['impact_441'])
        r['after']['exp|mu=mt']['-2']['linear'] = str(D(r['after']['exp|mu=mt']['-2']['linear'])*2)
        impact(r)

    expect('checksums', tampered_file)
    expect('roster', lambda: mutate(swap_keys))
    expect('roster', lambda: mutate(swap_cell))
    expect('counts', lambda: mutate(lambda d: d.__setitem__('new_graph_count', 1)))
    expect('labels', lambda: mutate(retire_five))
    expect('attribution', lambda: mutate(blame_00101101))
    expect('transport', lambda: mutate(tamper_value))
    expect('bank', partial_boundary)
    expect('normalization', tamper_impact)
    return 9


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--negative-control', action='store_true')
    args = parser.parse_args()
    files = {name: (ROOT/name).read_bytes() for name in NAMES+['MANIFEST.sha256']}
    payload = load(files)
    data = payload['results.json']
    pulls = verify_tables(data, payload['manifest.json'], payload['verification_summary.json'],
                          payload['E-amflow50.json'], [payload[n] for n in BANKS])
    require(data['impact_441'] == payload['impact_441.json'], 'impact copy')
    impact(data['impact_441'])
    mode = history(data, payload['manifest.json'])
    rejected = controls(files, payload) if args.negative_control else 0
    print('PASS', mode, '|', '16 graphs, 320 entries, %d pulls > 1 sigma, 50 boundary masters, 200 bank entries,'
          ' 4 labels retired, %d negative controls rejected, 0 privacy hits' % (sum(p[0] > 1 for p in pulls), rejected))


if __name__ == '__main__':
    main()
