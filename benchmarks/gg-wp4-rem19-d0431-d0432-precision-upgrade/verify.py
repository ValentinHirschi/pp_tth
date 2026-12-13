"""Verify the precision overlay offline with Python 3.9+."""
import gzip
import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARTS = ('metric', 'long', 'total')
ORDERS = range(-4, 2)


def cz(pair):
    return complex(*pair)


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
    # Construct literals in pieces so the scanner can also inspect its own source.
    forbidden = ('sha'+'red', 'ho'+'me', 'com'+'mon', 'us'+'ers', 'sc'+'ratch',
                 'tm'+'p', 'ro'+'ot', 'm'+'nt')
    words = ('sec'+'ret', 'to'+'ken', 'pass'+'word', 'licen'+'[cs]e', 'e'+'mail',
             'user'+'name', 'sl'+'urm', 'sba'+'tch', 'ube'+'lix', 'itph'+'lies',
             'vhi'+'rschi', 'job'+'[ _-]?id', 'api'+'[ _-]?key', 'bear'+'er',
             'p'+'bs', 's'+'run', 'sche'+'duler', 'cred'+'ential')
    pattern = re.compile(chr(64) + r'|(?i:/(?:' + '|'.join(forbidden) +
                         r')\b|\b(?:' + '|'.join(words) +
                         r')s?\b|(?:neon|astra)-v|gh[pousr]_|gith' + 'ub_pat' +
                         r'_|sk-[a-z0-9]{16,}|https?://)|(?<![a-zA-Z0-9])([A-Z])\1(?![a-zA-Z0-9])')
    for number, line in enumerate(text.splitlines(), 1):
        require(not pattern.search(line), 'privacy line ' + str(number))


def shift(a, i, log):
    return sum(v*log**(i-j)/math.factorial(i-j) for j, v in a.items() if j <= i)


def log_scale(chart, mt):
    return (2*.57721566490153286 if chart.startswith('exp') else 0) + (
        4*math.log(mt) if chart.endswith('mt') else 0)


MANIFEST = '0f6b25e085d5dc6510a2490c1b6aa6f21716d1c1bc79a529364d70467e254d44'
LABELS = set('D0351 D0355 D0383 D0461 D0467 D0829 D0839 D0881'.split())
BOXES = {'D0431': 'D0449', 'D0432': 'D0443'}
COLOURS = {'c_AB', 'c_BA', 'c_d', 'full'}


def close(x, y):
    return math.isclose(x, y, rel_tol=5e-14)


def values(table):
    return {i: cz(table['orders'][str(i)]['value']) for i in ORDERS}


def bounds(table, structural, total_scale, exact):
    rows = table['orders']
    require(set(rows) == set(map(str, ORDERS)), 'orders')
    a = values(table)
    scale = max(abs(a[i]) for i in range(-4, 1))
    norm = total_scale if structural else scale
    require(close(table['M_supported'], scale) and close(table['M_norm_used'], norm), 'scale')
    for i, z in a.items():
        r = rows[str(i)]
        require(abs(z-cz(list(map(float, r['value_30d'])))) <= 4e-16*abs(z), 'decimal')
        pre = max(r['delta1'], r['delta2'], r['abs_r1_minus_r2'])
        floor = max(pre+2e-15*abs(z), abs(z) if r['structural_zero'] else 0)
        require(close(r['u_abs_pre_floor'], pre) and close(r['u_abs'], floor), 'floor')
        require(abs(z-cz(r['route2_value'])) <= pre+5e-16*abs(z), 'second route')
        if exact:
            require(z == floor == 0 and r['structural_zero'], 'colour zero')
        if structural or i == -4:
            require(r['structural_zero'], 'structural flag')
    for suffix in ('', '_pre_floor'):
        u = max(rows[str(i)]['u_abs'+suffix] for i in range(-4, 1))
        require(close(u, table['U_supported'+suffix]), 'envelope')
        for key, bound in [('supported', u), ('eps1', rows['1']['u_abs'+suffix])]:
            denominator = norm if key == 'supported' else max(norm, abs(a[1]))
            ratio = bound/denominator if denominator else 0
            require(close(table['U_over_M_'+key+suffix], ratio), 'ratio')
    require(table['U_over_M_supported'] <= 1e-14, 'supported precision')
    return a


def verify_tables(data, manifest, summary):
    require(data['new_graph_count'] == 0 and data['public_counts'] == [2188, 4482], 'counts')
    roster = [{k: v for k, v in g.items() if k != 'events'} for g in data['graphs']]
    require(roster == manifest['graphs'], 'roster')
    index = {g['display_name']: g for g in data['graphs']}
    keys = {(g['stable_id'], g['cell']) for g in data['graphs']}
    require(len(keys) == len(index) == len(roster) == 59, 'identity')
    require(sum(c == 'gg-two_loop_born-1' for _, c in keys) == 21, 'replacements')
    flagged = set()
    count = zeros = ward = 0
    maxima = {'wp4': [], 'boxes': []}
    for name, g in index.items():
        box = name in BOXES
        require(g['key'] == g['stable_id']+'|'+g['cell'], 'key')
        require(set(g['events']) == {'archived500', 'authors1tev'}, 'events')
        label = 'release-with-label' if name in LABELS else 'release'
        require(g['disposition'] == label, 'disposition')
        sep = '_' if box else '|'
        for ev, event in g['events'].items():
            require(event['disposition'] == (label if ev == 'authors1tev' else 'release'), 'event label')
            charts = event['charts']
            require(set(charts) == {a+sep+b for a in ('raw', 'exp') for b in ('mu2=1', 'mu=mt')}, 'charts')
            base = charts['raw'+sep+'mu2=1']
            for ch, chart in charts.items():
                log = log_scale(ch, data['mt_GeV'][ev])
                if box:
                    require(set(chart) == COLOURS, 'colour scope')
                for colour, cols in (chart if box else {'full': chart}).items():
                    require(set(cols) == set(PARTS), 'parts')
                    for p, table in cols.items():
                        structural = g.get('cross_family') == 'X943a7fd494' and p == 'long'
                        a = bounds(table, structural, cols['total']['M_supported'], colour == 'c_d')
                        count += 6
                        zeros += 6 if colour == 'c_d' else 0
                        maxima['boxes' if box else 'wp4'].append(table)
                        if table['U_over_M_eps1'] > 1e-14:
                            require(structural and ev == 'authors1tev', 'label scope')
                            flagged.add((name, ev, ch))
                        raw = values((base[colour] if box else base)[p])
                        m = max(table['M_norm_used'], abs(a[1]))
                        for i, z in a.items():
                            require(abs(z-shift(raw, i, log)) <= 2e-11*m, 'transport')
                            if p == 'total':
                                terms = [values(cols[q])[i] for q in PARTS[:2]]
                                require(abs(z-sum(terms)) <= 1e-14*max(m, *map(abs, terms)), 'sum')
                            elif not box and name != g['host']:
                                host = values(index[g['host']]['events'][ev]['charts'][ch][p])
                                ghost = g['bubble'] == 'ghost loop'
                                r, s = (((-3, 0), (6, -6)) if ghost else
                                        ((-57, 36), (-66, 42)))[p == 'long']
                                rhs = r*host[i]+s*host.get(i-1, 0)
                                require(abs(8*(z-a.get(i-1, 0))-rhs) <= 1e-13*m, 'partner')
                            if box and colour == 'full':
                                terms = [values(chart[q][p])[i] for q in ('c_AB', 'c_BA')]
                                require(abs(z-sum(terms)) <= 1e-14*max(m, *map(abs, terms)), 'colour sum')
                                if p == 'long':
                                    ref = data['ward_reference'][BOXES[name]][ev][ch][str(i)]
                                    require(abs(z+cz(ref)) <= 1e-14*m, 'Ward')
                                    ward += 1
    require((count, zeros, ward) == (9360, 288, 96), 'coverage')
    require(len(flagged) == 18 and {x[0] for x in flagged} == LABELS and
            flagged == {tuple(r[:3]) for r in summary['comparisons']['eps1_label_entries']}, 'labels')
    for group, tables in maxima.items():
        for key in ('supported', 'supported_pre_floor', 'eps1'):
            field = 'U_over_M_'+key
            require(close(max(t[field] for t in tables), summary[group]['max_'+field+'_exact']), 'maximum')


def impact(report, previous=None):
    gate = float(report['gate'])
    for ch, expected in [('exp|mu2=1', (0.235934, 0.084328, 0.001111)),
                         ('exp|mu=mt', (0.235344, 0.084117, 0.000883))]:
        before = report['before'][ch]['-2']
        after = report['after'][ch]['-2']
        for row in (before, after):
            for field, ratio in [('linear', 'linear_over_gate'), ('quadrature', 'quadrature_over_gate'),
                                 ('residual', 'absolute_over_gate')]:
                require(close(abs(float(row[field]))/gate, float(row[ratio])), 'normalization')
        actual = [float(after[k]) for k in ('linear_over_gate', 'quadrature_over_gate', 'absolute_over_gate')]
        require(actual[0] < .24 and all(abs(x-y) < 5e-7 for x, y in zip(actual, expected)), 'impact')
        if previous:
            prior = previous['impact_441'][ch]['after']
            for x, key in zip([*prior['pole_gate'], prior['residual']],
                              ('linear_over_gate', 'quadrature_over_gate', 'absolute_over_gate')):
                require(close(x, float(before[key])), 'baseline')


def history(data, manifest):
    sources = {}
    for name, sha in manifest['prior_sha256'].items():
        path = ROOT.parent.parent/name
        if path.is_file():
            raw = path.read_bytes()
            require(digest(raw) == sha, 'prior digest')
            sources[name] = json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)
    if not sources:
        return 'standalone'
    require(len(sources) == 4, 'incomplete priors')
    wp = 'benchmarks/gg-crossline-bubbles-wp4/fixtures/'
    meta = {g['graph']: g for g in sources[wp+'graphs.json']['graphs']}
    old = sources[wp+'values.json']['graphs']
    boxes = sources['benchmarks/bubble-wp3-d0431-d0432-long-total/fixtures/release-values.json.gz']['graphs']
    previous = sources['benchmarks/gg-threepoint26-wp5-next7-precision-upgrade/results.json']
    impact(data['impact_441'], previous)
    for g in previous['graphs']:
        if g['display_name'] in BOXES.values():
            ref = data['ward_reference'][g['display_name']]
            for ev, event in g['events'].items():
                for ch, cols in event['charts'].items():
                    require(ref[ev][ch] == {i: r['value'] for i, r in cols['long']['orders'].items()}, 'Ward source')
    pulls = []

    def compare(z, v, u):
        require(abs(z-v) <= u, 'historical allowance')
        pulls.append(abs(z-v)/u if u else 0)

    for g in data['graphs']:
        name = g['display_name']
        for ev, event in g['events'].items():
            for ch, chart in event['charts'].items():
                if name in BOXES:
                    for colour in COLOURS-{'c_d'}:
                        for p in PARTS:
                            prior = boxes[g['key']]['values'][ev][ch][colour][p]
                            for i, z in values(chart[colour][p]).items():
                                if i == -4:
                                    continue
                                r = prior[str(i)]
                                u = (math.hypot(*r['allowance_released_stage1']) if p == 'metric'
                                     else r['allowance_supported'])
                                compare(z, complex(float(r['re']), float(r['im'])), u)
                else:
                    info = meta[name]
                    require((info['graph_id'], info['cell']) == (g['stable_id'], g['cell']), 'prior key')
                    e = ev.replace('500', '')
                    kind, scale = ch.split('|')
                    for p, field in zip(PARTS, ('metric', 'longitudinal', 'graph')):
                        r = old[name][e]['|'.join((e, scale, kind))][field]
                        prior = dict(zip(r['orders'], map(complex, r['two_re'], r['two_im'])))
                        m = max(map(abs, prior.values()))
                        if p == 'long' and g['cross_family'] == 'X943a7fd494':
                            m = max(m, chart['total']['M_supported'])
                        for i, v in prior.items():
                            compare(values(chart[p])[i], v, info['u_quoted']*m)
    require(len(pulls) == 7560 and abs(max(pulls)-.700787) < 5e-7, 'pull coverage')
    return 'c446a001 baseline and 7560 pulls, maximum %.9f' % max(pulls)


def controls(data, manifest, summary):
    def tables():
        verify_tables(data, manifest, summary)

    def reject(obj, key, replacement, expected, check=tables):
        original = obj[key]
        try:
            obj[key] = replacement
            check()
        except ValueError as exc:
            require(str(exc) == expected, 'unexpected rejection '+str(exc))
            print('Rejected perturbation:', expected)
        else:
            raise ValueError('accepted corruption '+expected)
        finally:
            obj[key] = original

    index = {g['display_name']: g for g in data['graphs']}
    reject(index['D0431'], 'cell', 'gg-two_loop_born-0', 'roster')
    reject(data, 'new_graph_count', 1, 'counts')
    reject(index['D0351']['events']['authors1tev'], 'disposition', 'release', 'event label')
    t = index['D0498']['events']['archived500']['charts']['exp|mu2=1']['metric']
    reject(t['orders']['0'], 'value_30d', ['1', '2'], 'decimal')
    reject(t['orders']['-2'], 'u_abs', 1, 'floor')
    reject(t, 'U_over_M_supported', 1, 'ratio')
    ref = data['ward_reference']['D0449']['archived500']['exp_mu=mt']
    reject(ref, '0', [1, 2], 'Ward')
    report = data['impact_441']
    reject(report['after']['exp|mu=mt']['-2'], 'linear', '1', 'normalization', lambda: impact(report))


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--negative-control', action='store_true')
    args = parser.parse_args()
    names = ['README.md', 'impact_441.json', 'manifest.json', 'results.json',
             'verification_summary.json', 'verify.py']
    files = {name: (ROOT/name).read_bytes() for name in names+['MANIFEST.sha256']}
    expected = ''.join(digest(files[name])+'  '+name+'\n' for name in names)
    require(files['MANIFEST.sha256'].decode() == expected, 'checksums')
    for raw in files.values():
        privacy(raw.decode())
    require(digest(files['manifest.json']) == MANIFEST, 'reviewed manifest')
    payload = {name: json.loads(files[name], object_pairs_hook=unique)
               for name in names if name.endswith('.json')}
    manifest = payload['manifest.json']
    for name, sha in manifest['files_sha256'].items():
        require(digest(files[name]) == sha, 'reviewed payload')
    data = payload['results.json']
    summary = payload['verification_summary.json']
    verify_tables(data, manifest, summary)
    require(data['impact_441'] == payload['impact_441.json'], 'impact copy')
    impact(data['impact_441'])
    mode = history(data, manifest)
    if args.negative_control:
        controls(data, manifest, summary)
    print('PASS', mode, '59 graphs, 9360 entries, 288 exact zeros, 96 Ward checks, 18 labels, 0 privacy hits')


if __name__ == '__main__':
    main()
