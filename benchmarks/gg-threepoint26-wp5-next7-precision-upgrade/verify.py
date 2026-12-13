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


def manifest(files):
    expected = ''.join(digest(files[name]) + '  ' + name + '\n'
                       for name in ('README.md', 'results.json', 'verify.py'))
    require(files['MANIFEST.sha256'].decode() == expected, 'manifest')


def close(x, y):
    return math.isclose(x, y, rel_tol=5e-14)


def bounds(g, ev, part, t):
    rows = t['orders']
    require(set(rows) == set(map(str, ORDERS)), 'orders')
    values = {i: cz(rows[str(i)]['value']) for i in ORDERS}
    scale = max(abs(values[i]) for i in range(-3, 1))
    full = max(map(abs, values.values()))
    require(close(t['M_supported'], scale) and close(t['M_all_incl_eps1'], full), 'scale')
    for i, z in values.items():
        row = rows[str(i)]
        box = 'host' in g
        zero = (i == -4 or (i == -3 and (not box or (part == 'long' and g['host'] != 'D0160')))
                or (i == -2 and not box and (g['four_gluon'] or
                    (part == 'total' and g['cls'] in ('Vg', 'abelian-beam-vertex')))))
        require(row['structural_zero'] is zero, 'structural flag')
        if zero:
            limit = 3.56e-9 if box and i == -3 else 1e-24
            require(abs(z) <= scale*limit and abs(z) <= row['u_abs']*(1+5e-16), 'zero')
        require(abs(z-cz(list(map(float, row['value_30d'])))) <= 3e-16*abs(z), 'decimal')
        pre = max(row['delta1'], row['delta2'], row['abs_r1_minus_r2'])
        require(close(pre, row['u_abs_pre_floor']) and
                close(row['u_abs'], max(pre+2e-15*abs(z), abs(z) if zero else 0)), 'floor')
        require(abs(z-cz(row['route2_value'])) <= pre+4e-16*abs(z), 'second route')
    for label, indices, m in [('supported', range(-3, 1), scale), ('eps1', [1], full)]:
        for suffix in ('', '_pre_floor'):
            u = max(rows[str(i)]['u_abs'+suffix] for i in indices)
            require(close(t['U_abs_'+label+suffix], u) and
                    close(t['U_over_M_'+label+suffix], u/m), 'envelope')
            limit = 4e-18 if suffix else 2.004e-15
            if box:
                limit = 5.2e-20 if suffix else 2.000015e-15
                if not suffix and label == 'supported':
                    limit = 2.000006255e-15
                    if part == 'long':
                        limit = 4e-12 if ev == 'archived500' else 3.56e-9
            require(u/m <= limit, 'precision')
    return values


def shift(a, i, log):
    return sum(v*log**(i-j)/math.factorial(i-j) for j, v in a.items() if j <= i)


def log_scale(chart, mt):
    return (2*.57721566490153286 if chart.startswith('exp') else 0) + (
        4*math.log(mt) if chart.endswith('mt') else 0)


TRIO = {'D0492', 'D0372', 'D0863'}
EVENTS = {'archived500', 'authors1tev'}
WITHHELD = {'status': 'withheld_pending_higher_precision_longitudinal_reexport'}


def inventory(data):
    require(data['new_graph_count'] == 0 and data['public_counts'] == [2188, 4482], 'counts')
    roster = {}
    names = {}
    for g in data['graphs']:
        key = g['stable_id'], g['cell']
        name = g['display_name']
        require(g['key'] == '|'.join(key) and key not in roster and name not in names, 'identity')
        roster[key] = {k: v for k, v in g.items() if k != 'events'}
        names[name] = g
        require(set(g['events']) == EVENTS, 'events')
        box = 'host' in g
        for ev, event in g['events'].items():
            partial = name in TRIO and ev == 'authors1tev'
            label = box or (name == 'D1085' and ev == 'archived500')
            disposition = 'metric-only, withhold long & total' if partial else (
                'release-with-label' if label else 'release')
            require(set(event) == {'disposition', 'charts'} and
                    event['disposition'] == disposition, 'disposition')
            charts = {a+('|' if box else '_')+b for a in ('raw', 'exp') for b in ('mu2=1', 'mu=mt')}
            require(set(event['charts']) == charts, 'charts')
            for cols in event['charts'].values():
                require(set(cols) == set(PARTS), 'parts')
                for p in PARTS:
                    if partial and p != 'metric':
                        require(cols[p] == WITHHELD, 'withholding')
                    else:
                        require('orders' in cols[p], 'missing values')
    for name in ('D0433', 'D0434'):
        require(names[name]['cell'] == 'gg-two_loop_born-1', 'cell')
    require(len(roster) == 47 and sum(c == 'gg-two_loop_born-1' for _, c in roster) == 33, 'coverage')
    raw = json.dumps([roster[k] for k in sorted(roster)], sort_keys=True).encode()
    require(digest(raw) == ROSTER_SHA, 'roster')
    return names


def relations(index, events):
    floors = []
    metric_total = []
    for name, g in index.items():
        box = 'host' in g
        for ev, event in g['events'].items():
            charts = event['charts']
            raw = 'raw|mu2=1' if box else 'raw_mu2=1'
            if box and ev == 'authors1tev' and name not in TRIO:
                floors.append(max(c['long']['U_over_M_supported'] for c in charts.values()))
            for ch, cols in charts.items():
                log = log_scale(ch, events[ev])
                for p, t in cols.items():
                    if t == WITHHELD:
                        continue
                    if box and p != 'long':
                        metric_total.append(t['U_over_M_supported'])
                    a = bounds(g, ev, p, t)
                    base = {i: cz(charts[raw][p]['orders'][str(i)]['value']) for i in ORDERS}
                    for i, z in a.items():
                        m = t['M_all_incl_eps1'] if i == 1 else t['M_supported']
                        require(abs(z-shift(base, i, log)) <= 2e-11*m, 'transport')
                        if p == 'total':
                            parts = [cz(cols[q]['orders'][str(i)]['value']) for q in PARTS[:2]]
                            require(abs(z-sum(parts)) <= 1e-14*max(m, *map(abs, parts)), 'sum')
                        elif box and g['host'] != name:
                            host = index[g['host']]['events'][ev]['charts'][ch][p]['orders']
                            ghost = g['bubble'] == 'ghost loop'
                            r, t1 = (((-3, 0), (6, -6)) if ghost else
                                     ((-57, 36), (-66, 42)))[p == 'long']
                            rhs = r*cz(host[str(i)]['value'])
                            if i > -4:
                                rhs += t1*cz(host[str(i-1)]['value'])
                            require(abs(8*(z-a.get(i-1, 0))-rhs) <= 1e-13*m, 'partner')
    require(close(max(metric_total), 2.0000062540648084e-15), 'box maximum')
    require(sum(x > 1e-11 for x in floors) == 9 and
            sum(1e-14 < x <= 1e-11 for x in floors) == 6, 'published floors')


def ward(data, index):
    count = 0
    for pair in data['ward_pairs']:
        g = index[pair['triangle']]
        for ev, event in g['events'].items():
            ref = data['self_energies'][ev][pair['self_energy']]
            for ch, cols in event['charts'].items():
                t = cols['long']
                for i in ('-2', '-1', '0', '1'):
                    z = cz(t['orders'][i]['value'])
                    require(abs(z+(-0.125)**pair['n_g']*cz(ref[ch][i]))
                            <= 1e-13*t['M_all_incl_eps1'], 'Ward')
                    count += 1
    require(count == 512, 'Ward count')


RESULTS_SHA = 'acb9cddff64c89a29b2f1bb0546e1ba0116660abeb771fb13b62d1b95df041a7'
ROSTER_SHA = 'e48370d4f7a836d264d82918ef95dd8f037afec25f49327e9583bab0cf4b2430'


def history(data, index):
    sources = {}
    for name, sha in data['prior_sha256'].items():
        path = ROOT.parent.parent/name
        if path.is_file():
            raw = path.read_bytes()
            require(digest(raw) == sha, 'prior digest')
            sources[name] = json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)
    if not sources:
        return 'standalone'
    require(len(sources) == 6, 'incomplete priors')
    tri = 'benchmarks/gg-light-bubble-three-point26/fixtures/'
    require(sources[tri+'ward-pairs.json']['pairs'] == data['ward_pairs'], 'pair list')
    physical = 0
    internal = []
    archived = []
    authors = []
    trio = []
    for name, g in index.items():
        if 'host' not in g:
            old = sources[tri+'values.json.gz']['graphs'][name]['charts']
            for ch, cols in g['events']['archived500']['charts'].items():
                for p, t in cols.items():
                    prev = old[ch][p]
                    floor = 4e-9*max(abs(float(prev[i][0]))+abs(float(prev[i][1]))
                                     for i in ('-3', '-2', '-1', '0'))
                    for i in ('-2', '-1', '0'):
                        row = t['orders'][i]
                        if row['structural_zero']:
                            continue
                        a, b, da, db = map(float, prev[i])
                        diff = abs(cz(row['value'])-complex(a, b))
                        err = math.hypot(da, db)
                        require(diff <= max(err, floor), 'triangle history')
                        physical += 1
                        if diff > err:
                            internal.append((name, ch, p, i))
            continue
        old = sources[g['prior_package']+'/fixtures/release-values.json.gz']
        for key, entry in old.get('graph_events', old.get('graphs')).items():
            if entry['graph_id'] != g['stable_id'] or entry['graph'] != name:
                continue
            require(key in (g['key'], g['key']+'|'+entry['event'], name+'|'+entry['event']), 'prior key')
            ev = 'archived500' if entry['event'] == 'archived' else entry['event']
            for ch, parts in entry['charts'].items():
                cols = g['events'][ev]['charts']['|'.join(ch.split('|')[::-1][:2])]
                for p, field in zip(PARTS, ('metric', 'longitudinal', 'graph')):
                    if cols[p] == WITHHELD:
                        continue
                    for i in map(str, range(-4, 1)):
                        v = cz(parts[field]['value'][i])
                        u = parts[field]['u_abs'][i]
                        row = cols[p]['orders'][i]
                        diff = abs(cz(row['value'])-v)
                        if int(i) >= -2:
                            require(diff <= u, 'box history')
                            (archived if ev == 'archived500' else authors).append(diff)
                        if name in TRIO and ev == 'archived500' and u:
                            trio.append(diff/u)
    require(physical == 832 and internal == [('D1085', 'raw_mu2=1', 'long', '0')], 'triangle pulls')
    require(len(archived) == 756 and len(authors) == 144, 'box coverage')
    require(abs(max(trio)-0.23622133) < 1e-7, 'archived trio')
    return 'five priors'


def impact(data):
    for ch, (lin, quad, residual, relative) in {
            'exp|mu=mt': (0.66287637, 0.14257462, 0.00088167604, 1.13715982e-7),
            'exp|mu2=1': (13.1610365, 3.62956956, 0.00110941631, 7.90128958e-8)}.items():
        row = data['impact_441'][ch]['after']
        actual = [*row['pole_gate'], row['residual'], row['relative']]
        require(len(actual) == 4 and all(math.isclose(a, b, rel_tol=1e-7) for a, b in
                zip(actual, [lin, quad, residual, relative])), 'impact')
        require(close(row['lin'][2]/row['quad'][2], actual[0]/actual[1]) and
                close(row['lin'][4]/abs(row['hard_BN_Catani'][0]), row['relative']), 'normalization')


def controls(data, index, files):
    rejected = []

    def test(obj, key, replacement, check, expected):
        original = obj[key]
        try:
            obj[key] = replacement
            check()
        except ValueError as exc:
            require(str(exc) == expected, 'unexpected failure '+str(exc))
            rejected.append(expected)
        else:
            raise ValueError('accepted corruption '+expected)
        finally:
            obj[key] = original

    def check_inventory():
        inventory(data)

    test(files, 'MANIFEST.sha256', b'', lambda: manifest(files), 'manifest')
    test(data, 'new_graph_count', 1, check_inventory, 'counts')
    for name in ('D0433', 'D0434'):
        g = index[name]
        swapped = dict(g, cell='gg-two_loop_born-0', key=g['stable_id']+'|gg-two_loop_born-0')
        test(data['graphs'], data['graphs'].index(g), swapped, check_inventory, 'cell')
    for name in sorted(TRIO):
        event = index[name]['events']['authors1tev']
        cols = event['charts']['raw|mu2=1']
        for p in ('long', 'total'):
            test(cols, p, cols['metric'], check_inventory, 'withholding')
    g = index['D1085']
    event = g['events']['archived500']
    test(event, 'disposition', 'release', check_inventory, 'disposition')
    t = event['charts']['raw_mu2=1']['long']

    def check_bounds():
        bounds(g, 'archived500', 'long', t)

    test(t['orders']['0'], 'value_30d', ['1', '2'], check_bounds, 'decimal')
    test(t['orders']['-4'], 'structural_zero', False, check_bounds, 'structural flag')
    test(t['orders']['1'], 'u_abs', 1, check_bounds, 'floor')
    test(t, 'U_over_M_supported', 1, check_bounds, 'envelope')
    se = data['self_energies']['archived500']['D0444']['raw_mu2=1']
    test(se, '-2', [1, 2], lambda: ward(data, index), 'Ward')
    test(data['impact_441']['exp|mu=mt']['after'], 'pole_gate', [1, 2], lambda: impact(data), 'impact')
    print('Rejected', len(rejected), 'negative controls:', ', '.join(rejected))


def main():
    files = {k: (ROOT/k).read_bytes() for k in ('README.md', 'results.json', 'verify.py', 'MANIFEST.sha256')}
    manifest(files)
    for raw in files.values():
        privacy(raw.decode())
    data = json.loads(files['results.json'], object_pairs_hook=unique)
    index = inventory(data)
    ward(data, index)
    relations(index, data['mt_GeV'])
    impact(data)
    require(digest(files['results.json']) == RESULTS_SHA, 'reviewed data')
    mode = history(data, index)
    controls(data, index, files)
    print('PASS', mode, '47 graphs, 512 Ward checks, 6 withheld parts, 0 privacy hits')


if __name__ == '__main__':
    main()
