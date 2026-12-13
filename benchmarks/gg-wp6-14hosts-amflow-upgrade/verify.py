"""Offline WP6 release checks. Run with Python 3.9 or newer."""
import hashlib
import json
import math
import re
import sys
from decimal import Decimal, getcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS_SHA = 'acf2c656b51a0c7d36957f2f5303800578fdef672543b50fa9e4eb04b177bb29'
README_SHA = 'c3b3ad1f288e03eef062076eb3a16662d0fa8fd2d2a8555c43a942b64b89859b'
HOSTS = {'A': 'D0149 D0150 D0151 D0152 D0153 D0154 D0480'.split(),
         'B': 'D0451 D0452 D0453 D0454 D0479 D0481 D0482'.split()}
CHARTS = ['archived|' + scale + '|' + mode for scale in ('mu2=1', 'mu=mt')
          for mode in ('exp', 'raw')]
PARTS = ('graph', 'metric', 'longitudinal')
ORDERS = [str(n) for n in range(-4, 1)]
FLAVOURS = ('light-quark loop', 'ghost loop', 'gluon loop')
LIMIT = {'A': 3.50e-15, 'B': 2.62e-15}
getcontext().prec = 85


def require(condition, name):
    if not condition:
        raise ValueError(name)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()


def unique(items):
    row = dict(items)
    require(len(row) == len(items), 'duplicate field')
    require(all('exact512' not in key.lower() for key in row), 'pre_floor naming')
    return row


def privacy(text):
    # Construct literals in pieces so the scanner can also inspect its own source.
    forbidden = ('sha'+'red', 'ho'+'me', 'com'+'mon', 'us'+'ers', 'sc'+'ratch',
                 'tm'+'p', 'ro'+'ot', 'm'+'nt')
    words = ('sec'+'ret', 'to'+'ken', 'pass'+'word', 'licen'+'[cs]e', 'e'+'mail',
             'user'+'name', 'sl'+'urm', 'sba'+'tch', 'ube'+'lix', 'itph'+'lies',
             'vhi'+'rschi', 'job'+'[ _-]?id', 'api'+'[ _-]?key', 'bear'+'er',
             'p'+'bs', 's'+'run', 'clus'+'ter', 'sche'+'duler', 'cred'+'ential')
    pattern = re.compile(chr(64) + r'|(?i:/(?:' + '|'.join(forbidden) +
                         r')\b|\b(?:' + '|'.join(words) +
                         r')s?\b|(?:neon|astra)-v|gh[pousr]_|gith' + 'ub_pat' +
                         r'_|sk-[a-z0-9]{16,}|https?://)|(?<![a-zA-Z0-9])([A-Q])\1(?![a-zA-Z0-9])')
    for number, line in enumerate(text.splitlines(), 1):
        require(not pattern.search(line), 'privacy line ' + str(number))


def manifest(files):
    expected = ''.join(digest(files[name]) + '  ' + name + '\n'
                       for name in ('README.md', 'results.json', 'verify.py'))
    require(files['MANIFEST.sha256'].decode() == expected, 'manifest')


def inventory(data, readme):
    gs, s = data['graphs'], data['summary']
    require(next(iter(data)) == 'failed_or_unmet_first' and
            data['event'] == 'archived500' and data['sqrt_s_GeV'] == 500 and
            data['m_t_GeV'] == 173.3, 'scope')
    require((s['n_hosts'], s['n_graphs'], s['n_entries'], s['new_graphs'],
             s['public_graphs'], s['total_graphs']) == (14, 42, 2520, 0, 2188, 4482),
            'public count')
    require(len(gs) == len({g['key'] for g in gs}) == 42, 'unique inventory')
    require(s['release_counts'] == {'release': 0, 'release-with-label': 42, 'withhold': 0}
            and data['review']['verdict'] == 'PASS-WITH-FINDINGS', 'verdict')
    table = []
    for g in gs:
        b, h, name = g['batch'], g['host'], g['graph']
        light = g['bubble'] == FLAVOURS[0]
        require(h in HOSTS[b] and (h == name) == light and
                g['cell'] == 'gg-two_loop_born-' + str(int(light)) and
                g['n_l_power'] == 'n_l^' + str(int(light)) and
                g['key'] == g['stable_id'] + '|' + g['cell'] and
                re.fullmatch('[a-f0-9]{32}', g['stable_id']), 'graph identity')
        require(g['event'] == 'archived' and g['already_public'] is True and
                g['new_graph'] is False and g['entries'] == 60 and
                g['prior_public']['package'] == 'benchmarks/gg-wp6-pentagons-batch'+b+'/results.json',
                'prior identity')
        require(g['decision'] == 'release-with-label' and
                g['review_labels_verbatim'] == [g['required_label']] and
                g['required_label'] in readme and g['stable_id'] in readme, 'review label')
        table.append({k: g[k] for k in ('key', 'graph', 'cell', 'stable_id', 'host', 'bubble',
                                        'family', 'batch', 'decision', 'entries', 'required_label')})
        require(g['former_not_production'] == (b == 'A' and name not in
                ('D0261', 'D0480', 'D0368', 'D0858')), 'initial grade')
        require(set(g['charts']) == set(CHARTS) and
                all(set(parts) == set(PARTS) for parts in g['charts'].values()), 'charts')
    for h in HOSTS['A'] + HOSTS['B']:
        family = [g for g in gs if g['host'] == h]
        require({g['bubble'] for g in family} == set(FLAVOURS) and
                len({g['family'] for g in family}) == 1, 'host triplet')
    require(sum(g['former_not_production'] for g in gs) == 17, 'former grades')
    require(digest(canonical(table)) == data['inputs']['reviewer']['release_table_sha256'],
            'decision table')
    for item in data['failed_or_unmet_first'] + [data['scope'], data['method'], data['review']['agreement']]:
        require(item in readme, 'disclosure')
    require('sector' not in data['method'].lower() + str(data['conventions']).lower()
            and '160-bit' in data['method'] and '256 bits' in data['method'], 'method')


def dec(x):
    return Decimal(str(x))


def distance(a, b):
    return sum((dec(x)-dec(y))**2 for x, y in zip(a, b)).sqrt()


def check_cell(g, pt, cell):
    pairs = ('value', 'route2_value', 'value_30d', 'prior_value', 'review_value', 'review_alt')
    scalars = ('delta1', 'delta2', 'abs_r1_minus_r2', 'u_abs_pre_floor', 'u_abs_producer',
               'u_abs', 'structural_allowance', 'prior_u_abs')
    for field in pairs + scalars:
        require(set(cell[field]) == set(ORDERS), 'Laurent orders')
    zero = pt == 'longitudinal' and g['host'] not in ('D0153', 'D0154')
    m = cell['M_cell']
    require(m > 0 and math.isclose(m, max(abs(complex(*v)) for v in cell['value'].values()),
                                   rel_tol=5e-16), 'cell scale')
    for n in ORDERS:
        for field in pairs:
            v = cell[field][n]
            require(len(v) == 2 and all(math.isfinite(float(x)) for x in v), 'finite pair')
        require(all(math.isfinite(cell[f][n]) and cell[f][n] >= 0 for f in scalars), 'finite u')
        v = complex(*cell['value'][n])
        pre, u, published = (cell[f][n] for f in ('u_abs_pre_floor', 'u_abs_producer', 'u_abs'))
        require(pre == max(cell[f][n] for f in ('delta1', 'delta2', 'abs_r1_minus_r2')),
                'pre_floor formula')
        require(u > 0 and math.isclose(u, pre + 2e-15*abs(v), rel_tol=6e-16), 'rounding')
        allowance = abs(v) if zero and n == '-3' else 0.0
        require(cell['structural_allowance'][n] == allowance and published == max(u, allowance)
                and (not allowance or allowance > u), 'structural allowance')
        require(list(map(float, cell['value_30d'][n])) == cell['value'][n], 'serialization')
        require(abs(v - complex(*cell['route2_value'][n])) <= u, 'route agreement')
        if n == '-4':
            require(abs(v) <= u and abs(v) <= 3e-19*m, 'fourth pole')
        if n == '-3' and pt == 'longitudinal':
            if zero:
                require(g['analytic_eps3'] is None and abs(v) <= LIMIT[g['batch']]*m,
                        'longitudinal zero')
            else:
                require(abs(v) > u and abs(v-complex(*g['analytic_eps3'])) <= u, 'analytic pole')
    require(cell['U_abs'] == max(cell['u_abs'].values()), 'cell maximum')
    for suffix in ('', '_producer', '_pre_floor'):
        require(math.isclose(cell['U_over_M'+suffix], max(cell['u_abs'+suffix].values())/m,
                             rel_tol=5e-16), 'cell ratio')


def comparisons(cell):
    # Decimal arithmetic retains serialized differences lost by float subtraction.
    m = dec(cell['M_cell'])
    for n in ORDERS:
        p, old, s, alt = (cell[k][n] for k in ('value', 'prior_value', 'review_value', 'review_alt'))
        u, pre, prior = (dec(cell[k][n]) for k in ('u_abs_producer', 'u_abs_pre_floor', 'prior_u_abs'))
        err, spread = distance(s, p), distance(s, alt)
        us = 3*spread + Decimal('1e-30')*m
        require(spread <= Decimal('3e-44')*m, 'blind routes')
        require(err <= u <= dec(cell['u_abs'][n]), 'review coverage')
        if n == '-4':
            require(prior == 0 and old == [0, 0] and distance(s, old) <= u, 'prior fourth pole')
            old_pull = 0
        else:
            require(prior > 0 and max(distance(p, old), distance(s, old)) <= prior, 'prior agreement')
            old_pull = float(distance(p, old)/prior)
        yield (err > pre, distance(s, cell['value_30d'][n]) > pre, cell['u_abs'][n] > float(u),
               float(err/m), float(err/(3*(u+us))), old_pull)


def relations(g, host, route):
    def z(graph, chart, part, n):
        if n < -4:
            return 0j
        return complex(*map(float, graph['charts'][chart][part][route][str(n)]))
    for ch, ps in g['charts'].items():
        for n in range(-4, 1):
            total, metric, longitudinal = [z(g, ch, pt, n) for pt in PARTS]
            require(abs(total-metric-longitudinal) <= 2e-15*ps['graph']['M_cell'], 'closure')
            for pt in PARTS:
                m, v = ps[pt]['M_cell'], z(g, ch, pt, n)
                for target, source, shift in [('exp', 'raw', 2*0.5772156649015329),
                                              ('mu=mt', 'mu2=1', 2*math.log(30032.89))]:
                    if target in ch:
                        src = ch.replace(target, source)
                        expected = sum(z(g, src, pt, n-j)*shift**j/math.factorial(j)
                                       for j in range(n+5))
                        require(abs(v-expected) <= (3e-15 if target == 'exp' else 2e-13)*m,
                                'chart transport')
                if pt != 'graph' and g is not host:
                    # 8(1-eps) partner = (a + b eps) host.
                    ghost = g['bubble'] == 'ghost loop'
                    if pt == 'metric':
                        a, b = (-3, 0) if ghost else (-57, 36)
                    else:
                        a, b = (6, -6) if ghost else (-66, 42)
                    rhs = a*z(host, ch, pt, n) + b*z(host, ch, pt, n-1)
                    require(abs(v-z(g, ch, pt, n-1)-rhs/8) <= 3e-15*m, 'partner scaling')


def numerical(data):
    gs = data['graphs']
    hosts = {g['host']: g for g in gs if g['graph'] == g['host']}
    blind = {}
    for b in 'AB':
        subset = [g for g in gs if g['batch'] == b]
        checks = []
        for g in subset:
            cells = []
            record = dict(g.get('blind_controls', {}))
            for field, tag in [('review_value', 'rev'), ('review_alt', 'alt')]:
                record[tag] = {ch: {pt: cell[field] for pt, cell in ps.items()}
                               for ch, ps in g['charts'].items()}
            blind[g['key']] = record
            for ch, ps in g['charts'].items():
                for pt, cell in ps.items():
                    check_cell(g, pt, cell)
                    checks.extend(comparisons(cell))
                    cells.append(cell)
                require(max(c['U_over_M'] for c in ps.values()) == g['max_U_over_M_by_chart'][ch],
                        'chart maximum')
            require(g['M'] == max(g['charts'][ch]['graph']['M_cell'] for ch in CHARTS[:2]),
                    'graph scale')
            for suffix in ('', '_pre_floor', '_producer'):
                require(g['max_U_over_M'+suffix] == max(c['U_over_M'+suffix] for c in cells),
                        'graph maximum')
            require(g['max_U_over_M'] <= LIMIT[b] and g['improvement_factor'] ==
                    g['prior_public']['max_U_over_M']/g['max_U_over_M'] > 9e8, 'precision')
            for route in ('value', 'route2_value', 'review_value', 'review_alt'):
                relations(g, hosts[g['host']], route)
        pre, hp, changed, diff, pull, old = zip(*checks)
        ref = data['review']['comparisons'][b]
        batch = data['summary']['batches'][b]
        require([len(checks), 0, 0, 0, sum(hp), sum(pre), sum(changed)] == ref['counts'] ==
                ([1260, 0, 0, 0, 393, 387, 60] if b == 'A' else [1260, 0, 0, 0, 56, 106, 84]),
                'coverage counts')
        for field, values in [('pull', pull), ('diff_M_cell', diff)]:
            require(math.isclose(max(values), float(ref[field][0]), rel_tol=1e-13), 'review maximum')
        require(math.isclose(max(old), batch['max_pull_vs_u_old'], rel_tol=1e-6), 'prior maximum')
        for suffix in ('', '_pre_floor', '_producer'):
            field = 'max_U_over_M'+suffix
            require(batch[field] == max(g[field] for g in subset), 'batch maximum')
        print('Batch', b, 'PASS', len(checks), 'entries,', sum(changed),
              'allowances, max U/M %.7g, max pull %.7g' % (batch['max_U_over_M'], max(pull)))
    require(digest(canonical(blind)) == data['inputs']['reviewer']['blind_sha256'], 'blind digest')


def catani(data):
    cat = data['catani_441']
    gate = dec(cat['gate_GeV_minus2'])
    require(gate == Decimal('1.1008155092304398e-13') and cat['open_graphs'] == ['D0937', 'D0939']
            and cat['imputed'] is False and cat['certified_by_propagated_uncertainty'] is False
            and cat['wp6_in_top_ten'] == 0, 'open pair')
    hosts = [g for g in data['graphs'] if g['cell'] == 'gg-two_loop_born-1']
    require(set(cat['results']) == {'mu2=1GeV2', 'mu=mt'} and len(hosts) == 14, 'Catani scope')
    for scale, rows in cat['results'].items():
        ch = 'archived|' + scale.replace('GeV2', '') + '|exp'
        cells = [g['charts'][ch]['graph'] for g in hosts]
        require(set(rows) == set(ORDERS[:-1]), 'Catani orders')
        for n, row in rows.items():
            before, after = row['before'], row['after']
            for col in (0, 1):
                update = sum(dec(c['value'][n][col])-dec(c['prior_value'][n][col]) for c in cells)
                require(abs(dec(before['residual'][col]) + update - dec(after['residual'][col]))
                        < Decimal('1e-35'), 'signed update')
            du = sum(dec(c['u_abs'][n])-dec(c['prior_u_abs'][n]) for c in cells)
            require(abs(dec(before['u'])+du-dec(after['u'])) < Decimal('1e-30'), 'linear uncertainty')
            for state in (before, after):
                require(abs(dec(state['u'])/gate-dec(state['u_over_gate'])) < Decimal('1e-16'),
                        'gate ratio')
                for component, value in zip(('Re', 'Im'), state['residual']):
                    ratio = dec(state['abs_'+component+'_over_gate'])
                    require(abs(abs(dec(value))/gate-ratio) <= ratio*Decimal('1e-20'),
                            'component ratio')
            if n == '-1':
                require(list(map(dec, row['D0937_plus_D0939'])) ==
                        [-dec(x) for x in after['residual']], 'blind prediction')
            else:
                require(max(abs(dec(x)) for x in after['residual']) < gate < dec(after['u']),
                        'central gate')
            if n in ('-1', '-2'):
                drivers = row['drivers']
                names = {v[0] for v in drivers}
                require(row['driver_pool'] == 104 and len(names) == len(drivers) == 10 and
                        names.isdisjoint(g['graph'] for g in hosts), 'driver inventory')
                u = [dec(v[1]) for v in drivers]
                require(u == sorted(u, reverse=True) and min(u) > max(dec(c['u_abs'][n]) for c in cells)
                        and all(a == b and math.isclose(float(x), float(y), rel_tol=1e-12)
                                for a, x, b, y in drivers), 'driver ranking')


def public(data):
    found = []
    for path, pin in data['inputs']['public'].items():
        f = ROOT.parent / Path(path).parent.name / 'results.json'
        if not f.exists():
            continue
        raw = f.read_bytes()
        require(digest(raw) == pin, 'public pin ' + path)
        if 'gg-wp6-' not in path:
            continue
        old = {g['key']: g for g in json.loads(raw)['graphs']}
        gs = [g for g in data['graphs'] if g['prior_public']['package'] == path]
        require(set(old) == {g['key'] for g in gs}, 'public roster')
        for g in gs:
            prev = old[g['key']]
            require(all(prev[k] == g[k] for k in ('host', 'graph', 'bubble', 'cell', 'stable_id'))
                    and prev['max_U_over_M'] == g['prior_public']['max_U_over_M']
                    and prev['longitudinal_eps3']['kind'] == g['longitudinal_eps3']
                    and prev['longitudinal_eps3'].get('analytic') == g['analytic_eps3'], 'public graph')
            for ch, ps in g['charts'].items():
                for pt, c in ps.items():
                    for field in ('value', 'u_abs'):
                        require(c['prior_'+field] == prev['charts'][ch][pt][field], 'public entries')
        found.append(path.split('/')[-2])
    print('Public comparison PASS', ', '.join(found) if found else 'standalone, embedded priors')


def controls(data, files, readme):
    # Mutate one field at a time and require rejection by the intended check.
    caught = []

    def reject(reason, check, *args):
        try:
            check(*args)
        except ValueError as error:
            require(str(error) == reason, 'unexpected rejection ' + str(error))
            caught.append(reason)
        else:
            raise ValueError('undetected mutation ' + reason)

    def change(reason, obj, key, bad, check, *args):
        original = obj[key]
        try:
            obj[key] = bad
            reject(reason, check, *args)
        finally:
            obj[key] = original

    g, partner = data['graphs'][:2]
    change('manifest', files, 'README.md', b'changed', manifest, files)
    reject('privacy line 1', privacy, chr(64))
    reject('pre_floor naming', unique, [('u_abs_exact512', 1)])
    reject('duplicate field', unique, [('v', 1), ('v', 2)])
    for obj, key, bad, reason in [
            (data['summary'], 'new_graphs', 1, 'public count'),
            (g, 'stable_id', '0'*32, 'graph identity'),
            (g, 'required_label', '', 'review label'),
            (g, 'former_not_production', False, 'initial grade'),
            (g, 'charts', {}, 'charts'),
            (g, 'new_graph', True, 'prior identity')]:
        change(reason, obj, key, bad, inventory, data, readme)
    cell = g['charts'][CHARTS[0]]['longitudinal']
    for obj, key, bad, reason in [
            (cell, 'value', {}, 'Laurent orders'),
            (cell, 'M_cell', 1, 'cell scale'),
            (cell, 'U_abs', 0, 'cell maximum'),
            (cell, 'U_over_M', 0, 'cell ratio'),
            (cell['delta1'], '-3', -1, 'finite u'),
            (cell['u_abs_pre_floor'], '-3', 0, 'pre_floor formula'),
            (cell['u_abs_producer'], '-3', 0, 'rounding'),
            (cell['u_abs'], '-3', cell['u_abs_producer']['-3'], 'structural allowance'),
            (cell['structural_allowance'], '-3', 0, 'structural allowance'),
            (cell['value_30d'], '-3', ['0', '0'], 'serialization'),
            (cell['route2_value'], '0', [1, 1], 'route agreement'),
            (cell['review_value'], '0', ['NaN', '0'], 'finite pair')]:
        change(reason, obj, key, bad, check_cell, g, 'longitudinal', cell)
    change('prior agreement', cell['prior_value'], '-1', [1, 1], list, comparisons(cell))
    change('blind routes', cell['review_alt'], '-1', ['1', '1'], list, comparisons(cell))
    change('closure', g['charts'][CHARTS[0]]['graph']['value'], '-4', [1, 1],
           relations, g, g, 'value')
    change('chart transport', g['charts'][CHARTS[1]]['graph']['value'], '-4', [1, 1],
           relations, g, g, 'value')
    change('partner scaling', g['charts'][CHARTS[0]]['metric']['value'], '-4', [1, 1],
           relations, partner, g, 'value')
    cat = data['catani_441']
    row = cat['results']['mu2=1GeV2']['-1']
    for obj, key, bad, reason in [
            (cat, 'imputed', True, 'open pair'),
            (row['after'], 'residual', ['0', '0'], 'signed update'),
            (row['after'], 'u', '0', 'linear uncertainty'),
            (row['before'], 'u_over_gate', '1', 'gate ratio'),
            (row, 'D0937_plus_D0939', ['0', '0'], 'blind prediction'),
            (row['drivers'][0], 0, 'D0153', 'driver inventory')]:
        change(reason, obj, key, bad, catani, data)
    require(len(caught) >= 18, 'control count')
    print(len(caught), 'in-memory negative controls PASS')


def main():
    files = {name: (ROOT/name).read_bytes() for name in
             ('README.md', 'results.json', 'verify.py', 'MANIFEST.sha256')}
    manifest(files)
    for raw in files.values():
        privacy(raw.decode())
    readme = files['README.md'].decode()
    data = json.loads(files['results.json'], object_pairs_hook=unique)
    inventory(data, readme)
    numerical(data)
    public(data)
    catani(data)
    controls(data, files, readme)
    require(digest(files['results.json']) == RESULTS_SHA and
            digest(files['README.md']) == README_SHA, 'release pins')
    print('PASS archived500, 14 hosts, 42 existing graphs, 0 new, 2520/2520 covered, '
          '493 pre-floor misses, 144 structural allowances, Catani update and privacy')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, ArithmeticError, KeyError, TypeError, OSError, IndexError) as exc:
        sys.exit('FAIL ' + str(exc))
