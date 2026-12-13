"""Offline WP3 release checks. Run with Python 3.9 or newer."""
import hashlib
import json
import math
import re
import sys
from decimal import Decimal, getcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parent
import gzip
from collections import Counter

RESULTS_SHA = '26944874d6d1a1d8aa86e76e8446ead344652ffa7c6671b00d9d8c2b0f179f5d'
README_SHA = '84bd9b122b977b34e4e9639989049c9e2d64450797f10dd190b81e71766f49f0'
MASSES = {'archived500': 173.3, 'authors1tev': 175}
CHARTS = {mode+'|'+scale for mode in ('exp', 'raw') for scale in ('mu=m_t', 'mu^2=1GeV^2')}
COLOURS = ['c_AB', 'c_BA', 'c_d']
PARTS = ['metric', 'long', 'total']
ORDERS = ['-3', '-2', '-1', '0', '1']
ROSTER = {
    'fa4a7007a40e8c954e717b493305bcea|gg-two_loop_born-1': ['D1032', 'light-quark loop', 'fa4a7007a40e8c954e717b493305bcea|gg-two_loop_born-1'],
    'b88265e2534b92070f96ca2acd0cb604|gg-two_loop_born-1': ['D1033', 'light-quark loop', 'b88265e2534b92070f96ca2acd0cb604|gg-two_loop_born-1'],
    '60075558bf81cddb9f177ca8a109e1d0|gg-two_loop_born-1': ['D1034', 'light-quark loop', '60075558bf81cddb9f177ca8a109e1d0|gg-two_loop_born-1'],
    '7943051035ba8b9bc1ca89b408f5dea8|gg-two_loop_born-1': ['D1035', 'light-quark loop', '7943051035ba8b9bc1ca89b408f5dea8|gg-two_loop_born-1'],
    '24ce18397dcdfc1bc9fac2c41c3be2c0|gg-two_loop_born-1': ['D1036', 'light-quark loop', '24ce18397dcdfc1bc9fac2c41c3be2c0|gg-two_loop_born-1'],
    '47041b1d07f29f8bcc3565dd96cdaf68|gg-two_loop_born-1': ['D1037', 'light-quark loop', '47041b1d07f29f8bcc3565dd96cdaf68|gg-two_loop_born-1'],
    'cb62521210c4013f408cfc81d8663dfc|gg-two_loop_born-0': ['D0431', 'ghost loop', 'fa4a7007a40e8c954e717b493305bcea|gg-two_loop_born-1'],
    '4966ea2df41cc0c1479e37bc041e7e76|gg-two_loop_born-0': ['D0432', 'ghost loop', 'b88265e2534b92070f96ca2acd0cb604|gg-two_loop_born-1'],
    '1cdc257a4fd20845fc38d636b6d3a982|gg-two_loop_born-0': ['D0433', 'ghost loop', '60075558bf81cddb9f177ca8a109e1d0|gg-two_loop_born-1'],
    '3ebbcf67cd502735f4097b9e51a4144a|gg-two_loop_born-0': ['D0434', 'ghost loop', '7943051035ba8b9bc1ca89b408f5dea8|gg-two_loop_born-1'],
    'af09b1f9e6dbb755dd50d2ffe5bc8d82|gg-two_loop_born-0': ['D0435', 'ghost loop', '24ce18397dcdfc1bc9fac2c41c3be2c0|gg-two_loop_born-1'],
    '36beeb0b7e1095d5e7ea1864fca2c79a|gg-two_loop_born-0': ['D0436', 'ghost loop', '47041b1d07f29f8bcc3565dd96cdaf68|gg-two_loop_born-1'],
    'bcbbb15130fff09f2f3a09f92f714b90|gg-two_loop_born-0': ['D1577', 'gluon loop', 'fa4a7007a40e8c954e717b493305bcea|gg-two_loop_born-1'],
    '05946c1a0b6d27a1ba25afbe4cadd39a|gg-two_loop_born-0': ['D1578', 'gluon loop', 'b88265e2534b92070f96ca2acd0cb604|gg-two_loop_born-1'],
    'd89540d15f92b5251c0314d4396574a6|gg-two_loop_born-0': ['D1579', 'gluon loop', '60075558bf81cddb9f177ca8a109e1d0|gg-two_loop_born-1'],
    '78526b4d90b830953baee4c59ff9714e|gg-two_loop_born-0': ['D1580', 'gluon loop', '7943051035ba8b9bc1ca89b408f5dea8|gg-two_loop_born-1'],
    '82a7f9aee2e9df354966fdd9a82f3c36|gg-two_loop_born-0': ['D1581', 'gluon loop', '24ce18397dcdfc1bc9fac2c41c3be2c0|gg-two_loop_born-1'],
    'b67fcadf2b6dfb35992405f895fd01be|gg-two_loop_born-0': ['D1582', 'gluon loop', '47041b1d07f29f8bcc3565dd96cdaf68|gg-two_loop_born-1'],
}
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



def identity(g):
    return g['stable_id'], g['cell']


def inventory(data, readme):
    gs = data['graphs']
    require(len(gs) == len(set(map(identity, gs))) == 18, 'inventory')
    require(data['new_graph_count'] == 0 and data['review']['verdict'] == 'PASS-WITH-FINDINGS'
            and data['summary']['release_counts'] == {'release': 0, 'release-with-label': 18,
                                                      'withhold': 0}, 'public count')
    for text in data['failed_or_unmet_first'] + [data['scope'], data['public_counts'],
                                               data['impact'], data['review']['agreement']]:
        require(text in readme, 'disclosure')
    for g in gs:
        key = identity(g)
        require(ROSTER.get('|'.join(key)) == [g['display_name'], g['bubble'], identity_string(g['host'])]
                and g['key'] == '|'.join(key), 'composite identity')
        require(g['decision'] == 'release-with-label' and not g['new_graph'] and g['already_public']
                and ' | '.join([g['display_name'], *key, g['bubble'], g['decision']]) in readme,
                'decision')
        require(set(g['detailed']) == set(MASSES), 'events')


def identity_string(g):
    return '|'.join(identity(g))


def public(data):
    found = {}
    for path, pin in data['inputs']['public'].items():
        f = ROOT.parent.parent / path
        if not f.exists():
            continue
        raw = f.read_bytes()
        require(digest(raw) == pin, 'prior digest')
        compressed = f.suffix == '.gz'
        rows = json.loads(gzip.decompress(raw) if compressed else raw)['graphs']
        found['reference' if compressed else 'prior'] = {identity(g): g for g in rows}
    print('Public comparison sources', sorted(found) or 'standalone embedded')
    return found


def close(a, b):
    return math.isclose(a, b, rel_tol=2e-15)


def check_cell(t, exact):
    require(t['exact_colour_zero'] == exact, 'exact colour')
    for field in ('value', 'value_30d', 'route2_value', 'u_abs', 'u_abs_pre_floor',
                  'delta1', 'delta2', 'abs_r1_minus_r2'):
        require(set(t[field]) == set(ORDERS), 'orders')
    review = t['review_minus4_to_1']
    require(len(review) == 6 and list(map(Decimal, review[0])) == [0, 0], 'fourth pole')
    for i, n in enumerate(ORDERS, 1):
        z = complex(*t['value'][n])
        require(list(map(float, t['value_30d'][n])) == t['value'][n], 'serialization')
        pre, u = t['u_abs_pre_floor'][n], t['u_abs'][n]
        terms = [t[k][n] for k in ('delta1', 'delta2', 'abs_r1_minus_r2')]
        require(min(terms) >= 0 and pre == max(terms), 'pre_floor')
        zero = exact or n == '-3'
        expected = max(pre + 2e-15*abs(z), abs(z) if zero else 0)
        require(close(u, expected) and (not zero or u >= abs(z)*(1-1e-15)), 'zero allowance')
        require(not exact or z == u == 0, 'exact zero')
        require(abs(z-complex(*t['route2_value'][n])) <= 1.01*u, 'route agreement')
        # Compare the independent decimal expansion with the actual binary64 value.
        err = sum((Decimal(v)-Decimal(x))**2 for v, x in zip(review[i], (z.real, z.imag))).sqrt()
        require(err <= 3*Decimal(u), 'review coverage')
    for scope, orders in [('supported', ORDERS[:-1]), ('all', ORDERS)]:
        m = max(abs(complex(*t['value'][n])) for n in orders)
        require(close(t['M_cell_'+scope], m) and (m == 0) == exact, 'scale')
        for suffix in ('', '_pre_floor'):
            u = max(t['u_abs'+suffix][n] for n in orders)
            require(close(t['U_over_M_'+scope+suffix], u/m if m else 0), 'ratio')
            if not suffix:
                require(close(t['U_abs_'+scope], u), 'maximum')
    require(close(t['U_over_M_eps1'], t['u_abs']['1']/m if m else 0), 'positive order')
    require(t['U_over_M_supported'] <= 1.13e-14 and t['U_over_M_eps1'] <= 1.03e-14,
            'precision')


def historical(g, e, ch, c, p, t, sources, counts):
    for label in ['prior'] + (['reference'] if p == 'long' else []):
        if label in sources:
            old = sources[label][identity(g)]
            require(g['display_name'] == old['display_name'], 'prior identity')
            if label == 'reference':
                rows = old['long'][e][ch][c]
            else:
                rows = dict(old['values_supported'][e][ch][c][p])
                rows['1'] = old['informational_unsupported_eps1'][e][ch][c][p]
            require(t[label] == rows, 'prior records')
        for n in ORDERS:
            x, y, u = t[label][n]
            delta = abs(complex(*t['value'][n])-complex(x, y))
            floor = (1e-13*t['M_cell_all'] if label == 'reference' else
                     1e-14*t['M_cell_all' if n == '1' else 'M_cell_supported'])
            require(delta <= max(u, t['u_abs'][n], floor), 'historical agreement')
            counts[label] += 1
            if delta > u:
                counts[label+n] += 1


def relations(g, partners, e, ch, cols):
    shift = (2*0.5772156649015329 if ch.startswith('exp') else 0)
    if 'GeV' in ch:
        shift -= 2*math.log(MASSES[e]**2)
    base = g['detailed'][e]['raw|mu=m_t']

    def z(chart, c, p, i):
        return complex(*chart[c][p]['value'][ORDERS[i]])

    for c in cols:
        for i in range(5):
            metric, lon, total = [z(cols, c, p, i) for p in PARTS]
            require(abs(total-metric-lon) <= 2e-15*cols[c]['total']['M_cell_all'], 'closure')
            for p in PARTS:
                v = z(cols, c, p, i)
                m = cols[c][p]['M_cell_all']
                pred = sum(z(base, c, p, i-j)*shift**j/math.factorial(j) for j in range(i+1))
                require(abs(v-pred) <= 2e-13*m, 'transport')
                if c == 'full':
                    require(abs(v-sum(z(cols, k, p, i) for k in COLOURS)) <= 3e-15*m, 'colour')
                if partners:
                    # Ghost + gluon = (-7.5 - 3 eps/(1-eps)) times light.
                    lhs = sum(z(q['detailed'][e][ch], c, p, i) for q in partners)
                    rhs = -7.5*v - 3*sum(z(cols, c, p, j) for j in range(i))
                    require(abs(lhs-rhs) <= 5e-14*m, 'Ward')


def numerical(data):
    sources = public(data)
    counts = Counter()
    gs = data['graphs']
    require(data['summary']['internal_consistency']['max_eps_m4_over_M'] < 1.313e-19,
            'producer fourth pole')
    for g in gs:
        partners = []
        if identity(g) == identity(g['host']):
            partners = [q for q in gs if identity(q['host']) == identity(g) and q is not g]
            require(len(partners) == 2, 'triplet')
        for e, charts in g['detailed'].items():
            require(set(charts) == CHARTS, 'charts')
            for ch, cols in charts.items():
                require(set(cols) == set(COLOURS + ['full']), 'colours')
                for c, parts in cols.items():
                    require(set(parts) == set(PARTS), 'parts')
                    for p, t in parts.items():
                        exact = c in g['exact_colour_zero_components']
                        check_cell(t, exact)
                        if c != 'full' and not exact:
                            historical(g, e, ch, c, p, t, sources, counts)
                        for n in ORDERS:
                            counts['entries'] += 1
                            if exact:
                                continue
                            if c == 'full':
                                row = g['full_colour_sum'][e][ch][p][n]
                            elif n == '1':
                                row = g['values_eps1_certified'][e][ch][c][p]
                            else:
                                row = g['values_supported'][e][ch][c][p][n]
                            require(row == t['value'][n]+[t['u_abs'][n]], 'compact record')
                relations(g, partners, e, ch, cols)
    require(counts == dict(entries=8640, prior=4320, reference=1440,
                           **{'prior-3': 288, 'reference-3': 288, 'reference-2': 72}), 'counts')
    print('PASS', dict(counts))


def impact(data):
    hosts = [g for g in data['graphs'] if g['cell'] == 'gg-two_loop_born-1']
    require(len(hosts) == 6, 'light hosts')
    for scale, ch in [('unit_scale', 'exp|mu^2=1GeV^2'), ('mass_scale', 'exp|mu=m_t')]:
        row = data['impact_441'][scale]
        before, after = row['before'], row['after']
        groups = [[parts['total'] for c, parts in g['detailed']['archived500'][ch].items()
                   if c in COLOURS and c not in g['exact_colour_zero_components']] for g in hosts]
        for n in ORDERS[:-1]:
            delta = math.fsum(t['value'][n][0]-t['prior'][n][0] for ts in groups for t in ts)
            require(close(before['sums'][n]+delta, after['sums'][n]), 'signed impact')
        for power, field in enumerate(('lin', 'quad'), 1):
            delta = math.fsum(sum(t['u_abs']['0'] for t in ts)**power -
                              sum(t['prior']['0'][2] for t in ts)**power for ts in groups)
            require(close(after[field]**power-before[field]**power, delta) and
                    close(before[field]/after[field], row['ratios'][power-1]), 'uncertainty impact')
        require(abs(before['closure']-after['closure']) < 1e-5 and after['closure'] < 0.00425,
                'double pole gate')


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


    g = next(q for q in data['graphs'] if q['bubble'] == 'ghost loop')
    t = g['detailed']['archived500']['raw|mu=m_t']['full']['long']
    change('manifest', files, 'README.md', b'changed', manifest, files)
    change('composite identity', g, 'cell', 'gg-two_loop_born-1', inventory, data, readme)
    change('composite identity', g, 'key', g['display_name'], inventory, data, readme)
    change('serialization', t['value'], '0', [1, 1], check_cell, t, False)
    change('zero allowance', t['u_abs'], '-3', 0, check_cell, t, False)
    change('fourth pole', t['review_minus4_to_1'], 0, ['1', '0'], check_cell, t, False)
    change('review coverage', t['review_minus4_to_1'], 5, ['1', '0'], check_cell, t, False)
    change('uncertainty impact', data['impact_441']['unit_scale']['after'], 'lin', 1, impact, data)
    reject('privacy line 1', privacy, chr(64))
    reject('duplicate field', unique, [('v', 1), ('v', 2)])
    print(len(caught), 'negative controls PASS', ', '.join(caught))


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
    impact(data)
    controls(data, files, readme)
    require(digest(files['results.json']) == RESULTS_SHA and
            digest(files['README.md']) == README_SHA, 'release pins')
    print('PASS WP3, 18 existing graphs, 0 new, both events, privacy 0 hits')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, ArithmeticError, KeyError, TypeError, OSError, IndexError) as exc:
        sys.exit('FAIL ' + str(exc))
