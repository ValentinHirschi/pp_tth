"""Offline verification of the two precision upgrades, Python 3.9+."""
import cmath
import gzip
import hashlib
import json
import math
import re
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARTS = ('metric', 'long', 'total')
ORDERS = range(-4, 2)
KAPPA = {'qq': 1.5j, 'gg': 0.75j}
cz = lambda pair: complex(*pair)

def require(condition, name):
    if not condition:
        raise ValueError(name)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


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



# ---------------------------------------------------------------- closed-form Ward remainder (stdlib complex Gamma)
_LC = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
       12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7]


def cgamma(z):
    z = complex(z)
    if z.real < 0.5:
        return cmath.pi / (cmath.sin(cmath.pi * z) * cgamma(1 - z))
    z -= 1
    x = _LC[0]
    for i in range(1, 9):
        x += _LC[i] / (z + i)
    t = z + 7.5
    return cmath.sqrt(2 * cmath.pi) * t ** (z + 0.5) * cmath.exp(-t) * x


def cG(eps):
    D = 4 - 2 * eps
    return -2 * (D - 2) / (D - 1) * cgamma(eps) * cgamma(1 - eps) ** 2 / cgamma(2 - 2 * eps)


def Bab(a, b, eps, s, i0=-1):
    """massless two-point B(a, b) = (-s - i0)^{D/2-a-b} G(a, b); i0 = -1 is the causal (Feynman) prescription."""
    D = 4 - 2 * eps
    G = cgamma(a + b - D / 2) * cgamma(D / 2 - a) * cgamma(D / 2 - b) / (cgamma(a) * cgamma(b) * cgamma(D - a - b))
    return cmath.exp((D / 2 - a - b) * (math.log(s) + i0 * 1j * math.pi)) * G


def remainder_series(closure, X, ev, i0=-1, K=24, rho=0.07):
    """value_rem,X = kappa x (-2) x 2/s^2 x cG/(16 pi^2)^2 x [s B(2+eps,1) + C3] x T_X at raw mu^2 = 1."""
    s = ev['s_GeV2']
    T = cz(ev['born_trace_T'][closure][X])
    eps_l = [rho * cmath.exp(2j * math.pi * (k + 0.5) / K) for k in range(K)]
    vals = []
    for e in eps_l:
        D = 4 - 2 * e
        b21, b11, b01 = Bab(2 + e, 1, e, s, i0), Bab(1 + e, 1, e, s, i0), Bab(e, 1, e, s, i0)
        C3 = -(b11 + (b01 + s * s * b21 - 2 * s * b11) / (4 * s)) / (D - 1)
        vals.append(KAPPA[closure] * -2 * 2 / s ** 2 * cG(e) / (16 * math.pi ** 2) ** 2 * (s * b21 + C3) * T)
    return {str(n): sum(v * e ** (-n) for v, e in zip(vals, eps_l)) / K for n in range(-3, 2)}



def source(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == '.gz' else raw)


source = lru_cache(None)(source)


def prior(g, path):
    data = source(path)
    name, sid, cell = g['display_name'], g['stable_id'], g['cell']
    rows = {}
    if 'closure' in g:
        for ev, charts in data['graphs'][g['closure']].items():
            key = name + ' ' + sid
            for chart, entries in charts.items():
                for part in PARTS:
                    raw = charts['raw_mu2=1'][key][part]
                    scale = max(abs(x) for v in raw.values() if isinstance(v, list) for x in v)
                    u = scale * entries[key]['precision_rel_to_graph_scale'][part]
                    for i, v in entries[key][part].items():
                        if isinstance(v, list):
                            rows[' '.join((ev, chart, part, i))] = [v, u, u]
        return rows
    if 'graph_events' in data:
        entries = {k.split('|')[-1]: v for k, v in data['graph_events'].items()
                   if v['graph_id'] == sid and v['graph'] == name and
                   k.rsplit('|', 1)[0] in (name, sid+'|'+cell)}
    else:
        entries = {'archived500': next(v for v in data['graphs']
                                       if (v['stable_id'], v['cell']) == (sid, cell))}
    for event, entry in entries.items():
        ev = 'archived500' if event == 'archived' else event
        for chart, parts in entry['charts'].items():
            ch = '|'.join(chart.split('|')[::-1][:2])
            for part, field in zip(PARTS, ('metric', 'longitudinal', 'graph')):
                col = parts[field]
                for i in map(str, range(-4, 1)):
                    v, u = col['value'][i], col['u_abs'][i]
                    if u or cz(v):
                        rows[' '.join((ev, ch, part, i))] = [v, u, col['U_abs']]
    return rows


def history(graphs):
    bad, physical, envelopes, topside = [], [], [], []
    count = 0
    for g in graphs:
        for location, (old, u, envelope) in g['prior'].items():
            ev, chart, part, i = location.split()
            row = g['events'][ev]['charts'][chart][part]['orders'][i]
            diff = cz(row['value']) - cz(old)
            if 'closure' in g:
                topside.append(max(abs(diff.real), abs(diff.imag))/u)
                continue
            count += 1
            pull = abs(diff)/u
            envelopes.append(abs(diff)/envelope)
            if int(i) >= -2:
                physical.append(pull)
            if pull > 1:
                bad.append(dict(key=g['key'], display_name=g['display_name'], location=location,
                                structural_zero=row['structural_zero'], pull=pull,
                                difference=[diff.real, diff.imag], real_pull=abs(diff.real)/u,
                                imaginary_pull=abs(diff.imag)/u, u_old=u, U_abs_old=envelope))
    nonzero = [x for x in bad if not x['structural_zero']]
    require(len(topside) == 1056 and max(topside) < .141, 'topside prior')
    require(count == 1224 and len(physical) == 756 and max(physical) < .489 and
            max(envelopes) < .489, 'physical prior')
    require(len(bad) == 144 and len(nonzero) == 74 and
            sum(x['real_pull'] > 1 for x in nonzero) == 46 and
            {x['display_name'] for x in bad if x['pull'] > 3} == {'D0166', 'D0560'},
            'historical findings')
    return bad
ROSTER = {'abee8f5975eabd9c2559adc3b37a0e43|qqbar-two_loop_born-1': ['D040', None, 'box', 'release', []],
          '1068e6cf867611fa187b103aa0ec7909|gg-two_loop_born-1': ['D0140', None, 'box', 'release', []],
          'd9e56c9498318744e164080416c66aab|qqbar-two_loop_born-1': ['D044', None, 'triangle', 'release', []],
          '8c964f741f4652786b4d062bd4ed12ff|gg-two_loop_born-1': ['D0144', None, 'triangle', 'release', []],
          '501b542387e9d0cad60c2c4ffb8dcea1|qqbar-two_loop_born-1': ['D046', None, 'triangle', 'release', []],
          'c90e690592c8378833d3111af91ea157|gg-two_loop_born-1': ['D0146', None, 'triangle', 'release', []],
          '56a279035d7a6d6e2c4db4e560260ee5|qqbar-two_loop_born-1': ['D041', None, 'box', 'release', []],
          'ec79cb24f749d692fcdeb122a6cf3c69|gg-two_loop_born-1': ['D0141', None, 'box', 'release', []],
          'e92aad2763f290924a031643da01c2d1|qqbar-two_loop_born-1': ['D043', None, 'triangle', 'release', []],
          'bf154f4859189c8007a731af83d1a51f|gg-two_loop_born-1': ['D0143', None, 'triangle', 'release', []],
          'e5633b11ca34b68c1b264982accc7393|qqbar-two_loop_born-1': ['D047', None, 'triangle', 'release', []],
          '2b7be0dc6415dfc0eed4938fcd4eb537|gg-two_loop_born-1': ['D0147', None, 'triangle', 'release', []],
          '63b409e9c0dab714c2e3200624757f41|gg-two_loop_born-0': ['D0346', 'D0466', 'ghost loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'nonzero historical third pole discrepancy']],
          'c95fdb865a5ae50c861b1609a1be4461|gg-two_loop_born-0': ['D0354', 'D0471', 'ghost loop', 'release-with-label', ['full colour only', 'fixed export uncertainty']],
          '5c012e92824408943567052b5df8450d|gg-two_loop_born-1': ['D0466', 'D0466', 'light-quark loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'nonzero historical third pole discrepancy']],
          'c1ad002f1bc4368ccd10a33885d9936d|gg-two_loop_born-1': ['D0471', 'D0471', 'light-quark loop', 'release-with-label', ['full colour only', 'fixed export uncertainty']],
          'b170de53b67b792cd591dd8d19618c55|gg-two_loop_born-0': ['D0824', 'D0466', 'gluon loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'nonzero historical third pole discrepancy']],
          '36f06b0857d176e41e49982aad9322b5|gg-two_loop_born-0': ['D0838', 'D0471', 'gluon loop', 'release-with-label', ['full colour only', 'fixed export uncertainty']],
          '931126b1ac3805a246df749528f4dc3b|gg-two_loop_born-0': ['D0352', 'D0462', 'ghost loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'longitudinal zero allowance and missed precision target', 'nonzero historical third pole discrepancy']],
          '8dd5b804c8cb9768e8c85a818dd28531|gg-two_loop_born-0': ['D0830', 'D0462', 'gluon loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'longitudinal zero allowance and missed precision target', 'nonzero historical third pole discrepancy']],
          'e69139045c8a9698d1f8a1a408e462b9|gg-two_loop_born-1': ['D0462', 'D0462', 'light-quark loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'longitudinal zero allowance and missed precision target', 'nonzero historical third pole discrepancy']],
          '14f2ed9500b35dbdd8877177afa9f5ca|gg-two_loop_born-1': ['D0165', 'D0165', 'light-quark loop', 'release-with-label', ['full colour only', 'fixed export uncertainty']],
          'ba1c82716875b57b61d3dc2b47018df0|gg-two_loop_born-1': ['D0166', 'D0166', 'light-quark loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'division remainder in authors1tev longitudinal input', 'nonzero historical third pole discrepancy']],
          'ca598f69ec757f4b3fbfa3ad29645268|gg-two_loop_born-0': ['D0269', 'D0165', 'ghost loop', 'release-with-label', ['full colour only', 'fixed export uncertainty']],
          '59001093329d6cd19b4082fe5db3f766|gg-two_loop_born-0': ['D0270', 'D0166', 'ghost loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'division remainder in authors1tev longitudinal input']],
          '7daf00e768b97eed93da84258ab6a57e|gg-two_loop_born-0': ['D0559', 'D0165', 'gluon loop', 'release-with-label', ['full colour only', 'fixed export uncertainty']],
          '3dd43c84bfae160b1aa83cc8b73feb74|gg-two_loop_born-0': ['D0560', 'D0166', 'gluon loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'division remainder in authors1tev longitudinal input', 'nonzero historical third pole discrepancy']],
          '27701b923d8c374eed939f2666ed4917|gg-two_loop_born-1': ['D0459', 'D0459', 'light-quark loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'longitudinal zero allowance and missed precision target', 'nonzero historical third pole discrepancy']],
          '7784963c3ac08410c74a2f4ad6696401|gg-two_loop_born-0': ['D0349', 'D0459', 'ghost loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'longitudinal zero allowance and missed precision target', 'nonzero historical third pole discrepancy']],
          '8bb950a1ee950dde5ad4e5f1ffd5082f|gg-two_loop_born-0': ['D0827', 'D0459', 'gluon loop', 'release-with-label', ['full colour only', 'fixed export uncertainty', 'longitudinal zero allowance and missed precision target', 'nonzero historical third pole discrepancy']]}


def inventory(data):
    require(data['new_graph_count'] == 0 and data['public_counts'] == [2188, 4482]
            and data['supported_orders'] == [-3, -2, -1, 0]
            and data['separately_certified'] == [1], 'scope')
    graphs = data['graphs']
    require(len(graphs) == 30 and {g['key'] for g in graphs} == set(ROSTER), 'roster')
    for g in graphs:
        require(g['key'] == g['stable_id']+'|'+g['cell'], 'composite key')
        require(ROSTER[g['key']] == [g['display_name'], g.get('host'),
                g.get('bubble', g.get('topology')), g['disposition'], g['labels']]
                and g['already_public'] and not g['new_graph'], 'disposition')
        require(set(g['events']) == {'archived500', 'authors1tev'}, 'events')
        for event in g['events'].values():
            sep = '|' if 'host' in g else '_'
            require(set(event['charts']) == {a+sep+b for a in ('raw', 'exp')
                    for b in ('mu2=1', 'mu=mt')}, 'charts')
            if 'host' in g:
                require(event['colour_scope'] == 'full', 'colour scope')
    # Names are unique aliases only within the pinned composite roster.
    return {g['display_name']: g for g in graphs}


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
        zero = (i == -4 or (i == -3 and ('closure' in g or (part == 'long' and g['host'] not in ('D0165', 'D0166'))))
                or (i == -2 and g.get('topology') == 'box'))
        require(row['structural_zero'] is zero, 'structural flag')
        if zero:
            require(abs(z) <= row['u_abs']*(1+5e-16) and abs(z) <= scale*(1e-24 if i == -4 or 'closure' in g else 1.37e-11),
                    'zero allowance')
        require(abs(z-cz(list(map(float, row['value_30d'])))) <= 3e-16*abs(z), 'decimal')
        pre = max(row['delta1'], row['delta2'], row['abs_r1_minus_r2'])
        require(close(pre, row['u_abs_pre_floor']) and
                close(row['u_abs'], max(pre+2e-15*abs(z), abs(z) if zero else 0)), 'floor')
        require(abs(z-cz(list(map(float, row['review_256'])))) <= row['u_abs']*(1+5e-16), 'review')
        require(abs(z-cz(row['route2_value'])) <= pre+4e-16*abs(z), 'second route')
    for label, indices, m in [('supported', range(-3, 1), scale), ('eps1', [1], full)]:
        for suffix in ('', '_pre_floor'):
            u = max(rows[str(i)]['u_abs'+suffix] for i in indices)
            require(close(t['U_abs_'+label+suffix], u) and
                    close(t['U_over_M_'+label+suffix], u/m), 'envelope')
            limit = 1.07e-19 if suffix else 2.001e-15
            if not suffix and label == 'supported' and part == 'long' and 'host' in g:
                limit = 1e-12
                if ev == 'authors1tev':
                    limit = {'D0462': 1.364e-11, 'D0459': 4e-12}.get(g['host'], limit)
            require(u/m <= limit, 'precision')
    return values


def shift(a, i, log):
    return sum(v*log**(i-j)/math.factorial(i-j) for j, v in a.items() if j <= i)


def log_scale(chart, mt):
    return (2*.57721566490153286 if chart.startswith('exp') else 0) + (
        4*math.log(mt) if chart.endswith('mt') else 0)


def relations(index, events):
    for g in index.values():
        for ev, event in g['events'].items():
            charts = event['charts']
            raw = 'raw|mu2=1' if 'host' in g else 'raw_mu2=1'
            for ch, cols in charts.items():
                require(set(cols) == set(PARTS), 'parts')
                log = log_scale(ch, events[ev]['mt_GeV'])
                for p in PARTS:
                    a = bounds(g, ev, p, cols[p])
                    base = {i: cz(charts[raw][p]['orders'][str(i)]['value']) for i in ORDERS}
                    for i, z in a.items():
                        m = cols[p]['M_all_incl_eps1'] if i == 1 else cols[p]['M_supported']
                        require(abs(z-shift(base, i, log)) <= 2e-11*m, 'transport')
                        if p == 'total':
                            parts = [cz(cols[q]['orders'][str(i)]['value']) for q in PARTS[:2]]
                            require(abs(z-sum(parts)) <= 1e-14*max(m, *map(abs, parts)), 'sum')
                        elif 'host' in g and g['host'] != g['display_name']:
                            host = index[g['host']]['events'][ev]['charts'][ch][p]['orders']
                            ghost = g['bubble'] == 'ghost loop'
                            r, t = (((-3, 0), (6, -6)) if ghost else
                                    ((-57, 36), (-66, 42)))[p == 'long']
                            rhs = r*cz(host[str(i)]['value'])
                            if i > -4:
                                rhs += t*cz(host[str(i-1)]['value'])
                            require(abs(8*(z-a.get(i-1, 0))-rhs) <= 1e-13*m, 'partner')


def ward(index, events):
    for ev, event in events.items():
        for closure, prefix in [('qq', 'D0'), ('gg', 'D01')]:
            for group, ids in [('A', (40, 44, 43)), ('B', (41, 47, 46))]:
                raw = remainder_series(closure, group, event, K=48)
                series = {int(i): z for i, z in raw.items() if int(i) >= -2}
                trace = cz(event['born_trace_T'][closure][group])
                pole = -4*KAPPA[closure]*trace/(16*math.pi**2*event['s_GeV2'])**2
                charts = [index[prefix+str(n)]['events'][ev]['charts'] for n in ids]
                for ch in charts[0]:
                    log = log_scale(ch, event['mt_GeV'])
                    for i in range(-2, 2):
                        a, b, c = [cz(x[ch]['long']['orders'][str(i)]['value']) for x in charts]
                        target = shift(series, i, log)
                        require(abs(a+b-c) <= 1e-12*max(abs(a), abs(b), abs(c)), 'outer Ward')
                        require(abs(a+b+c-target) <= 1e-9*abs(target), 'closed Ward')
                    for x in charts[1:]:
                        require(abs(cz(x[ch]['metric']['orders']['-2']['value'])-pole)
                                <= 1e-13*abs(pole), 'triangle')

README_SHA = '662c218958dcb0147d4dbe920bd13400db941c5dbc210e439ce9f04cdf571404'

RESULTS_SHA = 'a42d4b24a239fd1c106bc7ae52aa437b44355d8a61026f7b501959fd1fbdadee'


def impact(data):
    for chart, item in data['impact_441'].items():
        before, after = item['before'], item['after']
        for i, ratios in zip((2, 4), item['ratios']):
            for field, ratio in zip(('lin', 'quad'), ratios):
                require(close(before[field][i]/after[field][i], ratio), 'impact ratio')
        for old, new, ratio in zip(before['pole_gate'], after['pole_gate'], item['ratios'][0]):
            require(close(old/new, ratio), 'gate ratio')
        if chart.endswith('mt'):
            linear, quad = after['pole_gate']
            require(1.709 < linear < 1.7091 and .364 < quad < .3641, 'gate')


def controls(data, index, files):
    g = index['D0462']
    col = g['events']['authors1tev']['charts']['raw|mu2=1']['long']
    rows = col['orders']
    def check():
        bounds(g, 'authors1tev', 'long', col)

    tests = [
        (files, 'README.md', b'', lambda: manifest(files), 'manifest'),
        (g, 'cell', 'gg-two_loop_born-0', lambda: inventory(data), 'composite key'),
        (g, 'disposition', 'release', lambda: inventory(data), 'disposition'),
        (data, 'new_graph_count', 1, lambda: inventory(data), 'scope'),
        (rows['-3'], 'u_abs', 0, check, 'zero allowance'),
        (rows['-3'], 'structural_zero', False, check, 'structural flag'),
        (rows['0'], 'value', [1, 1], check, 'scale'),
        (rows['1'], 'review_256', ['1', '1'], check, 'review'),
        (rows['0'], 'u_abs_pre_floor', 1, check, 'floor'),
        (col, 'U_over_M_eps1', 1, check, 'envelope'),
        (data['impact_441']['exp|mu=mt']['after']['lin'], 2, 1,
         lambda: impact(data), 'impact ratio'),
        (data['events']['archived500']['born_trace_T']['gg'], 'A', [0, 0],
         lambda: ward(index, data['events']), 'closed Ward'),
    ]
    for obj, key, value, run, expected in tests:
        old = obj[key]
        try:
            obj[key] = value
            run()
        except ValueError as exc:
            require(str(exc) == expected, 'unexpected rejection '+str(exc))
        else:
            raise ValueError('negative control accepted '+expected)
        finally:
            obj[key] = old
    print('Rejected', len(tests), 'controls including', ', '.join(t[-1] for t in tests))


def main():
    files = {n: (ROOT/n).read_bytes() for n in
             ('README.md', 'results.json', 'verify.py', 'MANIFEST.sha256')}
    manifest(files)
    for raw in files.values():
        privacy(raw.decode())
    data = json.loads(files['results.json'], object_pairs_hook=unique)
    index = inventory(data)
    relations(index, data['events'])
    ward(index, data['events'])
    impact(data)
    bad = history(data['graphs'])
    require(len(bad) == len(data['exceedances']), 'exceedance count')
    for actual, recorded in zip(bad, data['exceedances']):
        for field, value in actual.items():
            if isinstance(value, float):
                require(close(value, recorded[field]), 'exceedance pull')
            else:
                require(value == recorded[field], 'exceedance details')
    found = set()
    for name, sha in data['prior_sha256'].items():
        path = ROOT.parent.parent/name
        if path.exists():
            require(digest(path.read_bytes()) == sha, 'prior hash '+name)
            found.add(name)
            if name.endswith('events.json'):
                require(source(path)['events'] == data['events'], 'Born traces')
    for g in index.values():
        if g['prior_file'] in found:
            require(prior(g, ROOT.parent.parent/g['prior_file']) == g['prior'], 'prior values')
    require(digest(files['results.json']) == RESULTS_SHA and
            digest(files['README.md']) == README_SHA, 'release pins')
    controls(data, index, files)
    print('PASS 30 graphs, 4320 coefficients, 2280 comparisons, 144 disclosed exceedances,',
          len(found), 'sibling files, 0 privacy hits')


if __name__ == '__main__':
    main()
