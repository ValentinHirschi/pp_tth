#!/usr/bin/env python3
"""Generate every published table of this package from its fixtures (standard library only).

    python3 -B export.py            # rewrite results/ and TABLES.md
    python3 -B verify.py            # regenerate in memory, compare, run checks and negative controls

Inputs are the files under fixtures/ and seven public tables elsewhere in this
repository, all hash-locked in manifest.json. Nothing here needs the solver,
Symbolica, a licence or the live cache. `build(mutation)` returns the data and
the file contents; verify.py feeds it the negative-control mutations.
"""
import csv, io, json, math, re
from decimal import Decimal, getcontext, localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import amfbank

PKG = Path(__file__).resolve().parent
ROOT = PKG.parent.parent
PUBLIC = {
    'keys': 'benchmarks/master-bank-keys.json',
    'probes': 'benchmarks/one-loop-probes.json',
    'oneloop_bank': 'benchmarks/oracle/ordered_scalar_bank.csv',
    'oneloop_errors': 'benchmarks/oracle/ordered_scalar_errors.csv',
    'elementary': 'benchmarks/oracle/ordered_elementary_positive.csv',
    'madloop': 'benchmarks/oracle/full_laurent.csv',
    'madloop_timing': 'benchmarks/oracle/madloop_timing.json',
    'ext_components': 'benchmarks/oneloop-amplitude-components.csv',
}
EVENTS = ('archived', 'nearby2')
ORDERS = (-2, -1, 0)
OLO = {-2: 'm2', -1: 'm1', 0: '0'}
MT, MH = Fraction('173.3'), Fraction(125)
MUTATIONS = ('none', 'drop_msbar_conversion', 'conjugate_i0', 'swap_columns_4_5', 'truncate_eps1', 'corrupt_key_hash')
getcontext().prec = 120
PI = Decimal('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899863')
PI2_12 = float(PI * PI / 12)


def read(rel):
    return (ROOT / rel).read_bytes()


def dec(x, digits):
    """Correctly rounded decimal string of an exact Fraction with `digits` significant digits."""
    if x == 0:
        return '0'
    with localcontext() as c:
        c.prec = digits
        d = Decimal(x.numerator) / Decimal(x.denominator)
    return format(d, f'.{digits - 1}e')


def fmt(x):
    return format(x, '.17g') if isinstance(x, float) else str(x)


def csv_text(header, rows):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator='\n')
    w.writerow(header)
    for r in rows:
        w.writerow([fmt(v) for v in r])
    return buf.getvalue()


def key_hash(key):
    return sha256(json.dumps(key, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def hel_label(h):
    return ''.join('+' if x > 0 else '-' for x in h)


def cabs(re_, im_):
    return math.hypot(re_, im_)


# ---------------------------------------------------------------- scalar bank
def scalar_bank(mutation):
    raw = (PKG / 'fixtures' / 'physical-boundaries.bin').read_bytes()
    bank = amfbank.decode(raw)
    ident, bnd = bank['identities'][0], bank['boundaries'][0]
    keys = json.loads(read(PUBLIC['keys']))['qqbar']
    coeff = {(c, k): (bnd['coefficients'][k + 2][c]['re'], bnd['coefficients'][k + 2][c]['im'])
             for k in range(bnd['leading'], bnd['last'] + 1) for c in range(len(keys))}
    errs = {(c, k): bnd['accuracy']['comparison_errors'][k + 2][c]
            for k in range(bnd['leading'], bnd['last'] + 1) for c in range(len(keys))}
    if mutation == 'conjugate_i0':
        coeff = {a: (re_, -im_) for a, (re_, im_) in coeff.items()}
    if mutation == 'swap_columns_4_5':
        coeff = {(({4: 5, 5: 4}.get(c, c)), k): v for (c, k), v in coeff.items()}
    if mutation == 'truncate_eps1':
        coeff = {a: v for a, v in coeff.items() if a[1] < 1}
    dom = ident['domain']
    return {'raw_sha256': sha256(raw).hexdigest(), 'envelope': bank['envelope'], 'identity_key': ident['key'],
            'plus_i0': ident['plus_i0'], 'basis_size': ident['basis_size'], 'schema': dom['schema'],
            'endpoints': bank['endpoints'], 'boundaries': len(bank['boundaries']), 'point_kind': bnd['point'],
            'range': (bnd['leading'], bnd['last']), 'accuracy': {k: v for k, v in bnd['accuracy'].items()
                                                                if k != 'comparison_errors'},
            'bits': sorted({b for row in bnd['coefficients'] for z in row for b in z['bits']}),
            'domain_keys': dom['ordered_scalar_keys'], 'keys': keys, 'coeff': coeff, 'errors': errs,
            'anchor': [Fraction(x) for x in dom['anchor']], 'h': Fraction(dom['h']),
            'directions': [[Fraction(x) for x in d] for d in dom['directions']]}


def decimal_chart(event):
    """Chart (mt=1) of a public decimal probe event, exactly as benchmarks/oracle/reproduce_bank.py."""
    runs = {r['id']: r for r in json.loads(read(PUBLIC['probes']))['ttH_MadLoop']['runs']}
    a, b, t, u, _ = [[Fraction(x) / MT for x in p] for p in runs[event]['momenta_E_px_py_pz_GeV']]
    dot = lambda x, y: x[0] * y[0] - sum(i * j for i, j in zip(x[1:], y[1:]))
    return [2 * dot(a, b), *(1 - 2 * dot(beam, top) for beam in (a, b) for top in (t, u))]


def geometry():
    runs = {r['id']: r for r in json.loads(read(PUBLIC['probes']))['ttH_MadLoop']['runs']}
    out = {}
    with localcontext() as c:
        c.prec = 60
        mom = {e: [[Decimal(x) for x in p] for p in runs[e]['momenta_E_px_py_pz_GeV']] for e in EVENTS}

        def rest_direction(p):
            t, u = p[2], p[3]
            P = [x + y for x, y in zip(t, u)]
            m2 = P[0] ** 2 - sum(x * x for x in P[1:])
            m = m2.sqrt()
            beta = [x / P[0] for x in P[1:]]
            b2 = sum(x * x for x in beta)
            g = 1 / (1 - b2).sqrt()
            bp = sum(x * y for x, y in zip(beta, t[1:]))
            vec = [t[i + 1] + ((g - 1) * bp / b2 - g * t[0]) * beta[i] for i in range(3)]
            norm = sum(x * x for x in vec).sqrt()
            return [x / norm for x in vec], m, norm

        dirs = {}
        for e in EVENTS:
            p = mom[e]
            d, m, k = rest_direction(p)
            s = (p[0][0] + p[1][0]) ** 2 - sum((x + y) ** 2 for x, y in zip(p[0][1:], p[1][1:]))
            dirs[e] = d
            out[e] = {'sqrt_s_GeV': float(s.sqrt()), 'm_tt_GeV': float(m), 'top_momentum_in_tt_rest_frame_GeV': float(k),
                      'm_tt_over_2mt_minus_1': float(m / (2 * Decimal('173.3')) - 1),
                      's_tt_over_4mt2_minus_1': float(m * m / (4 * Decimal('173.3') ** 2) - 1)}
        chord = sum((x - y) ** 2 for x, y in zip(dirs['archived'], dirs['nearby2'])).sqrt()
        x = chord / 2
        asin = x + x ** 3 / 6 + 3 * x ** 5 / 40 + 5 * x ** 7 / 112
        out['rotation_rad'] = float(2 * asin)
        out['rotation_deg'] = float(2 * asin * 180 / PI)
        out['beams_identical'] = mom['archived'][:2] == mom['nearby2'][:2]
        out['higgs_3momentum_identical'] = mom['archived'][4][1:] == mom['nearby2'][4][1:]
        out['higgs_energy_difference_GeV'] = float(mom['nearby2'][4][0] - mom['archived'][4][0])
    return out


def anchor_info(sb):
    names = ['s12', 't13', 't14', 't23', 't24']
    dec_chart = {e: decimal_chart(e) for e in EVENTS}
    near = [a + d for a, d in zip(sb['anchor'], sb['directions'][0])]
    rows = []
    for i, n in enumerate(names):
        a = sb['anchor'][i]
        rows.append({'coordinate': n, 'binary64_anchor_exact': str(a),
                     'binary64_anchor_hex': float(a).hex(), 'exactly_binary64': Fraction(float(a)) == a,
                     'archived_decimal_chart_60_digits': dec(dec_chart['archived'][i], 60),
                     'anchor_minus_decimal': float(a - dec_chart['archived'][i]),
                     'transport_direction_exact': str(sb['directions'][0][i]),
                     'binary64_nearby2_exact': str(near[i]), 'binary64_nearby2_exactly_binary64': Fraction(float(near[i])) == near[i],
                     'nearby2_minus_decimal': float(near[i] - dec_chart['nearby2'][i]),
                     'relative_displacement': float(sb['directions'][0][i] / a)})
    h_dec = (MH / MT) ** 2
    return {'chart': 'raw coordinates in units m_t = 1: s12 = (p1+p2)^2, t_ij = (p_i - p_j)^2 for beams i=1,2 and tops j=3,4',
            'h_exact': str(sb['h']), 'h_hex': float(sb['h']).hex(), 'h_minus_(125/173.3)^2': float(sb['h'] - h_dec),
            'coordinates': rows, 'label': 'binary64 anchor (the exact rational value of the binary64 invariants; not the archived decimal event)',
            'measure': 'raw d^Dk/(i pi^(D/2)), D = 4 - 2 epsilon, denominators (k+r_j)^2 - m_j^2 + i0, m_t^2 = mu^2 = 1, no Gamma-function or e^(gamma_E epsilon) prefactor',
            'i0': '+i0 (Feynman); identity flag plus_i0 = %s' % sb['plus_i0']}


def scalar_tables(sb):
    keys = sb['keys']
    bank_rows, masters = [], []
    for c, key in enumerate(keys):
        entry = {'column': c, 'lines': len(key['masses']), 'masses': key['masses'], 'intervals': key['intervals'],
                 'key_sha256': key_hash(key), 'orders': {}}
        for k in range(-2, 2):
            if (c, k) not in sb['coeff']:
                continue
            re_, im_ = sb['coeff'][c, k]
            e = sb['errors'][c, k]
            r = [c, len(key['masses']), '|'.join(key['masses']), key_hash(key), k, dec(re_, 90), dec(im_, 90), dec(e, 3)]
            bank_rows.append(r)
            entry['orders'][str(k)] = {'re': r[5], 'im': r[6], 'comparison_error': r[7]}
        masters.append(entry)
    return bank_rows, masters


def load_public_scalars():
    pub, bound, elem = {}, {}, {}
    for r in csv.DictReader(io.StringIO(read(PUBLIC['oneloop_bank']).decode())):
        if r['channel'] == 'qqbar':
            for k, n in OLO.items():
                pub[r['point'], int(r['column']), k] = (Fraction(r[f'raw_{n}_re']), Fraction(r[f'raw_{n}_im']), r['key_sha256'])
    for r in csv.DictReader(io.StringIO(read(PUBLIC['oneloop_errors']).decode())):
        if r['channel'] == 'qqbar':
            for k, n in OLO.items():
                bound[r['point'], int(r['column']), k] = float(r[f'err_{n}'])
    for r in csv.DictReader(io.StringIO(read(PUBLIC['elementary']).decode())):
        if r['channel'] == 'qqbar':
            elem[r['point'], int(r['column'])] = (Fraction(r['raw_p1_re']), Fraction(r['raw_p1_im']), r['key_sha256'])
    return pub, bound, elem


def load_anchor_references():
    olo, rout, b64 = {}, {}, {}
    for r in csv.DictReader((PKG / 'fixtures' / 'oneloop-anchor' / 'oneloop_points.csv').open()):
        c = int(r['column'])
        for k, n in OLO.items():
            olo[r['point'], c, k] = (Fraction(Decimal(r[f'raw_{n}_re'])), Fraction(Decimal(r[f'raw_{n}_im'])))
        rout[r['point'], c] = float(r['routing_diff'])
        b64[r['point'], c] = float(r['binary64_diff'])
    elem = {}
    for r in csv.DictReader((PKG / 'fixtures' / 'oneloop-anchor' / 'elementary_points.csv').open()):
        c = int(r['column'])
        for k, n in ((-1, 'm1'), (0, '0'), (1, 'p1')):
            elem[r['point'], c, k] = (Fraction(r[f'raw_{n}_re']), Fraction(r[f'raw_{n}_im']))
        elem[r['point'], c, 'err'] = float(r['err_p1'])
    return olo, rout, b64, elem


def fdiff(a, b):
    return float(abs(complex(float(a[0] - b[0]), float(a[1] - b[1]))))


def scalar_comparison(sb, mutation='none'):
    pub, bound, pelem = load_public_scalars()
    if mutation == 'corrupt_key_hash':  # negative control: one public key hash no longer matches its column
        pub = {a: (v[0], v[1], key_hash(sb['keys'][1])) if a[1] == 0 else v for a, v in pub.items()}
    olo, rout, b64, elem = load_anchor_references()
    rows, stats = [], {'exceed': [], 'closure': [], 'elementary_closure': [], 'missing': []}
    for c, key in enumerate(sb['keys']):
        for k in (-2, -1, 0, 1):
            nat = sb['coeff'].get((c, k))
            if nat is None:
                stats['missing'].append((c, k))
                continue
            if k < 1:
                p = pub['archived', c, k]
                d_pub = fdiff(nat, p)
                d_anchor = fdiff(nat, olo['binary64_anchor', c, k])
                shift = fdiff(olo['binary64_anchor', c, k], p[:2])
                reproduce = fdiff(olo['archived', c, k], p[:2])
                exceeds = d_pub > bound['archived', c, k]
                if exceeds:
                    stats['exceed'].append((c, k, d_pub, bound['archived', c, k], d_anchor, shift))
                stats['closure'].append((d_anchor, c, k))
                rows.append([c, k, len(key['masses']), dec(nat[0], 20), dec(nat[1], 20), dec(p[0], 20), dec(p[1], 20),
                             format(d_pub, '.3e'), format(bound['archived', c, k], '.3e'), exceeds,
                             format(reproduce, '.2e'), format(d_anchor, '.2e'), format(shift, '.3e'),
                             format(rout['binary64_anchor', c], '.1e'), format(b64['binary64_anchor', c], '.1e'),
                             p[2] == key_hash(key)])
            elif len(key['masses']) <= 2:
                p = pelem['archived', c]
                e_anchor = elem['binary64_anchor', c, 1]
                d_pub = fdiff(nat, p)
                d_anchor = fdiff(nat, e_anchor)
                shift = fdiff(e_anchor, p[:2])
                reproduce = fdiff(elem['archived', c, 1], p[:2])
                stats['elementary_closure'].append((d_anchor, c, k))
                rows.append([c, k, len(key['masses']), dec(nat[0], 20), dec(nat[1], 20), dec(p[0], 20), dec(p[1], 20),
                             format(d_pub, '.3e'), '', '', format(reproduce, '.2e'), format(d_anchor, '.2e'),
                             format(shift, '.3e'), '', '', p[2] == key_hash(key)])
    # lower elementary orders against the closed-form quadrature at the anchor as a second reference
    for c, key in enumerate(sb['keys']):
        if len(key['masses']) <= 2:
            for k in (-1, 0):
                if (c, k) in sb['coeff']:
                    stats['elementary_closure'].append((fdiff(sb['coeff'][c, k], elem['binary64_anchor', c, k]), c, k))
    header = ['column', 'order', 'lines', 'native_re', 'native_im', 'public_decimal_re', 'public_decimal_im',
              'abs_native_minus_public', 'public_error_bound', 'exceeds_public_bound', 'abs_our_replay_minus_public',
              'abs_native_minus_reference_at_binary64_anchor', 'abs_coordinate_shift_of_reference',
              'reference_routing_spread', 'reference_binary64_minus_binary128', 'public_key_sha256_matches']
    return header, rows, stats


# ---------------------------------------------------------------- observables
def load_madloop():
    out = {}
    for r in csv.DictReader(io.StringIO(read(PUBLIC['madloop']).decode())):
        if r['channel'] != 'qqbar' or r['point'] not in EVENTS:
            continue
        e = {'born': float(r['born'])}
        for s, tag in (('bare', 'bare'), ('ren', 'ren')):
            for k, n in ((-2, 'm2'), (-1, 'm1'), (0, '0')):
                e[s, k] = (float(r[f'full_{tag}_re_eps_{n}']), float(r[f'full_{tag}_im_eps_{n}']))
        out[r['point'], r['helicity']] = e
    return out


def load_ext():
    out = {}
    for r in csv.DictReader(io.StringIO(read(PUBLIC['ext_components']).decode())):
        if r['channel'] == 'qqbar' and r['point'] in EVENTS:
            out[r['point'], r['helicity'], r['scheme'], int(r['epsilon']), r['part']] = (
                float(r['computed']), float(r['reference']))
    return out


def native_rows(producer, event):
    pt = next(p for p in producer['points'] if p['point'] == event)
    res = pt['result']
    rows = {}
    for h in res['helicities']:
        lab = hel_label(h['helicities'])
        rows[lab] = {'born': h['born'], 'bare': h['bare_interference'], 'ren': h['renormalized_interference']}
    rows['sum'] = {'born': res['born'], 'bare': res['bare_interference'], 'ren': res['renormalized_interference']}
    return pt, rows


def observables(event, producer, mutation):
    ml, ext = load_madloop(), load_ext()
    pt, nat = native_rows(producer, event)
    sum_born = nat['sum']['born']
    rows, worst = [], {}
    order = sorted([h for h in nat if h != 'sum']) + ['sum']
    for h in order:
        n = nat[h]
        m = ml[event, h]
        for s in ('bare', 'ren'):
            for i, k in enumerate(ORDERS):
                nre, nim = n[s][i]['re'], n[s][i]['im']
                mre, mim = m[s, k]
                if k == 0 and mutation != 'drop_msbar_conversion':
                    v2 = m[s, -2]
                    mre, mim = mre - PI2_12 * v2[0], mim - PI2_12 * v2[1]
                ere, ref_re = ext[event, h, s, k, 'real']
                eim, ref_im = ext[event, h, s, k, 'imag']
                born = n['born'] if h != 'sum' else sum_born
                d_ml = cabs(nre - mre, nim - mim)
                d_ext = cabs(nre - ere, nim - eim)
                d_conv = cabs(mre - ref_re, mim - ref_im)
                scale = born if born > 0 else 1e-12 * sum_born
                rows.append([h, s, k, born, nre, nim, mre, mim, ere, eim, format(d_ml, '.3e'), format(d_ext, '.3e'),
                             format(d_ml / scale, '.3e'), format(d_ext / scale, '.3e')])
                for name, val, sc in (('madloop_abs', d_ml, 1), ('ext_abs', d_ext, 1), ('madloop_over_born', d_ml, scale),
                                      ('ext_over_born', d_ext, scale), ('conversion_vs_public_reference', d_conv, 1)):
                    v = val / sc
                    if v > worst.get(name, (-1,))[0]:
                        worst[name] = (v, f'{h}/{s}/eps^{k}', d_ml if 'madloop' in name else d_ext)
    born_rows = [[h, nat[h]['born'], ml[event, h]['born'], format(abs(nat[h]['born'] - ml[event, h]['born']), '.3e')]
                 for h in order]
    zero = [r for r in rows if r[0] != 'sum' and r[3] == 0]
    stats = {'worst': worst, 'selection_zero_cells': 2 * len(zero),
             'selection_zero_max_abs': max(max(abs(x) for x in r[4:10]) for r in zero) if zero else None,
             'nontrivial_complex_cells': len([r for r in rows if r[3] > 0]),
             'complex_cells': len(rows)}
    header = ['helicity', 'scheme', 'order', 'born_GeV-2', 'native_re', 'native_im', 'madloop_converted_re',
              'madloop_converted_im', 'external_master_re', 'external_master_im', 'abs_native_minus_madloop',
              'abs_native_minus_external_master', 'native_minus_madloop_over_born', 'native_minus_external_master_over_born']
    return header, rows, born_rows, stats, pt


def error_budget(pt, stats):
    r = pt['result']
    return {'solver_master_abs_error_GeV-2 [eps^-2,eps^-1,eps^0]': r['master_abs_error'],
            'numerator_roundoff_sensitivity_GeV-2': r['numerator_roundoff_sensitivity'],
            'projection_roundoff_estimate_GeV-2': r['projection_roundoff_estimate'],
            'master_verified_digits': r['diagnostics']['master_verified_digits'],
            'transport_charts': r['diagnostics']['charts'],
            'observed_max_abs_vs_external_master_GeV-2': stats['worst']['ext_abs'][0],
            'observed_max_abs_vs_madloop_GeV-2': stats['worst']['madloop_abs'][0]}


def blind_directions(pt):
    """What 2<B|M1> cannot see: it is linear in the octet amplitude only (tree q qbar is pure octet)."""
    res = pt['result']
    assert res['colour_basis'] == ['octet', 'singlet']
    ratios, rows = [], []
    for h in res['helicities']:
        if h['born'] == 0:
            continue
        A = [[complex(z['re'], z['im']) for z in o] for o in h['renormalized_amplitudes']]
        I = [complex(z['re'], z['im']) for z in h['renormalized_interference']]
        ratios.append(I[0] / abs(A[0][0]) ** 2)
        rows.append((A, I))
    R = sum(ratios) / len(ratios)
    resid = max(abs(I[k] - R * A[0][0].conjugate() * A[k][0]) for A, I in rows for k in range(3))
    singlet = max(abs(A[2][1]) for A, I in rows)
    ratio = max(abs(A[2][1]) / abs(A[2][0]) for A, I in rows)
    pole = max(abs(A[k][1]) for A, I in rows for k in (0,))
    return {'interference_equals_common_constant_times_conj(octet double pole)_times_octet': {
                'constant': [R.real, R.imag], 'max_spread_of_constant_over_helicities': max(abs(x - R) for x in ratios),
                'max_abs_residual_GeV-2': resid},
            'max_abs_singlet_finite_amplitude_ren_GeV-1': singlet,
            'max_singlet_over_octet_finite_ratio': ratio,
            'max_abs_singlet_double_pole_GeV-1': pole}


def demanded_positive_columns():
    d = PKG / 'fixtures' / 'adapter-replay' / 'none.jsonl'
    if not d.exists():
        return None
    row = json.loads(d.read_text().splitlines()[0])
    return sorted(x['column'] for x in row['required_positive'] if x['through'] >= 1)


# ---------------------------------------------------------------- costs
LINE = re.compile(r'^qqbar (\d{8}-\d{6}) (\d+) ([0-9.]+)s (-?\d+) new samples (\d+)$')


def parse_log(name):
    out = []
    for line in (PKG / 'fixtures' / 'logs' / name).read_text().splitlines():
        m = LINE.match(line)
        if not m:
            raise ValueError(f'unparsed supervisor line in {name}: {line!r}')
        out.append({'stamp': m[1], 'epoch': int(m[2]), 'seconds': Decimal(m[3]), 'exit': int(m[4]), 'new_samples': int(m[5])})
    return out


def costs(producer, replay, replay_meta, adapter_meta):
    default = parse_log('default-step-campaign.log')
    c8192 = parse_log('qqbar-8192-campaign.log')
    restarts = [i for i, s in enumerate(c8192) if s['epoch'] == 1]
    supervisors = [c8192[a:b] for a, b in zip(restarts, restarts[1:] + [len(c8192)])]
    tot = lambda xs: sum((x['seconds'] for x in xs), Decimal(0))
    final_log = (PKG / 'fixtures' / 'logs' / 'final-epoch-39.log').read_text()
    cached = [int(m) for m in re.findall(r'shared columns, (\d+) in scalar cache', final_log)]
    groups = [int(m) for m in re.findall(r'(\d+) shared columns', final_log)]
    timing = json.loads(read(PUBLIC['madloop_timing']))
    ml = {e: {k: timing['results']['qqbar_full_ren']['points'][e][k]['median_point_seconds']
              for k in ('one_summed_call', 'sixteen_fixed_calls')} for e in EVENTS}
    warm = {}
    for p in producer['points']:
        d = p['result']['diagnostics']
        parts = {'numerator': d['numerator_seconds'], 'reduction': d['reduction_seconds'],
                 'master_transport': d['master_transport_seconds'], 'projection': d['projection_seconds']}
        warm[p['point']] = dict(parts, sum=math.fsum(parts.values()), charts=d['charts'])
    w = warm['nearby2']['sum']
    out = {
        'tier_a_default_step_campaign': {'slices': len(default), 'solver_wall_seconds': str(tot(default)),
                                         'new_samples': sum(x['new_samples'] for x in default),
                                         'exit_codes': sorted({x['exit'] for x in default}),
                                         'last_slice': {k: str(v) for k, v in default[-1].items()},
                                         'last_slice_error': [l for l in (PKG / 'fixtures' / 'logs' / 'default-step-epoch-29.log').read_text().splitlines() if l.startswith('Error:')],
                                         'columns_cached_when_8192_campaign_started': [int(m) for m in re.findall(
                                             r'shared columns, (\d+) in scalar cache', (PKG / 'fixtures' / 'logs' / 'steps8192-first-epoch-1.log').read_text())]},
        'tier_b_8192_step_campaign': {'slices': len(c8192), 'solver_wall_seconds': str(tot(c8192)),
                                      'new_samples': sum(x['new_samples'] for x in c8192),
                                      'timeouts_exit_124': sum(x['exit'] == 124 for x in c8192),
                                      'successes_exit_0': sum(x['exit'] == 0 for x in c8192),
                                      'supervisors': [{'slices': len(s), 'solver_wall_seconds': str(tot(s)),
                                                       'new_samples': sum(x['new_samples'] for x in s),
                                                       'first': s[0]['stamp'], 'last': s[-1]['stamp']} for s in supervisors]},
        'tiers_a_plus_b_total_cold': {'slices': len(default) + len(c8192),
                                      'solver_wall_seconds': str(tot(default) + tot(c8192)),
                                      'hours': float((tot(default) + tot(c8192)) / 3600)},
        'tier_c_final_incremental_epoch': {'slice_wall_seconds': str(c8192[-1]['seconds']), 'new_samples': c8192[-1]['new_samples'],
                                           'boundary_seconds': producer['boundary_seconds'],
                                           'boundary_cache_hit': producer['boundary_cache_hit'],
                                           'columns_already_in_scalar_cache': sum(cached), 'group_sizes': groups},
        'tier_d_warm_per_event': {'in_event_seconds': warm,
                                  'cache_hit_replay_whole_process_seconds': replay_meta['wall_seconds'],
                                  'cache_hit_replay_boundary_load_seconds': replay['boundary_seconds'],
                                  'cache_hit_replay_one_time_setup_seconds': {
                                      'compile_numerator_programs': replay['compiled_program_seconds'],
                                      'physical_connection': replay['physical_connection_seconds']},
                                  'cache_hit_replay_in_event_seconds': {p['point']: math.fsum(
                                      p['result']['diagnostics'][k] for k in ('numerator_seconds', 'reduction_seconds',
                                                                              'master_transport_seconds', 'projection_seconds'))
                                      for p in replay['points']},
                                  'cache_hit_replay_max_rss_MiB': round(replay_meta['max_rss_kib'] / 1024, 1),
                                  'text_table_reassembly_whole_process_seconds': adapter_meta['wall_seconds'] if adapter_meta else None},
        'madloop_median_seconds': ml,
        'slowdown_native_warm_nearby2_over_madloop': {
            e: {'sixteen_helicities': w / ml[e]['sixteen_fixed_calls'], 'one_summed_call': w / ml[e]['one_summed_call'],
                'transport_only_over_sixteen_helicities': warm['nearby2']['master_transport'] / ml[e]['sixteen_fixed_calls']}
            for e in EVENTS},
        'cold_total_over_madloop_sixteen_nearby2': float((tot(default) + tot(c8192))) / ml['nearby2']['sixteen_fixed_calls'],
        'exclusions': ['solver wall time inside the solver lock only; waits for the shared lock are excluded',
                       'timed-out slices discard in-flight work, which is counted because it was spent',
                       'one interrupted 8192-step epoch left an empty log and is not counted',
                       'single Rayon worker on a shared AMD EPYC 9754 host'],
    }
    return out


# ---------------------------------------------------------------- adapter replay
def adapter_summary(producer):
    d = PKG / 'fixtures' / 'adapter-replay'
    if not (d / 'meta.json').exists():
        return None, None
    meta = json.loads((d / 'meta.json').read_text())
    pt, nat = native_rows(producer, 'archived')
    out = {}
    for name in meta['runs']:
        rows = [json.loads(x) for x in (d / f'{name}.jsonl').read_text().splitlines() if x.strip()]
        row = rows[0]
        r = {'status': row.get('status'), 'exit': meta['runs'][name]['exit'],
             'missing_scalar_orders': row.get('missing_scalar_orders')}
        if 'bare_sum' in row:
            cells, identical, worst = 0, 0, 0.0
            for h in row['madloop']['helicities']:
                ref = nat[h['helicity']]
                for res in h['residuals']:
                    z = ref[res['scheme']][res['epsilon'] + 2]
                    a = res['computed']
                    cells += 1
                    identical += (a[0] == z['re'] and a[1] == z['im'])
                    worst = max(worst, cabs(a[0] - z['re'], a[1] - z['im']))
            r['per_helicity_cells'] = cells
            r['per_helicity_cells_bit_identical_to_producer'] = identical
            r['per_helicity_max_abs_minus_producer_GeV-2'] = worst
            diffs = []
            for s, key in (('bare', 'bare_sum'), ('ren', 'renormalized_sum')):
                for i in range(3):
                    a, b = row[key][i], nat['sum'][s][i]
                    diffs.append(cabs(a['re'] - b['re'], a['im'] - b['im']))
            r['max_abs_spin_sum_minus_producer_GeV-2'] = max(diffs)
            r['madloop_maximum_over_born'] = row['madloop']['summary']['maximum_over_born']
            r['madloop_maximum_absolute'] = row['madloop']['summary']['maximum_absolute']
            r['born_sum_minus_producer'] = abs(row['born_sum'] - nat['sum']['born'])
        out[name] = r
    return out, meta


# ---------------------------------------------------------------- build
def build(mutation='none'):
    if mutation not in MUTATIONS:
        raise ValueError(mutation)
    producer = json.loads((PKG / 'fixtures' / 'producer-output.json').read_text())
    replay = json.loads((PKG / 'fixtures' / 'warm-replay-output.json').read_text())
    replay_meta = json.loads((PKG / 'fixtures' / 'warm-replay-meta.json').read_text())
    sb = scalar_bank(mutation)
    geo = geometry()
    anchor = anchor_info(sb)
    bank_rows, masters = scalar_tables(sb)
    cmp_header, cmp_rows, cmp_stats = scalar_comparison(sb, mutation)
    obs = {e: observables(e, producer, mutation) for e in EVENTS}
    adapter, adapter_meta = adapter_summary(producer)
    cost = costs(producer, replay, replay_meta, adapter_meta)
    keys_hash = sha256(json.dumps(sb['keys'], sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    exceed = cmp_stats['exceed']
    data = {'sb': sb, 'geo': geo, 'anchor': anchor, 'cmp_stats': cmp_stats, 'obs': obs, 'cost': cost,
            'adapter': adapter, 'producer': producer, 'replay': replay, 'keys_hash': keys_hash, 'mutation': mutation}
    bank_json = {
        'schema': 'pp-tth/qqbar-native-amf-8192/scalar-bank/1',
        'channel': 'qqbar', 'masters': len(masters), 'epsilon_orders': [-2, -1, 0, 1],
        'point': anchor, 'ordered_keys_sha256': keys_hash,
        'ordered_keys_source': 'benchmarks/master-bank-keys.json["qqbar"] (identical to the keys stored in the bank identity)',
        'key_hash_rule': 'sha256 of json.dumps(key, sort_keys=True, separators=(",", ":")); the list hash uses the same rule on the ordered list',
        'precision': {'stored_working_bits': sb['bits'], 'printed_significant_digits': 90,
                      'stored_verified_digits': sb['accuracy']['verified_digits'],
                      'comparison_error': 'per-coefficient AMF comparison error stored in the bank (absolute, mt = 1 units)',
                      'note': 'values are the bank coefficients rounded to 90 significant digits; amfbank.py returns the exact binary values'},
        'provenance': {'bank_sha256': sb['raw_sha256'], 'identity_key': sb['identity_key'], 'schema': sb['schema'],
                       'boundaries': sb['boundaries'], 'endpoints': sb['endpoints'], 'evidence': sb['accuracy']['evidence'],
                       'provenance': sb['accuracy']['provenance'], 'envelope': sb['envelope']},
        'masters_data': masters,
    }
    summ = summary(data, exceed)
    files = {
        'results/scalar_bank.csv': csv_text(['column', 'lines', 'masses', 'key_sha256', 'order', 're', 'im', 'comparison_error'], bank_rows),
        'results/scalar_bank.json': json.dumps(bank_json, indent=1) + '\n',
        'results/anchor.json': json.dumps({'anchor': anchor, 'geometry': geo}, indent=1) + '\n',
        'results/scalar_comparison.csv': csv_text(cmp_header, cmp_rows),
        'results/costs.json': json.dumps(cost, indent=1) + '\n',
        'results/summary.json': json.dumps(summ, indent=1) + '\n',
    }
    for e in EVENTS:
        header, rows, born_rows, stats, pt = obs[e]
        files[f'results/observables_{e}.csv'] = csv_text(header, rows)
        files[f'results/born_{e}.csv'] = csv_text(['helicity', 'born_native_GeV-2', 'born_madloop_GeV-2', 'abs_difference'], born_rows)
    files['TABLES.md'] = tables_md(data, summ)
    data['files'] = files
    data['summary'] = summ
    return data


def summary(data, exceed):
    sb, obs, cost = data['sb'], data['obs'], data['cost']
    st = data['cmp_stats']
    ev = {}
    for e in EVENTS:
        header, rows, born_rows, stats, pt = obs[e]
        w = stats['worst']
        r = pt['result']
        ev[e] = {
            'born_sum_GeV-2': r['born'],
            'interference_bare_GeV-2 [eps^-2,eps^-1,eps^0] (re,im)': [[z['re'], z['im']] for z in r['bare_interference']],
            'interference_ren_GeV-2 [eps^-2,eps^-1,eps^0] (re,im)': [[z['re'], z['im']] for z in r['renormalized_interference']],
            'complex_cells': stats['complex_cells'], 'nontrivial_complex_cells': stats['nontrivial_complex_cells'],
            'selection_zero_cells': stats['selection_zero_cells'], 'selection_zero_max_abs': stats['selection_zero_max_abs'],
            'vs_madloop_max_abs': {'value_GeV-2': w['madloop_abs'][0], 'cell': w['madloop_abs'][1]},
            'vs_madloop_worst_over_born': {'value': w['madloop_over_born'][0], 'cell': w['madloop_over_born'][1],
                                           'abs_in_cell_GeV-2': w['madloop_over_born'][2]},
            'vs_external_master_max_abs': {'value_GeV-2': w['ext_abs'][0], 'cell': w['ext_abs'][1]},
            'vs_external_master_worst_over_born': {'value': w['ext_over_born'][0], 'cell': w['ext_over_born'][1],
                                                   'abs_in_cell_GeV-2': w['ext_over_born'][2]},
            'msbar_conversion_vs_public_reference_column_max_abs': w['conversion_vs_public_reference'][0],
            'error_budget': error_budget(pt, stats),
            'blind_directions': blind_directions(pt),
        }
    closure = max(st['closure'])
    eclos = max(st['elementary_closure'])
    return {
        'schema': 'pp-tth/qqbar-native-amf-8192/summary/1',
        'scalar_bank': {'masters': len(sb['keys']), 'orders': '-2..1', 'cells': len(sb['coeff']),
                        'missing_cells': len(st['missing']),
                        'slots_compared_with_public_oneloop': len(st['closure']),
                        'slots_beyond_public_bound': len(exceed),
                        'worst_beyond_bound': max(exceed, key=lambda x: x[2])[:4] if exceed else None,
                        'max_abs_native_minus_binary128_oneloop_at_anchor': {'value': closure[0], 'column': closure[1], 'order': closure[2]},
                        'max_abs_native_minus_quadrature_at_anchor_elementary_eps-1_to_eps1': {'value': eclos[0], 'column': eclos[1], 'order': eclos[2]},
                        'exceedances_explained_by_coordinate_shift': sum(
                            1 for x in exceed if x[4] < 1e-30 and abs(x[5] - x[2]) <= 1e-3 * x[2]),
                        'max_abs_anchor_minus_decimal_coordinate': max(abs(r['anchor_minus_decimal']) for r in data['anchor']['coordinates'])},
        'events': ev,
        'eps1_demand': {'columns_with_eps1_weight': demanded_positive_columns(),
                        'eps1_slots_not_entering_eps^-2..eps^0': None if demanded_positive_columns() is None else
                        len(sb['keys']) - len(demanded_positive_columns())},
        'geometry': data['geo'],
        'adapter_reassembly_from_text_table': data['adapter'],
        'costs_headline': {
            'tier_a_default_step_s': cost['tier_a_default_step_campaign']['solver_wall_seconds'],
            'tier_b_8192_step_s': cost['tier_b_8192_step_campaign']['solver_wall_seconds'],
            'total_cold_s': cost['tiers_a_plus_b_total_cold']['solver_wall_seconds'],
            'total_cold_h': cost['tiers_a_plus_b_total_cold']['hours'],
            'tier_c_final_epoch_slice_s': cost['tier_c_final_incremental_epoch']['slice_wall_seconds'],
            'tier_c_boundary_s': cost['tier_c_final_incremental_epoch']['boundary_seconds'],
            'tier_d_warm_nearby2_in_event_s': cost['tier_d_warm_per_event']['in_event_seconds']['nearby2']['sum'],
            'tier_d_warm_archived_in_event_s': cost['tier_d_warm_per_event']['in_event_seconds']['archived']['sum'],
            'madloop_16_helicities_nearby2_s': cost['madloop_median_seconds']['nearby2']['sixteen_fixed_calls'],
            'slowdown_vs_madloop_16_helicities_nearby2_medians': cost['slowdown_native_warm_nearby2_over_madloop']['nearby2']['sixteen_helicities'],
            'slowdown_vs_madloop_16_helicities_archived_medians': cost['slowdown_native_warm_nearby2_over_madloop']['archived']['sixteen_helicities'],
            'speed_up_claim': 'none: the native evaluation is slower than MadLoop at every tier'},
    }


def tables_md(data, summ):
    L = ['# Tables: native AMF q qbar -> t tbar H one-loop release', '',
         'Generated by `export.py` from the fixtures; `verify.py` regenerates this file byte for byte.', '']
    L += ['## Scalar bank at the binary64 anchor (12 significant digits; 90-digit values in results/scalar_bank.csv)', '',
          '| col | lines | eps^-2 | eps^-1 | eps^0 | eps^1 |', '|---:|---:|---|---|---|---|']
    sb = data['sb']
    for c, key in enumerate(sb['keys']):
        cells = []
        for k in range(-2, 2):
            v = sb['coeff'].get((c, k))
            cells.append('—' if v is None else f'{dec(v[0], 12)} {"+" if v[1] >= 0 else "−"} {dec(abs(v[1]), 12)} i')
        L.append(f'| {c} | {len(key["masses"])} | ' + ' | '.join(cells) + ' |')
    L += ['', '## Scalar slots beyond the public error column (largest spread of binary64/binary128 OneLOop and COLLIER; decimal event) and their closure at the anchor', '',
          '| col | order | native − public | public bound | native − OneLOop(binary128) at anchor | coordinate shift of OneLOop |',
          '|---:|---:|---:|---:|---:|---:|']
    for c, k, d, b, a, s in data['cmp_stats']['exceed']:
        L.append(f'| {c} | {k} | {d:.3e} | {b:.3e} | {a:.1e} | {s:.3e} |')
    for e in EVENTS:
        header, rows, born_rows, stats, pt = data['obs'][e]
        L += ['', f'## {e}: signed 2<B|M1>, GeV^-2 (native; MadLoop and external-master differences)', '',
              '| helicity | scheme | order | Born | native Re | native Im | |Δ MadLoop| | |Δ ext. master| | |Δ MadLoop|/Born |',
              '|---|---|---:|---:|---:|---:|---:|---:|---:|']
        for r in rows:
            if r[3] == 0 and r[0] != 'sum':
                continue
            L.append(f'| {r[0]} | {r[1]} | {r[2]} | {r[3]:.10e} | {r[4]:+.12e} | {r[5]:+.12e} | {r[10]} | {r[11]} | {r[12]} |')
        L.append('')
        L.append(f'The {stats["selection_zero_cells"] // 2} rows with equal incoming quark helicities (Born = 0) are exact zeros in all three sources '
                 f'(max |value| {stats["selection_zero_max_abs"]}); they are listed in results/observables_{e}.csv.')
    L += ['', '## Costs', '', '```', json.dumps(summ['costs_headline'], indent=1), '```', '']
    return '\n'.join(L)


def main():
    data = build()
    for name, text in data['files'].items():
        p = PKG / name
        p.parent.mkdir(exist_ok=True)
        p.write_text(text)
    print(f"wrote {len(data['files'])} files")


if __name__ == '__main__':
    main()
