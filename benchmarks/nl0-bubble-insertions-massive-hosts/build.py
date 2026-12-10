"""Build results.json (40 graphs on public inputs) and results-pilot.json (68 graphs on pilot inputs) of the 108
n_l^0 gluon-loop and ghost-loop bubble insertions on massive two- and three-point hosts.

Standard library only.  Inputs: fixtures/evaluations.json (this package) and the pinned public files of the
repository (PUBLIC below).  Every value is
    graph X (gluon or ghost loop) = (C_A/T_F) [ a_X(eps) x partner_metric + b_X(eps) x partner_long ]
where the partner is the light-quark-loop graph on the same host (one light flavour, full colour).
compute(variant) applies one deliberate mutation for the negative controls.

  python -B build.py            write results.json and results-pilot.json
  python -B build.py --check    rebuild in memory and compare byte for byte
"""
import copy
import gzip
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import laurent as Lr  # noqa: E402

PUBLIC = {
    'qq_split': 'benchmarks/qqbar-topline-eight-bubble/results.json',
    'gg_totals': 'benchmarks/two-loop-gg-short-light-union.json.gz',
    'event_500': 'benchmarks/two-loop-complete-mixed-gg.json',
    'event_1tev': 'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json',
}
FIXTURES = ['fixtures/evaluations.json']


def find_root():
    """the repository root: benchmarks/<this package> sits two levels below it; a staging copy elsewhere finds the
    first parent that holds the pinned public inputs"""
    for p in HERE.parents:
        if all((p / v).exists() for v in PUBLIC.values()):
            return p
    raise SystemExit('public inputs not found above ' + HERE.name)


ROOT = find_root()
EVS = ('archived500', 'authors1tev')
CHARTS = ('raw_mu2=1', 'raw_mu=mt', 'exp_mu2=1', 'exp_mu=mt')
OUT_ORDERS = (-3, -2, -1, 0)
CHK_ORDERS = (-2, -1, 0)
E2_VALUE = 'E2_v2'
B_VARIANTS = ('B_gridN400', 'B_lam0p25', 'B_lam0p5', 'B_lam07', 'B_lam2', 'B_lam4')
ACKNOWLEDGED = {
    'L2_deformation_scan': 'threshold 2e-10 was set before the scan; exceeded by one partner (gg D1057, 1 TeV, metric '
                           'part): engine B deviates from the lambda-free engine-2 value by 5.6e-11 at lambda = 0.25 and '
                           'grows linearly with lambda (9.9e-11 at 1, 1.7e-10 at 2, 3.1e-10 at 4; about 3e-11 extrapolated '
                           'to lambda = 0); reruns at N = 800 and 1200 nodes do not reduce it. It is a systematic of engine '
                           'B on this host, whose dressed corner is on shell (ptb^2 = m_t^2, no threshold), present already '
                           'at weak deformation. The released values come from engine 2 (no contour), whose two runs agree '
                           'to < 1e-12 there, and were confirmed independently by the review (review/independent-review.json) '
                           'to 9.4e-13 of the graph scale; the partner uncertainty covers the full lambda range (2 x max over '
                           'all lambda of |engine 2 - engine B|).'}
BUBBLES = {'gluon loop': 'gluon', 'ghost loop': 'ghost'}
REVIEW = ('review/independent-review.json (independent review of this package, record sha256 '
          '99f7e654e565e8c77433da570c42689dd37da94b052e2046e8fbca2de4d851a4)')
# graphs on the gg light-bubble pilot whose 1 TeV values the independent review evaluated itself (its sample)
REVIEW_SAMPLED = frozenset({'D0336', 'D0732', 'D0456', 'D1602', 'D0395', 'D0396', 'D0397', 'D0398', 'D0946', 'D0947',
                            'D0950', 'D0951'})
STATUS_OWN = 'own evaluation (engine 2, cross-checked by engine B), not reviewed'
STATUS_REVIEW = 'independently checked by review ' + REVIEW
# uncertainty floor: delta >= FLOOR x graph scale on every non-zero entry (raw mu^2 = 1, per part: max |value| over
# eps^-2..eps^0), set before the chart transport, which propagates it linearly
FLOOR = 1e-12
GG_REFERENCE = ('physical polarisation sums with the opposite beam as reference vector (p2 for the gluon of p1, '
                'p1 for the gluon of p2), as in every partner input; single-graph values depend on this choice')
ZERO_REASON = {-3: 'analytic zero: the bubble supplies one 1/eps (G(eps)) and the host at most one (UV or soft) pole',
               '4g': 'analytic zero: the four-gluon-vertex host is UV and IR finite at integer power (check Z3), so the '
                     'only pole is the bubble\'s 1/eps'}
STRUCT_NAMES = {'CF': 'CA_CF', 'mCA2': 'CA_mCA2', 'CA': 'CA_CA'}


# ------------------------------------------------------------------ small Laurent helpers ([Re, Im] pairs)
def S(d):
    return {int(k): complex(v[0], v[1]) for k, v in d.items()}


def U(d):
    return {int(k): (abs(v[2]), abs(v[3])) for k, v in d.items() if len(v) >= 4}


def zero_unc():
    return {k: (0.0, 0.0) for k in range(-4, 2)}


def mul(series, unc, coeffs, lo=-4, hi=1):
    """multiply by a real Taylor series (list of floats); propagate (dRe, dIm) with |c_k|"""
    v, u = {}, {}
    for n in range(lo, hi + 1):
        s, ur, ui = 0j, 0.0, 0.0
        for m, x in series.items():
            k = n - m
            if 0 <= k < len(coeffs):
                c = float(coeffs[k])
                s += x * c
                du = unc.get(m, (0.0, 0.0))
                ur += abs(c) * du[0]
                ui += abs(c) * du[1]
        v[n], u[n] = s, (ur, ui)
    return v, u


def add(a, ua, b, ub):
    keys = sorted(set(a) | set(b))
    return ({k: a.get(k, 0j) + b.get(k, 0j) for k in keys},
            {k: (ua.get(k, (0, 0))[0] + ub.get(k, (0, 0))[0], ua.get(k, (0, 0))[1] + ub.get(k, (0, 0))[1]) for k in keys})


def scale(a, ua, f):
    return {k: v * f for k, v in a.items()}, {k: (abs(f) * x[0], abs(f) * x[1]) for k, x in ua.items()}


def relmax(a, b, orders=CHK_ORDERS):
    big = max(abs(b[k]) for k in orders)
    return max(abs(a[k] - b[k]) / (abs(b[k]) if abs(b[k]) > 1e-12 * big else big) for k in orders)


def chart(series, unc, ch, mt):
    L = 0.0
    if ch.endswith('mu=mt'):
        L += 2 * math.log(mt ** 2)
    if ch.startswith('exp'):
        L += 2 * Lr.GAMMA_E
    if L == 0.0:
        return dict(series), dict(unc)
    return mul(series, unc, Lr.exp_taylor(L, 10))


def floored(series, unc, orders=OUT_ORDERS):
    """uncertainty floor: FLOOR x graph scale (max |value| over eps^-2..eps^0) on every non-zero Re or Im entry;
    exact zeros (value and delta both zero) stay exact"""
    sc = max(abs(series[k]) for k in CHK_ORDERS)
    u = dict(unc)
    for k in orders:
        ur, ui = u.get(k, (0.0, 0.0))
        v = series.get(k, 0j)
        u[k] = (max(ur, FLOOR * sc) if (v.real != 0 or ur != 0) else 0.0,
                max(ui, FLOOR * sc) if (v.imag != 0 or ui != 0) else 0.0)
    return u


def fmt(series, unc, orders=OUT_ORDERS):
    return {str(k): [series[k].real, series[k].imag, unc[k][0], unc[k][1]] for k in orders}


# ------------------------------------------------------------------ inputs
def load_inputs():
    fx = json.load(open(HERE / FIXTURES[0]))
    pub = {
        'qq_split': json.load(open(ROOT / PUBLIC['qq_split']))['results'],
        'gg_totals': json.load(gzip.open(ROOT / PUBLIC['gg_totals'])),
    }
    e500 = json.load(open(ROOT / PUBLIC['event_500']))
    p = [x for x in e500['points'] if x['point'] == 'archived'][0]
    e1 = json.load(open(ROOT / PUBLIC['event_1tev']))
    mt = {'archived500': p['mt_GeV'], 'authors1tev': e1['mt_GeV']}
    return fx, pub, mt


def coefficients(variant):
    coef = copy.deepcopy(Lr.COEF)
    r = list(Lr.R_EPS)
    ratio = Lr.CA_OVER_TF
    if variant == 'ghost_sign_flipped':
        coef['ghost'] = {p: [-c for c in v] for p, v in coef['ghost'].items()}
    if variant == 'gluon_coefficient_at_D4':
        coef['gluon'] = {p: [v[0]] + [Fr(0)] * (len(v) - 1) for p, v in coef['gluon'].items()}
    if variant == 'no_colour_ratio':
        ratio = Fr(1)
    return coef, r, ratio


# ------------------------------------------------------------------ partner values (full colour, raw, mu^2 = 1)
def dmax(a, b, orders=range(-3, 2)):
    return {k: (abs(a[k].real - b[k].real), abs(a[k].imag - b[k].imag)) for k in orders}


def umax(*us):
    keys = set()
    for u in us:
        keys |= set(u)
    return {k: (max(u.get(k, (0, 0))[0] for u in us), max(u.get(k, (0, 0))[1] for u in us)) for k in keys}


def utimes(u, f):
    return {k: (f * x[0], f * x[1]) for k, x in u.items()}


def partner_values(fx, pub, variant):
    """key -> ev -> {'metric': (series, unc), 'long': ..., 'source': str, 'structures': {s: fraction}}"""
    out = {}
    for key, P in fx['partners'].items():
        ch, nm = key.split(':')
        out[key] = {}
        for ev in EVS:
            E = P['events'][ev]
            # engine-2 value: the variant run (more nodes, larger t range, other eps circle), which is the better
            # converged of the two; the central run enters through the spread
            e2 = {p: S(E[E2_VALUE][p]) for p in ('metric', 'long')}
            if variant == 'engine2_perturbed':
                e2 = {p: {k: v * (1 + 1e-9) for k, v in e2[p].items()} for p in e2}
            e2v = {p: S(E['E2_central'][p]) for p in ('metric', 'long')}
            B = {p: S(E['B_central'][p]) for p in ('metric', 'long')} if 'B_central' in E else None
            # engine-B variants: grid N = 400 and every contour strength of the lambda scan
            Bvar = [{p: S(E[v][p]) for p in ('metric', 'long')} for v in B_VARIANTS if v in E] if B else []
            rec = {}
            for part in ('metric', 'long'):
                spread = [dmax(e2[part], e2v[part])]
                if B:
                    spread += [dmax(e2[part], B[part])] + [dmax(e2[part], bv[part]) for bv in Bvar]
                u_eng = utimes(umax(*spread), 2.0) if spread else None
                single = B is None
                if P['mode'] == 'R-public':
                    k = [x for x in pub['qq_split'][ev]['raw_mu2=1'] if x.split()[0] == nm][0]
                    d = pub['qq_split'][ev]['raw_mu2=1'][k]['full_colour_' + part]
                    rec[part] = (S(d), U(d))
                    src = 'public split (benchmarks/qqbar-topline-eight-bubble)'
                elif P['mode'] == 'R-pilot' and ev in fx['pilots'][key]['events']:
                    pil = fx['pilots'][key]
                    pk = key
                    if variant == 'pilot_wrong_partner' and key == 'gg:D0433':
                        pk = 'gg:D0434'
                    d = fx['pilots'][pk]['events'][ev][part]
                    v = S(d)
                    # floor: the precision the pilot's independent review supports, relative to the graph scale
                    fl = pil['supported_precision'][part] * max(abs(v[k]) for k in CHK_ORDERS)
                    u = umax(U(d), utimes(dmax(v, e2[part]), 2.0), utimes(dmax(v, B[part]), 2.0) if B else {},
                             *[utimes(dmax(v, bv[part]), 2.0) for bv in Bvar],
                             {k: (fl, fl) for k in range(-3, 2)})
                    rec[part] = (v, u)
                    src = 'pilot %s (%s)' % (pil['pilot'], pil['status'])
                else:
                    if single:
                        # no second code in this package (four-gluon host at 1 TeV): twice the engine-2 run spread;
                        # the graph-level floor FLOOR x graph scale applies on top; second evaluation: the review
                        u_eng = utimes(umax(dmax(e2[part], e2v[part])), 2.0)
                    if u_eng is None:
                        raise SystemExit('missing variant evaluation for %s %s' % (key, ev))
                    rec[part] = (dict(e2[part]), u_eng)
                    src = ('engine 2 (second evaluation: %s)' % REVIEW) if single else 'engine 2 (independent check: engine B)'
            rec['source'] = src
            rec['single_evaluation'] = (P['mode'] != 'R-public' and not (P['mode'] == 'R-pilot' and ev in fx['pilots'][key]['events'])
                                        and B is None)
            out[key][ev] = rec
    return out


def structures(P):
    """exact colour-structure fractions of the partner's full colour (None: full colour only)"""
    kind = P.get('kind')
    if kind == 'abelian':
        cs = {k: Fr(v).limit_denominator(1000) for k, v in P['colour_split_tree'].items()}
        tot = sum(cs.values())
        return {STRUCT_NAMES[k]: v / tot for k, v in cs.items()}
    if kind == '3g':
        return {'CA_CA': Fr(1)}
    return None


# ------------------------------------------------------------------ main computation
def compute(variant=None):
    fx, pub, mt = load_inputs()
    coef, r_eps, ratio = coefficients(variant)
    pv = partner_values(fx, pub, variant)
    graphs = sorted(fx['graphs'], key=lambda g: (g['mode'] == 'R-pilot', g['channel'], g['partner'], g['bubble']))
    res_pub, res_pil = {}, {}
    gmeta = {}
    values = {}           # (graph, ev) -> part -> (series, unc) raw mu^2=1 (for the checks)
    for g in graphs:
        key = '%s:%s' % (g['channel'], g['partner'])
        P = fx['partners'][key]
        X = BUBBLES[g['bubble']]
        st = structures(P)
        meta = {'id': g['id'], 'channel': g['channel'], 'bubble': g['bubble'], 'mode': g['mode'],
                'partner': g['partner'], 'partner_id': g['partner_id'], 'host_family': g['fixed_family'],
                'host': g['host'], 'n_points': g['n_points'],
                'label': 'individual %s graph: a gauge-dependent piece (Feynman gauge); not a physical quantity on its own'
                         % g['bubble'],
                'host_kind': P.get('kind'),
                'colour_structures': sorted(st) if st else 'full colour only (four-gluon-vertex host)'}
        if g['mode'] == 'R-pilot':
            pil = fx['pilots'][key]
            meta['pilot'] = pil['pilot']
            meta['review'] = pil['review']
            st_ev = {}
            for ev in EVS:
                if ev in pil['events']:
                    st_ev[ev] = pil['status']
                elif g['name'] in REVIEW_SAMPLED:
                    st_ev[ev] = STATUS_REVIEW
                elif 'B_central' in P['events'][ev]:
                    st_ev[ev] = STATUS_OWN
                else:
                    raise SystemExit('%s %s: no pilot, no review and no engine B' % (g['name'], ev))
            meta['status'] = st_ev
        gmeta[g['name']] = meta
        zeros = {-3: ZERO_REASON[-3]}
        if P.get('kind') == '4g':
            zeros[-2] = ZERO_REASON['4g']
        meta['analytic_zeros'] = {str(k): v for k, v in zeros.items()}
        zeros = sorted(zeros)
        if g['channel'] == 'gg':
            meta['gluon_polarisation_reference'] = GG_REFERENCE
        tgt = res_pil if g['mode'] == 'R-pilot' else res_pub
        for ev in EVS:
            rec = pv[key][ev]
            parts = {}
            for part in ('metric', 'long'):
                ser, unc = rec[part]
                if variant == 'metric_long_swapped':
                    ser, unc = rec['long' if part == 'metric' else 'metric']
                ser, unc = dict(ser), dict(unc)
                for k in zeros:
                    ser[k], unc[k] = 0j, (0.0, 0.0)
                c = [x * ratio for x in coef[X][part]]
                parts[part] = mul(ser, unc, c)
                parts[part] = (parts[part][0], floored(*parts[part]))
            values[(g['name'], ev)] = parts
            for chn in CHARTS:
                comp = {}
                for part in ('metric', 'long'):
                    v, u = chart(*parts[part], chn, mt[ev])
                    comp[part] = fmt(v, u)
                    if st:
                        for sname, f in sorted(st.items()):
                            vs, us = scale(v, u, float(f))
                            comp['%s_%s' % (sname, part)] = fmt(vs, us)
                tgt.setdefault(ev, {}).setdefault(chn, {})[g['name']] = comp
            meta.setdefault('partner_source', {})[ev] = rec['source']
            if rec['single_evaluation']:
                meta.setdefault('single_evaluation_events', {})[ev] = (
                    'no second code in this package at this event (engine B has no four-gluon vertex, the pilot no 1 TeV); '
                    'second evaluation: ' + REVIEW + ', which evaluated all four four-gluon partners at both events '
                    '(agreement with engine 2 <= 1e-12 of the graph scale); delta = max(2 x engine-2 run spread, '
                    'floor 1e-12 x graph scale)')
    # pairs (transverse sums)
    pairs = {}
    for g in graphs:
        pairs.setdefault((g['channel'], g['partner']), {})[BUBBLES[g['bubble']]] = g['name']
    pair_pub, pair_pil, pmeta = {}, {}, {}
    for (ch, pn), d in sorted(pairs.items()):
        name = '%s+%s' % (d['gluon'], d['ghost'])
        mode = fx['partners']['%s:%s' % (ch, pn)]['mode']
        pmeta[name] = {'gluon_loop_graph': d['gluon'], 'ghost_loop_graph': d['ghost'], 'partner': pn, 'channel': ch,
                       'mode': mode, 'label': 'gluon-loop + ghost-loop pair on one host: the transverse sum (C_A/T_F) '
                                              'r(eps) x partner; still a gauge-dependent piece, not a channel total'}
        tgt = pair_pil if mode == 'R-pilot' else pair_pub
        for ev in EVS:
            A, B = values[(d['gluon'], ev)], values[(d['ghost'], ev)]
            for chn in CHARTS:
                comp = {}
                tot = None
                for part in ('metric', 'long'):
                    s_, u_ = add(*A[part], *B[part])
                    v, u = chart(s_, u_, chn, mt[ev])
                    comp['pair_' + part] = fmt(v, u)
                    tot = (v, u) if tot is None else add(*tot, v, u)
                comp['pair_total'] = fmt(*tot)
                tgt.setdefault(ev, {}).setdefault(chn, {})[name] = comp
    checks = run_checks(fx, pub, mt, pv, values, pairs, r_eps, ratio, coef, variant)
    common = {
        'quantity': '2 sum_{spins,colours} B^* M_G (signed Re, Im), unaveraged, GeV^-2, bare (no counterterm), HV scheme, '
                    'Feynman gauge, g_s = |y_t| = 1; 16 (gg) or 16 (q qbar) helicity configurations; explicit SU(3)',
        'format': 'results[event][chart][graph][component][order] = [Re, Im, delta_Re, delta_Im], orders eps^-3..eps^0',
        'components': 'metric, long (full colour); <structure>_metric, <structure>_long with structure CA_CF (C_A C_F T_F '
                      'part), CA_mCA2 (-C_A^2/2 T_F part), CA_CA (three-gluon hosts: one C_A^2 structure); none for '
                      'four-gluon-vertex hosts (full colour only)',
        'charts': {'raw_mu2=1': 'raw measure (mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop, mu^2 = 1 GeV^2',
                   'raw_mu=mt': 'raw, mu = m_t', 'exp_mu2=1': 'raw x exp(2 gamma_E eps)', 'exp_mu=mt': 'exp, mu = m_t'},
        'events': {'archived500': 'benchmarks/two-loop-complete-mixed-gg.json point "archived", m_t = 173.3 GeV, '
                                  'm_H = 125 GeV', 'authors1tev': 'benchmarks/qqbar-bridge-partners/fixtures/'
                                                                  'authors1tev-point.json, m_t = 175 GeV, m_H = 125 GeV'},
        'relation': 'X = (C_A/T_F)[a_X x partner_metric + b_X x partner_long]; gluon: a = -(19-12eps)/(16(1-eps)), '
                    'b = -(11-7eps)/(8(1-eps)); ghost: a = -1/(16(1-eps)), b = 1/8; pair: a = b = r(eps) = '
                    '-(5-3eps)/(4(1-eps))',
        'no_totals': 'no sum over graphs other than the gluon-loop + ghost-loop pair of one host is formed; no '
                     'combination with other classes may be read as a cancellation',
        'gg_polarisation_reference': GG_REFERENCE,
        'analytic_zeros': 'printed as exact zeros with zero uncertainty; the reason is in graphs[...].analytic_zeros and the '
                          'measured noise of the inputs in checks Z1 and Z3',
        'uncertainty_floor': 'every non-zero entry has delta >= 1e-12 x graph scale (raw mu^2 = 1, per part: max |value| '
                             'over eps^-2..eps^0), propagated linearly into the other charts and into the pairs',
    }
    out_pub = dict(common, schema='nl0-bubble-insertions/results/1',
                   scope='40 graphs whose light-quark partners rest on public inputs: 12 q qbar (public metric/'
                         'longitudinal split) and 28 gg (top self-energy hosts; partner split from two code-disjoint '
                         'evaluations, checked against the public partner totals)',
                   graphs={k: v for k, v in gmeta.items() if v['mode'] != 'R-pilot'},
                   pairs={k: v for k, v in pmeta.items() if v['mode'] != 'R-pilot'},
                   results=res_pub, pair_results=pair_pub, checks=checks)
    out_pil = dict(common, schema='nl0-bubble-insertions/results-pilot/1',
                   scope='68 graphs whose light-quark partners come from two reviewed pilot computations (release '
                         'after fixes in both reviews): 52 from the gg light-bubble three-point pilot (reviewed at 500 GeV '
                         'only; that pilot has no 1 TeV, so there the partner is this package\'s own evaluation, status '
                         'per event in graphs[...].status) and 16 from the three-gluon top-side pilot (reviewed at both '
                         'events); partner uncertainties floored at the independently supported precision of the reviews',
                   graphs={k: v for k, v in gmeta.items() if v['mode'] == 'R-pilot'},
                   pairs={k: v for k, v in pmeta.items() if v['mode'] == 'R-pilot'},
                   results=res_pil, pair_results=pair_pil)
    return out_pub, out_pil


# ------------------------------------------------------------------ checks
def check(name, desc, measured, threshold, n, extra=None):
    d = {'name': name, 'description': desc, 'measured': measured, 'threshold': threshold, 'n_compared': n,
         'pass': bool(n > 0 and measured <= threshold)}
    if not d['pass'] and name in ACKNOWLEDGED:
        d['acknowledged_failure'] = ACKNOWLEDGED[name]
    if extra:
        d.update(extra)
    return d


def run_checks(fx, pub, mt, pv, values, pairs, r_eps, ratio, coef, variant):
    C = []
    G = fx['graphs']
    # counts
    modes = {}
    for g in G:
        modes[g['mode']] = modes.get(g['mode'], 0) + 1
    okpairs = all(sorted(d) == ['ghost', 'gluon'] for d in pairs.values())
    famok = all(fx['partners']['%s:%s' % (g['channel'], g['partner'])]['family'] == g['fixed_family'] for g in G)
    bad = (len(G) != 108) + (modes != {'R-pilot': 68, 'S+L': 28, 'R-public': 12}) + (not okpairs) + (not famok) + \
        (len(pairs) != 54)
    C.append(check('K_counts', '108 graphs = 12 R-public + 28 S+L + 68 R-pilot; 54 hosts with one gluon-loop and one '
                   'ghost-loop graph each; every graph on its partner\'s host family', float(bad), 0.0, len(G)))
    # host legs (engine 2 reader vs study host strings)
    hb = [not fx['partners'][k]['events'][ev]['E2_host_check'] for k in fx['partners'] for ev in EVS]
    hb += [not v['host_check'] for ev in EVS for v in fx['direct_pair_evaluation'][ev].values()]
    C.append(check('H_host_legs', 'engine-2 route reader: loop propagators equal the study host strings', float(sum(hb)),
                   0.0, len(hb)))
    # direct pair evaluation vs relation (public split, both events)
    worst, n, r1d = 0.0, 0, {}
    for ev in EVS:
        dp = fx['direct_pair_evaluation'][ev]
        for gl, gh, part_nm in (('D178', 'D077', 'D144'), ('D182', 'D081', 'D151')):
            if gl not in dp:
                continue
            for X, nm in (('gluon', gl), ('ghost', gh)):
                for part in ('metric', 'long'):
                    direct = S(dp[nm][part])
                    built = values[(nm, ev)][part][0]
                    d_ = relmax(built, direct)
                    worst = max(worst, d_)
                    kk_ = '%s+%s %s' % (gl, gh, ev)
                    e_ = r1d.setdefault(kk_, {})
                    e_['graphs_vs_package'] = max(e_.get('graphs_vs_package', 0.0), d_)
                    n += len(CHK_ORDERS)
            k = [x for x in pub['qq_split'][ev]['raw_mu2=1'] if x.split()[0] == part_nm][0]
            tot = S(pub['qq_split'][ev]['raw_mu2=1'][k]['full_colour_total'])
            pred, _ = mul(tot, {}, [float(x * Lr.CA_OVER_TF) for x in Lr.R_EPS])
            s = {kk: sum(S(dp[m][p])[kk] for m in (gl, gh) for p in ('metric', 'long')) for kk in range(-3, 2)}
            d_ = relmax(s, pred)
            worst = max(worst, d_)
            r1d['%s+%s %s' % (gl, gh, ev)]['sum_vs_relation_on_public_total_of_%s' % part_nm] = d_
            n += len(CHK_ORDERS)
    C.append(check('R1_direct_pair', 'gluon-loop and ghost-loop graphs evaluated directly from their own routes '
                   '(D178/D077 on the top self-energy host, D182/D081 on the q qbar spanning-vertex host; bubble tensors '
                   'from the Feynman rules, route weights AutG(2) and the ghost-loop sign) vs this package\'s values; '
                   'and their sum vs (C_A/T_F) r(eps) x the public partner total', worst, 1e-11, n, {'by_pair': r1d}))
    # pair transversality: gluon + ghost = ratio r x partner (independent recomputation)
    worst, n = 0.0, 0
    for (ch, pn), d in pairs.items():
        for ev in EVS:
            for part in ('metric', 'long'):
                s_ = add(*values[(d['gluon'], ev)][part], *values[(d['ghost'], ev)][part])[0]
                ser = pv['%s:%s' % (ch, pn)][ev][part][0]
                pred, _ = mul(ser, {}, [float(x * Lr.CA_OVER_TF) for x in Lr.R_EPS])
                worst = max(worst, relmax(s_, pred))
                n += 3
    C.append(check('R2_pair_transverse', 'gluon + ghost graph = (C_A/T_F) r(eps) x partner, metric and longitudinal '
                   'separately, every pair and event (r recomputed from -(3D-2)/(4(D-2)))', worst, 1e-13, n))
    # public split vs engine 2
    worst, n = 0.0, 0
    for key, P in fx['partners'].items():
        if P['mode'] != 'R-public':
            continue
        for ev in EVS:
            for part in ('metric', 'long'):
                e2 = S(P['events'][ev][E2_VALUE][part])
                if variant == 'engine2_perturbed':
                    e2 = {k: v * (1 + 1e-9) for k, v in e2.items()}
                worst = max(worst, relmax(e2, pv[key][ev][part][0]))
                n += 3
    C.append(check('P1_public_split_vs_engine2', 'R-public partners: public metric/longitudinal split vs engine 2',
                   worst, 1e-12, n))
    # S+L public totals (2Re, 500 GeV, raw, mu = m_t) vs partner metric + long
    worst, worstB, n = 0.0, 0.0, 0
    tot_by = {v['name']: v for p in ('short', 'factorized') for v in pub['gg_totals'][p].values()}
    for key, P in fx['partners'].items():
        if P['mode'] != 'S+L':
            continue
        ch, nm = key.split(':')
        ref = {k - 4: float(x) for k, x in enumerate(tot_by[nm]['raw'])}
        for lab, src in (('val', None), ('B', 'B_central')):
            if src:
                pm = {p: S(P['events']['archived500'][src][p]) for p in ('metric', 'long')}
            else:
                pm = {p: pv[key]['archived500'][p][0] for p in ('metric', 'long')}
            s_ = add(pm['metric'], {}, pm['long'], {})[0]
            v, _ = chart(s_, {}, 'raw_mu=mt', mt['archived500'])
            rr = relmax({k: complex(v[k].real, 0) for k in CHK_ORDERS}, {k: complex(ref[k], 0) for k in CHK_ORDERS})
            if lab == 'val':
                worst = max(worst, rr)
            else:
                worstB = max(worstB, rr)
            n += 3
    C.append(check('P2_public_totals_SL', 'S+L partners at 500 GeV: 2Re(metric + long), raw, mu = m_t, vs the public '
                   'totals (benchmarks/two-loop-gg-short-light-union.json.gz); measured = package values, '
                   'engine B alone in "engine_B"', worst, 1e-11, n, {'engine_B': worstB}))
    # engines per fixed family
    fam = {}
    for key, P in fx['partners'].items():
        for ev in EVS:
            E = P['events'][ev]
            e2 = {p: S(E[E2_VALUE][p]) for p in ('metric', 'long')}
            if variant == 'engine2_perturbed':
                e2 = {p: {k: v * (1 + 1e-9) for k, v in e2[p].items()} for p in e2}
            others = []
            if 'B_central' in E:
                others.append(('engine B', {p: S(E['B_central'][p]) for p in ('metric', 'long')}))
            if P['mode'] == 'R-public':
                others.append(('public split', {p: pv[key][ev][p][0] for p in ('metric', 'long')}))
            if 'SE2F1' in E:
                others.append(('closed-form 2F1', {p: S(E['SE2F1'][p]) for p in ('metric', 'long')}))
            if P['mode'] == 'R-pilot' and ev in fx['pilots'][key]['events']:
                others.append(('pilot', {p: pv[key][ev][p][0] for p in ('metric', 'long')}))
            for lab, o in others:
                for part in ('metric', 'long'):
                    rr = relmax(e2[part], o[part])
                    f = fam.setdefault(P['family'], {})
                    kk = '%s/%s' % (lab, part)
                    if rr >= f.get(kk, (-1,))[0]:
                        f[kk] = (rr, key, ev)
    worst = 0.0
    per_family = {}
    for f, d in sorted(fam.items()):
        per_family[f] = {k: {'worst_rel_eps-2..0': v[0], 'at': '%s %s' % (v[1], v[2])} for k, v in sorted(d.items())}
        for k, v in d.items():
            if not k.startswith('closed-form'):
                worst = max(worst, v[0])
    C.append(check('I1_independent_per_family', 'per fixed-label host family: engine 2 (analytic t-integral, no contour) '
                   'vs every other evaluation of the same partners (engine B, public split, pilots; closed-form 2F1 for '
                   'the self energies); no accuracy carried between families', worst, 2e-10,
                   sum(len(d) for d in fam.values()), {'per_family': per_family, 'n_families': len(fam)}))
    # internal spreads
    wE2, wB, wE2ev = 0.0, 0.0, {}
    for key, P in fx['partners'].items():
        for ev in EVS:
            E = P['events'][ev]
            for part in ('metric', 'long'):
                d_ = relmax(S(E['E2_central'][part]), S(E[E2_VALUE][part]))
                wE2 = max(wE2, d_)
                wE2ev[ev] = max(wE2ev.get(ev, 0.0), d_)
                if 'B_central' in E:
                    for v in ('gridN400', 'lam07'):
                        wB = max(wB, relmax(S(E['B_' + v][part]), S(E['B_central'][part])))
    C.append(check('S1_internal_spreads', 'engine 2: central run (N=24) vs the variant run used as the value (more '
                   'nodes, larger t range, other eps circle), i.e. a bound on the error of the poorer run; per event in '
                   '"engine2_by_event"; engine B (grid, contour scale) in "engine_B"', wE2, 1e-10,
                   sum(len(P['events']) * 2 for P in fx['partners'].values()), {'engine_B': wB, 'engine2_by_event': wE2ev}))
    # deformation-strength scan (engine B, massive hosts): every lambda vs the contour-free engine-2 value
    LAMV = (('0.25', 'B_lam0p25'), ('0.5', 'B_lam0p5'), ('0.7', 'B_lam07'), ('1', 'B_central'), ('2', 'B_lam2'),
            ('4', 'B_lam4'))
    by, imf, nl, wl, nfu = {}, {}, 0, 0.0, {}
    for key, P in fx['partners'].items():
        for ev in EVS:
            E = P['events'][ev]
            if 'B_lam2' not in E:
                continue
            for part in ('metric', 'long'):
                ref = S(E[E2_VALUE][part])
                for fld in [x for x in E if x.startswith('B_N')]:
                    nfu.setdefault('%s %s' % (key, ev), {})['%s/%s' % (part, fld[2:])] = relmax(S(E[fld][part]), ref)
                for lv, fld in LAMV:
                    d_ = relmax(S(E[fld][part]), ref)
                    b_ = by.setdefault(ev, {}).setdefault(lv, {'worst_rel_eps-2..0': 0.0, 'at': ''})
                    if d_ > b_['worst_rel_eps-2..0']:
                        b_.update({'worst_rel_eps-2..0': d_, 'at': '%s %s' % (key, part)})
                    wl = max(wl, d_)
                nl += 1
            for k_, v_ in E['B_lambda_scan_imF_over_absF'].items():
                lv = k_.split('/lam')[1]
                imf[lv] = max(imf.get(lv, -1.0), v_)
            imf['0.7'] = imf['1'] = max(imf.get('1', -1.0), E['B_worst_imF_over_absF'])
    C.append(check('L2_deformation_scan', 'engine B contour-deformation strength lambda in {0.25, 0.5, 0.7, 1, 2, 4} '
                   '(N = 500) vs the contour-free engine-2 value, per event and lambda in "by_event"; worst Im F/|F| '
                   'on the contour per lambda in "worst_imF_over_absF" (must be <= 0 up to round-off)', wl, 2e-10, nl,
                   {'by_event': by, 'worst_imF_over_absF': imf, 'node_follow_up': nfu}))
    # poles
    w3, n3 = 0.0, 0
    for key in pv:
        for ev in EVS:
            for part in ('metric', 'long'):
                v, u = pv[key][ev][part]
                big = max(abs(v[k]) for k in CHK_ORDERS)
                w3 = max(w3, abs(v[-3]) / big)
                n3 += 1
    C.append(check('Z1_eps_minus3', 'eps^-3 of every partner (hence of every graph) vanishes: |eps^-3| / max|eps^-2..0|',
                   w3, 1e-12, n3))
    w2, wi, n2 = 0.0, 0.0, 0
    c4 = -4.0 / 3.0
    for key, P in fx['partners'].items():
        for ev in EVS:
            E = P['events'][ev]
            if 'E2_int' not in E:
                continue
            for part in ('metric', 'long'):
                I = S(E['E2_int'][part])
                v = pv[key][ev][part][0]
                big = max(abs(v[k]) for k in CHK_ORDERS)
                pred = 0.5 * c4 * I[-1]
                w2 = max(w2, abs(v[-2] - pred) / (abs(pred) if abs(pred) > 1e-12 * big else big))
                wi = max(wi, abs(I[-2]) / max(abs(I[k]) for k in (-1, 0)))
                n2 += 1
    C.append(check('Z2_leading_pole', 'eps^-2 of every partner = (1/2) c(4) x eps^-1 of the same graph with the dressed '
                   'line at integer power (one-loop graph, engine 2): the dressed power 1+eps halves the residue of the '
                   'single host pole; the integer-power graph has no eps^-2 ("integer_eps-2")', w2, 1e-10, n2,
                   {'integer_eps-2': wi}))
    w4, w4i, n4 = 0.0, 0.0, 0
    for key, P in fx['partners'].items():
        if P.get('kind') != '4g':
            continue
        for ev in EVS:
            for part in ('metric', 'long'):
                v = pv[key][ev][part][0]
                w4 = max(w4, abs(v[-2]) / max(abs(v[k]) for k in (-1, 0)))
                if 'E2_int' in P['events'][ev]:
                    I = S(P['events'][ev]['E2_int'][part])
                    w4i = max(w4i, abs(I[-1]) / abs(I[0]))
                n4 += 1
    C.append(check('Z3_four_gluon_zero', 'four-gluon-vertex hosts: eps^-2 of the partner vanishes (|eps^-2|/max|eps^-1, '
                   'eps^0|); the integer-power host has no pole ("integer_eps-1")', max(w4, w4i), 1e-12, n4,
                   {'partner_eps-2': w4, 'integer_eps-1': w4i}))
    # integer-power library controls per family
    ip = fx['integer_power_controls']
    wl, wimf, nl = 0.0, 0.0, 0
    perfam = {}
    for ev in EVS:
        for f, rec in ip[ev].items():
            a = rec['agreement']
            m = max(max(v['B_vs_lib'], v['E2_vs_lib']) for v in a.values())
            perfam.setdefault(f, {})[ev] = m
            wl = max(wl, m)
            wimf = max(wimf, rec['engineB_worst_imF_over_absF'])
            nl += 3
    C.append(check('L1_integer_power_library', 'per family: scalar host integral with the dressed line at power 1, engine B '
                   '(contour) and engine 2 (no contour) vs oneloopmaster B0/C0 (raw = r_Gamma x OneLOop), eps^-2..eps^0; '
                   'invariants by momentum identity', wl, 1e-11, nl,
                   {'per_family': perfam, 'engine_B_worst_ImF_over_absF': wimf}))
    # charts against the public charts of the R-public partners
    wc, nc = 0.0, 0
    for key, P in fx['partners'].items():
        if P['mode'] != 'R-public':
            continue
        nm = key.split(':')[1]
        for ev in EVS:
            k = [x for x in pub['qq_split'][ev]['raw_mu2=1'] if x.split()[0] == nm][0]
            raw = S(pub['qq_split'][ev]['raw_mu2=1'][k]['full_colour_total'])
            for chn in CHARTS[1:]:
                v, _ = chart(raw, {}, chn, mt[ev])
                if variant == 'exp_gamma_sign' and chn.startswith('exp'):
                    v, _ = chart(raw, {}, chn.replace('exp', 'raw'), mt[ev])
                    v, _ = mul(v, {}, Lr.exp_taylor(-2 * Lr.GAMMA_E, 10))
                ref = S(pub['qq_split'][ev][chn][k]['full_colour_total'])
                wc = max(wc, relmax(v, ref))
                nc += 3
    C.append(check('C1_charts', 'scale and measure transport (mu^2)^(2eps), exp(2 gamma_E eps) reproduces the public '
                   'charts of the R-public partners', wc, 1e-12, nc))
    return C


# ------------------------------------------------------------------ write
def dumps(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + '\n'


def main():
    a, b = compute()
    if '--check' in sys.argv:
        ok = (open(HERE / 'results.json').read() == dumps(a)) and (open(HERE / 'results-pilot.json').read() == dumps(b))
        print('rebuild identical' if ok else 'REBUILD DIFFERS')
        sys.exit(0 if ok else 1)
    open(HERE / 'results.json', 'w').write(dumps(a))
    open(HERE / 'results-pilot.json', 'w').write(dumps(b))
    for c in a['checks']:
        print('%-28s %s measured %.2e threshold %.0e n=%d' % (c['name'], 'PASS' if c['pass'] else 'FAIL', c['measured'],
                                                              c['threshold'], c['n_compared']))


if __name__ == '__main__':
    main()
