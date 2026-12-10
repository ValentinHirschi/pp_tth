#!/usr/bin/env python3
"""Verifier for benchmarks/qqbar-topside-three-gluon-six (standard library only, Python >= 3.9).

    python3 -B verify.py                 # manifest, census, zeros, transports, independent agreement per class,
                                         # Ward identity against the closed form, gg reference dependence,
                                         # triangle eps^-2 poles, negative controls; rebuilds results.json in memory
                                         # and requires it to be byte-identical to the shipped file
    python3 -B verify.py --json OUT      # also write the report as JSON
    python3 -B verify.py --write         # (maintainer) rewrite results.json from the fixtures
    python3 -B verify.py --replay        # needs numpy + mpmath: rerun six production jobs with src/ and compare

Every number is value = 2 sum_{spins,colours} B^* M_graph per light flavour, unaveraged, GeV^-2, stored as
[2Re, 2Im]; bare, HV, Feynman gauge; gg twins in the opposite-beam polarisation reference (q1, q2) = (p2, p1).
"""
import cmath, hashlib, json, math, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
FIX = os.path.join(HERE, 'fixtures')
ORD = ['-3', '-2', '-1', '0', '1']
CHARTS = ['raw_mu2=1', 'raw_mu=mt', 'exp_mu2=1', 'exp_mu=mt']
EVENTS = ['archived500', 'authors1tev']
EULER = 0.57721566490153286061
QQ = ['D040', 'D041', 'D043', 'D044', 'D046', 'D047']
GG = {'D040': 'D0140', 'D041': 'D0141', 'D043': 'D0143', 'D044': 'D0144', 'D046': 'D0146', 'D047': 'D0147'}
SEQ = {'D040': 'dHu', 'D041': 'uHd', 'D043': 'Hud', 'D044': 'Hdu', 'D046': 'duH', 'D047': 'udH'}
IDS = {'D040': 'abee8f5975eabd9c2559adc3b37a0e43', 'D041': '56a279035d7a6d6e2c4db4e560260ee5',
       'D043': 'e92aad2763f290924a031643da01c2d1', 'D044': 'd9e56c9498318744e164080416c66aab',
       'D046': '501b542387e9d0cad60c2c4ffb8dcea1', 'D047': 'e5633b11ca34b68c1b264982accc7393',
       'D0140': '1068e6cf867611fa187b103aa0ec7909', 'D0141': 'ec79cb24f749d692fcdeb122a6cf3c69',
       'D0143': 'bf154f4859189c8007a731af83d1a51f', 'D0144': '8c964f741f4652786b4d062bd4ed12ff',
       'D0146': 'c90e690592c8378833d3111af91ea157', 'D0147': '2b7be0dc6415dfc0eed4938fcd4eb537'}
BOXES = ('D040', 'D041')
REFERENCE = '(q1, q2) = (p2, p1): opposite-beam reference, eps_i.p1 = eps_i.p2 = 0'
# Ward groups: fixed relative order of H and the undressed gluon, dressed end at the three insertion points;
# colour weight s_g of the dressed value (sign of f^{abc} T^b T^c, b dressed before c undressed); the outermost
# insertion is the one whose loop top propagator cancels.
WARD = {'A': dict(members=(('D040', 1), ('D044', 1), ('D043', -1)), outermost='D043'),
        'B': dict(members=(('D041', -1), ('D047', -1), ('D046', 1)), outermost='D046')}
KAPPA = {'qq': 1.5j, 'gg': 0.75j}      # qq: (i/2) C_A T_F x Born colour sum 2; gg: (i/2) C_A T_F
# Independently supported precision (relative to graph scale, through eps^1, all four charts); see README section 1.
PRECISION = {('triangle', 'metric', 'archived500'): 2e-8, ('triangle', 'metric', 'authors1tev'): 2e-8,
             ('triangle', 'long', 'archived500'): 2e-8, ('triangle', 'long', 'authors1tev'): 2e-8,
             ('box', 'metric', 'archived500'): 1e-8, ('box', 'metric', 'authors1tev'): 1e-8,
             ('box', 'long', 'archived500'): 7e-9, ('box', 'long', 'authors1tev'): 7e-8}
ZERO_FLOOR = 1e-15          # analytic zeros: |numerical residual| <= ZERO_FLOOR x graph scale
ZERO_REASON = {
    '-3': 'analytic zero: the deepest pole is the bubble 1/eps times the one-loop 1/eps; no eps^-3 (producer check C3a)',
    '-2': 'analytic zero for the boxes: the one-loop box is UV and IR finite, so the bubble 1/eps is the only pole '
          '(producer check C3b/C3d); the numerical residual is at the noise floor (~1e-18 of graph scale)'}
INPUTS = ['benchmarks/qqbar-topline-eight-bubble/dirac.py', 'benchmarks/qqbar-topline-eight-bubble/common.py',
          'benchmarks/qqbar-topline-eight-bubble/integ.py', 'benchmarks/qqbar-topline-eight-bubble/results.json',
          'benchmarks/gg-factorized-top-current/kin.py', 'benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz',
          'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz',
          'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz',
          'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json',
          'benchmarks/qqbar-bridge-top-current/results.json', 'reduction/fixtures/point-table-campaign.json']

REPORT = {'checks': [], 'negative_controls': []}
FAILED = []


def sha(p):
    with open(p, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def load(name):
    with open(os.path.join(FIX, name)) as f:
        return json.load(f)


def check(name, ok, **info):
    REPORT['checks'].append(dict(check=name, ok=bool(ok), **info))
    print('%-4s %s %s' % ('ok' if ok else 'FAIL', name, ' '.join('%s=%s' % (k, fmt(v)) for k, v in info.items())))
    if not ok:
        FAILED.append(name)


def control(name, reason, failed_as_intended, **info):
    REPORT['negative_controls'].append(dict(control=name, reason=reason, failed_as_intended=bool(failed_as_intended), **info))
    print('%-4s control %s: %s %s' % ('ok' if failed_as_intended else 'FAIL', name, reason,
                                      ' '.join('%s=%s' % (k, fmt(v)) for k, v in info.items())))
    if not failed_as_intended:
        FAILED.append('control ' + name)


def fmt(v):
    return '%.3g' % v if isinstance(v, float) else str(v)


def cz(p):
    return complex(p[0], p[1])


def ell(chart, mt):
    return {'raw_mu2=1': 0.0, 'raw_mu=mt': 2 * math.log(mt * mt), 'exp_mu2=1': 2 * EULER,
            'exp_mu=mt': 2 * math.log(mt * mt) + 2 * EULER}[chart]


def transport(series, L):
    """multiply a Laurent series {order: complex} (eps^-3..eps^1) by exp(L eps), truncated at eps^1."""
    out = {}
    for k in range(-3, 2):
        out[str(k)] = sum(series[str(j)] * L ** (k - j) / math.factorial(k - j) for j in range(-3, k + 1))
    return out


def scale_of(part):
    return max(abs(x) for o in ORD for x in part[o][:2])


def kind(g):
    return 'box' if g in BOXES else 'triangle'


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


# ---------------------------------------------------------------- the checks
def main(argv):
    write = '--write' in argv
    jpath = argv[argv.index('--json') + 1] if '--json' in argv else None
    prov = json.load(open(os.path.join(HERE, 'provenance.json')))
    # 1. manifest and pinned inputs
    bad = [f for f, h in prov['files'].items() if not os.path.exists(os.path.join(HERE, f)) or (f != 'results.json' or not write) and sha(os.path.join(HERE, f)) != h]
    check('manifest: SHA-256 of every package file', not bad, files=len(prov['files']), mismatched=','.join(bad) or 'none')
    badi = [f for f, h in prov['inputs'].items() if not os.path.exists(os.path.join(REPO, f)) or sha(os.path.join(REPO, f)) != h]
    check('pinned public inputs unchanged', not badi and sorted(prov['inputs']) == sorted(INPUTS), inputs=len(prov['inputs']),
          mismatched=','.join(badi) or 'none')
    check('src/dirac.py is the pinned public dirac.py', sha(os.path.join(HERE, 'src', 'dirac.py')) ==
          prov['inputs']['benchmarks/qqbar-topline-eight-bubble/dirac.py'])
    PV = load('producer-values.json')
    IV = load('independent-values.json')
    EV = load('events.json')['events']
    RD = load('gg-reference-dependence.json')
    V = PV['values']
    # 2. census
    ok = all(V[c][e][ch][g]['id'] == IDS[g] for c in ('qq', 'gg') for e in EVENTS for ch in CHARTS
             for g in (QQ if c == 'qq' else [GG[x] for x in QQ])) and \
        sorted(V['qq']['archived500']['raw_mu2=1']) == sorted(QQ) and \
        sorted(V['gg']['archived500']['raw_mu2=1']) == sorted(GG.values()) and \
        all(PV['census']['qq_one_flavour'][g] == IDS[g] for g in QQ) and \
        all(PV['census']['gg_twins'][GG[g]] == dict(qq_route=g, id=IDS[GG[g]]) for g in QQ)
    check('census: 12 graphs with their stable ids in every closure, event and chart', ok, graphs=12)
    # 3. events: on-shell and momentum conservation
    worst = 0.0
    for e, ev in EV.items():
        P = ev['momenta_GeV']
        md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        cons = [P[0][i] + P[1][i] - P[2][i] - P[3][i] - P[4][i] for i in range(4)]
        Q = [P[0][i] + P[1][i] for i in range(4)]
        worst = max(worst, max(abs(x) for x in cons) / P[0][0], abs(md(P[2], P[2]) - ev['mt_GeV'] ** 2) / ev['mt_GeV'] ** 2,
                    abs(md(P[3], P[3]) - ev['mt_GeV'] ** 2) / ev['mt_GeV'] ** 2, abs(md(P[4], P[4]) - ev['mh_GeV'] ** 2) / ev['mh_GeV'] ** 2,
                    abs(md(P[0], P[0])) / P[0][0] ** 2, abs(md(P[1], P[1])) / P[1][0] ** 2, abs(md(Q, Q) - ev['s_GeV2']) / ev['s_GeV2'])
    check('events: momentum conservation, on-shell t, tbar, H, massless beams, s', worst <= 1e-12, worst_rel=worst)
    # 4. zeros, part additivity, transports
    zmax = 0.0; addmax = 0.0; trmax = 0.0; trmax_ind = 0.0
    for c in ('qq', 'gg'):
        for e in EVENTS:
            mt = EV[e]['mt_GeV']
            for g in V[c][e]['raw_mu2=1']:
                base = g if c == 'qq' else [k for k, v in GG.items() if v == g][0]
                for ch in CHARTS:
                    G = V[c][e][ch][g]
                    for part in ('metric', 'long', 'total'):
                        sc = scale_of(V[c][e]['raw_mu2=1'][g][part])
                        zorders = ['-3'] + (['-2'] if base in BOXES else [])
                        for o in zorders:
                            zmax = max(zmax, max(abs(x) for x in G[part][o][:2]) / sc)
                    sc = scale_of(G['total'])
                    for o in ORD:
                        for i in range(2):
                            addmax = max(addmax, abs(G['metric'][o][i] + G['long'][o][i] - G['total'][o][i]) / sc)
                    if ch == 'raw_mu2=1':
                        continue
                    for part in ('metric', 'long', 'total'):
                        raw = {o: cz(V[c][e]['raw_mu2=1'][g][part][o]) for o in ORD}
                        tr = transport(raw, ell(ch, mt))
                        sc = scale_of(G[part])
                        trmax = max(trmax, max(abs(tr[o] - cz(G[part][o])) for o in ORD[1:]) / sc)
                    for part in ('metric', 'long'):
                        F = IV['frozen'][c][e]
                        raw = {o: cz(F['raw_mu2=1'][g][part][o]) for o in ORD}
                        tr = transport(raw, ell(ch, mt))
                        sc = scale_of(F[ch][g][part])
                        trmax_ind = max(trmax_ind, max(abs(tr[o] - cz(F[ch][g][part][o])) for o in ORD[1:]) / sc)
    check('analytic zeros: eps^-3 of every graph and part, eps^-2 of the boxes, below the noise floor', zmax <= ZERO_FLOOR,
          worst_rel_to_graph_scale=zmax, floor=ZERO_FLOOR)
    check('parts: metric + long = total', addmax <= 1e-14, worst_rel=addmax)
    check('transport raw mu^2=1 -> raw mu=mt, exp mu^2=1, exp mu=mt (producer values; multiply by exp(L eps))', trmax <= 1e-11,
          worst_rel_to_graph_scale=trmax)
    check('transport of the independent values with the same rule (the review\'s own chart values)', trmax_ind <= 1e-11,
          worst_rel_to_graph_scale=trmax_ind)
    # 5. independent agreement per class
    sel = select_box_metric_1tev(IV)
    agree = {}
    for c in ('qq', 'gg'):
        for e in EVENTS:
            mt = EV[e]['mt_GeV']
            for q in QQ:
                g = q if c == 'qq' else GG[q]
                for part in ('metric', 'long'):
                    key = (kind(q), part, e)
                    for ch in CHARTS:
                        p = V[c][e][ch][g][part]
                        ind, src = independent(IV, sel, c, e, ch, g, q, part, mt)
                        orders = ['-1', '0', '1'] if q in BOXES else ['-2', '-1', '0', '1']
                        d = max(abs(ind[o] - cz(p[o])) for o in orders)
                        a = agree.setdefault((c,) + key, dict(worst=0.0, worst_chart_scale=0.0, cells=0, sources=set()))
                        a['worst'] = max(a['worst'], d / scale_of(V[c][e]['raw_mu2=1'][g][part]))
                        a['worst_chart_scale'] = max(a['worst_chart_scale'], d / scale_of(p))
                        a['cells'] += 2 * len(orders); a['sources'].add(src)
    rows = []
    for (c, k, part, e), a in sorted(agree.items()):
        tol = PRECISION[(k, part, e)]
        rows.append(dict(closure=c, cls='%s %s' % (k, part), event=e, worst_rel_to_graph_scale=a['worst'], quoted_precision=tol,
                         worst_rel_to_own_chart_scale=a['worst_chart_scale'],
                         components_compared=a['cells'], independent_source='; '.join(sorted(a['sources']))))
        check('agreement with the independent review: %s %s %s %s' % (c, k, part, e), a['worst'] <= tol,
              worst=a['worst'], quoted=tol, components=a['cells'])
    REPORT['agreement'] = rows
    # 6. Ward identity
    wmax_rule = 0.0; wmax_cf = 0.0; wmax_prod = 0.0; wabs = {}
    cf_cache = {}
    for c in ('qq', 'gg'):
        for e in EVENTS:
            mt = EV[e]['mt_GeV']
            for X, grp in WARD.items():
                cf_raw = remainder_series(c, X, EV[e])
                cf_cache[(c, e, X)] = cf_raw
                for ch in CHARTS:
                    cf = transport(cf_raw, ell(ch, mt))
                    nm = lambda q: q if c == 'qq' else GG[q]
                    L = {q: {o: cz(V[c][e][ch][nm(q)]['long'][o]) for o in ORD} for q, _ in grp['members']}
                    sc = max(scale_of(V[c][e]['raw_mu2=1'][nm(q)]['long']) for q, _ in grp['members'])
                    plain = {o: sum(L[q][o] for q, _ in grp['members']) for o in ORD}
                    tol = PRECISION[('box', 'long', e)]
                    r1 = max(abs(plain[o] - 2 * L[grp['outermost']][o]) for o in ORD) / sc
                    r2 = max(abs(plain[o] - cf[o]) for o in ORD) / sc
                    wmax_rule = max(wmax_rule, r1 / tol); wmax_cf = max(wmax_cf, r2 / tol)
                    wabs[('rule', e)] = max(wabs.get(('rule', e), 0.0), r1)
                    wabs[('cf', e)] = max(wabs.get(('cf', e), 0.0), r2)
                    pr = PV['ward_remainder_values'][c][e][ch][{'A': 'H_next_to_t', 'B': 'H_next_to_tbar'}[X]]
                    wmax_prod = max(wmax_prod, max(abs(cz(pr[o]) - cf[o]) for o in ORD[1:]) / max(abs(cf[o]) for o in ORD))
    check('Ward: plain colour-dressed sum of each group = 2 x colour-dressed outermost (longitudinal parts, all charts; '
          'tolerance: the box longitudinal precision of the event)', wmax_rule <= 1,
          worst_over_tolerance=wmax_rule, **{'worst_rel_to_graph_scale_' + e: v for (k, e), v in sorted(wabs.items()) if k == 'rule'})
    check('Ward: plain colour-dressed sum = -2 kappa x colour-stripped outermost (closed form evaluated here, all charts)', wmax_cf <= 1,
          worst_over_tolerance=wmax_cf, **{'worst_rel_to_graph_scale_' + e: v for (k, e), v in sorted(wabs.items()) if k == 'cf'})
    check('Ward: this closed form = the producer\'s closed-form remainder values', wmax_prod <= 1e-12, worst_rel=wmax_prod)
    # 6b. ten-graph subset (qq): the public -C_A/2 longitudinal parts of D132/D151 (BOX_A/Vg_A) and D131/D160 (BOX_B/Vg_B) cancel pairwise, so the
    #     longitudinal part of the ten-graph signed sum is identically the remainder above (a gauge-dependent subset, G4)
    with open(os.path.join(REPO, 'benchmarks/qqbar-topline-eight-bubble/results.json')) as f:
        pub8 = json.load(f)['results']
    worst = 0.0
    for e in EVENTS:
        for ch in CHARTS:
            P8 = pub8[e][ch]
            for x, y in (('D132 BOX_A', 'D151 Vg_A'), ('D131 BOX_B', 'D160 Vg_B')):
                worst = max(worst, max(abs(P8[x]['mCA2_long'][o][i] + P8[y]['mCA2_long'][o][i]) for o in ORD for i in range(2)))
    check('ten-graph subset: public -C_A/2 longitudinal parts of D132+D151 (A) and D131+D160 (B) cancel exactly (so its longitudinal '
          'part is the remainder)', worst == 0.0, worst_abs=worst)
    # 6c. C1 rerun with the shipped (final) code: public Abelian D151 D160 D130 D128 by this code path
    C1 = load('c1-rerun-final-code.json')
    ABEL = {'D151': 'Vg_A', 'D160': 'Vg_B', 'D130': 'VH_A', 'D128': 'VH_B'}
    bad = 0; worst = 0.0; n = 0
    for r in C1['rows']:
        pv = pub8[r['event']]['raw_mu2=1']['%s %s' % (r['graph'], ABEL[r['graph']])]['CF_%s' % r['part']]
        mx = max(abs(cz(pv[o][:2])) for o in pv) / (4 / 3)
        i = 0 if r['comp'] == 'Re' else 1
        pubv = pv[str(r['order'])][i] / (4 / 3)
        tol = max(3 * (r['delta_mine'] + pv[str(r['order'])][2 + i] / (4 / 3)), 1e-9 * mx)
        n += 1
        bad += not (pubv == r['pub'] and abs(r['mine'] - pubv) <= tol)
        worst = max(worst, abs(r['mine'] - pubv) / mx)
    check('C1 rerun with the shipped code: public Abelian D151 D160 D130 D128 reproduced (|diff| <= max(3 combined delta, '
          '1e-9 x max order))', bad == 0 and n == 128 and C1['failed'] == 0, compared=n, failed=bad, worst_rel=worst)
    # 7. triangle eps^-2 poles from the Born traces
    pmax = 0.0
    for c in ('qq', 'gg'):
        for e in EVENTS:
            s = EV[e]['s_GeV2']
            for q in ('D043', 'D044', 'D046', 'D047'):
                X = 'A' if q in ('D043', 'D044') else 'B'
                bX = (2 if c == 'qq' else 1) * (2 / s ** 2) * 1j * cz(EV[e]['born_trace_T'][c][X])
                exp_ = -1.5 / (16 * math.pi ** 2) ** 2 * bX
                for ch in CHARTS:
                    v = cz(V[c][e][ch][q if c == 'qq' else GG[q]]['metric']['-2'])
                    pmax = max(pmax, abs(v - exp_) / abs(exp_))
    check('triangle metric eps^-2 = -(3/2)/(16 pi^2)^2 x 2 sum B^* B_X (Born trace of the same H ordering)', pmax <= 1e-8, worst_rel=pmax)
    # 8. gg reference dependence (archived500, raw mu^2 = 1, the four triangles)
    base = RD['values']['p2p1']; shifts = {}
    bmax = 0.0
    for q in ('D043', 'D044', 'D046', 'D047'):
        g = GG[q]
        for part in ('metric', 'long'):
            p = V['gg']['archived500']['raw_mu2=1'][g][part]
            bmax = max(bmax, max(abs(cz(base[g][part][o]) - cz(p[o])) for o in ORD[1:]) / scale_of(p))
            for ref in ('p3p4', 'pHpH'):
                alt = RD['values'][ref][g][part]
                r = [abs(cz(alt[o]) - cz(base[g][part][o])) / abs(cz(base[g][part][o])) for o in ORD[1:]]
                sh = shifts.setdefault(ref, [1e9, 0.0]); sh[0] = min(sh[0], min(r)); sh[1] = max(sh[1], max(r))
    b2 = RD['gg_born2']
    b2rel = max(abs(b2[r] / b2['p2p1'] - 1) for r in b2)
    check('gg reference: the review\'s opposite-beam probe reproduces the released gg triangles', bmax <= 2e-8, worst_rel=bmax)
    check('gg reference: Born^2 unchanged under (p3,p4) and (pH,pH)', b2rel <= 1e-15, worst_rel=b2rel)
    check('gg reference: every triangle value moves by 8.0% under (p3,p4) and 38% under (pH,pH)',
          0.075 <= shifts['p3p4'][0] and shifts['p3p4'][1] <= 0.085 and 0.35 <= shifts['pHpH'][0] and shifts['pHpH'][1] <= 0.41,
          p3p4_min=shifts['p3p4'][0], p3p4_max=shifts['p3p4'][1], pHpH_min=shifts['pHpH'][0], pHpH_max=shifts['pHpH'][1])
    REPORT['reference_dependence'] = dict(p3p4=shifts['p3p4'], pHpH=shifts['pHpH'], born2_rel=b2rel)
    # 9. negative controls
    negative_controls(V, IV, EV, RD, cf_cache)
    # 10. results.json
    res = build_results(PV, EV)
    text = json.dumps(res, indent=1, ensure_ascii=False) + '\n'
    path = os.path.join(HERE, 'results.json')
    if write:
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)
        print('wrote results.json')
    with open(path, encoding='utf-8') as f:
        same = f.read() == text
    check('results.json rebuilt from the fixtures is byte-identical to the shipped file', same)
    if '--replay' in argv:
        replay()
    REPORT['failed'] = FAILED
    REPORT['python'] = sys.version.split()[0]
    if jpath:
        with open(jpath, 'w') as f:
            json.dump(REPORT, f, indent=1, default=list)
    print('ALL CHECKS PASS' if not FAILED else 'FAILED: %s' % FAILED)
    return 0 if not FAILED else 1


def select_box_metric_1tev(IV):
    """box metric at 1 TeV: the review's frozen grid is under-converged there (2.8e-5); use its lambda = 2 runs,
    the largest N available per graph (all made with the reviewer's own code; N60 runs are post-unblinding)."""
    sel = {}
    for r in IV['box_runs']:
        if r['event'] != 'authors1tev' or r['part'] != 'metric' or r['lam'] != 2.0:
            continue
        k = (r['closure'], r['graph'])
        if k not in sel or r['Nq'] > sel[k]['Nq']:
            sel[k] = r
    return sel


def independent(IV, sel, c, e, ch, g, q, part, mt):
    if q in BOXES and part == 'long':
        w = IV['ward_route_box_long'][c][e][ch][g]
        return {o: cz(w[o]) for o in ORD}, 'Ward route from the review\'s frozen triangles'
    if q in BOXES and part == 'metric' and e == 'authors1tev':
        r = sel[(c, g)]
        return transport({o: cz(r['laurent'][o]) for o in ORD}, ell(ch, mt)), \
            'review code, lambda=2 N%d run%s' % (r['Nq'], ' (post-unblinding, run by the release steward)' if r['run_by'] != 'reviewer'
                                                  else ' (post-unblinding)' if r['post_unblinding'] else '')
    f = IV['frozen'][c][e][ch][g]
    return {o: cz(f[part][o]) for o in ORD}, 'review frozen %s' % f[part + '_setting']


def negative_controls(V, IV, EV, RD, cf_cache):
    # N1: gg reference swapped to (p3, p4): the released-reference comparison must fail
    worst = 0.0
    for q in ('D043', 'D044', 'D046', 'D047'):
        g = GG[q]
        for part in ('metric', 'long'):
            f = IV['frozen']['gg']['archived500']['raw_mu2=1'][g][part]
            alt = RD['values']['p3p4'][g][part]
            worst = max(worst, max(abs(cz(alt[o]) - cz(f[o])) for o in ORD[1:]) / scale_of(f))
    control('N1 gg polarisation reference swapped to (p3,p4)',
            'the gg triangles then differ from the opposite-beam independent values by ~8%, far above the 2e-8 precision',
            worst > PRECISION[('triangle', 'metric', 'archived500')] and worst > 0.05, worst_rel_to_graph_scale=worst)
    # N2: colour weight sign of one group member dropped (D043 taken with + instead of -): the Ward identity must fail
    worst = 1e300
    for c in ('qq', 'gg'):
        for e in EVENTS:
            nm = lambda q: q if c == 'qq' else GG[q]
            L = {q: {o: cz(V[c][e]['raw_mu2=1'][nm(q)]['long'][o]) for o in ORD} for q in ('D040', 'D044', 'D043')}
            bad = {o: L['D040'][o] + L['D044'][o] - L['D043'][o] for o in ORD}      # D043's weight sign dropped
            cf = cf_cache[(c, e, 'A')]
            sc = max(scale_of(V[c][e]['raw_mu2=1'][nm(q)]['long']) for q in L)
            worst = min(worst, max(abs(bad[o] - cf[o]) for o in ORD) / sc)
    control('N2 colour-weight sign of one group member dropped (D043 / D0143 with + instead of -)',
            'the plain sum then misses the closed-form remainder by O(1) of graph scale (Ward check, threshold 1e-8)',
            worst > 1e-8, smallest_miss_rel_to_graph_scale=worst)
    # N3: sign of i0 flipped in the closed form: -s - i0 -> -s + i0
    worst = 1e300
    for c in ('qq', 'gg'):
        for e in EVENTS:
            nm = lambda q: q if c == 'qq' else GG[q]
            for X, grp in WARD.items():
                L = {q: {o: cz(V[c][e]['raw_mu2=1'][nm(q)]['long'][o]) for o in ORD} for q, _ in grp['members']}
                plain = {o: sum(L[q][o] for q in L) for o in ORD}
                cf = remainder_series(c, X, EV[e], i0=+1)
                sc = max(scale_of(V[c][e]['raw_mu2=1'][nm(q)]['long']) for q in L)
                worst = min(worst, max(abs(plain[o] - cf[o]) for o in ORD) / sc)
    control('N3 sign of i0 flipped in the massless two-point functions (-s + i0)',
            'the anti-causal closed form misses the integrated longitudinal sum (imaginary parts of the logs flip)',
            worst > 1e-8, smallest_miss_rel_to_graph_scale=worst)
    # N4: the review's lambda = 1 runs for the 1 TeV box longitudinal part instead of the Ward route
    worst = 0.0; detail = []
    for r in IV['box_runs']:
        if r['event'] != 'authors1tev' or r['part'] != 'long' or r['lam'] != 1.0:
            continue
        p = V[r['closure']]['authors1tev']['raw_mu2=1'][r['graph']]['long']
        m = max(abs(cz(r['laurent'][o]) - cz(p[o])) for o in ('-1', '0', '1')) / scale_of(p)
        detail.append('%s %s N%d %.2g' % (r['closure'], r['graph'], r['Nq'], m))
        worst = min(worst, m) if worst else m
    control('N4 lambda = 1 for the 1 TeV box longitudinal part (the review\'s direct lambda=1 runs)',
            'an under-deformed contour converges too slowly: every lambda=1 run misses by more than the quoted 7e-8',
            worst > PRECISION[('box', 'long', 'authors1tev')], smallest_miss_rel_to_graph_scale=worst, runs='; '.join(detail))
    # N5: exp chart built without the Euler factor
    worst = 1e300
    for c in ('qq', 'gg'):
        for e in EVENTS:
            for g, G in V[c][e]['raw_mu2=1'].items():
                raw = {o: cz(G['total'][o]) for o in ORD}
                tr = transport(raw, 0.0)
                p = V[c][e]['exp_mu2=1'][g]['total']
                worst = min(worst, max(abs(tr[o] - cz(p[o])) for o in ORD) / scale_of(p))
    control('N5 exp mu^2=1 chart without the e^{2 gamma_E eps} factor', 'the transport check (1e-11) fails',
            worst > 1e-11, smallest_miss_rel_to_graph_scale=worst)


def build_results(PV, EV):
    V = PV['values']
    out = dict(
        schema='qqbar-topside-three-gluon-six/results/1',
        quantity='value = 2 sum_{spins,colours} B^* M_graph per light flavour (multiply by n_l), unaveraged, GeV^-2, '
                 'stored as [2Re, 2Im]; bare (g_s = |y_t| = 1, no counterterms), HV, Feynman gauge for the undressed and '
                 's-channel gluons; the dressed gluon split into its metric (g) and longitudinal (k k) parts; total = metric + long',
        status='bare, gauge-dependent per-graph benchmarks; gg twins also polarisation-reference dependent. No class sum and no '
               'ten-graph sum is released; no combination is physics until the Ward partner classes exist (README).',
        charts={'raw_mu2=1': '(mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop, mu^2 = 1 GeV^2',
                'raw_mu=mt': 'raw with mu = m_t of the event', 'exp_mu2=1': 'raw x e^{gamma_E eps} per loop (e^{2 gamma_E eps} overall)',
                'exp_mu=mt': 'exp with mu = m_t'},
        events={e: dict(sqrt_s_GeV=round(math.sqrt(EV[e]['s_GeV2']), 9), mt_GeV=EV[e]['mt_GeV'], source=EV[e]['source']) for e in EVENTS},
        precision=dict(
            rule='independently supported precision: |producer - independent| relative to the graph scale, through eps^1, in all '
                 'four charts. Graph scale = max over orders and components of |value| for that graph, part and event in the primary '
                 'chart raw mu^2 = 1 (the same absolute scale for all four charts; in the mu = m_t charts the values themselves are '
                 '20-35x smaller through cancellation, see README)',
            classes={'%s %s %s' % k: v for k, v in sorted(PRECISION.items())},
            internal_allowance='the per-number d2Re, d2Im are the producer\'s internal-convergence allowances (typically 1e-12 '
                               'relative; the producer\'s headline "1e-10 relative or better" is one); they are NOT the release precision'),
        gg_polarisation_reference=REFERENCE,
        analytic_zeros=ZERO_REASON,
        format='graphs[closure][event][chart]["<name> <stable id>"] = {seq, topology, [reference], precision_rel_to_graph_scale, '
               'metric|long|total: {order: [2Re, 2Im] or "0 (analytic)"}, internal_allowance: {part: {order: [d2Re, d2Im]}}}',
        graphs={})
    for c in ('qq', 'gg'):
        for e in EVENTS:
            for ch in CHARTS:
                for q in QQ:
                    g = q if c == 'qq' else GG[q]
                    G = V[c][e][ch][g]
                    ent = dict(seq=SEQ[q], topology='box (6 denominators)' if q in BOXES else 'triangle (5 denominators)')
                    if c == 'gg':
                        ent['reference'] = REFERENCE
                        ent['qq_partner'] = q
                    ent['precision_rel_to_graph_scale'] = {p: PRECISION[(kind(q), p, e)] for p in ('metric', 'long')}
                    ent['precision_rel_to_graph_scale']['total'] = max(ent['precision_rel_to_graph_scale'].values())
                    allow = {}
                    for part in ('metric', 'long', 'total'):
                        ent[part] = {}
                        allow[part] = {}
                        for o in ORD:
                            if o == '-3' or (o == '-2' and q in BOXES):
                                ent[part][o] = '0 (analytic)'
                            else:
                                ent[part][o] = G[part][o][:2]
                                allow[part][o] = G[part][o][2:]
                    ent['internal_allowance'] = allow
                    out['graphs'].setdefault(c, {}).setdefault(e, {}).setdefault(ch, {})['%s %s' % (g, IDS[g])] = ent
    return out


REPLAY = [  # (run.py arguments, grid, reference laurent from the production run of the same arguments)
    ('D043 archived500 metric K24 1 0.3', (128, 128, 128), ''),
    ('D044 authors1tev long K24 1 0.3', (128, 128, 128), ''),
    ('D046 archived500 long K24 1 0.3', (128, 128, 128), 'gg'),
    ('D047 authors1tev metric K24 1 0.3', (128, 128, 128), 'gg'),
    ('D040 archived500 metric K24 4 0.3', (64, 64, 64), ''),
    ('D041 authors1tev long K24 4 0.3', (64, 64, 64), 'gg'),
]


def replay():
    ref = load('replay-reference.json')['jobs']
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, QQ3G6_WORK=tmp, PPTTH_REPO=REPO, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                   MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
        for args, grid, flag in REPLAY:
            a = args.split()
            cmd = [sys.executable, '-B', os.path.join(HERE, 'src', 'run.py')] + a + ['[%s]' % (grid,)] + ([flag] if flag else [])
            subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
            tag = '%s%s_%s_%s_%s_l%s_p%s' % ('gg-' if flag else '', a[0], a[1], a[2], a[3], a[4], a[5])
            with open(os.path.join(tmp, 'out', tag + '.json')) as f:
                got = json.load(f)['grids']['%dx%dx%d' % grid]['laurent']
            want = ref[tag]['laurent']
            sc = max(abs(x) for o in want for x in want[o])
            d = max(abs(got[o][i] - want[o][i]) for o in want for i in range(2)) / sc
            check('replay %s %s grid %s' % (tag, flag or 'qq', 'x'.join(map(str, grid))), d <= 1e-12, rel_to_scale=d)
        sys.path.insert(0, os.path.join(HERE, 'src'))
        import setup as S, ward, gg   # noqa: E402  (numpy + mpmath)
        EV = load('events.json')['events']
        worst = 0.0
        for e in EVENTS:
            ev, K = S.event(e)
            worst = max(worst, max(abs(float(x) - y) for p, q in zip(ev['P'], EV[e]['momenta_GeV']) for x, y in zip(p, q)))
            for X in 'AB':
                for c, R in (('qq', None), ('gg', gg.R_gg(e))):
                    T = ward.T_born(X, K, R)
                    worst = max(worst, abs(T - cz(EV[e]['born_trace_T'][c][X])) / abs(T))
        check('replay: events and Born traces T_X recomputed by src/ (common.events, ward.T_born)', worst <= 1e-12, worst=worst)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
