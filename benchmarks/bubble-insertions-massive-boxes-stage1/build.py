"""Builds results.json from the fixtures.  Standard library only, offline.

No value is computed here: every central value is copied from the producer's files (fixtures/producer-*.json).
This script only restates uncertainties, under the release conditions of the independent review
(review/independent-review-extract.json, release_conditions):

  R1 (42 graphs)  u[chart][n] = max(a_sup[chart][n], sum_{k>=0} |l|^k/k! a_sup[raw_mu2=1][n-k])
                  a_sup = the producer's supported allowance (covers |route A - route B|), as received;
                  l = 0, 2 ln m_t^2, 2 gamma_E, 2 ln m_t^2 + 2 gamma_E for raw_mu2=1, raw_mu=mt, exp_mu2=1, exp_mu=mt.
  R2 (42 graphs)  per (event, family group, part, chart, order) cell: the largest u/S of the cell, quoted rounded
                  up to two digits and never below the review's state_at_least_over_S of that cell.
  R3 (D0431/D0432 metric)
                  u[raw][n]   = max(a_int, |P - R|, col_raw[n] S)
                  u[chart][n] = max(a_int, |P - R|, col_chart[n] S, sum_k |l|^k/k! u[raw][n-k])
                  a_int = producer route A spread (as received), |P - R| = observed difference from the reviewer's
                  blind values, col = the review's state_at_least_over_S column, S = the review's series scale.
  R-public        D071, D072, D166, D167 as received (exact relation on public inputs; verify.py recomputes them).

usage: python -B build.py            writes results.json
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent          # repository root
EVENTS = ('archived500', 'authors1tev')
CHARTS = ('raw_mu2=1', 'raw_mu=mt', 'exp_mu2=1', 'exp_mu=mt')
GAMMA_E = 0.57721566490153286061
EVENT_FILES = {'archived500': 'benchmarks/qqbar-bridge-partners/fixtures/archived-point.json',
               'authors1tev': 'benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json'}
PUBLIC_RESULTS = 'benchmarks/qqbar-topline-eight-bubble/results.json'
FIXTURES = ['fixtures/graphs.json', 'fixtures/producer-F.json', 'fixtures/producer-S-metric.json',
            'fixtures/producer-R-public.json', 'fixtures/review-compare-F.json',
            'fixtures/review-compare-S-metric.json', 'review/independent-review-extract.json']
NOT_REVIEWED_LONG = ['D1040', 'D1043', 'D1052', 'D1058', 'D1062', 'D1068', 'D1075', 'D1081', 'D1088', 'D1093']
REVIEWED_LONG = {'D0843': EVENTS, 'D0844': EVENTS, 'D1061': EVENTS, 'D1050': ('archived500',)}

CORRELATED = ("Routes A and B of the producer and the reviewer's own route all evaluate the light-quark graphs with "
              "x-space contour deformations (different parametrisations and codes, the same kind of method), so their "
              "agreement is partly correlated. The evidence that does not share the method is (i) the reviewer's "
              "cross-check of D1040 with a sector-wise contour, which agrees to 4.8e-14 of the series scale, and "
              "(ii) the grid convergence of the reviewer's route onto the released values (n64 -> n96 -> n128, "
              "differences shrinking geometrically to <= 2.8e-11 of the series scale at raw eps^1).")
LABELS = {
    'F42': "route A central value; route B (a second producer code) and the independent review's own evaluation "
           "agree within the stated uncertainty; all three use x-space contour deformations, so the agreement is "
           "partly correlated (see 'correlated_methods')",
    'S_metric': 'route A plus an independent blind reviewer evaluation, no second producer route',
    'R_public': 'exact relation applied to the public D131/D132 metric and longitudinal parts '
                '(benchmarks/qqbar-topline-eight-bubble); no new integration',
}


def load(rel):
    return json.load(open(HERE / rel))


def chart_l(events):
    out = {}
    for ev in EVENTS:
        mt = float(json.load(open(ROOT / EVENT_FILES[ev]))['mt_GeV'])
        L = 2 * math.log(mt * mt)
        out[ev] = {'raw_mu2=1': 0.0, 'raw_mu=mt': L, 'exp_mu2=1': 2 * GAMMA_E, 'exp_mu=mt': L + 2 * GAMMA_E}
    return out


def transport(a, l, n, lo):
    """sum_{m=lo..n} |l|^(n-m)/(n-m)! a[m] for a dict {int: float}; math.fsum (correctly rounded) so that the
    output does not depend on the Python version (sum() of floats is compensated from 3.12 on)"""
    return math.fsum(abs(l) ** (n - m) / math.factorial(n - m) * a[m] for m in range(lo, n + 1) if m in a)


def ceil2(x):
    """x rounded up to two significant digits"""
    if x <= 0:
        return 0.0
    s = '%.1e' % x
    q = float(s)
    if q < x:
        mant, ex = s.split('e')
        q = float('%.1fe%s' % (float(mant) + 0.1, ex))
    assert q >= x
    return q


def review_scales(rows, cols):
    """S per (graph, event, part, chart, comp) recovered as aP / (aP/S) from the rows with aP > 0, plus the row map"""
    ix = {c: i for i, c in enumerate(cols)}
    S, rowmap = {}, {}
    for r in rows:
        k = (r[ix['graph']], r[ix['event']], r[ix['part']], r[ix['chart']], r[ix['comp']])
        rowmap[k + (int(r[ix['n']]),)] = {c: r[ix[c]] for c in cols}
    return S, rowmap


def compute(mut=None):
    """returns the results dict; mut (verify.py self-test only) is a callable applied to the loaded inputs"""
    gmeta = load('fixtures/graphs.json')['graphs']
    PF = load('fixtures/producer-F.json')['graphs']
    PS = load('fixtures/producer-S-metric.json')['graphs']
    PR = load('fixtures/producer-R-public.json')['graphs']
    CF = load('fixtures/review-compare-F.json')
    CS = load('fixtures/review-compare-S-metric.json')
    REV = load('review/independent-review-extract.json')
    inputs = dict(gmeta=gmeta, PF=PF, PS=PS, PR=PR, CF=CF, CS=CS, REV=REV)
    if mut is not None:
        mut(inputs)
    ELL = chart_l(EVENTS)
    name_key = {m['name']: k for k, m in gmeta.items()}
    _, rowF = review_scales(CF['rows'], CF['columns'])
    _, rowS = review_scales(CS['rows'], CS['columns'])

    def S_of(rowmap, name, ev, part, ch, comp, ns, aP_of):
        """review series scale from aP / (aP/S); None if no row with aP > 0"""
        for n in ns:
            r = rowmap.get((name, ev, part, ch, comp, n))
            if r and r['aP_over_S'] > 0:
                return aP_of(n) / r['aP_over_S']
        return None

    graphs = {}
    # ---------------- the 42 graphs: R1 ----------------
    table = {}
    for key, ev_data in sorted(PF.items()):
        m = gmeta[key]
        name = m['name']
        lq = m['light_quark_graph']
        ev_out = {}
        for ev in EVENTS:
            charts = ev_data[ev]['charts']
            ch_out = {}
            for ch in CHARTS:
                l = ELL[ev][ch]
                comp_out = {}
                for comp, cc in charts[ch].items():
                    part_out = {}
                    for part, oo in cc.items():
                        if not oo:
                            part_out[part] = {}          # exact colour zero
                            continue
                        raw = {int(n): v[2] for n, v in charts['raw_mu2=1'][comp][part].items()}
                        Sp = max(math.hypot(v[0], v[1]) for v in oo.values())
                        Sr = S_of(rowF, name, ev, part, ch, comp, (0, -1, 1), lambda n: oo[str(n)][2])
                        orders = {}
                        for n_s, v in sorted(oo.items(), key=lambda x: int(x[0])):
                            n = int(n_s)
                            aT = transport(raw, l, n, -1)
                            u = max(v[2], aT)
                            orders[n_s] = [v[0], v[1], u, u]
                            grp = m['family_group']
                            cell = table.setdefault((ev, grp, part, ch, n), dict(rows=0.0, all=0.0, n_rows=0, n_all=0))
                            cell['all'] = max(cell['all'], u / (Sr if Sr else Sp))
                            cell['n_all'] += 1
                            if Sr is not None and (name, ev, part, ch, comp, n) in rowF:
                                cell['rows'] = max(cell['rows'], u / Sr)
                                cell['n_rows'] += 1
                        part_out[part] = orders
                    comp_out[comp] = part_out
                ch_out[ch] = comp_out
            ev_out[ev] = ch_out
        cov = {'metric': 'reviewed at both events'}
        if lq in REVIEWED_LONG:
            evs = REVIEWED_LONG[lq]
            cov['long'] = cov['total'] = ('reviewed at both events' if len(evs) == 2 else
                                          'reviewed at %s; not directly checked by the review at %s'
                                          % (evs[0], ', '.join(e for e in EVENTS if e not in evs)))
        else:
            cov['long'] = cov['total'] = 'not directly checked by the review (route A and route B only)'
        graphs[key] = dict(_meta(m), label=LABELS['F42'], parts_released=['metric', 'long', 'total'],
                           review_coverage=cov, values=ev_out)
    REVT = REV['stated_uncertainty_per_chart_and_order']['the_42_graphs']
    utab = []
    for (ev, grp, part, ch, n), c in sorted(table.items()):
        st = REVT.get(ev, {}).get(grp, {}).get(part, {}).get(ch, {}).get('eps^%d' % n)
        st_v = st['state_at_least_over_S'] if st else None
        quoted = ceil2(max(c['rows'], c['all'], st_v or 0.0))
        utab.append(dict(event=ev, family_group=grp, part=part, chart=ch, order=n, quoted_relative_uncertainty=quoted,
                         max_u_over_S_review_rows=c['rows'], n_review_rows=c['n_rows'],
                         max_u_over_S_all_entries=c['all'], n_entries=c['n_all'], review_state_at_least_over_S=st_v))

    # ---------------- D0431/D0432 metric: R3 ----------------
    COL = REV['stated_uncertainty_per_chart_and_order']['D0431_D0432_metric']
    for key, evd in sorted(PS.items()):
        m = gmeta[key]
        name = m['name']
        ev_out = {}
        for ev in EVENTS:
            u_raw = {}
            ch_out = {}
            for ch in ('raw_mu2=1',) + tuple(c for c in CHARTS if c != 'raw_mu2=1'):
                l = ELL[ev][ch]
                comp_out = {}
                for comp, oo in evd[ev][ch].items():
                    zero = all(v[0] == 0.0 and v[1] == 0.0 and v[2] == 0.0 for v in oo.values())
                    S = None if zero else S_of(rowS, name, ev, 'metric', ch, comp, (0, -1, 1, -2, -3),
                                               lambda n: oo[str(n)][2])
                    orders = {}
                    for n_s, v in sorted(oo.items(), key=lambda x: int(x[0])):
                        n = int(n_s)
                        if zero:
                            orders[n_s] = [0.0, 0.0, 0.0, 0.0]
                            continue
                        r = rowS[(name, ev, 'metric', ch, comp, n)]
                        d = r['diff_over_S'] * S
                        u = max(v[2], d, COL[ch]['eps^%d' % n]['state_at_least_over_S'] * S)
                        if ch == 'raw_mu2=1':
                            u_raw[(comp, n)] = u
                        else:
                            u = max(u, transport({k[1]: x for k, x in u_raw.items() if k[0] == comp}, l, n, -3))
                        orders[n_s] = [v[0], v[1], u, u]
                    comp_out[comp] = {'metric': orders}
                ch_out[ch] = comp_out
            ev_out[ev] = {ch: ch_out[ch] for ch in CHARTS}
        graphs[key] = dict(_meta(m), label=LABELS['S_metric'], parts_released=['metric'],
                           not_released=['long', 'total'], review_coverage={'metric': 'blind reviewer evaluation, '
                                                                            'both events'}, values=ev_out)

    # ---------------- R-public ----------------
    for key, evd in sorted(PR.items()):
        m = gmeta[key]
        graphs[key] = dict(_meta(m), label=LABELS['R_public'], parts_released=['metric', 'long', 'total'],
                           review_coverage={'all parts': 'review recomputed the relation exactly (worst difference '
                                                         '0)'},
                           values={ev: {ch: {comp: {part: {n: list(v) for n, v in sorted(oo.items(),
                                                                                       key=lambda x: int(x[0]))}
                                                    for part, oo in cc.items()}
                                             for comp, cc in evd[ev][ch].items()} for ch in CHARTS}
                                   for ev in EVENTS})
    if 'D167' in name_key:
        graphs[name_key['D167']]['note'] = (
            "released from the exact relation; the producer's direct evaluation of D167 is not used (its 1 TeV "
            "setting was changed after a comparison, so it is not independent evidence, and at 500 GeV its "
            "longitudinal part misses the relation by 2.9e-5 of the scale on the mu = m_t chart, which the review "
            "traces to a global contour without endpoint subtraction on a host with a soft gluon)")

    return dict(
        schema='bubble-insertions-massive-boxes-stage1/1',
        quantity=("signed Re and Im Laurent coefficients of 2 sum_{hel,colour} B^* M_G (GeV^-2), unaveraged, 16 "
                  "helicities, explicit SU(3) colour sum; bare (no counterterm), HV scheme, Feynman gauge, g_s = "
                  "|y_t| = 1; light-quark graphs per light flavour (multiply by n_l)"),
        format=('values[event][chart][component][part][n] = [Re, Im, delta_Re, delta_Im]; for the 42 graphs and '
                'D0431/D0432 delta is a bound on the complex modulus |delta z| and is given for Re and Im alike; '
                'for D071-D167 it is the public delta propagated with |rho_j|; an empty part is an exact colour zero'),
        components={'gg graphs': 'c_AB = (T^a1 T^a2)_ij, c_BA = (T^a2 T^a1)_ij, c_d = delta^{a1 a2} delta_ij '
                                 '(gamma_k x 2 sum B^* M[c_k], exact SU(3)); full = c_AB + c_BA + c_d',
                    'qqbar graphs': 'CF and mCA2 (the -C_A/2 part) as in benchmarks/qqbar-topline-eight-bubble; '
                                    'full_colour = CF + mCA2'},
        parts='metric (g_{mu nu}) and longitudinal (k_mu k_nu) parts of the dressed gluon propagator; total = '
              'metric + long',
        charts={'raw_mu2=1': '(mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop, mu^2 = 1 GeV^2',
                'raw_mu=mt': 'same, mu = m_t of the event',
                'exp_mu2=1': 'raw x exp(2 gamma_E eps), mu^2 = 1 GeV^2',
                'exp_mu=mt': 'raw x exp(2 gamma_E eps), mu = m_t',
                'relation': 'value(chart) = exp(l eps) value(raw_mu2=1), l = 0, 2 ln m_t^2, 2 gamma_E, '
                            '2 ln m_t^2 + 2 gamma_E'},
        events={ev: EVENT_FILES[ev] for ev in EVENTS},
        orders='eps^-1..eps^1 for the 42 graphs (eps^-3 and eps^-2 vanish: leading pole eps^-1, confirmed by the '
               'review, its own values there <= 2e-16 of the scale); eps^-3..eps^1 for D0431/D0432 and D071-D167',
        relation=('gluon-loop and ghost-loop graphs X from the light-quark graph on the same host: V[X] = (C_A/T_F) '
                  '[(cg_X/c) V_q^metric + (cL_X/c) V_q^long], c = -2(D-2)/(D-1); gluon cg = (6D-5)/(4(D-1)), '
                  'cL = (7D-6)/(4(D-1)); ghost cg = 1/(4(D-1)), cL = -(D-2)/(4(D-1)); D = 4 - 2 eps; exact in eps'),
        labels=LABELS,
        correlated_methods=CORRELATED,
        uncertainty={
            'F42': 'R1: max(producer supported allowance of the chart, transport of the raw mu^2 = 1 supported '
                   'allowances with |l|^k/k!); the producer\'s internal allowance (route A spread) is not an '
                   'uncertainty and is not quoted',
            'S_metric': 'R3: max(route A spread, observed |producer - reviewer|, review column x S, and for the '
                        'other charts the transport of the raw uncertainty)',
            'R_public': 'public deltas of D131/D132 propagated with |rho_j| (no new uncertainty)'},
        uncertainty_table_42_graphs=dict(
            definition='per (event, family group, part, chart, order): quoted_relative_uncertainty = the largest '
                       'u/S of the cell rounded up to two digits, never below the review\'s state_at_least_over_S; '
                       'S = largest |coefficient| eps^-2..eps^1 of the same graph/event/chart/component/part (the '
                       'review\'s scale where it compared that entry, else the released values\' scale)',
            rows=utab),
        uncertainty_columns_D0431_D0432_metric={ch: {k: v['state_at_least_over_S'] for k, v in COL[ch].items()}
                                                for ch in CHARTS},
        not_covered=[
            'D0431 and D0432 [gg-two_loop_born-1]: longitudinal and total parts (not in the producer release, not '
            'reviewed)',
            'the five-point soft pilot (host family Haf756e03a0: D1032 [gg-two_loop_born-1], D1577 and D0431 '
            '[gg-two_loop_born-0]): not converged, no second route; no value released',
            'the other graphs of the six five-point soft families and the 12 R-pilot graphs of stage two',
            'gluon + ghost pair sums (not shipped; nothing here is a channel or amplitude total)'],
        graphs=graphs)


def _meta(m):
    keep = ('name', 'cell', 'graph_id', 'role', 'bubble', 'release_set', 'host_family', 'light_quark_graph',
            'family_group', 'public_partner', 'public_partner_graph_id', 'dashboard_family')
    return {k: m[k] for k in keep if k in m}


def dumps(res):
    return json.dumps(res, sort_keys=True, indent=None, separators=(',', ':')) + '\n'


if __name__ == '__main__':
    (HERE / 'results.json').write_text(dumps(compute()))
    print('wrote results.json')
