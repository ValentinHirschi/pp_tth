"""Criterion 4 and the uncertainty a release must state, per (event, family group, part, chart, order).
For every entry (non-zero colour, orders -1..1):
  aP  = producer allowance_supported on that chart,
  aT  = transport of the producer raw mu^2=1 allowances: sum_k |l|^k/k! a_raw(n-k),
  d   = |P - R| (my central value, from compare F.json),
  needed = max(aP, aT).  Everything is over the series scale S used in compare.py.
  (d is reported but not put into 'needed': where d > aP (authors1tev, n96) my finer grids n128/n160 converge onto the producer
   values inside aP, evidence/ladder_diag_authors1tev_metric.json, so d there is my own discretisation error.)
usage: allowance_table.py <producer F json> <compare F.json> <out.json>"""
import json, sys, math, collections
from rev import load_event
P = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2]))
GE = 0.5772156649015329
ELL = {}
for ev in ('archived500', 'authors1tev'):
    L = 2 * math.log(load_event(ev)['mt'] ** 2)
    ELL[ev] = {'raw_mu2=1': 0.0, 'raw_mu=mt': L, 'exp_mu2=1': 2 * GE, 'exp_mu=mt': L + 2 * GE}
FOURG = {'D0843', 'D0844'}
def group(g):
    lq = P['graphs'][g].get('light_quark_graph') or g
    return '4g(D0843/D0844 families)' if (lq in FOURG or g in FOURG) else 'other 12 families'
agg = collections.defaultdict(lambda: collections.defaultdict(float))
for r in C['rows']:
    n = int(r['n'])
    if r['zero_colour'] or n < -1 or not r['aP_over_S']: continue
    g, ev, part, ch, comp = r['graph'], r['event'], r['part'], r['chart'], r['comp']
    pe = P['graphs'][g]['events'][ev]
    cho = pe[ch][comp][part]['orders']; rawo = pe['raw_mu2=1'][comp][part]['orders']
    aP = cho[str(n)]['allowance_supported']; S = aP / r['aP_over_S']
    l = ELL[ev][ch]
    aT = sum(abs(l) ** (n - m) / math.factorial(n - m) * rawo[str(m)]['allowance_supported']
             for m in range(-3, n + 1) if str(m) in rawo) / S
    d = r['diff_over_S']; need = max(r['aP_over_S'], aT)
    a = agg[(ev, group(g), part, ch, n)]
    a['N'] += 1
    a['n_chart_allowance_below_transport'] += aT > r['aP_over_S'] * (1 + 1e-9)
    a['n_diff_above_aP'] += d > r['aP_over_S']
    for k, v in (('max_aP_over_S', r['aP_over_S']), ('max_aT_over_S', aT), ('max_diff_over_S', d),
                 ('needed_over_S', need), ('max_aT_over_aP', aT / r['aP_over_S']), ('max_diff_over_aP', d / r['aP_over_S']),
                 ('max_uR_over_S', r['uR_over_S'])):
        a[k] = max(a[k], v)
out = {' | '.join(map(str, k)): dict(v) for k, v in sorted(agg.items())}
json.dump({'definition': __doc__, 'rows': out}, open(sys.argv[3], 'w'), indent=1)
for k, v in out.items():
    print(f"{k:60s} N={v['N']:3.0f} below_transport={v['n_chart_allowance_below_transport']:3.0f} aT/aP={v['max_aT_over_aP']:6.1f} "
          f"d>aP={v['n_diff_above_aP']:3.0f} d/aP={v['max_diff_over_aP']:7.1f} needed={v['needed_over_S']:.1e} uR={v['max_uR_over_S']:.1e}")
