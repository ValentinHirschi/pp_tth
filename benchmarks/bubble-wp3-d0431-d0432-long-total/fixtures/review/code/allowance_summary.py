# verification only: summarises the pre-registered supported allowances A per cell from evidence/compare.json
import json, collections
o = json.load(open('evidence/compare.json'))
d_by = {(r['graph'], r['event'], r['chart'], r['component'], r['order']): r for r in o['C1_long']}
t_by = {(r['graph'], r['event'], r['chart'], r['component'], r['order']): r for r in o['C3c_total']}
cells = collections.OrderedDict()
for a in o['allow']:
    if a['component'] == 'c_d':
        continue
    k = (a['part'], a['event'], a['chart'], a['order'])
    c = cells.setdefault(k, {'entries': 0, 'understated': 0, 'worst_factor_A_over_aP': 0.0, 'max_A_over_S': 0.0,
                             'max_aP_over_S': 0.0, 'max_obs_diff_over_S': 0.0, 'max_uR_over_S': 0.0, 'max_A_abs': 0.0})
    S = a['S'] or 1.0
    c['entries'] += 1
    if a['understated']:
        c['understated'] += 1
        c['worst_factor_A_over_aP'] = max(c['worst_factor_A_over_aP'], a['factor'])
    c['max_A_over_S'] = max(c['max_A_over_S'], a['A_supported'] / S)
    c['max_A_abs'] = max(c['max_A_abs'], a['A_supported'])
    c['max_aP_over_S'] = max(c['max_aP_over_S'], a['a_P'] / S)
    key = (a['graph'], a['event'], a['chart'], a['component'], a['order'])
    r = d_by[key] if a['part'] == 'long' else t_by[key]
    c['max_obs_diff_over_S'] = max(c['max_obs_diff_over_S'], r['abs_diff'] / S)
    c['max_uR_over_S'] = max(c['max_uR_over_S'], r['u_R'] / S)
tot = sum(c['understated'] for c in cells.values())
n = sum(c['entries'] for c in cells.values())
crit4 = collections.Counter((x['part'], x['event'], x['chart']) for x in o['crit4_producer_internal'])
crit4w = collections.defaultdict(float)
for x in o['crit4_producer_internal']:
    crit4w[(x['part'], x['event'], x['chart'], x['order'])] = max(crit4w[(x['part'], x['event'], x['chart'], x['order'])], x['factor'])
out = {'entries_non_cd': n, 'entries_understated': tot,
       'cells': [{'part': k[0], 'event': k[1], 'chart': k[2], 'order': k[3], **v} for k, v in cells.items()],
       'producer_criterion4_violations_total': len(o['crit4_producer_internal']),
       'producer_criterion4_by_part_event_chart': {' / '.join(k): v for k, v in crit4.items()},
       'producer_criterion4_worst_factor_by_cell': {' / '.join(map(str, k)): v for k, v in sorted(crit4w.items())}}
json.dump(out, open('evidence/allowance_summary.json', 'w'), indent=1)
print('non-c_d entries', n, 'understated (A > a_P):', tot, '; producer crit-4 violations:', len(o['crit4_producer_internal']))
for c in out['cells']:
    print('%-5s %-11s %-9s %+d  n=%d under=%d worstfac=%.1f  A/S=%.1e aP/S=%.1e d/S=%.1e uR/S=%.1e' % (
        c['part'], c['event'], c['chart'], c['order'], c['entries'], c['understated'], c['worst_factor_A_over_aP'],
        c['max_A_over_S'], c['max_aP_over_S'], c['max_obs_diff_over_S'], c['max_uR_over_S']))
for k, v in out['producer_criterion4_by_part_event_chart'].items():
    print('crit4', k, v)
