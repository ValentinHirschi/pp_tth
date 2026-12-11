import json, sys
d = json.load(open('out/c3-richardson-v2.json'))
summ = {}
for gk, r in d.items():
    g = gk.split('_')[0]; summ[g] = {}
    for k in ('-3', '-2', '-1', '0'):
        row = {}
        for c, ci in (('r', 0), ('i', 1)):
            A = r[k]['A3_recomputed'][ci]
            hot3 = 0; worst = []; nonmono = []
            for s, sd in r['sectors'].items():
                e = sd.get('%s_%s' % (k, c))
                if not e:
                    continue
                hot3 += e['three_last']
                if e['geo_tail'] == float('inf') or e['geo_tail'] != e['geo_tail']:
                    nonmono.append((s, e['steps']))
                worst.append((e['pow_tail'] / e['three_last'] if e['three_last'] > 0 else 0, s))
            row[c] = dict(allowance=A, hot_share=hot3 / A if A else None, nonhot_share=1 - hot3 / A if A else None,
                          pow_tail_hot=r[k]['sum_pow_tail_hot'][ci], non_monotone=nonmono)
        summ[g][k] = row
        print(g, k, ' '.join('%s: a=%.2e hot=%.0f%% powtail/3last=%.3f nonmono=%s' % (c, row[c]['allowance'], 100 * (row[c]['hot_share'] or 0),
              (row[c]['pow_tail_hot'] / (row[c]['hot_share'] * row[c]['allowance'])) if row[c]['hot_share'] else 0,
              [(s, ['%.1e' % x for x in st]) for s, st in row[c]['non_monotone']]) for c in 'ri'))
import os
fd = os.open(sys.argv[1], os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
os.fdopen(fd, 'w').write(json.dumps(summ, indent=1, default=float))
