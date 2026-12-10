"""C1: public eight-graph values (D151 Vg_A, D160 Vg_B, D130 VH_A, D128 VH_B; metric, long) by my code path."""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import setup as S, unc
pub = json.load(open(os.path.join(S.EIGHT, 'results.json')))['results']
out = dict(check='C1', rule='|mine - pub| <= max(3 (delta_mine + delta_pub), 1e-9 max_order |pub|), per Re and Im',
           compared=0, failed=0, rows=[])
for evn in S.EVENTS:
    for g in ('D151', 'D160', 'D130', 'D128'):
        for part in ('metric', 'long'):
            rec = unc.load(S.ROOT, g, evn, part)
            cen, dl, keys = unc.ladder(rec)
            pv = pub[evn]['raw_mu2=1']['%s %s' % (g, S.ABEL[g])]['CF_%s' % part]
            CF = 4 / 3
            mx = max(abs(complex(*pv[o][:2])) for o in pv) / CF
            worst = 0
            for o in ('-2', '-1', '0', '1'):
                p = [x / CF for x in pv[o]]
                for k, (mine, pubv, dm, dp) in enumerate(((cen[o].real, p[0], dl[o][0], p[2]), (cen[o].imag, p[1], dl[o][1], p[3]))):
                    tol = max(3 * (dm + dp), 1e-9 * mx)
                    ok = abs(mine - pubv) <= tol
                    out['compared'] += 1; out['failed'] += (not ok)
                    worst = max(worst, abs(mine - pubv) / mx)
                    out['rows'].append(dict(event=evn, graph=g, part=part, order=int(o), comp='Re' if k == 0 else 'Im',
                                            mine=mine, delta_mine=dm, pub=pubv, delta_pub=dp, tol=tol, ok=ok))
            print(evn, g, part, 'grids', keys[-3:], 'worst |diff|/max|pub| = %.2e' % worst)
out['passed'] = out['failed'] == 0
json.dump(out, open(os.path.join(S.ROOT, 'out', 'check_C1.json'), 'w'), indent=1)
print('C1 compared', out['compared'], 'failed', out['failed'])
