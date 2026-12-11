# Verification only (no value production): compares the frozen blind Rust values with the producer file,
# the released metric parts (origin/main), the public Ward partners, and computes the supported allowances
# exactly as pre-registered in prereg/PREREGISTRATION.md.  Run: python -B src/verify.py
import json, gzip, math, sys

ROOT = '.'
G = ['D0431', 'D0432']
EV = ['archived500', 'authors1tev']
CH = ['raw_mu2=1', 'raw_mu=mt', 'exp_mu2=1', 'exp_mu=mt']
CO = ['c_AB', 'c_BA', 'c_d', 'full']
OR = ['-3', '-2', '-1', '0', '1']
EG = 0.5772156649015329
MT = {'archived500': 173.3, 'authors1tev': 175.00000000000017}


def L(ev, ch):
    lm = 2 * math.log(MT[ev] ** 2)
    return {'raw_mu2=1': 0.0, 'raw_mu=mt': lm, 'exp_mu2=1': 2 * EG, 'exp_mu=mt': lm + 2 * EG}[ch]


def transport_abs(a_raw, l):
    out = []
    for n in range(5):
        s, f = 0.0, 1.0
        for k in range(n + 1):
            if k:
                f *= abs(l) / k
            s += f * a_raw[n - k]
        out.append(s)
    return out


def load(path):
    return json.load(gzip.open(path) if path.endswith('.gz') else open(path))


def classify(d, S, n):
    if S == 0:
        return 'AGREE' if d == 0 else 'FAIL'
    r = d / S
    if n <= 0:
        return 'AGREE' if r <= 1e-9 else ('FAIL' if r > 1e-6 else 'MARGINAL')
    return 'AGREE' if r <= 1e-8 else ('FAIL' if r > 1e-5 else 'MARGINAL')


def tol(S, n):
    return (1e-9 if n <= 0 else 1e-8) * S


def main(mine_path='blind/mine_long_frozen.json', tag='blind'):
    M = load(mine_path)['graphs']
    P = load('inputs/producer_wp3_stage1_D0431_D0432.json')['graphs']
    REL = load('inputs/release_stage1_results.json')['graphs']
    rows = []
    out = {'tag': tag}

    def p(g, ev, ch, co, part, o):
        e = P[g]['events'][ev][ch][co][part][o]
        return complex(e['re'], e['im']), e['allowance_internal'], e

    def m(g, ev, ch, co, o):
        e = M[g][ev][ch][co][OR.index(o)]
        return complex(e[0], e[1]), e[2]

    def rel(g, ev, ch, co, o):
        e = REL[g + ' [gg-two_loop_born-1]']['values'][ev][ch][co]['metric'][o]
        return complex(e[0], e[1]), math.hypot(e[2], e[3]), e

    # ---------------- C1 long + C4 long allowances, C3 checks, total
    c1 = []
    c3a_worst_ulps = 0.0
    c3a_viol = 0
    c3b_mismatch = []
    zero_checks = {'metric_P': 0, 'long_P': 0, 'total_P': 0, 'metric_released': 0, 'nonzero': []}
    allow = {}
    crit4_prod = []
    for g in G:
        for ev in EV:
            # series scales
            for co in CO:
                A_long_raw = None
                A_tot_raw = None
                aP_raw = {}
                for ch in CH:
                    l = L(ev, ch)
                    SP = max(abs(p(g, ev, ch, co, 'long', o)[0]) for o in OR[1:])
                    SM = max(abs(m(g, ev, ch, co, o)[0]) for o in OR[1:])
                    S = max(SP, SM)
                    ST = max(abs(p(g, ev, ch, co, 'total', o)[0]) for o in OR[1:])
                    # long
                    dl, ul, aPl = [], [], []
                    dt, aPt, Amet = [], [], []
                    for i, o in enumerate(OR):
                        n = int(o)
                        pv, aP, _ = p(g, ev, ch, co, 'long', o)
                        mv, u = m(g, ev, ch, co, o)
                        d = abs(pv - mv)
                        dl.append(d); ul.append(u); aPl.append(aP)
                        cls = classify(d, S, n)
                        c1.append({'graph': g, 'event': ev, 'chart': ch, 'component': co, 'order': n,
                                   'producer': [pv.real, pv.imag], 'mine': [mv.real, mv.imag], 'abs_diff': d,
                                   'S': S, 'diff_over_S': (d / S if S else 0.0), 'u_R': u, 'a_P': aP,
                                   'class': cls, 'within_producer_allowance': d <= aP + u})
                        # C3a metric + long = total in producer file
                        mP, aPm, em = p(g, ev, ch, co, 'metric', o)
                        tP, aPt_, et = p(g, ev, ch, co, 'total', o)
                        for comp in ('re', 'im'):
                            s = em[comp] + P[g]['events'][ev][ch][co]['long'][o][comp]
                            diff = abs(s - et[comp])
                            ulp = math.ulp(max(abs(em[comp]), abs(P[g]['events'][ev][ch][co]['long'][o][comp]), abs(et[comp]), 1e-300))
                            c3a_worst_ulps = max(c3a_worst_ulps, diff / ulp)
                            if diff > 4 * ulp:
                                c3a_viol += 1
                        # C3b released metric
                        rv, rA, er = rel(g, ev, ch, co, o)
                        if not (er[0] == em['re'] and er[1] == em['im']):
                            c3b_mismatch.append({'graph': g, 'event': ev, 'chart': ch, 'component': co, 'order': n,
                                                 'released': er[:2], 'producer': [em['re'], em['im']],
                                                 'abs_diff': abs(complex(*er[:2]) - mP)})
                        if co == 'c_d':
                            for nm, val in (('metric_P', mP), ('long_P', pv), ('total_P', tP), ('metric_released', rv)):
                                if val == 0:
                                    zero_checks[nm] += 1
                                else:
                                    zero_checks['nonzero'].append([nm, g, ev, ch, n, [val.real, val.imag]])
                        # total vs released metric + my long
                        d_t = abs(tP - (rv + mv))
                        dt.append(d_t); aPt.append(aPt_); Amet.append(rA)
                        rows.append({'graph': g, 'event': ev, 'chart': ch, 'component': co, 'order': n,
                                     'total_P': [tP.real, tP.imag], 'released_metric_plus_my_long': [(rv + mv).real, (rv + mv).imag],
                                     'abs_diff': d_t, 'S_total': ST, 'diff_over_S': (d_t / ST if ST else 0.0),
                                     'released_metric_allowance': rA, 'u_R': u,
                                     'class': classify(d_t, ST, n) if co != 'c_d' else ('AGREE' if d_t == 0 else 'FAIL'),
                                     'pass_c3c': d_t <= rA + u + tol(ST, n) if co != 'c_d' else d_t == 0})
                    # C4 allowances (long)
                    if co == 'c_d':
                        A_long = [0.0] * 5
                        A_tot = [0.0] * 5
                    else:
                        if ch == 'raw_mu2=1':
                            A_long = [max(aPl[i], dl[i] + ul[i]) for i in range(5)]
                            A_long_raw = A_long
                            aP_raw['long'] = aPl
                            aP_raw['total'] = aPt
                            A_tot = [max(aPt[i], Amet[i] + A_long[i], dt[i] + ul[i]) for i in range(5)]
                            A_tot_raw = A_tot
                        else:
                            T = transport_abs(A_long_raw, l)
                            A_long = [max(aPl[i], dl[i] + ul[i], T[i]) for i in range(5)]
                            TT = transport_abs(A_tot_raw, l)
                            A_tot = [max(aPt[i], Amet[i] + A_long[i], dt[i] + ul[i], TT[i]) for i in range(5)]
                            # producer's own criterion 4 on internal allowances
                            for part, aP in (('long', aPl), ('total', aPt)):
                                Tp = transport_abs(aP_raw[part], l)
                                for i in range(5):
                                    if aP[i] < Tp[i] * (1 - 1e-9):
                                        crit4_prod.append({'graph': g, 'event': ev, 'chart': ch, 'component': co, 'part': part,
                                                           'order': int(OR[i]), 'a_P': aP[i], 'transport_of_raw_a_P': Tp[i],
                                                           'factor': Tp[i] / aP[i] if aP[i] else float('inf')})
                    for part, A, aP, Ssc in (('long', A_long, aPl, S), ('total', A_tot, aPt, ST)):
                        for i in range(5):
                            allow[(g, ev, ch, co, part, int(OR[i]))] = {'A_supported': A[i], 'a_P': aP[i], 'S': Ssc,
                                                                       'understated': A[i] > aP[i] * (1 + 1e-12) and A[i] > 0,
                                                                       'factor': (A[i] / aP[i]) if aP[i] > 0 else (float('inf') if A[i] > 0 else 1.0)}
    out['C1_long'] = c1
    out['C3c_total'] = rows
    out['C3a'] = {'violations_gt_4ulp': c3a_viol, 'worst_in_ulps': c3a_worst_ulps, 'entries': 2 * 2 * 4 * 4 * 5 * 2}
    out['C3b_released_metric_mismatch'] = c3b_mismatch
    out['zero_checks'] = zero_checks
    out['crit4_producer_internal'] = crit4_prod
    out['allow'] = [{'graph': k[0], 'event': k[1], 'chart': k[2], 'component': k[3], 'part': k[4], 'order': k[5], **v}
                    for k, v in allow.items()]
    return out


def ward(mine_path='blind/mine_long_frozen.json'):
    M = load(mine_path)['graphs']
    P = load('inputs/producer_wp3_stage1_D0431_D0432.json')['graphs']
    NL = load('inputs/nl0-evaluations.json')['partners']
    BUB = load('inputs/bub54_values.json.gz')['graphs']
    SEm = load('evidence/se_s_mine.json')
    pairs = {'D0431': ('D0449', 'D0450'), 'D0432': ('D0443', 'D0444')}
    res = []
    for g, (vg, se) in pairs.items():
        for ev in EV:
            targets = {}
            for src in ('E2_central', 'B_central'):
                e = NL['gg:' + vg]['events'][ev][src]['long']
                targets['-Vg^L ' + vg + ' nl0 ' + src] = ([-complex(*e.get(o, (0.0, 0.0))) for o in OR], [0.0] * 5)
            for src in ('SE2F1', 'E2_central', 'B_central'):
                e = NL['gg:' + se]['events'][ev][src]['long']
                targets['-SE^L/8 ' + se + ' nl0 ' + src] = ([-complex(*e.get(o, (0.0, 0.0))) / 8 for o in OR], [0.0] * 5)
            # my own SE (same code path; algebraic identity, consistency only)
            e = SEm[se + ' ' + ev]['long']
            targets['-SE^L/8 ' + se + ' mine (same code, identity)'] = ([-complex(*z) / 8 for z in e], [0.0] * 5)
            charts = ['raw_mu2=1']
            if ev == 'archived500':
                charts = CH
            for ch in charts:
                tg = dict(targets) if ch == 'raw_mu2=1' else {}
                if ev == 'archived500':
                    b = BUB[vg]['charts'][ch]['long']
                    tg['-Vg^L ' + vg + ' BUB54 public'] = ([-complex(b[o][0], b[o][1]) for o in OR], [math.hypot(b[o][2], b[o][3]) for o in OR])
                mine = [complex(*M[g][ev][ch]['full'][i][:2]) for i in range(5)]
                uR = [M[g][ev][ch]['full'][i][2] for i in range(5)]
                prod = [complex(P[g]['events'][ev][ch]['full']['long'][o]['re'], P[g]['events'][ev][ch]['full']['long'][o]['im']) for o in OR]
                for name, (t, dt) in tg.items():
                    S = max(abs(x) for x in t[1:])
                    for who, vals in (('mine', mine), ('producer', prod)):
                        worst = 0.0
                        ok = True
                        per = []
                        for i, o in enumerate(OR):
                            n = int(o)
                            d = abs(vals[i] - t[i])
                            thr = max(tol(S, n), dt[i] + (uR[i] if who == 'mine' else 0.0))
                            if n >= -2 and d > thr:
                                ok = False
                            if n >= -2:
                                worst = max(worst, d / S)
                            per.append(d / S)
                        res.append({'graph': g, 'event': ev, 'chart': ch, 'target': name, 'who': who,
                                    'worst_diff_over_S_eps-2..1': worst, 'per_order_diff_over_S': per, 'PASS': ok})
    # my SE metric vs public SE metric (geometry/colour check on the exact s-channel diagram)
    extra = []
    for se in ('D0450', 'D0444'):
        for ev in EV:
            for part in ('metric', 'long'):
                mine = [complex(*z) for z in SEm[se + ' ' + ev][part]]
                for src in ('SE2F1', 'E2_central'):
                    e = NL['gg:' + se]['events'][ev][src][part]
                    t = [complex(*e.get(o, (0.0, 0.0))) for o in OR]
                    S = max(abs(x) for x in t[1:])
                    extra.append({'graph': se, 'event': ev, 'part': part, 'source': src,
                                  'worst_diff_over_S_eps-2..1': max(abs(a - b) / S for a, b in zip(mine[1:], t[1:]))})
    return res, extra


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'main'
    if mode == 'main':
        o = main()
        w, extra = ward()
        o['C2_ward'] = w
        o['se_s_channel_metric_long_vs_public'] = extra
        json.dump(o, open('evidence/compare.json', 'w'), indent=1)
        print('written evidence/compare.json')
    else:  # negative controls: mine_path tag
        o = main(sys.argv[2], mode)
        w, _ = ward(sys.argv[2])
        o['C2_ward'] = w
        json.dump(o, open('evidence/compare_%s.json' % mode, 'w'), indent=1)
        print('written evidence/compare_%s.json' % mode)
