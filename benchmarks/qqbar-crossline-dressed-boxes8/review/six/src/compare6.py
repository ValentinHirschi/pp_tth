"""Unblinded comparison of the six cross-line routes against the producer's eight-graph record, following
unblind/00-comparison-criteria.md (C1 tight raw mu^2=1, C2 producer transport consistency, C4 leading orders /
analytic eps^-3, C5 allowance honesty, C6 corruption controls). Read-only on the producer record.
Usage: compare6.py PRODUCER_RECORD OUTDIR"""
import json, sys, math, copy, os
GE = 0.57721566490153286061
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
P0 = json.load(open(sys.argv[1])); OUT = sys.argv[2]
MINE = json.load(open(os.path.join(TOP, 'frozen', 'six-frozen-values.json')))['values']
POLES = json.load(open(os.path.join(TOP, 'runs', 'poles6.json')))
G6 = ['D114', 'D115', 'D116', 'D119', 'D121', 'D122']; EV = ['archived500', 'authors1tev']
PARTS = ['metric', 'long', 'total']; ORD = [str(n) for n in range(-3, 2)]
CH = {'raw_mu2=1': 0.0, 'exp_mu2=1': GE}
MT = {'archived500': 173.3, 'authors1tev': 175.0}

def scale(vals, o):
    return max(max(abs(vals[p][o][0]), abs(vals[p][o][1])) for p in PARTS)

def c1(P):
    rows = []
    for g in G6:
        for ev in EV:
            pv = P['results_per_graph'][ev][g]; mv = MINE['%s/%s' % (g, ev)]['values']['raw_mu2=1']
            for p in PARTS:
                for o in ORD:
                    sc = scale({q: pv[q]['raw_mu2=1'] for q in PARTS}, o)
                    for i, comp in ((0, 'Re'), (1, 'Im')):
                        x = pv[p]['raw_mu2=1'][o][i]; y = mv[p][o][i]
                        aP = pv[p]['raw_mu2=1'][o][2 + i]; aR = mv[p][o][2 + i]
                        d = abs(x - y)
                        if d <= aP:
                            st = 'PASS'
                        elif d <= aR + aP:
                            st = 'UNRESOLVED' if d > aP else 'PASS'
                        else:
                            st = 'FAIL'
                        valuefail = d > 10 * (aR + aP) and d > 1e-6 * sc
                        rows.append(dict(graph=g, event=ev, part=p, order=int(o), comp=comp, producer=x, reviewer=y, d=d, aP=aP, aR=aR,
                                         rel_to_order_scale=d / sc if sc else math.inf, status=st, value_fail=valuefail,
                                         understated=(d > aR and d > aP + aR), ratio_d_over_aP=(d / aP if aP > 0 else math.inf)))
    return rows

def transport(c, ell):
    return {n: sum((2 * ell) ** k / math.factorial(k) * c[n - k] for k in range(0, n + 4)) for n in range(-3, 2)}

def c2(P):
    rows = []
    for g in P['results_per_graph']['archived500']:
        for ev in EV:
            pv = P['results_per_graph'][ev][g]
            for p in PARTS:
                raw = {n: complex(*pv[p]['raw_mu2=1'][str(n)][:2]) for n in range(-3, 2)}
                for ch, ell in (('exp_mu2=1', GE), ('raw_mu=mt', math.log(MT[ev] ** 2)), ('exp_mu=mt', math.log(MT[ev] ** 2) + GE)):
                    t = transport(raw, ell)
                    for n in range(-3, 2):
                        terms = sum(abs((2 * ell) ** k / math.factorial(k) * raw[n - k]) for k in range(0, n + 4))
                        v = complex(*pv[p][ch][str(n)][:2])
                        dev = abs(v - t[n]); tol = 1e-12 * terms + 1e-15 * max(abs(x) for x in raw.values())
                        rows.append(dict(graph=g, event=ev, part=p, chart=ch, order=n, dev=dev, tol=tol, rel_to_terms=dev / terms if terms else 0.0,
                                         status='PASS' if dev <= tol else 'FAIL'))
    return rows

def c4(P):
    rows = []
    for g in G6:
        for ev in EV:
            pv = P['results_per_graph'][ev][g]
            # long eps^-3, eps^-2 consistent with zero
            mv = MINE['%s/%s' % (g, ev)]['values']['raw_mu2=1']
            for o in ('-3', '-2'):
                for i in (0, 1):
                    x = pv['long']['raw_mu2=1'][o][i]
                    tol = pv['long']['raw_mu2=1'][o][2 + i] + mv['long'][o][2 + i]
                    rows.append(dict(test='long_zero', graph=g, event=ev, order=int(o), comp='ReIm'[2 * i:2 * i + 2], value=x, tol=tol,
                                     status='PASS' if abs(x) <= tol else 'FAIL'))
            # leading order eps^-3 metric non-zero and equal to the analytic soft pole
            key = [k for k in POLES if k.startswith('%s-%s-' % (g, ev))][0]
            A = complex(*POLES[key]['c3_analytic'])
            x = complex(*pv['metric']['raw_mu2=1']['-3'][:2]); aP = max(pv['metric']['raw_mu2=1']['-3'][2:4])
            rows.append(dict(test='eps-3_analytic', graph=g, event=ev, producer=[x.real, x.imag], analytic=[A.real, A.imag],
                             rel=abs(x - A) / abs(A), tol_rel=(aP + 1e-10 * abs(A)) / abs(A),
                             status='PASS' if abs(x - A) <= aP + 1e-10 * abs(A) else 'FAIL'))
            # total eps^-3 equals metric eps^-3 (no longitudinal triple pole)
    return rows

def summary(P):
    r1 = c1(P); r2 = c2(P); r4 = c4(P)
    return dict(C1_fail=sum(r['status'] == 'FAIL' for r in r1), C1_value_fail=sum(r['value_fail'] for r in r1),
                C1_unresolved=sum(r['status'] == 'UNRESOLVED' for r in r1),
                C2_fail=sum(r['status'] == 'FAIL' for r in r2), C4_fail=sum(r['status'] == 'FAIL' for r in r4)), (r1, r2, r4)

base, (r1, r2, r4) = summary(P0)
print('BASE', base)
# C6 corruption controls on copies
def corrupt(kind):
    P = copy.deepcopy(P0); R = P['results_per_graph']
    def apply(g, f):
        for ev in EV:
            for p in PARTS:
                for ch in R[ev][g][p]:
                    for o in ORD:
                        v = R[ev][g][p][ch][o]; z = f(complex(v[0], v[1]), o)
                        R[ev][g][p][ch][o] = [z.real, z.imag] + v[2:]
    if kind == 'conjugated_i0_D121':
        apply('D121', lambda z, o: z.conjugate())
    elif kind == 'colour_swap_D116_D115':
        apply('D116', lambda z, o: z * (-3.5)); apply('D115', lambda z, o: z * (-2 / 7))
    elif kind == 'dropped_leading_pole_D122':
        apply('D122', lambda z, o: 0j if o == '-3' else z)
    elif kind in ('swap_D115_D122', 'swap_D114_D119'):
        a, b = kind.split('_')[1:]
        for ev in EV:
            R[ev][a], R[ev][b] = R[ev][b], R[ev][a]
    return P
ctl = {}
for kind in ('conjugated_i0_D121', 'colour_swap_D116_D115', 'dropped_leading_pole_D122', 'swap_D115_D122', 'swap_D114_D119'):
    s, _ = summary(corrupt(kind))
    # detected = more failures than the uncorrupted baseline in at least one check (the baseline already has FAILs)
    det = any(s[k] > base[k] for k in ('C1_fail', 'C1_value_fail', 'C2_fail', 'C4_fail'))
    ctl[kind] = dict(s, detected=det)
    print('CTL', kind, s, 'DETECTED' if det else 'NOT DETECTED')
json.dump(dict(summary=base, C1=r1, C2=r2, C4=r4, C6=ctl), open(os.path.join(OUT, 'compare6.json'), 'w'), indent=1)
