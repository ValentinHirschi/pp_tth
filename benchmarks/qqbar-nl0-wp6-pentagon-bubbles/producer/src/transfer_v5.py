"""v5 Part A: the 8 q qbar n_l^0 WP6 relation transfers on the RELEASED D107-D110 values (PREREGISTRATION-v5.md).
The only value-producing arithmetic is the WP5 batch-A relation, per part, with transfer_nl0.RHO and HOST (imported
unchanged):  V_X^P[n] = C_Q sum_j rho_P[j] V_Q^P[n-j],  a_X^P[n] = |C_Q| sum_j |rho_P[j]| a_Q^P[n-j],
P in {metric, longW}; total = metric + longW, allowances added linearly; values carry colour (as WP5 batch A).
Checks: A0 inputs (released == handoff values used in the pilot), A1 rho == public expressions, A2 host identity per
pair, A3 the relation against the public massless-host package where both sides are computed independently, and the
negative controls NA1-NA4.
Usage (uv python with sympy): python -B transfer_v5.py HANDOFF.json GROUPED_OUT_DIR OUT.json"""
import copy, csv, json, os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
W6 = os.path.dirname(HERE)
V5 = os.path.join(W6, 'runs', 'v5')
sys.path.insert(0, HERE)
from transfer_nl0 import RHO, HOST          # noqa: E402  (unchanged; cited by the pilot record)

ORD = [-3, -2, -1, 0]
PART = {'metric': 'metric', 'longW': 'longW'}


def transfer(VQ, col, rho):
    """VQ: {n: [Re, Im, aRe, aIm]} colour stripped -> {n: [Re, Im, aRe, aIm]} with colour"""
    out = {}
    for n in ORD:
        v, a = [0.0, 0.0], [0.0, 0.0]
        for j in range(0, n + 4):
            x = VQ.get(n - j)
            if x is None:
                continue
            r = float(rho[j]) * col
            v[0] += r * x[0]; v[1] += r * x[1]
            a[0] += abs(r) * x[2]; a[1] += abs(r) * x[3]
        out[n] = [v[0], v[1], a[0], a[1]]
    return out


def a0(rel, hand):
    diffs, allow_changed = [], []
    for g in ('D107', 'D108', 'D109', 'D110'):
        if rel[g]['colour'] != hand[g]['colour']:
            diffs.append((g, 'colour'))
        for o in map(str, ORD):
            for c in ('metric', 'longW', 'total', 'total_with_colour'):
                x, y = rel[g]['orders'][o][c], hand[g]['orders'][o][c]
                if x[:2] != y[:2]:
                    diffs.append((g, o, c, 'value'))
                if x[2:] != y[2:]:
                    allow_changed.append((g, o, c))
    f1 = [(g, '-3', 'longW') for g in ('D107', 'D108', 'D109', 'D110')]
    return dict(value_differences=diffs, allowance_changes=allow_changed,
                ok=(not diffs) and sorted(allow_changed) == sorted(f1))


def a1(conv):
    e = sp.Symbol('eps')
    pub = {'gluon': conv['rho']['gluon loop'], 'ghost': conv['rho']['ghost loop']}
    res, ok = {}, True
    for kind in ('gluon', 'ghost'):
        for P, key in (('metric', 'rho_g'), ('longW', 'rho_L')):
            ser = sp.series(sp.sympify(pub[kind][key], locals={'eps': e}), e, 0, 6).removeO()
            coeffs = [F(str(sp.Rational(ser.coeff(e, k)))) for k in range(6)]
            same = coeffs == list(RHO[kind][P])
            ok &= same
            res['%s_%s' % (kind, P)] = dict(public=pub[kind][key], equal_through_eps5=same)
    brst = all(RHO['gluon']['metric'][k] + RHO['ghost']['metric'][k] == RHO['gluon']['longW'][k] + RHO['ghost']['longW'][k] for k in range(6))
    return dict(per_rho=res, brst_sum_equal=brst, ok=bool(ok and brst))


def a2(gdir, names):
    ids = [l.strip() for l in open(os.path.join(gdir, 'wp', 'WP6.ids')) if l.strip()]
    rows = {r['id']: r for r in csv.DictReader(open(os.path.join(gdir, 'graph-plan.tsv')), delimiter='\t')}
    byname = {rows[i]['name']: i for i in ids}
    H = {}
    for l in open(os.path.join(gdir, 'hosts.jsonl')):
        h = json.loads(l)
        H[h['id']] = h
    out, ok = {}, True
    for x, (q, kind) in HOST.items():
        hx, hq = H[byname[x]], H[byname[q]]
        cyc = lambda h: [(c['ptype'], c['dressed'], c['mass']) for c in h['host_cycle']]

        def cyc_eq(a, b):          # AMENDMENT-v5-1: interleaved (leg, edge) cyclic sequence up to rotation and reversal
            sa = [y for l, e in zip(a['host_legs'], cyc(a)) for y in (('leg', l), ('edge', e))]
            sb = [y for l, e in zip(b['host_legs'], cyc(b)) for y in (('leg', l), ('edge', e))]
            n = len(sb)
            cands = [sb[i:] + sb[:i] for i in range(n)]
            rb = sb[::-1]
            cands += [rb[i:] + rb[:i] for i in range(n)]
            return len(sa) == n and sa in cands
        c = dict(id_X=byname[x], id_Q=byname[q], bubble_X=hx['bubble'], bubble_Q=hq['bubble'],
                 same_fixed_marked=hx['id_fixed_marked'] == hq['id_fixed_marked'], same_partner_key=hx['partner_key'] == hq['partner_key'],
                 same_host_props=hx['host_props'] == hq['host_props'],
                 same_tree=hx['tree'] == hq['tree'], cycle_and_legs_as_listed=(cyc(hx) == cyc(hq) and hx['host_legs'] == hq['host_legs']),
                 same_cycle_up_to_rotation_reversal=cyc_eq(hx, hq),
                 dressed_gluon_both=hx['dressed_line'] == 'g' and hq['dressed_line'] == 'g',
                 plan_partner=rows[byname[x]]['partner'].split()[0] == q)
        c['ok'] = all(v for k, v in c.items() if k.startswith(('same', 'dressed', 'plan')))
        ok &= c['ok']
        out[x] = c
    return dict(pairs=out, ok=bool(ok))


def a3(res, rho=RHO, swap=False, zero_long=False, eps0=False, both_zero_abs=1e-30):
    G = res['graphs']
    worst, n_cmp, fails, both_zero, per_graph = 0.0, 0, [], 0, {}
    for gid, g in G.items():
        if g.get('mode') != 'S+L' or g['bubble'] not in ('gluon loop', 'ghost loop'):
            continue
        kind = 'gluon' if g['bubble'] == 'gluon loop' else 'ghost'
        if swap:
            kind = 'ghost' if kind == 'gluon' else 'gluon'
        Q = G[g['partner']['id']]
        wg = 0.0
        for ch in res['charts']:
            for part, P in (('metric', 'metric'), ('longitudinal', 'longW')):
                r = list(rho[kind][P])
                if zero_long and P == 'longW':
                    r = [F(0)] * len(r)
                if eps0:
                    r = [r[0]] + [F(0)] * (len(r) - 1)
                X, Y = g['values'][ch][part], Q['values'][ch][part]
                uX, uQ = X['abs_uncertainty'], Y['abs_uncertainty']
                allx = [abs(v) for c in ('two_re', 'two_im') for v in X[c]] + [abs(v) for c in ('two_re', 'two_im') for v in Y[c]]
                if max(allx) <= both_zero_abs:
                    both_zero += 1
                    continue
                scale = max(abs(v) for c in ('two_re', 'two_im') for v in X[c])
                for c in ('two_re', 'two_im'):
                    for n in range(len(X[c])):
                        T = sum(float(r[j]) * Y[c][n - j] for j in range(n + 1))
                        al = uX + sum(abs(float(r[j])) for j in range(n + 1)) * uQ
                        d = abs(X[c][n] - T)
                        n_cmp += 1
                        wg = max(wg, d / scale if scale else 0.0)
                        if d > al:
                            fails.append((g['name'], gid[:8], ch, part, c, res['orders'][n]))
        per_graph['%s %s' % (g['name'], gid[:8])] = dict(channel=g['channel'], bubble=g['bubble'], partner=g['partner']['name'], worst_rel_to_max=wg)
        worst = max(worst, wg)
    qq_fail = sorted({f[0] for f in fails if G[[k for k in G if k.startswith(f[1])][0]]['channel'] == 'qqbar'})
    return dict(compared=n_cmp, fails=len(fails), first_fails=fails[:5], both_zero_entries=both_zero, worst_rel_to_max=worst,
                qqbar_graphs_failing=qq_fail, per_graph=per_graph, ok=not fails)


def main(hand_path, gdir, out):
    rel = json.load(open(os.path.join(V5, 'release-values-c4f8872.json')))
    conv = json.load(open(os.path.join(V5, 'wp5-conventions-c4f8872.json')))
    mh = json.load(open(os.path.join(V5, 'massless-host-results-c4f8872.json')))
    hand = json.load(open(hand_path))['values_archived500']
    R = rel['graphs']
    chk = dict(A0=a0(R, hand), A1=a1(conv), A2=a2(gdir, list(HOST)), A3=a3(mh))
    pert = copy.deepcopy(R)
    pert['D109']['orders']['0']['metric'][0] *= 1 + 1e-6
    neg = dict(NA1_rho_swapped=a3(mh, swap=True), NA2_rho_L_zero=a3(mh, zero_long=True), NA3_rho_eps0_only=a3(mh, eps0=True),
               NA4_inputs_perturbed=a0(pert, hand))
    negs = {k: dict(failed_as_required=(not v['ok']) and (k == 'NA4_inputs_perturbed' or bool(v['qqbar_graphs_failing'])),
                    fails=v.get('fails'), qqbar_graphs_failing=v.get('qqbar_graphs_failing'), value_differences=v.get('value_differences'))
            for k, v in neg.items()}
    vals = {}
    for x, (q, kind) in HOST.items():
        col = R[q]['colour']
        parts = {P: transfer({int(o): R[q]['orders'][o][P] for o in R[q]['orders']}, col, RHO[kind][P]) for P in ('metric', 'longW')}
        tot = {n: [parts['metric'][n][i] + parts['longW'][n][i] for i in range(4)] for n in ORD}
        scale = max(max(abs(tot[n][0]), abs(tot[n][1])) for n in ORD)
        vals[x] = dict(host=q, host_stable_id=R[q]['stable_id'], bubble=kind + ' loop', host_colour=col,
                       values_with_colour={P: {str(n): parts[P][n] for n in ORD} for P in ('metric', 'longW')} | {'total': {str(n): tot[n] for n in ORD}},
                       total_allowance_rel_to_max_coefficient=max(max(tot[n][2], tot[n][3]) for n in ORD) / scale)
    # consistency with the pilot's transfer_nl0 output (handoff inputs): totals must agree to rounding
    pil = json.load(open(os.path.join(W6, 'runs', 'transfer-nl0-archived500.json')))['graphs']
    cons = max(abs(vals[x]['values_with_colour']['total'][o][i] - pil[x]['value_with_colour'][o][i]) / max(abs(pil[x]['value_with_colour'][o][i]), 1e-300)
               for x in vals for o in map(str, ORD) for i in (0, 1))
    rec = dict(checks=chk, negative_controls=negs, values=vals, consistency_with_pilot_transfer_max_rel=cons,
               ok_all=bool(all(c['ok'] for c in chk.values()) and all(v['failed_as_required'] for v in negs.values())))
    with open(out, 'x') as f:
        json.dump(rec, f, indent=1)
    print({k: v['ok'] for k, v in chk.items()}, {k: v['failed_as_required'] for k, v in negs.items()}, 'cons', cons)
    print('A3', {k: chk['A3'][k] for k in ('compared', 'fails', 'both_zero_entries', 'worst_rel_to_max')})
    for x, v in vals.items():
        print(x, v['host'], v['bubble'], '%.2e' % v['total_allowance_rel_to_max_coefficient'])


if __name__ == '__main__':
    main(*sys.argv[1:4])
