"""C5 conventions (pre-registered).  (a) events; (b) chart transport inside the producer files; (c) relation inside the
producer files.  Runs with ../code/py (needs my events from the public common.py).
usage: ../code/py c5_conventions.py RD RUNS OUT.json"""
import sys, os, json, math
import numpy as np
RD, RUNS, OUT = sys.argv[1:4]
sys.path.insert(0, os.path.join(RD, 'code'))
import wp4common as W
C = W.C
sys.path.insert(0, os.path.join(RD, 'code'))
import importlib.util
spec = importlib.util.spec_from_file_location('cmp', os.path.join(RD, 'code', 'compare_c2.py'))
GAMMA_E = 0.57721566490153286061
out = {}
# (a)
mine = C.events()
ev = {}
for e, me in (('archived', 'archived500'), ('authors1tev', 'authors1tev')):
    for rev in ('fe34df3', 'eaeae84'):
        d = json.load(open(os.path.join(RD, 'inputs', 'c5', '%s-%s-point.json' % (rev, e))))
        P = np.array(d['momenta_GeV'], float)
        dm = float(np.max(np.abs(P - np.array(mine[me]['P'], float))))
        ev['%s|%s' % (e, rev)] = dict(max_abs_momentum_diff_GeV=dm, mt=d.get('mt_GeV'), mh=d.get('mh_GeV'),
                                     mine_mt=mine[me]['mt'], mine_mh=mine[me]['mh'],
                                     dmt=abs(d.get('mt_GeV') - mine[me]['mt']), dmh=abs(d.get('mh_GeV') - mine[me]['mh']))
out['a_events'] = dict(rows=ev, passed=all(v['max_abs_momentum_diff_GeV'] <= 1e-12 * 1000 and v['dmt'] <= 1e-9 and v['dmh'] <= 1e-9 for v in ev.values()))
# (b), (c)
ORD = list(range(-4, 1))
CA, TF = 3.0, 0.5


def taylor(f, n=8, rho=0.1, K=64):
    e = rho * np.exp(2j * np.pi * (np.arange(K) + 0.5) / K)
    v = np.array([f(x) for x in e])
    return [complex(np.mean(v * e ** (-k))) for k in range(n)]


def cfac(bub):
    c = lambda e: -2 * (2 - 2 * e) / (3 - 2 * e)
    g = {'gluon loop': lambda e: (6 * (4 - 2 * e) - 5) / (4 * (3 - 2 * e)), 'ghost loop': lambda e: 1 / (4 * (3 - 2 * e))}[bub]
    l = {'gluon loop': lambda e: (7 * (4 - 2 * e) - 6) / (4 * (3 - 2 * e)), 'ghost loop': lambda e: -(2 - 2 * e) / (4 * (3 - 2 * e))}[bub]
    return taylor(lambda e: CA / TF * g(e) / c(e)), taylor(lambda e: CA / TF * l(e) / c(e))


def mul(s, t):
    return {n: sum(t[k] * s.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


def transport(s, l):
    return {n: sum(l ** k / math.factorial(k) * s.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


worst_b = (0, None); worst_c = (0, None); nb = nc = 0
ZERO = []
hosts = sorted(set(f.split('-')[0] for f in os.listdir(RUNS) if f.endswith('-highres.json')))
for h in hosts:
    d = json.load(open(os.path.join(RUNS, h + '-highres.json')))
    for e in ('archived', 'authors1tev'):
        mt = 173.3 if e == 'archived' else 175.0
        V = d[e]['methods']['A-reduced']['values']
        get = lambda bub, ch, part: {o: complex(a, b) for o, a, b in zip(V[bub]['%s|%s' % (e, ch)][part]['orders'],
                                                                      V[bub]['%s|%s' % (e, ch)][part]['two_re'],
                                                                      V[bub]['%s|%s' % (e, ch)][part]['two_im'])}
        for bub in V:
            for part in ('graph', 'metric', 'longitudinal'):
                base = get(bub, 'mu2=1|raw', part)
                for ch, l in (('mu2=1|exp', 2 * GAMMA_E), ('mu=mt|raw', 2 * math.log(mt * mt)), ('mu=mt|exp', 2 * math.log(mt * mt) + 2 * GAMMA_E)):
                    tgt = get(bub, ch, part)
                    S = max(abs(tgt[o]) for o in ORD)
                    tr = transport(base, l)
                    if S == 0:
                        ZERO.append((h, e, bub, part, ch)); S = 1.0
                    r = max(abs(tr[o] - tgt[o]) for o in ORD) / S
                    nb += 1
                    if r > worst_b[0]:
                        worst_b = (r, (h, e, bub, part, ch))
            # graph = metric + longitudinal
            for ch in ('mu2=1|raw', 'mu=mt|exp'):
                g_ = get(bub, ch, 'graph'); m_ = get(bub, ch, 'metric'); l_ = get(bub, ch, 'longitudinal')
                S = max(abs(g_[o]) for o in ORD) or 1.0
                r = max(abs(g_[o] - m_[o] - l_[o]) for o in ORD) / S
                nb += 1
                if r > worst_b[0]:
                    worst_b = (r, (h, e, bub, 'graph=metric+long', ch))
        for bub in ('ghost loop', 'gluon loop'):
            cg, cl = cfac(bub)
            for ch in ('mu2=1|raw', 'mu=mt|exp'):
                qm = get('light-quark loop', ch, 'metric'); ql = get('light-quark loop', ch, 'longitudinal')
                for part, pred in (('metric', mul(qm, cg)), ('longitudinal', mul(ql, cl))):
                    tgt = get(bub, ch, part)
                    S = max(abs(tgt[o]) for o in ORD) or 1.0
                    r = max(abs(pred[o] - tgt[o]) for o in ORD) / S
                    nc += 1
                    if r > worst_c[0]:
                        worst_c = (r, (h, e, bub, part, ch))
out['b_charts'] = dict(identically_zero_series=ZERO, hosts=len(hosts), comparisons=nb, worst=worst_b[0], worst_at=worst_b[1], passed=worst_b[0] <= 1e-12)
out['c_relation'] = dict(comparisons=nc, worst=worst_c[0], worst_at=worst_c[1], passed=worst_c[0] <= 1e-12,
                         coefficients='my sympy derivation (bubble_coeffs.py, all_agree) = producer README table')
print(json.dumps(out, indent=1))
with open(OUT, 'x') as f:
    json.dump(out, f, indent=1)
