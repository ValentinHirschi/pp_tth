"""C2 comparison for the raised setting (added after seeing data; V2 remedy): 'raised' replaces 'nominal', u_C = |raised - variation|.
Original docstring: C2 comparison (pre-registered rules).  Mine: out/<set>/<HOST>-<event>-{nominal,variation}.json (raw mu^2 = 1 Laurent
coefficients of the light-quark host, metric and longitudinal, per colour component and full colour).  Producer:
runs/<HOST>-highres.json, methods['A-reduced'].values (primary), read from my clone at fe34df3.
Bubbles: light-quark (factor 1), ghost and gluon via V[X] = (C_A/T_F)[(cg_X/c) V^metric + (cL_X/c) V^long] with my
derived coefficients (bubble_coeffs.py output), multiplied as Laurent x Taylor series.  Charts by exp(l eps).
usage: python3 -I -B compare_c2.py RD CLONE_RUNS MILESTONE OUT.json HOST[,HOST..] [SET]
"""
import json, sys, os, math, cmath
import numpy as np

RD, RUNS, MS, OUT, HOSTS = sys.argv[1:6]
SET = sys.argv[6] if len(sys.argv) > 6 else 'core'
HOSTS = HOSTS.split(',')
GAMMA_E = 0.57721566490153286061
EVMAP = {'archived': 'archived500', 'authors1tev': 'authors1tev'}
CHARTS = {'mu2=1|raw': (False, False), 'mu2=1|exp': (False, True), 'mu=mt|raw': (True, False), 'mu=mt|exp': (True, True)}
ORD = list(range(-4, 1))
CA, TF = 3.0, 0.5


def taylor(f, n=8, rho=0.1, K=64):
    e = rho * np.exp(2j * np.pi * (np.arange(K) + 0.5) / K)
    v = np.array([f(x) for x in e])
    return [complex(np.mean(v * e ** (-k))) for k in range(n)]


def coefs(bub):
    def c(eps):
        D = 4 - 2 * eps
        return -2 * (D - 2) / (D - 1)
    tab = {'gluon loop': (lambda e: (6 * (4 - 2 * e) - 5) / (4 * (3 - 2 * e)), lambda e: (7 * (4 - 2 * e) - 6) / (4 * (3 - 2 * e))),
           'ghost loop': (lambda e: 1 / (4 * (3 - 2 * e)), lambda e: -(2 - 2 * e) / (4 * (3 - 2 * e)))}
    if bub == 'light-quark loop':
        return [1] + [0] * 7, [1] + [0] * 7
    g, l = tab[bub]
    return (taylor(lambda e: CA / TF * g(e) / c(e)), taylor(lambda e: CA / TF * l(e) / c(e)))


def mul(series, tay):
    """series {n: complex} for n >= -4; tay [t0, t1, ..]"""
    return {n: sum(tay[k] * series.get(n - k, 0) for k in range(0, n + 5) if k < len(tay)) for n in range(-4, 4)}


def transport(series, l):
    return {n: sum(l ** k / math.factorial(k) * series.get(n - k, 0) for k in range(0, n + 5)) for n in range(-4, 4)}


def mine(host, ev, setting):
    p = os.path.join(RD, 'out', 'raised' if setting == 'raised' else SET, '%s-%s-%s.json' % (host, EVMAP[ev], setting))
    d = json.load(open(p))
    raw = {}
    for part in ('metric', 'long'):
        raw[part] = {int(n): complex(*v) for n, v in d['parts'][part]['full'].items()}
    return d, raw


def mine_values(raw, bub, mt):
    cg, cl = coefs(bub)
    met = mul(raw['metric'], cg); lon = mul(raw['long'], cl)
    out = {}
    for ch, (mu, ex) in CHARTS.items():
        l = (2 * math.log(mt * mt) if mu else 0.0) + (2 * GAMMA_E if ex else 0.0)
        m_ = transport(met, l); l_ = transport(lon, l)
        out[ch] = {'metric': m_, 'longitudinal': l_, 'graph': {n: m_[n] + l_[n] for n in m_}}
    return out


def producer(host, ev, method='A-reduced', kind='highres'):
    d = json.load(open(os.path.join(RUNS, '%s-%s.json' % (host, kind))))
    v = d[ev]['methods'][method]['values']
    out = {}
    for bub, charts in v.items():
        out[bub] = {}
        for key, parts in charts.items():
            ch = key.split('|', 1)[1]
            out[bub][ch] = {p: {o: complex(a, b) for o, a, b in zip(s['orders'], s['two_re'], s['two_im'])}
                            for p, s in parts.items()}
    return out


ms = json.load(open(MS))
uLL = {g['graph']: g['uncertainty_relative_to_max_coefficient'] for g in ms['graphs']}
ginfo = {g['graph']: g for g in ms['graphs']}
host_graphs = {}
for g in ms['graphs']:
    host_graphs.setdefault(g['host'], {})[g['bubble']] = g['graph']

res = {'hosts': {}, 'graphs': {}}
for host in HOSTS:
    mt = {}
    per = {}
    for ev in ('archived', 'authors1tev'):
        dn, rn = mine(host, ev, 'raised')
        dv, rv = mine(host, ev, 'variation')
        mtv = 173.3 if ev == 'archived' else 175.0
        P = producer(host, ev)
        others = {}
        for meth in ('A-direct', 'B-reduced'):
            try:
                others[meth] = producer(host, ev, meth)
            except KeyError:
                pass
        for bub, gname in host_graphs[host].items():
            vn = mine_values(rn, bub, mtv); vv = mine_values(rv, bub, mtv)
            for ch in CHARTS:
                for part in ('graph', 'metric', 'longitudinal'):
                    pr = P[bub][ch][part]
                    S = max(abs(pr[o]) for o in ORD)
                    S_from_graph = False
                    if S == 0:          # producer series identically zero: scale by the graph part (disclosed)
                        S = max(abs(P[bub][ch]['graph'][o]) for o in ORD); S_from_graph = True
                    d = max(abs(vn[ch][part][o] - pr[o]) for o in ORD) / S
                    uC = max(max(abs(vn[ch][part][o] - vv[ch][part][o]) for o in ORD) / S, 1e-12)
                    dv_ = max(abs(vv[ch][part][o] - pr[o]) for o in ORD) / S
                    dO = {m: max(abs(vn[ch][part][o] - others[m][bub][ch][part][o]) for o in ORD) / S
                          for m in others if bub in others[m]}
                    # sign test: leading nonzero order of the producer
                    lead = next((o for o in ORD if abs(pr[o]) > 1e-6 * S), None)
                    ratio = (vn[ch][part][lead] / pr[lead]) if lead is not None else complex(1, 0)
                    key = (gname, ev, ch, part)
                    per.setdefault(gname, []).append(dict(event=ev, chart=ch, part=part, S=S, S_from_graph_part=S_from_graph, d=d, d_variation=dv_, uC=uC,
                                                          d_other_methods=dO, lead_order=lead,
                                                          lead_ratio=[ratio.real, ratio.imag],
                                                          mine={str(o): [vn[ch][part][o].real, vn[ch][part][o].imag] for o in ORD},
                                                          producer={str(o): [pr[o].real, pr[o].imag] for o in ORD}))
    for gname, rows in per.items():
        dmax = max(r['d'] for r in rows); uC = max(r['uC'] for r in rows)
        u = uLL[gname]
        T = 3 * (u + uC) + 1e-10
        sign_ok = all(abs(r['lead_ratio'][0] - 1) < 1e-3 and abs(r['lead_ratio'][1]) < 1e-3 for r in rows)
        if not sign_ok or dmax > max(T, 1e-6):
            verdict = 'FAIL'
        elif dmax <= T:
            verdict = 'PASS'
        else:
            verdict = 'CONSISTENT-UNDERSTATED'
        worst = max(rows, key=lambda r: r['d'])
        res['graphs'][gname] = dict(host=host, bubble=ginfo[gname]['bubble'], cross=ginfo[gname]['cross_family'],
                                    fixed=ginfo[gname]['fixed_family'], metric_routes=ginfo[gname]['metric_part'],
                                    long_routes=ginfo[gname]['longitudinal_part'], u_LL=u, u_C=uC, d_max=dmax, T=T,
                                    sign_ok=sign_ok, verdict=verdict,
                                    worst=dict((k, worst[k]) for k in ('event', 'chart', 'part', 'd', 'S', 'lead_order')),
                                    d_max_by_part={p: max(r['d'] for r in rows if r['part'] == p) for p in ('graph', 'metric', 'longitudinal')},
                                    d_max_by_event={e: max(r['d'] for r in rows if r['event'] == e) for e in ('archived', 'authors1tev')},
                                    d_vs_other_methods={m: max(r['d_other_methods'].get(m, 0) for r in rows) for m in ('A-direct', 'B-reduced')},
                                    rows=rows)
        print('%-6s %-17s %-12s u_LL %.1e u_C %.1e d_max %.2e T %.1e sign %s %s worst %s' % (
            gname, ginfo[gname]['bubble'], ginfo[gname]['cross_family'], u, uC, dmax, T, sign_ok, verdict,
            (worst['event'], worst['chart'], worst['part'])))
with open(OUT, 'x') as f:
    json.dump(res, f, indent=1)
