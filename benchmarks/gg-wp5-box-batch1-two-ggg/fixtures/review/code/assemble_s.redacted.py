# redacted copy (sha256 of the original: 813c6e6debd66c9825e6dd2a0654ba2ea9f7ee4b131b24c9ff0aebe829fe6ac5); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""Assembly of my per-graph values from the pySecDec host integrals (reviewer's own code; no producer input).
E_part = i * exp(+i pi N_nu) * J_psd   (numerator = i * fitted real polynomial; N_nu = 4+eps metric, 5+eps long)
light-quark piece (mu = mt chart, raw, GeV units):  V_q,part = i T_F c(D) G(eps) / (16 pi^2)^2 * mt^-2 * E_part
bubble X: V_X,part = tau_X,part(eps) * V_q,part,  tau_q = 1, tau_X = (C_A/T_F) (cg_X/c, cL_X/c)  (my WP3/WP4 relation)
charts: mu2=1 = exp(-2 ln(mt^2) eps) * (mu=mt);  exp = exp(2 gamma_E eps) * raw.
Errors: pySecDec error estimates (|complex|) propagated linearly with |coefficients|.
usage: assemble.py PSDDIR OUT.json HOST EVENT [CTRL]"""
import sys, os, json, math, cmath
import mpmath as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wp5num as N

mp.mp.dps = 30
GAMMA_E = 0.57721566490153286061
CA, TF = 3, mp.mpf(1) / 2
ORD = list(range(-4, 1))
BUBBLES = ('light-quark loop', 'ghost loop', 'gluon loop')
METRIC_ONLY = os.environ.get('METRIC_ONLY') == '1'   # two-ggg hosts: longitudinal package not integrated (CPU budget)


def laurent(f, nmin, nmax, rho=mp.mpf('0.1'), K=96):
    pts = [rho * mp.exp(2j * mp.pi * (k + mp.mpf(1) / 2) / K) for k in range(K)]
    vals = [f(e) for e in pts]
    return {n: complex(sum(v * e ** (-n) for v, e in zip(vals, pts)) / K) for n in range(nmin, nmax + 1)}


def cD(e):
    D = 4 - 2 * e
    return -2 * (D - 2) / (D - 1)


def G(e):
    return mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)


def tau(bub, part):
    if bub == 'light-quark loop':
        return lambda e: mp.mpf(1)
    D = lambda e: 4 - 2 * e
    co = {'gluon loop': (lambda e: (6 * D(e) - 5) / (4 * (D(e) - 1)), lambda e: (7 * D(e) - 6) / (4 * (D(e) - 1))),
          'ghost loop': (lambda e: 1 / (4 * (D(e) - 1)), lambda e: -(D(e) - 2) / (4 * (D(e) - 1)))}[bub]
    f = co[0] if part == 'metric' else co[1]
    return lambda e: CA / TF * f(e) / cD(e)


def mul(a, b, nmin=-4, nmax=1):
    """Laurent product; a, b dicts n -> complex"""
    return {n: sum(a[i] * b[n - i] for i in a if (n - i) in b) for n in range(nmin, nmax + 1)}


def mul_err(a, berr, nmin=-4, nmax=1):
    return {n: sum(abs(a[i]) * berr[n - i] for i in a if (n - i) in berr) for n in range(nmin, nmax + 1)}


def load_E(psddir, host, evn, part, ctrl):
    """(supplement copy of assemble.py) psddir: ':'-separated list of directories.  A control without its own long integral uses the nominal long
    piece (NC1b is applied to the metric part only; disclosed)."""
    cands = []
    for dd in psddir.split(':'):
        cands.append(os.path.join(dd, '%s_%s_%s%s.psd.json' % (host, evn, part, '' if ctrl is None else '_' + ctrl.replace('_long', ''))))
    for dd in psddir.split(':'):
        # supplement: CTRL_NOMINAL_PARTS lists parts for which a control uses the nominal integral (e.g. 'metric' for the
        # longitudinal-only flip ggg_flip_long, 'long' for ggg_mixed whose long numerator lies outside the package support)
        if ctrl is not None and part in os.environ.get('CTRL_NOMINAL_PARTS', 'long').split(','):
            cands.append(os.path.join(dd, '%s_%s_%s.psd.json' % (host, evn, part)))
    fn = [c for c in cands if os.path.exists(c)][0]
    d = json.load(open(fn))
    d['_file'] = fn
    J = {int(n): complex(*v) for n, v in d['J'].items()}
    Je = {int(n): abs(complex(*v)) for n, v in d['J_err'].items()}
    sgn = 1 if part == 'metric' else -1          # exp(i pi (4+eps)) = exp(i pi eps); exp(i pi (5+eps)) = -exp(i pi eps)
    ph = laurent(lambda e: 1j * sgn * mp.exp(1j * mp.pi * e), 0, 8)
    E = mul(ph, J, min(J), max(J)); Ee = mul_err(ph, Je, min(J), max(J))
    return E, Ee, d


def chart_transport(c, l):
    return {n: sum(l ** k / math.factorial(k) * c.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


def chart_err(c, l):
    return {n: sum(abs(l) ** k / math.factorial(k) * c.get(n - k, 0) for k in range(0, n + 5)) for n in ORD}


def values(psddir, host, evn, ctrl=None):
    ev = N.events()[evn]
    mt = ev['mt']
    mtc = 173.3 if evn == 'archived' else 175.0
    assert abs(mt - mtc) < 1e-9, mt
    PQ = laurent(lambda e: 1j * TF * cD(e) * G(e) / (16 * mp.pi ** 2) ** 2 / mt ** 2, -1, 6)
    parts = {}
    meta = {}
    PARTS_AV = ('metric',) if METRIC_ONLY else ('metric', 'long')
    for part in PARTS_AV:
        E, Ee, d = load_E(psddir, host, evn, part, ctrl)
        meta[part] = dict(psd_orders=sorted(E), epsrel=d['epsrel'], wall_s=d['wall_s'], file=os.path.basename(d['_file']))
        assert min(E) >= -3 and max(E) >= 1, sorted(E)
        parts[part] = (mul(PQ, E), mul_err(PQ, Ee))
    lt = 2 * math.log(mt * mt)
    charts = {'mu=mt|raw': 0.0, 'mu=mt|exp': 2 * GAMMA_E, 'mu2=1|raw': -lt, 'mu2=1|exp': -lt + 2 * GAMMA_E}
    out = {}
    names = {'light-quark loop': host, 'ghost loop': N.HOSTS[host][1][0], 'gluon loop': N.HOSTS[host][1][1]}
    for bub in BUBBLES:
        g = {}
        for part in PARTS_AV:
            t = laurent(tau(bub, part), 0, 8)
            v, ve = parts[part]
            g[part] = (mul(t, v), mul_err(t, ve))
        res = {}
        for ch, l in charts.items():
            m_ = chart_transport(g['metric'][0], l); me = chart_err(g['metric'][1], l)
            if METRIC_ONLY:
                res[ch] = {'metric': {'value': {str(n): [m_[n].real, m_[n].imag] for n in ORD}, 'err': {str(n): me[n] for n in ORD}}}
                continue
            l_ = chart_transport(g['long'][0], l); le = chart_err(g['long'][1], l)
            res[ch] = {'metric': {'value': {str(n): [m_[n].real, m_[n].imag] for n in ORD}, 'err': {str(n): me[n] for n in ORD}},
                       'longitudinal': {'value': {str(n): [l_[n].real, l_[n].imag] for n in ORD}, 'err': {str(n): le[n] for n in ORD}},
                       'graph': {'value': {str(n): [(m_[n] + l_[n]).real, (m_[n] + l_[n]).imag] for n in ORD},
                                 'err': {str(n): me[n] + le[n] for n in ORD}}}
        out[names[bub]] = dict(bubble=bub, host=host, charts=res)
    return dict(host=host, event=evn, ctrl=ctrl, mt=mt, graphs=out, meta=meta, metric_only=METRIC_ONLY,
                raw_light_quark={p: {str(n): [v.real, v.imag] for n, v in parts[p][0].items()} for p in parts})


if __name__ == '__main__':
    psddir, outf, host, evn = sys.argv[1:5]
    ctrl = sys.argv[5] if len(sys.argv) > 5 else None
    res = values(psddir, host, evn, ctrl)
    with open(outf, 'x') as f:
        json.dump(res, f, indent=0)
    print('wrote', outf)
