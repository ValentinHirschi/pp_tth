"""WP6 pilot comparison exactly as PREREGISTRATION-wp6-pilot.md (P1-P4 route level on D108; C1-C5 and NC1-NC5 for D420,
D421).  Conversion of a pySecDec series to the kernel convention with the DERIVED phase (not fitted):
  I_K(eps) = (-1)^5 exp(i pi a eps) I_psd(eps),  a = number of 1+eps powers (0 or 1),
  graph-part value V = pref * f(eps) * I_K,  f = 1 (int), b'(eps) (dressed gluon, metric), b_q(eps) (dressed quark).
Errors: pySecDec sigma (Re, Im) propagated linearly in absolute value through the series products (both components
get |c| (s_re + s_im)); allowance a = 3 sigma + |V(defmax 1) - V(defmax 0.5)| per component.
Usage: python -B compare_wp6.py OUT.json"""
import glob, json, math, os, sys
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
W6 = os.path.dirname(HERE)
WD = os.path.dirname(W6)
ORD = [-3, -2, -1, 0]
PSD, EXP = os.environ.get('WP6_PSD', 'psd-fixed'), os.environ.get('WP6_EXP', 'export-fixed')   # runs/psd + runs/export: pre-fix (invalid numerator)


def J(p):
    return json.load(open(p)) if os.path.exists(p) else None


def laurent_fn(fn, nmin=-1, nmax=4, K=48, rho=0.1):   # b-prime and b_q have simple poles only
    pts = [rho * mp.expjpi(2 * mp.mpf(k + 0.5) / K) for k in range(K)]
    vals = [fn(e) for e in pts]
    return {n: complex(mp.fsum(v * e ** (-n) for v, e in zip(vals, pts)) / K) for n in range(nmin, nmax + 1)}


def G(e):
    return mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)


FAC = {'int': {0: 1.0 + 0j},
       'gluon': laurent_fn(lambda e: -2 * (2 - 2 * e) / (3 - 2 * e) * G(e) / (16 * mp.pi ** 2)),
       'quark': laurent_fn(lambda e: -(1 - e) * G(e) / (16 * mp.pi ** 2))}


def series_mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, 0) + x * y
    return out


def err_mul(errs, b):
    """errs: {n: s_re + s_im}; |b| coefficients -> {n: bound}"""
    out = {}
    for i, s in errs.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, 0) + abs(y) * s
    return out


def convert(run, exp, phase=+1):
    a = sum(p['power'][1] for p in exp['props'])
    ph = {j: (-1) ** 5 * (phase * 1j * math.pi * a) ** j / math.factorial(j) for j in range(6)}
    ser = {int(n): complex(*v[0]) for n, v in run['series'].items()}
    err = {int(n): abs(v[1][0]) + abs(v[1][1]) for n, v in run['series'].items()}
    pref = complex(*exp['pref'])
    f = series_mul({0: pref}, FAC[exp['kind']])
    fa = {k: abs(v) for k, v in series_mul(ph, f).items()}
    V = series_mul(series_mul(ser, ph), f)
    S = err_mul(err, fa)
    nmax = max(ser) + min(f)                    # highest complete order
    return {n: V[n] for n in V if n <= nmax}, {n: S[n] for n in S if n <= nmax}


def value(tag, kind_phase=+1):
    """runs/psd/<tag>.json and <tag>-d05.json -> V, allowance per order (Re, Im)"""
    r1, r2 = J(os.path.join(W6, 'runs', PSD, tag + '.json')), J(os.path.join(W6, 'runs', PSD, tag + '-d05.json'))
    if r1 is None:
        return None
    e1 = J(os.path.join(W6, 'runs', EXP, r1['export']))
    V1, S1 = convert(r1, e1, kind_phase)
    out = dict(V=V1, sigma=S1, cpu=r1['cpu_s'], defvar=None)
    al = {n: [3 * S1[n], 3 * S1[n]] for n in V1}
    if r2 is not None:
        V2, _ = convert(r2, J(os.path.join(W6, 'runs', EXP, r2['export'])), kind_phase)
        for n in V1:
            if n in V2:
                d = V1[n] - V2[n]
                al[n] = [al[n][0] + abs(d.real), al[n][1] + abs(d.imag)]
        out['defvar'] = {n: [(V1[n] - V2[n]).real, (V1[n] - V2[n]).imag] for n in V1 if n in V2}
        out['cpu'] += r2['cpu_s']
    out['a'] = al
    return out


def chk(p, r, a, extra=0.0):
    d = p - r
    return dict(P=[p.real, p.imag], R=[r.real, r.imag], diff=[d.real, d.imag], allow=[a[0] + extra, a[1] + extra],
                ok=bool(abs(d.real) <= a[0] + extra and abs(d.imag) <= a[1] + extra))


def mx(z):
    return max(abs(z.real), abs(z.imag))


def rel_allow(v):
    return {n: max(v['a'][n]) / max(mx(v['V'][n]), 1e-300) for n in v['V'] if n in ORD or n == -2}


def main(out):
    R = dict(prereg_sha256=None, route={}, pilot={}, NC={})
    ctrl = J(os.path.join(WD, 'runs', 'ctrl-prod-archived500.json'))['results']
    nin = {g: {int(k): complex(*v) for k, v in ctrl['%s/archived500' % g]['libs']['ninjars']['value'].items()} for g in ('D107', 'D108')}
    # ---------------- route level, D108
    vi = value('P108i_D108-archived500-int')
    vg = value('P108g_D108-archived500-gluon')
    vg_noph = value('P108g_D108-archived500-gluon', kind_phase=0) if vg else None
    H = J(os.path.join(WD, 'runs', 'PBP', 'D108_archived500_metric_prod.json'))
    poles = J(os.path.join(WD, 'runs', 'poles-prod-archived500.json'))
    if vi:
        R['route']['P1_int_vs_NinjaRS'] = {n: chk(vi['V'][n], nin['D108'][n], vi['a'][n], 1e-7 * mx(nin['D108'][n])) for n in (-2, -1, 0)}
        R['route']['P1_rel_allowance'] = rel_allow(vi)
    if vg:
        HL = {int(k): complex(*v) for k, v in H['laurent'].items()}
        HA = {int(k): v for k, v in H['allowance'].items()}
        R['route']['P2_metric_vs_handoff'] = {n: chk(vg['V'][n], HL[n], [vg['a'][n][0] + HA[n][0], vg['a'][n][1] + HA[n][1]]) for n in ORD}
        A3 = complex(*poles['predictions']['D108']['metric']['value'])
        R['route']['P3_analytic_m3'] = chk(vg['V'][-3], A3, vg['a'][-3], 1e-9 * abs(A3))
        R['route']['P4_zero_m4'] = dict(value=[vg['V'].get(-4, 0j).real, vg['V'].get(-4, 0j).imag] if -4 in vg['V'] else None,
                                        allow=vg['a'].get(-4), ok=(abs(vg['V'][-4].real) <= vg['a'][-4][0] and abs(vg['V'][-4].imag) <= vg['a'][-4][1]) if -4 in vg['V'] else True)
        R['route']['metric_rel_allowance'] = rel_allow(vg)
        R['route']['handoff_rel_allowance'] = {n: max(HA[n]) / mx(HL[n]) for n in ORD}
        R['route']['supplementary_D108_metric'] = dict(
            eligible=bool(all(v['ok'] for v in R['route']['P2_metric_vs_handoff'].values()) and all(vg['a'][n][i] < HA[n][i] for n in ORD for i in (0, 1))),
            value={str(n): [vg['V'][n].real, vg['V'][n].imag, *vg['a'][n]] for n in ORD})
        R['NC']['NC5_phase_dropped_vs_handoff'] = dict(failed_as_required=not all(
            chk(vg_noph['V'][n], HL[n], [vg_noph['a'][n][0] + HA[n][0], vg_noph['a'][n][1] + HA[n][1]])['ok'] for n in ORD))
        R['route']['cpu_integration_s'] = dict(int=vi['cpu'] if vi else None, metric=vg['cpu'])
    # ---------------- pilot
    pq = J(os.path.join(W6, 'runs', 'poles-q-archived500.json'))
    tri = J(os.path.join(W6, 'runs', 'poles-q-triangle.json'))
    R['pilot']['C2_triangle_weight_check'] = tri
    pkg = {'D420': ('P420q', 'D107', 'P107i'), 'D421': ('P421q', 'D108', 'P108i')}
    vals = {}
    for g, (pk, host, pki) in pkg.items():
        r = {}
        v = value('%s_%s-archived500-quark' % (pk, host))
        vC = value('%s_%s-archived500C-quark' % (pk, host))
        vI = value('%s_%s-archived500-int' % (pki, host))
        vals[g] = (v, vC)
        if vI:
            r['C1_nu1_vs_NinjaRS'] = {n: chk(vI['V'][n], nin[host][n], vI['a'][n], 1e-7 * mx(nin[host][n])) for n in (-2, -1, 0)}
            R['NC'].setdefault('NC2_library_sign_omitted', {})[g] = dict(failed_as_required=not all(
                chk(vI['V'][n], -nin[host][n], vI['a'][n], 1e-7 * mx(nin[host][n]))['ok'] for n in (-2, -1, 0)))
            R['NC'].setdefault('NC4_eps_shift', {})[g] = dict(failed_as_required=not all(
                chk(vI['V'][n], nin[host][n + 1], vI['a'][n], 1e-7 * mx(nin[host][n + 1]))['ok'] for n in (-2, -1)))
            r['C1_note'] = 'at nu = 1, %s is the same one-loop diagram as %s: the NinjaRS reference is not new' % (g, host)
        if v and pq:
            A3 = complex(*pq['predictions'][g]['value'])
            An = complex(*pq['negative_control_weight_half'][g])
            r['C2_analytic_m3'] = chk(v['V'][-3], A3, v['a'][-3], 1e-9 * abs(A3))
            R['NC'].setdefault('NC1_weight_half', {})[g] = dict(failed_as_required=not chk(v['V'][-3], An, v['a'][-3], 1e-9 * abs(An))['ok'])
            r['C3_zero_m4'] = dict(present=-4 in v['V'], ok=(abs(v['V'][-4].real) <= v['a'][-4][0] and abs(v['V'][-4].imag) <= v['a'][-4][1]) if -4 in v['V'] else True)
        if v and vC:
            r['C4_C_image'] = {n: chk(vC['V'][n], v['V'][n], [vC['a'][n][0] + v['a'][n][0], vC['a'][n][1] + v['a'][n][1]]) for n in ORD}
        K = J(os.path.join(W6, 'runs', 'PBP', '%s_archived500_metric_prod.json' % g))
        if v and K:
            KL = {int(k): complex(*x) for k, x in K['laurent'].items()}
            KA = {int(k): x for k, x in K['allowance'].items()}
            r['C5_vs_kernel_route'] = {n: chk(v['V'][n], KL[n], [v['a'][n][0] + KA[n][0], v['a'][n][1] + KA[n][1]]) for n in ORD}
            r['kernel_route_cpu_s'] = K['cpu_s']
            r['kernel_rel_allowance'] = {n: max(KA[n]) / mx(KL[n]) for n in ORD}
            vn = value('%s_%s-archived500-quark' % (pk, host), kind_phase=0)
            R['NC'].setdefault('NC5_phase_dropped_vs_kernel', {})[g] = dict(failed_as_required=not all(
                chk(vn['V'][n], KL[n], [vn['a'][n][0] + KA[n][0], vn['a'][n][1] + KA[n][1]])['ok'] for n in ORD))
        if v:
            r['value_colour_stripped'] = {str(n): [v['V'][n].real, v['V'][n].imag, *v['a'][n]] for n in ORD}
            r['rel_allowance'] = rel_allow(v)
            r['cpu_integration_s'] = v['cpu']
        oks = [all(c['ok'] for c in r.get('C1_nu1_vs_NinjaRS', {0: dict(ok=False)}).values()),
               r.get('C2_analytic_m3', dict(ok=False))['ok'], r.get('C3_zero_m4', dict(ok=False))['ok'],
               all(c['ok'] for c in r.get('C4_C_image', {0: dict(ok=False)}).values()),
               all(c['ok'] for c in r.get('C5_vs_kernel_route', {0: dict(ok=False)}).values())]
        r['checks_C1_to_C5'] = oks
        r['status'] = 'pass' if all(oks) else 'failed'
        R['pilot'][g] = r
    if vals.get('D420', (None, None))[1] is not None and vals.get('D421', (None, None))[0] is not None:
        vC, w = vals['D420'][1], vals['D421'][0]
        R['NC']['NC3_C_check_wrong_partner'] = dict(failed_as_required=not all(
            chk(vC['V'][n], w['V'][n], [vC['a'][n][0] + w['a'][n][0], vC['a'][n][1] + w['a'][n][1]])['ok'] for n in ORD))
    import hashlib
    R['prereg_sha256'] = hashlib.sha256(open(os.path.join(W6, 'PREREGISTRATION-wp6-pilot.md'), 'rb').read()).hexdigest()

    def js(o):
        if isinstance(o, dict):
            return {str(k): js(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [js(v) for v in o]
        if isinstance(o, complex):
            return [o.real, o.imag]
        return o
    with open(out, 'x') as f:
        json.dump(js(R), f, indent=1)
    print(json.dumps(js({k: v for k, v in R['route'].items() if 'rel' in k or 'cpu' in k}), indent=0)[:1500])
    for g in ('D420', 'D421'):
        print(g, R['pilot'].get(g, {}).get('status'), R['pilot'].get(g, {}).get('checks_C1_to_C5'), R['pilot'].get(g, {}).get('rel_allowance'))
    print('NC', {k: ({g: x.get('failed_as_required') for g, x in v.items()} if 'failed_as_required' not in v else v['failed_as_required']) for k, v in R['NC'].items()})


if __name__ == '__main__':
    main(sys.argv[1])
