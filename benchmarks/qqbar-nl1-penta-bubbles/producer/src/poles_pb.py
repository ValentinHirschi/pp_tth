"""Analytic leading poles of the penta-bubbles (independent of the kernel's sector integration).

Soft regions: for a gluon X (C dressed, A undressed) with momentum k + q_X -> 0, the two lines adjacent to it at the
external vertices go on shell (one light, q_B; one top, q_T).  With shifted momenta qB'' = q_B - q_X (qB''^2 = 0) and
qT'' = q_T - q_X (qT''^2 = m^2), a = 2 qB''.qT'', the soft triangle (measure d^Dk/(i pi^{D/2}), D_i = -(k+q_i)^2 + m_i^2)
has  [S3]_{-2} = 1/(2a)  at power 1 (Ellis-Zanderighi triangle 6, times (-1)^3)  and  [S3nu]_{-2} = 1/(8a) at power
1 + eps (closed form of the released cross-line package, README/poles8: Gamma(1+2e)/Gamma(1+e) B(-4e, 1+e) a^{-1-2e}
(-1/(2e)) 2F1(1+2e, -2e; 1-2e; 1 - m^2/a); its eps^-2 coefficient is re-expanded here with mpmath).
  int    (both gluons power 1):  I_{-2} = sum_X N0_X / prod_{j not adj} D_j(k = -q_X) / (2 a_X)
  metric (C at 1 + eps)       :  [pref b' I]_{-3} = pref b'_{-1} [ N0_A/(..)/(2 a_A) + N0_C/(..)/(8 a_C) ],
                                 b'_{-1} = -(4/3)/(16 pi^2)
N0_X = numerator at k = -q_X, D = 4 (numer.py r = 0 table at Feynman weights w = e_X: shares the numerator engine, not
the integration).  Usage: python -B poles_pb.py OUT.json EVENT GRAPH [GRAPH ...]"""
import json, os, sys
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import amp_pb as A
import run_pb as R
import numer as N

mp.mp.dps = 30


def s3nu_m2(a, m2):
    """eps^-2 coefficient of the closed-form dressed soft triangle, by a contour average (check of 1/(8a))."""
    K, rho = 64, mp.mpf('0.05')
    pts = [rho * mp.expjpi(2 * mp.mpf(k + 0.5) / K) for k in range(K)]
    vals = [mp.gamma(1 + 2 * e) / mp.gamma(1 + e) * mp.beta(-4 * e, 1 + e) * mp.power(a, -1 - 2 * e) * (-1 / (2 * e))
            * mp.hyp2f1(1 + 2 * e, -2 * e, 1 - 2 * e, 1 - m2 / a) for e in pts]
    return complex(mp.fsum(v * e ** 2 for v, e in zip(vals, pts)) / K)


def soft_terms(b, m, scale_tol=1e-9, wrong_dressed_weight=False):
    props = b['props']
    tab0 = N.two_trace_table(b['s1'], b['s2'], b['nmono'])[0]
    q = [np.asarray(p['q'], float) for p in props]
    out = {}
    for X, p in enumerate(props):
        if p['m'] != 0 or p['label'] not in ('C_dressed', 'A_gluon'):
            continue
        D = [-(N.mdot(q[j] - q[X], q[j] - q[X])) + props[j]['m'] ** 2 for j in range(len(props))]
        sc = m * m
        adj = [j for j in range(len(props)) if j != X and abs(D[j]) < scale_tol * sc]
        light = [j for j in adj if props[j]['m'] == 0]
        top = [j for j in adj if props[j]['m'] != 0]
        if len(light) != 1 or len(top) != 1:
            out[p['label']] = dict(soft=False, adjacent=[props[j]['label'] for j in adj])
            continue
        B, T = light[0], top[0]
        qB, qT = q[B] - q[X], q[T] - q[X]
        a = 2 * N.mdot(qB, qT)
        others = [j for j in range(len(props)) if j not in (X, B, T)]
        w = [0.0] * len(props); w[X] = 1.0
        N0 = complex(N.eval_tab(tab0, w, 4.0))
        den = np.prod([D[j] for j in others])
        dressed = p['label'] == 'C_dressed' and p['nu'] == (1, 1)
        wt = (1 / 8 if not wrong_dressed_weight else 1 / 2) if dressed else 1 / 2
        out[p['label']] = dict(soft=True, light=props[B]['label'], top=props[T]['label'], a=a, N0=[N0.real, N0.imag],
                               others=[props[j]['label'] for j in others], weight=wt,
                               term=N0 / den * wt / a, s3nu_m2_check=(s3nu_m2(mp.mpf(a), mp.mpf(m * m)) * a if dressed else None))
    return out


def predict(g, ev, wrong_dressed_weight=False):
    P, m = R.event(ev)
    route = R.routes()[g]
    res = {}
    bm1 = -(4 / 3) / (16 * np.pi ** 2)
    for part in ('int', 'metric'):
        b = A.build(route, P, m, part)
        st = soft_terms(b, m, wrong_dressed_weight=wrong_dressed_weight)
        I2 = sum(v['term'] for v in st.values() if v.get('soft'))
        lead = b['pref'] * I2 * (bm1 if part == 'metric' else 1.0)
        res[part] = dict(order=(-3 if part == 'metric' else -2), value=[lead.real, lead.imag],
                         soft={k: {kk: (vv if not isinstance(vv, complex) else [vv.real, vv.imag]) for kk, vv in v.items()} for k, v in st.items()})
    return res


if __name__ == '__main__':
    out, ev = sys.argv[1], sys.argv[2]
    res = {g: predict(g, ev) for g in sys.argv[3:]}
    res_neg = {g: predict(g, ev, wrong_dressed_weight=True)['metric']['value'] for g in sys.argv[3:]}
    with open(out, 'x') as f:
        json.dump(dict(event=ev, predictions=res, negative_control_dressed_weight_half=res_neg), f, indent=1, default=str)
    for g, r in res.items():
        print(g, {p: (v['order'], v['value']) for p, v in r.items()}, {k: v.get('soft') for k, v in r['metric']['soft'].items()})
