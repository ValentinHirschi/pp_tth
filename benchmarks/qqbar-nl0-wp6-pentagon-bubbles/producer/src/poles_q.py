"""WP6 pilot, control C2: analytic eps^-3 of the dressed-light-quark pentagons D420 / D421 (and the soft-triangle check
of the weight 1/6 with the released kernel).

Soft region of a massless line X (k + q_X -> 0) whose two neighbours go on shell (one massless eikonal B, one top T),
a = 2 qB''.qT'', kernel convention (D_i = -(k+q_i)^2 + m_i^2): eps^-2 coefficient of the soft triangle
   1/(2a)  all powers 1;   1/(8a)  X at power 1+eps (released);   1/(6a)  B at power 1+eps (this pilot).
Derivation (Cheng-Wu x_T = 1): F = x_T (a x_B + m^2 x_T), nu = 3 + eps, I ~ int dx_A dx_B x_B^eps (1+x_A+x_B)^(-1+3eps)
(a x_B + m^2)^(-1-2eps); the x_A integral gives -(1+x_B)^(3eps)/(3eps), the x_B -> inf end -a^-1/(2eps): 1/(6 a eps^2).
The same steps give 1/2 and 1/8 for the other two cases.
Graph: [pref b_q I]_{-3} = pref b_q,-1 sum_X N0_X / prod_{j not in triangle} D_j(k = -q_X) * w_X / a_X,
b_q = -(1 - eps) G(eps)/(16 pi^2), b_q,-1 = -1/(16 pi^2); N0_X = numer.py r = 0 table at w = e_X, D = 4.
Usage: python -B poles_q.py OUT.json EVENT        (D420 = D107 diagram, D421 = D108 diagram, light quark at 1+eps)
       python -B poles_q.py --triangle OUT.json   (kernel check of 1/6, 1/2 and 1/8 on the soft triangle)"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(WD, 'src'))
sys.path.insert(0, os.path.join(WD, 'kernel'))
import amp_pb as A      # noqa: E402
import run_pb as R      # noqa: E402
import numer as N       # noqa: E402
import secdec as SD     # noqa: E402

PILOT = {'D420': 'D107', 'D421': 'D108'}
BQ_M1 = -1.0 / (16 * np.pi ** 2)


def quark_build(g, ev):
    P, m = R.event(ev)
    b = A.build(R.routes()[PILOT[g]], P, m, 'int')
    for p in b['props']:
        if p['label'].startswith('B_light'):
            p['nu'] = (1, 1)
    return b, m


def weight(props, X, B, half_for_quark=False):
    if props[X]['nu'] == (1, 1):
        return 1 / 8
    if props[B]['nu'] == (1, 1):
        return 1 / 2 if half_for_quark else 1 / 6
    return 1 / 2


def soft_terms(b, m, half_for_quark=False, tol=1e-9):
    props = b['props']
    tab0 = N.two_trace_table(b['s1'], b['s2'], b['nmono'])[0]
    q = [np.asarray(p['q'], float) for p in props]
    out = {}
    for X, p in enumerate(props):
        if p['m'] != 0:
            continue
        D = [-(N.mdot(q[j] - q[X], q[j] - q[X])) + props[j]['m'] ** 2 for j in range(len(props))]
        adj = [j for j in range(len(props)) if j != X and abs(D[j]) < tol * m * m]
        light = [j for j in adj if props[j]['m'] == 0]
        top = [j for j in adj if props[j]['m'] != 0]
        if len(light) != 1 or len(top) != 1:
            out[p['label']] = dict(soft=False, adjacent=[props[j]['label'] for j in adj])
            continue
        B, T = light[0], top[0]
        a = 2 * N.mdot(q[B] - q[X], q[T] - q[X])
        others = [j for j in range(len(props)) if j not in (X, B, T)]
        w = [0.0] * len(props); w[X] = 1.0
        N0 = complex(N.eval_tab(tab0, w, 4.0))
        den = np.prod([D[j] for j in others])
        wt = weight(props, X, B, half_for_quark)
        out[p['label']] = dict(soft=True, eikonal=props[B]['label'], top=props[T]['label'], a=a, N0=[N0.real, N0.imag],
                               others=[props[j]['label'] for j in others], weight=wt, term=N0 / den * wt / a)
    return out


def predict(g, ev, half_for_quark=False):
    b, m = quark_build(g, ev)
    st = soft_terms(b, m, half_for_quark)
    lead = b['pref'] * BQ_M1 * sum(v['term'] for v in st.values() if v.get('soft'))
    return dict(order=-3, value=[lead.real, lead.imag], pref=[b['pref'].real, b['pref'].imag],
                soft={k: {kk: (vv if not isinstance(vv, complex) else [vv.real, vv.imag]) for kk, vv in v.items()} for k, v in st.items()})


def triangle_check():
    P, m = R.event('archived500')
    p1, pt = np.asarray(P[0], float), np.asarray(P[2], float)
    a = 2 * N.mdot(p1, pt)
    eps = SD.circle(24, 0.1)
    out = {}
    for case, nus in (('all_power_1', [(1, 0), (1, 0), (1, 0)]), ('soft_line_1+eps', [(1, 1), (1, 0), (1, 0)]),
                      ('eikonal_1+eps', [(1, 0), (1, 1), (1, 0)])):
        props = [dict(label='X', q=np.zeros(4), m=0.0, nu=nus[0]), dict(label='B', q=-p1, m=0.0, nu=nus[1]),
                 dict(label='T', q=-pt, m=m, nu=nus[2])]
        tab = {0: {(0, 0, 0): np.array([1.0 + 0j])}}
        S = SD.SectorIntegrator(props, tab)
        I = S.integrate(eps, npts=64, lam=1.0)
        L = SD.laurent(eps, I, -3, 1)
        out[case] = dict(a_times_m2=[(L[-2] * a).real, (L[-2] * a).imag], m3=[L[-3].real, L[-3].imag])
    out['expected'] = {'all_power_1': 0.5, 'soft_line_1+eps': 0.125, 'eikonal_1+eps': 1 / 6}
    out['ok_1e-6'] = {k: abs(out[k]['a_times_m2'][0] - v) <= 1e-6 and abs(out[k]['a_times_m2'][1]) <= 1e-6 for k, v in out['expected'].items()}
    return out


if __name__ == '__main__':
    if sys.argv[1] == '--triangle':
        res = triangle_check()
        out = sys.argv[2]
    else:
        out, ev = sys.argv[1], sys.argv[2]
        res = dict(event=ev, predictions={g: predict(g, ev) for g in PILOT},
                   negative_control_weight_half={g: predict(g, ev, True)['value'] for g in PILOT})
    with open(out, 'x') as f:
        json.dump(res, f, indent=1, default=str)
    print(json.dumps(res, default=str)[:1500])
