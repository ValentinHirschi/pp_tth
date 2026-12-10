"""Pole predictions for all eight cross-line routes (independent of the sector code).

Soft type 'A' (undressed gluon at an external top vertex: D113, D114, D119, D120): the pilot's poles.predict, unchanged
(imported read-only).
Soft type 'C' (dressed gluon at an external top vertex: D115, D116, D121, D122): new.  With k' = k + q_A (A = -k'^2) and
l = k' + q_C:
  soft l -> 0 (C, B, T vanish):  N(l=0;D)/A0 * S3nu,  A0 = -(q_C)^2 (shifted),  S3nu = dressed soft triangle
     int d^Dl/(i pi^{D/2}) 1/((-l^2)^{1+eps} (-(l+qB'')^2) (-(l+qT'')^2+m^2)),  qB''^2 = 0, qT''^2 = m^2:
     S3nu = Gamma(1+2eps)/Gamma(1+eps) B(-4eps, 1+eps) a^{-1-2eps} (-1/(2eps)) 2F1(1+2eps, -2eps; 1-2eps; 1 - m^2/a),
     a = 2 qB''.qT''  (Feynman-parameter derivation in protocol8.md; reduces to the pilot's S3 at power 1 by Pfaff).
  collinear (A, B), k' = -z qB, coefficient 1:            -(1/eps) int dz N/(C(z) T(z))
  collinear (B, C) dressed, l = (1-z)(qC - qB), coefficient 1/2 (soft part removed):
                                                             -(1/(2eps)) int dz [N/A(z) - N(l=0)/A0] / T(z)
  Box_{-2} = N(l=0;4)/A0 [S3nu]_{-2} = N(l=0;4)/A0 /(8 a);  Box_{-1} = [N(l=0;D)/A0 S3nu]_{-1} - I_AB - I_BC/2.
Longitudinal: type A: poles zero (pilot).  Type C: the Ward identity leaves exactly the bubble (A, C^{2+eps}) with a
constant numerator (eikonal soft pole), predicted in closed form at all orders (bubble_closed)."""
import numpy as np
import mpmath as mp
import numer as N
import amp as AMP
import poles as PO

mp.mp.dps = 30
mdot = PO.mdot


def soft_type(b, m):
    lab = [p['label'] for p in b['props']]
    q = {p['label']: np.asarray(p['q'], float) for p in b['props']}
    tA = mdot(q['T_top'] - q['A_gluon'], q['T_top'] - q['A_gluon']) - m * m
    tC = mdot(q['T_top'] - q['C_dressed'], q['T_top'] - q['C_dressed']) - m * m
    sc = m * m
    if abs(tA) < 1e-9 * sc and abs(tC) > 1e-3 * sc:
        return 'A'
    if abs(tC) < 1e-9 * sc and abs(tA) > 1e-3 * sc:
        return 'C'
    raise ValueError('unexpected soft structure')


def s3nu_series(a, m2, nmin=-2, nmax=0):
    K, rho = 64, mp.mpf('0.05')
    pts = [rho * mp.expjpi(2 * mp.mpf(k + 0.5) / K) for k in range(K)]
    vals = [mp.gamma(1 + 2 * e) / mp.gamma(1 + e) * mp.beta(-4 * e, 1 + e) * mp.power(a, -1 - 2 * e) * (-1 / (2 * e))
            * mp.hyp2f1(1 + 2 * e, -2 * e, 1 - 2 * e, 1 - m2 / a) for e in pts]
    return {n: mp.fsum(v * e ** (-n) for v, e in zip(vals, pts)) / K for n in range(nmin, nmax + 1)}, pts, vals


def s3nu_value(a, m2, e):
    e = mp.mpc(e)
    return complex(mp.gamma(1 + 2 * e) / mp.gamma(1 + e) * mp.beta(-4 * e, 1 + e) * mp.power(a, -1 - 2 * e) * (-1 / (2 * e))
                   * mp.hyp2f1(1 + 2 * e, -2 * e, 1 - 2 * e, 1 - m2 / a))


def _line_integral(f, roots_of, eta=0.3, conj_i0=False):
    """int_0^1 dz f(z) along z = x + i sg eta x(1-x); sg chosen so that the propagator whose zero lies inside (0,1)
    gets Im <= 0 there (-i0).  roots_of: callable giving (c0, c1, c2) of that propagator, or None."""
    sg = 0
    roots = []
    if roots_of is not None:
        c0, c1, c2 = roots_of()
        roots = [r.real for r in np.roots([c2, c1, c0]) if abs(r.imag) < 1e-12 and 0 < r.real < 1]
        if roots:
            dT = c1 + 2 * c2 * roots[0]
            sg = -np.sign(dT) * (-1 if conj_i0 else 1)

    def g(x):
        x = complex(x)
        z = x + 1j * sg * eta * x * (1 - x)
        dz = 1 + 1j * sg * eta * (1 - 2 * x)
        return f(z) * dz
    v, err = PO.glquad(g)
    return v, err, roots, float(sg)


def predict_C(b, m, wrong_collinear_coeff=False, conj_i0=False, wrong_soft_power=False):
    props = b['props']
    lab = [p['label'] for p in props]
    iA, iB, iC, iT = (lab.index(x) for x in ('A_gluon', 'B_quark', 'C_dressed', 'T_top'))
    q0 = [np.asarray(p['q'], float) for p in props]
    qA = q0[iA]
    q = [x - qA for x in q0]
    qB, qC, qT = q[iB], q[iC], q[iT]
    m2 = m * m
    s = mdot(qC, qC)
    qB2, qT2 = qB - qC, qT - qC
    a = 2 * mdot(qB2, qT2)
    checks = dict(qB2_sq=mdot(qB2, qB2), qT2_sq_minus_m2=mdot(qT2, qT2) - m2, a=a, light_sq=mdot(qC - qB, qC - qB))
    tab0 = b['tab'][0]
    n = len(props)

    def Nw(wd, D=4.0):
        w = [0.0] * n
        for i, v in wd.items():
            w[i] = v
        return complex(N.eval_tab(tab0, w, D))

    A0 = -s                          # A at k' = -qC
    N0 = Nw({iC: 1.0})
    if wrong_soft_power:             # negative control: undressed soft triangle (power 1) instead of 1+eps
        S, pts, vals = PO.s3_series(mp.mpf(m2 - a), mp.mpf(m2))
    else:
        S, pts, vals = s3nu_series(mp.mpf(a), mp.mpf(m2))
    K = len(pts)
    sv = [Nw({iC: 1.0}, complex(4 - 2 * e)) / A0 * v for e, v in zip(pts, vals)]
    soft_m2 = complex(mp.fsum(v * e ** 2 for v, e in zip(sv, pts)) / K)
    soft_m1 = complex(mp.fsum(v * e for v, e in zip(sv, pts)) / K)
    box_m2 = N0 / A0 * complex(S[-2])

    # (A,B) collinear: k' = -z qB
    def T_AB(z):
        k = -z * qB + qT
        return -(k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2) + m2

    def C_AB(z):
        k = -z * qB + qC
        return -(k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2)

    def coeffs(F):
        c0 = F(0.0); c1 = (F(1.0) - F(-1.0)) / 2; c2 = (F(1.0) + F(-1.0)) / 2 - c0
        return c0.real, c1.real, c2.real

    I1, e1, r1, sg1 = _line_integral(lambda z: Nw({iA: 1 - z, iB: z}) / (C_AB(z) * T_AB(z)), lambda: coeffs(T_AB), conj_i0=conj_i0)
    # (B,C) collinear: k' = -qB - z (qC - qB)
    d = qC - qB

    def A_BC(z):
        k = -qB - z * d
        return -(k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2)

    def T_BC(z):
        k = -qB - z * d + qT
        return -(k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2) + m2

    I2, e2, r2, sg2 = _line_integral(lambda z: (Nw({iB: 1 - z, iC: z}) / A_BC(z) - N0 / A0) / T_BC(z), lambda: coeffs(T_BC),
                                     conj_i0=conj_i0)
    cB = 1.0 if wrong_collinear_coeff else 0.5
    box_m1 = soft_m1 - I1 - cB * I2
    bp = PO.bprime_series(1)
    pref = b['pref']
    return dict(soft_type='C', N0=N0, A0=A0, a=a, kin_checks=checks, box_m2=box_m2, soft_m2_check=soft_m2, soft_m1=soft_m1,
                I_coll_AB=I1, I_coll_BC=I2, quad_err=(e1, e2), T_zeros=dict(AB=r1, BC=r2), contour_sign=dict(AB=sg1, BC=sg2),
                box_m1=box_m1, bprime=bp, graph_m3=pref * bp[-1] * box_m2, graph_m2=pref * (bp[-1] * box_m1 + bp[0] * box_m2))


def predict(b, m, **kw):
    t = soft_type(b, m)
    if t == 'A':
        kk = {k: v for k, v in kw.items() if k in ('wrong_collinear_coeff', 'conj_i0', 'drop_soft_subtraction')}
        r = PO.predict(b, m, **kk)
        r['soft_type'] = 'A'
        return r
    kk = {k: v for k, v in kw.items() if k in ('wrong_collinear_coeff', 'conj_i0', 'wrong_soft_power')}
    return predict_C(b, m, **kk)


def bubble_closed(piece, tab, eps):
    """exact pref * N(D) * I(1, 2+eps; Q^2) for a bubble piece (A, C^{2+eps}) with constant numerator (no b')."""
    assert list(tab) == [0] and len(tab[0]) == 1
    arr = list(tab[0].values())[0]
    qd = np.asarray(piece['props'][1]['q']) - np.asarray(piece['props'][0]['q'])
    Q2 = mdot(qd, qd)
    out = []
    for e in eps:
        e = mp.mpc(e)
        D = 4 - 2 * e
        n1, n2 = 1, 2 + e
        I = (mp.gamma(n1 + n2 - D / 2) * mp.gamma(D / 2 - n1) * mp.gamma(D / 2 - n2) /
             (mp.gamma(n1) * mp.gamma(n2) * mp.gamma(D - n1 - n2)) * mp.exp((D / 2 - n1 - n2) * (mp.log(Q2) - 1j * mp.pi)))
        Nd = sum(complex(arr[k]) * complex(D) ** k for k in range(len(arr)))
        out.append(complex(I) * Nd * piece['pref'])
    return np.array(out), Q2
