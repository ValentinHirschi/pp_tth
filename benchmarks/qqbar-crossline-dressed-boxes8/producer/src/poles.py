"""Soft / collinear predictions of the leading poles of the dressed metric box (route-independent of the sector code).

Box(eps) = int d^Dk/(i pi^{D/2}) N(k;D) / (A B C^{1+eps} T),  A = -k^2, B = -(k+qB)^2 (qB^2 = 0),
C = -(k+qC)^2 (qC^2 = s), T = -(k+qT)^2 + m^2 (qT^2 = m^2), all with -i0.
Regions:
  soft k -> 0 (A, B, T vanish):  N(0;D) (-s-i0)^{-1-eps} S3,  S3 = soft triangle (lines k^2,(k+qB)^2,(k+qT)^2-m^2)
     = Gamma(1+eps)/(2 eps^2) (m^2)^{-1-eps} 2F1(1+eps,1;1-eps; t/m^2),  t = (qB - qT)^2   [validated, test_secdec T1]
  collinear k = -z qB (A, B):  -(1/eps) int_0^1 dz [N(-z qB)/(C(z)T(z)) - N(0)/(C(0)T(z))]   (soft part removed)
  collinear (B, C) with the dressed line, k = -qB - z (qC - qB):  -(1/(2 eps)) int_0^1 dz N(k_z)/(A(z) T(z))
     (the (C)^{-eps} of the dressed power doubles the eps-scaling of that region: coefficient 1/2)
Hence Box_{-2} = N(0;4)/(-s) / (2 a'),  a' = m^2 - t = 2 qB.qT,
      Box_{-1} = [N(0;D)(-s-i0)^{-1-eps} S3]_{-1} - I_coll(qB) - (1/2) I_coll(BC).
Graph (colour stripped) = pref * b'(eps) * Box(eps);  b' = b'_{-1}/eps + b'_0 + ...
eps^-3 = pref b'_{-1} Box_{-2};  eps^-2 = pref (b'_{-1} Box_{-1} + b'_0 Box_{-2}).
Longitudinal part: Ward identity => eps^-3 = eps^-2 = 0 (see handoff notes).
T(z) on the (B,C) collinear line has a zero inside (0,1): the z contour is deformed to the side fixed by -i0."""
import numpy as np
import mpmath as mp
import numer as N
import amp as AMP

mp.mp.dps = 30


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def bprime_series(nmax=3):
    """Laurent coefficients of b'(eps) from -1..nmax by Cauchy on a circle (mpmath, exact to working precision)."""
    K, rho = 64, mp.mpf('0.1')
    out = {}
    pts = [rho * mp.expjpi(2 * mp.mpf(k + 0.5) / K) for k in range(K)]
    vals = [AMP.bubble_factor(e) for e in pts]
    for n in range(-1, nmax + 1):
        out[n] = complex(mp.fsum(v * e ** (-n) for v, e in zip(vals, pts)) / K)
    return out


def s3_series(t, m2, nmin=-2, nmax=0):
    K, rho = 64, mp.mpf('0.05')
    pts = [rho * mp.expjpi(2 * mp.mpf(k + 0.5) / K) for k in range(K)]
    vals = [mp.gamma(1 + e) / (2 * e ** 2) * mp.power(m2, -1 - e) * mp.hyp2f1(1 + e, 1, 1 - e, t / m2) for e in pts]
    return {n: mp.fsum(v * e ** (-n) for v, e in zip(vals, pts)) / K for n in range(nmin, nmax + 1)}, pts, vals


def glquad(f, n=200):
    """Gauss-Legendre on [0,1] in two halves (integrands here are rational and regular on the contour);
    returns value and the difference to n/2 nodes as an accuracy estimate."""
    def q(nn):
        x, w = np.polynomial.legendre.leggauss(nn)
        tot = 0j
        for a, b_ in ((0.0, 0.5), (0.5, 1.0)):
            xs = a + (b_ - a) * (x + 1) / 2
            tot += sum(wi * f(xi) for xi, wi in zip(xs, w)) * (b_ - a) / 2
        return tot
    v = q(n)
    return v, abs(v - q(n // 2))


def predict(b, m, wrong_collinear_coeff=False, conj_i0=False, drop_soft_subtraction=False):
    """b: output of pair.setup(route, P, m, 'metric').  Returns dict with Box_{-2}, Box_{-1}, graph eps^-3, eps^-2."""
    props = b['props']
    lab = [p['label'] for p in props]
    iA, iB, iC, iT = (lab.index(x) for x in ('A_gluon', 'B_quark', 'C_dressed', 'T_top'))
    q0 = [np.asarray(p['q'], float) for p in props]
    qA = q0[iA]
    q = [x - qA for x in q0]            # loop momentum shifted so that A = -k'^2; w-combinations below sum to 1
    qB, qC, qT = q[iB], q[iC], q[iT]
    s = mdot(qC, qC)
    m2 = m * m
    checks = dict(qA_shift=qA.tolist(), qB2=mdot(qB, qB), qT2_minus_m2=mdot(qT, qT) - m2, qCminusqB2=mdot(qC - qB, qC - qB))
    tab0 = b['tab'][0]
    n = len(props)

    def Nk(wd, D=4.0):
        w = [0.0] * n
        for i, v in wd.items():
            w[i] = v
        return complex(N.eval_tab(tab0, w, D))

    def Nk_D(D):
        return complex(N.eval_tab(tab0, [1.0 if i == iA else 0.0 for i in range(n)], D))   # k' = 0

    N0 = Nk_D(4.0)
    t = mdot(qB - qT, qB - qT)
    ap = m2 - t
    box_m2 = N0 / (-s) / (2 * ap)
    # soft term eps^-1: [N(0;D) (-s - i0)^{-1-eps} S3]_{-1}
    S3, pts, s3v = s3_series(mp.mpf(t), mp.mpf(m2))
    K = len(pts)
    logms = mp.log(mp.mpf(s)) + (1j * mp.pi if conj_i0 else -1j * mp.pi)       # log(-s - i0)
    vals = []
    for e, v in zip(pts, s3v):
        D = 4 - 2 * e
        Ne = Nk_D(complex(D))
        vals.append(Ne * mp.exp((-1 - e) * logms) * v)
    soft_m1 = complex(mp.fsum(v * e for v, e in zip(vals, pts)) / K)
    soft_m2 = complex(mp.fsum(v * e ** 2 for v, e in zip(vals, pts)) / K)

    def Cz(z):
        k = -z * qB
        return -mdot(k + qC, k + qC)

    def Tz1(z):
        k = -z * qB
        return -mdot(k + qT, k + qT) + m2

    C0 = -s

    def f1(z):
        z = complex(z)
        val = Nk({iA: 1 - z, iB: z}) / (complex(Cz(z)) * complex(Tz1(z)))
        if not drop_soft_subtraction:
            val -= N0 / (C0 * complex(Tz1(z)))
        return val
    I1, dI1 = glquad(f1)
    # (B,C) collinear line: k_z = -qB - z (qC - qB) = -[(1-z) qB + z qC]
    d = qC - qB

    def Az(z):
        k = -qB - z * d
        return -(k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2)

    def Tz2(z):
        k = -qB - z * d
        kk = k + qT
        return -(kk[0] ** 2 - kk[1] ** 2 - kk[2] ** 2 - kk[3] ** 2) + m2

    # T(z) = c0 + c1 z + c2 z^2 (real coefficients); locate zeros in (0,1)
    c0 = Tz2(0.0); c1 = (Tz2(1.0) - Tz2(-1.0)) / 2; c2 = (Tz2(1.0) + Tz2(-1.0)) / 2 - c0
    roots = [r.real for r in np.roots([c2, c1, c0]) if abs(r.imag) < 1e-12 and 0 < r.real < 1]
    # deformation z = x + i sgn eta x(1-x): Im T ~ T'(x) sgn eta x(1-x) must be <= 0 at the zero (-i0)
    eta = 0.3
    sg = 0
    if roots:
        dT = c1 + 2 * c2 * roots[0]
        sg = -np.sign(dT)
        if conj_i0:
            sg = -sg

    def f2(x):
        x = complex(x)
        z = x + 1j * sg * eta * x * (1 - x)
        dz = 1 + 1j * sg * eta * (1 - 2 * x)
        return Nk({iB: 1 - z, iC: z}) / (Az(z) * Tz2(z)) * dz
    I2, dI2 = glquad(f2)
    cB = 1.0 if wrong_collinear_coeff else 0.5
    box_m1 = soft_m1 - I1 - cB * I2
    bp = bprime_series(1)
    pref = b['pref']
    return dict(N0=N0, s=s, a_prime=ap, t=t, kin_checks=checks, T_zeros_on_BC_line=roots, contour_sign=float(sg),
                soft_m2_check=soft_m2, box_m2=box_m2, soft_m1=soft_m1, I_coll_qB=I1, I_coll_BC=I2, quad_err=(dI1, dI2), box_m1=box_m1,
                bprime=bp, graph_m3=pref * bp[-1] * box_m2, graph_m2=pref * (bp[-1] * box_m1 + bp[0] * box_m2))
