"""Exact-in-D Passarino-Veltman tensor reduction (rank <= 3, N <= 4) on top of OneLOop scalar integrals.

Measure (raw, one loop): mu^{2eps} int d^Dk/(i pi^{D/2}),  D = 4 - 2 eps,  propagators D_i = (k + r_i)^2 - m_i^2 + i0.
Scalars: scalars.py (OneLOop 2024-11-23 from OneLOopBridge 402bf0d, live or from the shipped ledger).
OneLOop returns I_OLO with the r_Gamma = Gamma(1+eps)Gamma(1-eps)^2/Gamma(1-2eps) normalisation (Ellis-Zanderighi),
so  I_raw = r_Gamma(eps) I_OLO  (checked in checks_integrals.py against closed forms and Feynman-parameter quadrature).

Series: Laurent arrays L[0..2] = coefficients of eps^-2, eps^-1, eps^0 (complex);  Taylor arrays t[0..2] = eps^0..eps^2.
Tensor results in a frame-independent component form (all r_i are 4D):
  rank 0: L                         rank 1: v[4, 3]       (contravariant components)
  rank 2: (g00: L, t2: [4,4,3])    T^{mu nu} = g00 g^{mu nu}(D-dim) + t2^{mu nu}
  rank 3: (gV: [4,3], t3: [4,4,4,3])  T^{mu nu rho} = {g V}^{mu nu rho} + t3^{mu nu rho},  {gV} = g^{mn}V^r + g^{mr}V^n + g^{nr}V^m
"""
import math

import numpy as np

import scalars as olo  # OneLOop (live, built from source) or the shipped scalar ledger; see scalars.py

ETA = np.diag([1.0, -1.0, -1.0, -1.0])
EG = 0.57721566490153286061
ZETA2 = math.pi ** 2 / 6
NL = 3  # Laurent orders -2..0

# r_Gamma Taylor to eps^2: exp(-gamma eps - zeta2 eps^2/2)
R_GAMMA = np.array([1.0, -EG, EG ** 2 / 2 - ZETA2 / 2], dtype=complex)

_state = {"mu": None, "thr": None, "calls": 0}


def configure(mu, onshell_threshold=1e-9):
    olo.set_renormalization_scale(float(mu))
    olo.set_onshell_threshold(float(onshell_threshold))
    _state.update(mu=float(mu), thr=onshell_threshold)


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ------------------------------------------------------------------ series helpers
def lt(L, t):
    """Laurent (orders -2..0) x Taylor (orders 0..2), truncated at eps^0. Broadcasts over leading axes of L."""
    L = np.asarray(L)
    out = np.zeros_like(L, dtype=complex)
    for k in range(NL):
        for b in range(k + 1):
            out[..., k] = out[..., k] + L[..., k - b] * t[b]
    return out


def taylor_inv_lin(a, b):
    """1/(a + b eps) to eps^2."""
    return np.array([1 / a, -b / a ** 2, b ** 2 / a ** 3], dtype=complex)


def to_raw(res):
    """OneLOop result (eps0, eps-1, eps-2) -> raw-measure Laurent array."""
    L = np.array([res.epsilon_minus_2, res.epsilon_minus_1, res.epsilon_0], dtype=complex)
    return lt(L, R_GAMMA)


# ------------------------------------------------------------------ invariants / snapping
class Snap:
    def __init__(self, m2_list, scale):
        self.targets = sorted(set([0.0] + [float(m) for m in m2_list]))
        self.scale = scale
        self.log = []

    def __call__(self, x):
        for t in self.targets:
            if abs(x - t) < 1e-9 * self.scale:
                if x != t:
                    self.log.append((x, t))
                return t
        return x


SNAP = None


def set_snap(m2_list, scale):
    global SNAP
    SNAP = Snap(m2_list, scale)


def inv(a, b=None):
    v = a if b is None else [x - y for x, y in zip(a, b)]
    return SNAP(float(mdot(v, v)))


# ------------------------------------------------------------------ scalar integrals (raw measure)
def a0(m2):
    if m2 == 0:
        return np.zeros(NL, complex)
    _state["calls"] += 1
    return to_raw(olo.one_point(complex(m2)))


def b0(p2, m0, m1):
    if p2 == 0 and m0 == 0 and m1 == 0:
        return np.zeros(NL, complex)
    _state["calls"] += 1
    return to_raw(olo.two_point(float(p2), complex(m0), complex(m1)))


def c0(r, m):
    p1, p2, p3 = inv(r[1]), inv(r[2], r[1]), inv(r[2])
    _state["calls"] += 1
    return to_raw(olo.three_point(p1, p2, p3, complex(m[0]), complex(m[1]), complex(m[2])))


def d0(r, m):
    p1, p2, p3, p4 = inv(r[1]), inv(r[2], r[1]), inv(r[3], r[2]), inv(r[3])
    p12, p23 = inv(r[2]), inv(r[3], r[1])
    _state["calls"] += 1
    return to_raw(olo.four_point(p1, p2, p3, p4, p12, p23, *[complex(x) for x in m]))


def gamma_eps_series():
    """Gamma(eps) mu-free Laurent: 1/eps - gamma + (gamma^2/2 + zeta2/2) eps  -> as Laurent (-2..0) and its eps^1."""
    return np.array([0, 1, -EG], dtype=complex), (EG ** 2 / 2 + ZETA2 / 2)


def bubble_lightlike(m0, m1, mu2):
    """Raw B0, B1 for p^2 = 0 (Gram-singular), B^mu = p^mu B1.  Delta = x m1 + (1-x) m0 (Feynman x on prop 1)."""
    if m0 == 0 and m1 == 0:
        z = np.zeros(NL, complex)
        return z, z
    G = np.array([0, 1, -EG], dtype=complex)
    if m0 == m1:
        L = math.log(m0 / mu2)
        B0 = G.copy()
        B0[2] += -L  # Gamma(eps)(m^2/mu^2)^-eps -> eps^0: -gamma - L
        return B0, -B0 / 2
    if m0 == 0:      # Delta = x m1:  B0 = Gamma(eps)(m1/mu2)^-eps/(1-eps),  B1 = -Gamma(eps)(m1/mu2)^-eps/(2-eps)
        m = m1
        f0, f1 = np.array([1, 1, 1], complex), np.array([0.5, 0.25, 0.125], complex)
    else:            # Delta = (1-x) m0: B0 same, B1 = -Gamma(eps)(m0/mu2)^-eps/((1-eps)(2-eps))
        m = m0
        f0 = np.array([1, 1, 1], complex)
        f1 = np.array([0.5, 0.75, 0.875], complex)
    L = math.log(m / mu2)
    ex = np.array([1, -L, L * L / 2], complex)  # (m/mu2)^-eps
    Gm = lt(G, ex)
    B0 = lt(Gm, f0)
    B1 = -lt(Gm, f1)
    return B0, B1


# ------------------------------------------------------------------ tensor algebra helpers
def sym3_a_X(a, X):
    """a^m X^{nr} + a^n X^{mr} + a^r X^{mn}; a real [4], X [4,4,3]."""
    return (np.einsum("m,nrk->mnrk", a, X) + np.einsum("n,mrk->mnrk", a, X) + np.einsum("r,mnk->mnrk", a, X))


def sym3_aa_v(a, v):
    return (np.einsum("m,n,rk->mnrk", a, a, v) + np.einsum("m,r,nk->mnrk", a, a, v) + np.einsum("n,r,mk->mnrk", a, a, v))


def lower(v):
    return ETA @ v


# ------------------------------------------------------------------ tensor integrals
_CACHE = {}


def _key(props):
    return tuple((tuple(round(float(c), 12) for c in r), float(m)) for r, m in props)


def tensor(props, P, mu2):
    """All tensor integrals up to rank P for propagators props = [(r (4,), m2), ...] in any frame."""
    key = (_key(props), P, mu2)
    if key in _CACHE:
        return _CACHE[key]
    a = np.array(props[0][0], dtype=float)
    shifted = [(np.array(r, float) - a, m) for r, m in props]
    T = _tensor0(shifted, P, mu2)
    if np.any(a):
        T = _shift(T, -a)  # k = k' - a
    _CACHE[key] = T
    return T


def _shift(T, a):
    """Given tensors of k', return tensors of k = k' + a (a real 4-vector)."""
    out = [T[0]]
    if len(T) > 1:
        out.append(T[1] + np.einsum("m,k->mk", a, T[0]))
    if len(T) > 2:
        g, t2 = T[2]
        t2n = t2 + np.einsum("m,nk->mnk", a, T[1]) + np.einsum("n,mk->mnk", a, T[1]) + np.einsum("m,n,k->mnk", a, a, T[0])
        out.append((g, t2n))
    if len(T) > 3:
        gV, t3 = T[3]
        g2, t2 = T[2]
        gVn = gV + np.einsum("m,k->mk", a, g2)
        t3n = t3 + sym3_a_X(a, t2) + sym3_aa_v(a, T[1]) + np.einsum("m,n,r,k->mnrk", a, a, a, T[0])
        out.append((gVn, t3n))
    return out


def _tensor0(props, P, mu2):
    """Frame with r_0 = 0."""
    N = len(props)
    r = [np.array(x[0], float) for x in props]
    m = [x[1] for x in props]
    Dser = lambda c: taylor_inv_lin(4 - c, -2)  # 1/(D - c)  # noqa: E731
    # scalar
    if N == 1:
        T0 = a0(m[0])
    elif N == 2:
        p2 = inv(r[1])
        if p2 == 0:
            B0, B1 = bubble_lightlike(m[0], m[1], mu2)
            out = [B0]
            if P >= 1:
                out.append(np.einsum("m,k->mk", r[1], B1))
            if P >= 2:
                raise NotImplementedError("rank-2 lightlike bubble not needed")
            return out
        T0 = b0(p2, m[0], m[1])
    elif N == 3:
        T0 = c0(r, m)
    elif N == 4:
        T0 = d0(r, m)
    else:
        raise ValueError(N)
    out = [T0]
    if P == 0:
        return out
    if N == 1:
        out.append(np.zeros((4, NL), complex))
        if P >= 2:
            out.append((lt(m[0] * T0, Dser(0)), np.zeros((4, 4, NL), complex)))
        if P >= 3:
            out.append((np.zeros((4, NL), complex), np.zeros((4, 4, 4, NL), complex)))
        return out
    n = N - 1
    R = np.array(r[1:])                     # [n, 4]
    G = np.array([[mdot(x, y) for y in R] for x in R])
    Gi = np.linalg.inv(G)
    f = np.array([inv(r[k]) - m[k] + m[0] for k in range(1, N)])
    pin = [tensor([props[j] for j in range(N) if j != k], max(P - 1, 0), mu2) for k in range(N)]  # pin[k]: D_k removed
    # rank 1
    rhs = np.array([0.5 * (pin[k + 1][0] - pin[0][0] - f[k] * T0) for k in range(n)])   # [n, 3]
    A1 = np.einsum("ij,jk->ik", Gi, rhs)
    T1 = np.einsum("im,ik->mk", R, A1)
    out.append(T1)
    if P == 1:
        return out
    # rank 2
    Rv = np.array([0.5 * (pin[k + 1][1] - pin[0][1] - f[k] * T1) for k in range(n)])       # [n, 4, 3]
    rl_R = np.einsum("lm,mn,knc->klc", R, ETA, Rv)                                        # r_l . R_k  [k, l, 3]
    c = np.einsum("jl,klc->kjc", Gi, rl_R)                                                 # [k, j, 3]
    tr_rhs = pin[0][0] + m[0] * T0
    A00 = lt(tr_rhs - np.einsum("kkc->c", c), Dser(N - 1))
    A2 = np.einsum("ik,kjc->ijc", Gi, c - np.einsum("kj,c->kjc", np.eye(n), A00))
    asym2 = float(np.max(np.abs(A2 - A2.transpose(1, 0, 2)))) / max(float(np.max(np.abs(A2))), 1e-300)
    _diag["asym2"] = max(_diag["asym2"], asym2)
    t2 = np.einsum("im,jn,ijc->mnc", R, R, A2)
    out.append((A00, t2))
    if P == 2:
        return out
    # rank 3
    g_rhs = np.array([0.5 * (pin[k + 1][2][0] - pin[0][2][0] - f[k] * A00) for k in range(n)])   # [n, 3]
    A00i = np.einsum("ik,kc->ic", Gi, g_rhs)
    V = np.einsum("im,ic->mc", R, A00i)
    R4 = np.array([0.5 * (pin[k + 1][2][1] - pin[0][2][1] - f[k] * t2) for k in range(n)])      # [n,4,4,3]
    proj = np.einsum("am,mn,knoc,op,bp->kabc", R, ETA, R4, ETA, R)                            # r_a . R4_k . r_b
    cc = np.einsum("ja,lb,kabc->kjlc", Gi, Gi, proj)
    I = np.eye(n)
    rhs3 = cc - np.einsum("kj,lc->kjlc", I, A00i) - np.einsum("kl,jc->kjlc", I, A00i)
    A3 = np.einsum("ik,kjlc->ijlc", Gi, rhs3)
    sc = max(float(np.max(np.abs(A3))), 1e-300)
    asym3 = max(float(np.max(np.abs(A3 - A3.transpose(1, 0, 2, 3)))), float(np.max(np.abs(A3 - A3.transpose(0, 2, 1, 3))))) / sc
    _diag["asym3"] = max(_diag["asym3"], asym3)
    t3 = np.einsum("im,jn,lr,ijlc->mnrc", R, R, R, A3)
    out.append((V, t3))
    return out


_diag = {"asym2": 0.0, "asym3": 0.0}


def reset():
    _CACHE.clear()
    _diag.update(asym2=0.0, asym3=0.0)
    _state["calls"] = 0
