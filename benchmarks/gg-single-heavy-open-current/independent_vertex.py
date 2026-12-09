"""Independent closed-top subloops for the single-heavy factorised gg -> ttH group.

* Massive vacuum polarisation: P_h(eps) = -8K Gamma(eps) int_0^1 x(1-x) (mu^2/(m^2 - x(1-x) s - i0))^eps dx,
  K = 1/(2 16 pi^2), the exact massive analogue of the analytic light factor used by the light benchmark
  (review_dirac.analytic_light_factors). The heavy bubble vector is P_h/P_l times the native massless vector.
* Massive three-gluon triangle: direct Feynman parametrisation of
      int (i/16pi^2) mu^{2eps} d^Dk/(i pi^{D/2}) Tr[ i e1slash i(k1slash+m) ... ] / prod (k_i^2-m^2)
  with its own Dirac matrices, the HV pairing sum_{alpha in D} g^alpha X g_alpha = sum_{alpha<4} + (D-4) g5 X g5,
  and a complex contour rho -> rho + i lam rho(1-rho) in the s-channel Feynman-parameter pair (Im Delta < 0).
  Only the native momentum routing (edge momenta and fermion flow) and the external polarisation vectors are shared.
"""

import math

import mpmath as mp
import numpy as np

# ------------------------------------------------------------- own Dirac algebra (Dirac representation)
I2 = np.eye(2, dtype=complex)
SIG = [
    np.array([[0, 1], [1, 0]], complex),
    np.array([[0, -1j], [1j, 0]], complex),
    np.array([[1, 0], [0, -1]], complex),
]
Z2 = np.zeros((2, 2), complex)
G = [np.block([[I2, Z2], [Z2, -I2]])] + [np.block([[Z2, s], [-s, Z2]]) for s in SIG]
G5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
ONE = np.eye(4, dtype=complex)
METRIC = np.array([1.0, -1.0, -1.0, -1.0])


def sl(v):
    return v[0] * G[0] - v[1] * G[1] - v[2] * G[2] - v[3] * G[3]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def P_heavy(s, m2, mu2, orders=(-1, 0, 1, 2), dps=30):
    """Laurent coefficients of the massive P_h; the x-integral is split at the two thresholds x(1-x)=m^2/s."""
    with mp.workdps(dps):
        s, m2, mu2 = mp.mpf(s), mp.mpf(m2), mp.mpf(mu2)
        K = mp.mpf(1) / (2 * 16 * mp.pi**2)
        kmax = max(orders) + 1
        if s > 4 * m2:
            r = mp.sqrt(1 - 4 * m2 / s)
            cuts = [0, (1 - r) / 2, mp.mpf(1) / 2, (1 + r) / 2, 1]
        else:
            cuts = [0, mp.mpf(1) / 2, 1]

        def L(x):
            d = m2 - x * (1 - x) * s
            return mp.log(mu2 / abs(d)) + (
                1j * mp.pi if d < 0 else 0
            )  # log(mu^2/(d - i0))

        M = [
            mp.quad(lambda x, k=k: x * (1 - x) * L(x) ** k, cuts)
            for k in range(kmax + 1)
        ]
        # Gamma(eps) * sum_k eps^k M_k / k!
        g = mp.taylor(lambda e: mp.gamma(1 + e), 0, kmax + 1)  # eps Gamma(eps)
        out = {}
        for n in orders:  # coefficient of eps^n of Gamma(eps) sum_k eps^k M_k/k!
            acc = 0
            for k in range(kmax + 1):
                j = n + 1 - k
                if 0 <= j < len(g):
                    acc += g[j] * M[k] / mp.factorial(k)
            out[n] = complex(-8 * K * acc)
        return out


# ------------------------------------------------------------- massive triangle by Feynman parameters
def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


class Triangle:
    """Closed loop with propagators k + r_i (mass m) along the fermion flow, vertex i between propagator i-1
    and propagator i (cyclic, fermion flows from propagator i-1 into the vertex and out along propagator i).
    Trace (against the flow): Tr[ V_n S_{n-1} ... ] built explicitly."""

    def __init__(self, rs, m, s_pair, s):
        self.rs = [np.asarray(r, float) for r in rs]
        self.m = m
        self.pair = (
            s_pair  # indices (a, b) of the two propagators with (r_a - r_b)^2 = s
        )
        self.s = s
        n = len(rs)
        for i in range(n):
            for j in range(i + 1, n):
                d = self.rs[i] - self.rs[j]
                inv = mdot(d, d)
                want = s if {i, j} == set(s_pair) else 0.0
                assert abs(inv - want) < 1e-6 * max(1, abs(s)), (i, j, inv, want)

    def nodes(self, N, lam):
        tx, tw = gauss(N)
        a, b = self.pair
        c = 3 - a - b
        T, U = np.meshgrid(tx, tx, indexing="ij")
        WT, WU = np.meshgrid(tw, tw, indexing="ij")
        rho = T + 1j * lam * T * (1 - T)
        drho = 1 + 1j * lam * (1 - 2 * T)
        # second deformation in the face variable keeps Im Delta < 0 on the x_c = 0 (s-channel bubble) face
        lt = getattr(self, "lam_t", 0.5)
        t = U + 1j * lt * U * (1 - U) * (1 - 2 * U)
        dt = 1 + 1j * lt * (1 - 6 * U + 6 * U**2)
        x = [None] * 3
        x[a], x[b], x[c] = (rho * t).ravel(), (rho * (1 - t)).ravel(), (1 - rho).ravel()
        return x, (WT * WU * rho * drho * dt).ravel()

    def numerators(self, x, vecs, order):
        """Vectorised over Feynman-parameter nodes: N0, N2a (4-dim index pair sums) and N2b (gamma5-conjugated
        extra-dimensional pair, multiplied by D-4 outside)."""
        P = sum(xi[:, None] * r[None, :] for xi, r in zip(x, self.rs))
        A = []
        for r in self.rs:
            a = r[None, :] - P
            A.append(
                np.einsum("nm,mij->nij", a * METRIC[None, :], np.array(G))
                + self.m * ONE[None]
            )
        V = [np.broadcast_to(sl(v), (len(x[0]), 4, 4)) for v in vecs]
        seq_v, seq_p = order

        def chain(mats):
            out = mats[0]
            for M in mats[1:]:
                out = out @ M
            return out

        tr = lambda M: np.einsum("nii->n", M)
        N0 = tr(
            chain(
                [
                    V[seq_v[0]],
                    A[seq_p[0]],
                    V[seq_v[1]],
                    A[seq_p[1]],
                    V[seq_v[2]],
                    A[seq_p[2]],
                ]
            )
        )
        N2a = 0
        N2b = 0
        g5 = np.broadcast_to(G5, V[0].shape)
        for i in range(3):
            for j in range(i + 1, 3):
                for al in range(4):
                    ga = np.broadcast_to(G[al], V[0].shape)
                    mats = []
                    for k in range(3):
                        mats += [V[seq_v[k]], ga if k in (i, j) else A[seq_p[k]]]
                    N2a = N2a + METRIC[al] * tr(chain(mats))
                pre = (
                    chain(
                        [
                            V[seq_v[k2]] if t == 0 else A[seq_p[k2]]
                            for k2 in range(i + 1)
                            for t in (0, 1)
                        ][:-1]
                    )
                    if True
                    else None
                )
                # explicit: [V0 A0 V1 A1 V2 A2] with slots i, j removed; inside string conjugated by gamma5
                items = []
                for k in range(3):
                    items.append(("M", V[seq_v[k]]))
                    items.append(
                        ("O" if k == i else "C" if k == j else "M", A[seq_p[k]])
                    )
                pre, mid, post, state = [], [], [], 0
                for kind, M in items:
                    if kind in ("O", "C"):
                        state += 1
                        continue
                    (pre, mid, post)[state].append(M)
                ident = np.broadcast_to(ONE, V[0].shape)
                Mpre = chain(pre) if pre else ident
                Mmid = chain(mid) if mid else ident
                Mpost = chain(post) if post else ident
                N2b = N2b + tr(Mpre @ (g5 @ Mmid @ g5) @ Mpost)
        return N0, N2a, N2b

    def evaluate(self, vecs, order, mu2, N=160, lam=0.6, orders=(-1, 0, 1, 2)):
        """Laurent coefficients of the block (without colour and closed-loop sign):
        (i/16pi^2) mu^{2e} int d^Dk/(i pi^{D/2}) Tr[(i gamma)(i S)...] / prod D."""
        kmax = max(orders) + 2
        x, w = self.nodes(N, lam)
        a, b = self.pair
        Delta = self.m**2 - self.s * x[a] * x[b]
        L = np.log(Delta / mu2)
        N0, N2a, N2b = self.numerators(x, vecs, order)
        pw = [(-L) ** k / math.factorial(k) for k in range(kmax + 1)]
        mom0 = np.array([np.sum(w * N0 / Delta * q) for q in pw])
        mom2a = np.array([np.sum(w * N2a * q) for q in pw])
        mom2b = np.array([np.sum(w * N2b * q) for q in pw])
        with mp.workdps(30):
            g1 = [complex(v) for v in mp.taylor(lambda e: mp.gamma(1 + e), 0, kmax + 1)]
        g0 = g1  # eps Gamma(eps) = Gamma(1+eps)
        pref = (1j / (16 * math.pi**2)) * (1j**3) * (1j**3)
        out = {}
        for n in orders:
            acc = 0j
            for k in range(kmax + 1):
                j = n - k
                if 0 <= j < len(g1):
                    acc += -g1[j] * mom0[k]
                j1 = n + 1 - k
                if 0 <= j1 < len(g0):
                    acc += 0.5 * g0[j1] * mom2a[k]
                if 0 <= j < len(g0):
                    acc += 0.5 * g0[j] * (-2) * mom2b[k]
            out[n] = pref * acc
        return out
