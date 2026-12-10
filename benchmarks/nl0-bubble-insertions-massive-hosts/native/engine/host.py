"""One-loop host integrals with one massless line at power nu_d = nu0 + eps, Born-projected (own code).

  H = int d^Dk/(i pi^(D/2))  Tr[ Num(k) K ] / ( A_d^(nu_d) prod_i A_i ),   A_i = -(s_i k + r_i)^2 + m_i^2 - i0

Numerator Num(k): a product of 4-dim matrices, loop slashes (s_i kslash + rslash_i [+ m_i]) and gamma matrices whose
D-dimensional indices are contracted in pairs (the metric part of the dressed propagator).

Method
  * Feynman parameters, shift k = l - Q/U; symmetric integration of l (all pairings), Dirac algebra in HV by the
    exact 4 + (D-4) split: every contracted pair is either four-dimensional (explicit sum) or extra-dimensional
    (gamma_5 x i Gamma_a); the extra-space traces are exact polynomials in n = D - 4 obtained from explicit
    Euclidean Clifford matrices at n = 0, 2, 4, 6 (degree <= number of pairs).  Everything else is 4x4 complex.
  * Projective Feynman-parameter integral: primary sectors (Cheng-Wu x_sigma = 1), Duffy split of each sector,
    contour deformation z = t - i lam t(1-t) dF/dt, tanh-sinh quadrature in both variables.
  * eps expansion under the integral sign: exp(eps L(x)) with L = log x_d - 2 log F + 3 log U expanded to HI
    orders (log F on the F - i0 sheet); Gamma functions expanded analytically.  No Cauchy circle.
"""
import itertools
import math
import numpy as np
import series as sr
from kin import G4, G5, I4, ETA, sl, mdot

# ------------------------------------------------------------- extra-dimensional Clifford factors
def _euclid_cliff(n):
    """n even: n hermitian matrices squaring to 1, anticommuting (Jordan-Wigner), size 2^(n/2)"""
    if n == 0:
        return np.zeros((0, 1, 1), complex)
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex)
    s3 = np.diag([1, -1]).astype(complex); one = np.eye(2, dtype=complex)
    k = n // 2
    out = []
    for j in range(k):
        for s in (s1, s2):
            M = np.array([[1]], complex)
            for i in range(k):
                M = np.kron(M, s3 if i < j else (s if i == j else one))
            out.append(M)
    return np.array(out)


_EXTRA_CACHE = {}


def extra_factor(pattern):
    """pattern: tuple of pair labels in slot order, each label appearing twice, e.g. (0,1,0,1).
    Returns polynomial coefficients in n = D-4 (ascending) of
        sum_{a,b,... in extra dims} prod(eta) normalised tr[ prod (i Gamma) ]  (eta = -1 for extra dims)."""
    key = tuple(pattern)
    if key in _EXTRA_CACHE:
        return _EXTRA_CACHE[key]
    labels = sorted(set(pattern))
    P = len(labels)
    ns = [0, 2, 4, 6, 8][:P + 2]
    vals = []
    for n in ns:
        if n == 0:
            vals.append(0.0 if P > 0 else 1.0)
            continue
        Gm = _euclid_cliff(n)
        dim = Gm.shape[1]
        tot = 0
        for idx in itertools.product(range(n), repeat=P):
            M = np.eye(dim, dtype=complex)
            for lab in pattern:
                M = M @ (1j * Gm[idx[labels.index(lab)]])
            tot += (-1) ** P * np.trace(M) / dim
        vals.append(tot.real)
    coef = np.polyfit(np.array(ns, float), np.array(vals), P)[::-1]
    coef = np.round(coef, 9)
    chk = [sum(c * n ** i for i, c in enumerate(coef)) for n in ns]
    assert np.allclose(chk, vals, atol=1e-9), (pattern, vals, chk)
    _EXTRA_CACHE[key] = coef
    return coef


def matchings(items):
    """perfect matchings of a list (positions)"""
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        b = items[i]
        rest = items[1:i] + items[i + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


GLOW = [ETA[m, m] * G4[m] for m in range(4)]


def chain_pairs(slots, pairs, K):
    """slots: list of 4x4 matrices or ('P', label); pairs: labels; returns polynomial in n of
    sum over 4d/extra assignment of each pair, of Tr[chain K] * extra factor."""
    labels = sorted(set(lab for s in slots if isinstance(s, tuple) for lab in [s[1]]))
    P = len(labels)
    total = np.zeros(P + 1, complex)
    for assign in itertools.product((0, 1), repeat=P):      # 0: four-dimensional, 1: extra
        ext_labels = [labels[i] for i in range(P) if assign[i]]
        four = [labels[i] for i in range(P) if not assign[i]]
        if ext_labels:
            pat = tuple(s[1] for s in slots if isinstance(s, tuple) and s[1] in ext_labels)
            # relabel
            rl = {l: i for i, l in enumerate(sorted(set(pat)))}
            ef = extra_factor(tuple(rl[x] for x in pat))
        else:
            ef = np.array([1.0])
        acc = 0j
        for idx in itertools.product(range(4), repeat=len(four)):
            amap = dict(zip(four, idx))
            M = I4
            for s in slots:
                if isinstance(s, tuple):
                    lab = s[1]
                    if lab in amap:
                        mu = amap[lab]
                        # contracted pair: gamma^mu ... gamma_mu
                        M = M @ G4[mu] if s[2] == 'up' else M @ GLOW[mu]
                    else:
                        M = M @ G5
                else:
                    M = M @ s
            acc += np.trace(M @ K)
        for i, c in enumerate(ef):
            total[i] += c * acc
    return total


# ------------------------------------------------------------- numerator tables
class Host:
    """props: list of (s, r(4-vector), m); index 0 is the dressed massless line.
    factors: list describing the host string left -> right:
        ('pair', label)                    gamma with a D-dim index contracted with the other end of the pair
        ('k', i, withmass)                 slash of the momentum of propagator i (s_i k + r_i) [+ m_i]
        ('mat', key)                       a fixed 4x4 matrix looked up in mats[key] (may depend on an open index)
    nu0: 1 (metric, dressed line power 1+eps) or 2 (longitudinal, 2+eps)."""

    def __init__(self, props, factors, nu0):
        self.props = props
        self.factors = factors
        self.nu0 = nu0
        self.n = len(props)
        self.q = [p[0] * np.asarray(p[1], float) for p in props]

    def table(self, mats, K):
        """T[j][e] -> polynomial in n = D-4 (np array), for closing matrix K; mats: key -> 4x4"""
        n = self.n
        opts = []
        for f in self.factors:
            if f[0] == 'k':
                i, withmass = f[1], f[2]
                s, r, m = self.props[i]
                o = [('l', s)]
                for j in range(n):
                    v = np.asarray(r, float) - s * self.q[j]
                    M = sl(v) + (m * I4 if withmass else 0 * I4)
                    o.append(('x', j, M))
                opts.append(o)
            else:
                opts.append([f])
        T = {}
        for choice in itertools.product(*opts):
            e = [0] * n
            lpos = []
            coef = 1.0
            slots = []
            for pos, c in enumerate(choice):
                if c[0] == 'l':
                    lpos.append(len(slots))
                    coef *= c[1]
                    slots.append(None)
                elif c[0] == 'x':
                    e[c[1]] += 1
                    slots.append(c[2])
                elif c[0] == 'pair':
                    slots.append(('P', 'm%s' % c[1], 'up' if sum(1 for s in slots if isinstance(s, tuple) and s[1] == 'm%s' % c[1]) == 0 else 'lo'))
                elif c[0] == 'mat':
                    slots.append(mats[c[1]])
            if len(lpos) % 2:
                continue
            j = len(lpos) // 2
            tot = None
            for mt in matchings(lpos):
                sl_ = list(slots)
                for a, (p1, p2) in enumerate(mt):
                    sl_[p1] = ('P', 'l%d' % a, 'up')
                    sl_[p2] = ('P', 'l%d' % a, 'lo')
                val = chain_pairs(sl_, None, K)
                tot = val if tot is None else _padd(tot, val)
            key = (j, tuple(e))
            T[key] = _padd(T.get(key, np.zeros(1, complex)), coef * tot)
        return T

    # ---------------------------------------------------------------- Feynman-parameter integrals
    def Fquad(self):
        """F(x) = U sum x_i m_i^2 - sum_{i<j} x_i x_j (q_i - q_j)^2 as symmetric matrix A (F = x^T A x)"""
        n = self.n
        A = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                mi2 = self.props[i][2] ** 2
                mj2 = self.props[j][2] ** 2
                A[i, j] += 0.5 * (mi2 + mj2)
                if i != j:
                    d = self.q[i] - self.q[j]
                    A[i, j] -= 0.5 * mdot(d, d)
        return A

    def integrals(self, T, N=80, lam=0.5, hmax=3.0, integer_power=False):
        """J[(j,e)][k] = coefficient of eps^k of  int_simplex z_d^(nu_d-1) z^e F(z)^(p0 - 2 eps)
        over the deformed simplex (sum z = 1),  p0 = 2 + j - N0.
        Charts: primary sectors (x_sigma largest, x = (1,t)/U) with a Duffy split at t = 0 (n = 3).
        Deformation (global, chart independent): z_i = x_i - i lam x_i (dF/dx_i - 2F), F = x^T A x;
        it keeps sum z = 1, fixes the corners, moves edge interiors within their edges, Im F(z) <= 0."""
        n = self.n
        A = self.Fquad()
        K = sr.HI + 4
        u, wu = tanh_sinh(N, hmax)
        js = sorted(set(j for j, e in T))
        es = {j: sorted(set(e for jj, e in T if jj == j)) for j in js}
        na = max(len(v) for v in T.values())
        Tm = {j: np.array([np.pad(T[(j, e)], (0, na - len(T[(j, e)]))) for e in es[j]]) for j in js}   # (#e, na)
        res = {(j, a): np.zeros(K, complex) for j in js for a in range(na)}
        worst_imF = 0.0
        scale = np.max(np.abs(A))
        lam_eff = lam / scale
        N0 = self.n + (self.nu0 - 1)
        for sig in range(n):
            others = [i for i in range(n) if i != sig]
            if n == 2:
                charts = [(u.reshape(-1, 1), wu)]
            else:
                U_, W_ = np.meshgrid(u, u, indexing='ij')
                WW = np.outer(wu, wu)
                uu, ww, wt = U_.ravel(), W_.ravel(), WW.ravel()
                charts = [(np.stack([uu * ww, ww], 1), wt * ww), (np.stack([ww, uu * ww], 1), wt * ww)]
            for tt, wt in charts:
                Ut = 1 + tt.sum(1)
                x = np.ones((len(tt), n))
                x[:, others] = tt
                x = x / Ut[:, None]
                wchart = wt * Ut ** (-n)
                Ax = x @ A
                F0 = np.einsum('pi,pi->p', x, Ax)
                h = 2 * Ax - 2 * F0[:, None]
                z = x - 1j * lam_eff * x * h
                # dz_i/dx_k (all x independent) = delta_ik (1 - i lam h_i) - i lam x_i (2 A_ik - 4 (Ax)_k)
                dz = (-1j * lam_eff) * x[:, :, None] * (2 * A[None, :, :] - 4 * Ax[:, None, :])
                idx = np.arange(n)
                dz[:, idx, idx] += 1 - 1j * lam_eff * h
                # independent coordinates: others; direction d_b = e_b - e_sig
                J = dz[:, others][:, :, others] - dz[:, others][:, :, [sig]]
                jac = np.linalg.det(J) if n > 2 else J[:, 0, 0]
                F = np.einsum('pi,ij,pj->p', z, A, z)
                worst_imF = max(worst_imF, float(np.max(F.imag / np.abs(F))))
                logF = np.log(F.real + 1j * np.minimum(F.imag, -0.0))
                zd = z[:, 0]
                # dressed line power nu0 + eps: x_d^eps F^(-2 eps); integer_power (control only): F^(-eps)
                L = -logF if integer_power else np.log(zd) - 2 * logF
                Lk = [np.ones(len(tt), complex)]
                for k in range(1, K):
                    Lk.append(Lk[-1] * L / k)
                Lk = np.array(Lk)
                base_w = jac * wchart
                for j in js:
                    p0 = 2 + j - N0
                    E = np.array(es[j])                                   # (#e, n)
                    mono = np.prod(z[:, None, :] ** E[None, :, :], axis=2)  # (pts, #e)
                    num = mono @ Tm[j]                                    # (pts, na): numerator per power of n
                    f = (base_w * zd ** (self.nu0 - 1) * F ** p0)[:, None] * num
                    for a in range(na):
                        res[(j, a)] += Lk @ f[:, a]
        return res, dict(worst_imF_over_absF=worst_imF, N=N, lam=lam)

    def value(self, J, integer_power=False):
        """Laurent series of int d^Dk/(i pi^{D/2}) Tr[Num K]/(...): J from integrals()"""
        total = sr.S(0, [0])
        N0 = self.n + (self.nu0 - 1)
        for (j, a), Jk in J.items():
            if not np.any(Jk):
                continue
            # (D-4)^a = (-2 eps)^a
            g = sr.gamma_int(N0 - j - 2, 1.0 if integer_power else 2.0) * sr.S(a, [(-2.0) ** a])
            total = total + g * sr.S(0, Jk) * ((-0.5) ** j)
        if integer_power:
            return total * (1.0 / float(np.prod(np.arange(1, self.nu0))))
        return total * sr.inv(sr.gamma_int(self.nu0, 1.0))


def _padd(a, b):
    n = max(len(a), len(b))
    out = np.zeros(n, complex)
    out[:len(a)] += a
    out[:len(b)] += b
    return out


def tanh_sinh(N, hmax=3.0):
    """N nodes on (0,1): x = (1 + tanh(pi/2 sinh tau))/2, tau in [-hmax, hmax]"""
    h = 2 * hmax / (N - 1)
    tau = np.linspace(-hmax, hmax, N)
    a = 0.5 * np.pi * np.sinh(tau)
    x = 0.5 * (1 + np.tanh(a))
    # use 1 - x = 0.5*(1 - tanh a) = 1/(1+exp(2a)) accurately
    x = 1.0 / (1.0 + np.exp(-2 * a))
    w = h * 0.5 * np.pi * np.cosh(tau) / (2 * np.cosh(a) ** 2)
    return x, w
