"""Genuinely independent (ZERO secdec1l, ZERO DE/tanh-sinh cutoff, ZERO sector decomposition)
high-dimension-shift one-loop scalar integral engine for N = 2, 3, 4, 5 at D = 6 - 2*eps and
higher dimensions.

Mathematical basis:
  I_N^{D} = (-1)^N Gamma(N - D/2) int_{Delta_{N-1}} d^{N-1}x (F(x) - i0)^{D/2 - N},
  F(x) = x^T S x,  S_{ij} = (m_i^2 + m_j^2 - p_{ij}^2)/2.

Exact dimension-shift recurrence (for all complex D via analytic continuation):
  S b = 1,  B = sum_i b_i  (solved in exact rational Fraction arithmetic),
  I_N^{D} = -1/2 sum_{i=0}^{N-1} b_i I_{N-1,i}^{D} + 1/2 (N - 1 - D) B I_N^{D+2}.

By shifting upward from D0 = 6 - 2*eps to D_top = 2*(N + m_pow) - 2*eps (m_pow = 2 or 3),
the top-level integrand becomes (F(Z))^{m_pow - eps} with m_pow >= 2 (C^1 or C^2 smooth even
at the Landau hypersurface F = 0, eliminating the 1/F^2 and 1/F near-threshold spikes around
s = 4.08454 = 4 m_t^2 + 0.08454!). The 1/eps UV poles of the higher-D integrals cancel
identically in I_N^{6-2eps}, providing an exact built-in conditioning and roundoff diagnostic.

Two genuinely distinct epsilon-extraction modes are implemented:
  1. Direct analytic epsilon-Taylor expansion (zero Cauchy-circle truncation error).
  2. Finite complex epsilon evaluation on a Cauchy circle |eps| = r + DFT extraction.

All contour deformations use the exact polynomial homogeneous simplex Soper map:
  Z_i(x) = x_i - i eta x_i (g_i - 2 F(x)),  g = 2 S x,  eta = eta0 / max(1, max|S|),
for which sum_i Z_i = 1 and Im F(Z) = -eta sum_i x_i (g_i - 2 F)^2 <= 0 identically everywhere
on the simplex for all eta > 0 (exact -i0 causal physical sheet).
"""
import hashlib
import itertools
import json
import math
from fractions import Fraction

import numpy as np

EULER = 0.57721566490153286061
ZETA = {
    2: math.pi**2 / 6.0,
    3: 1.2020569031595942854,
    4: math.pi**4 / 90.0,
    5: 1.0369277551433699263,
    6: math.pi**6 / 945.0,
    7: 1.0083492773819228268,
    8: math.pi**8 / 9450.0,
}

_GL_CACHE = {}


def gl01(n):
    if n not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL_CACHE[n] = (0.5 * (x + 1.0), 0.5 * w)
    return _GL_CACHE[n]


def log_below(z):
    """Exact log(z - i0) on the causal lower-half-plane sheet: arg in (-3*pi/2, pi/2]."""
    z = np.asarray(z, dtype=complex)
    ang = np.angle(z)
    ang = np.where(ang > 0.5 * math.pi, ang - 2.0 * math.pi, ang)
    return np.log(np.abs(z)) + 1j * ang


def cgamma_1p(z):
    """Complex Gamma(1 + z) for |z| < 0.5 via Lanczos/zeta series (accurate to ~1e-16)."""
    z = np.asarray(z, dtype=complex)
    # Use Euler-Maclaurin zeta(k) up to k=32 for full binary64 accuracy on |z| <= 0.25
    lg = -EULER * z
    zp = z.copy()
    for k in range(2, 34):
        zp = zp * z
        if k in ZETA:
            zk = ZETA[k]
        else:
            # Fast Euler-Maclaurin for zeta(k)
            n = 24
            zk = sum(j ** (-k) for j in range(1, n)) + (n ** (1 - k)) / (k - 1) + 0.5 * (n ** (-k))
        lg = lg + ((-1) ** k) * zk * zp / k
    return np.exp(lg)


def cgamma_neg_m(m, eps_arr):
    """Complex Gamma(-m + eps) for integer m >= 0 at complex eps_arr (0 < |eps| < 0.5)."""
    out = cgamma_1p(eps_arr) / eps_arr
    for j in range(1, m + 1):
        out = out / (eps_arr - float(j))
    return out


def poly_mul_trunc(a, b, K):
    out = np.zeros(K, dtype=complex)
    la, lb = min(len(a), K), min(len(b), K)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, K - i)
        out[i : i + lim] += ai * b[:lim]
    return out


def gamma_1p_series(K):
    lg = np.zeros(K, dtype=float)
    if K > 1:
        lg[1] = -EULER
    for k in range(2, K):
        lg[k] = ((-1) ** k) * ZETA[k] / k
    out = np.zeros(K, dtype=float)
    out[0] = 1.0
    for n in range(1, K):
        out[n] = sum(k * lg[k] * out[n - k] for k in range(1, n + 1)) / n
    return out


def gamma_neg_m_shift(m, K):
    """Power series of eps * Gamma(-m + eps) of length K (so Gamma(-m + eps) = (1/eps) * out)."""
    out = gamma_1p_series(K).astype(complex)
    for j in range(1, m + 1):
        inv_j = 1.0 / float(j)
        geom = np.array([-inv_j * (inv_j**k) for k in range(K)], dtype=complex)
        out = poly_mul_trunc(out, geom, K)
    return out


def build_S_matrix(m2, pairs):
    N = len(m2)
    S = np.zeros((N, N), dtype=float)
    for i in range(N):
        S[i, i] = float(m2[i])
        for j in range(i + 1, N):
            S[i, j] = S[j, i] = 0.5 * (float(m2[i]) + float(m2[j]) - float(pairs[(i, j)]))
    return S


def solve_recurrence_b_exact(m2_frac, pairs_frac):
    """Exact rational solution of S b = 1, B = sum b_i over fractions.Fraction (returns None if singular)."""
    N = len(m2_frac)
    A = [[Fraction(0)] * (N + 1) for _ in range(N)]
    for i in range(N):
        A[i][i] = Fraction(m2_frac[i])
        A[i][N] = Fraction(1)
        for j in range(i + 1, N):
            v = (Fraction(m2_frac[i]) + Fraction(m2_frac[j]) - Fraction(pairs_frac[(i, j)])) / 2
            A[i][j] = A[j][i] = v
    for col in range(N):
        piv = None
        for r in range(col, N):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(N):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [a - fac * b for a, b in zip(A[r], A[col])]
    b = [A[i][N] for i in range(N)]
    return b, sum(b)


def canonical_key(m2_frac, pairs_frac):
    """Independent canonical integral key matching definitions.json (lex-min over S_N permutations)."""
    N = len(m2_frac)
    best = None
    for perm in itertools.permutations(range(N)):
        pm = tuple(Fraction(m2_frac[i]) for i in perm)
        pp = tuple(
            Fraction(pairs_frac[(min(perm[a], perm[b]), max(perm[a], perm[b]))])
            for a in range(N)
            for b in range(a + 1, N)
        )
        cand = (pm, pp)
        if best is None or cand < best:
            best = cand
    return best


def key_hash_from_geom(m2_frac, pairs_frac):
    """Exact 16-hex SHA256 key matching defs.py (reimplemented independently without importing defs.py)."""
    pm, pp = canonical_key(m2_frac, pairs_frac)
    txt = json.dumps([[str(x) for x in pm], [str(x) for x in pp]])
    return hashlib.sha256(txt.encode("utf-8")).hexdigest()[:16]


def geometry_from_defs(u_entry, point_dict):
    """Extract exact rational (m2_frac, pairs_frac) from definitions.json entry."""
    MASS = {"zero": Fraction(0), "top": Fraction(1)}
    inv = [Fraction(1), Fraction(point_dict["h"])] + [Fraction(c) for c in point_dict["coordinates"]]
    N = u_entry["lines"]
    m2 = [MASS[x] for x in u_entry["masses"]]
    pairs = {}
    it = iter(u_entry["intervals"])
    for i in range(N):
        for j in range(i + 1, N):
            pairs[(i, j)] = sum(Fraction(c) * x for c, x in zip(next(it), inv))
    return m2, pairs


def conditioning_diagnostics(m2_frac, pairs_frac):
    """Compute exact Cayley/Gram/threshold conditioning metrics for an N-point integral."""
    N = len(m2_frac)
    S = build_S_matrix(m2_frac, pairs_frac)
    sol = solve_recurrence_b_exact(m2_frac, pairs_frac)
    eigs = np.linalg.eigvalsh(S)
    detS = float(np.linalg.det(S))
    condS = float(np.linalg.cond(S))
    b_f = [float(x) for x in sol[0]] if sol is not None else None
    B_f = float(sol[1]) if sol is not None else None
    # Note: det([[0, 1^T], [1, S]]) = -det(S) * B, proportional to the external Gram determinant!
    cayley_border_det = (-detS * B_f) if B_f is not None else None
    near_thr = []
    for (i, j), v in sorted(pairs_frac.items()):
        if m2_frac[i] == 1 and m2_frac[j] == 1:
            vf = float(v)
            if vf > 3.5:
                near_thr.append({"pair": [i, j], "p2": vf, "p2_minus_4mt2": vf - 4.0})
    return {
        "N": N,
        "masses": [int(x) for x in m2_frac],
        "B": B_f,
        "b": b_f,
        "max_abs_b": max(abs(x) for x in b_f) if b_f is not None else None,
        "det_S": detS,
        "cayley_border_det_minus_B_detS": cayley_border_det,
        "cond_S": condS,
        "eigvals_S": [float(x) for x in eigs],
        "min_abs_eig_S": float(np.min(np.abs(eigs))),
        "near_threshold_massive_pairs": near_thr,
    }


# ---------------------------------------------------------------------------
# Exact 1D bubble & degenerate [0, 0, 1] triangle base cases (both modes!)
# ---------------------------------------------------------------------------
def _bubble_roots(m0, m1, p01):
    a, b, c = p01, m1 - m0 - p01, m0
    pts = [0.0, 1.0]
    if abs(a) > 1e-15:
        disc = b * b - 4.0 * a * c
        if disc >= 0.0:
            sd = math.sqrt(disc)
            for r in ((-b - sd) / (2.0 * a), (-b + sd) / (2.0 * a)):
                if 1e-14 < r < 1.0 - 1e-14:
                    pts.append(r)
    elif abs(b) > 1e-15:
        r = -c / b
        if 1e-14 < r < 1.0 - 1e-14:
            pts.append(r)
    return a, b, c, sorted(set(pts))


def eval_bubble_series(m0, m1, p01, m_pow, K, n_gl=64):
    if abs(m0) < 1e-15 and abs(m1) < 1e-15 and abs(p01) < 1e-15:
        return np.zeros(K, dtype=complex)
    a, b, c, pts = _bubble_roots(m0, m1, p01)
    s, ws = gl01(n_gl)
    s4, ds4 = s**4, 4.0 * (s**3) * ws
    acc = np.zeros(K, dtype=complex)
    for lo, hi in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (lo + hi)
        hL = mid - lo
        Fmid = a * mid * mid + b * mid + c
        for side in ("L", "R"):
            x = (lo + hL * s4) if side == "L" else (hi - hL * s4)
            wx = hL * ds4
            F = a * x * x + b * x + c
            if Fmid >= 0.0:
                Fabs = np.maximum(F, 1e-300)
                logF = np.log(Fabs) + 0j
                Fz = Fabs + 0j
            else:
                Fabs = np.maximum(-F, 1e-300)
                logF = np.log(Fabs) - 1j * math.pi
                Fz = -Fabs - 0j
            base = (Fz**m_pow) if m_pow != 0 else np.ones_like(Fz)
            cur = wx * base
            for k in range(K):
                acc[k] += np.sum(cur)
                if k + 1 < K:
                    cur = cur * (-logF) / (k + 1)
    return acc


def eval_bubble_cauchy(m0, m1, p01, m_pow, eps_arr, n_gl=64):
    if abs(m0) < 1e-15 and abs(m1) < 1e-15 and abs(p01) < 1e-15:
        return np.zeros(len(eps_arr), dtype=complex)
    a, b, c, pts = _bubble_roots(m0, m1, p01)
    s, ws = gl01(n_gl)
    s4, ds4 = s**4, 4.0 * (s**3) * ws
    acc = np.zeros(len(eps_arr), dtype=complex)
    for lo, hi in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (lo + hi)
        hL = mid - lo
        Fmid = a * mid * mid + b * mid + c
        for side in ("L", "R"):
            x = (lo + hL * s4) if side == "L" else (hi - hL * s4)
            wx = hL * ds4
            F = a * x * x + b * x + c
            if Fmid >= 0.0:
                logF = np.log(np.maximum(F, 1e-300)) + 0j
            else:
                logF = np.log(np.maximum(-F, 1e-300)) - 1j * math.pi
            for ke, e in enumerate(eps_arr):
                acc[ke] += np.sum(wx * np.exp((m_pow - e) * logF))
    return acc


def _eval_1d_s_linear_series(p_s, q_lin, a0, a1, m_extra_om, K, n_gl=64):
    pts = [0.0, 1.0]
    da = a1 - a0
    if abs(da) > 1e-15:
        r = -a0 / da
        if 1e-14 < r < 1.0 - 1e-14:
            pts.append(r)
    pts = sorted(set(pts))
    s_n, ws_n = gl01(n_gl)
    s4, ds4 = s_n**4, 4.0 * (s_n**3) * ws_n
    acc = np.zeros(K, dtype=complex)
    for lo, hi in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (lo + hi)
        hL = mid - lo
        Lmid = a0 + da * mid
        for side in ("L", "R"):
            x = (lo + hL * s4) if side == "L" else (hi - hL * s4)
            wx = hL * ds4
            L = a0 + da * x
            if Lmid >= 0.0:
                Labs = np.maximum(L, 1e-300)
                logL = np.log(Labs) + 0j
                Lz = Labs + 0j
            else:
                Labs = np.maximum(-L, 1e-300)
                logL = np.log(Labs) - 1j * math.pi
                Lz = -Labs - 0j
            log_tot = np.log(np.maximum(x, 1e-300)) + logL
            base = ((1.0 - x) ** m_extra_om if m_extra_om else 1.0) * (x**p_s) * (Lz**q_lin)
            cur = wx * base
            for k in range(K):
                acc[k] += np.sum(cur)
                if k + 1 < K:
                    cur = cur * (-log_tot) / (k + 1)
    return acc


def _eval_1d_s_linear_cauchy(p_s, q_lin, a0, a1, m_extra_om, eps_arr, n_gl=64):
    pts = [0.0, 1.0]
    da = a1 - a0
    if abs(da) > 1e-15:
        r = -a0 / da
        if 1e-14 < r < 1.0 - 1e-14:
            pts.append(r)
    pts = sorted(set(pts))
    s_n, ws_n = gl01(n_gl)
    s4, ds4 = s_n**4, 4.0 * (s_n**3) * ws_n
    acc = np.zeros(len(eps_arr), dtype=complex)
    for lo, hi in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (lo + hi)
        hL = mid - lo
        Lmid = a0 + da * mid
        for side in ("L", "R"):
            x = (lo + hL * s4) if side == "L" else (hi - hL * s4)
            wx = hL * ds4
            L = a0 + da * x
            if Lmid >= 0.0:
                logL = np.log(np.maximum(L, 1e-300)) + 0j
            else:
                logL = np.log(np.maximum(-L, 1e-300)) - 1j * math.pi
            log_s = np.log(np.maximum(x, 1e-300))
            om = ((1.0 - x) ** m_extra_om) if m_extra_om else 1.0
            for ke, e in enumerate(eps_arr):
                acc[ke] += np.sum(wx * om * np.exp((p_s - e) * log_s + (q_lin - e) * logL))
    return acc


def eval_001_triangle_series(S3, m_pow, K, n_gl=64):
    nz = [i for i in range(3) if abs(S3[i, i]) > 1e-15]
    assert len(nz) == 1
    c = nz[0]
    a, b = [i for i in range(3) if i != c]
    assert abs(S3[a, b]) < 1e-15
    mc, A0, A1 = S3[c, c], 2.0 * S3[a, c], 2.0 * S3[b, c]
    if abs(A0 - A1) > 1e-12:
        I0 = _eval_1d_s_linear_series(m_pow, m_pow + 1, A0, mc, 0, K, n_gl=n_gl)
        I1 = _eval_1d_s_linear_series(m_pow, m_pow + 1, A1, mc, 0, K, n_gl=n_gl)
        a_mp = float(m_pow + 1)
        inv_fac = np.array([(1.0 / ((A0 - A1) * a_mp)) * ((1.0 / a_mp) ** k) for k in range(K)], dtype=complex)
        return poly_mul_trunc(inv_fac, I0 - I1, K)
    return _eval_1d_s_linear_series(m_pow, m_pow, A0, mc, 1, K, n_gl=n_gl)


def eval_001_triangle_cauchy(S3, m_pow, eps_arr, n_gl=64):
    nz = [i for i in range(3) if abs(S3[i, i]) > 1e-15]
    assert len(nz) == 1
    c = nz[0]
    a, b = [i for i in range(3) if i != c]
    assert abs(S3[a, b]) < 1e-15
    mc, A0, A1 = S3[c, c], 2.0 * S3[a, c], 2.0 * S3[b, c]
    if abs(A0 - A1) > 1e-12:
        I0 = _eval_1d_s_linear_cauchy(m_pow, m_pow + 1, A0, mc, 0, eps_arr, n_gl=n_gl)
        I1 = _eval_1d_s_linear_cauchy(m_pow, m_pow + 1, A1, mc, 0, eps_arr, n_gl=n_gl)
        return (I0 - I1) / ((A0 - A1) * (float(m_pow + 1) - eps_arr))
    return _eval_1d_s_linear_cauchy(m_pow, m_pow, A0, mc, 1, eps_arr, n_gl=n_gl)


# ---------------------------------------------------------------------------
# General N-simplex (N=3, 4, 5) polynomial Soper GL evaluator (both modes!)
# ---------------------------------------------------------------------------
def eval_simplex_N(S, m_pow, n_gl, eta0, mode="series", K=5, eps_arr=None, diag=None):
    """Evaluate int_{Delta_{N-1}} (F(x) - i0)^(m_pow - eps) dx using pure Gauss-Legendre
    and exact polynomial homogeneous simplex Soper deformation (Im F(Z) <= 0 identically).
    Updates optional `diag` dict with max_im_F, min_abs_F, and total_nodes."""
    N = S.shape[0]
    scale = max(1.0, float(np.max(np.abs(S))))
    eta = eta0 / scale
    t1, wt1 = gl01(n_gl)

    def eval_chunk(X, dXs, wt):
        Sx = X @ S
        F0 = np.sum(X * Sx, axis=1)
        g = 2.0 * Sx
        u_vec = g - 2.0 * F0[:, None]
        Z = X - 1j * eta * (X * u_vec)
        FZ = np.sum(Z * (Z @ S), axis=1)
        mim = float(np.max(FZ.imag))
        maf = float(np.min(np.abs(FZ)))
        assert mim <= 1e-11, f"Causality violation Im F(Z) = {mim} > 0!"
        if diag is not None:
            diag["max_im_F"] = max(diag.get("max_im_F", -1e30), mim)
            diag["min_abs_F"] = min(diag.get("min_abs_F", 1e30), maf)
            diag["total_nodes"] = diag.get("total_nodes", 0) + int(FZ.size)
        diag_fac = 1.0 - 1j * eta * u_vec
        cols = []
        for dX in dXs:
            dXS = dX @ S
            dXg = np.sum(dX * g, axis=1)[:, None]
            dZ = dX * diag_fac - 2j * eta * X * (dXS - dXg)
            cols.append(dZ[:, : N - 1])
        detJ = np.linalg.det(np.stack(cols, axis=-1))
        jac = detJ * wt
        logFZ = log_below(FZ)
        if mode == "series":
            base = (FZ**m_pow) if m_pow != 0 else np.ones_like(FZ)
            acc = np.zeros(K, dtype=complex)
            cur = jac * base
            for k in range(K):
                acc[k] = np.sum(cur)
                if k + 1 < K:
                    cur = cur * (-logFZ) / (k + 1)
            return acc
        else:
            acc = np.zeros(len(eps_arr), dtype=complex)
            for ke, e in enumerate(eps_arr):
                acc[ke] = np.sum(jac * np.exp((m_pow - e) * logFZ))
            return acc

    if N == 3:
        U, V = np.meshgrid(t1, t1, indexing="ij")
        Uf, Vf = U.ravel(), V.ravel()
        WT = (wt1[:, None] * wt1[None, :]).ravel()
        X = np.column_stack([Uf * (1.0 - Vf), Uf * Vf, 1.0 - Uf])
        dXs = [
            np.column_stack([1.0 - Vf, Vf, -np.ones_like(Uf)]),
            np.column_stack([-Uf, Uf, np.zeros_like(Uf)]),
        ]
        return eval_chunk(X, dXs, WT)
    elif N == 4:
        U, V, W_ = np.meshgrid(t1, t1, t1, indexing="ij")
        Uf, Vf, Wf = U.ravel(), V.ravel(), W_.ravel()
        WT = (wt1[:, None, None] * wt1[None, :, None] * wt1[None, None, :]).ravel()
        omV, omW = 1.0 - Vf, 1.0 - Wf
        X = np.column_stack([Uf * omV, Uf * Vf * omW, Uf * Vf * Wf, 1.0 - Uf])
        dXs = [
            np.column_stack([omV, Vf * omW, Vf * Wf, -np.ones_like(Uf)]),
            np.column_stack([-Uf, Uf * omW, Uf * Wf, np.zeros_like(Uf)]),
            np.column_stack([np.zeros_like(Uf), -Uf * Vf, Uf * Vf, np.zeros_like(Uf)]),
        ]
        return eval_chunk(X, dXs, WT)
    elif N == 5:
        V, W_, Y = np.meshgrid(t1, t1, t1, indexing="ij")
        Vf, Wf, Yf = V.ravel(), W_.ravel(), Y.ravel()
        WT3 = (wt1[:, None, None] * wt1[None, :, None] * wt1[None, None, :]).ravel()
        omV, omW, omY = 1.0 - Vf, 1.0 - Wf, 1.0 - Yf
        VW = Vf * Wf
        M3 = Vf.size
        acc_tot = np.zeros(K if mode == "series" else len(eps_arr), dtype=complex)
        dX_du = np.column_stack([omV, Vf * omW, VW * omY, VW * Yf, -np.ones(M3)])
        for iu in range(n_gl):
            u, wu = t1[iu], wt1[iu]
            X = np.column_stack([u * omV, u * Vf * omW, u * VW * omY, u * VW * Yf, np.full(M3, 1.0 - u)])
            dXs = [
                dX_du,
                np.column_stack([-u * np.ones(M3), u * omW, u * Wf * omY, u * Wf * Yf, np.zeros(M3)]),
                np.column_stack([np.zeros(M3), -u * Vf, u * Vf * omY, u * Vf * Yf, np.zeros(M3)]),
                np.column_stack([np.zeros(M3), np.zeros(M3), -u * VW, u * VW, np.zeros(M3)]),
            ]
            acc_tot += eval_chunk(X, dXs, wu * WT3)
        return acc_tot
    raise ValueError(f"Unsupported N={N}")


# ---------------------------------------------------------------------------
# Recursive high-dimension shift evaluators (series mode & Cauchy-circle mode)
# ---------------------------------------------------------------------------
def eval_I_ND_shift_series(m2_frac, pairs_frac, D0, max_m_pow, K, n_gl_map, eta0=1.5, cache=None, diag=None):
    """Returns length-K complex array representing Laurent coefficients of I_N^{D0 - 2*eps}
    at powers [eps^-1, eps^0, ..., eps^(K-2)]."""
    if cache is None:
        cache = {}
    ck = (canonical_key(m2_frac, pairs_frac), D0, max_m_pow, K, eta0)
    if ck in cache:
        return cache[ck]
    N = len(m2_frac)
    m_pow = D0 // 2 - N
    if N == 2:
        assert m_pow >= 0
        c = eval_bubble_series(float(m2_frac[0]), float(m2_frac[1]), float(pairs_frac[(0, 1)]), m_pow, K, n_gl=64)
        res = poly_mul_trunc(gamma_neg_m_shift(m_pow, K), c, K)
        cache[ck] = res
        return res
    S = build_S_matrix(m2_frac, pairs_frac)
    if N == 3:
        for i in range(3):
            if np.all(np.abs(S[i, :]) < 1e-15):
                keep = [idx for idx in range(3) if idx != i]
                c2 = eval_bubble_series(
                    float(m2_frac[keep[0]]),
                    float(m2_frac[keep[1]]),
                    float(pairs_frac[(keep[0], keep[1])]),
                    m_pow,
                    K,
                    n_gl=64,
                )
                a0 = float(m_pow + 1)
                inv_fac = np.array([(1.0 / (2.0 * a0)) * ((1.0 / a0) ** k) for k in range(K)], dtype=complex)
                c3 = poly_mul_trunc(inv_fac, c2, K)
                res = -poly_mul_trunc(gamma_neg_m_shift(m_pow, K), c3, K)
                cache[ck] = res
                return res
        z_idx = [i for i in range(3) if abs(S[i, i]) < 1e-15]
        if len(z_idx) == 2 and abs(S[z_idx[0], z_idx[1]]) < 1e-15:
            c3 = eval_001_triangle_series(S, m_pow, K, n_gl=64)
            res = -poly_mul_trunc(gamma_neg_m_shift(m_pow, K), c3, K)
            cache[ck] = res
            return res
    if m_pow >= max_m_pow:
        c = eval_simplex_N(S, m_pow, n_gl_map[N], eta0, mode="series", K=K, diag=diag)
        sgn = -1.0 if (N % 2 == 1) else 1.0
        res = sgn * poly_mul_trunc(gamma_neg_m_shift(m_pow, K), c, K)
        cache[ck] = res
        return res
    sol = solve_recurrence_b_exact(m2_frac, pairs_frac)
    assert sol is not None, f"Unexpected singular S for N={N}, m={m2_frac}"
    b, B = sol
    bf, Bf = [float(x) for x in b], float(B)
    pinch_sum = np.zeros(K, dtype=complex)
    for i in range(N):
        if b[i] == 0:
            continue
        keep = [idx for idx in range(N) if idx != i]
        pm2 = [m2_frac[idx] for idx in keep]
        pp = {(a, c): pairs_frac[(keep[a], keep[c])] for a in range(N - 1) for c in range(a + 1, N - 1)}
        pinch_sum += (-0.5 * bf[i]) * eval_I_ND_shift_series(
            pm2, pp, D0, max_m_pow, K, n_gl_map, eta0=eta0, cache=cache, diag=diag
        )
    high = eval_I_ND_shift_series(
        m2_frac, pairs_frac, D0 + 2, max_m_pow, K, n_gl_map, eta0=eta0, cache=cache, diag=diag
    )
    fac = np.zeros(K, dtype=complex)
    fac[0] = 0.5 * (N - 1 - D0) * Bf
    fac[1] = 1.0 * Bf
    res = pinch_sum + poly_mul_trunc(fac, high, K)
    cache[ck] = res
    return res


def eval_I_ND_shift_cauchy(m2_frac, pairs_frac, D0, max_m_pow, eps_arr, n_gl_map, eta0=1.5, cache=None, diag=None):
    """Returns complex array of I_N^{D0 - 2*eps} evaluated directly at finite complex eps_arr."""
    if cache is None:
        cache = {}
    ck = (canonical_key(m2_frac, pairs_frac), D0, max_m_pow, eta0)
    if ck in cache:
        return cache[ck]
    N = len(m2_frac)
    m_pow = D0 // 2 - N
    if N == 2:
        assert m_pow >= 0
        c = eval_bubble_cauchy(float(m2_frac[0]), float(m2_frac[1]), float(pairs_frac[(0, 1)]), m_pow, eps_arr, n_gl=64)
        res = cgamma_neg_m(m_pow, eps_arr) * c
        cache[ck] = res
        return res
    S = build_S_matrix(m2_frac, pairs_frac)
    if N == 3:
        for i in range(3):
            if np.all(np.abs(S[i, :]) < 1e-15):
                keep = [idx for idx in range(3) if idx != i]
                c2 = eval_bubble_cauchy(
                    float(m2_frac[keep[0]]),
                    float(m2_frac[keep[1]]),
                    float(pairs_frac[(keep[0], keep[1])]),
                    m_pow,
                    eps_arr,
                    n_gl=64,
                )
                c3 = c2 / (2.0 * (float(m_pow + 1) - eps_arr))
                res = -cgamma_neg_m(m_pow, eps_arr) * c3
                cache[ck] = res
                return res
        z_idx = [i for i in range(3) if abs(S[i, i]) < 1e-15]
        if len(z_idx) == 2 and abs(S[z_idx[0], z_idx[1]]) < 1e-15:
            c3 = eval_001_triangle_cauchy(S, m_pow, eps_arr, n_gl=64)
            res = -cgamma_neg_m(m_pow, eps_arr) * c3
            cache[ck] = res
            return res
    if m_pow >= max_m_pow:
        c = eval_simplex_N(S, m_pow, n_gl_map[N], eta0, mode="cauchy", eps_arr=eps_arr, diag=diag)
        sgn = -1.0 if (N % 2 == 1) else 1.0
        res = sgn * cgamma_neg_m(m_pow, eps_arr) * c
        cache[ck] = res
        return res
    sol = solve_recurrence_b_exact(m2_frac, pairs_frac)
    assert sol is not None, f"Unexpected singular S for N={N}, m={m2_frac}"
    b, B = sol
    bf, Bf = [float(x) for x in b], float(B)
    pinch_sum = np.zeros(len(eps_arr), dtype=complex)
    for i in range(N):
        if b[i] == 0:
            continue
        keep = [idx for idx in range(N) if idx != i]
        pm2 = [m2_frac[idx] for idx in keep]
        pp = {(a, c): pairs_frac[(keep[a], keep[c])] for a in range(N - 1) for c in range(a + 1, N - 1)}
        pinch_sum += (-0.5 * bf[i]) * eval_I_ND_shift_cauchy(
            pm2, pp, D0, max_m_pow, eps_arr, n_gl_map, eta0=eta0, cache=cache, diag=diag
        )
    high = eval_I_ND_shift_cauchy(
        m2_frac, pairs_frac, D0 + 2, max_m_pow, eps_arr, n_gl_map, eta0=eta0, cache=cache, diag=diag
    )
    fac = (0.5 * (N - 1 - D0) + eps_arr) * Bf
    res = pinch_sum + fac * high
    cache[ck] = res
    return res
