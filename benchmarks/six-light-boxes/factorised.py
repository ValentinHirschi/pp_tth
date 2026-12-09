"""Compute the 187 factorised two-loop kernels by direct Laurent expansion of the one-loop factors."""

from __future__ import annotations

import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
D0934_ID = "f8fce767abf4d63bd9fe92c28543fa48"

# Truncated Laurent series (jet): (min_ord, [c_{min_ord}, ..., c_{max_ord}]) up to MAX_ORD
MAX_ORD = 4  # keep enough terms so 1/eps^3 * O(eps^3) is exact through eps^0


def j_trim(p, coeffs):
    while coeffs and coeffs[0] == 0:
        coeffs = coeffs[1:]
        p += 1
    if not coeffs:
        return (0, [])
    return (p, coeffs[: max(0, MAX_ORD - p + 1)])


def j_const(val):
    return j_trim(0, [mp.mpc(val)])


def j_eps(power=1):
    return (power, [mp.mpc(1)])


def j_add(a, b):
    pa, ca = a
    pb, cb = b
    if not ca:
        return b
    if not cb:
        return a
    p = min(pa, pb)
    n = MAX_ORD - p + 1
    out = [mp.mpc(0)] * n
    for i, v in enumerate(ca):
        idx = pa + i - p
        if 0 <= idx < n:
            out[idx] += v
    for i, v in enumerate(cb):
        idx = pb + i - p
        if 0 <= idx < n:
            out[idx] += v
    return j_trim(p, out)


def j_scale(a, s):
    pa, ca = a
    if not ca or s == 0:
        return (0, [])
    return j_trim(pa, [v * s for v in ca])


def j_mul(a, b):
    pa, ca = a
    pb, cb = b
    if not ca or not cb:
        return (0, [])
    p = pa + pb
    n = MAX_ORD - p + 1
    if n <= 0:
        return (0, [])
    out = [mp.mpc(0)] * n
    for i, va in enumerate(ca):
        if va == 0:
            continue
        for j, vb in enumerate(cb):
            if i + j < n and vb != 0:
                out[i + j] += va * vb
    return j_trim(p, out)


def j_inv(a):
    pa, ca = a
    if not ca:
        raise ZeroDivisionError("zero jet")
    c0 = ca[0]
    p = -pa
    n = MAX_ORD - p + 1
    if n <= 0:
        return (0, [])
    # Invert c0 * (1 + sum_{k>=1} r_k eps^k)
    r = [v / c0 for v in ca]
    inv = [mp.mpc(0)] * n
    inv[0] = mp.mpc(1) / c0
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, min(k + 1, len(r))):
            s += r[j] * inv[k - j]
        inv[k] = -s
    return j_trim(p, inv)


def j_exp_lin(alpha):
    """Jet for exp(alpha * eps) = sum_{k>=0} (alpha^k / k!) eps^k."""
    out = [mp.mpc(1)]
    term = mp.mpc(1)
    for k in range(1, MAX_ORD + 1):
        term = term * alpha / k
        out.append(term)
    return (0, out)


def j_get(a, order):
    pa, ca = a
    idx = order - pa
    if 0 <= idx < len(ca):
        return ca[idx]
    return mp.mpc(0)


_GAMMA_CACHE = {}


def j_gamma_1_plus(scale_eps):
    """Exact jet for Gamma(1 + c * eps) = exp(-gamma*c*eps + sum_{k>=2} (-1)^k zeta(k)/k (c*eps)^k)."""
    key = scale_eps
    if key in _GAMMA_CACHE:
        return _GAMMA_CACHE[key]
    c = mp.mpf(scale_eps)
    # Build log Gamma(1 + c*eps) = sum_{k=1}^{M} a_k eps^k
    M = MAX_ORD + 4  # extra cushion because poles shift orders
    a = [mp.mpf(0)] * (M + 1)
    a[1] = -mp.euler * c
    for k in range(2, M + 1):
        a[k] = ((-1) ** k) * mp.zeta(k) * (c**k) / k
    # Exponentiate: g_0 = 1, k g_k = sum_{j=1}^k j a_j g_{k-j}
    g = [mp.mpf(0)] * (M + 1)
    g[0] = mp.mpf(1)
    for k in range(1, M + 1):
        g[k] = sum(j * a[j] * g[k - j] for j in range(1, k + 1)) / k
    res = (0, [mp.mpc(v) for v in g])
    _GAMMA_CACHE[key] = res
    return res


def j_gamma(n_int: int, c_int: int):
    """Exact Laurent jet for Gamma(n_int + c_int * eps) using recurrence from Gamma(1 + c*eps)."""
    # Use a wider temporary MAX_ORD via shifting: just build with global MAX_ORD (note we need up to order +4
    # to divide by eps^3 and still keep eps^0; MAX_ORD=4 suffices since poles are at most eps^-3 -> need +3).
    base = j_gamma_1_plus(c_int)
    if n_int == 1:
        return base
    if n_int > 1:
        # Gamma(n + c*eps) = prod_{k=1}^{n-1} (k + c*eps) * Gamma(1 + c*eps)
        res = base
        for k in range(1, n_int):
            res = j_mul(res, (0, [mp.mpc(k), mp.mpc(c_int)]))
        return res
    # n_int <= 0: Gamma(n + c*eps) = Gamma(1 + c*eps) / prod_{k=n}^{0} (k + c*eps)
    den = (0, [mp.mpc(1)])
    for k in range(n_int, 1):
        if k == 0:
            den = j_mul(den, (1, [mp.mpc(c_int)]))
        else:
            den = j_mul(den, (0, [mp.mpc(k), mp.mpc(c_int)]))
    return j_mul(base, j_inv(den))


def j_dpoch_inv(m: int):
    """Jet for 1 / [D(D+2)...(D+2m-2)] with D = 4 - 2*eps."""
    den = (0, [mp.mpc(1)])
    for i in range(m):
        # 4 + 2i - 2*eps
        den = j_mul(den, (0, [mp.mpc(4 + 2 * i), mp.mpc(-2)]))
    return j_inv(den)


# ----------------------------------------------------------------- Independent Gram & Chart from immutable files
def gram_from_chart(coords):
    q = [Q(c) for c in coords]
    g = [[Q(0)] * 4 for _ in range(4)]
    g[2][2] = g[3][3] = Q(1)
    g[0][1] = q[1] / 2
    g[0][2] = (1 - q[2]) / 2
    g[0][3] = (1 - q[3]) / 2
    g[1][2] = (1 - q[4]) / 2
    g[1][3] = (1 - q[5]) / 2
    g[2][3] = (q[0] - q[1]) / 2 - 1 + g[0][2] + g[0][3] + g[1][2] + g[1][3]
    for i in range(4):
        for j in range(i + 1, 4):
            g[j][i] = g[i][j]
    return g


def gdot(u, v, G):
    return sum(Q(u[i]) * Q(v[j]) * G[i][j] for i in range(4) for j in range(4))


def load_d0934_chart(G):
    raw = (HERE / "d0934-routing.json").read_bytes()
    if (
        hashlib.sha256(raw).hexdigest()
        != "9ae3ffa725295a0704d22b64cc633e70e2c0d3b6bedfa048dcee87ac349243b4"
    ):
        raise ValueError("Native D0934 routing digest differs")
    doc = json.loads(raw)
    if doc["id"] != D0934_ID:
        raise ValueError("Unexpected native graph ID")
    edges = {e["edge"]: e for e in doc["edges"]}
    props = []
    fns = []  # each fn is (kk, ll, kl, kv[4], lv[4], const_Q) representing kk k^2 + ll l^2 + kl k.l + 2 k.kv + 2 l.lv + c
    for eid in doc["physical_edge_order"]:
        ed = edges[eid]
        a, b = ed["loops"]
        s = tuple(Q(x) for x in ed["shift"])
        m2 = Q(0) if ed["massless"] else Q(1)
        props.append((a, b, s, m2))
        c = gdot(s, s, G) - m2
        fns.append(
            (
                Q(a * a),
                Q(b * b),
                Q(2 * a * b),
                tuple(Q(a) * x for x in s),
                tuple(Q(b) * x for x in s),
                c,
            )
        )
    for form, c_val in zip(doc["isp_forms"], doc["isp_constants"]):
        # For D0934 native chart, check isp_constants == 0
        assert abs(float(c_val)) < 1e-14, f"Unexpected nonzero ISP constant {c_val}"
        lf = [Q(x) for x in form]
        fns.append((lf[0], lf[1], lf[2], tuple(lf[3:7]), tuple(lf[7:11]), Q(0)))
    return props, fns


# ----------------------------------------------------------------- Independent Polynomial & Wick Tensor Averaging
def p_add(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Q(0)) + v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def p_mul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(sorted(ma + mb))
            out[m] = out.get(m, Q(0)) + ca * cb
    return {k: v for k, v in out.items() if v}


def p_scale(a, s):
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


def lin_dot(l_coeff_u, ext_u, l_coeff_v, ext_v, G):
    """Dot product of (sum_a l_coeff_u[a] q_a + sum_i ext_u[i] p_i) and v."""
    out = {}
    for a, ca in l_coeff_u.items():
        for b, cb in l_coeff_v.items():
            sym = ("Q2", a) if a == b else ("Q12", min(a, b), max(a, b))
            out = p_add(out, {(sym,): ca * cb})
    for a, ca in l_coeff_u.items():
        for i in range(4):
            if ext_v[i]:
                out = p_add(out, p_scale(p_mul({(("QP", a, i),): Q(1)}, ext_v[i]), ca))
    for b, cb in l_coeff_v.items():
        for i in range(4):
            if ext_u[i]:
                out = p_add(out, p_scale(p_mul({(("QP", b, i),): Q(1)}, ext_u[i]), cb))
    for i in range(4):
        for j in range(4):
            if G[i][j] and ext_u[i] and ext_v[j]:
                out = p_add(out, p_scale(p_mul(ext_u[i], ext_v[j]), G[i][j]))
    return out


def wick_matchings(seq):
    """Yield every perfect matching of seq (list of items) as a list of pairs."""
    if not seq:
        yield []
        return
    first = seq[0]
    for i in range(1, len(seq)):
        pair = (first, seq[i])
        rest = seq[1:i] + seq[i + 1 :]
        for sub in wick_matchings(rest):
            yield [pair] + sub


def average_two_loops(poly, G):
    """Integrate angular parts of q0 then q1. Returns {(x0_tuple, x1_tuple, j0, j1, m0, m1): Q}."""
    out = {}
    for mono, c in poly.items():
        x0, x1 = [], []
        j0 = j1 = 0
        v0, v1 = [], []  # partners of q0 and q1
        n12 = 0
        for s in mono:
            if s[0] == "X":
                (x0 if s[1] == 0 else x1).append(s[2])
            elif s[0] == "Q2":
                if s[1] == 0:
                    j0 += 1
                else:
                    j1 += 1
            elif s[0] == "QP":
                (v0 if s[1] == 0 else v1).append(("p", s[2]))
            elif s[0] == "Q12":
                n12 += 1
        # Step 1: average over q0 (partners are v0 + n12 copies of q1)
        p0_list = v0 + [("q1",)] * n12
        if len(p0_list) % 2:
            continue
        m0 = len(p0_list) // 2
        x0t, x1t = tuple(sorted(x0)), tuple(sorted(x1))
        for match0 in wick_matchings(p0_list):
            c0 = c
            j1_cur = j1
            v1_cur = list(v1)
            for u, v in match0:
                if u[0] == "p" and v[0] == "p":
                    c0 *= G[u[1]][v[1]]
                elif u[0] == "q1" and v[0] == "q1":
                    j1_cur += 1
                else:
                    pi = u[1] if u[0] == "p" else v[1]
                    v1_cur.append(("p", pi))
            if not c0:
                continue
            # Step 2: average over q1
            if len(v1_cur) % 2:
                continue
            m1 = len(v1_cur) // 2
            for match1 in wick_matchings(v1_cur):
                c1 = c0
                for u, v in match1:
                    c1 *= G[u[1]][v[1]]
                if c1:
                    key = (x0t, x1t, j0 + m0, j1_cur + m1, m0, m1)
                    out[key] = out.get(key, Q(0)) + c1
    return {k: v for k, v in out.items() if v}


# ----------------------------------------------------------------- Independent Analytic 1-Loop Factor Jets
def one_loop_factor_jet(lines, x_indices, j, G, abs_sign=-1, cache=None):
    """Compute exact Laurent jet for:
        int d^D q / (i pi^(D/2)) (q^2)^j * Gamma(n) * int_simplex prod_i x_i^{a_i} / (q^2 - Delta + i0)^n
    where Delta = P^2 - sum x_i (r_i^2 - m_i^2), abs_sign = -1 for physical (Delta - i0) and +1 for wrong-sign control.
    """
    n = len(lines)
    alpha = [0] * n
    for idx in x_indices:
        alpha[idx] += 1
    ckey = (tuple(alpha), j, abs_sign)
    if cache is not None and ckey in cache:
        return cache[ckey]

    # Prefactor: (-1)^{n+j} * Gamma(j + 2 - eps) * Gamma(n - j - 2 + eps) / Gamma(2 - eps)
    pref = j_scale(
        j_mul(j_mul(j_gamma(j + 2, -1), j_gamma(n - j - 2, 1)), j_inv(j_gamma(2, -1))),
        mp.mpf((-1) ** (n + j)),
    )
    # lam = 2 - eps + j - n = lam0 - eps
    lam0 = 2 + j - n

    if n == 1:
        # Massive tadpole: Delta = m^2 = 1
        m2 = lines[0][1]
        assert m2 == Q(1), f"Unexpected tadpole mass^2 {m2}"
        val = (0, [mp.mpc(1)])
    elif n == 2:
        (r0, m0), (r1, m1) = lines
        diff = tuple(r0[t] - r1[t] for t in range(4))
        p2 = gdot(diff, diff, G)
        p2f = mp.mpf(p2.numerator) / p2.denominator
        a0, a1 = alpha
        if m0 == 0 and m1 == 0:
            # Massless bubble: Delta = -x0 x1 p2 -> (-p2 - i0)^{lam0 - eps} * Beta(a0+lam+1, a1+lam+1)
            assert p2 > 0
            # (-p2 + i*abs_sign*0)^{lam0 - eps} = (-p2)^{lam0} * exp(-eps * (log(p2) + i*abs_sign*pi))
            base_pow = (-p2f) ** lam0
            log_val = mp.log(p2f) + mp.j * abs_sign * mp.pi
            pow_jet = j_scale(j_exp_lin(-log_val), base_pow)
            beta_jet = j_mul(
                j_mul(j_gamma(a0 + lam0 + 1, -1), j_gamma(a1 + lam0 + 1, -1)),
                j_inv(j_gamma(a0 + a1 + 2 * lam0 + 2, -2)),
            )
            val = j_mul(pow_jet, beta_jet)
        elif (m0 == 0 and m1 == 1) or (m0 == 1 and m1 == 0):
            # One-mass bubble: put massive line as variable t (x_massive = t, x_massless = 1-t)
            if m0 == 1:
                am, al = a0, a1
            else:
                am, al = a1, a0
            # Delta(t) = t - t(1-t)p2 = t * (1 - p2*(1-t))
            if p2 == Q(1):
                # On-shell: Delta(t) = t^2! Exact Beta integral!
                # int_0^1 dt (1-t)^al t^{am + 2*(lam0 - eps)}
                val = j_mul(
                    j_mul(j_gamma(al + 1, 0), j_gamma(am + 2 * lam0 + 1, -2)),
                    j_inv(j_gamma(al + am + 2 * lam0 + 2, -2)),
                )
            else:
                # General one-mass bubble (p2 > 1 here: 3.270466 or 3.489462)
                # Change variable u = 1 - t:
                # int_0^1 du u^al (1-u)^{am + lam0 - eps} (1 - p2*u + i*abs_sign*0)^{lam0 - eps}
                # Direct Taylor series in eps: coeff of eps^k is:
                #   (1/k!) int_0^1 du u^al (1-u)^{am+lam0} (1-p2*u)^{lam0} * [-(log(1-u) + log(1-p2*u + i*abs_sign*0))]^k
                assert p2 > 1 and lam0 >= 0
                u0 = mp.mpf(1) / p2f
                coeffs = []
                for k in range(MAX_ORD + 1):
                    # Split [0, u0] (real) and [u0, 1] (absorptive branch: log(1-p2*u +- i0) = log(p2*u - 1) + i*abs_sign*pi)
                    def f_left(u, k=k):
                        w = (u**al) * ((1 - u) ** (am + lam0)) * ((1 - p2f * u) ** lam0)
                        L = -(mp.log(1 - u) + mp.log(1 - p2f * u))
                        return w * (L**k) / mp.factorial(k)

                    def f_right(u, k=k):
                        w = (u**al) * ((1 - u) ** (am + lam0)) * ((1 - p2f * u) ** lam0)
                        L = -(
                            mp.log(1 - u)
                            + mp.log(p2f * u - 1)
                            + mp.j * abs_sign * mp.pi
                        )
                        return w * (L**k) / mp.factorial(k)

                    val_k = mp.quad(f_left, [0, u0]) + mp.quad(f_right, [u0, 1])
                    coeffs.append(mp.mpc(val_k))
                val = j_trim(0, coeffs)
        elif m0 == 1 and m1 == 1:
            # Equal-mass bubble: Delta(t) = 1 - t(1-t) p2 > 0 everywhere for p2 < 4
            assert 0 < p2 < 4 and lam0 >= 0
            coeffs = []
            for k in range(MAX_ORD + 1):

                def f_eq(t, k=k):
                    dv = 1 - t * (1 - t) * p2f
                    w = ((1 - t) ** a0) * (t**a1) * (dv**lam0)
                    L = -mp.log(dv)
                    return w * (L**k) / mp.factorial(k)

                coeffs.append(mp.mpc(mp.quad(f_eq, [0, 1])))
            val = j_trim(0, coeffs)
        else:
            raise ValueError(f"Unsupported 2-line masses {m0}, {m1}")
    elif n == 3:
        # Null-leg massless triangle: all masses 0, exactly one pairwise invariant nonzero (= s > 0)
        assert all(m == 0 for _, m in lines)
        pairs = []
        for i in range(3):
            for k in range(i + 1, 3):
                diff = tuple(lines[i][0][t] - lines[k][0][t] for t in range(4))
                inv = gdot(diff, diff, G)
                if inv != 0:
                    pairs.append((i, k, inv))
        assert len(pairs) == 1
        i0, i1, s_inv = pairs[0]
        i2 = 3 - i0 - i1
        assert s_inv > 0
        sf = mp.mpf(s_inv.numerator) / s_inv.denominator
        # Delta = -s_inv * x_{i0} * x_{i1}
        # int_simplex x_0^{a0} x_1^{a1} x_2^{a2} (-s_inv x_{i0} x_{i1} - i0)^{lam0 - eps}
        # = (-s_inv - i0)^{lam0 - eps} * Gamma(a_{i0}+lam+1) Gamma(a_{i1}+lam+1) Gamma(a_{i2}+1) / Gamma(sum a + 2*lam + 3)
        base_pow = (-sf) ** lam0
        log_val = mp.log(sf) + mp.j * abs_sign * mp.pi
        pow_jet = j_scale(j_exp_lin(-log_val), base_pow)
        num = j_mul(
            j_mul(j_gamma(alpha[i0] + lam0 + 1, -1), j_gamma(alpha[i1] + lam0 + 1, -1)),
            j_gamma(alpha[i2] + 1, 0),
        )
        den = j_gamma(sum(alpha) + 2 * lam0 + 3, -2)
        val = j_mul(pow_jet, j_mul(num, j_inv(den)))
    else:
        raise ValueError(f"Unsupported n={n}")

    res = j_mul(pref, val)
    if cache is not None:
        cache[ckey] = res
    return res


def word_tensor_terms(props, fns, word, G):
    """Factor lines and rational angular averages for one native propagator word."""
    mask = sum(1 << i for i in range(8) if word[i] > 0)
    sec_props = [props[i] for i in range(8) if mask >> i & 1]
    # Split by distinct loop types up to sign
    types = []
    for a, b, s, m2 in sec_props:
        t = (a, b) if (a > 0 or (a == 0 and b > 0)) else (-a, -b)
        if t not in types:
            types.append(t)
    assert len(types) == 2
    B = (types[0], types[1])
    det = B[0][0] * B[1][1] - B[0][1] * B[1][0]
    assert det in (1, -1)
    # (k, l) = A (K, L)
    A = ((Q(B[1][1], det), Q(-B[0][1], det)), (Q(-B[1][0], det), Q(B[0][0], det)))
    flines = [[], []]
    for a, b, s, m2 in sec_props:
        sgn = 1 if (a > 0 or (a == 0 and b > 0)) else -1
        t = (sgn * a, sgn * b)
        idx = types.index(t)
        r = tuple(sgn * x for x in s)
        flines[idx].append((r, m2))

    # Build K = q0 - P0, L = q1 - P1
    P_ext = [[{}, {}, {}, {}], [{}, {}, {}, {}]]
    for a in (0, 1):
        for i, (r, _) in enumerate(flines[a]):
            for t in range(4):
                if r[t]:
                    P_ext[a][t] = p_add(P_ext[a][t], {(("X", a, i),): r[t]})
    # k = A00 K + A01 L, l = A10 K + A11 L
    k_loop = {0: A[0][0], 1: A[0][1]}
    k_loop = {a: c for a, c in k_loop.items() if c}
    l_loop = {0: A[1][0], 1: A[1][1]}
    l_loop = {a: c for a, c in l_loop.items() if c}
    k_ext = [
        p_add(p_scale(P_ext[0][t], -A[0][0]), p_scale(P_ext[1][t], -A[0][1]))
        for t in range(4)
    ]
    l_ext = [
        p_add(p_scale(P_ext[0][t], -A[1][0]), p_scale(P_ext[1][t], -A[1][1]))
        for t in range(4)
    ]

    # Build numerator polynomial directly in (q0, q1, X)
    poly = {(): Q(1)}
    for idx, pw in enumerate(word):
        if pw >= 0:
            continue
        kk, ll, kl, kv, lv, c_const = fns[idx]
        term = {}
        if kk:
            term = p_add(term, p_scale(lin_dot(k_loop, k_ext, k_loop, k_ext, G), kk))
        if ll:
            term = p_add(term, p_scale(lin_dot(l_loop, l_ext, l_loop, l_ext, G), ll))
        if kl:
            term = p_add(term, p_scale(lin_dot(k_loop, k_ext, l_loop, l_ext, G), kl))
        if any(kv):
            ev = [{(): x} if x else {} for x in kv]
            term = p_add(term, p_scale(lin_dot(k_loop, k_ext, {}, ev, G), Q(2)))
        if any(lv):
            ev = [{(): x} if x else {} for x in lv]
            term = p_add(term, p_scale(lin_dot(l_loop, l_ext, {}, ev, G), Q(2)))
        if c_const:
            term = p_add(term, {(): c_const})
        for _ in range(-pw):
            poly = p_mul(poly, term)

    return flines, average_two_loops(poly, G)


def contract_tensor_terms(flines, tav, G, factor_caches, factor_signs, factor_jet):
    if factor_caches is None:
        factor_caches = ({}, {})
    tot = (0, [])
    for (x0t, x1t, j0, j1, m0, m1), coef in tav.items():
        cf = mp.mpf(coef.numerator) / coef.denominator
        j_fac0 = factor_jet(
            flines[0], x0t, j0, G, abs_sign=factor_signs[0], cache=factor_caches[0]
        )
        j_fac1 = factor_jet(
            flines[1], x1t, j1, G, abs_sign=factor_signs[1], cache=factor_caches[1]
        )
        dp = j_mul(j_dpoch_inv(m0), j_dpoch_inv(m1))
        term_j = j_scale(j_mul(dp, j_mul(j_fac0, j_fac1)), cf)
        tot = j_add(tot, term_j)
    return tot


def eval_factorised_word(props, fns, word, G, factor_caches, factor_signs=(-1, -1)):
    lines, terms = word_tensor_terms(props, fns, word, G)
    return contract_tensor_terms(lines, terms, G, factor_caches, factor_signs, one_loop_factor_jet)


def scaled_value(value):
    v = Q(value)
    return mp.mpf(v.numerator) / v.denominator


def main():
    mp.mp.dps = 50
    fx = json.loads(
        gzip.decompress((HERE / "weights-and-kernels.json.gz").read_bytes())
    )
    G = gram_from_chart(fx["kinematic_chart"])
    props, fns = load_d0934_chart(G)
    rows = [r for r in fx["requests"] if r["set"] == "N_new_factorised_kernels"]
    by_mask = {}
    caches = {}
    cut = None
    for row in rows:
        mask = row["mask"]
        if row["target"] != "D0934/id" or max(row["word"]) != 1:
            raise ValueError(
                "This calculation requires the unit-denominator D0934 chart"
            )
        cache = caches.setdefault(mask, ({}, {}))
        jet = eval_factorised_word(props, fns, row["word"], G, factor_caches=cache)
        values = {
            int(o): mp.mpc(scaled_value(z[0]), scaled_value(z[1]))
            for o, z in row["kernel"].items()
        }
        scale = max(1, *(abs(z) for z in values.values()))
        discrepancy = max(
            abs(j_get(jet, o) - values.get(o, 0)) / scale for o in range(-4, 1)
        )
        if discrepancy > mp.mpf("1e-30") or abs(j_get(jet, -4)) > mp.mpf("1e-43"):
            raise ValueError(
                f"Independent Laurent evaluation disagrees at mask {mask}, word {row['word']}"
            )
        by_mask[mask] = max(by_mask.get(mask, 0), discrepancy)
        if mask == 47 and min(row["word"]) == 0:

            def finite(word, signs):
                result = eval_factorised_word(
                    props,
                    fns,
                    word,
                    G,
                    factor_signs=signs,
                    factor_caches=({}, {}),
                )
                return j_get(result, 0)

            correct = j_get(jet, 0)
            conjugate = finite(row["word"], (1, 1))
            mixed = finite(row["word"], (-1, 1))
            if (
                abs(conjugate - mp.conj(correct)) > mp.mpf("1e-38")
                or abs(conjugate - correct) < abs(correct) / 20
            ):
                raise ValueError(
                    "The scalar threshold test has lost its absorptive part"
                )
            if abs(mp.re(mixed - correct)) < 1:
                raise ValueError(
                    "Opposite prescriptions on the two factors must change the real finite part"
                )
            cut = {
                "causal": [float(mp.re(correct)), float(mp.im(correct))],
                "both_factors_conjugated": [
                    float(mp.re(conjugate)),
                    float(mp.im(conjugate)),
                ],
                "one_factor_conjugated": [float(mp.re(mixed)), float(mp.im(mixed))],
            }
    if len(rows) != 187 or len(by_mask) != 15 or cut is None:
        raise ValueError(
            "Expected all 187 factorised kernels in 15 sectors and the mask-47 cut test"
        )
    print(
        json.dumps(
            {
                "kernels": len(rows),
                "sectors": len(by_mask),
                "maximum_scaled_coefficient_difference": float(max(by_mask.values())),
                "by_mask": {m: float(v) for m, v in sorted(by_mask.items())},
                "mask_47_scalar_finite": cut,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
