"""Independent D0934 native tensor algebra, massless companion integrals and Laurent expansion."""

from __future__ import annotations

import math
from fractions import Fraction as Q
from functools import cache

import mpmath as mp
import numpy as np

MAX_ORD = 4


# =====================================================================
# 1. Pure mpmath truncated Laurent-jet algebra (no eps-circle!)
# =====================================================================
def j_trim(p: int, coeffs: list):
    while coeffs and coeffs[0] == 0:
        coeffs = coeffs[1:]
        p += 1
    if not coeffs:
        return (0, [])
    return (p, coeffs[: max(0, MAX_ORD - p + 1)])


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
    r = [v / c0 for v in ca]
    inv = [mp.mpc(0)] * n
    inv[0] = mp.mpc(1) / c0
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, min(k + 1, len(r))):
            s += r[j] * inv[k - j]
        inv[k] = -s
    return j_trim(p, inv)


def j_get(a, order: int):
    pa, ca = a
    idx = order - pa
    if 0 <= idx < len(ca):
        return ca[idx]
    return mp.mpc(0)


_G1_CACHE = {}


def j_gamma_1_plus(c_int: int):
    if c_int in _G1_CACHE:
        return _G1_CACHE[c_int]
    c = mp.mpf(c_int)
    M = MAX_ORD + 4
    a = [mp.mpf(0)] * (M + 1)
    a[1] = -mp.euler * c
    for k in range(2, M + 1):
        a[k] = ((-1) ** k) * mp.zeta(k) * (c**k) / k
    g = [mp.mpf(0)] * (M + 1)
    g[0] = mp.mpf(1)
    for k in range(1, M + 1):
        g[k] = sum(j * a[j] * g[k - j] for j in range(1, k + 1)) / k
    res = (0, [mp.mpc(v) for v in g])
    _G1_CACHE[c_int] = res
    return res


def j_gamma(n_int: int, c_int: int):
    base = j_gamma_1_plus(c_int)
    if n_int == 1:
        return base
    if n_int > 1:
        res = base
        for k in range(1, n_int):
            res = j_mul(res, (0, [mp.mpc(k), mp.mpc(c_int)]))
        return res
    den = (0, [mp.mpc(1)])
    for k in range(n_int, 1):
        if k == 0:
            den = j_mul(den, (1, [mp.mpc(c_int)]))
        else:
            den = j_mul(den, (0, [mp.mpc(k), mp.mpc(c_int)]))
    return j_mul(base, j_inv(den))


def j_dpoch_inv(m: int):
    den = (0, [mp.mpc(1)])
    for i in range(m):
        den = j_mul(den, (0, [mp.mpc(4 + 2 * i), mp.mpc(-2)]))
    return j_inv(den)


def j_pow_minus_i0(base_q: Q, lam0: int, c_eps: int = -1, conj: bool = False):
    bv = mp.mpf(base_q.numerator) / mp.mpf(base_q.denominator)
    if bv > 0:
        lnb = mp.mpc(mp.log(bv), 0)
        b_lam0 = mp.mpc(bv**lam0, 0)
    else:
        im_sign = +mp.pi if conj else -mp.pi
        lnb = mp.mpc(mp.log(-bv), im_sign)
        b_lam0 = mp.mpc(bv**lam0, 0)
    alpha = c_eps * lnb
    coeffs = [mp.mpc(1)]
    term = mp.mpc(1)
    for k in range(1, MAX_ORD + 5):
        term = term * alpha / k
        coeffs.append(term)
    return j_scale((0, coeffs), b_lam0)


# =====================================================================
# 2. Independent Gram, routing, and exact symbolic tensor averaging
# =====================================================================
def gram_from_chart(chart_strs: list[str]) -> list[list[Q]]:
    q = [Q(s) for s in chart_strs]
    g01 = q[1] / 2
    g02 = (Q(1) - q[2]) / 2
    g03 = (Q(1) - q[3]) / 2
    g12 = (Q(1) - q[4]) / 2
    g13 = (Q(1) - q[5]) / 2
    g23 = (q[0] - q[1]) / 2 - Q(1) + g02 + g03 + g12 + g13
    return [
        [Q(0), g01, g02, g03],
        [g01, Q(0), g12, g13],
        [g02, g12, Q(1), g23],
        [g03, g13, g23, Q(1)],
    ]


def gdot(a, b, G):
    return sum(Q(a[i]) * Q(b[j]) * G[i][j] for i in range(4) for j in range(4) if a[i] and b[j])


def poly_mul(a: dict, b: dict) -> dict:
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(sorted(ma + mb))
            out[m] = out.get(m, Q(0)) + ca * cb
    return {m: c for m, c in out.items() if c}


def poly_add(*ps: dict) -> dict:
    out = {}
    for p in ps:
        for m, c in p.items():
            out[m] = out.get(m, Q(0)) + c
    return {m: c for m, c in out.items() if c}


def poly_scale(p: dict, s: Q) -> dict:
    if s == 0:
        return {}
    return {m: c * s for m, c in p.items() if c * s}


@cache
def wick_pairings(items: tuple):
    if not items:
        return [((), 1)]
    first, rest = items[0], items[1:]
    acc = {}
    for i in range(len(rest)):
        pair = tuple(sorted((first, rest[i])))
        for sub, mult in wick_pairings(rest[:i] + rest[i + 1 :]):
            key = tuple(sorted((pair,) + sub))
            acc[key] = acc.get(key, 0) + mult
    return list(acc.items())


def parse_routing(routing: dict, G: list[list[Q]]):
    edge_by_id = {e["edge"]: e for e in routing["edges"]}
    forms = []
    for eid in routing["physical_edge_order"]:
        e = edge_by_id[eid]
        a, b = Q(e["loops"][0]), Q(e["loops"][1])
        r = tuple(Q(x) for x in e["shift"])
        m2 = Q(0) if e["massless"] else Q(1)
        forms.append(
            {
                "kk": a * a,
                "ll": b * b,
                "kl": 2 * a * b,
                "kv": tuple(a * x for x in r),
                "lv": tuple(b * x for x in r),
                "const": gdot(r, r, G) - m2,
                "loops": (a, b),
                "shift": r,
                "m2": m2,
            }
        )
    for coeffs, c0 in zip(routing["isp_forms"], routing["isp_constants"]):
        q = [Q(x).limit_denominator(1024) for x in coeffs]
        forms.append(
            {
                "kk": q[0],
                "ll": q[1],
                "kl": q[2],
                "kv": tuple(q[3:7]),
                "lv": tuple(q[7:11]),
                "const": Q(c0).limit_denominator(1024),
            }
        )
    return forms


def tensor_average_word(word: tuple[int, ...], forms: list[dict], G: list[list[Q]]):
    k_slots = [i for i in (0, 1, 6, 7) if word[i] == 1]
    l_slots = [i for i in (2, 3, 5) if word[i] == 1]
    nK, nL = len(k_slots), len(l_slots)
    k_lines = [
        (tuple(forms[i]["loops"][0] * x for x in forms[i]["shift"]), forms[i]["m2"]) for i in k_slots
    ]
    l_lines = [
        (tuple(forms[i]["loops"][1] * x for x in forms[i]["shift"]), forms[i]["m2"]) for i in l_slots
    ]

    def vec_dot(u, v):
        out = {}
        for a, ca in u[0].items():
            for b, cb in v[0].items():
                sym = ("L", a) if a == b else ("X", min(a, b), max(a, b))
                out = poly_add(out, {(sym,): ca * cb})
        for a, ca in u[0].items():
            for i in range(4):
                if v[1][i]:
                    out = poly_add(out, poly_scale(poly_mul({(("P", a, i),): Q(1)}, v[1][i]), ca))
        for b, cb in v[0].items():
            for i in range(4):
                if u[1][i]:
                    out = poly_add(out, poly_scale(poly_mul({(("P", b, i),): Q(1)}, u[1][i]), cb))
        for i in range(4):
            for j in range(4):
                if G[i][j] and u[1][i] and v[1][j]:
                    out = poly_add(out, poly_scale(poly_mul(u[1][i], v[1][j]), G[i][j]))
        return out

    PK = (
        {},
        [
            poly_add(*[{(("x", 0, idx),): k_lines[idx][0][t]} for idx in range(nK) if k_lines[idx][0][t]])
            for t in range(4)
        ],
    )
    PL = (
        {},
        [
            poly_add(*[{(("x", 1, idx),): l_lines[idx][0][t]} for idx in range(nL) if l_lines[idx][0][t]])
            for t in range(4)
        ],
    )
    Kvec = ({0: Q(1)}, [poly_scale(p, Q(-1)) for p in PK[1]])
    Lvec = ({1: Q(1)}, [poly_scale(p, Q(-1)) for p in PL[1]])

    num = {(): Q(1)}
    for slot, pw in enumerate(word):
        if pw >= 0:
            continue
        f = forms[slot]
        fp = {}
        if f["kk"]:
            fp = poly_add(fp, poly_scale(vec_dot(Kvec, Kvec), f["kk"]))
        if f["ll"]:
            fp = poly_add(fp, poly_scale(vec_dot(Lvec, Lvec), f["ll"]))
        if f["kl"]:
            fp = poly_add(fp, poly_scale(vec_dot(Kvec, Lvec), f["kl"]))
        kv_vec = ({}, [{(): f["kv"][t]} if f["kv"][t] else {} for t in range(4)])
        lv_vec = ({}, [{(): f["lv"][t]} if f["lv"][t] else {} for t in range(4)])
        if any(f["kv"]):
            fp = poly_add(fp, poly_scale(vec_dot(Kvec, kv_vec), Q(2)))
        if any(f["lv"]):
            fp = poly_add(fp, poly_scale(vec_dot(Lvec, lv_vec), Q(2)))
        if f["const"]:
            fp = poly_add(fp, {(): f["const"]})
        for _ in range(-pw):
            num = poly_mul(num, fp)

    tav = {}
    for mono, c in num.items():
        xs, jl, partners, cross = [], [0, 0], [[], []], []
        for s in mono:
            if s[0] == "x":
                xs.append(s)
            elif s[0] == "L":
                jl[s[1]] += 1
            elif s[0] == "P":
                partners[s[1]].append(("p", s[2]))
            elif s[0] == "X":
                cross.append((s[1], s[2]))
        res = [(Q(1), tuple(jl), (0, 0), [list(p) for p in partners], list(cross))]
        for a in range(2):
            nxt = []
            for coef, js, ms, parts, cr in res:
                mine = list(parts[a]) + [("l", y if x == a else x) for x, y in cr if a in (x, y)]
                rest_cr = [(x, y) for x, y in cr if a not in (x, y)]
                if len(mine) % 2:
                    continue
                m = len(mine) // 2
                for pairing, mult in wick_pairings(tuple(mine)):
                    c2 = coef * mult
                    js2, parts2, cr2 = list(js), [list(p) for p in parts], list(rest_cr)
                    parts2[a] = []
                    for u, v in pairing:
                        if u[0] == "p" and v[0] == "p":
                            c2 *= G[u[1]][v[1]]
                        elif u[0] == "l" and v[0] == "l":
                            js2[u[1]] += 1
                        else:
                            lb, pi = (u, v) if u[0] == "l" else (v, u)
                            parts2[lb[1]].append(pi)
                    js2[a] += m
                    if c2:
                        ms2 = list(ms)
                        ms2[a] += m
                        nxt.append((c2, tuple(js2), tuple(ms2), parts2, cr2))
            res = nxt
        xk = tuple(sorted(xs))
        for coef, js, ms, parts, cr in res:
            key = (xk, js, ms)
            tav[key] = tav.get(key, Q(0)) + c * coef
    return k_lines, l_lines, {k: v for k, v in tav.items() if v}


def build_A_matrix(lines, G) -> list[list[Q]]:
    n = len(lines)
    A = [[Q(0)] * n for _ in range(n)]
    for i in range(n):
        ri, mi2 = lines[i]
        for j in range(n):
            rj, mj2 = lines[j]
            diff = tuple(ri[t] - rj[t] for t in range(4))
            pij2 = gdot(diff, diff, G)
            A[i][j] = (mi2 + mj2 - pij2) / 2
    return A


def companion_L_jet(l_lines, G, aL: tuple[int, ...], jL: int, cache: dict, conj: bool = False):
    key = (len(l_lines), aL, jL, conj)
    if key in cache:
        return cache[key]
    nL = len(l_lines)
    s12 = 2 * G[0][1]
    e = (1, 1) if nL == 2 else (0, 1, 1)
    lam0 = jL + 2 - nL
    pref = j_mul(j_gamma(jL + 2, -1), j_gamma(nL - jL - 2, 1))
    pref = j_mul(pref, j_inv(j_gamma(2, -1)))
    if (nL + jL) % 2:
        pref = j_scale(pref, mp.mpc(-1))
    pow_s = j_pow_minus_i0(-s12, lam0, -1, conj=conj)
    num_g = (0, [mp.mpc(1)])
    sum_n, sum_c = 0, 0
    for ai, ei in zip(aL, e):
        ni = ai + ei * lam0 + 1
        ci = -ei
        num_g = j_mul(num_g, j_gamma(ni, ci))
        sum_n += ni
        sum_c += ci
    beta = j_mul(num_g, j_inv(j_gamma(sum_n, sum_c)))
    res = j_mul(j_mul(pref, pow_s), beta)
    cache[key] = res
    return res


# =====================================================================
# Tanh-sinh nodes with separate evaluation of 1-t.
# =====================================================================
def tanh_sinh_01(m: int, L: float = 3.5):
    """Returns (t, 1-t, w) on (0, 1) with accurate endpoints down to ~1e-16."""
    h = L / m
    s = np.arange(-m, m + 1) * h
    u = 0.5 * math.pi * np.sinh(s)
    # Clip u to avoid overflow in exp
    keep = np.abs(u) < 350.0
    s, u = s[keep], u[keep]
    e_neg = np.exp(-2.0 * np.abs(u))
    # t = 1/(1+exp(-2u)), 1-t = 1/(1+exp(2u))
    t = np.where(u >= 0, 1.0 / (1.0 + e_neg), e_neg / (1.0 + e_neg))
    omt = np.where(u >= 0, e_neg / (1.0 + e_neg), 1.0 / (1.0 + e_neg))
    # sech^2(u) = 4 e^{-2|u|} / (1 + e^{-2|u|})^2
    sech2 = 4.0 * e_neg / ((1.0 + e_neg) ** 2)
    w = h * 0.25 * math.pi * np.cosh(s) * sech2
    valid = (t > 0.0) & (omt > 0.0) & (w > 1e-300)
    return t[valid], omt[valid], w[valid]


# =====================================================================
# Combine the independent massive moments with the massless companion and tensor coefficients.
# =====================================================================
def eval_word_from_moments(
    word, forms, G, k_moments, l_cache, conj_massive=False, conj_massless=False, keep_k_set=None
):
    k_lines, l_lines, tav = tensor_average_word(word, forms, G)
    nK, nL = len(k_lines), len(l_lines)
    tot_jet = (0, [])
    for (xmono, js, ms), coeff in tav.items():
        jK, jL = js
        mK, mL = ms
        aK = [0] * nK
        aL = [0] * nL
        for s in xmono:
            if s[1] == 0:
                aK[s[2]] += 1
            else:
                aL[s[2]] += 1
        lam0_K = jK + 2 - nK
        pref_K = j_mul(j_gamma(jK + 2, -1), j_gamma(nK - jK - 2, 1))
        pref_K = j_mul(pref_K, j_inv(j_gamma(2, -1)))
        if (nK + jK) % 2:
            pref_K = j_scale(pref_K, mp.mpc(-1))
        moms = k_moments[(tuple(aK), lam0_K)]
        ser_coeffs = []
        for k in range(len(moms)):
            if keep_k_set is not None and k not in keep_k_set:
                ser_coeffs.append(mp.mpc(0))
            else:
                mk = moms[k].conjugate() if conj_massive else moms[k]
                ser_coeffs.append(((-1) ** k) * mp.mpc(mk.real, mk.imag) / math.factorial(k))
        jet_K = j_mul(pref_K, (0, ser_coeffs))
        jet_L = companion_L_jet(l_lines, G, tuple(aL), jL, l_cache, conj=conj_massless)
        d_inv = j_mul(j_dpoch_inv(mK), j_dpoch_inv(mL))
        c_mp = mp.mpf(coeff.numerator) / mp.mpf(coeff.denominator)
        term = j_scale(j_mul(d_inv, j_mul(jet_K, jet_L)), c_mp)
        tot_jet = j_add(tot_jet, term)
    return {o: j_get(tot_jet, o) for o in (-4, -3, -2, -1, 0)}
