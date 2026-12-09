"""Quark-channel n_h^2 double virtual with explicit D-dimensional spin sums.

Amplitude structures (colour octet, norm 2, stripped of couplings):
  B  : [vbar2 gamma^mu u1] [ubar3 ((p3+pH)/ + m) gamma_mu / D3 + gamma_mu (-(p4+pH)/ + m) / D4 ] v4 / s
  Sg : [vbar2 gamma^mu u1] [ubar3 gamma_mu v4] / (s K^2)
  Sp : -[vbar2 K/ u1] [ubar3 Q/ v4] / (s K^2)
One heavy loop: M1 = P_s B + F_g Sg + F_p Sp. Two heavy loops:
M2 = P_s^2 B + (P_s + P_K)(F_g Sg + F_p Sp). The form factors and polarizations are
scheme independent tensor coefficients; all CDR dependence sits in the spin sums
<X|Y> = 2 sum_{D-dim spins} X* Y, which are evaluated with explicit Dirac
matrices in D = 4, 6, 8. They are exactly linear in D (checked with D=8).
"""

import clifford as cl
import form_factors as wave
from series import add, conj, mul, ordered_sum, scale

STRUCTURES = ("B", "Sg", "Sp")
DIMS = (4, 6, 8)


def mdot(p, q):
    return p[0] * q[0] - ordered_sum(a * b for a, b in zip(p[1:], q[1:]))


def vadd(*vs):
    return [ordered_sum(x) for x in zip(*vs)]


def vneg(v):
    return [-x for x in v]


def pad(p, dim):
    return list(p) + [0.0] * (dim - len(p))


def structures(momenta, m, dim):
    """Per structure: list over gluon index of (metric sign, light matrix, top matrix)."""
    p1, p2, pt, ptb, h = [pad(p, dim) for p in momenta]
    g = cl.gammas(dim)
    n = len(g[0])
    one = cl.identity(n)
    Q = vadd(p1, p2)
    K = vadd(pt, ptb)
    s = mdot(Q, Q)
    u = mdot(K, K)
    a = vadd(pt, h)
    b = vadd(ptb, h)
    d3 = mdot(a, a) - m * m
    d4 = mdot(b, b) - m * m
    left = cl.madd(cl.slash(a, dim), one, coeffs=[1, m])
    right = cl.madd(cl.slash(vneg(b), dim), one, coeffs=[1, m])
    out = {"B": [], "Sg": []}
    for mu in range(dim):
        sign = cl.metric(mu)
        top_b = cl.madd(
            cl.matmul(left, g[mu]),
            cl.matmul(g[mu], right),
            coeffs=[1 / (s * d3), 1 / (s * d4)],
        )
        out["B"].append((sign, g[mu], top_b))
        out["Sg"].append((sign, g[mu], cl.mscale(1 / (s * u), g[mu])))
    out["Sp"] = [
        (1, cl.mscale(-1, cl.slash(K, dim)), cl.mscale(1 / (s * u), cl.slash(Q, dim)))
    ]
    return out, {"s": s, "K2": u, "h": mdot(h, h)}


def spin_sums(momenta, m, dim):
    """<X|Y> = 2 sum_spins X* Y for X, Y in STRUCTURES (colour octet norm 2)."""
    p1, p2, pt, ptb, _ = [pad(p, dim) for p in momenta]
    n = len(cl.gammas(dim)[0])
    one = cl.identity(n)
    sl1, sl2 = cl.slash(p1, dim), cl.slash(p2, dim)
    proj3 = cl.madd(cl.slash(pt, dim), one, coeffs=[1, m])
    proj4 = cl.madd(cl.slash(ptb, dim), one, coeffs=[1, -m])
    st, inv = structures(momenta, m, dim)
    # Light: Tr[L_Y p1/ bar(L_X) p2/]; top: Tr[T_Y (p4/-m) bar(T_X) (p3/+m)]
    pre = {}
    for name, rows in st.items():
        pre[name] = [
            (
                sg,
                cl.matmul(lm, sl1),
                cl.matmul(cl.bar(lm, dim), sl2),
                cl.matmul(tm, proj4),
                cl.matmul(cl.bar(tm, dim), proj3),
            )
            for sg, lm, tm in rows
        ]
    G = {}
    for x in STRUCTURES:
        for y in STRUCTURES:
            acc = 0j
            for sy, ly, _, ty, _ in pre[y]:
                for sx, _, lxb, _, txb in pre[x]:
                    acc += (
                        sy * sx * cl.trace_product(ly, lxb) * cl.trace_product(ty, txb)
                    )
            G[x, y] = 2 * acc
    return G, inv


def cdr_polynomials(momenta, m):
    """G(eps) = G_4 + eps G_1 with G_1 = -(G_6 - G_4); D=8 checks linearity."""
    sums = {d: spin_sums(momenta, m, d)[0] for d in DIMS}
    poly = {}
    lin = 0.0
    for key in sums[4]:
        g4, g6, g8 = (sums[d][key] for d in DIMS)
        poly[key] = {0: g4, 1: -(g6 - g4)}
        lin = max(lin, abs((g8 - g6) - (g6 - g4)) / max(abs(g4), 1e-300))
    herm = max(abs(sums[4][x, y] - sums[4][y, x].conjugate()) for x, y in sums[4])
    return poly, {"linearity_D8_relative": lin, "hermiticity_abs": herm, "raw": sums}


def form_factors(inv, mu2, m, n=220):
    fm, fp = wave.eval_Hgsgs_triangle(inv["s"], inv["K2"], inv["h"], mu2, m, n=n)
    return (
        {k - 1: complex(v) for k, v in enumerate(fm)},
        {k - 1: complex(v) for k, v in enumerate(fp)},
    )


def poly_series(poly, hi=6):
    return {k: poly.get(k, 0j) for k in range(hi + 1)}


def bil(G, x, y):
    return poly_series(G[x, y])


def assemble(G, ps, pk, fm, fp, lo=-4, hi=0):
    """Direct bare-type assembly for given polarization series (bare or P+z)."""
    m1 = {"B": ps, "Sg": fm, "Sp": fp}
    tri = add(pk, ps)
    m2 = {"B": mul(ps, ps, -2, 2), "Sg": mul(tri, fm, -2, 2), "Sp": mul(tri, fp, -2, 2)}
    inter = {}
    for y in STRUCTURES:
        inter = add(inter, mul(bil(G, "B", y), m2[y], lo, hi))
    inter = scale(2, inter)
    square = {}
    for x in STRUCTURES:
        for y in STRUCTURES:
            square = add(
                square, mul(mul(conj(m1[x]), bil(G, x, y), -2, 3), m1[y], lo, hi)
            )
    full = {p: inter.get(p, 0j) + square.get(p, 0j) for p in range(lo, hi + 1)}
    pad_ = lambda d: {p: d.get(p, 0j) for p in range(lo, hi + 1)}
    return {"interference_2M0M2": pad_(inter), "square_M1": pad_(square), "sum": full}


def hv_poly(G):
    return {k: {0: v[0]} for k, v in G.items()}


def momentum_list(p):
    return [list(map(float, v)) for v in p]
