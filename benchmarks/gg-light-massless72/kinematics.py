"""External states, Born amplitude, tree top currents and helicity-summed weights in Decimal arithmetic (standard
library only). Same conventions as the public benchmarks/gg-factorized-top-current/kin.py (Peskin-Schroeder,
D_mu = d_mu - i g A^a T^a, g_s = |g_Htt| = 1, chiral Dirac representation, helicity spinors, CM-frame transverse
gluon vectors), written with algebraic expressions instead of angles:
  cos(theta/2) = sqrt((1 + cos theta)/2), sin(theta/2) = sqrt((1 - cos theta)/2), e^{i phi} = (px + i py)/sqrt(px^2 + py^2)
(phi = 0 when px = py = 0, as numpy.arctan2(0, 0)).
"""
from fractions import Fraction as Fr
import itertools

import colour as CL
import decnum as N
from decnum import C, D0, D1

Z = C()
ONE = C(D1)
IU = N.I


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def vsub(a, b):
    return [x - y for x, y in zip(a, b)]


def vscale(a, s):
    return [x * s for x in a]


# ------------------------------------------------------------------ gamma matrices (chiral rep) as sparse rows
def _sig():
    s0 = [[ONE, Z], [Z, ONE]]
    sx = [[Z, ONE], [ONE, Z]]
    sy = [[Z, -IU], [IU, Z]]
    sz = [[ONE, Z], [Z, -ONE]]
    return [s0, sx, sy, sz]


def _gam():
    S = _sig()
    SB = [S[0]] + [[[-x for x in r] for r in m] for m in S[1:]]
    G = []
    for mu in range(4):
        g = [[Z] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                g[i][2 + j] = S[mu][i][j]
                g[2 + i][j] = SB[mu][i][j]
        G.append(g)
    return G


GAM = _gam()


def mat_slash(p):
    """gamma.p = gamma^0 p0 - gamma^i p_i (p contravariant, entries C or Decimal)"""
    out = [[Z] * 4 for _ in range(4)]
    sg = (1, -1, -1, -1)
    for mu in range(4):
        pm = N.cx(p[mu]) * sg[mu]
        for i in range(4):
            for j in range(4):
                g = GAM[mu][i][j]
                if not g.is_zero():
                    out[i][j] = out[i][j] + g * pm
    return out


def mat_add(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mat_scale(A, s):
    return [[a * s for a in r] for r in A]


def row_mat(v, A):
    return [sum((v[i] * A[i][j] for i in range(4) if not A[i][j].is_zero()), Z) for j in range(4)]


def row_col(v, u):
    return sum((a * b for a, b in zip(v, u)), Z)


IDM = [[ONE if i == j else Z for j in range(4)] for i in range(4)]


# ------------------------------------------------------------------ states
def _angles(p):
    px, py, pz = p[1], p[2], p[3]
    n = (px * px + py * py + pz * pz).sqrt()
    cth = pz / n
    if cth > 1:
        cth = D1
    if cth < -1:
        cth = -D1
    rho = (px * px + py * py).sqrt()
    if rho == 0:
        cph, sph = D1, D0
    else:
        cph, sph = px / rho, py / rho
    sth = rho / n
    return n, cth, sth, cph, sph


def helicity_2spinor(p, h):
    n, cth, sth, cph, sph = _angles(p)
    c2 = ((1 + cth) / 2).sqrt()
    s2 = ((1 - cth) / 2).sqrt()
    eip = C(cph, sph)
    if h > 0:
        return [C(c2), eip * s2]
    return [-(eip.conj() * s2), C(c2)]


def u_spinor(p, h):
    n = _angles(p)[0]
    xi = helicity_2spinor(p, h)
    wm, wp = (p[0] - h * n).sqrt(), (p[0] + h * n).sqrt()
    return [x * wm for x in xi] + [x * wp for x in xi]


def v_spinor(p, h):
    """public _vplus(p, h, helicity_2spinor(p, -h))"""
    n = _angles(p)[0]
    eta = helicity_2spinor(p, -h)
    a = [x * (p[0] + h * n).sqrt() for x in eta]
    b = [x * (-(p[0] - h * n).sqrt()) for x in eta]
    return a + b


def bar(u):
    uc = [x.conj() for x in u]
    return row_mat(uc, GAM[0])


def eps_in(p, h):
    n, cth, sth, cph, sph = _angles(p)
    e1 = [D0, cth * cph, cth * sph, -sth]
    e2 = [D0, -sph, cph, D0]
    r2 = N.dec(2).sqrt()
    return [(C(-h * a) - IU * b) / r2 for a, b in zip(e1, e2)]


HELICITIES = [tuple(2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)) for i in range(16)]


def states(ev, hel, ref):
    p1, p2, p3, p4, _ = ev["p"]
    h1, h2, h3, h4 = hel
    e1, e2 = eps_in(p1, h1), eps_in(p2, h2)
    if ref == "top":
        e1 = vsub(e1, vscale([N.cx(x) for x in p1], mdot(e1, p3) / mdot(p1, p3)))
        e2 = vsub(e2, vscale([N.cx(x) for x in p2], mdot(e2, p3) / mdot(p2, p3)))
    elif ref == "top_flipped_sign":  # only for a self-test: never used for values
        raise ValueError
    else:
        assert ref == "beam"
    return {"e1": e1, "e2": e2, "ubar": bar(u_spinor(p3, h3)), "v": v_spinor(p4, h4)}


def top_prop(p, m):
    den = mdot(p, p) - m * m
    M = mat_add(mat_slash(p), mat_scale(IDM, C(m)))
    return mat_scale(M, IU / den)


def ggg_current(ev, st):
    p1, p2 = ev["p"][0], ev["p"][1]
    e1, e2 = st["e1"], st["e2"]
    q = vadd(p1, p2)
    k, pp, r = p1, p2, [-x for x in q]
    kmp = [N.cx(x) for x in vsub(k, pp)]
    pmr = vsub(pp, r)
    rmk = vsub(r, k)
    return [mdot(e1, e2) * a + e2[i] * mdot(pmr, e1) + e1[i] * mdot(rmk, e2) for i, a in enumerate(kmp)]


def chain(ev, st, order):
    """ubar(p3) V1 S V2 S ... v(p4); 'G' = s-channel gluon with free index -> 4-vector J^sigma"""
    p1, p2, p3, p4, p5 = ev["p"]
    m = ev["mt"]
    q = vadd(p1, p2)
    verts = {"g1": (lambda: mat_scale(mat_slash(st["e1"]), IU), [-x for x in p1]),
             "g2": (lambda: mat_scale(mat_slash(st["e2"]), IU), [-x for x in p2]),
             "H": (lambda: mat_scale(IDM, -IU), p5)}

    def build(sig):
        row = list(st["ubar"])
        mom = list(p3)
        for k, tok in enumerate(order):
            if tok == "G":
                V = mat_scale(GAM[sig], IU)
                mom = vsub(mom, q)
            else:
                fn, out = verts[tok]
                V = fn()
                mom = vadd(mom, out)
            row = row_mat(row, V)
            if k < len(order) - 1:
                row = row_mat(row, top_prop(mom, m))
        return row_col(row, st["v"])

    if "G" in order:
        return [build(s) for s in range(4)]
    return build(None)


def born_coefficients(ev, st, s):
    """B = c_F COL_F + c_AB T^a T^b + c_BA T^b T^a (B = -i x diagram)"""
    u = ggg_current(ev, st)
    cF = Z
    for order in (("H", "G"), ("G", "H")):
        J = chain(ev, st, order)
        cF = cF + (-IU) * (mdot(u, J) * (-IU / s))
    cAB, cBA = Z, Z
    for order in itertools.permutations(["g1", "g2", "H"]):
        dg = (-IU) * chain(ev, st, list(order))
        if order.index("g1") < order.index("g2"):
            cAB = cAB + dg
        else:
            cBA = cBA + dg
    return {"F": cF, "AB": cAB, "BA": cBA}


def structures(ev, st, J):
    p1, p2 = ev["p"][0], ev["p"][1]
    e1, e2 = st["e1"], st["e2"]
    pp = mdot(p1, p2)
    s = 2 * pp

    def perp(a, b):
        return mdot(a, b) - (mdot(a, p1) * mdot(p2, b) + mdot(a, p2) * mdot(p1, b)) / pp
    return {"A1": perp(e1, e2) * mdot(p1, J), "A2": perp(e1, e2) * mdot(p2, J),
            "B1": perp(e1, J) * mdot(p1, e2), "C2": perp(e2, J) * mdot(p2, e1),
            "E211": mdot(p2, e1) * mdot(p1, e2) * mdot(p1, J) / s,
            "E212": mdot(p2, e1) * mdot(p1, e2) * mdot(p2, J) / s}


# ------------------------------------------------------------------ colour inner products (exact, SU(3))
NC = 3


def colour_vectors():
    """matrix-valued colour structures in the free adjoint indices a, b: list of (coef, [scalar traces], word)"""
    i = (Fr(0), Fr(1))
    return {"F": [((Fr(0), Fr(-1)), [], ("a", "b")), (i, [], ("b", "a"))],
            "AB": [(CL.ONE, [], ("a", "b"))], "BA": [(CL.ONE, [], ("b", "a"))],
            "D": [(CL.ONE, [], ("a", "b")), (CL.ONE, [], ("b", "a")), (CL.creal(Fr(-2, NC)), [("a", "b")], ())]}


def colour_inner(X, Y):
    """sum_{a,b} Tr(X_ab^dagger Y_ab), exact"""
    e = CL.Expr()
    for cx_, sx, wx in X:
        for cy, sy, wy in Y:
            c = CL.cmul(CL.cconj(cx_), cy)
            trs = [tuple(reversed(t)) for t in sx] + list(sy) + [tuple(reversed(wx)) + tuple(wy)]
            e = e + CL.Expr([(c, trs)])
    return CL.scalar(e, NC)


def colour_table():
    V = colour_vectors()
    return {(x, y): colour_inner(V[x], V[y]) for x in V for y in V}


def gq(z):
    """Gaussian rational -> C"""
    return C(N.dec(z[0]), N.dec(z[1]))


# ------------------------------------------------------------------ event and weights
def load_event(evjson):
    p = [[N.dec(x) for x in v] for v in evjson["momenta_GeV"]]
    return {"p": p, "mt": N.dec(evjson["mt_GeV"]), "mH": N.dec(evjson["mH_GeV"])}


SIDES = {"H next to t": ("H", "G"), "H next to tbar": ("G", "H")}


def weights(ev, ref, ctab):
    """per helicity: Born coefficients, colour overlaps <B|COL_c> (c = f, d), structures T_P per Born side.
    Returns (born_sum, W) with W[side][(c, P)] = sum_hel <B|COL_c> T_P and born_sum = sum_hel sum_col |B|^2."""
    p1, p2 = ev["p"][0], ev["p"][1]
    s = 2 * mdot(p1, p2)
    born = Z
    W = {side: {} for side in SIDES}
    per_hel = []
    for h in HELICITIES:
        st = states(ev, h, ref)
        b = born_coefficients(ev, st, s)
        # Born norm
        for x in ("F", "AB", "BA"):
            for y in ("F", "AB", "BA"):
                born = born + b[x].conj() * b[y] * gq(ctab[(x, y)])
        ov = {}
        for c, col in (("f", "F"), ("d", "D")):
            ov[c] = sum((b[x].conj() * gq(ctab[(x, col)]) for x in ("F", "AB", "BA")), Z)
        rec = {"hel": h, "born": b, "ov": ov, "T": {}}
        for side, order in SIDES.items():
            J = chain(ev, st, order)
            T = structures(ev, st, J)
            rec["T"][side] = T
            for c in ("f", "d"):
                for P, t in T.items():
                    W[side][(c, P)] = W[side].get((c, P), Z) + ov[c] * t
        per_hel.append(rec)
    return born, W, per_hel, s
