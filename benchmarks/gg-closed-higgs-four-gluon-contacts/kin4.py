"""Four-dimensional external states, exact colour basis and the tree amplitude of g g -> t tbar H (standard library).

A stdlib port of the producer's shared state/Born conventions (Peskin-Schroeder, g_s = 1, |g_Htt| = 1):
  quark-gluon i gamma^mu T^a, gluon propagator -i g/k^2, ttH -i, top propagator i (pslash+m)/(p^2-m^2),
  ggg f^{abc}[g^{mu nu}(k-p)^rho + g^{nu rho}(p-q)^mu + g^{rho mu}(q-k)^nu] (all incoming), i M = sum of diagrams.
Helicities (g1, g2, t, tbar), slot i has bit (3-j) of i for particle j, bit 0 -> -1 (labels '----' ... '++++').
Polarisations of the incoming gluons use the opposite-beam reference (eps^0 = 0, eps1.p2 = eps2.p1 = 0 exactly for
beams along +-z); the polar angle is taken from (pz, pT)/|p| directly, so beams along the z axis give exact zeros.
Colour: ordered basis (T^aT^b, T^bT^a, delta_ab delta_ij) with its exact Gram matrix (SU(3), T_F = 1/2).
Nothing here imports numpy or mpmath.
"""
import cmath
import math
from fractions import Fraction as Fr

NC = 3
# exact Gram matrix sum_{a,b,i,j} conj(X) Y of the basis (T^aT^b, T^bT^a, delta): N C_F^2, N C_F (C_F - C_A/2), N C_F, N (N^2-1)
CF = Fr(NC * NC - 1, 2 * NC)
GRAM_EXACT = [[NC * CF * CF, NC * CF * (CF - Fr(NC, 2)), NC * CF],
              [NC * CF * (CF - Fr(NC, 2)), NC * CF * CF, NC * CF],
              [NC * CF, NC * CF, Fr(NC * (NC * NC - 1))]]
GRAM = [[float(x) for x in row] for row in GRAM_EXACT]

I = 1j
Z4 = [[0j] * 4 for _ in range(4)]
GAMMA = [
    [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]],
    [[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]],
    [[0, 0, 0, -I], [0, 0, I, 0], [0, I, 0, 0], [-I, 0, 0, 0]],
    [[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]],
]
GAMMA = [[[complex(x) for x in row] for row in g] for g in GAMMA]
METRIC = (1, -1, -1, -1)
EYE = [[complex(i == j) for j in range(4)] for i in range(4)]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def mm(a, b):
    return [[a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] + a[i][3] * b[3][j] for j in range(4)]
            for i in range(4)]


def madd(*ms):
    return [[sum(m[i][j] for m in ms) for j in range(4)] for i in range(4)]


def mscale(c, a):
    return [[c * x for x in row] for row in a]


def trace(a):
    return a[0][0] + a[1][1] + a[2][2] + a[3][3]


def slash(p):
    """gamma^mu p_mu for a contravariant p."""
    return [[GAMMA[0][i][j] * p[0] - GAMMA[1][i][j] * p[1] - GAMMA[2][i][j] * p[2] - GAMMA[3][i][j] * p[3]
             for j in range(4)] for i in range(4)]


def row_mat_col(r, m, c):
    return sum(r[i] * m[i][j] * c[j] for i in range(4) for j in range(4))


def _angles(p):
    px, py, pz = (float(x) for x in p[1:])
    pt = math.hypot(px, py)
    n = math.sqrt(px * px + py * py + pz * pz)
    ct, st = pz / n, pt / n
    eph = complex(px / pt, py / pt) if pt else 1 + 0j
    return n, ct, st, eph


def _chi(p, lam):
    _, ct, _, eph = _angles(p)
    c2, s2 = math.sqrt((1 + ct) / 2), math.sqrt(max(0.0, (1 - ct) / 2))
    if lam > 0:
        return [c2 + 0j, eph * s2]
    return [-eph.conjugate() * s2, c2 + 0j]


def u_spinor(p, m, lam):
    n = _angles(p)[0]
    c = _chi(p, lam)
    a, b = math.sqrt(float(p[0]) + m), lam * n / math.sqrt(float(p[0]) + m)
    return [a * c[0], a * c[1], b * c[0], b * c[1]]


def v_spinor(p, m, lam):
    n = _angles(p)[0]
    c = _chi(p, -lam)
    a, b = -lam * n / math.sqrt(float(p[0]) + m), math.sqrt(float(p[0]) + m)
    return [a * c[0], a * c[1], b * c[0], b * c[1]]


def bar(u):
    return [u[0].conjugate(), u[1].conjugate(), -u[2].conjugate(), -u[3].conjugate()]


def eps_in(p, lam):
    """Physical polarisation of an incoming massless gluon of helicity lam (opposite-beam reference for +-z beams)."""
    _, ct, st, eph = _angles(p)
    cp, sp = eph.real, eph.imag
    r = 1 / math.sqrt(2)
    return [0j, r * (-lam * ct * cp + I * sp), r * (-lam * ct * sp - I * cp), r * lam * st + 0j]


def helicity_list():
    return [tuple(2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)) for i in range(16)]


def helicity_label(h):
    return "".join("+" if x > 0 else "-" for x in h)


def external_states(p, mt, hel):
    h1, h2, h3, h4 = hel
    return {"e1": eps_in(p[0], h1), "e2": eps_in(p[1], h2), "ubar": bar(u_spinor(p[2], mt, h3)),
            "v": v_spinor(p[3], mt, h4)}


def top_prop(q, mt):
    return mscale(I / (mdot(q, q) - mt * mt), madd(slash(q), mscale(mt, EYE)))


def top_current(p, mt, st, gluon_at_top_vertex):
    p3, p4, p5 = p[2], p[3], p[4]
    out = []
    for sg in range(4):
        if gluon_at_top_vertex:
            m = mscale(-I, mm(mscale(I, GAMMA[sg]), top_prop([-(a + b) for a, b in zip(p4, p5)], mt)))
        else:
            m = mm(mscale(-I, top_prop([a + b for a, b in zip(p3, p5)], mt)), mscale(I, GAMMA[sg]))
        out.append(row_mat_col(st["ubar"], m, st["v"]))
    return out


def k_current(st):
    """J_K^sigma = ubar(p3) i gamma^sigma v(p4) (the open top line seen by the K gluon)."""
    return [row_mat_col(st["ubar"], mscale(I, GAMMA[sg]), st["v"]) for sg in range(4)]


def born_ordered(p, mt, st):
    """Tree amplitude B = -i (i B) in the ordered colour basis (T^aT^b, T^bT^a, delta)."""
    p1, p2, p3, p4, p5 = p
    e1, e2 = st["e1"], st["e2"]
    s = mdot([a + b for a, b in zip(p1, p2)], [a + b for a, b in zip(p1, p2)])
    b = [0j, 0j, 0j]
    q = [a + c for a, c in zip(p1, p2)]
    mq = [-x for x in q]
    J = [x + y for x, y in zip(top_current(p, mt, st, True), top_current(p, mt, st, False))]
    kmp = [a - c for a, c in zip(p1, p2)]
    pmq = [a - c for a, c in zip(p2, mq)]
    qmk = [a - c for a, c in zip(mq, p1)]
    VJ = mdot(e1, e2) * mdot(kmp, J) + mdot(e2, J) * mdot(pmq, e1) + mdot(e1, J) * mdot(qmk, e2)
    amp = -I * (VJ * (-I / s))
    b[0] += -I * amp      # f^{abc} T^c = -i [T^a, T^b]
    b[1] += I * amp
    vert = {"g1": lambda: mscale(I, slash(e1)), "g2": lambda: mscale(I, slash(e2)), "H": lambda: mscale(-I, EYE)}
    mom_out = {"g1": [-x for x in p1], "g2": [-x for x in p2], "H": p5}
    import itertools
    for order in itertools.permutations(["g1", "g2", "H"]):
        m1 = [a + c for a, c in zip(p3, mom_out[order[0]])]
        m2 = [a + c for a, c in zip(m1, mom_out[order[1]])]
        mat = mm(mm(mm(mm(vert[order[0]](), top_prop(m1, mt)), vert[order[1]]()), top_prop(m2, mt)), vert[order[2]]())
        amp = -I * row_mat_col(st["ubar"], mat, st["v"])
        b[0 if order.index("g1") < order.index("g2") else 1] += amp
    return b


def colour_project(bra, ket):
    """sum over colours conj(bra) ket = bra^dagger GRAM ket in the ordered basis."""
    return sum(bra[i].conjugate() * GRAM[i][j] * ket[j] for i in range(3) for j in range(3))


def gram_apply(c):
    return [sum(GRAM[i][j] * c[j] for j in range(3)) for i in range(3)]


def perm_sign(seq):
    seq = list(seq)
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def tree_vertex_colour(order, closed_beam):
    """Colour coordinates of 1/2 f^{x y z} T^k_{ij} with (x, y, z) the colours of the legs in `order`.

    Legs: 'g1' -> a, 'g2' -> b, 'K' -> k (the open-line gluon, T^k_ij), 'q' -> the closed-top line, whose colour is
    tied to the beam gluon on the closed top by Tr(T^x T^y) = delta/2 (the 1/2 is the prefactor).  With
    f^{abk} T^k = -i (T^aT^b - T^bT^a): coordinates 1/2 sgn(sigma) (-i, +i, 0), sigma the permutation to (a, b, k)."""
    lab = {"g1": "a", "g2": "b", "K": "k", "q": "a" if closed_beam == "g1" else "b"}
    letters = [lab[x] for x in order]
    if sorted(letters) != ["a", "b", "k"]:
        raise ValueError(f"colour legs {order}")
    sg = perm_sign(["abk".index(x) for x in letters])
    return [0.5 * sg * -I, 0.5 * sg * I, 0j]


def gell_mann_check():
    """Float SU(3) check of GRAM and of f^{abk} T^k = -i [T^a, T^b] (fixed sign convention); returns max deviation."""
    r3 = 1 / math.sqrt(3)
    lam = [[[0, 1, 0], [1, 0, 0], [0, 0, 0]], [[0, -I, 0], [I, 0, 0], [0, 0, 0]], [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
           [[0, 0, 1], [0, 0, 0], [1, 0, 0]], [[0, 0, -I], [0, 0, 0], [I, 0, 0]], [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
           [[0, 0, 0], [0, 0, -I], [0, I, 0]], [[r3, 0, 0], [0, r3, 0], [0, 0, -2 * r3]]]
    T = [[[complex(x) / 2 for x in row] for row in l] for l in lam]

    def m3(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    def tr(a):
        return a[0][0] + a[1][1] + a[2][2]
    F = [[[(-2 * I * (tr(m3(m3(T[a], T[b]), T[c])) - tr(m3(m3(T[b], T[a]), T[c])))).real for c in range(8)]
          for b in range(8)] for a in range(8)]
    TT = {(a, b): m3(T[a], T[b]) for a in range(8) for b in range(8)}
    basis = [lambda a, b, i, j: TT[(a, b)][i][j], lambda a, b, i, j: TT[(b, a)][i][j],
             lambda a, b, i, j: complex(a == b and i == j)]
    dev = 0.0
    for x in range(3):
        for y in range(3):
            g = sum(basis[x](a, b, i, j).conjugate() * basis[y](a, b, i, j)
                    for a in range(8) for b in range(8) for i in range(3) for j in range(3))
            dev = max(dev, abs(g - GRAM[x][y]))
    for a in range(8):
        for b in range(8):
            for i in range(3):
                for j in range(3):
                    lhs = sum(F[a][b][k] * T[k][i][j] for k in range(8))
                    rhs = -I * (TT[(a, b)][i][j] - TT[(b, a)][i][j])
                    dev = max(dev, abs(lhs - rhs))
    return dev
