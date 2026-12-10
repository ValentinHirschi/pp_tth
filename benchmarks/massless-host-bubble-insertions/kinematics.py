"""Four-dimensional external states, Born amplitudes and Born-weighted overlaps (standard library only, binary64).

Dirac representation, metric (+,-,-,-).  Beams along +-z (both fixtures).  Gluon polarisations: the two linear
transverse vectors (0,1,0,0), (0,0,1,0) for each beam, i.e. physical polarisations with the opposite beam as
reference vector (the convention of the released gg packages); the sum over them equals the helicity sum.
Top spinors: any orthonormal spin basis (sums reproduce pslash +- m).

gg Born: 8 diagrams (two s-channel with the three-gluon vertex, six with both gluons on the top line), decomposed in
the colour basis c1 = (T^a T^b)_{t tbar}, c2 = (T^b T^a)_{t tbar};  f^{abc} T^c = -i (c1 - c2).
qqbar Born: two s-channel diagrams, colour T^c_{qbar q} T^c_{t tbar}, colour overlap 2.
The top block J^s (top line with the Higgs and the gluon vertex, without the s-channel propagator) depends on the side:
  H next to t:     ubar(pt) (-i) i(pt+pH+m)/((pt+pH)^2-m^2) (i gamma^s) v(ptb)
  H next to tbar:  ubar(pt) (i gamma^s) i(-ptb-pH+m)/((ptb+pH)^2-m^2) (-i) v(ptb)
"""
import json
import math
from pathlib import Path

G0 = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
G1 = [[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]]
G2 = [[0, 0, 0, -1j], [0, 0, 1j, 0], [0, 1j, 0, 0], [-1j, 0, 0, 0]]
G3 = [[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]]
GAM = [[[complex(x) for x in r] for r in g] for g in (G0, G1, G2, G3)]
MET = [1, -1, -1, -1]
ID4 = [[complex(1 if i == j else 0) for j in range(4)] for i in range(4)]


def dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def vadd(*args):
    out = [0j] * 4
    for c, v in args:
        for i in range(4):
            out[i] += c * v[i]
    return out


def mmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def madd(A, B, c=1):
    return [[A[i][j] + c * B[i][j] for j in range(4)] for i in range(4)]


def mscale(A, c):
    return [[c * A[i][j] for j in range(4)] for i in range(4)]


def mv(A, x):
    return [sum(A[i][k] * x[k] for k in range(4)) for i in range(4)]


def vm(x, A):
    return [sum(x[k] * A[k][j] for k in range(4)) for j in range(4)]


def sl(p):
    out = [[0j] * 4 for _ in range(4)]
    for mu in range(4):
        out = madd(out, GAM[mu], MET[mu] * p[mu])
    return out


def bar(u):
    """ubar = u^dagger gamma^0"""
    return vm([x.conjugate() for x in u], GAM[0])


def _pauli_dot(p):
    x, y, z = p[1], p[2], p[3]
    return [[z, x - 1j * y], [x + 1j * y, -z]]


def u_spinor(p, m, s):
    E = p[0]
    chi = [1, 0] if s == 0 else [0, 1]
    sp = _pauli_dot(p)
    n = math.sqrt((E + m).real)
    low = [(sp[0][0] * chi[0] + sp[0][1] * chi[1]) / n, (sp[1][0] * chi[0] + sp[1][1] * chi[1]) / n]
    return [n * chi[0], n * chi[1], low[0], low[1]]


def v_spinor(p, m, s):
    E = p[0]
    eta = [0, 1] if s == 0 else [1, 0]
    sp = _pauli_dot(p)
    n = math.sqrt((E + m).real)
    up = [(sp[0][0] * eta[0] + sp[0][1] * eta[1]) / n, (sp[1][0] * eta[0] + sp[1][1] * eta[1]) / n]
    return [up[0], up[1], n * eta[0], n * eta[1]]


def load_event(path):
    d = json.loads(Path(path).read_text())
    P = [[complex(x) for x in p] for p in d["momenta_GeV"]]
    return dict(name=d["name"], mt=d["mt_GeV"], mh=d["mh_GeV"], p1=P[0], p2=P[1], pt=P[2], ptb=P[3], pH=P[4])


def top_current(ev, side, s3, s4):
    """J^s (contravariant components) for top spins s3 (t), s4 (tbar)"""
    m = ev["mt"]
    ub = bar(u_spinor(ev["pt"], m, s3))
    v = v_spinor(ev["ptb"], m, s4)
    J = []
    for mu in range(4):
        gmu = GAM[mu]
        if side == "t":
            P = vadd((1, ev["pt"]), (1, ev["pH"]))
            prop = mscale(madd(sl(P), ID4, m), 1j / (dot(P, P) - m * m))
            M = mmul(mmul(mscale(ID4, -1j), prop), mscale(gmu, 1j))
        else:
            P = vadd((-1, ev["ptb"]), (-1, ev["pH"]))
            prop = mscale(madd(sl(P), ID4, m), 1j / (dot(P, P) - m * m))
            M = mmul(mmul(mscale(gmu, 1j), prop), mscale(ID4, -1j))
        # gamma^mu carries an upper index; J^mu = ubar gamma^mu ... v
        J.append(sum(ub[i] * mv(M, v)[i] for i in range(4)))
    return J


def lower(v):
    return [MET[i] * v[i] for i in range(4)]


POLS = [[0j, 1 + 0j, 0j, 0j], [0j, 0j, 1 + 0j, 0j]]


# ------------------------------------------------------------------------------- gg Born
def ggg_vertex_contract(e1, p1, e2, p2, q3):
    """V^{mnr}(p1, p2, q3) e1_m e2_n (all momenta incoming), returns vector with upper index r"""
    t1 = vadd((dot(e1, e2), vadd((1, p1), (-1, p2))))
    t2 = vadd((dot(vadd((1, p2), (-1, q3)), e1), e2))
    t3 = vadd((dot(vadd((1, q3), (-1, p1)), e2), e1))
    return vadd((1, t1), (1, t2), (1, t3))


def gg_born(ev, h1, h2, s3, s4):
    """colour components (A1, A2) of the gg Born for polarisations h1, h2 and top spins s3, s4"""
    m = ev["mt"]
    e1, e2 = POLS[h1], POLS[h2]
    p1, p2, pH = ev["p1"], ev["p2"], ev["pH"]
    q = vadd((1, p1), (1, p2))
    s = dot(q, q)
    A1 = A2 = 0j
    # s-channel: f^{a b c} V(p1,p2,-q) (-i g/s) J_c T^c  ->  colour -i (c1 - c2)
    Vv = ggg_vertex_contract(e1, p1, e2, p2, vadd((-1, q)))
    for side in ("t", "tb"):
        J = top_current(ev, side, s3, s4)
        amp = dot(Vv, J) * (-1j / s)
        A1 += -1j * amp
        A2 += 1j * amp
    # gluons on the top line
    ub = bar(u_spinor(ev["pt"], m, s3))
    v = v_spinor(ev["ptb"], m, s4)
    X = {"g1": (mscale(sl(e1), 1j), p1), "g2": (mscale(sl(e2), 1j), p2), "H": (mscale(ID4, -1j), vadd((-1, pH)))}
    import itertools
    for order in itertools.permutations(["g1", "g2", "H"]):
        # order = vertices from the v(ptb) end towards ubar(pt)
        P = vadd((-1, ev["ptb"]))
        M = ID4
        mats = []
        for n, name in enumerate(order):
            V, k = X[name]
            mats.append(V)
            P = vadd((1, P), (1, k))
            if n < 2:
                mats.append(mscale(madd(sl(P), ID4, m), 1j / (dot(P, P) - m * m)))
        for A in mats:
            M = mmul(A, M)
        amp = sum(ub[i] * mv(M, v)[i] for i in range(4))
        # colour: matrix order is reversed w.r.t. 'order'; c1 = T^a T^b means g1 left of g2 in the matrix product
        i1, i2 = order.index("g1"), order.index("g2")
        if i1 > i2:
            A1 += amp
        else:
            A2 += amp
    return A1, A2


GG_C11, GG_C12 = 16.0 / 3.0, -2.0 / 3.0         # sum Tr(T^a T^b T^b T^a), sum Tr(T^a T^b T^a T^b) for SU(3)


def gg_born_squared(ev):
    tot = 0.0
    for h1 in range(2):
        for h2 in range(2):
            for s3 in range(2):
                for s4 in range(2):
                    A1, A2 = gg_born(ev, h1, h2, s3, s4)
                    tot += (GG_C11 * (abs(A1) ** 2 + abs(A2) ** 2) + 2 * GG_C12 * (A1.conjugate() * A2).real)
    return tot


# ------------------------------------------------------------------------------- qqbar Born
def quark_current(ev, s1, s2):
    """a^r = vbar(p2) gamma^r u(p1), massless"""
    u = u_spinor(ev["p1"], 0.0, s1)
    vb = bar(v_spinor(ev["p2"], 0.0, s2))
    return [sum(vb[i] * mv(GAM[mu], u)[i] for i in range(4)) for mu in range(4)]


def qq_born_overlaps(ev):
    """<B|B_k> for k = t, tb, summed over spins and colours (colour factor 2)"""
    q = vadd((1, ev["p1"]), (1, ev["p2"]))
    s = dot(q, q).real
    out = {"t": 0j, "tb": 0j}
    for s1 in range(2):
        for s2 in range(2):
            a = quark_current(ev, s1, s2)
            for s3 in range(2):
                for s4 in range(2):
                    B = {}
                    for side in ("t", "tb"):
                        J = top_current(ev, side, s3, s4)
                        B[side] = 1j * dot(a, J) * (-1j / s)
                    tot = B["t"] + B["tb"]
                    for side in ("t", "tb"):
                        out[side] += 2 * tot.conjugate() * B[side]
    return out


# ------------------------------------------------------------------------------- gg Born-weighted monomials
def gg_overlap_vectors(ev, side):
    """list over helicities of (W, e1, e2, j) with W = -i (C11 - C12) conj(A1 - A2), j = (-i/s) J_side"""
    q = vadd((1, ev["p1"]), (1, ev["p2"]))
    s = dot(q, q).real
    out = []
    for h1 in range(2):
        for h2 in range(2):
            for s3 in range(2):
                for s4 in range(2):
                    A1, A2 = gg_born(ev, h1, h2, s3, s4)
                    W = -1j * (GG_C11 - GG_C12) * (A1 - A2).conjugate()
                    J = top_current(ev, side, s3, s4)
                    j = [(-1j / s) * x for x in J]
                    out.append((W, POLS[h1], POLS[h2], j))
    return out


def eval_monomial(mono, vecs, Y):
    """mono: tuple of ((a, b), n); vecs: name -> 4-vector; ('Y','Y') -> Y"""
    val = 1 + 0j
    for (a, b), n in mono:
        if a == "Y":
            val *= Y ** n
        else:
            val *= dot(vecs[a], vecs[b]) ** n
    return val
