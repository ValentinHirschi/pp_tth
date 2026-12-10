"""Route 2, kinematics: numpy Dirac algebra in 4 and in n (even) dimensions, spinors, polarisations, SU(3)
generators and the tree amplitudes.  Shares no code with route 1 (no import from the package root).

Conventions (Peskin-Schroeder, g_s = |g_Htt| = 1, iM = product of the Feynman factors):
  q q g / t t g   i gamma^mu T^a          t t H   -i            gluon propagator  -i g/(q^2)
  g g g           f^{abc} [g^{mn}(k-p)^r + g^{nr}(p-q)^m + g^{rm}(q-k)^n]   (all momenta incoming)
  top propagator  i (qslash + m)/(q^2 - m^2), q along the fermion arrow
Gluon polarisations: linear, transverse to the beam (x and y) in the frame of the event (opposite-beam reference).
"""
import json
import numpy as np

G4 = np.diag([1.0, -1.0, -1.0, -1.0])
_s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
_I2, _Z2 = np.eye(2, dtype=complex), np.zeros((2, 2), complex)
GAM4 = np.array([np.block([[_I2, _Z2], [_Z2, -_I2]])] + [np.block([[_Z2, s], [-s, _Z2]]) for s in _s])
GAM5 = 1j * GAM4[0] @ GAM4[1] @ GAM4[2] @ GAM4[3]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash4(p):
    return GAM4[0] * p[0] - GAM4[1] * p[1] - GAM4[2] * p[2] - GAM4[3] * p[3]


def gammas_n(n):
    """n-dim Clifford algebra (n even >= 4), {g^m, g^n} = 2 g^{mn} with g = diag(1, -1, ..., -1), size 4 * 2^{(n-4)/2}:
    g^mu (x) 1 for mu < 4, gamma5 (x) E_a for the extra directions, E_a anti-hermitian Euclidean generators (E_a^2 = -1)."""
    k = (n - 4) // 2
    assert n == 4 + 2 * k
    if k == 0:
        return GAM4.copy()
    # 2k Euclidean generators of size 2^k with {E_a, E_b} = 2 delta  (Jordan-Wigner), then times i
    X, Y, Z = _s
    gens = []
    for j in range(k):
        for P in (X, Y):
            m = np.array([[1.0 + 0j]])
            for t in range(k):
                m = np.kron(m, Z if t < j else (P if t == j else _I2))
            gens.append(m)
    d = 2 ** k
    out = [np.kron(GAM4[mu], np.eye(d)) for mu in range(4)] + [np.kron(GAM5, 1j * E) for E in gens]
    return np.array(out)


def u_spinor(p, m, s):
    E = p[0].real
    pv = np.array(p[1:4], complex)
    chi = np.eye(2, dtype=complex)[s]
    sp = sum(pv[i] * _s[i] for i in range(3))
    return np.sqrt(E + m) * np.concatenate([chi, sp @ chi / (E + m)])


def v_spinor(p, m, s):
    E = p[0].real
    pv = np.array(p[1:4], complex)
    eta = np.eye(2, dtype=complex)[s]
    sp = sum(pv[i] * _s[i] for i in range(3))
    return np.sqrt(E + m) * np.concatenate([sp @ eta / (E + m), eta])


def bar(x):
    return x.conj() @ GAM4[0]


POLS = [np.array([0, 1, 0, 0], complex), np.array([0, 0, 1, 0], complex)]


def load_event(path):
    d = json.load(open(path))
    P = [np.array(p, dtype=complex) for p in d["momenta_GeV"]]
    return dict(mt=float(d["mt_GeV"]), p1=P[0], p2=P[1], pt=P[2], ptb=P[3], pH=P[4])


# ------------------------------------------------------------------------------------------------ SU(3)
LAM = np.zeros((8, 3, 3), complex)
LAM[0][0, 1] = LAM[0][1, 0] = 1
LAM[1][0, 1], LAM[1][1, 0] = -1j, 1j
LAM[2][0, 0], LAM[2][1, 1] = 1, -1
LAM[3][0, 2] = LAM[3][2, 0] = 1
LAM[4][0, 2], LAM[4][2, 0] = -1j, 1j
LAM[5][1, 2] = LAM[5][2, 1] = 1
LAM[6][1, 2], LAM[6][2, 1] = -1j, 1j
LAM[7] = np.diag([1, 1, -2]) / np.sqrt(3)
TT = LAM / 2
# f^{abc} = -2 i Tr([T^a, T^b] T^c)
FF = (-2j * (np.einsum("aij,bjk,cki->abc", TT, TT, TT) - np.einsum("bij,ajk,cki->abc", TT, TT, TT))).real


# ------------------------------------------------------------------------------------------------ top line
def top_line(ev, side, s3, s4):
    """vector T^r (contravariant, 4 comps): ubar(pt) [Higgs/top propagator] (i gamma^r) v(ptb) with the Higgs on 'side',
    times the s-channel gluon propagator -i g_{rs}/q^2 (index raised back): the object the incoming block contracts with"""
    m = ev["mt"]
    ub = bar(u_spinor(ev["pt"], m, s3))
    v = v_spinor(ev["ptb"], m, s4)
    q = ev["p1"] + ev["p2"]
    out = np.zeros(4, complex)
    for r in range(4):
        gr = 1j * GAM4[r]
        if side == "t":
            P = ev["pt"] + ev["pH"]
            M = (-1j) * (1j * (slash4(P) + m * np.eye(4)) / (mdot(P, P) - m * m)) @ gr
        else:
            P = -(ev["ptb"] + ev["pH"])
            M = gr @ (1j * (slash4(P) + m * np.eye(4)) / (mdot(P, P) - m * m)) * (-1j)
        out[r] = ub @ M @ v
    # contract with the propagator -i g_{rs}/q^2 :  T^s = sum_r out^r (-i g_rs / q^2), raised:  T^s = -i out^s / q^2
    return -1j * out / mdot(q, q).real


def ggg(k, p, q, gm):
    """colour-stripped three-gluon vertex V^{mnr}(k, p, q), all momenta incoming, contravariant indices, metric gm (n-dim)"""
    g = np.diag(gm)
    return (np.einsum("mn,r->mnr", g, k - p) + np.einsum("nr,m->mnr", g, p - q) + np.einsum("rm,n->mnr", g, q - k))


def gg_born(ev, h1, h2, s3, s4):
    """colour-ordered amplitudes (A1, A2) of the product of Feynman factors: B = A1 (T^a T^b)_{t tb} + A2 (T^b T^a)_{t tb}"""
    m = ev["mt"]
    e1, e2 = POLS[h1], POLS[h2]
    ub = bar(u_spinor(ev["pt"], m, s3))
    v = v_spinor(ev["ptb"], m, s4)
    p1, p2, pt, ptb, pH = ev["p1"], ev["p2"], ev["pt"], ev["ptb"], ev["pH"]
    I4 = np.eye(4)

    def prop(P):
        return 1j * (slash4(P) + m * I4) / (mdot(P, P) - m * m)
    ins = {"a": (1j * slash4(e1), -p1), "b": (1j * slash4(e2), -p2), "H": (-1j * I4, pH)}   # (vertex, outgoing momentum)
    A = {"ab": 0j, "ba": 0j}
    import itertools
    for order in itertools.permutations(["a", "b", "H"]):
        M = np.eye(4, dtype=complex)
        P = pt.copy()
        for i, x in enumerate(order):
            vtx, pout = ins[x]
            M = M @ vtx
            P = P + pout
            if i < 2:
                M = M @ prop(P)
        val = ub @ M @ v
        key = "ab" if order.index("a") < order.index("b") else "ba"
        A[key] += val
    # s-channel: f^{abc} V^{mnr}(p1, p2, -q) e1_m e2_n  (-i g_rs/q^2)  [top line]^s ; f^{abc} T^c = -i (T^aT^b - T^bT^a)
    q = p1 + p2
    V = ggg(p1, p2, -q, [1, -1, -1, -1])
    vr = np.einsum("mnr,m,n->r", V, e1 * G4.diagonal(), e2 * G4.diagonal())     # contravariant r
    s_amp = 0j
    for side in ("t", "tb"):
        T = top_line(ev, side, s3, s4)        # includes the propagator
        s_amp += mdot(vr, T)
    A["ab"] += -1j * s_amp
    A["ba"] += 1j * s_amp
    return A["ab"], A["ba"]


def gg_colour_matrix():
    """C_kl = sum_colours conj(c_k) c_l, c1 = (T^a T^b)_{ij}, c2 = (T^b T^a)_{ij}"""
    c1 = np.einsum("aij,bjk->abik", TT, TT)
    c2 = np.einsum("bij,ajk->abik", TT, TT)
    cs = [c1, c2]
    return np.array([[np.sum(cs[k].conj() * cs[l]) for l in range(2)] for k in range(2)])


def gg_born_sq(ev):
    C = gg_colour_matrix()
    tot = 0.0
    for h1 in range(2):
        for h2 in range(2):
            for s3 in range(2):
                for s4 in range(2):
                    A = np.array(gg_born(ev, h1, h2, s3, s4))
                    tot += (A.conj() @ C @ A).real
    return tot


def quark_spinors(ev, s1, s2):
    """u(p1, s1) and vbar(p2, s2), massless, 4-dim"""
    return u_spinor(ev["p1"], 0.0, s1), bar(v_spinor(ev["p2"], 0.0, s2))


def qq_born_side(ev, side, s1, s2, s3, s4):
    """product of Feynman factors of the s-channel Born diagram with the Higgs on 'side', colour stripped:
    vbar(p2) (i gamma^r) u(p1)  x  T_r   (T includes the gluon propagator); colour T^c_{j2 i1} T^c_{t tb}"""
    u, vb = quark_spinors(ev, s1, s2)
    a = np.array([vb @ (1j * GAM4[r]) @ u for r in range(4)])
    return mdot(a, top_line(ev, side, s3, s4))


def qq_born_overlaps(ev):
    """<B|B_side> = sum_spins,colours conj(B) B_side;  colour factor sum |T^c_{j i} T^c_{k l}|^2 = 2"""
    col = np.sum(np.abs(np.einsum("cji,ckl->jikl", TT, TT)) ** 2)
    out = {}
    for side in ("t", "tb"):
        tot = 0j
        for s1 in range(2):
            for s2 in range(2):
                for s3 in range(2):
                    for s4 in range(2):
                        B = qq_born_side(ev, "t", s1, s2, s3, s4) + qq_born_side(ev, "tb", s1, s2, s3, s4)
                        tot += np.conj(B) * qq_born_side(ev, side, s1, s2, s3, s4)
        out[side] = tot * col
    return out
