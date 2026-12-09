"""Four-dimensional external states, SU(3) colour and the tree amplitude for g g -> t tbar H.

Conventions (Peskin-Schroeder, D_mu = d_mu - i g A^a T^a), g_s = 1, Yukawa vertex -i (|g_Htt| = 1):
  quark-gluon  i g gamma^mu T^a          gluon propagator  -i g^{mu nu} delta^{ab}/(k^2+i0)
  ttH          -i                          top propagator    i (pslash+m)/(p^2-m^2+i0)
  ggg          g f^{abc}[g^{mu nu}(k-p)^rho + g^{nu rho}(p-q)^mu + g^{rho mu}(q-k)^nu], all incoming
The amplitude M is defined by i M = sum of Feynman diagrams.  Helicities are HV: four-dimensional
physical helicities of all external particles, ordered (g1, g2, t, tbar) with bit value 0 -> -1.
"""

import itertools

import mpmath as mp
import numpy as np

mp.mp.dps = 40
MT = mp.mpf(1733) / 10
MH = mp.mpf(125)

# ---------------------------------------------------------------- colour
_lam = np.zeros((8, 3, 3), dtype=complex)
_lam[0][0, 1] = _lam[0][1, 0] = 1
_lam[1][0, 1], _lam[1][1, 0] = -1j, 1j
_lam[2][0, 0], _lam[2][1, 1] = 1, -1
_lam[3][0, 2] = _lam[3][2, 0] = 1
_lam[4][0, 2], _lam[4][2, 0] = -1j, 1j
_lam[5][1, 2] = _lam[5][2, 1] = 1
_lam[6][1, 2], _lam[6][2, 1] = -1j, 1j
_lam[7][0, 0] = _lam[7][1, 1] = 1 / np.sqrt(3)
_lam[7][2, 2] = -2 / np.sqrt(3)
T = _lam / 2
F_ABC = np.real(-2j * (np.einsum("aij,bjk,cki->abc", T, T, T) - np.einsum("bij,ajk,cki->abc", T, T, T)))
TT_AB = np.einsum("aik,bkj->abij", T, T)          # (T^a T^b)_{ij}
TT_BA = np.einsum("bik,akj->abij", T, T)          # (T^b T^a)_{ij}
F_T = np.einsum("abc,cij->abij", F_ABC, T)       # f^{abc} T^c_{ij}


def colour_dot(c1, c2):
    """sum over all colours of conj(c1) c2."""
    return complex(np.sum(np.conj(c1) * c2))


# ---------------------------------------------------------------- Lorentz, spinors
G = mp.diag([1, -1, -1, -1])
I2x2 = mp.eye(2)
SIG = [
    mp.matrix([[0, 1], [1, 0]]),
    mp.matrix([[0, -1j], [1j, 0]]),
    mp.matrix([[1, 0], [0, -1]]),
]


def _block(a, b, c, d):
    m = mp.matrix(4, 4)
    for i in range(2):
        for j in range(2):
            m[i, j], m[i, j + 2], m[i + 2, j], m[i + 2, j + 2] = a[i, j], b[i, j], c[i, j], d[i, j]
    return m


Z2 = mp.zeros(2)
GAMMA = [_block(I2x2, Z2, Z2, -I2x2)] + [_block(Z2, s, -s, Z2) for s in SIG]  # Dirac representation


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash(p):
    return GAMMA[0] * p[0] - GAMMA[1] * p[1] - GAMMA[2] * p[2] - GAMMA[3] * p[3]


def _chi(p, lam):
    px, py, pz = p[1], p[2], p[3]
    n = mp.sqrt(px**2 + py**2 + pz**2)
    th = mp.acos(pz / n)
    ph = mp.atan2(py, px) if (px or py) else mp.mpf(0)
    if lam > 0:
        return mp.matrix([mp.cos(th / 2), mp.expj(ph) * mp.sin(th / 2)])
    return mp.matrix([-mp.expj(-ph) * mp.sin(th / 2), mp.cos(th / 2)])


def u_spinor(p, m, lam):
    n = mp.sqrt(p[1] ** 2 + p[2] ** 2 + p[3] ** 2)
    c = _chi(p, lam)
    a, b = mp.sqrt(p[0] + m), lam * n / mp.sqrt(p[0] + m)
    return mp.matrix([a * c[0], a * c[1], b * c[0], b * c[1]])


def v_spinor(p, m, lam):
    n = mp.sqrt(p[1] ** 2 + p[2] ** 2 + p[3] ** 2)
    c = _chi(p, -lam)
    a, b = -lam * n / mp.sqrt(p[0] + m), mp.sqrt(p[0] + m)
    return mp.matrix([a * c[0], a * c[1], b * c[0], b * c[1]])


def bar(u):
    return (GAMMA[0].T * u.conjugate()).T  # row vector ubar = u^dagger gamma^0


def eps_in(p, lam):
    """Physical polarisation of an incoming massless gluon of helicity lam."""
    px, py, pz = p[1], p[2], p[3]
    n = mp.sqrt(px**2 + py**2 + pz**2)
    th = mp.acos(pz / n)
    ph = mp.atan2(py, px) if (px or py) else mp.mpf(0)
    s2 = 1 / mp.sqrt(2)
    return [
        mp.mpc(0),
        s2 * (-lam * mp.cos(th) * mp.cos(ph) + 1j * mp.sin(ph)),
        s2 * (-lam * mp.cos(th) * mp.sin(ph) - 1j * mp.cos(ph)),
        s2 * lam * mp.sin(th),
    ]


def helicity_list():
    return [tuple(2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)) for i in range(16)]


def external_states(point, hel):
    p1, p2, p3, p4, _ = point["momenta"]
    h1, h2, h3, h4 = hel
    return {
        "e1": eps_in(p1, h1),
        "e2": eps_in(p2, h2),
        "ubar": bar(u_spinor(p3, MT, h3)),
        "v": v_spinor(p4, MT, h4),
    }


def top_prop(p):
    return (slash(p) + MT * mp.eye(4)) * (1j / (mdot(p, p) - MT**2))


def gamma_upper(sigma):
    return GAMMA[sigma]


def top_current(point, st, gluon_at_top_vertex):
    """J^sigma for one H position: ubar(p3) Gamma_t S Gamma_tbar v(p4), including i, -i and S.

    gluon_at_top_vertex=False: H is on the outgoing-top vertex, gluon on the antitop vertex."""
    p1, p2, p3, p4, p5 = point["momenta"]
    out = []
    for sig in range(4):
        if gluon_at_top_vertex:
            # ubar (i gamma^sig) S(-(p4+p5)) (-i) v
            m = (1j * GAMMA[sig]) * top_prop([-(a + b) for a, b in zip(p4, p5)]) * (-1j)
        else:
            # ubar (-i) S(p3+p5) (i gamma^sig) v
            m = (-1j) * top_prop([a + b for a, b in zip(p3, p5)]) * (1j * GAMMA[sig])
        out.append((st["ubar"] * m * st["v"])[0, 0])
    return out


def contravariant_sum(*vs):
    return [sum(v[i] for v in vs) for i in range(4)]


def born(point, st):
    """Return list of (colour tensor, amplitude B) per diagram with B = -i (i B)."""
    p1, p2, p3, p4, p5 = point["momenta"]
    e1, e2 = st["e1"], st["e2"]
    s = point["s"]
    terms = []
    # s-channel: ggg vertex legs (a,mu,p1), (b,nu,p2), (c,rho,-q); propagator -i g/s; top current
    q = contravariant_sum(p1, p2)
    mq = [-x for x in q]
    k, pp, qq = p1, p2, mq
    J = contravariant_sum(top_current(point, st, True), top_current(point, st, False))
    # V^rho = (e1.e2)(k-p)^rho + e2^rho (p-q).e1 + e1^rho (q-k).e2
    kmp = [a - b for a, b in zip(k, pp)]
    pmq = [a - b for a, b in zip(pp, qq)]
    qmk = [a - b for a, b in zip(qq, k)]
    VJ = mdot(e1, e2) * mdot(kmp, J) + mdot(e2, J) * mdot(pmq, e1) + mdot(e1, J) * mdot(qmk, e2)
    iB = VJ * (-1j / s)
    terms.append(("s", F_T, -1j * iB))
    # t/u-channel orderings along the top line
    vert = {
        "g1": lambda: 1j * slash(e1),
        "g2": lambda: 1j * slash(e2),
        "H": lambda: -1j * mp.eye(4),
    }
    mom_out = {"g1": [-x for x in p1], "g2": [-x for x in p2], "H": p5}
    for order in itertools.permutations(["g1", "g2", "H"]):
        # chain ubar(p3) V(order[0]) S V(order[1]) S V(order[2]) v(p4)
        m1 = contravariant_sum(p3, mom_out[order[0]])
        m2 = contravariant_sum(m1, mom_out[order[1]])
        mat = vert[order[0]]() * top_prop(m1) * vert[order[1]]() * top_prop(m2) * vert[order[2]]()
        iB = (st["ubar"] * mat * st["v"])[0, 0]
        col = TT_AB if order.index("g1") < order.index("g2") else TT_BA
        terms.append(("".join(order), col, -1j * iB))
    return terms
