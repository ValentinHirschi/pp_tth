"""External states, SU(3) colour, Born amplitude and top-line chains for g g -> t tbar H.

Conventions (Peskin-Schroeder, D_mu = d_mu - i g A^a T^a), g_s = 1, |g_Htt| = 1:
  q q g vertex  i gamma^mu T^a      gluon propagator  -i g^{mu nu}/(k^2+i0)
  t t H vertex  -i                  top propagator    i (pslash + m)/(p^2 - m^2 + i0)
  g g g vertex  f^{abc} V^{mu nu rho}(k,p,r), V = g^{mu nu}(k-p)^rho + cyclic, momenta incoming
  i M = sum of Feynman diagrams.
External states are four-dimensional (HV).  Helicity spinors use the chiral (Weyl) representation,
independent of the Dirac-representation states of the ghost campaign.  Gluon helicity vectors
are built from spinor products.  Everything is numpy complex128.
"""
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
MT = 173.3
MH = 125.0
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])

# ------------------------------------------------------------------ colour
lam = np.zeros((8, 3, 3), dtype=complex)
lam[0][0, 1] = lam[0][1, 0] = 1
lam[1][0, 1], lam[1][1, 0] = -1j, 1j
lam[2][0, 0], lam[2][1, 1] = 1, -1
lam[3][0, 2] = lam[3][2, 0] = 1
lam[4][0, 2], lam[4][2, 0] = -1j, 1j
lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2], lam[6][2, 1] = -1j, 1j
lam[7][0, 0] = lam[7][1, 1] = 1 / np.sqrt(3)
lam[7][2, 2] = -2 / np.sqrt(3)
TG = lam / 2
# f^{abc} = -2 i Tr([T^a, T^b] T^c)
FABC = np.real(-2j * (np.einsum("aij,bjk,cki->abc", TG, TG, TG) - np.einsum("bij,ajk,cki->abc", TG, TG, TG)))
COL_AB = np.einsum("aik,bkj->abij", TG, TG)
COL_BA = np.einsum("bik,akj->abij", TG, TG)
COL_F = np.einsum("abc,cij->abij", FABC, TG)
CF, CA, TF = 4 / 3, 3.0, 0.5


def cdot(c1, c2):
    return complex(np.sum(np.conj(c1) * c2))


# ------------------------------------------------------------------ Dirac algebra (chiral rep)
s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
SIG = [s0, sx, sy, sz]
SIGB = [s0, -sx, -sy, -sz]
GAM = []
for mu in range(4):
    g = np.zeros((4, 4), dtype=complex)
    g[0:2, 2:4] = SIG[mu]
    g[2:4, 0:2] = SIGB[mu]
    GAM.append(g)
GAM = np.array(GAM)
ONE = np.eye(4, dtype=complex)


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash(p):
    return GAM[0] * p[0] - GAM[1] * p[1] - GAM[2] * p[2] - GAM[3] * p[3]


def lower(v):
    return METRIC @ v


def helicity_2spinor(p, h):
    px, py, pz = p[1], p[2], p[3]
    n = np.sqrt(px * px + py * py + pz * pz)
    th = np.arccos(np.clip(pz / n, -1, 1))
    ph = np.arctan2(py, px)
    if h > 0:
        return np.array([np.cos(th / 2), np.exp(1j * ph) * np.sin(th / 2)])
    return np.array([-np.exp(-1j * ph) * np.sin(th / 2), np.cos(th / 2)])


def u_spinor(p, m, h):
    """Chiral rep: u = (sqrt(p.sigma) xi, sqrt(p.sigmabar) xi) with helicity eigenstate xi."""
    n = np.linalg.norm(p[1:])
    xi = helicity_2spinor(p, h)
    wm, wp = np.sqrt(p[0] - h * n), np.sqrt(p[0] + h * n)
    return np.concatenate([wm * xi, wp * xi])


def _vplus(p, h, eta):
    n = np.linalg.norm(p[1:])
    # p.sigma acting on eta (helicity -h): eigenvalue E + h n ; p.sigmabar: E - h n
    a = np.sqrt(p[0] + h * n) * eta
    b = -np.sqrt(p[0] - h * n) * eta
    return np.concatenate([a, b])


def bar(u):
    return np.conj(u) @ GAM[0]


def eps_in(p, h):
    """Incoming massless gluon, helicity h, physical (transverse, no time component)."""
    px, py, pz = p[1], p[2], p[3]
    n = np.sqrt(px * px + py * py + pz * pz)
    th = np.arccos(np.clip(pz / n, -1, 1))
    ph = np.arctan2(py, px)
    e1 = np.array([0, np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)])
    e2 = np.array([0, -np.sin(ph), np.cos(ph), 0])
    return (-h * e1 - 1j * e2) / np.sqrt(2)


def eps_linear(p, k):
    px, py, pz = p[1], p[2], p[3]
    n = np.sqrt(px * px + py * py + pz * pz)
    th = np.arccos(np.clip(pz / n, -1, 1))
    ph = np.arctan2(py, px)
    if k == 0:
        return np.array([0, np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], dtype=complex)
    return np.array([0, -np.sin(ph), np.cos(ph), 0], dtype=complex)


# ------------------------------------------------------------------ points
def load_point(name="archived"):
    d = json.loads((ROOT / "benchmarks/two-loop-complete-mixed-gg.json").read_text())
    p = next(x for x in d["points"] if x["point"] == name)
    assert p["mt_GeV"] == 173.3 and p["mh_GeV"] == 125.0
    mom = [np.array(v, dtype=float) for v in p["momenta_GeV"]]
    return {"name": name, "momenta": mom, "born_reference": p.get("born"), "mt": MT, "mh": MH}


def custom_point(mom, mt, mh, name="custom"):
    return {"name": name, "momenta": [np.array(v, dtype=float) for v in mom], "mt": mt, "mh": mh}


HELICITIES = [tuple(2 * ((i >> j) & 1) - 1 for j in (3, 2, 1, 0)) for i in range(16)]


def states(pt, hel, basis="helicity"):
    p1, p2, p3, p4, _ = pt["momenta"]
    h1, h2, h3, h4 = hel
    m = pt["mt"]
    if basis == "helicity":
        e1, e2 = eps_in(p1, h1), eps_in(p2, h2)
    elif basis == "helicity_ref_top":
        # same helicities, reference vector p3 instead of the other beam: e -> e - (e.p3)/(p.p3) p
        e1, e2 = eps_in(p1, h1), eps_in(p2, h2)
        e1 = e1 - mdot(e1, p3) / mdot(p1, p3) * p1
        e2 = e2 - mdot(e2, p3) / mdot(p2, p3) * p2
    else:  # linear real polarizations, index (h+1)//2
        e1, e2 = eps_linear(p1, (h1 + 1) // 2), eps_linear(p2, (h2 + 1) // 2)
    return {"e1": e1, "e2": e2, "ubar": bar(u_spinor(p3, m, h3)), "v": _vplus(p4, h4, helicity_2spinor(p4, -h4)), "basis": basis}


def top_prop(p, m):
    return (slash(p) + m * ONE) * (1j / (mdot(p, p) - m * m))


# ------------------------------------------------------------------ amplitude building blocks
def ggg_current(pt, st):
    """u^rho = V^{mu nu rho}(p1, p2, -q) e1_mu e2_nu (colour f^{a b c}, stripped)."""
    p1, p2 = pt["momenta"][:2]
    e1, e2 = st["e1"], st["e2"]
    q = p1 + p2
    k, pp, r = p1, p2, -q
    # V^{mu nu rho} e1_mu e2_nu = (e1.e2)(k-p)^rho + e2^rho (p-r).e1 + e1^rho (r-k).e2
    return mdot(e1, e2) * (k - pp) + e2 * mdot(pp - r, e1) + e1 * mdot(r - k, e2)


def top_line_vertices(pt, st):
    p1, p2, p3, p4, p5 = pt["momenta"]
    return {
        "g1": (lambda: 1j * slash(st["e1"]), -p1),
        "g2": (lambda: 1j * slash(st["e2"]), -p2),
        "H": (lambda: -1j * ONE, p5),
    }


def chain(pt, st, order, inserts=None, gstar_index=None):
    """ubar(p3) V1 S V2 S ... v(p4).

    order: tokens among 'g1','g2','H','G' ('G' = s-channel gluon with free Lorentz index).
    inserts: {propagator position k: matrix function X(Q)} inserting S(Q) X(Q) S(Q).
    Returns a scalar, or a length-4 contravariant vector when 'G' is present (J^sigma)."""
    p3 = pt["momenta"][2]
    m = pt["mt"]
    q = pt["momenta"][0] + pt["momenta"][1]
    verts = top_line_vertices(pt, st)
    inserts = inserts or {}

    def build(sig):
        mat = st["ubar"].copy()
        mom = p3.copy()
        for k, tok in enumerate(order):
            if tok == "G":
                V = 1j * GAM[sig]
                mom = mom - q
            else:
                fn, out = verts[tok]
                V = fn()
                mom = mom + out
            mat = mat @ V
            if k < len(order) - 1:
                S = top_prop(mom, m)
                if k in inserts:
                    mat = mat @ S @ inserts[k](mom) @ S
                else:
                    mat = mat @ S
        return mat @ st["v"]

    if "G" in order:
        return np.array([build(sig) for sig in range(4)])
    return build(None)


def born_terms(pt, st):
    """List of (label, colour tensor, B) with B = -i (diagram)."""
    u = ggg_current(pt, st)
    s = mdot(*pt["momenta"][:2]) * 2
    out = []
    for order in (("H", "G"), ("G", "H")):
        J = chain(pt, st, order)
        diag = mdot(u, J) * (-1j / s)
        out.append(("s:" + "".join(order), COL_F, -1j * diag))
    for order in itertools.permutations(["g1", "g2", "H"]):
        diag = chain(pt, st, list(order))
        col = COL_AB if order.index("g1") < order.index("g2") else COL_BA
        out.append(("t:" + "".join(order), col, -1j * diag))
    return out


def born_colour_vector(terms):
    tot = 0
    for _, c, b in terms:
        tot = tot + c * b
    return tot
