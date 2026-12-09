"""(Ported from the producer's check_numerators.py; exact colour converted to complex.)
Independent check of the graph-route integrands (graphs.py + algebra.py) against hand-derived diagram
expressions evaluated with explicit Clifford matrices (route2.Cl) in d = 4, 6, 8 at random loop momenta.

Hand derivation (incoming q(p1) qbar(p2); quark line momentum l from the q to the qbar vertex):
  triangle, orientation A (fermion flow X3 -> X1 -> X2 -> X3; g1 = p1 - l enters at X1, g2 = l + p2 at X2,
  g* leaves at X3; r on X3->X1):
     N = Tr[p2 g^nu l g^rho p1 g_mu] * Tr[g_rho r g^mu (r+q) g_nu (r+g1)]
     factors: open i^3, closed i^6, gluons (-i)^2, loop -1, measure i^2 ; colour T^cT^b Tr(T^bT^aT^c) = -1/6
  orientation B: Tr[g_rho (r') g_nu (r'-g2) g^mu (r'-q)] with r' on X1->X3 ... colour Tr(T^bT^cT^a): 7/12
     (r' = -r is the momentum along the reversed flow; we use the identical loop momentum r for the comparison)
  dressed g g g vertex, dressed gluon on the q (dressed=1) or qbar side (2):
     N = Tr[p2 g^nu l g^rho p1 g_mu] P1 P2 V^{rho' nu' mu}(g1, g2, -q),  dressed line: bubble trace
     Tr[g_al k1 g_be (k1 + k)]  with k the dressed momentum, between two Feynman propagators.
     factors: open i^3, ggg 1, bubble vertices i^2 and props i^2, loop -1, gluons (-i)^3, measure i^2;
     colour T^c T^b f^{bca} T_F = -(i/2) C_A T_F = -3i/4
The native graph's own loop momenta are mapped to (l, r, k1) from its edge list (stated per graph).
"""
import json
import sys

import numpy as np

from common import load_one, routes_by_name
import graphs
from route2 import Cl


def poly_eval(poly, sp, D):
    tot = 0.0
    for m, v in poly.items():
        t = float(v) * D ** m[7]
        for i in range(7):
            if m[i]:
                t *= sp[i] ** m[i]
        tot += t
    return tot


def native_sps(cl, k1, k2, p1, p2):
    d = cl.dot
    return [d(k1, k1), d(k2, k2), d(k1, k2), d(k1, p1), d(k1, p2), d(k2, p1), d(k2, p2)]


def hand_triangle(cl, l, r, p1, p2, orient):
    eta = cl.eta
    q = p1 + p2
    g1, g2 = p1 - l, l + p2
    S = cl.sl
    d = cl.d
    # open: O[nu, rho, mu] = Tr[p2 g^nu l g^rho p1 g_mu]
    O = np.einsum("nrm->nrm", cl.trace_table(l, p1, p2))
    # closed with lower rho', nu', upper mu: build with upper and lower via eta
    C = np.zeros((d, d, d), dtype=complex)
    for rho in range(d):
        for m in range(d):
            for nu in range(d):
                gr = eta[rho, rho] * cl.g[rho]
                gn = eta[nu, nu] * cl.g[nu]
                if orient == "A":
                    M = gr @ S(r) @ cl.g[m] @ S(r + q) @ gn @ S(r + g1)
                else:
                    # reversed flow: X1 -> X3 -> X2 -> X1 ; momentum along flow on X1->X3 is -(r) ... take
                    # reversed-loop momenta -(r+g1), -(r+q), -r  (same routing, reversed fermion arrows)
                    # reversed flow X1 -> X3 -> X2 -> X1, momentum r on X2 -> X1:
                    M = gr @ S(r) @ gn @ S(r + g1 - q) @ cl.g[m] @ S(r + g1)
                C[rho, m, nu] = cl.tr(M)
    # O has upper nu, rho and lower mu; C has lower rho, nu and upper mu
    val = np.einsum("nrm,rmn->", O, C)
    fac = (1j) ** 3 * (1j) ** 6 * (-1j) ** 2 * (-1) * (1j) ** 2
    col = -1.0 / 6 if orient == "A" else 7.0 / 12
    return val * fac * col


def hand_dressed(cl, l, k1, p1, p2, dressed):
    eta = cl.eta
    q = p1 + p2
    g1, g2 = p1 - l, l + p2
    k = g1 if dressed == 1 else g2
    d = cl.d
    S = cl.sl
    O = cl.trace_table(l, p1, p2)  # [nu, rho, mu]
    inv = np.linalg.inv(eta)
    kk, pp, rr = g1, g2, -q
    V = (np.einsum("ab,c->abc", inv, kk - pp) + np.einsum("bc,a->abc", inv, pp - rr)
         + np.einsum("ca,b->abc", inv, rr - kk))  # upper rho', nu', mu
    # bubble: B_{al be} lower = Tr[g_al k1 g_be (k1 + k)]
    B = np.zeros((d, d), dtype=complex)
    for a in range(d):
        for b in range(d):
            B[a, b] = cl.tr(eta[a, a] * cl.g[a] @ S(k1) @ (eta[b, b] * cl.g[b]) @ S(k1 - k))
    # dressed line: g_{rho al} B^{al be} g_{be rho'}  -> with lower B and inverse metrics: B_lower raised twice
    # chain on the dressed side: index at quark vertex (lower via eta) ... B (both lower) ... V (upper)
    if dressed == 1:
        T = np.einsum("ra,nb,abm->rnm", B, eta, V)
    else:
        T = np.einsum("ra,nb,abm->rnm", eta, B, V)
    # B here plays the role of g_{rho rho'} with lower indices: B_{rho rho'} (gamma side upper rho)
    val = np.einsum("rnm,nrm->", T, O)
    fac = (1j) ** 3 * (1j) ** 2 * (1j) ** 2 * (-1) * (-1j) ** 3 * (1j) ** 2
    col = -0.75j
    return val * fac * col


def main():
    R = routes_by_name(load_one())
    rng = np.random.default_rng(7)
    out = {}
    for name in ["D032", "D034", "D037", "D039", "D096", "D097", "D104", "D105"]:
        b = graphs.build(R[name])
        info = b["info"]
        worst = 0.0
        for d in (4, 6, 8):
            cl = Cl(d)
            p1 = np.zeros(d)
            p2 = np.zeros(d)
            p1[0], p1[3] = 0.5, 0.5
            p2[0], p2[3] = 0.5, -0.5
            for _ in range(3):
                k1, k2 = rng.normal(size=d), rng.normal(size=d)
                sps = native_sps(cl, k1, k2, p1, p2)
                mine = poly_eval(b["num"], sps, d) * (1j) ** b["i_pow"] * b["real"] * complex(b["colour"])
                # native-to-hand momentum maps (read off the edge lists, see module docstring)
                if name in ("D096", "D104"):     # l = k2 + p1 ; r = k1 + k2 (edge 4->2)
                    hand = hand_triangle(cl, k2 + p1, k1 + k2, p1, p2, "A")
                elif name in ("D097", "D105"):   # l = k2 + p1 ; reversed loop, edge 8 (2->4) = k1 - k2 = -(r+g1)
                    # edge 7 (X2 -> X1) carries k1 = r
                    hand = hand_triangle(cl, k2 + p1, k1, p1, p2, "B")
                elif name in ("D032", "D037"):   # q side dressed; quark 5->4 momentum k2+p1 = l ; bubble k1, k1+k2
                    hand = hand_dressed(cl, k2 + p1, k1, p1, p2, 1)
                else:                            # D034, D039: qbar side dressed; quark 4->5 momentum k2 = l
                    hand = hand_dressed(cl, k2, k1, p1, p2, 2)
                rel = abs(mine - hand) / max(abs(hand), 1e-300)
                worst = max(worst, rel)
        out[name] = worst
        print(name, "max rel |graph route - hand| =", "%.2e" % worst, flush=True)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
