"""Cached evaluation: numerator coefficients per (graph, helicity, M) and parametric integrals per (graph, M, n, lam)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import boxes as B


class BoxEngine:
    def __init__(self, ev):
        self.ev = ev
        self.b = B.born(ev)
        self.bs = B.born_schannel(ev)
        self.bb = sum(np.sum(abs(x) ** 2) for x in self.b)
        self.qin = {'c': -ev.Q, 'a': ev.p1, 'b': ev.p2, 'H': -ev.pH}
        self.Q2 = B.mdot(ev.Q, ev.Q)
        self.graphs = [''.join(g) for g in B.box_diagrams()]
        self.ncache = {}
        # colour overlaps <B_h|col_g> per helicity (scalar since kinematic factor is colour-free)
        self.col = {}
        self.ovB = {}
        self.ovS = {}
        for g in self.graphs:
            order = tuple(x for x in g if x != 'H')
            col = B.loop_colour(order)
            self.col[g] = col
            self.ovB[g] = np.array([np.sum(np.conj(self.b[h]) * col) for h in range(16)])
            self.ovS[g] = np.array([np.sum(np.conj(self.bs[h]) * col) for h in range(16)])

    def rvec(self, g):
        qs = [self.qin[x] for x in g]
        return [-qs[0], -qs[0] - qs[1], -qs[0] - qs[1] - qs[2], np.zeros(4)]

    def numer(self, g, M):
        key = (g, M)
        if key not in self.ncache:
            r = self.rvec(g)
            lst = []
            for (e1, e2, ubar, v) in self.ev.states:
                J = np.array([ubar @ B.GAM[mu] @ v for mu in range(4)])
                Vm = {'c': B.slash(J) / self.Q2, 'a': B.slash(e1), 'b': B.slash(e2), 'H': B.ID4}
                lst.append(B.numerator_coeffs([Vm[x] for x in g], r, M))
            self.ncache[key] = lst
        return self.ncache[key]

    def graph_series(self, g, M, n, lam0, sheet=-1, F=None):
        """Per-helicity colour-stripped series (central, dM) of the kinematic factor of i*M / 1 (incl. i*LOOP)."""
        if F is None:
            F = B.param_integrals(self.rvec(g), M, self.ev.mu2, n=n, lam0=lam0, sheet=sheet)
        cen, der = [], []
        for c in self.numer(g, M):
            cs, ds = B.box_series(c, F, M)
            cen.append(np.array(cs) * 1j * B.LOOP)
            der.append(np.array(ds) * 1j * B.LOOP)
        return np.array(cen), np.array(der)   # (16, NORD)

    def project(self, g, ser, target='B'):
        ov = self.ovB[g] if target == 'B' else self.ovS[g]
        return (ov @ ser) / self.bb    # (NORD,)
