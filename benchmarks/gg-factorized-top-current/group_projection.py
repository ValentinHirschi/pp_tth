"""Born-projected graph weights for common one-loop kernels, from the independent contraction order in the production campaign."""
from collections import defaultdict

import numpy as np

import engine
import kin
import oneloop as ol


class GroupEvaluator(engine.Evaluator):
    """Adds the decomposition f_G = sum_{(j,p,alpha)} pref_j n^p K_alpha (x) Omega_G."""

    def omega(self, g):
        C = g.colour()
        ch = [kin.cdot(x["B"], C) for x in self.hel]
        top = [b for b in g.blocks if b["mode"] == "string"][0]
        others = [b for b in g.blocks if b["mode"] != "string"]
        cuts = {}
        for c in g.cut:
            E = g.E[c]
            k = sum(ci * p for ci, p in zip(E["coeff"][2:], g.mom[:4]))
            cuts[c] = -1j / engine.mdot(k, k)
        # top numerator polynomials (no kernels)
        nop = len(top["opens"])
        assert nop == 1
        polys_all = {}
        for nu in range(4):
            u = np.zeros(4, dtype=complex)
            u[nu] = 1
            terms, dens = g.block_terms(top, {}, {top["opens"][0]: u})
            fam, const, polys = engine.block_polys(terms, dens, "string", True)
            polys_all[nu] = (polys, const)
        key, perm = engine.family_key(fam)
        cache = {}
        omega = defaultdict(lambda: None)
        for ih, x in enumerate(self.hel):
            h1, h2 = x["h"][0], x["h"][1]
            pol = {"g1": x["st"]["e1"], "g2": x["st"]["e2"]}
            if (h1, h2) not in cache:
                cache[(h1, h2)] = [self.block_series(g, b, pol) for b in others]
            oser = cache[(h1, h2)]
            # light-side vector V_nu(ep): contract everything but the top block's open index
            ub, v = x["st"]["ubar"], x["st"]["v"]
            for nu in range(4):
                polys, const = polys_all[nu]
                unit = np.zeros(4, dtype=complex)
                unit[nu] = 1
                tensors = [(top["opens"], ol.Ser.const(unit))] + [(b["opens"], s) for b, (s, _) in zip(others, oser)]
                Vnu = engine.contract_network(tensors, cuts)  # = sum_mu g^{mu mu} unit_mu V_mu = g^{nu nu} V_nu
                for (j, p), W in polys.items():
                    # W: (nmon, 4, 4) for this nu; sandwich
                    sw = np.einsum("i,mij,j->m", ub, W, v) * const
                    sw = engine.permute_monomials(sw, fam.n, perm)
                    contrib = Vnu * ol.Ser.const(sw) * (ch[ih] * g.weight * (-1j)) * self.loop_measure()
                    omega[(j, p)] = contrib if omega[(j, p)] is None else omega[(j, p)] + contrib
        return key, fam, dict(omega)

    def contract_omega(self, fam, omega):
        total = None
        n = fam.n
        for (j, p), Om in omega.items():
            pref, a = engine.prefactor(n, j)
            Ks, perm, key = self.kc.get(fam, a)
            # Ks over canonical monomials; Om canonical too
            c = np.zeros(ol.NORD, dtype=complex)
            for i in range(ol.NORD):
                for k in range(ol.NORD):
                    kk = i + k + ol.LO
                    if 0 <= kk < ol.NORD:
                        c[kk] += np.dot(Ks.c[i], Om.c[k])
            term = pref * ol.ser_npow(p) * ol.Ser(c)
            total = term if total is None else total + term
        return total
