"""Extension of the public gg-factorized-top-current engine for factorised pure-gauge graphs.

Adds (i) the four-gluon vertex, Peskin convention with g_s = 1 and all legs (a mu)(b nu)(c rho)(d sigma):
    -i [ f^{abe}f^{cde}(g^{mu rho}g^{nu sigma} - g^{mu sigma}g^{nu rho})
       + f^{ace}f^{bde}(g^{mu nu}g^{rho sigma} - g^{mu sigma}g^{nu rho})
       + f^{ade}f^{bce}(g^{mu nu}g^{rho sigma} - g^{mu rho}g^{nu sigma}) ],
colour and Lorentz coupled, so a graph with n such vertices is the sum over 3^n channel assignments;
(ii) an analytically integrated massless bubble ('absorbed'), used when the two loops share a vertex:
its numerator must be at most linear in its loop momentum k; with D_i = (k + r_i)^2,
    int k^mu / (D1 D2) = -(r1 + r2)^mu / 2 * B0((r1 - r2)^2),
so k is replaced by -(r1 + r2)/2 in the numerator, its propagators keep their Lorentz/colour factors
but no denominator, and the graph is multiplied by the loop measure times
    B0(s) = Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) (-s - i0)^(-eps).
Everything else (HV algebra, numerators, kernels, states, Born, colour of the other vertices) is the
unmodified public code of benchmarks/gg-factorized-top-current (origin/main 51ca579; unchanged since).

Release copy (GG-NL0-PGFACT95 first stage, 53 graphs). Changes from the producer's file
(sha256 d826a5a1663d98d3f681b443a6c791ca8e7653cb6c2202b948381fd11d4d6f2d): the public engine is imported by a
path relative to this file (benchmarks/gg-factorized-top-current) instead of a private archived copy, and
evaluate() refuses graphs with a closed fermion loop. Those graphs need the massive equal-mass (m, m) two-point
kernel, which is KNOWN DEFECTIVE in this code path: on the public closed-top graphs D1815/D1826 it is off by
3.8e-9 (500 GeV) and 4.7e-9 (1 TeV) relative to the largest order (producer check 5c, cause located by the
independent review). None of the released graphs has a closed fermion loop.
"""
import itertools
import math
import sys
from collections import defaultdict
from pathlib import Path

import mpmath as mp
import numpy as np

PUB = Path(__file__).resolve().parents[2] / "gg-factorized-top-current"
sys.path.insert(0, str(PUB))

import engine  # noqa: E402
import kin  # noqa: E402
import oneloop as ol  # noqa: E402
import routes  # noqa: E402
from hv import Term  # noqa: E402
from inventory import LIGHT  # noqa: E402

GHOST = routes.GHOST
CHANNEL_PAIRS = {0: (((0, 2), (1, 3)), ((0, 3), (1, 2))),
                 1: (((0, 1), (2, 3)), ((0, 3), (1, 2))),
                 2: (((0, 1), (2, 3)), ((0, 2), (1, 3)))}
CHANNEL_COLOUR = {0: ((0, 1), (2, 3)), 1: ((0, 2), (1, 3)), 2: ((0, 3), (1, 2))}


def massless_B0(s, dps=40):
    """Laurent series of int d^Dk/(i pi^{D/2}) 1/((k+r1)^2 (k+r2)^2), s = (r1-r2)^2, +i0."""
    with mp.workdps(dps):
        def reg(e):
            # eps * B0 is regular at eps = 0
            ph = mp.power(s, -e) * mp.expj(mp.pi * e) if s > 0 else mp.power(-s, -e)
            return mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e) * ph
        c = mp.taylor(reg, 0, ol.HI + 1)
    return ol.Ser.from_coeffs({k - 1: complex(c[k]) for k in range(len(c))})


class PGGraph(routes.Graph):
    def __init__(self, route, momenta, mt, channels=None, absorb=None, v4_sign=1):
        self.channels = dict(channels or {})
        self.absorb = set(absorb or ())
        self.v4_sign = v4_sign  # -1 only in a negative control
        E = {e["edge"]: e for e in route["edges"]}
        self.Ksub, self.absorb_lv, self.absorb_s = None, None, None
        if self.absorb:
            es = [E[e] for e in sorted(self.absorb)]
            assert len(es) == 2 and all(e["pdg"] in (21, GHOST) for e in es)
            lvs = {i for e in es for i in (0, 1) if e["coeff"][i]}
            assert len(lvs) == 1
            lb = lvs.pop()
            self.absorb_lv = lb
            rs = []
            for e in es:
                v = sum(ci * p for ci, p in zip(e["coeff"][2:], momenta[:4]))
                rs.append(e["coeff"][lb] * np.asarray(v, dtype=float))
            self.Ksub = -(rs[0] + rs[1]) / 2
            d = rs[0] - rs[1]
            self.absorb_s = float(d[0] ** 2 - d[1] ** 2 - d[2] ** 2 - d[3] ** 2)
        super().__init__(route, momenta, mt)
        # a closed top loop (no external top in the block) is a Dirac trace (public code classes it 'scalar')
        for b in self.blocks:
            if b["mode"] == "scalar" and any(abs(self.E[e]["pdg"]) == 6 for e in b["edges"]):
                b["mode"] = "trace"
        # numerator of the absorbed bubble must be at most linear in its loop momentum
        if self.absorb:
            verts = {E[e][x] for e in self.absorb for x in ("source", "target")}
            other = {E[e][x] for e in E if e not in self.absorb and (E[e]["coeff"][0] or E[e]["coeff"][1]) for x in ("source", "target")}
            linear = [v for v in verts if self.vk[v] in ("ggg", "ghost") and v not in other]
            assert len(linear) <= 1, (self.name, "absorbed bubble numerator rank > 1")
        gv = [v for v, k in self.vk.items() if k == "gggg"]
        assert set(self.channels) == set(gv), (self.name, gv, self.channels)

    # ------------------------------------------------------------ momenta of absorbed edges
    def loopvar(self, e):
        if e in self.absorb:
            return None
        return super().loopvar(e)

    def ve(self, e, sign=1, lv=None):
        if e in self.absorb:
            c = self.E[e]["coeff"]
            v = sum(ci * p for ci, p in zip(c[2:], self.mom[:4]))
            tot = c[self.absorb_lv] * self.Ksub + v
            return (0, sign * np.asarray(tot, dtype=complex))
        return super().ve(e, sign, lv)

    def _den(self, e, m, lv, dens, scal=None):
        if e in self.absorb:
            return
        return super()._den(e, m, lv, dens, scal)

    def _is_gluon_leg(self, x):
        return (isinstance(x, tuple) and x[1] in ("g1", "g2")) or (not isinstance(x, tuple) and self.E[x]["pdg"] == 21)

    # ------------------------------------------------------------ block terms (public code + gggg)
    def block_terms(self, blk, pol, open_vectors):
        lv = blk["loopvar"]
        verts = set(blk["vertices"])
        const = 1.0 + 0j
        string, scalars, sums, dens = [], [], [], []

        def glab(item, v):
            if isinstance(item, tuple) and item[0] == "ext":
                return f"ext_{item[1]}"
            return self.lab(item, v)

        for (name, vec) in pol.items():
            if self.ext[name] in verts:
                scalars.append(("VI", (0, np.asarray(vec, dtype=complex)), f"ext_{name}"))
        for (c, v) in blk["opens"]:
            scalars.append(("VI", (0, np.asarray(open_vectors[(c, v)], dtype=complex)), self.lab(c, v)))
        for e in blk["edges"]:
            E = self.E[e]
            pdg = E["pdg"]
            if pdg == 21:
                const *= -1j
                scalars.append(("II", self.lab(e, E["source"]), self.lab(e, E["target"])))
                self._den(e, 0.0, lv, dens)
            elif pdg == GHOST:
                const *= 1j
                self._den(e, 0.0, lv, dens)
            elif abs(pdg) == 6 or abs(pdg) in LIGHT:
                pass
            else:
                raise ValueError(pdg)
        for v in verts:
            k = self.vk[v]
            if k == "ggg":
                legs = [x for x in self.inc[v] if self._is_gluon_leg(x)]
                assert len(legs) == 3, (self.name, v, legs)
                labs = [glab(x, v) for x in legs]
                moms = [self._in_mom(x, v, lv) for x in legs]
                alts = []
                for (i, j, kk) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                    diff = (moms[i][0] - moms[j][0], moms[i][1] - moms[j][1])
                    alts.append((1.0, [], [("II", labs[i], labs[j]), ("VI", diff, labs[kk])]))
                sums.append(alts)
            elif k == "gggg":
                legs = [x for x in self.inc[v] if self._is_gluon_leg(x)]
                assert len(legs) == 4, (self.name, v, legs)
                labs = [glab(x, v) for x in legs]
                (p1, p2), (p3, p4) = CHANNEL_PAIRS[self.channels[v]]
                sums.append([(-1j * self.v4_sign, [], [("II", labs[p1[0]], labs[p1[1]]), ("II", labs[p2[0]], labs[p2[1]])]),
                             (+1j * self.v4_sign, [], [("II", labs[p3[0]], labs[p3[1]]), ("II", labs[p4[0]], labs[p4[1]])])])
            elif k == "ghost":
                gh = [x for x in self.inc[v] if not isinstance(x, tuple) and self.E[x]["pdg"] == GHOST]
                gl = [x for x in self.inc[v] if self._is_gluon_leg(x)]
                assert len(gh) == 2 and len(gl) == 1
                out = [x for x in gh if self.E[x]["source"] == v]
                assert len(out) == 1
                p_out = self.ve(out[0], +1, lv)
                const *= -1
                scalars.append(("VI", p_out, glab(gl[0], v)))
            elif k in ("ttg", "qqg", "ttH"):
                pass
            else:
                raise NotImplementedError(k)
        if blk["mode"] in ("string", "trace"):
            fstring, fconst = self._fermion_string(blk, lv, dens)
            const *= fconst
            string = fstring
        terms = [Term(const, list(string), list(scalars))]
        for alts in sums:
            new = []
            for t in terms:
                for (c, sp, sc) in alts:
                    new.append(Term(t.coef * c, t.string + sp, t.scalars + sc))
            terms = new
        return terms, dens

    # ------------------------------------------------------------ colour (public code + gggg)
    def colour(self, block=None):
        letters = iter("cdefghklmnopqrsuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
        L = {}
        for e in self.route["edges"]:
            L[e["edge"]] = next(letters)
        L[("ext", "g1")], L[("ext", "g2")], L[("ext", "t")], L[("ext", "tbar")] = "a", "b", "i", "j"
        ops, subs = [], []
        verts = set(block["vertices"]) if block is not None else None
        F = kin.FABC.astype(complex)
        for v, k in self.vk.items():
            if verts is not None and v not in verts:
                continue
            items = self.inc[v]
            if k in ("ttg", "qqg", "ttH"):
                fer = [x for x in items if (isinstance(x, tuple) and x[1] in ("t", "tbar")) or (not isinstance(x, tuple) and (abs(self.E[x]["pdg"]) == 6 or abs(self.E[x]["pdg"]) in LIGHT))]
                assert len(fer) == 2
                out_ = in_ = None
                for x in fer:
                    if isinstance(x, tuple):
                        if x[1] == "t":
                            out_ = x
                        else:
                            in_ = x
                    else:
                        tail, head, s = self._particle(x)
                        if tail == v:
                            out_ = x
                        else:
                            in_ = x
                if k == "ttH":
                    ops.append(np.eye(3, dtype=complex))
                    subs.append(L[out_] + L[in_])
                else:
                    g = [x for x in items if x not in fer and not (isinstance(x, tuple) and x[1] == "H")]
                    assert len(g) == 1
                    ops.append(kin.TG)
                    subs.append(L[g[0]] + L[out_] + L[in_])
            elif k == "ggg":
                legs = [x for x in items if self._is_gluon_leg(x)]
                ops.append(F)
                subs.append("".join(L[x] for x in legs))
            elif k == "gggg":
                legs = [x for x in items if self._is_gluon_leg(x)]
                aux = next(letters)
                (i1, i2), (i3, i4) = CHANNEL_COLOUR[self.channels[v]]
                ops += [F, F]
                subs += [L[legs[i1]] + L[legs[i2]] + aux, L[legs[i3]] + L[legs[i4]] + aux]
            elif k == "ghost":
                gh = [x for x in items if not isinstance(x, tuple) and self.E[x]["pdg"] == GHOST]
                gl = [x for x in items if x not in gh]
                out = [x for x in gh if self.E[x]["source"] == v][0]
                inn = [x for x in gh if self.E[x]["target"] == v][0]
                ops.append(F)
                subs.append(L[out] + L[gl[0]] + L[inn])
            else:
                raise NotImplementedError(k)
        if block is None:
            expr = ",".join(subs) + "->abij"
        else:
            outs = "".join(L[c] for (c, v) in block["opens"]) + "".join(x for x, n in (("a", "g1"), ("b", "g2"), ("i", "t"), ("j", "tbar")) if n in block["exts"])
            expr = ",".join(subs) + "->" + outs
        return np.einsum(expr, *ops, optimize=True)


class PGEvaluator(engine.Evaluator):
    """Graph value f_G = weight * sum_h cdot(B_h, C) * (-i) * amplitude_h, every block per (h1, h2)."""

    def graph(self, g, return_helicity=False):
        C = g.colour()
        ch = [kin.cdot(x["B"], C) for x in self.hel]
        top = [b for b in g.blocks if b["mode"] == "string"]
        assert len(top) == 1
        top = top[0]
        others = [b for b in g.blocks if b is not top]
        cuts = {}
        for c in g.cut:
            E = g.E[c]
            k = sum(ci * p for ci, p in zip(E["coeff"][2:], g.mom[:4]))
            cuts[c] = -1j / engine.mdot(k, k)
        top_has_g = any(n in top["exts"] for n in ("g1", "g2"))
        cache, top_cache = {}, {}
        total = ol.Ser.const(0.0)
        per_h = []
        for ih, x in enumerate(self.hel):
            h12 = (x["h"][0], x["h"][1])
            pol = {"g1": x["st"]["e1"], "g2": x["st"]["e2"]}
            tkey = h12 if top_has_g else None
            if tkey not in top_cache:
                top_cache[tkey] = self.block_series(g, top, pol if top_has_g else {})
            if h12 not in cache:
                cache[h12] = [self.block_series(g, b, pol) for b in others]
            top_ser = top_cache[tkey][0]
            ub, v = x["st"]["ubar"], x["st"]["v"]
            J = ol.Ser(np.einsum("i,k...ij,j->k...", ub, top_ser.c, v))
            tensors = [(top["opens"], J)] + [(b["opens"], s) for b, (s, _) in zip(others, cache[h12])]
            amp = engine.contract_network(tensors, cuts)
            per_h.append(amp)
            total = total + amp * (ch[ih] * g.weight * (-1j))
        if g.absorb:
            fac = massless_B0(g.absorb_s) * self.loop_measure()
            total = total * fac
            per_h = [a * fac for a in per_h]
        if return_helicity:
            return total, per_h, ch
        return total


def gggg_vertices(route):
    return sorted(int(v) for v, k in route["vertices"].items() if k == "V_37")


def evaluate(ev, route, pt, absorb=None, v4_sign=1):
    """Sum over the four-gluon colour channels of one native graph."""
    if any(not f["external"] for f in route["fermions"]):
        raise NotImplementedError(route["name"] + ": closed fermion loop; the (m, m) two-point kernel of this path is "
                                  "known defective at the 4e-9 level (see the module docstring) and is retired here")
    gv = gggg_vertices(route)
    total = None
    for assign in itertools.product(range(3), repeat=len(gv)):
        g = PGGraph(route, pt["momenta"], pt["mt"], channels=dict(zip(gv, assign)), absorb=absorb,
                    v4_sign=v4_sign)
        f = ev.graph(g)
        total = f if total is None else total + f
    return total


def projections(ser):
    exp = ser * ol.ser_exp(2 * float(mp.euler))
    return {"complex_raw": [[float(ser.coef(k).real), float(ser.coef(k).imag)] for k in range(-4, 2)],
            "raw_2Re": [float(2 * ser.coef(k).real) for k in range(-4, 2)],
            "raw_2Im": [float(2 * ser.coef(k).imag) for k in range(-4, 2)],
            "exp_2Re": [float(2 * exp.coef(k).real) for k in range(-4, 2)],
            "exp_2Im": [float(2 * exp.coef(k).imag) for k in range(-4, 2)],
            "complex_exp": [[float(exp.coef(k).real), float(exp.coef(k).imag)] for k in range(-4, 2)]}
