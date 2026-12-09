"""Factorized two-loop graph evaluation: f_G(ep) = sum_{h, colour} B_h^* M_G,h  (Laurent series).

Normalization identical to checks/gg-nl-bubble-le4-20261208-m3v9: g_s = |g_Htt| = 1, i M = sum of
diagrams, each loop (i/16pi^2) mu^{2ep} d^Dk/(i pi^{D/2}) ('raw'), Feynman gauge, +i0, HV external
helicities (16), explicit SU(3) colour sums, no averaging, GeV^-2.

Every loop block is reduced to Feynman-parameter polynomials (exact numerator algebra) times the
common kernels of its propagator family.  In the optional eikonal control a massive block with two on-shell neighbours of a massless
line (soft box) is split into an IR-finite remainder, N(k) - N(k_s) prod_j D_j(k)/D_j(k_s), on the
same kernels plus the eikonal term N(k_s)/prod_j D_j(k_s) * C_soft(ep), with C_soft exact.
"""
import itertools
import math
import time
from collections import defaultdict

import mpmath as mp
import numpy as np

import kin
import oneloop as ol
import sectors
from hv import Term, reduce_terms, mdot

PI16 = 16 * math.pi**2
DEG = 3


def family_key(fam, ndig=6):
    """Canonical key (masses and invariants up to permutation) and the permutation to reach it."""
    inv = fam.invariants()
    n = fam.n
    scale = max([abs(x) for row in inv for x in row] + fam.m2 + [1.0])
    best = None
    for perm in itertools.permutations(range(n)):
        key = (tuple(round(fam.m2[i] / scale, ndig) for i in perm),
               tuple(round(inv[perm[i]][perm[j]] / scale, ndig) for i in range(n) for j in range(n)))
        if best is None or key < best[0]:
            best = (key, perm)
    return best


class KernelCache:
    """Common scalar kernels per canonical propagator family (shared by every graph)."""

    def __init__(self, N=34, lam=8.0, kmax=4, Nface=64, box_u_max=3.0):
        self.N, self.lam, self.kmax, self.Nface = N, lam, kmax, Nface
        self.box_u_max = box_u_max
        self.fams = {}
        self.timing = defaultdict(float)
        self.cpu = defaultdict(float)
        self.meta = {}

    def get(self, fam, a):
        key, perm = family_key(fam)
        if key not in self.fams:
            cf = ol.Family([fam.r[i] for i in perm], [fam.m2[i] for i in perm])
            self.fams[key] = sectors.FamilyKernels(cf.A, DEG, self.kmax, N=self.N, lam=self.lam,
                                                   Nface=self.Nface, box_u_max=self.box_u_max)
        FK = self.fams[key]
        t0, c0 = time.perf_counter(), time.process_time()
        ser = FK.get(a)
        self.timing[str(key)] += time.perf_counter() - t0
        self.cpu[str(key)] += time.process_time() - c0
        self.meta[str(key)] = {"n": FK.n, "faces": FK.meta.get("faces"), "max_rel_imQ": max(FK.meta.get("max_rel_imQ", [-1]))}
        return ser, perm, key


def permute_monomials(W, n, perm):
    """W[..., alpha] in the graph's parameter order -> canonical order (x_canon[i] = x_graph[perm[i]])."""
    mons = ol.monomials(n, DEG)
    index = {a: i for i, a in enumerate(mons)}
    out = np.zeros_like(W)
    for i, a in enumerate(mons):
        # graph exponent a[g] on x_graph[g]; canonical exponent on x_canon[i] = a[perm[i]]
        ca = tuple(a[perm[i]] for i in range(n))
        out[..., index[ca]] = W[..., i]
    return out


# ------------------------------------------------------------------ block numerators
def block_polys(terms, dens, mode, lv_present):
    """Fit N_0 and N_2 on the lattice of the loop family.  Returns fam, const, {(j,p): coeffs}."""
    loop = [(a, v, m2) for (a, v, m2) in dens if a]
    tree = [(a, v, m2) for (a, v, m2) in dens if not a]
    const = 1.0 + 0j
    for (_, v, m2) in tree:
        const /= (mdot(v, v) - m2)
    if not lv_present:
        red = reduce_terms(terms, np.zeros(4), mode)
        return None, const, {(0, p): np.asarray(v)[None] for p, v in red[0].items()}
    r = [a * np.asarray(v) for (a, v, m2) in loop]
    m2s = [m2 for (_, _, m2) in loop]
    fam = ol.Family(r, m2s)
    pts, _ = ol.lattice(fam.n, DEG)
    vals = defaultdict(list)
    keys = set()
    reds = []
    for x in pts:
        P = -sum(xi * ri for xi, ri in zip(x, r))
        red = reduce_terms(terms, P.astype(complex), mode)
        reds.append(red)
        for j in (0, 2):
            keys |= {(j, p) for p in red[j]}
    shape = None
    for red in reds:
        for j in (0, 2):
            for p, v in red[j].items():
                shape = np.shape(v)
    out = {}
    for (j, p) in sorted(keys):
        arr = np.array([np.asarray(red[j].get(p, np.zeros(shape, dtype=complex)), dtype=complex) for red in reds])
        out[(j, p)] = ol.fit(arr, fam.n, DEG)
    return fam, const, out


def prefactor(n, j):
    if j == 0:
        return ol.ser_gamma(n - 2) * ((-1) ** n), 2 - n
    return ol.ser_gamma(n - 3) * ((-1) ** (n - 1) * 0.5), 3 - n


def numeric_block_series(fam, polys, kc, kmax=None):
    """sum_{j,p} pref_j n^p sum_alpha W_alpha Kser_alpha(a_j - ep)  ->  Ser (array-valued)."""
    n = fam.n
    total = None
    key = None
    for (j, p), W in polys.items():
        pref, a = prefactor(n, j)
        Ks, perm, key = kc.get(fam, a)
        Wc = permute_monomials(np.moveaxis(W, 0, -1), n, perm)  # (..., alpha)
        c = np.tensordot(Ks.c, Wc, axes=([1], [Wc.ndim - 1]))  # (NORD, ...)
        term = pref * ol.ser_npow(p) * ol.Ser(c)
        total = term if total is None else total + term
    return total, key


def massless_block_series(fam, polys, rho=0.3, M=64, dps=30):
    inv = fam.invariants()
    n = fam.n
    assert all(m == 0 for m in fam.m2)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if abs(inv[i][j]) > 1e-9 * max(1, max(abs(x) for row in inv for x in row))]
    assert len(pairs) == 1, f"massless family with {len(pairs)} invariants"
    ab = pairs[0]
    sinv = inv[ab[0]][ab[1]]
    mons = ol.monomials(n, DEG)
    mp.mp.dps = dps
    eps = [rho * mp.expj(2 * mp.pi * q / M) for q in range(M)]
    vals = []
    for e in eps:
        acc = 0
        for (j, p), W in polys.items():
            pref = (-1) ** n * mp.gamma(n - 2 + e) if j == 0 else (-1) ** (n - 1) * mp.gamma(n - 3 + e) / 2
            a = 2 - n if j == 0 else 3 - n
            kv = np.array([complex(ol.exact_massless_kernel(al, a, ab, sinv, e)) for al in mons])
            acc = acc + complex(pref * (-2 * e) ** p) * np.tensordot(kv, W, axes=([0], [0]))
        vals.append(acc)
    vals = np.array(vals)
    c = np.zeros((ol.NORD,) + vals.shape[1:], dtype=complex)
    for k in range(ol.LO, ol.HI + 1):
        ph = np.array([complex(mp.expj(-2 * mp.pi * q * k / M)) for q in range(M)])
        c[k - ol.LO] = np.tensordot(ph, vals, axes=([0], [0])) / M / rho**k
    return ol.Ser(c)


# ------------------------------------------------------------------ soft detection and subtraction
def soft_split(graph, blk, terms, dens):
    """If a massless loop line has two massive neighbours on shell at its soft point, return
    (frozen_terms, factor_list, eik_info); else None."""
    loop = [(a, np.asarray(v), m2) for (a, v, m2) in dens if a]
    for gi, (a, v, m2) in enumerate(loop):
        if m2 != 0:
            continue
        ks = -v / a  # gluon momentum a k + v = 0
        vals = [mdot(a2 * ks + v2, a2 * ks + v2) - mm for (a2, v2, mm) in loop]
        scale = max([1.0] + [abs(mm) for (_, _, mm) in loop])
        onshell = [i for i, x in enumerate(vals) if i != gi and abs(x) < 1e-6 * scale]
        if len(onshell) >= 2:
            others = [i for i in range(len(loop)) if i != gi and i not in onshell]
            frozen = []
            for t in terms:
                st = [(el[0], (0, el[1][0] * ks + el[1][1])) + tuple(el[2:]) if el[0] in ("S", "P") else el for el in t.string]
                sc = []
                for x in t.scalars:
                    if x[0] == "VV":
                        sc.append(("VV", (0, x[1][0] * ks + x[1][1]), (0, x[2][0] * ks + x[2][1])))
                    elif x[0] == "VI":
                        sc.append(("VI", (0, x[1][0] * ks + x[1][1]), x[2]))
                    else:
                        sc.append(x)
                frozen.append(Term(t.coef, st, sc))
            norm = 1.0 + 0j
            sub = []
            for i in others:
                a2, v2, mm = loop[i]
                norm *= vals[i]
                sub.append(("VVm", (a2, v2), mm))
            sub_terms = [Term(-t.coef / norm, t.string, t.scalars + sub) for t in frozen]
            r1 = [a2 * v2 for (a2, v2, mm) in [loop[i] for i in onshell]]
            rg = a * v
            m2t = loop[onshell[0]][2]
            assert abs(loop[onshell[1]][2] - m2t) < 1e-9
            d = r1[0] - r1[1]
            s12 = float(np.real(mdot(d, d)))
            return {"frozen": frozen, "norm": norm, "sub_terms": sub_terms, "m2": m2t, "s12": s12,
                    "gluon": gi, "onshell": onshell, "others": others}
    return None


def soft_series(info, kmax=5):
    """C_soft(ep) = int d^Dk/(i pi^{D/2}) 1/(D_g D_1 D_2) = Gamma(1+ep)/(2 ep) int_0^1 (A - i0)^{-1-ep}."""
    L = ol.soft_triangle_logs(info["m2"], info["s12"], kmax)
    inner = ol.Ser.from_coeffs({k: (-1) ** k / math.factorial(k) * L[k] for k in range(kmax + 1)})
    return ol.ser_gamma(1) * ol.Ser.from_coeffs({-1: 0.5}) * inner


# ------------------------------------------------------------------ graph evaluation
class Evaluator:
    def __init__(self, pt, mu2, kc=None, basis="helicity", kmax=4, eikonal=False):
        self.eikonal = eikonal
        self.pt = pt
        self.mu2 = mu2
        self.kc = kc or KernelCache(kmax=kmax)
        self.basis = basis
        self.kmax = kmax
        self.hel = []
        for h in kin.HELICITIES:
            st = kin.states(pt, h, basis)
            B = kin.born_colour_vector(kin.born_terms(pt, st))
            self.hel.append({"h": h, "st": st, "B": B})
        self.born_sum = sum(kin.cdot(x["B"], x["B"]).real for x in self.hel)
        self.timing = defaultdict(float)

    def loop_measure(self):
        return ol.ser_exp(math.log(self.mu2)) * (1j / PI16)

    def block_series(self, g, blk, pol):
        """Returns (Ser with array (4,)*nopen + valshape, info)."""
        nop = len(blk["opens"])
        lv = blk["loopvar"]
        results = {}
        info = {"mode": blk["mode"], "loop": lv is not None}
        t0 = time.perf_counter()
        combos = list(itertools.product(range(4), repeat=nop))
        polys_all, fam, const, soft = {}, None, None, None
        for combo in combos:
            ov = {}
            for (c, v), nu in zip(blk["opens"], combo):
                u = np.zeros(4, dtype=complex)
                u[nu] = 1
                ov[(c, v)] = u
            terms, dens = g.block_terms(blk, pol, ov)
            sp_ = soft_split(g, blk, terms, dens) if (self.eikonal and lv is not None and blk["mode"] == "string") else None
            if sp_ is not None:
                terms = terms + sp_["sub_terms"]
            fam, const, polys = block_polys(terms, dens, blk["mode"], lv is not None)
            polys_all[combo] = polys
            if sp_ is not None:
                # eikonal numerator N(k_s)/prod D_j(k_s) and the tree constants of the block
                red = reduce_terms(sp_["frozen"], np.zeros(4, dtype=complex), blk["mode"])
                assert not red[2]
                sp_["N0"] = {p: v for p, v in red[0].items()}
                soft = soft or {}
                soft[combo] = sp_
        self.timing["numerators"] += time.perf_counter() - t0
        # stack combos
        keys = set()
        for p in polys_all.values():
            keys |= set(p)
        shape0 = None
        for p in polys_all.values():
            for v in p.values():
                shape0 = v.shape
        stacked = {}
        for k in keys:
            arr = np.zeros(shape0[:1] + (4,) * nop + shape0[1:], dtype=complex)
            for combo, p in polys_all.items():
                if k in p:
                    arr[(slice(None),) + combo] = p[k]
            stacked[k] = arr
        t0 = time.perf_counter()
        if lv is None:
            ser = None
            for (j, p), W in stacked.items():
                term = ol.ser_npow(p) * ol.Ser.const(W[0])
                ser = term if ser is None else ser + term
            ser = ser * const
            info["family"] = None
        elif all(m == 0 for m in fam.m2):
            ser = massless_block_series(fam, stacked) * const * self.loop_measure()
            info["family"] = "massless:" + str(family_key(fam)[0])
        else:
            ser, ck = numeric_block_series(fam, stacked, self.kc, self.kmax)
            ser = ser * const
            info["family"] = ck
            if soft:
                cs = soft_series(next(iter(soft.values())))
                eik = np.zeros((4,) * nop + shape0[1:], dtype=complex)
                eser = None
                for (p) in {p for s in soft.values() for p in s["N0"]}:
                    arr = np.zeros((4,) * nop + shape0[1:], dtype=complex)
                    for combo, s in soft.items():
                        if p in s["N0"]:
                            arr[combo] = s["N0"][p] / s["norm"]
                    t = ol.ser_npow(p) * ol.Ser.const(arr)
                    eser = t if eser is None else eser + t
                ser = ser + eser * cs * const
                info["soft"] = {"m2": next(iter(soft.values()))["m2"], "s12": next(iter(soft.values()))["s12"]}
            ser = ser * self.loop_measure()
        self.timing["kernels_and_series"] += time.perf_counter() - t0
        info["fam"] = fam
        return ser, info

    def graph(self, g, return_helicity=False):
        """f_G(ep) = weight * sum_h cdot(B_h, C) * (-i) * (amplitude of helicity h)."""
        C = g.colour()
        ch = [kin.cdot(x["B"], C) for x in self.hel]
        # polarizations: (h1, h2) combos
        top = [b for b in g.blocks if b["mode"] == "string"]
        assert len(top) == 1
        others = [b for b in g.blocks if b["mode"] != "string"]
        # cut edges: propagator -i/k^2, sum_nu g^{nu nu} A_nu B_nu
        cuts = {}
        for c in g.cut:
            E = g.E[c]
            k = sum(ci * p for ci, p in zip(E["coeff"][2:], g.mom[:4]))
            cuts[c] = -1j / mdot(k, k)
        top_ser, top_info = self.block_series(g, top[0], {})
        infos = {"top": top_info}
        cache = {}
        total = ol.Ser.const(0.0)
        per_h = []
        for ih, x in enumerate(self.hel):
            h1, h2 = x["h"][0], x["h"][1]
            pol = {"g1": x["st"]["e1"], "g2": x["st"]["e2"]}
            if (h1, h2) not in cache:
                cache[(h1, h2)] = [self.block_series(g, b, pol) for b in others]
            oser = cache[(h1, h2)]
            ub, v = x["st"]["ubar"], x["st"]["v"]
            J = ol.Ser(np.einsum("i,k...ij,j->k...", ub, top_ser.c, v))
            # contract the network
            tensors = [(top[0]["opens"], J)] + [(b["opens"], s) for b, (s, _) in zip(others, oser)]
            amp = contract_network(tensors, cuts)
            per_h.append(amp)
            total = total + amp * (ch[ih] * g.weight * (-1j))
        for b, (s, inf) in zip(others, cache[next(iter(cache))]):
            infos.setdefault("others", []).append({"mode": b["mode"], "family": inf.get("family")})
        if return_helicity:
            return total, infos, per_h, ch
        return total, infos


def contract_network(tensors, cuts):
    """tensors: list of (opens [(edge, vertex)], Ser with array axes per open)."""
    letters = iter("abcdefghijklmnopqrstuvwxyz")
    lab = {}
    subs = []
    for opens, _ in tensors:
        s = ""
        for (c, v) in opens:
            if c not in lab:
                lab[c] = next(letters)
            s += lab[c]
        subs.append(s)
    gdiag = np.array([1, -1, -1, -1], dtype=complex)
    # do the contraction order by order with one einsum including metric factors
    sers = [s for _, s in tensors]
    expr_in = list(subs)
    metric_ops = []
    for c, l in lab.items():
        expr_in.append(l)
        metric_ops.append(gdiag * cuts[c])
    expr = ",".join(expr_in) + "->"
    res = np.zeros(ol.NORD, dtype=complex)
    # nonzero orders
    nz = [[i for i in range(ol.NORD) if np.any(s.c[i] != 0)] for s in sers]
    for combo in itertools.product(*nz):
        k = sum(i + ol.LO for i in combo)
        if not (ol.LO <= k <= ol.HI):
            continue
        ops = [s.c[i] for s, i in zip(sers, combo)] + metric_ops
        res[k - ol.LO] += np.einsum(expr, *ops)
    return ol.Ser(res)
