"""Open-line one-loop box g_j(p_j) + g*(q) -> t(p3) tbar(p4) of a class-D closed-Higgs route, built from the route edges.

Feynman rules (same as the producer engine / k7q2, Peskin-Schroeder with unit g_s):
  ttg vertex  i gamma^mu T^a;  top propagator i(pslash_flow + m)/(p^2 - m^2);  gluon propagator -i g_{mu nu}/k^2;
  ggg vertex  f^{abc}[g^{ab}(pa-pb)^c + g^{bc}(pb-pc)^a + g^{ca}(pc-pa)^b], all momenta incoming, legs in route order
  (edges in route order, source end then target end, then externals g1, g2, t, tbar, H) -- the same order the colour
  tensor uses, so f and the Lorentz factor are consistently ordered.
The box current J^sigma (upper index sigma of the tree gluon q, contracted later with the closed-top current) is
  J^sigma = mu^{2eps} int d^Dk/(i pi^{D/2}) N^sigma(k) / prod_e D_e,
with every i of the box (vertices, propagators) inside N.  The polarisation index lambda of g_j is left free and
contracted with eps_j afterwards.  D-dim algebra: integer Dn = 4 + n Clifford representation (dirac.py), polynomial
fit in n, continued to n = -2 eps.  Tensor integrals: pv.py (exact-D PV + OneLOop).
"""
import itertools
import string

import numpy as np

import dirac
import pv

ETA4 = np.diag([1.0, -1.0, -1.0, -1.0])


def edge_kind(pdg):
    a = abs(pdg)
    return {6: "t", 21: "g"}[a]


class Box:
    def __init__(self, route, P, mt, shift=None, rotate=0):
        """P: dict p1..p4 -> numpy 4-vectors (contravariant, float). mt: top mass (float).
        shift: loop-momentum relabelling k -> k - shift (route-reversal/rerouting control); rotate: PV reference prop."""
        self.route = route
        self.mt = float(mt)
        E = {e["edge"]: e for e in route["edges"]}
        ext = route["external_vertices"]
        self.ext = ext
        closed = next(f for f in route["fermions"] if not f["external"])
        lc_set = {0 if E[x]["coeff"][0] else 1 for x in closed["edges"]}
        assert len(lc_set) == 1
        lc = lc_set.pop()
        lb = 1 - lc
        assert not any(e["coeff"][0] and e["coeff"][1] for e in route["edges"]), "not factorised"
        self.box_edges = [e for e in route["edges"] if e["coeff"][lb]]
        self.closed_edges = [e for e in route["edges"] if e["coeff"][lc]]
        bv = set()
        for e in self.box_edges:
            bv |= {e["source"], e["target"]}
        self.box_vertices = bv
        assert len(self.box_edges) == 4 and len(bv) == 4
        cv = set()
        for e in self.closed_edges:
            cv |= {e["source"], e["target"]}
        trees = [e for e in route["edges"] if not e["coeff"][0] and not e["coeff"][1]]
        assert len(trees) == 1 and trees[0]["pdg"] == 21
        self.q_edge = trees[0]
        qe = self.q_edge
        assert {qe["source"], qe["target"]} & bv and {qe["source"], qe["target"]} & cv
        self.j = 1 if ext[0] in bv else 2
        assert (ext[1] if self.j == 1 else ext[0]) in cv, "g_i must sit on the closed top"
        assert ext[2] in bv and ext[3] in bv and ext[4] in cv
        self.lb = lb
        self.P = P

        def mom(e):  # (sigma_k, r) source -> target
            c = e["coeff"]
            r = c[2] * P["p1"] + c[3] * P["p2"] + c[4] * P["p3"] + c[5] * P["p4"]
            if shift is not None:
                r = r - c[lb] * shift
            return c[lb], r
        self.mom = mom
        # ---- legs in route order at every box vertex (same construction as graphs_g / colour_full)
        legs = {v: [] for v in bv}
        for e in route["edges"]:
            for v, sgn in ((e["source"], -1), (e["target"], 1)):
                if v not in bv:
                    continue
                k = edge_kind(e["pdg"])
                flow = None
                if k == "t":
                    flow = "out" if (sgn == -1) == (e["pdg"] > 0) else "in"
                legs[v].append({"kind": k, "edge": e["edge"], "sgn": sgn, "flow": flow, "colour": f"c{e['edge']}"})
        if ext[0] in bv:
            legs[ext[0]].append({"kind": "g", "edge": "g1", "sgn": 1, "flow": None, "colour": "A"})
        if ext[1] in bv:
            legs[ext[1]].append({"kind": "g", "edge": "g2", "sgn": 1, "flow": None, "colour": "B"})
        legs[ext[2]].append({"kind": "t", "edge": "t_ext", "sgn": None, "flow": "out", "colour": "i"})
        legs[ext[3]].append({"kind": "t", "edge": "tbar_ext", "sgn": None, "flow": "in", "colour": "j"})
        self.legs = legs
        self.vtype = {v: route["vertices"][str(v)] for v in bv}
        # ---- fermion chain t -> tbar (against the flow)
        top_edges = [e for e in self.box_edges if e["pdg"] in (6, -6)]
        chain, props, v, prev = [], [], ext[2], None
        while True:
            chain.append(v)
            if v == ext[3]:
                break
            e = next(x for x in top_edges if v in (x["source"], x["target"]) and x["edge"] != prev)
            props.append(e)
            prev = e["edge"]
            v = e["source"] if e["target"] == v else e["target"]
        assert len(props) == len(top_edges)
        self.chain_vertices, self.chain_edges = chain, props
        self.n_top = len(top_edges)
        self.n_glu = 4 - self.n_top
        # ---- slots: letter per gluon leg; internal box gluon edges share one letter
        letters = iter("abcdefghkmnopqruvwxyz")
        self.slot = {}
        self.internal_letters = []
        for e in self.box_edges:
            if e["pdg"] == 21:
                L = next(letters)
                self.slot[(e["source"], e["edge"])] = L
                self.slot[(e["target"], e["edge"])] = L
                self.internal_letters.append(L)
        qv = qe["source"] if qe["source"] in bv else qe["target"]
        self.q_vertex = qv
        self.slot[(qv, qe["edge"])] = "s"
        gj = "g1" if self.j == 1 else "g2"
        self.slot[(ext[self.j - 1], gj)] = "l"
        # q momentum incoming at the box vertex
        sk, r = mom(qe)
        assert sk == 0
        self.q_in = r if qe["target"] == qv else -r
        self.pj = P["p1"] if self.j == 1 else P["p2"]
        # PV propagators
        # propagators in cyclic order around the loop (OneLOop identifies IR-divergent configurations by adjacency)
        cyc, v, prev = [], ext[2], None
        while len(cyc) < 4:
            e = next(x for x in self.box_edges if v in (x["source"], x["target"]) and x["edge"] != prev)
            cyc.append(e)
            prev = e["edge"]
            v = e["source"] if e["target"] == v else e["target"]
        assert v == ext[2] and len({e["edge"] for e in cyc}) == 4
        self.cyclic_edges = cyc
        self.props = []
        for e in cyc:
            sk, r = mom(e)
            m2 = self.mt ** 2 if e["pdg"] in (6, -6) else 0.0
            self.props.append((sk * r, m2))
        if shift is not None:
            rotate = rotate or 1
        self.props = self.props[rotate:] + self.props[:rotate]
        self.content = {"t": self.n_top, "g": self.n_glu}
        self.ggg = sorted(v for v in bv if self.vtype[v] == "V_36")
        # tensor-network spec
        self.const = (1j) ** sum(1 for v in bv if self.vtype[v] == "V_137") * (1j) ** self.n_top * (-1j) ** self.n_glu

    def colour_factors(self):
        """Colour factors of the box vertices (T for V_137, f for V_36) in the leg order used for the Lorentz part."""
        fac = []
        for v in sorted(self.box_vertices):
            L = self.legs[v]
            if self.vtype[v] == "V_137":
                g = next(x for x in L if x["kind"] == "g" or x["edge"] == self.q_edge["edge"])
                o = next(x for x in L if x["kind"] == "t" and x["flow"] == "out")
                i = next(x for x in L if x["kind"] == "t" and x["flow"] == "in")
                fac.append(("T", (g["colour"], o["colour"], i["colour"])))
            else:
                fac.append(("f", tuple(x["colour"] for x in L)))
        return fac

    # ------------------------------------------------------------------ numerator
    def leg_pin(self, v, leg, k):
        """Incoming momentum (Dn components) of a gluon leg at vertex v for loop momentum k (Dn,)."""
        Dn = len(k)
        if leg["edge"] in ("g1", "g2"):
            out = np.zeros(Dn, complex)
            out[:4] = self.pj
            return out
        e = next(x for x in self.route["edges"] if x["edge"] == leg["edge"])
        sk, r = self.mom(e)
        m = np.zeros(Dn, complex)
        m[:4] = r
        m = m + sk * k
        return m * leg["sgn"]  # target: +mom, source: -mom

    def numerator(self, C, k, rows, cols):
        """N^{sigma lambda}(k) for all (h3,h4) rows/cols: returns [nr, nc, 4, 4] (sigma, lambda)."""
        Dn = C.D
        ops, specs = [], []
        G4s = C.G[:4]
        # fermion chain
        spec_chain = []
        ops.append(rows)
        spec_chain.append("YA")
        cur = "A"
        idx = iter(string.ascii_uppercase[1:])
        for pos, v in enumerate(self.chain_vertices):
            L = self.legs[v]
            g = next(x for x in L if x["kind"] == "g")
            letter = self.slot[(v, g["edge"])]
            nxt = next(idx)
            ops.append(G4s if letter in "sl" else C.G)
            spec_chain.append(letter + cur + nxt)
            cur = nxt
            if pos < len(self.chain_edges):
                e = self.chain_edges[pos]
                sk, r = self.mom(e)
                p = np.zeros(Dn, complex)
                p[:4] = r
                p = p + sk * k
                if e["pdg"] < 0:
                    p = -p
                # the chain runs against the flow: the edge from v (closer to t) to the next vertex carries flow
                # momentum towards v, i.e. along source->target if pdg>0 and v is its target.
                S = C.slash(p) + self.mt * np.eye(C.d)
                nxt = next(idx)
                ops.append(S)
                spec_chain.append(cur + nxt)
                cur = nxt
        ops.append(cols)
        spec_chain.append(cur + "Z")
        specs += spec_chain
        # ggg vertices
        for v in self.ggg:
            L = self.legs[v]
            ls = [self.slot[(v, x["edge"])] for x in L]
            ps = [self.leg_pin(v, x, k) for x in L]
            eta = C.eta
            Vt = (np.einsum("ab,c->abc", eta, ps[0] - ps[1]) + np.einsum("bc,a->abc", eta, ps[1] - ps[2])
                  + np.einsum("ca,b->abc", eta, ps[2] - ps[0]))
            sl = tuple(slice(0, 4) if x in "sl" else slice(None) for x in ls)
            ops.append(Vt[sl])
            specs.append("".join(ls))
        # internal gluon propagators: metric g_{ab} (diagonal) on the shared letter
        for L in self.internal_letters:
            ops.append(np.diag(C.eta).astype(complex))
            specs.append(L)
        expr = ",".join(specs) + "->YZsl"
        return self.const * np.einsum(expr, *ops, optimize="greedy")

    def check_flow_signs(self):
        """Assert the chain propagator momenta are fermion-flow momenta (t-end: flow towards t)."""
        out = []
        for pos, e in enumerate(self.chain_edges):
            v_near_t = self.chain_vertices[pos]
            flow_target = e["target"] if e["pdg"] > 0 else e["source"]
            out.append(flow_target == v_near_t)
        return out


def homogeneous_parts(f, v, step=1.0):
    """f(t v) = sum_{r<=3} t^r h_r(v), extracted exactly with the 4th roots of unity at the physical radius |t| = step:
        h_r(v) = step^-r (1/4) sum_i f(step w_i v) w_i^-r,   w_i in {1, i, -1, -i}.
    The numerator has degree <= 3 in k, so the filter is exact for any step; the step only sets the rounding.  With
    step = 1 GeV (the producer's original choice) the k^2 and k^3 parts are extracted from f(0) ~ (250-500 GeV)^3
    and lose 7-9 binary64 digits; step = m_t makes every degree contribute at its natural size.  step = 1.0 is
    bit-identical to the original formula."""
    ts = [1, 1j, -1, -1j]
    vals = [f(step * t * v) for t in ts]
    return [sum(vals[i] * ts[i] ** (-r) for i in range(4)) / 4 / step ** r for r in range(4)]


def parse_step(text, mt):
    """'mt' -> m_t, 'Kmt' -> K m_t, otherwise a number in GeV."""
    text = str(text)
    if text == "mt":
        return float(mt)
    if text.endswith("mt"):
        return float(text[:-2]) * float(mt)
    return float(text)


def probe_basis(name, mt):
    """4D probe directions (rows, contravariant, dimensionless): 'unit' = e_0..e_3 (original); 'skew' = a fixed
    non-orthogonal, non-aligned basis (direction-change control).  The step is applied separately."""
    if name == "unit":
        return None
    if name == "skew":   # a fixed generic rotation of the four probe axes (orthonormal rows: no conditioning loss)
        M = np.array([[1.3, 0.2, -0.4, 0.1], [0.3, 0.9, 0.5, -0.2], [-0.1, 0.4, 1.1, 0.6], [0.2, -0.7, 0.3, 1.2]])
        Q, R = np.linalg.qr(M.T)
        return (Q * np.sign(np.diag(R))).T
    raise ValueError(name)


def contraction_coefficients(box, C, rows, cols, step=None, basis=None):
    """Numerator coefficients for the tensor-integral structures at integer n: dict name -> array[..., (struct idx)].

    step: physical probe radius in GeV (default m_t, the calibrated choice; 1.0 reproduces the original producer).
    basis: None (unit vectors e_mu, the original) or a 4x4 real matrix of probe directions B[a, mu]; the multilinear
    coefficients are extracted along the rows b_a and mapped back with B^-1 on every index."""
    Dn = C.D
    step = float(box.mt if step is None else step)
    cache = {}

    def f(k):
        return box.numerator(C, k, rows, cols)

    def h(v, r):
        key = tuple(np.round(v, 12))
        if key not in cache:
            cache[key] = homogeneous_parts(f, v, step)
        return cache[key][r]

    def e(mu, c=1.0):
        x = np.zeros(Dn, complex)
        x[mu] = c
        return x
    zero = np.zeros(Dn, complex)
    N0 = f(zero)
    eta = C.eta
    if basis is None:
        dirs = [e(m) for m in range(4)]
    else:
        dirs = []
        for a in range(4):
            x = np.zeros(Dn, complex)
            x[:4] = basis[a]
            dirs.append(x)

    def N2(u, w):
        return (h(u + w, 2) - h(u, 2) - h(w, 2)) / 2

    def N3(x, y, z):
        return (h(x + y + z, 3) - h(x + y, 3) - h(x + z, 3) - h(y + z, 3) + h(x, 3) + h(y, 3) + h(z, 3)) / 6
    C1 = np.array([h(dirs[m], 1) for m in range(4)])                    # [4, ...]
    C2 = np.array([[N2(dirs[m], dirs[n]) if m != n else h(dirs[m], 2) for n in range(4)] for m in range(4)])
    C3 = np.zeros((4, 4, 4) + N0.shape, complex)
    for a, b, c in itertools.combinations_with_replacement(range(4), 3):
        val = N3(dirs[a], dirs[b], dirs[c])
        for p in set(itertools.permutations((a, b, c))):
            C3[p] = val
    X44 = [N3(e(4), e(4), dirs[rho]) for rho in range(4)] if C.n else None
    if basis is not None:
        Bi = np.linalg.inv(np.asarray(basis, float))                    # C_mu = sum_a Bi[mu, a] C_a
        C1 = np.tensordot(Bi, C1, axes=(1, 0))
        C2 = np.tensordot(Bi, np.tensordot(Bi, C2, axes=(1, 1)), axes=(1, 1))   # [mu_a, mu_b, ...]
        C3 = np.tensordot(Bi, C3, axes=(1, 0))
        C3 = np.moveaxis(np.tensordot(Bi, C3, axes=(1, 1)), 0, 1)
        C3 = np.moveaxis(np.tensordot(Bi, C3, axes=(1, 2)), 0, 2)
        if X44 is not None:
            X44 = list(np.tensordot(Bi, np.array(X44), axes=(1, 0)))
    trN2 = sum(eta[m, m] * C2[m, m] for m in range(4)) if basis is not None else sum(eta[m, m] * h(e(m), 2) for m in range(4))
    if C.n:
        trN2 = trN2 + C.n * eta[4, 4] * h(e(4), 2)
    CgV = []
    for rho in range(4):
        s = sum(eta[m, m] * C3[m, m, rho] for m in range(4))
        if C.n:
            s = s + C.n * eta[4, 4] * X44[rho]
        CgV.append(3 * s)
    CgV = np.array(CgV)
    return {"T0": N0, "T1": C1, "g00": trN2, "t2": C2, "gV": CgV, "t3": C3, "n_evals": 4 * len(cache) + 1}


def assemble(T, coef_eps):
    """sum over structures of tensor-integral Laurent series x numerator Taylor series (n = -2 eps)."""
    T0, T1, (g00, t2), (gV, t3) = T
    res = None
    terms = [("T0", T0, ""), ("T1", T1, "m"), ("g00", g00, ""), ("t2", t2, "mn"), ("gV", gV, "m"), ("t3", t3, "mnr")]
    for name, L, idx in terms:
        Cn = coef_eps[name]          # shape [idx..., rest..., 3]
        nidx = len(idx)
        for kk in range(3):
            acc = 0
            for b in range(kk + 1):
                Lk = L[..., kk - b]
                Cb = Cn[..., b]
                if nidx:
                    acc = acc + np.tensordot(Lk, Cb, axes=(list(range(nidx)), list(range(nidx))))
                else:
                    acc = acc + Lk * Cb
            if res is None:
                res = np.zeros(acc.shape + (3,), complex)
            res[..., kk] += acc
    return res
