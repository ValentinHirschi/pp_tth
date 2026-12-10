"""Route 2, graphs: native route record -> numerical value of 2<B|G> at fixed real eps (numpy only).

Independent of route 1: own route parser, own colour-stripped Feynman rules evaluated as explicit n-dimensional
tensors at numerical loop momenta, own colour (explicit SU(3) matrices), own Born (r2kin), and own integration:
  bubble   Pi(K0) at a space-like test momentum K0 by Feynman parameters (Gauss-Jacobi), the loop-momentum
           tensor average by an exact Gaussian cubature in n dims, then the coefficients A, B (c_q) of
           A Y g + B K K (A Y, c_q Kslash) times Y^{-eps}, Lagrange-interpolated in n to n = D = 4 - 2 eps;
  host     the same machinery with the dressed line raised to the power 1 + eps (2 + eps) and the time-like scale
           (-s - i0)^p = s^p exp(-i pi p); numerator algebra in integer n (gluon-only hosts n = 4..10, Dirac
           chains n = 4, 6, ..., 12 with n-dim gamma matrices), Lagrange-interpolated to n = D.
The numerator polynomial in the loop momentum is never expanded symbolically: E_m(x) = sum over pairings of its
degree-2m part is obtained from N(t l - P(x)) at t = 0, 1, 2 averaged with the Gaussian rule (exact to degree 5).
Supported: one-loop hosts with 2 or 3 propagators (one non-light-like pair), numerators of rank <= 5.
"""
import math
import itertools
import numpy as np

import r2kin as KN
import r2quad as Q

NAMES = ["k", "l", "p1", "p2", "pt", "ptb"]
GH = 9000005
LETTERS = "abcdefghijklmnoqrsuvwxyzABCDEFGHIJKLMNOQRSUVWXYZ"     # 'p', 't' reserved


def field(pdg):
    a = abs(pdg)
    return {21: "g", GH: "gh", 6: "t", 25: "H"}.get(a, "q" if 1 <= a <= 5 else None)


def weight_factors(w):
    sign, aut = 1, 1
    for part in w.replace("/", "*/").split("*"):
        part = part.strip()
        if part.startswith("InternalFermionLoopSign("):
            sign *= int(part.split("(")[1].rstrip(")"))
        elif part.startswith("/AutG("):
            aut *= int(part.split("(")[1].rstrip(")"))
        elif part.startswith("ExternalFermionOrderingSign(") or not part:
            pass
        else:
            raise ValueError(w)
    return sign, aut


class Graph:
    def __init__(self, route, channel, ev):
        self.channel, self.ev = channel, ev
        self.name = route["name"]
        self.E = {}
        for e in route["edges"]:
            self.E[e["edge"]] = dict(id=e["edge"], src=e["source"], tgt=e["target"], pdg=e["pdg"], f=field(e["pdg"]),
                                     c=np.array(e["coeff"], float), mass=e["mass"])
        xv = route["external_vertices"]
        self.xv = dict(p1=xv[0], p2=xv[1], pt=xv[2], ptb=xv[3], pH=xv[4])
        self.sign, self.aut = weight_factors(route["weight"])
        self.verts = sorted(int(v) for v in route["vertices"])
        top = set()
        for e in self.E.values():
            if e["f"] == "t":
                top |= {e["src"], e["tgt"]}
        top |= {self.xv["pt"], self.xv["ptb"], self.xv["pH"]}
        self.top = top
        self.block = [v for v in self.verts if v not in top]
        cut = [e for e in self.E.values() if e["f"] == "g" and ((e["src"] in top) != (e["tgt"] in top))]
        assert len(cut) == 1
        self.cut = cut[0]
        self.side = "t" if self.xv["pH"] == self.xv["pt"] else "tb"
        assert self.xv["pH"] in (self.xv["pt"], self.xv["ptb"])
        self._find_bubble()
        self._momenta()

    # ------------------------------------------------------------------ structure
    def legs(self, v):
        """list of dicts: kind ('e' edge / 'x' external), key, f, cin (incoming momentum coefficients), arrow ('in'/'out'/None)"""
        out = []
        for e in self.E.values():
            for end, sgn in (("tgt", 1), ("src", -1)):
                if e[end] == v:
                    arrow = None
                    if e["f"] in ("q", "gh", "t"):
                        fwd = e["pdg"] > 0
                        arrow = ("in" if fwd else "out") if end == "tgt" else ("out" if fwd else "in")
                    out.append(dict(kind="e", key=e["id"], f=e["f"], cin=sgn * e["c"], arrow=arrow))
        for name in ("p1", "p2"):
            if self.xv[name] == v:
                c = np.zeros(6)
                c[NAMES.index(name)] = 1
                f = "g" if self.channel == "gg" else "q"
                arrow = None if f == "g" else ("in" if name == "p1" else "out")
                out.append(dict(kind="x", key=name, f=f, cin=c, arrow=arrow))
        return out

    def _find_bubble(self):
        bl = set(self.block)
        internal = [e for e in self.E.values() if e["src"] in bl and e["tgt"] in bl]
        cand = []
        for a, b in itertools.combinations(internal, 2):
            if {a["src"], a["tgt"]} != {b["src"], b["tgt"]} or a["src"] == a["tgt"]:
                continue
            if a["mass"] != "zero" or b["mass"] != "zero":
                continue
            u, v = a["src"], a["tgt"]
            lu = [l for l in self.legs(u) if not (l["kind"] == "e" and l["key"] in (a["id"], b["id"]))]
            lv = [l for l in self.legs(v) if not (l["kind"] == "e" and l["key"] in (a["id"], b["id"]))]
            if len(lu) == 1 and len(lv) == 1 and lu[0]["kind"] == "e" and lv[0]["kind"] == "e":
                cand.append((a, b, u, v, self.E[lu[0]["key"]], self.E[lv[0]["key"]]))
        assert len(cand) == 1, (self.name, len(cand))
        self.ba, self.bb, self.u, self.v, self.eu, self.ev_ = cand[0]
        fs = sorted([self.ba["f"], self.bb["f"]])
        self.bkind = {("g", "g"): "gluon loop", ("gh", "gh"): "ghost loop", ("g", "gh"): "ghost self-energy",
                      ("g", "q"): "light-quark self-energy", ("q", "q"): "light-quark loop"}[tuple(fs)]
        self.dressed_f = self.eu["f"]

    def _momenta(self):
        """numerical momentum of every block edge: host edges = lam K + W, bubble edges = alpha K + beta L + W"""
        ev = self.ev
        self.ext4 = {"p1": ev["p1"], "p2": ev["p2"], "pt": ev["pt"], "ptb": ev["ptb"]}
        cK = self.eu["c"] if self.eu["tgt"] == self.u else -self.eu["c"]
        cL = self.ba["c"]
        M = np.array([cK[:2], cL[:2]]).T            # columns: K, L in (k, l)
        assert abs(np.linalg.det(M)) > 0.5
        self.mom = {}
        for e in self.E.values():
            if e["f"] in ("t", "H"):
                continue
            if e is self.cut:
                assert abs(e["c"][0]) < 1e-12 and abs(e["c"][1]) < 1e-12
                self.mom[e["id"]] = (0, 0, sum(e["c"][i] * self.ext4[NAMES[i]] for i in range(2, 6)))
                continue
            if not (e["src"] in self.block and e["tgt"] in self.block):
                continue
            al, be = np.linalg.solve(M, e["c"][:2])
            al, be = round(al), round(be)
            W = e["c"] - al * cK - be * cL
            assert abs(W[0]) < 1e-12 and abs(W[1]) < 1e-12
            w4 = sum(W[i] * self.ext4[NAMES[i]] for i in range(2, 6))
            self.mom[e["id"]] = (al, be, w4)
            if e["id"] not in (self.ba["id"], self.bb["id"]):
                assert be == 0 and al in (1, 0, -1), (self.name, e["id"], al, be)

    def ext_vec(self, cin):
        return sum(cin[i] * self.ext4[NAMES[i]] for i in range(2, 6))

    def leg_momentum(self, leg):
        """incoming momentum of a leg as (alpha_K, beta_L, w4)"""
        if leg["kind"] == "x":
            return (0, 0, self.ext_vec(leg["cin"]))
        al, be, w4 = self.mom[leg["key"]]
        sg = 1 if np.allclose(leg["cin"], self.E[leg["key"]]["c"]) else -1
        return (sg * al, sg * be, sg * w4)

    # ------------------------------------------------------------------ colour
    def colour_overlaps(self, choice):
        """<c_k | colour of the graph> for the Born basis (gg: k = 1, 2; qqbar: one structure); 'choice' picks the
        term of each four-gluon vertex"""
        lab = {}
        it = iter(LETTERS)

        def L(key):
            if key not in lab:
                lab[key] = next(it)
            return lab[key]
        ops, subs = [], []
        q4 = 0
        for v in self.block:
            legs = self.legs(v)
            fs = sorted(l["f"] for l in legs)
            keys = [L(("e", l["key"]) if l["kind"] == "e" else ("x", l["key"])) for l in legs]
            if fs == ["g", "g", "g"]:
                ops.append(KN.FF)
                subs.append("".join(keys))
            elif fs == ["g", "gh", "gh"]:
                o = [k for l, k in zip(legs, keys) if l["f"] == "gh" and l["arrow"] == "out"][0]
                i = [k for l, k in zip(legs, keys) if l["f"] == "gh" and l["arrow"] == "in"][0]
                g = [k for l, k in zip(legs, keys) if l["f"] == "g"][0]
                ops.append(KN.FF)
                subs.append(o + g + i)
            elif fs == ["g", "q", "q"]:
                o = [k for l, k in zip(legs, keys) if l["f"] == "q" and l["arrow"] == "out"][0]
                i = [k for l, k in zip(legs, keys) if l["f"] == "q" and l["arrow"] == "in"][0]
                g = [k for l, k in zip(legs, keys) if l["f"] == "g"][0]
                ops.append(KN.TT)
                subs.append(g + o + i)
            elif fs == ["g", "g", "g", "g"]:
                a, b, c, d = keys
                e = next(it)
                term = choice[q4]
                q4 += 1
                pairs = {0: (a + b + e, c + d + e), 1: (a + c + e, b + d + e), 2: (a + d + e, b + c + e)}[term]
                ops += [KN.FF, KN.FF]
                subs += list(pairs)
            else:
                raise ValueError(fs)
        cut = L(("e", self.cut["id"]))
        ti, tj = next(it), next(it)
        ops.append(KN.TT)
        subs.append(cut + ti + tj)
        if self.channel == "gg":
            A, B = L(("x", "p1")), L(("x", "p2"))
            col = np.einsum(",".join(subs) + "->" + A + B + ti + tj, *ops, optimize="greedy")
            c1 = np.einsum("aij,bjk->abik", KN.TT, KN.TT)
            c2 = np.einsum("bij,ajk->abik", KN.TT, KN.TT)
            return [np.sum(c1.conj() * col), np.sum(c2.conj() * col)]
        I1, J2 = L(("x", "p1")), L(("x", "p2"))
        col = np.einsum(",".join(subs) + "->" + J2 + I1 + ti + tj, *ops, optimize="greedy")
        cb = np.einsum("cji,ckl->jikl", KN.TT, KN.TT)
        return [np.sum(cb.conj() * col)]

    def n_four_gluon(self):
        return sum(1 for v in self.block if sorted(l["f"] for l in self.legs(v)) == ["g", "g", "g", "g"])


# ====================================================================== Lorentz numerics
def ggg_batch(k, p, q, gd):
    """V^{mnr}(k, p, q) per point; k, p, q of shape (P, n); gd = metric diagonal"""
    g = np.diag(gd)
    return (np.einsum("mn,pr->pmnr", g, k - p) + np.einsum("nr,pm->pmnr", g, p - q) + np.einsum("rm,pn->pmnr", g, q - k))


def four_gluon_term(term, n):
    gd = np.array([1.0] + [-1.0] * (n - 1))
    g = np.diag(gd)
    gg = lambda s: np.einsum(s, g, g)
    T = {0: gg("ac,bd->abcd") - gg("ad,bc->abcd"),
         1: gg("ab,cd->abcd") - gg("ad,bc->abcd"),
         2: gg("ab,cd->abcd") - gg("ac,bd->abcd")}[term]
    return -1j * T


def embed(v4, n):
    out = np.zeros(n, complex)
    out[:4] = v4
    return out


class Network:
    """numerator of a one-loop (sub)graph as a function of its loop momentum, evaluated at numerical points"""

    def __init__(self, n):
        self.n = n
        self.gd = np.array([1.0] + [-1.0] * (n - 1))
        self.ops = []          # (array, subscripts, batched?) ; batched arrays are callables of the point momenta
        self.scalar = 1.0 + 0j
        self.letters = iter(LETTERS)

    def new(self):
        return next(self.letters)


def gamma_string(n, us, vbs, m):
    """G[s1, s2, sig_1..sig_m] = vbar_n[s2] gamma^{sig_m} ... gamma^{sig_1} u_n[s1]  (4-dim spinors (x) chi)"""
    Gm = KN.gammas_n(n)
    d = Gm.shape[1]
    chi = np.zeros(d // 4, complex)
    chi[0] = 1
    U = np.array([np.kron(u, chi) for u in us])            # (2, d)
    VB = np.array([np.kron(vb, chi) for vb in vbs])        # (2, d)
    W = U                                                  # (2, ..., d)
    for _ in range(m):
        W = np.einsum("sij,...j->...si", Gm, W)            # new slot axis inserted before d
    # W axes: (s1, sig_1, ..., sig_m, d)
    return np.einsum("tj,...j->...t", VB, W).transpose(0, -1, *range(1, m + 1))   # (s1, s2, sig_1..sig_m)


def build_numerator(G, n, region, part, choice, dressed_coef, K0=None):
    """Return (fn, out_axes, props, scalar):
       fn(Kpts) -> array (P, *out) of the colour-stripped numerator at loop momenta Kpts (P, n);
       props = [(r (n-vector), (n_int, c_eps))] for denominators prod (-(k + r)^2)^{n + c eps};
    region 'host' (loop momentum K; dressed line inserted) or 'bubble' (loop momentum L at fixed K0)."""
    gd = np.array([1.0] + [-1.0] * (n - 1))
    letters = iter(LETTERS)
    gl = {}                      # gluon line key -> letter (or (l1, l2) for the longitudinal dressed line)
    ops = []                     # (kind, data, subscripts)
    scalar = 1.0 + 0j
    props = []
    out_hel = ""
    if region == "host":
        verts = [v for v in G.block if v not in (G.u, G.v)]
    else:
        verts = [G.u, G.v]
    vset = set(verts)

    def mom_fn(leg, loopvar):
        """incoming momentum of a leg as a function of the loop momentum points (P, n)"""
        a, b, w = G.leg_momentum(leg)
        w = embed(w, n)
        if region == "host":
            assert b == 0
            return lambda X: a * X + w
        kfix = embed(K0, n)
        return lambda X: b * X + (a * kfix + w)
    dressed_ids = (G.eu["id"], G.ev_["id"])
    bubble_ids = (G.ba["id"], G.bb["id"])
    # ---------------------------------------------------------------- lines and propagators
    if region == "host":
        for e in G.E.values():
            if e["id"] in dressed_ids or e["id"] in bubble_ids or e is G.cut:
                continue
            if e["src"] in vset and e["tgt"] in vset:
                a, b, w = G.mom[e["id"]]
                if a == 0:
                    # tree propagator inside the incoming block: 1/(-q^2) numerically
                    scalar /= -KN.mdot(w, w)
                else:
                    props.append((embed(a * w, n), (1, 0)))
                if e["f"] == "g":
                    gl[("e", e["id"])] = next(letters)
                    ops.append(("const", gd, gl[("e", e["id"])]))
                    scalar *= 1j
                elif e["f"] == "gh":
                    scalar *= -1j
                elif e["f"] == "q":
                    scalar *= 1.0          # -i of the quark propagator is put on its chain slot
        pw = {"metric": (1, 1), "longitudinal": (2, 1), "full": (1, 1)}[part]
        props.append((np.zeros(n, complex), pw))
        scalar *= dressed_coef
        if G.dressed_f == "g":
            if part == "metric":
                l = next(letters)
                gl[("e", G.eu["id"])] = gl[("e", G.ev_["id"])] = l
                ops.append(("const", gd, l))
            else:
                l1, l2 = next(letters), next(letters)
                gl[("e", G.eu["id"])], gl[("e", G.ev_["id"])] = l1, l2
                ops.append(("Klow", None, l1))
                ops.append(("Klow", None, l2))
    else:
        for e in (G.ba, G.bb):
            a, b, w = G.mom[e["id"]]
            r = b * (a * embed(K0, n) + embed(w, n))
            props.append((r, (1, 0)))
            if e["f"] == "g":
                gl[("e", e["id"])] = next(letters)
                ops.append(("const", gd, gl[("e", e["id"])]))
                scalar *= 1j
            elif e["f"] == "gh":
                scalar *= -1j
    # ---------------------------------------------------------------- external / open gluon legs
    free = []
    if region == "host":
        cl = next(letters)
        gl[("e", G.cut["id"])] = cl
        free.append(cl)
        if G.channel == "gg":
            for name, H in (("p1", "A"), ("p2", "B")):
                l = next(letters)
                gl[("x", name)] = l
                ops.append(("const2", np.array([embed(p, n) * gd for p in KN.POLS]), H + l))
            out_hel = "AB"
        else:
            out_hel = "ST"
    else:
        if G.dressed_f == "g":
            a1, a2 = next(letters), next(letters)
            gl[("e", G.eu["id"])], gl[("e", G.ev_["id"])] = a1, a2
            free += [a1, a2]
    # ---------------------------------------------------------------- vertices
    q4 = 0
    chain_vertices = {}
    for v in verts:
        legs = G.legs(v)
        fs = sorted(l["f"] for l in legs)
        if fs == ["g", "g", "g"]:
            fns = [mom_fn(l, None) for l in legs]
            labs = "".join(gl[(l["kind"], l["key"])] for l in legs)
            ops.append(("ggg", fns, labs))
        elif fs == ["g", "gh", "gh"]:
            o = [l for l in legs if l["f"] == "gh" and l["arrow"] == "out"][0]
            g = [l for l in legs if l["f"] == "g"][0]
            fo = mom_fn(o, None)
            ops.append(("vec", (lambda fo: (lambda X: fo(X)))(fo), gl[(g["kind"], g["key"])]))   # -p_out = +p_in(out leg)
        elif fs == ["g", "g", "g", "g"]:
            labs = "".join(gl[(l["kind"], l["key"])] for l in legs)
            ops.append(("const", four_gluon_term(choice[q4], n), labs))
            q4 += 1
        elif fs == ["g", "q", "q"]:
            chain_vertices[v] = legs
        else:
            raise ValueError(fs)
    # ---------------------------------------------------------------- the Dirac chain (q qbar host, quark self-energy)
    if region == "host" and G.channel == "qqbar":
        slots = []
        v = G.xv["p1"]
        while True:
            legs = G.legs(v)
            g = [l for l in legs if l["f"] == "g"][0]
            slots.append(("v", gl[(g["kind"], g["key"])]))
            o = [l for l in legs if l["f"] == "q" and l["arrow"] == "out"][0]
            if o["kind"] == "x":
                assert o["key"] == "p2"
                break
            e = G.E[o["key"]]
            nxt = e["tgt"] if e["src"] == v else e["src"]
            if e["id"] in dressed_ids:
                kf = 1 if e["id"] == G.eu["id"] else -1          # K flows into u along eu
                slots.append(("dressed", kf))
                far = G.ev_ if e["id"] == G.eu["id"] else G.eu
                nb = G.v if e["id"] == G.eu["id"] else G.u
                v = far["tgt"] if far["src"] == nb else far["src"]
                continue
            a, b, w = G.mom[e["id"]]
            sg = 1 if e["pdg"] > 0 else -1
            # momentum along the fermion arrow: edge momentum (src->tgt) if pdg > 0, else its negative
            slots.append(("prop", (sg * a, embed(sg * w, n))))
            v = nxt
        m = len(slots)
        us, vbs = [], []
        for s in range(2):
            us.append(KN.quark_spinors(G.ev, s, 0)[0])
            vbs.append(KN.quark_spinors(G.ev, 0, s)[1])
        Gs = gamma_string(n, us, vbs, m)
        subs = "ST"
        for kind, data in slots:
            if kind == "v":
                subs += data
                scalar *= 1j
            elif kind == "prop":
                l = next(letters)
                subs += l
                a, w = data
                ops.append(("vecfn", (lambda a, w: (lambda X: (a * X + w) * gd))(a, w), l))
                scalar *= -1j
            else:
                l = next(letters)
                subs += l
                ops.append(("vecfn", (lambda kf: (lambda X: kf * X * gd))(data), l))
        ops.append(("const2", Gs, subs))
    out = "p" + out_hel + "".join(free)

    def fn(X):
        arrs, subs = [], []
        for kind, data, s in ops:
            if kind == "const":
                arrs.append(data)
                subs.append(s)
            elif kind == "const2":
                arrs.append(data)
                subs.append(s)
            elif kind == "Klow":
                arrs.append(X * gd)
                subs.append("p" + s)
            elif kind == "vecfn":
                arrs.append(data(X))
                subs.append("p" + s)
            elif kind == "vec":
                arrs.append(data(X))
                subs.append("p" + s)
            elif kind == "ggg":
                k, p, q = (f(X) for f in data)
                arrs.append(ggg_batch(k, p, q, gd))
                subs.append("p" + s)
        expr = ",".join(subs) + "->" + out
        if path_cache.get("expr") != expr:
            path_cache["expr"] = expr
            path_cache["path"] = np.einsum_path(expr, *arrs, optimize="optimal")[0]
        return np.einsum(expr, *arrs, optimize=path_cache["path"])
    path_cache = {}
    return fn, out, props, scalar


def feynman_integral(fn, props, n, eps, nodes=6, chunk=1000):
    """int d^Dk/(i pi^{D/2}) N(k) / prod (-(k + r_i)^2)^{a_i},  D = 4 - 2 eps, numerator algebra in n dims.
    One non-light-like pair (i0, j0) with S = -(r_i0 - r_j0)^2; Delta = x_i0 x_j0 S - i0."""
    D = 4 - 2 * eps
    k = len(props)
    a = [nn + c * eps for _, (nn, c) in props]
    A = sum(a)
    r = [p for p, _ in props]
    gd = np.array([1.0] + [-1.0] * (n - 1))
    sq = lambda v: np.sum(v * v * gd)
    pairs = []
    scale = max(abs(sq(r[i] - r[j])) for i in range(k) for j in range(i + 1, k)) or 1.0
    for i in range(k):
        for j in range(i + 1, k):
            if abs(sq(r[i] - r[j])) > 1e-9 * scale:
                pairs.append((i, j))
    assert len(pairs) == 1, pairs
    i0, j0 = pairs[0]
    S = -sq(r[i0] - r[j0])
    gam = [a[i] + ((D / 2 - A) if i in (i0, j0) else 0) for i in range(k)]
    assert min(gam) > 0, ("outside the convergence window", gam)
    X, W = Q.simplex_rule(gam, nodes)
    lpts, lw = Q.minkowski_gauss(n)
    sig = math.sqrt(abs(S))                                 # scale the Gaussian points to the momenta (no cancellation)
    ts = (0.0, sig, 2.0 * sig)
    # all loop momenta: node x, t, cubature point
    Pv = X @ np.array(r)                                    # (M, n) = sum x_i r_i
    Ks = (np.array(ts)[None, :, None, None] * lpts[None, None, :, :] - Pv[:, None, None, :]).reshape(-1, n)
    vals = []
    for c0 in range(0, len(Ks), chunk):
        vals.append(fn(Ks[c0:c0 + chunk]))
    V = np.concatenate(vals, 0)
    V = V.reshape((len(X), len(ts), len(lw)) + V.shape[1:])
    F = np.einsum("c,xtc...->xt...", lw, V)                  # Gaussian averages at t = 0, 1, 2
    E0 = F[:, 0]
    E2 = (F[:, 2] - 4 * F[:, 1] + 3 * F[:, 0]) / 12
    E1 = (F[:, 1] - E0 - E2) / sig ** 2
    E2 = E2 / sig ** 4
    tot = 0
    for m, Em in enumerate((E0, E1, E2)):
        p = D / 2 + m - A
        Sp = abs(S) ** p * (np.exp(-1j * math.pi * p) if S < 0 else 1.0)
        c = (-1) ** m * math.gamma(m + D / 2) * math.gamma(A - m - D / 2) / math.gamma(D / 2)
        for ai in a:
            c /= math.gamma(ai)
        for jj in range(m):
            c /= (D + 2 * jj)
        xm = (X[:, i0] * X[:, j0]) ** m
        tot = tot + c * Sp * np.einsum("x,x,x...->...", W, xm, Em)
    return tot


CL = lambda eps, mu2: 1j / (16 * math.pi ** 2) * mu2 ** eps


def bubble_coefficients(G, n, eps, mu2):
    """A, B (gluon), A (ghost self-energy) or c_q (quark self-energy) at dimension n (numerator algebra), fixed eps"""
    kap = 1.7
    K0 = np.array([0, 0, 0, kap], complex)            # space-like, Y = -K0^2 = kap^2
    Y = kap * kap
    if G.bkind == "light-quark self-energy":
        return quark_self_energy(G, n, eps, mu2, K0)
    fn, out, props, sc = build_numerator(G, n, "bubble", None, (), 1.0, K0)
    val = sc * CL(eps, mu2) * feynman_integral(fn, props, n, eps)        # (P...) reduced: shape (n, n) or scalar
    if G.dressed_f == "g":
        # val^{ab} with a at u (eu), b at v (ev):  A Y^{1-eps} g + B Y^{-eps} K K
        A = -val[1, 1] / Y ** (1 - eps)
        B = (val[3, 3] - val[1, 1]) / Y ** (1 - eps)
        return dict(A=A / CL(eps, mu2), B=B / CL(eps, mu2))
    return dict(A=val / Y ** (1 - eps) / CL(eps, mu2))


def quark_self_energy(G, n, eps, mu2, K0):
    """Sigma(K0) = c_L c_q Kslash0 Y^{-eps}; colour stripped; flow enters at the vertex where eu (K into u) arrives"""
    Gm = KN.gammas_n(n)
    d = Gm.shape[1]
    gd = np.array([1.0] + [-1.0] * (n - 1))
    kap = K0[3].real
    Y = kap * kap
    qe = G.ba if G.ba["f"] == "q" else G.bb
    ge = G.bb if qe is G.ba else G.ba
    # flow enters the bubble at u if the quark leg of eu at u has arrow 'in'
    lu = [l for l in G.legs(G.u) if l["kind"] == "e" and l["key"] == G.eu["id"]][0]
    enter_u = lu["arrow"] == "in"
    a, b, w = G.mom[qe["id"]]
    sg = 1 if qe["pdg"] > 0 else -1
    # quark momentum along the arrow: sg * (b L + a K0 + w)
    Ks = embed(K0, n)
    k0s = np.einsum("s,sij->ij", Ks * gd, Gm)
    # Tr[gamma^b gamma^s gamma_b Kslash0] for each s (the gluon line connects the two vertex indices with i g)
    M = np.array([sum(gd[bb] * np.trace(Gm[bb] @ Gm[s] @ Gm[bb] @ k0s) for bb in range(n)) for s in range(n)])

    def fn(X):
        q = sg * (b * X + (a * Ks + embed(w, n)))
        return (q * gd) @ M
    props = []
    for e in (G.ba, G.bb):
        aa, bb_, ww = G.mom[e["id"]]
        props.append((bb_ * (aa * Ks + embed(ww, n)), (1, 0)))
    # factors: two vertices i gamma, quark propagator -i qslash, gluon propagator i g
    tr = (1j) * (1j) * (-1j) * (1j) * feynman_integral(fn, props, n, eps)
    # orientation: q along the arrow; if the flow enters at v instead of u, Kslash0 is against the flow
    cq = tr / (d * (-Y)) / Y ** (-eps)
    if not enter_u:
        cq = -cq
    return dict(cq=cq)


def graph_value(G, eps, mu2, nlist, nodes=6):
    """complex 2<B|G> at fixed eps (raw measure, scale mu2), per part; plus diagnostics"""
    D = 4 - 2 * eps
    cl = CL(eps, mu2)
    bub = {}
    for n in nlist:
        bub[n] = bubble_coefficients(G, n, eps, mu2)
    bc = {k: Q.lagrange_at(nlist, [bub[n][k] for n in nlist], D) for k in bub[nlist[0]]}
    if G.dressed_f == "g":
        parts = {"metric": -cl * bc["A"], "longitudinal": -cl * bc["B"]}
    elif G.dressed_f == "gh":
        parts = {"full": -cl * bc["A"]}
    else:
        parts = {"full": cl * bc["cq"]}
    choices = list(itertools.product(range(3), repeat=G.n_four_gluon()))
    ev = G.ev
    T = {(s3, s4): KN.top_line(ev, G.side, s3, s4) * KN.G4.diagonal() for s3 in range(2) for s4 in range(2)}   # lowered
    out, diag = {}, {}
    for pn, dc in parts.items():
        tot = 0j
        for ch in choices:
            ov = G.colour_overlaps(ch)
            if max(abs(x) for x in ov) < 1e-14:
                continue
            In = {}
            for n in nlist:
                fn, o, props, sc = build_numerator(G, n, "host", pn, ch, dc)
                In[n] = sc * feynman_integral(fn, props, n, eps, nodes=nodes)[..., :4]
            I = Q.lagrange_at(nlist, [In[n] for n in nlist], D) * cl
            # interpolation stability: drop the last dimension
            I2 = Q.lagrange_at(nlist[:-1], [In[n] for n in nlist[:-1]], D) * cl
            val = val2 = 0j
            for h1 in range(2):
                for h2 in range(2):
                    for s3 in range(2):
                        for s4 in range(2):
                            Tv = T[(s3, s4)]
                            if G.channel == "gg":
                                A = KN.gg_born(ev, h1, h2, s3, s4)
                                w = np.conj(A[0]) * ov[0] + np.conj(A[1]) * ov[1]
                            else:
                                Bk = KN.qq_born_side(ev, "t", h1, h2, s3, s4) + KN.qq_born_side(ev, "tb", h1, h2, s3, s4)
                                w = np.conj(Bk) * ov[0]
                            val += w * (I[h1, h2] @ Tv)
                            val2 += w * (I2[h1, h2] @ Tv)
            tot += val
            diag.setdefault(pn, []).append(abs(val - val2))
        out[pn] = 2 * G.sign / G.aut * tot
        diag[pn] = 2 * max(diag.get(pn, [0])) / G.aut
    return out, dict(bubble=bc, n_interp_shift=diag)
