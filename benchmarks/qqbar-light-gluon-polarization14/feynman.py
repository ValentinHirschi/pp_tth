"""Own Feynman rules for the open, amputated gluon self-energy block of a native route (standard library only).

Peskin-Schroeder conventions, g_s = 1, general covariant gauge:
  quark-gluon vertex   i gamma^mu T^a
  three-gluon vertex   f^{abc} [g^{mu nu}(k-p)^rho + g^{nu rho}(p-q)^mu + g^{rho mu}(q-k)^nu]  (all momenta incoming)
  quark propagator     i pslash / p^2          (massless light quark)
  gluon propagator     -i [g^{mu nu} - alpha p^mu p^nu / p^2] / p^2 delta^{ab},  alpha = 1 - xi_cov
  closed fermion loop  -1, trace in D dimensions with Tr 1 = 4;  symmetry factor 1/AutG of the native weight
  loop measure         int d^Dk/(2 pi)^D = i m int d^Dk/(i pi^{D/2}),  m = (mu^2)^eps/(16 pi^2) (4 pi)^eps dropped
The sum of amputated graphs is i Pi^{ab}_{mu nu}(q) = i delta^{ab} [(q^2 g - q q) Pi_T + q q Pi_L].
With q^2 = 1:  P_g = g^{mu nu} Pi_{mu nu} = (D-1) Pi_T + Pi_L,  P_q = q^mu q^nu Pi_{mu nu} = Pi_L.

Each native route is read from the inventory: the self-energy block is every vertex except the top-line
vertices and the external q qbar vertex; q enters the block on the gluon from the q qbar vertex and leaves on
the gluon to the top line.  Internal momenta are mapped by a unimodular change of loop momenta onto the
family {k^2, (k-q)^2, l^2, (l-q)^2, (k-l)^2} of integrals.py.  The Dirac algebra is exact in D: index pairs
inside the trace are removed with gamma^r x1..xn gamma_r recursion, then traces of slashed momenta are expanded.
Colour is computed separately and exactly (traces of SU(N) generators, Fierz identities) for N = 2, 3, 4, 5 and
decomposed as x C_F T_F + y C_A T_F.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
import re

from exact import RatE, AlphaRat, poly_from_D, pdivmod
import integrals as I

TOPV = ("V_137", "V_141")
QQG, GGG, GGGG = "V_74", "V_36", "V_37"


# ============================================================================= scalars
# Scal: dict key (alpha_power, D_power, (n1..n5)) -> Fraction ; n_i = numerator powers of D_i (negative: denominators)
def s_mul(a, b):
    out = {}
    for (ap, dp, n), x in a.items():
        for (bp, ep, m), y in b.items():
            k = (ap + bp, dp + ep, tuple(i + j for i, j in zip(n, m)))
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v}


def s_add(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}


Z5 = (0, 0, 0, 0, 0)
S_ONE = {(0, 0, Z5): Fr(1)}
S_D = {(0, 1, Z5): Fr(1)}


def s_const(c):
    return {(0, 0, Z5): Fr(c)} if c else {}


def s_from_dot(dp):
    return {(0, 0, m): v for m, v in dp.items()}


@lru_cache(maxsize=None)
def dot(u, v):
    return tuple(sorted(I.dot_D(u, v).items()))


def s_dot(u, v):
    return s_from_dot(dict(dot(u, v)))


# ============================================================================= traces
@lru_cache(maxsize=None)
def trace_vectors(vs):
    """Tr(v1slash ... vnslash) in D dims, Tr 1 = 4 -> Scal"""
    n = len(vs)
    if n == 0:
        return s_const(4)
    if n % 2:
        return {}
    out = {}
    a = vs[0]
    for j in range(1, n):
        sign = 1 if j % 2 == 1 else -1
        rest = vs[1:j] + vs[j + 1:]
        out = s_add(out, s_mul(s_dot(a, vs[j]), trace_vectors(rest)), sign)
    return out


def contract_pair(X):
    """gamma^r X gamma_r for slot list X -> list of (Scal, slots)"""
    if not X:
        return [(S_D, [])]
    x1, Xr = X[0], X[1:]
    out = [(s_const(2), Xr + [x1])]
    for c, sl in contract_pair(Xr):
        out.append((s_mul(c, s_const(-1)), [x1] + sl))
    return out


def trace_slots(slots):
    """slots: ('v', vec) or ('i', name); every index name appears twice inside the trace -> Scal"""
    names = [s[1] for s in slots if s[0] == "i"]
    if not names:
        return trace_vectors(tuple(s[1] for s in slots))
    r = names[0]
    i = next(j for j, s in enumerate(slots) if s == ("i", r))
    rot = slots[i:] + slots[:i]                     # cyclic: gamma^r first
    j = next(j for j in range(1, len(rot)) if rot[j] == ("i", r))
    X, Y = rot[1:j], rot[j + 1:]
    out = {}
    for c, sl in contract_pair(X):
        out = s_add(out, s_mul(c, trace_slots(sl + Y)))
    return out


# ============================================================================= tensors and contraction
def contract(coef, slots, tensors):
    """coef Scal, trace slots, tensors list of ('g', i, j) / ('v', vec, i); all indices paired -> Scal"""
    slots = list(slots)
    tensors = list(tensors)
    while tensors:
        t = tensors.pop()
        if t[0] == "g":
            i, j = t[1], t[2]
            if i == j:
                coef = s_mul(coef, S_D)
                continue
            # rename j -> i everywhere else (j occurs exactly once more)
            done = False
            for k, s in enumerate(slots):
                if s == ("i", j):
                    slots[k] = ("i", i)
                    done = True
                    break
            if not done:
                for k, u in enumerate(tensors):
                    if u[0] == "g" and (u[1] == j or u[2] == j):
                        tensors[k] = ("g", i if u[1] == j else u[1], i if u[2] == j else u[2])
                        done = True
                        break
                    if u[0] == "v" and u[2] == j:
                        tensors[k] = ("v", u[1], i)
                        done = True
                        break
            if not done:
                raise ValueError("dangling index %s" % j)
        else:
            vec, i = t[1], t[2]
            done = False
            for k, s in enumerate(slots):
                if s == ("i", i):
                    slots[k] = ("v", vec)
                    done = True
                    break
            if not done:
                for k, u in enumerate(tensors):
                    if u[0] == "v" and u[2] == i:
                        tensors.pop(k)
                        coef = s_mul(coef, s_dot(vec, u[1]))
                        done = True
                        break
                    if u[0] == "g" and (u[1] == i or u[2] == i):
                        other = u[2] if u[1] == i else u[1]
                        tensors[k] = ("v", vec, other)
                        done = True
                        break
            if not done:
                raise ValueError("dangling index %s" % i)
    if slots:
        coef = s_mul(coef, trace_slots(slots))
    return coef


# ============================================================================= colour (exact SU(N))
def _ctr_reduce(terms, N):
    """terms: list of (coef complex Fraction pair, [trace lists]) ; contract repeated adjoint labels with
    Tr(A T^a B T^a) = 1/2 Tr A Tr B - 1/(2N) Tr(AB),  Tr(A T^a) Tr(B T^a) = 1/2 Tr(AB) - 1/(2N) Tr A Tr B"""
    N = Fr(N)
    out = []
    stack = list(terms)
    while stack:
        (cr, ci), trs = stack.pop()
        trs = [t for t in trs]
        if any(len(t) == 1 for t in trs):
            continue
        lab = None
        for ti, t in enumerate(trs):
            for x in t:
                lab = x
                break
            if lab is not None:
                break
        if lab is None:
            val = N ** len(trs)
            out.append((cr * val, ci * val))
            continue
        locs = [(ti, j) for ti, t in enumerate(trs) for j, x in enumerate(t) if x == lab]
        assert len(locs) == 2, (lab, trs)
        (t1, j1), (t2, j2) = locs
        if t1 == t2:
            t = trs[t1]
            rot = t[j1:] + t[:j1]
            k = rot.index(lab, 1)
            A, B = rot[1:k], rot[k + 1:]
            rest = [x for i, x in enumerate(trs) if i != t1]
            stack.append(((cr / 2, ci / 2), rest + [A, B]))
            stack.append(((-cr / (2 * N), -ci / (2 * N)), rest + [A + B]))
        else:
            ta, tb = trs[t1], trs[t2]
            ra = ta[j1 + 1:] + ta[:j1]      # Tr(T^a A) = Tr(A T^a): A = ra
            rb = tb[j2 + 1:] + tb[:j2]
            rest = [x for i, x in enumerate(trs) if i not in (t1, t2)]
            stack.append(((cr / 2, ci / 2), rest + [ra + rb]))
            stack.append(((-cr / (2 * N), -ci / (2 * N)), rest + [ra, rb]))
    re_ = sum((x for x, _ in out), Fr(0))
    im_ = sum((y for _, y in out), Fr(0))
    return re_, im_


def colour_value(quark_trace, fvertices, N):
    """delta^{ab}-normalised colour: Tr(T^{c..}) of the quark loop times prod f^{c1 c2 c3} at g g g vertices,
    with the two external labels identified; divided by N^2 - 1.  f^{abc} = -2i [Tr(abc) - Tr(acb)]."""
    terms = [((Fr(1), Fr(0)), [list(quark_trace)])]
    for (a, b, c) in fvertices:
        new = []
        for (cr, ci), trs in terms:
            # (cr + i ci) * (-2i) = 2 ci - 2i cr
            new.append(((2 * ci, -2 * cr), trs + [[a, b, c]]))
            new.append(((-2 * ci, 2 * cr), trs + [[a, c, b]]))
        terms = new
    re_, im_ = _ctr_reduce(terms, N)
    d = Fr(N * N - 1)
    return re_ / d, im_ / d


def colour_decompose(quark_trace, fvertices):
    """exact x, y (Gaussian rationals) with colour = x C_F T_F + y C_A T_F for every N; checked at N = 2..5"""
    vals = {N: colour_value(quark_trace, fvertices, N) for N in (2, 3, 4, 5)}
    cf = lambda N: Fr(N * N - 1, 4 * N)
    ca = lambda N: Fr(N, 2)
    sol = []
    for part in (0, 1):
        v2, v3 = vals[2][part], vals[3][part]
        # x cf2 + y ca2 = v2 ; x cf3 + y ca3 = v3
        det = cf(2) * ca(3) - cf(3) * ca(2)
        x = (v2 * ca(3) - v3 * ca(2)) / det
        y = (cf(2) * v3 - cf(3) * v2) / det
        sol.append((x, y))
    x = (sol[0][0], sol[1][0])
    y = (sol[0][1], sol[1][1])
    resid = max(abs(x[p] * cf(N) + y[p] * ca(N) - vals[N][p]) for N in (4, 5) for p in (0, 1))
    if resid:
        raise ValueError("colour not of the form x C_F T_F + y C_A T_F")
    return {"x_CF_TF": x, "y_CA_TF": y, "SU3": vals[3], "SU2": vals[2], "SU4": vals[4], "SU5": vals[5]}


# ============================================================================= native route -> block
def autg(weight):
    m = re.search(r"AutG\((\d+)\)", weight)
    return int(m.group(1))


def block(route):
    """structure of the self-energy block of a native current self-energy route"""
    q_v = route["external_vertices"][0]
    assert route["external_vertices"][1] == q_v
    top = {int(v) for v, n in route["vertices"].items() if n in TOPV}
    se = {int(v) for v in route["vertices"]} - top - {q_v}
    ein = [e for e in route["edges"] if e["pdg"] == 21 and {e["source"], e["target"]} & {q_v}
           and ({e["source"], e["target"]} & se)]
    eout = [e for e in route["edges"] if e["pdg"] == 21 and ({e["source"], e["target"]} & top)
            and ({e["source"], e["target"]} & se)]
    assert len(ein) == 1 and len(eout) == 1
    ein, eout = ein[0], eout[0]
    vin = ein["source"] if ein["source"] in se else ein["target"]
    vout = eout["source"] if eout["source"] in se else eout["target"]
    inside = [e for e in route["edges"] if e["source"] in se and e["target"] in se]
    return {"se": se, "vin": vin, "vout": vout, "ein": ein, "eout": eout, "inside": inside, "q_vertex": q_v}


def q_of(coeff):
    """momentum of a native edge in the block as (c_k1, c_k2, c_q); external part must be a multiple of p1+p2"""
    k1, k2, p1, p2, p3, p4 = coeff
    assert p1 == p2 and p3 == 0 and p4 == 0, coeff
    return (k1, k2, p1)


FAMILY = {(1, 0, 0): 0, (1, 0, -1): 1, (0, 1, 0): 2, (0, 1, -1): 3, (1, -1, 0): 4}


def family_maps(mom_list):
    """all unimodular maps (k1, k2) -> (k, l) (+ q shifts) sending every momentum to +- a family momentum"""
    sols = []
    R = (-1, 0, 1)
    for a, b, c, d in product(R, R, R, R):
        if a * d - b * c not in (1, -1):
            continue
        for e, f in product(R, R):
            # k1 = a k + b l + e q ; k2 = c k + d l + f q
            def tr(m):
                x, y, z = m
                return (x * a + y * c, x * b + y * d, x * e + y * f + z)
            ok = True
            for m in mom_list:
                v = tr(m)
                if v not in FAMILY and tuple(-t for t in v) not in FAMILY:
                    ok = False
                    break
            if ok:
                sols.append((a, b, c, d, e, f))
    return sols


def apply_map(mp, m):
    a, b, c, d, e, f = mp
    x, y, z = m
    return (x * a + y * c, x * b + y * d, x * e + y * f + z)


def prop_index(v):
    if v in FAMILY:
        return FAMILY[v]
    return FAMILY[tuple(-t for t in v)]


def neg(v):
    return tuple(-t for t in v)


def vsub(u, v):
    return tuple(x - y for x, y in zip(u, v))


def vertex_kind(route, v, name):
    """flavour-blind vertex name: every light-quark q qbar g vertex (V_74 for d, other names for u, s, c, b
    in the five-flavour inventory) is mapped to QQG"""
    if name in (QQG, GGG, "V_37", "V_35") + TOPV:
        return name
    legs = sorted(abs(e["pdg"]) for e in route["edges"] if v in (e["source"], e["target"]))
    if len(legs) == 3 and legs[2] == 21 and legs[0] == legs[1] and 1 <= legs[0] <= 5:
        return QQG
    raise ValueError("unknown vertex %s" % name)


class Graph:
    """integrand of i Pi_{mu nu}^{ab} for one native route (or a hand-built one-loop graph)"""

    def __init__(self, route, mapping=None):
        self.name = route.get("name")
        self.id = route.get("id")
        B = block(route)
        self.block = B
        self.autg = autg(route["weight"])
        self.scaleless = B["vin"] == B["vout"]
        if self.scaleless:
            return
        moms = {e["edge"]: q_of(e["coeff"]) for e in B["inside"]}
        sols = family_maps(list(moms.values()))
        if not sols:
            raise ValueError("no family map for %s" % self.name)
        self.maps = sols
        mp = sols[0] if mapping is None else mapping
        self.mapping = mp
        self.mom = {k: apply_map(mp, v) for k, v in moms.items()}
        # external: q flows into vin and out of vout
        self.edges = {e["edge"]: e for e in B["inside"]}
        self.vtype = {int(v): vertex_kind(route, int(v), n) for v, n in route["vertices"].items()}
        self.ein, self.eout = B["ein"], B["eout"]
        loops = [f for f in route["fermions"] if not f["external"]]
        self.nloops = len(loops)
        self.qloops = loops

    # ----------------------------------------------------------------- building blocks
    def legs(self, v):
        """gluon legs at vertex v: (index name, colour label, incoming momentum)"""
        out = []
        for eid, e in sorted(self.edges.items()):
            if e["pdg"] != 21:
                continue
            P = self.mom[eid]
            if e["target"] == v:
                out.append(("g%d%s" % (eid, "t"), "c%d" % eid, P))
            if e["source"] == v:
                out.append(("g%d%s" % (eid, "s"), "c%d" % eid, neg(P)))
        if v == self.block["vin"]:
            out.append(("mu", "ext", (0, 0, 1)))
        if v == self.block["vout"]:
            out.append(("nu", "ext", (0, 0, -1)))
        return out

    def quark_cycle(self):
        """vertices and edges along the fermion flow of the (single) closed light loop"""
        assert self.nloops == 1
        eids = [e for e in self.edges if self.edges[e]["pdg"] != 21]
        flow = {}
        for eid in eids:
            e = self.edges[eid]
            s, t = (e["source"], e["target"]) if e["pdg"] > 0 else (e["target"], e["source"])
            P = self.mom[eid] if e["pdg"] > 0 else neg(self.mom[eid])
            flow[s] = (t, eid, P)
        start = min(flow)
        seq = []
        v = start
        while True:
            t, eid, P = flow[v]
            seq.append((v, eid, P))
            v = t
            if v == start:
                break
        assert len(seq) == len(eids)
        return seq

    def terms(self, proj, alpha_terms=True):
        """list of (phase power of i, Scal coefficient, slots, tensors, prop powers) before contraction"""
        # quark loop
        seq = self.quark_cycle()
        n = len(seq)
        # Dirac string against the flow: Tr[ G(v0) S(e_{n-1}) G(v_{n-1}) ... G(v1) S(e0) ]
        slots = []
        colour_tr = []
        vfac = 0       # powers of i
        props = [0] * 5
        order = [seq[0][0]] + [seq[j][0] for j in range(n - 1, 0, -1)]
        edges_rev = [seq[n - 1]] + [seq[j - 1] for j in range(n - 1, 0, -1)]
        for idx in range(n):
            v = order[idx]
            legs = [l for l in self.legs(v)]
            assert self.vtype[v] == QQG and len(legs) == 1, (v, legs)
            slots.append(("i", legs[0][0]))
            colour_tr.append(legs[0][1])
            vfac += 1                                   # i gamma
            vv, eid, P = edges_rev[idx]
            slots.append(("v", P))
            vfac += 1                                   # i pslash / p^2
            props[prop_index(P)] += 1
        # gluon propagators
        gprops = []
        for eid, e in sorted(self.edges.items()):
            if e["pdg"] != 21:
                continue
            P = self.mom[eid]
            props[prop_index(P)] += 1
            vfac += 3                                   # -i = i^3
            gprops.append((("g%ds" % eid), ("g%dt" % eid), P))
        # g g g vertices
        gggs = [v for v in sorted(self.block["se"]) if self.vtype[v] == GGG]
        fverts = []
        vertex_alts = []
        for v in gggs:
            L = self.legs(v)
            assert len(L) == 3
            (i1, c1, p1), (i2, c2, p2), (i3, c3, p3) = L
            fverts.append((c1, c2, c3))
            vertex_alts.append([
                (S_ONE, [("g", i1, i2), ("v", vsub(p1, p2), i3)]),
                (S_ONE, [("g", i2, i3), ("v", vsub(p2, p3), i1)]),
                (S_ONE, [("g", i3, i1), ("v", vsub(p3, p1), i2)]),
            ])
        prop_alts = []
        for (i1, i2, P) in gprops:
            alts = [(S_ONE, [("g", i1, i2)])]
            if alpha_terms:
                pi = prop_index(P)
                n_ = [0] * 5
                n_[pi] = -1
                alts.append(({(1, 0, tuple(n_)): Fr(-1)}, [("v", P, i1), ("v", P, i2)]))
            prop_alts.append(alts)
        if proj == "g":
            ext = [("g", "mu", "nu")]
        else:
            ext = [("v", (0, 0, 1), "mu"), ("v", (0, 0, 1), "nu")]
        self._colour = (colour_tr, fverts)
        self._vfac = vfac
        self._props = props
        out = []
        for combo in product(*(vertex_alts + prop_alts)):
            coef = S_ONE
            tens = list(ext)
            for c, t in combo:
                coef = s_mul(coef, c)
                tens += t
            out.append((coef, slots, tens))
        return out

    def projection(self, proj, alpha_terms=True):
        """Scal of the contracted integrand numerator for P_g or P_q (without phases and propagators)"""
        tot = {}
        for coef, slots, tens in self.terms(proj, alpha_terms):
            tot = s_add(tot, contract(coef, list(slots), list(tens)))
        return tot

    def colour(self):
        if not hasattr(self, "_colour"):
            self.terms("g")
        return colour_decompose(*self._colour)

    def overall_phase(self):
        """Gaussian-integer phase: (-1)^loops / AutG * i^{vfac} * (i m)^2 measure / i (from i Pi)"""
        if not hasattr(self, "_vfac"):
            self.terms("g")
        p = (self._vfac + 2 - 1) % 4                   # measure i^2, divide by i
        ph = [(1, 0), (0, 1), (-1, 0), (0, -1)][p]
        s = Fr((-1) ** self.nloops, self.autg)
        return (ph[0] * s, ph[1] * s)


def reduce_scal(scal, props):
    """sum_{keys} c alpha^a D^d prod D_i^{n_i} / prod D_i^{props_i}  ->  {alpha: (c_P RatE, c_U RatE)}"""
    groups = {}
    for (ap, dp, nn), c in scal.items():
        a = tuple(p - x for p, x in zip(props, nn))
        key = (ap, a)
        pd = groups.setdefault(key, {})
        pd[dp] = pd.get(dp, 0) + c
    out = {}
    for (ap, a), pd in groups.items():
        polyD = tuple(Fr(pd.get(i, 0)) for i in range(max(pd) + 1))
        coefE = RatE(poly_from_D(polyD))
        g = I.G(a)
        if not g:
            continue
        cP, cU = I.to_masters(g)
        P0, U0 = out.get(ap, (RatE(()), RatE(())))
        out[ap] = (P0 + coefE * cP, U0 + coefE * cU)
    return out


def form_factors(graph, alpha_terms=True):
    """exact colour-stripped Pi_T, Pi_L in units of m^2 G_M (no Feynman-rule phase):
    {alpha_power: (c_P, c_U)} each.  The graph value is phase * colour * form factor (graph.overall_phase())."""
    Pg = reduce_scal(graph.projection("g", alpha_terms), graph._props)
    Pq = reduce_scal(graph.projection("q", alpha_terms), graph._props)
    D1 = RatE((Fr(3), Fr(-2)))           # D - 1
    PiL, PiT = {}, {}
    for ap in set(Pg) | set(Pq):
        gP, gU = Pg.get(ap, (RatE(()), RatE(())))
        qP, qU = Pq.get(ap, (RatE(()), RatE(())))
        PiL[ap] = (qP, qU)
        PiT[ap] = ((gP - qP) / D1, (gU - qU) / D1)
    clean = lambda d: {k: v for k, v in d.items() if not (v[0].iszero() and v[1].iszero())}
    return clean(PiT), clean(PiL)


def colour_phase(graph):
    """phase * colour components as Gaussian rationals: {'CF_TF': (re, im), 'CA_TF': (re, im), 'full_SU3': (re, im)}
    per unit C_F T_F / C_A T_F coefficient x, y and the SU(3) value; the product with the real form factor must be
    real for every component (checked)."""
    ph = graph.overall_phase()
    col = graph.colour()
    def m(z):
        return (ph[0] * z[0] - ph[1] * z[1], ph[0] * z[1] + ph[1] * z[0])
    out = {"x_CF_TF": m(col["x_CF_TF"]), "y_CA_TF": m(col["y_CA_TF"]), "SU3": m(col["SU3"])}
    for k, v in out.items():
        if v[1] != 0:
            raise ValueError("%s: complex colour x phase %s for %s" % (graph.name, v, k))
    return out, col, ph
