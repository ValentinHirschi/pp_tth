"""Native route -> exact bubble-dressed one-loop host form (route 1, standard library only).

Feynman rules (Peskin-Schroeder, g_s = 1, Feynman gauge, iM = product of the factors below):
  q q g        i gamma^mu T^a_{ij}             (i outgoing, j incoming along the fermion flow)
  g g g        f^{abc} [g^{mn}(k-p)^r + g^{nr}(p-q)^m + g^{rm}(q-k)^n]     all momenta incoming, legs (a,m,k),(b,n,p),(c,r,q)
  gh gh g      -f^{abc} p^m                    a outgoing ghost, b gluon, c incoming ghost, p outgoing ghost momentum
  g g g g      -i [f^{abe}f^{cde}(g^{mr}g^{ns} - g^{ms}g^{nr}) + f^{ace}f^{bde}(g^{mn}g^{rs} - g^{ms}g^{nr})
                   + f^{ade}f^{bce}(g^{mn}g^{rs} - g^{mr}g^{ns})]
  propagators  gluon -i g^{mn} delta^{ab}/P^2 = i g^{mn}/(-P^2),  ghost i/P^2 = -i/(-P^2),  quark i Pslash/P^2 = -i Pslash/(-P^2)
  loops        int d^Dk/(2 pi)^D = (i/(16 pi^2)) (4 pi)^eps int d^Dk/(i pi^{D/2}); the raw measure keeps (mu^2)^eps and
               drops (4 pi)^eps.  Route weight: InternalFermionLoopSign and 1/AutG (ExternalFermionOrderingSign is common
               with the Born and drops out of <B|M>).
Phases (powers of i) are collected separately from the real exact algebra.

The top line, the Higgs and the s-channel gluon propagator attached to the top line (the "cut" edge) are common with
the Born diagram on the same side and are evaluated numerically (kinematics.py).  The incoming block becomes
  gg     a polynomial in e1, e2 (polarisations of p1, p2) and j (cut index; numerically j = (-i/s) J)
  qqbar  F = Tr[Gamma^r p1slash gamma_r p2slash] / Tr[(i gamma^r) p1slash gamma_r p2slash]   (on-shell projector)
The bubble is integrated first as a stand-alone self-energy X(K) (K the dressed momentum, Y = -K^2):
  gluon a Y g + b K K,  ghost a Y,  quark a Kslash,   all times Y^{-eps};
the dressed line enters the host with numerator a g (metric part, power 1+eps), b K K (longitudinal part, 2+eps),
a (ghost, 1+eps), -a Kslash (quark, 1+eps; Kslash^3 = -Y Kslash).
"""
from fractions import Fraction as Fr

from exact import Form, RF, P_ONE
from tensor import contract, s_mul, s_add, s_dot, mono_mul, pair
from loopint import integrate, YP
import colour as C

NAMES = ["k", "l", "p1", "p2", "pt", "ptb"]
GH = 9000005


def mom(coeff):
    return {n: Fr(c) for n, c in zip(NAMES, coeff) if c}


def vlin(*vs):
    out = {}
    for c, v in vs:
        for k, x in v.items():
            out[k] = out.get(k, 0) + Fr(c) * x
    return {k: x for k, x in out.items() if x != 0}


def neg(v):
    return {k: -x for k, x in v.items()}


def field(pdg):
    a = abs(pdg)
    if a == 21:
        return "g"
    if a == GH:
        return "gh"
    if 1 <= a <= 5:
        return "q"
    if a == 6:
        return "t"
    if a == 25:
        return "H"
    raise ValueError(pdg)


def parse_weight(w):
    sign, aut, ext = 1, 1, 1
    for part in w.replace("/", "*/").split("*"):
        part = part.strip()
        if part.startswith("InternalFermionLoopSign("):
            sign *= int(part[len("InternalFermionLoopSign("):-1])
        elif part.startswith("ExternalFermionOrderingSign("):
            ext *= int(part[len("ExternalFermionOrderingSign("):-1])
        elif part.startswith("/AutG("):
            aut *= int(part[len("/AutG("):-1])
        elif part:
            raise ValueError("weight %s" % w)
    return sign, aut, ext


def idx(e, v):
    return ("ix", e, v)


def col(e):
    return ("c", e)


class Route:
    def __init__(self, r, channel):
        self.r, self.channel = r, channel
        self.id, self.name = r["id"], r["name"]
        self.vlabel = {int(k): v for k, v in r["vertices"].items()}
        self.edges = {}
        for e in r["edges"]:
            self.edges[e["edge"]] = dict(e=e["edge"], src=e["source"], tgt=e["target"], pdg=e["pdg"], P=mom(e["coeff"]),
                                         f=field(e["pdg"]), mass=e["mass"])
        ev = r["external_vertices"]
        fl = ["g", "g"] if channel == "gg" else ["q", "q"]
        self.ext = {"p1": (ev[0], fl[0], {"p1": Fr(1)}), "p2": (ev[1], fl[1], {"p2": Fr(1)}),
                    "pt": (ev[2], "t", {"pt": Fr(-1)}), "ptb": (ev[3], "t", {"ptb": Fr(-1)}),
                    "pH": (ev[4], "H", {"p1": Fr(-1), "p2": Fr(-1), "pt": Fr(1), "ptb": Fr(1)})}
        self.sign, self.aut, self.extsign = parse_weight(r["weight"])
        self.h_next_to = "t" if ev[4] == ev[2] else ("tb" if ev[4] == ev[3] else None)
        assert self.h_next_to is not None

    def legs(self, v):
        """(kind, id, field, incoming momentum, flow) ; flow 'in'/'out' for fermions and ghosts (along the arrow)"""
        out = []
        for e in self.edges.values():
            fwd = e["pdg"] > 0
            if e["src"] == v:
                out.append(("e", e["e"], e["f"], neg(e["P"]), "out" if fwd else "in"))
            if e["tgt"] == v:
                out.append(("e", e["e"], e["f"], dict(e["P"]), "in" if fwd else "out"))
        for name, (vv, f, p) in self.ext.items():
            if vv == v:
                fl = None
                if f == "q":
                    fl = "in" if name == "p1" else "out"
                out.append(("x", name, f, dict(p), fl))
        return out

    def top_vertices(self):
        tv = set()
        for e in self.edges.values():
            if e["f"] == "t":
                tv |= {e["src"], e["tgt"]}
        for name, (vv, f, p) in self.ext.items():
            if f in ("t", "H"):
                tv.add(vv)
        return tv

    def cut(self):
        tv = self.top_vertices()
        c = [e for e in self.edges.values() if e["f"] == "g" and ((e["src"] in tv) != (e["tgt"] in tv))]
        assert len(c) == 1
        e = c[0]
        return e, (e["tgt"] if e["src"] in tv else e["src"])

    def incoming_block(self):
        tv = self.top_vertices()
        ce, vin = self.cut()
        verts = set(self.vlabel) - tv
        edges = [e for e in self.edges.values() if e["src"] in verts and e["tgt"] in verts]
        return verts, edges, ce, vin

    def bubble(self):
        verts, edges, _, _ = self.incoming_block()
        loop = [e for e in edges if e["P"].get("k", 0) or e["P"].get("l", 0)]
        found = []
        for i, a in enumerate(loop):
            for b in loop[i + 1:]:
                if {a["src"], a["tgt"]} != {b["src"], b["tgt"]} or a["src"] == a["tgt"]:
                    continue
                if a["mass"] != "zero" or b["mass"] != "zero":
                    continue
                u, v = a["src"], a["tgt"]
                ou = [l for l in self.legs(u) if not (l[0] == "e" and l[1] in (a["e"], b["e"]))]
                ov = [l for l in self.legs(v) if not (l[0] == "e" and l[1] in (a["e"], b["e"]))]
                if len(ou) != 1 or len(ov) != 1 or ou[0][0] != "e" or ov[0][0] != "e":
                    continue
                eu, evv = self.edges[ou[0][1]], self.edges[ov[0][1]]
                if eu["P"] != evv["P"] and eu["P"] != neg(evv["P"]):
                    continue
                found.append((a, b, u, v, eu, evv))
        assert len(found) == 1, (self.name, len(found))
        a, b, u, v, eu, evv = found[0]
        # content
        fs = sorted([a["f"], b["f"]])
        if fs == ["g", "g"]:
            kind, content = "g", "gluon loop"
        elif fs == ["gh", "gh"]:
            kind, content = "g", "ghost loop"
        elif fs == ["q", "q"]:
            kind, content = "g", "light-quark loop"
        elif fs == ["g", "gh"]:
            kind, content = "gh", "ghost self-energy"
        elif fs == ["g", "q"]:
            kind, content = "q", "light-quark self-energy"
        else:
            raise ValueError(fs)
        if kind == "q":
            # u = vertex where the fermion flow enters the bubble
            lu = [l for l in self.legs(u) if l[0] == "e" and l[1] == eu["e"]][0]
            if lu[4] != "in":
                u, v, eu, evv = v, u, evv, eu
        return dict(a=a, b=b, u=u, v=v, eu=eu, ev=evv, kind=kind, content=content)


# ====================================================================== vertex rules
def vertex_rule(legs, idxmap, colmap):
    """legs: (kind, id, field, p_in, flow).  Returns (phase, options, fixed colour, gamma index)
    options: list of (coef, lorentz factors, colour-key tensors)"""
    fs = sorted(l[2] for l in legs)
    key = lambda l: (l[0], l[1])
    if fs == ["g", "g", "g"]:
        (a, ia, ka), (b, ib, kb), (c, ic, kc) = [(colmap[key(l)], idxmap[key(l)], l[3]) for l in legs]
        opts = [(Fr(1), [("g", ia, ib), ("v", vlin((1, ka), (-1, kb)), ic)], ()),
                (Fr(1), [("g", ib, ic), ("v", vlin((1, kb), (-1, kc)), ia)], ()),
                (Fr(1), [("g", ic, ia), ("v", vlin((1, kc), (-1, ka)), ib)], ())]
        return 0, opts, [("f", a, b, c)], None
    if fs == ["g", "gh", "gh"]:
        lo = [l for l in legs if l[2] == "gh" and l[4] == "out"][0]
        li = [l for l in legs if l[2] == "gh" and l[4] == "in"][0]
        lg = [l for l in legs if l[2] == "g"][0]
        return 0, [(Fr(-1), [("v", neg(lo[3]), idxmap[key(lg)])], ())], \
            [("f", colmap[key(lo)], colmap[key(lg)], colmap[key(li)])], None
    if fs == ["g", "q", "q"]:
        lo = [l for l in legs if l[2] == "q" and l[4] == "out"][0]
        li = [l for l in legs if l[2] == "q" and l[4] == "in"][0]
        lg = [l for l in legs if l[2] == "g"][0]
        return 1, [(Fr(1), [], ())], [("T", colmap[key(lg)], colmap[key(lo)], colmap[key(li)])], idxmap[key(lg)]
    if fs == ["g", "g", "g", "g"]:
        (a, m), (b, n), (c, r), (d, s) = [(colmap[key(l)], idxmap[key(l)]) for l in legs]
        e = ("c4", a, b, c, d)
        opts = []
        for cn, gs in [((("f", a, b, e), ("f", c, d, e)), [(1, m, r, n, s), (-1, m, s, n, r)]),
                       ((("f", a, c, e), ("f", b, d, e)), [(1, m, n, r, s), (-1, m, s, n, r)]),
                       ((("f", a, d, e), ("f", b, c, e)), [(1, m, n, r, s), (-1, m, r, n, s)])]:
            for sg, i1, i2, i3, i4 in gs:
                opts.append((Fr(sg), [("g", i1, i2), ("g", i3, i4)], cn))
        return -1, opts, [], None
    raise ValueError("vertex with fields %s" % fs)


def assemble(route, verts, edges, dressed, extvec, chain_spec):
    """Integrand of a block.
    verts, edges: vertices and internal propagator edges of the block (edges listed in `dressed` excluded);
    dressed: None or dict(h1, h2, eu, ev, numer) where numer is ('g',), ('L', Kvec), ('gh',), ('q', Kvec, coef);
    extvec: dict (kind, id) -> vector (dict) contracted with that leg's Lorentz index;
    chain_spec: None, ('open', start_leg, end_leg) (open fermion string, returned as slot list), or ('loop',)
    Returns dict(terms=[(coef, factors, ckey)], slots_by_term, phase, colour, ytree)."""
    idxmap, colmap = {}, {}
    vleg = {}
    for v in verts:
        L = route.legs(v)
        vleg[v] = L
        for l in L:
            k = (l[0], l[1])
            if l[0] == "e":
                idxmap[(v,) + k] = idx(l[1], v)
                colmap[(v,) + k] = col(l[1])
            else:
                idxmap[(v,) + k] = ("xi", l[1])
                colmap[(v,) + k] = ("cx", l[1])
    terms = [(Fr(1), [], ())]
    phase = 0
    fixed_col = []
    gam = {}
    for v in sorted(verts):
        im = {(l[0], l[1]): idxmap[(v, l[0], l[1])] for l in vleg[v]}
        cm = {(l[0], l[1]): colmap[(v, l[0], l[1])] for l in vleg[v]}
        ph, opts, fc, g = vertex_rule(vleg[v], im, cm)
        phase += ph
        fixed_col += fc
        if g is not None:
            gam[v] = g
        terms = [(c0 * c1, f0 + f1, k0 + k1) for c0, f0, k0 in terms for c1, f1, k1 in opts if c0 * c1 != 0]
    # external vectors
    extra = []
    for v in verts:
        for l in vleg[v]:
            k = (l[0], l[1])
            if k in extvec:
                extra.append(("v", extvec[k], idxmap[(v,) + k]))
    # propagators
    ytree = 0
    props = []
    for e in edges:
        a, b = idx(e["e"], e["src"]), idx(e["e"], e["tgt"])
        if e["f"] == "g":
            phase += 1
            extra.append(("g", a, b))
        elif e["f"] in ("gh", "q"):
            phase -= 1
        else:
            raise ValueError(e["f"])
        if e["P"].get("k", 0) or e["P"].get("l", 0) or e["P"].get("K", 0) or e["P"].get("L", 0):
            props.append(e)
        else:
            ytree -= 1          # 1/(-P^2) with P^2 = s for the loop-independent s-channel edges
    if dressed:
        h1, h2 = dressed["h1"], dressed["h2"]
        a, b = idx(dressed["eu"]["e"], h1), idx(dressed["ev"]["e"], h2)
        nm = dressed["numer"]
        if nm[0] == "g":
            extra.append(("g", a, b))
        elif nm[0] == "L":
            extra += [("v", nm[1], a), ("v", nm[1], b)]
    terms = [(c, f + extra, k) for c, f, k in terms]
    # fermion string
    slots = None
    if chain_spec is not None:
        slots = fermion_slots(route, verts, edges, dressed, gam, chain_spec)
    return dict(terms=terms, slots=slots, phase=phase, colour=fixed_col, ytree=ytree, props=props)


def fermion_slots(route, verts, edges, dressed, gam, spec):
    """walk the light-quark line along the fermion flow; return slots in matrix order (against the flow)"""
    eset = {e["e"]: e for e in edges}
    items = []
    if spec[0] == "open":
        v = spec[1]
    else:
        v = sorted(v for v in verts if v in gam)[0]
    start = v
    seen = 0
    while True:
        items.append(("i", gam[v]))
        outs = [l for l in route.legs(v) if l[2] == "q" and l[4] == "out"]
        assert len(outs) == 1
        l = outs[0]
        if l[0] == "x":
            assert spec[0] == "open"
            break
        e = l[1]
        if dressed and e in (dressed["eu"]["e"], dressed["ev"]["e"]) and v in (dressed["h1"], dressed["h2"]):
            nm = dressed["numer"]
            assert nm[0] == "q"
            items.append(("v", nm[1]))
            nxt = dressed["h2"] if v == dressed["h1"] else dressed["h1"]
        else:
            ed = eset[e]
            P = ed["P"] if ed["pdg"] > 0 else neg(ed["P"])       # momentum along the flow
            items.append(("v", P))
            nxt = ed["tgt"] if ed["src"] == v else ed["src"]
        v = nxt
        seen += 1
        if spec[0] == "loop" and v == start:
            break
        if spec[0] == "open" and v not in verts:
            raise ValueError("chain left the block")
        assert seen < 20
    return list(reversed(items))


# ====================================================================== change of loop variables
def change_variables(route, bub):
    """new loop momenta: K = momentum of the outer edge eu flowing into u, L = momentum of bubble edge a (src->tgt)"""
    eu, u = bub["eu"], bub["u"]
    K = dict(eu["P"]) if eu["tgt"] == u else neg(eu["P"])
    Lv = dict(bub["a"]["P"])
    a = [K.get("k", 0), K.get("l", 0)]
    b = [Lv.get("k", 0), Lv.get("l", 0)]
    det = a[0] * b[1] - a[1] * b[0]
    assert det in (1, -1), det
    # [K - extK ; L - extL] = M [k ; l],  M = [[a0, a1], [b0, b1]]
    inv = [[b[1] / det, -a[1] / det], [-b[0] / det, a[0] / det]]
    extK = {n: x for n, x in K.items() if n not in ("k", "l")}
    extL = {n: x for n, x in Lv.items() if n not in ("k", "l")}
    kexpr = vlin((inv[0][0], {"K": 1}), (-inv[0][0], extK), (inv[0][1], {"L": 1}), (-inv[0][1], extL))
    lexpr = vlin((inv[1][0], {"K": 1}), (-inv[1][0], extK), (inv[1][1], {"L": 1}), (-inv[1][1], extL))

    def sub(P):
        return vlin((P.get("k", 0), kexpr), (P.get("l", 0), lexpr), (1, {n: x for n, x in P.items() if n not in ("k", "l")}))
    for e in route.edges.values():
        e["P"] = sub(e["P"])
    return K


# ====================================================================== one graph
def onshell_gg(p):
    bad = {("p1", "p1"), ("p2", "p2"), ("e1", "p1"), ("e2", "p2")}
    return {m: c for m, c in p.items() if not any(k in bad for k, n in m)}


def onshell_qq(p):
    bad = {("p1", "p1"), ("p2", "p2")}
    return {m: c for m, c in p.items() if not any(k in bad for k, n in m)}


def canon_host(res):
    """p1.p2 -> -Y/2 in host results"""
    out = {}
    for m, f in res.items():
        n12 = dict(m).get(("p1", "p2"), 0)
        rest = tuple((k, n) for k, n in m if k != ("p1", "p2"))
        f2 = f * (Fr(-1, 2) ** n12)
        mm = mono_mul(rest, ((YP, n12),) if n12 else ())
        out[mm] = out[mm] + f2 if mm in out else f2
    return {m: f for m, f in out.items() if not f.is_zero()}


def scale_pair(props, onshell):
    pairs = []
    for i in range(len(props)):
        for j in range(i + 1, len(props)):
            d = vlin((1, props[i][0]), (-1, props[j][0]))
            sq = onshell(s_dot(d, d))
            if sq:
                pairs.append((i, j, sq))
    assert len(pairs) == 1, pairs
    return pairs[0]


def compute_graph(rdata, channel):
    """exact form of one graph; returns dict with parts {'metric','longitudinal'} or {'full'} -> {ckey: {mono: Form}}"""
    route = Route(rdata, channel)
    bub = route.bubble()
    Kdef = change_variables(route, bub)
    verts, edges, ce, vin = route.incoming_block()
    a, b, u, v, eu, ev = bub["a"], bub["b"], bub["u"], bub["v"], bub["eu"], bub["ev"]
    for e in route.edges.values():
        if e["e"] in (a["e"], b["e"]):
            continue
        assert not e["P"].get("L", 0), ("L in a host edge", route.name, e)
    # ---------------------------------------------------------------- bubble self-energy
    ext_b = {}
    kind = bub["kind"]
    if kind == "g":
        ext_b[("e", eu["e"])] = {"U": Fr(1)}
        ext_b[("e", ev["e"])] = {"W": Fr(1)}
    chain_b = None
    if bub["content"] == "light-quark loop":
        chain_b = ("loop",)
    if kind == "q":
        chain_b = ("bubble",)
    # restrict legs of u, v: assemble treats legs of eu at u and ev at v as external (no propagator)
    blk = assemble_bubble(route, bub, ext_b)
    # ---------------------------------------------------------------- host
    host_verts = verts - {u, v}
    host_edges = [e for e in edges if e["e"] not in (a["e"], b["e"], eu["e"], ev["e"], ce["e"])]
    h1 = eu["src"] if eu["tgt"] == u else eu["tgt"]
    h2 = ev["src"] if ev["tgt"] == v else ev["tgt"]
    Kv = {"K": Fr(1)}               # dressed momentum (into u); for quarks along the flow
    extvec = {}
    if channel == "gg":
        extvec[("x", "p1")] = {"e1": Fr(1)}
        extvec[("x", "p2")] = {"e2": Fr(1)}
        extvec[("e", ce["e"])] = {"j": Fr(1)}
    parts = {}
    if kind == "g":
        parts = {"metric": (("g",), blk["a"], 1), "longitudinal": (("L", Kv), blk["b"], 2)}
    elif kind == "gh":
        parts = {"full": (("gh",), blk["a"], 1)}
    else:
        parts = {"full": (("q", Kv), blk["a"] * Fr(-1), 1)}
    out = {}
    host_phase = None
    for pname, (numer, coef, power) in parts.items():
        dressed = dict(h1=h1, h2=h2, eu=eu, ev=ev, numer=numer)
        spec = None
        if channel == "qqbar":
            spec = ("open", route.ext["p1"][0], route.ext["p2"][0])
        hb = assemble(route, host_verts, host_edges, dressed, extvec, spec)
        # phase of the dressed line's two outer propagators
        ph_out = 2 if eu["f"] == "g" else -2
        host_phase = hb["phase"] + ph_out
        # contraction to scalars per colour key
        res_by_key = {}
        for c, facs, ckey in hb["terms"]:
            if channel == "qqbar":
                slots = list(hb["slots"]) + [("v", {"p1": Fr(1)}), ("i", idx(ce["e"], vin)), ("v", {"p2": Fr(1)})]
                sc = contract({0: c}, facs, slots)
            else:
                sc = contract({0: c}, facs, None)
            res_by_key[ckey] = s_add(res_by_key.get(ckey, {}), sc)
        # host propagators
        props = []
        for e in hb["props"]:
            P = e["P"]
            sK = P.get("K", 0)
            assert sK in (1, -1)
            r = vlin((sK, {n: x for n, x in P.items() if n != "K"}))
            props.append((r, (1, 0)))
        props.append(({}, (power, 1)))        # dressed line: K^2 with power (power + eps)
        onshell = onshell_gg if channel == "gg" else onshell_qq
        i0, j0, sq = scale_pair(props, onshell)
        assert sq in ({((("p1", "p2"), 1),): {0: Fr(2)}}, {((("p1", "p2"), 1),): {0: Fr(-2)}}) or True
        res = {}
        for ckey, poly in res_by_key.items():
            r, ceps = host_integrate(poly, props, (i0, j0), onshell)
            assert ceps == -2, ceps
            r = canon_host({m: f for m, f in r.items() if m in onshell({m: P_ONE})})
            r = {mono_mul(m, ((YP, hb["ytree"]),) if hb["ytree"] else ()): f * coef for m, f in r.items()}
            if channel == "qqbar":
                # divide by the tree trace Tr[gamma^r p1 gamma_r p2] = 2 (D-2) Y  and keep the scalar
                r2 = {}
                for m, f in r.items():
                    mm = mono_mul(m, ((YP, -1),))
                    f2 = f * Form.rf(RF.inv_lin(4, -4))      # 1/(2(D-2)) = 1/(4 - 4 eps)
                    r2[mm] = r2[mm] + f2 if mm in r2 else f2
                r = r2
            res[ckey] = r
        out[pname] = res
    # colour
    colour_nets = {}
    full_fixed = blk["colour"] + host_colour(route, host_verts)
    ref, extl = reference_colour(route, ce, channel)
    kappas = {}
    for pname, res in out.items():
        for ckey in res:
            if ckey in kappas:
                continue
            net = full_fixed + list(ckey)
            ov = C.overlap(net, ref, extl)
            nn = C.overlap(ref, ref, extl)
            kappas[ckey] = (ov, nn)
    phase = blk["phase"] + host_phase + 2            # + measure (i/16pi^2)^2
    if channel == "qqbar":
        phase -= 1                                    # relative to the tree vertex i gamma
    return dict(route=route, bubble=bub, parts=out, kappas=kappas, phase=phase,
                sign=route.sign, aut=route.aut, h_next_to=route.h_next_to)


def host_colour(route, verts):
    """fixed colour tensors of host vertices (4g vertices contribute through colour keys)"""
    cols = []
    for v in verts:
        L = route.legs(v)
        im = {(l[0], l[1]): None for l in L}
        cm = {(l[0], l[1]): (col(l[1]) if l[0] == "e" else ("cx", l[1])) for l in L}
        fs = sorted(l[2] for l in L)
        if fs == ["g", "g", "g", "g"]:
            continue
        ph, opts, fc, g = vertex_rule(L, {k: ("dummy",) for k in im}, cm)
        cols += fc
    return cols


def reference_colour(route, ce, channel):
    c = col(ce["e"])
    if channel == "gg":
        return [("f", ("cx", "p1"), ("cx", "p2"), c)], {("cx", "p1"), ("cx", "p2"), c}
    return [("T", c, ("cx", "p2"), ("cx", "p1"))], {("cx", "p1"), ("cx", "p2"), c}


def assemble_bubble(route, bub, ext_b):
    """stand-alone bubble self-energy X(K): integrate the bubble loop and read off a, b"""
    a, b, u, v, eu, ev = bub["a"], bub["b"], bub["u"], bub["v"], bub["eu"], bub["ev"]
    verts = {u, v}
    blk = assemble(route, verts, [a, b], None, ext_b, None)
    terms = blk["terms"]
    # Dirac structure
    slots = None
    if bub["content"] == "light-quark loop":
        slots = fermion_slots(route, verts, [a, b], None, gamma_index_map(route, verts), ("loop",))
    elif bub["kind"] == "q":
        gm = gamma_index_map(route, verts)
        qe = a if a["f"] == "q" else b
        P = qe["P"] if qe["pdg"] > 0 else neg(qe["P"])
        slots = [("i", gm[v]), ("v", P), ("i", gm[u])] + [("v", {"K": Fr(1)})]      # Tr[X Kslash]
    poly = {}
    for c, facs, ckey in terms:
        assert ckey == ()
        poly = s_add(poly, contract({0: c}, facs, slots))
    # bubble props in L
    props = []
    for e in (a, b):
        P = e["P"]
        sL = P.get("L", 0)
        assert sL in (1, -1)
        r = vlin((sL, {n: x for n, x in P.items() if n != "L"}))
        assert set(r) <= {"K"}
        props.append((r, (1, 0)))
    res, ceps = integrate(poly, "L", props, (0, 1), lambda p: p)
    assert ceps == -1
    # K.K -> -Y
    res2 = {}
    for m, f in res.items():
        nkk = dict(m).get(("K", "K"), 0)
        rest = tuple((k, n) for k, n in m if k != ("K", "K"))
        mm = mono_mul(rest, ((YP, nkk),) if nkk else ())
        f2 = f * (Fr(-1) ** nkk)
        res2[mm] = res2[mm] + f2 if mm in res2 else f2
    res2 = {m: f for m, f in res2.items() if not f.is_zero()}
    kind = bub["kind"]
    if kind == "g":
        ka = ((("U", "W"), 1), (YP, 1))
        kb = ((("K", "U"), 1), (("K", "W"), 1))
        assert set(res2) <= {ka, kb}, res2.keys()
        A, B = res2.get(ka, Form()), res2.get(kb, Form())
    elif kind == "gh":
        assert set(res2) <= {((YP, 1),)}, res2.keys()
        A, B = res2.get(((YP, 1),), Form()), None
    else:
        # Tr[X Kslash] = 4 a K^2 = -4 a Y
        assert set(res2) <= {((YP, 1),)}, res2.keys()
        A, B = res2.get(((YP, 1),), Form()) * Fr(-1, 4), None
    return dict(a=A, b=B, phase=blk["phase"], colour=blk["colour"])


def gamma_index_map(route, verts):
    out = {}
    for v in verts:
        for l in route.legs(v):
            if l[2] == "g" and any(x[2] == "q" for x in route.legs(v)):
                out[v] = idx(l[1], v) if l[0] == "e" else ("xi", l[1])
    return out


# ====================================================================== shared host integrals
HOST_CACHE = {}
HOST_STATS = {"calls": 0, "computed": 0}


def host_integrate(poly, props, sp, onshell):
    """integrate a host numerator monomial by monomial in its loop part; each distinct
    (propagator set, loop monomial) tensor integral is computed once and shared by every graph that uses it"""
    pkey = tuple((tuple(sorted(r.items())), pw) for r, pw in props) + (sp,)
    split = {}
    for mono, coef in poly.items():
        km = tuple((k, n) for k, n in mono if "K" in k)
        rest = tuple((k, n) for k, n in mono if "K" not in k)
        split.setdefault(km, []).append((rest, coef))
    out = {}
    ceps = None
    for km, rows in split.items():
        HOST_STATS["calls"] += 1
        key = (pkey, km)
        if key not in HOST_CACHE:
            HOST_STATS["computed"] += 1
            HOST_CACHE[key] = integrate({km: P_ONE}, "K", props, sp, onshell)
        r, ceps = HOST_CACHE[key]
        for rest, coef in rows:
            fc = Form.rf(RF(coef))
            for m, f in r.items():
                mm = mono_mul(m, rest)
                v = f * fc
                out[mm] = out[mm] + v if mm in out else v
    if ceps is None:
        ceps = -1 - sum(Fr(c) for _, (n, c) in props)
    return {m: f for m, f in out.items() if not f.is_zero()}, ceps
