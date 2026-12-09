"""Graph/tensor route (ported from the producer's graphs.py; colour now exact, see colour.py): build the projected integrand of a native incoming-vertex graph from its connectivity.

For a native q qbar -> t tbar H route whose loops sit entirely on the incoming side, the graph is
    G = (amputated incoming vertex Lambda^mu_a) x (g* propagator) x (tree top current),
so G = c_G B_k with c_G = Pr[Lambda] / Pr[i gamma^mu T^a] and Pr[X] = Tr[p2slash X^mu p1slash gamma_mu]
(colour stripped; the colour of Lambda is C_G T^a).  This is exact in D dims because on-shell massless
spinors admit only the gamma^mu structure (checked: Pr is the only projector needed; see tests).

Feynman rules (Peskin-Schroeder, g_s = 1, Feynman gauge, all vertex momenta incoming):
  q q g     i gamma^mu T^a        quark prop   i pslash / p^2      gluon prop  -i g_{mu nu} delta^{ab} / p^2
  g g g     f^{abc} [g^{al be}(k-p)^ga + g^{be ga}(p-q)^al + g^{ga al}(q-k)^be]   (legs (a,al,k),(b,be,p),(c,ga,q))
  closed fermion loop  -1 ;  int d^Dk/(2pi)^D = i m int d^Dk/(i pi^{D/2}),  m = (mu^2)^eps/(16 pi^2)
"""
import itertools

import numpy as np

from algebra import (pconst, pmul, pscale, padd, vec, vneg, vadd, vkey, trace, tensor_mul, full_scalar, vdot)
import colour as XC

LIGHT = {1, 2, 3, 4, 5}


def gellmann():
    l = np.zeros((8, 3, 3), dtype=complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1], l[1][1, 0] = -1j, 1j
    l[2][0, 0], l[2][1, 1] = 1, -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2], l[4][2, 0] = -1j, 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2], l[6][2, 1] = -1j, 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return l / 2


T = gellmann()
FABC = np.real(-2j * (np.einsum("aij,bjk,cki->abc", T, T, T) - np.einsum("bij,ajk,cki->abc", T, T, T)))
assert abs(FABC[0, 1, 2] - 1) < 1e-14 and abs(FABC[3, 4, 7] - np.sqrt(3) / 2) < 1e-14


def analyse_graph(route):
    """Return the incoming-side structure of a native route (raises if not an incoming-vertex graph)."""
    E = {e["edge"]: e for e in route["edges"]}
    q, qb, t, tb, H = route["external_vertices"]
    vtype = route["vertices"]
    top_vertices = {int(v) for v, n in vtype.items() if n in ("V_137", "V_141")}
    gstar = [e for e in route["edges"] if e["pdg"] == 21 and (e["source"] in top_vertices or e["target"] in top_vertices)]
    assert len(gstar) == 1, "exactly one gluon must connect the incoming side to the top line"
    gstar = gstar[0]
    X = gstar["target"] if gstar["target"] not in top_vertices else gstar["source"]
    qin_into_X = vec(gstar["coeff"]) if gstar["target"] == X else vneg(vec(gstar["coeff"]))
    inside = [e for e in route["edges"] if not e.get("external", False) and e is not gstar
              and abs(e["pdg"]) not in (6, 25) and e["source"] not in top_vertices and e["target"] not in top_vertices]
    for e in route["edges"]:
        if not e.get("external", False) and e is not gstar and e not in inside:
            assert abs(e["pdg"]) == 6, "only the open top line may lie outside the incoming side"
            assert not (e["coeff"][0] or e["coeff"][1]), "top line must be tree level"
    return {"E": E, "q": q, "qb": qb, "X": X, "gstar": gstar, "q_into_X": qin_into_X, "inside": inside,
            "vtype": vtype}


def incident(info, v):
    """edges at vertex v (internal incoming-side edges + g* edge), in native edge order"""
    out = [e for e in info["inside"] if v in (e["source"], e["target"])]
    if v == info["X"]:
        out.append(info["gstar"])
    return sorted(out, key=lambda e: e["edge"])


def mom_into(e, v):
    """momentum flowing into vertex v along edge e"""
    p = vec(e["coeff"])
    if e["source"] == e["target"]:
        raise ValueError
    return p if e["target"] == v else vneg(p)


def gidx(info, e):
    return "mu" if e is info["gstar"] else "g%d" % e["edge"]


def build(route):
    """Returns dict with: configs (list of (coef_poly, traces, extra_factors)), i_power, real_factor,
    denominators (list of vectors), colour C_G (complex), loop count."""
    info = analyse_graph(route)
    E = info["E"]
    inside = info["inside"]
    fermion_edges = [e for e in inside if abs(e["pdg"]) in LIGHT]
    gluon_edges = [e for e in inside if e["pdg"] == 21]
    assert all(e["pdg"] in (21,) or abs(e["pdg"]) in LIGHT for e in inside), [e["pdg"] for e in inside]
    i_pow, real = 0, 1
    dens = []
    # gluon propagators (Feynman gauge): -i delta g / p^2 ; same index name at both ends
    for e in gluon_edges:
        i_pow += 3  # -i = i^3
        dens.append(vec(e["coeff"]))
    for e in fermion_edges:
        i_pow += 1
        dens.append(vec(e["coeff"]))

    # fermion strings ----------------------------------------------------------------
    def into(v):
        es = [e for e in fermion_edges if e["target"] == v]
        return es[0] if es else None

    def qqg_slot(v):
        gl = [e for e in incident(info, v) if e["pdg"] == 21]
        assert len(gl) == 1
        return ("i", gidx(info, gl[0])), gl[0]

    def fprop_mom(e):
        # particle (pdg>0) flows source->target with the stored momentum; antiparticle label reverses it
        p = vec(e["coeff"])
        return p if e["pdg"] > 0 else vneg(p)

    # open line: start at the qbar vertex (end of the fermion flow), walk against the flow
    q, qb = info["q"], info["qb"]
    open_slots, open_col = [], []
    v = qb
    visited = set()
    while True:
        s, g = qqg_slot(v)
        open_slots.append(s)
        open_col.append(("T", g))
        i_pow += 1
        e = into(v)
        if e is None:
            assert v == q, "open line must end at the quark vertex"
            break
        open_slots.append(("v", fprop_mom(e)))
        visited.add(e["edge"])
        v = e["source"]
    # closed loops
    closed = []
    rest = [e for e in fermion_edges if e["edge"] not in visited]
    while rest:
        e0 = rest[0]
        slots, col = [], []
        v = e0["target"]
        while True:
            s, g = qqg_slot(v)
            slots.append(s)
            col.append(("T", g))
            i_pow += 1
            e = into(v)
            slots.append(("v", fprop_mom(e)))
            rest = [x for x in rest if x["edge"] != e["edge"]]
            v = e["source"]
            if v == e0["target"]:
                break
        closed.append((slots, col))
        real *= -1  # closed fermion loop
    # three-gluon vertices -------------------------------------------------------------
    ggg_terms = [(pconst(1), ())]
    ggg_col = []
    for vs, name in info["vtype"].items():
        v = int(vs)
        if name != "V_36":
            continue
        legs = incident(info, v)
        assert len(legs) == 3
        (ea, eb, ec) = legs
        ka, kb, kc = (mom_into(x, v) for x in legs)
        ia, ib, ic = (gidx(info, x) for x in legs)
        new = []
        for (x, y), w, z in [((ia, ib), vadd(ka, kb, -1), ic), ((ib, ic), vadd(kb, kc, -1), ia),
                             ((ic, ia), vadd(kc, ka, -1), ib)]:
            new.append((pconst(1), (("g",) + tuple(sorted((x, y))), ("v", vkey(w), z))))
        ggg_terms = tensor_mul(ggg_terms, new)
        ggg_col.append(("f", ea, eb, ec))
    # projected numerator ------------------------------------------------------------
    terms = trace([("v", {"p2": 1})] + open_slots + [("v", {"p1": 1}), ("i", "mu")])
    for slots, _ in closed:
        terms = tensor_mul(terms, trace(slots))
    terms = tensor_mul(terms, ggg_terms)
    num = full_scalar(terms)
    # colour -----------------------------------------------------------------------------
    C_float = colour(info, open_col, [c for _, c in closed], ggg_col, gluon_edges)
    C = XC.colour_factor([g["edge"] for _, g in open_col], [[g["edge"] for _, g in c] for _, c in closed],
                         [(ea["edge"], eb["edge"], ec["edge"]) for _, ea, eb, ec in ggg_col],
                         [e["edge"] for e in gluon_edges], info["gstar"]["edge"])
    assert abs(complex(C) - C_float) < 1e-13, (C, C_float)  # exact vs Gell-Mann binary64 cross-check
    # loop measure: each loop i * m  (m kept symbolic); n_loops = 2 here
    nl = len({i for e in inside for i in (0, 1) if e["coeff"][i]})
    i_pow += nl
    return {"num": num, "dens": dens, "i_pow": i_pow % 4, "real": real, "colour": C, "colour_float": C_float,
            "loops": nl, "info": info}


def colour(info, open_col, closed_cols, ggg_col, gluon_edges):
    labels = [e["edge"] for e in gluon_edges]
    gstar = info["gstar"]["edge"]
    res = np.zeros((8, 3, 3), dtype=complex)
    for a in range(8):
        for assign in itertools.product(range(8), repeat=len(labels)):
            lab = dict(zip(labels, assign))
            lab[gstar] = a
            M = np.eye(3, dtype=complex)
            for _, g in open_col:
                M = M @ T[lab[g["edge"]]]
            w = 1.0 + 0j
            for col in closed_cols:
                L = np.eye(3, dtype=complex)
                for _, g in col:
                    L = L @ T[lab[g["edge"]]]
                w *= np.trace(L)
            for _, ea, eb, ec in ggg_col:
                w *= FABC[lab[ea["edge"]], lab[eb["edge"]], lab[ec["edge"]]]
            if w != 0:
                res[a] += w * M
    # res[a] = C T^a
    C = np.trace(res[0] @ T[0]) / 0.5
    err = max(np.abs(res[a] - C * T[a]).max() for a in range(8))
    assert err < 1e-12, err
    return complex(C)


def tree_projection():
    """Pr[gamma^mu] = Tr[p2 gamma^mu p1 gamma_mu] (the tree vertex is i gamma^mu T^a)"""
    return full_scalar(trace([("v", {"p2": 1}), ("i", "mu"), ("v", {"p1": 1}), ("i", "mu")]))
