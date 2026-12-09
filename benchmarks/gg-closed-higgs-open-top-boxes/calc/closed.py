"""Closed-top current of a class-D route with the reviewed producer engine (read-only).

Surrogate parent: keep the route's own closed-top loop (edges, orientation, vertices), the tree gluon q and the
external g_i/H; replace the open-line box by a tree open line  t(p3) <- [g_j] <- t* <- [q] <- tbar(p4).  The engine
(graphs_g.build_graph) then returns const x Expr linear in the numeric open-line vector J contracted with the q index;
J -> e_sigma (contravariant unit vectors) gives F_sigma(eps), so that  M_route = pre2 x const x sum_sigma F_sigma J_box^sigma.
const and Expr contain the closed-top trace with all i's, the fermion-loop sign (-1), the tree gluon -i/q^2, exact-D
algebra and the Feynman-parameter atoms (real Delta: q^2 < 0, m_H < 2 m_t); nothing of the surrogate's own open line
survives once J is replaced.
"""
import copy

import mpmath as mp

import common
from common import rp, graphs_g, eg, atoms_g, kin


def surrogate(route, box):
    r = copy.deepcopy(route)
    ext = route["external_vertices"]
    vmax = max(int(v) for v in route["vertices"])
    emax = max(e["edge"] for e in route["edges"])
    T, Bv = vmax + 1, vmax + 2
    closed_ids = {e["edge"] for e in box.closed_edges}
    q = copy.deepcopy(box.q_edge)
    if q["source"] in box.box_vertices:
        q["source"] = Bv
    else:
        q["target"] = Bv
    j = box.j
    coeff = [0, 0, -1 if j == 1 else 0, -1 if j == 2 else 0, 1, 0]   # flow momentum p3 - p_j (Bv -> T)
    top = {"edge": emax + 1, "pdg": 6, "source": Bv, "target": T, "coeff": coeff, "mass": "top"}
    edges = [copy.deepcopy(e) for e in route["edges"] if e["edge"] in closed_ids] + [q, top]
    cv = set()
    for e in box.closed_edges:
        cv |= {e["source"], e["target"]}
    verts = {str(v): route["vertices"][str(v)] for v in cv}
    verts[str(T)] = "V_137"
    verts[str(Bv)] = "V_137"
    newext = list(ext)
    newext[j - 1] = T
    newext[2], newext[3] = T, Bv
    closed_f = next(f for f in route["fermions"] if not f["external"])
    r.update({"edges": edges, "vertices": verts, "external_vertices": newext,
              "fermions": [{"edges": [top["edge"]], "external": [2, 3], "pdg": 6}, copy.deepcopy(closed_f)],
              "ghosts": [], "name": route["name"] + "_closed_surrogate"})
    return r


_patched = {"done": False}


def patch_empty_loop():
    if _patched["done"]:
        return
    orig = graphs_g.integrate_loop

    def patched(expr, lname, shifts, xs):
        if not shifts:
            return expr, False
        return orig(expr, lname, shifts, xs)
    graphs_g.integrate_loop = patched
    _patched["done"] = True


def build(route, box, mt_exact):
    patch_empty_loop()
    s = surrogate(route, box)
    b = graphs_g.build_graph(s, mt_exact)
    assert len(b["branches"]) == 1 and len(b["massive_loops"]) == 1
    aut = int(route["weight"].split("AutG(")[1].split(")")[0])
    assert aut == b["symmetry_factor"] == 1
    assert ("InternalFermionLoopSign(-1)" in route["weight"]) == (b["loop_sign"] == -1)
    return s, b


class ClosedSeries:
    """Atom series shared across graphs (closed-top atoms are the producer's G atoms; real Delta)."""

    def __init__(self, mu2, n=40):
        self.ev = atoms_g.HybridEvaluator(atoms_g.AtomEvaluator(mu2, n=n, lam=None, kmax=8),
                                          atoms_g.AtomEvaluatorNP(mu2, m=48, lam="auto", kmax=8, m4=64))
        self.aser = {}

    def expand(self, acc, norm):
        tot = {}
        for (atoms, _), (fc, w) in acc.items():
            cs = {k: mp.mpf(v.numerator) / v.denominator * w for k, v in rp.field_series(fc).items()}
            f = {0: mp.mpf(1)}
            for kind, key in atoms:
                assert kind == "~G"
                if (key, norm) not in self.aser:
                    self.aser[(key, norm)] = self.ev.atom_series(key, norm)
                f = rp.smul(f, self.aser[(key, norm)])
            tot = rp.sadd(tot, rp.smul(cs, f))
        return tot


def forms(b, vecs):
    br = b["branches"][0]
    acc = {}
    for key, fc in br["expr"].terms.items():
        atoms, prs = rp.split_key(key)
        val = br["const"]
        for u, v in prs:
            val *= kin.mdot(vecs[u], vecs[v])
        k2 = (atoms, str(fc))
        if k2 not in acc:
            acc[k2] = [fc, 0]
        acc[k2][1] += val
    return acc


def unit(sig):
    return [mp.mpf(1) if i == sig else mp.mpf(0) for i in range(4)]


def closed_current(b, pt, st, cs, norm, ei_override=None, J_override=None):
    """F_sigma(eps) series (dict order -> mpc) for sigma = 0..3, including const (closed loop, -i/q^2 tree gluon)."""
    m = pt["momenta"]
    P = [x + y for x, y in zip(m[2], m[3])]
    vecs = {"p1": m[0], "p2": m[1], "P": P, "e1": st["e1"], "e2": st["e2"]}
    if ei_override:
        vecs.update(ei_override)
    out = []
    Js = [unit(s) for s in range(4)] if J_override is None else [J_override]
    for J in Js:
        vecs["J"] = J
        out.append(cs.expand(forms(b, vecs), norm))
    return out
