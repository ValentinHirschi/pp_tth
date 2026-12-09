"""[single-heavy-gluon-ghost-28 copy of the k7q2 builder: closed top traces (V_137 inside a loop) with
(pslash+m) numerators and massive Feynman-parameter integration; everything else unchanged.]

Build exact D-dimensional amplitudes of factorised two-loop gg -> ttH graphs from labelled routes.

Every graph is read from its route: vertex kinds, internal edges, signed momentum coefficients over
(k1, k2, p1, p2, p3, p4), ghost and fermion flow directions and the external attachment vertices.
No graph name is used.  Each graph must consist of two disjoint massless one-loop subgraphs whose
only invariant is s; the open top line is kept as the numerical current J (one H position).

The result per graph is a list of branches (one per colour structure of a four-gluon vertex):
    i M_graph = sum_b  C_b[a1,a2,i,j] * (const_b) * E_b(e1,e2,p1,p2,J; D, s) * I2(s)^2
times (i/(16 pi^2))^2 mu^{4 eps} from the two loop measures, which the evaluator applies.
"""

import numpy as np

import itertools

from engine_h import F, MR, SF, SR, Expr, R, dot, integrate_loop, integrate_massive_loop, loop_momentum, trace, vadd, vec, vscale
from kin import F_ABC, T

LIGHT = {1, 2, 3, 4, 5}
GHOST = 9000005
QQG = {"V_74", "V_75", "V_76", "V_135", "V_136"}


def edge_kind(pdg):
    a = abs(pdg)
    if a in LIGHT:
        return "q"
    if a == 6:
        return "t"
    if a == GHOST:
        return "gh"
    if a == 21:
        return "g"
    raise ValueError(pdg)


class Leg:
    __slots__ = ("kind", "slot", "colour", "pin", "flow", "edge")

    def __init__(self, kind, slot, colour, pin, flow=None, edge=None):
        self.kind, self.slot, self.colour, self.pin, self.flow, self.edge = kind, slot, colour, pin, flow, edge


def _momentum(coeff, loopvec):
    """Edge momentum (source -> target) as an engine vector; loop part from `loopvec`."""
    k1, k2, a, b, c3, c4 = coeff
    if c3 or c4:
        return None  # top-line momentum, handled numerically
    v = vec(p1=a, p2=b)
    if k1:
        v = vadd(v, vscale(loopvec["k1"], R(k1)))
    if k2:
        v = vadd(v, vscale(loopvec["k2"], R(k2)))
    return v


def build_graph(route, ghost_sign=-1, fermion_sign=-1, integrator=integrate_loop, closed_mass=True,
                massive_integrator=integrate_massive_loop):
    """closed_mass=False: massless-limit control (top trace without mass terms, massless integration)."""
    edges = {e["edge"]: e for e in route["edges"]}
    ext = route["external_vertices"]  # g1, g2, t, tbar, H
    loops = {"k1": [e for e in route["edges"] if e["coeff"][0] and not e["coeff"][1]],
             "k2": [e for e in route["edges"] if e["coeff"][1] and not e["coeff"][0]]}
    if any(e["coeff"][0] and e["coeff"][1] for e in route["edges"]):
        raise ValueError("loop momenta share an edge: not factorised")
    # Feynman shifts: edge momentum = sigma k + r  ->  denominator (k + sigma r)^2
    loopvec, shifts, fvars = {}, {}, {}
    for name, es, prefix in (("k1", loops["k1"], "x"), ("k2", loops["k2"], "y")):
        sh = []
        for e in es:
            sigma = e["coeff"][0 if name == "k1" else 1]
            if abs(sigma) != 1 or any(e["coeff"][4:]):
                raise ValueError("loop edge with unexpected momentum")
            sh.append(vscale(vec(p1=e["coeff"][2], p2=e["coeff"][3]), R(sigma)))
        xs = [f"{prefix}{i + 1}" for i in range(len(sh))]
        shifts[name], fvars[name] = sh, xs
        loopvec[name] = loop_momentum("l" + name[1], sh, xs)
    mom = {n: _momentum(e["coeff"], loopvec) for n, e in edges.items()}
    vloop = {}
    for name, es in loops.items():
        for e in es:
            for v in (e["source"], e["target"]):
                if vloop.setdefault(v, name) != name:
                    raise ValueError("vertex touches both loops")

    # ---- legs at each vertex
    legs = {v: [] for v in route["vertices"]}
    for n, e in edges.items():
        kind = edge_kind(e["pdg"])
        slot = f"#g{n}" if kind == "g" else None
        colour = f"c{n}"
        for v, sgn in ((str(e["source"]), -1), (str(e["target"]), 1)):
            m = mom[n]
            pin = None if m is None else vscale(m, R(sgn))
            if kind in ("q", "t", "gh"):
                forward = e["pdg"] > 0
                flow = "out" if (sgn == -1) == forward else "in"
            else:
                flow = None
            legs[v].append(Leg(kind, slot, colour, pin, flow, n))
    legs[str(ext[0])].append(Leg("g", "e1", "A", vec(p1=1)))
    legs[str(ext[1])].append(Leg("g", "e2", "B", vec(p2=1)))
    legs[str(ext[2])].append(Leg("t", None, "i", None, "out", "t_ext"))
    legs[str(ext[3])].append(Leg("t", None, "j", None, "in", "tbar_ext"))
    legs[str(ext[4])].append(Leg("H", None, None, None))

    const = {"k1": complex(1), "k2": complex(1), "tree": complex(1)}
    colour_factors = []  # (where, tensor kind, labels)
    branch_alternatives = []  # for 4-gluon vertices: list of (colour factors, Lorentz Expr, const)
    lorentz = {"k1": Expr.scalar(R(1)), "k2": Expr.scalar(R(1)), "tree": Expr.scalar(R(1))}
    fermion_loops, ghost_loops = 0, 0
    trace_vertices = {}  # loop -> {vertex: (slot, colour pair)}
    trace_massive = set()

    for v, typ in route["vertices"].items():
        L = legs[v]
        where = vloop.get(int(v), "tree")
        kinds = sorted(l.kind for l in L)
        if typ == "V_35":
            if kinds != ["g", "gh", "gh"]:
                raise ValueError(f"ghost vertex legs {kinds}")
            out = next(l for l in L if l.kind == "gh" and l.flow == "out")
            inn = next(l for l in L if l.kind == "gh" and l.flow == "in")
            glu = next(l for l in L if l.kind == "g")
            p_out = vscale(out.pin, R(-1))  # outgoing ghost momentum
            # -g f^{a_out, b_gluon, c_in} p_out^mu
            lorentz[where] = lorentz[where] * dot(p_out, glu.slot)
            const[where] *= -1
            colour_factors.append((where, "f", (out.colour, glu.colour, inn.colour)))
        elif typ == "V_36":
            if kinds != ["g", "g", "g"]:
                raise ValueError("ggg legs")
            a, b, c = L
            # g f^{abc}[(a.b)(ka-kb).c + (b.c)(kb-kc).a + (c.a)(kc-ka).b]
            e = (dot(a.slot, b.slot) * dot(vadd(a.pin, vscale(b.pin, R(-1))), c.slot)
                 + dot(b.slot, c.slot) * dot(vadd(b.pin, vscale(c.pin, R(-1))), a.slot)
                 + dot(c.slot, a.slot) * dot(vadd(c.pin, vscale(a.pin, R(-1))), b.slot))
            lorentz[where] = lorentz[where] * e
            colour_factors.append((where, "f", (a.colour, b.colour, c.colour)))
        elif typ == "V_37":
            if kinds != ["g"] * 4:
                raise ValueError("gggg legs")
            a, b, c, d = L
            alts = []
            for (x, y, z, w) in ((a, b, c, d), (a, c, b, d), (a, d, b, c)):
                # -i g^2 f^{x y e} f^{z w e} (g^{xz} g^{yw} - g^{xw} g^{yz})
                e = dot(x.slot, z.slot) * dot(y.slot, w.slot) - dot(x.slot, w.slot) * dot(y.slot, z.slot)
                alts.append(([(where, "ff", (x.colour, y.colour, z.colour, w.colour))], e, -1j))
            branch_alternatives.append((where, alts))
        elif typ in QQG:
            if kinds != ["g", "q", "q"]:
                raise ValueError("qqg legs")
            out = next(l for l in L if l.kind == "q" and l.flow == "out")
            inn = next(l for l in L if l.kind == "q" and l.flow == "in")
            glu = next(l for l in L if l.kind == "g")
            trace_vertices.setdefault(where, {})[int(v)] = (glu.slot, out, inn)
            const[where] *= 1j
            colour_factors.append((where, "T", (glu.colour, out.colour, inn.colour)))
        elif typ == "V_137" and where != "tree":
            # closed top trace: same Dirac/colour structure as a light quark-gluon vertex
            if kinds != ["g", "t", "t"]:
                raise ValueError("ttg legs")
            out = next(l for l in L if l.kind == "t" and l.flow == "out")
            inn = next(l for l in L if l.kind == "t" and l.flow == "in")
            glu = next(l for l in L if l.kind == "g")
            trace_vertices.setdefault(where, {})[int(v)] = (glu.slot, out, inn)
            trace_massive.add(where)
            const[where] *= 1j
            colour_factors.append((where, "T", (glu.colour, out.colour, inn.colour)))
        elif typ == "V_137":
            glu = next(l for l in L if l.kind == "g")
            out = next(l for l in L if l.kind == "t" and l.flow == "out")
            inn = next(l for l in L if l.kind == "t" and l.flow == "in")
            lorentz["tree"] = lorentz["tree"] * dot("J", glu.slot)
            colour_factors.append((where, "T", (glu.colour, out.colour, inn.colour)))
            top_gluon_vertex = int(v)
        elif typ == "V_141":
            out = next(l for l in L if l.kind == "t" and l.flow == "out")
            inn = next(l for l in L if l.kind == "t" and l.flow == "in")
            colour_factors.append((where, "d", (out.colour, inn.colour)))
        else:
            raise ValueError(f"vertex {typ}")

    # ---- propagators
    n_tree_gluons = 0
    tree_edges = {}
    for n, e in edges.items():
        kind = edge_kind(e["pdg"])
        where = next((k for k, es in loops.items() if e in es), "tree")
        if kind == "g":
            const[where] *= -1j
            if where == "tree":
                sq = dot(mom[n], mom[n])
                if set(sq.terms) != {()} or sq.terms[()] != SR:
                    raise ValueError("tree gluon is not the s-channel propagator")
                n_tree_gluons += 1  # each contributes 1/s, applied below
                tree_edges[n] = (e["source"], e["target"])
        elif kind == "gh":
            const[where] *= 1j
        elif kind == "q":
            const[where] *= 1j  # numerator inside the trace
        elif kind == "t" and where != "tree":
            const[where] *= 1j  # closed top: i (pslash + m)/(p^2 - m^2), numerator inside the trace
    # top line: is the gluon on the vertex carrying the outgoing top (H on the antitop side)?
    gluon_at_top_vertex = top_gluon_vertex == ext[2]

    # ---- fermion trace per loop (order against the fermion flow)
    loop_sign = {"k1": 1, "k2": 1}
    for where, verts in trace_vertices.items():
        fermion_loops += 1
        loop_sign[where] *= fermion_sign
        start = min(verts)
        order, v = [], start
        while True:
            slot, out, inn = verts[v]
            e = edges[out.edge]
            nxt = e["target"] if e["pdg"] > 0 else e["source"]
            p_flow = vscale(mom[out.edge], R(1 if e["pdg"] > 0 else -1))
            order.append((slot, p_flow))  # (Gamma at v_i, momentum of edge v_i -> v_{i+1})
            v = nxt
            if v == start:
                break
        # chain against the flow: Gamma(v0) S(e_{n-1}) Gamma(v_{n-1}) ... Gamma(v1) S(e0)
        seq = [order[0][0]]
        for i in range(len(order) - 1, 0, -1):
            seq += [order[i][1], order[i][0]]
        seq.append(order[0][1])
        if where in trace_massive and closed_mass:
            # (pslash + m) at every propagator slot (odd positions); odd numbers of m vanish in the trace
            props = list(range(1, len(seq), 2))
            tr = Expr()
            for r in range(0, len(props) + 1, 2):
                for sub in itertools.combinations(props, r):
                    rest = [x for i, x in enumerate(seq) if i not in sub]
                    tr = tr + trace(rest).scale(MR ** (r // 2))
            lorentz[where] = lorentz[where] * tr
        else:
            lorentz[where] = lorentz[where] * trace(seq)
    for gh in route["ghosts"]:
        ghost_loops += 1
        names = {next(k for k, es in loops.items() if edges[n] in es) for n in gh["edges"]}
        if len(names) != 1:
            raise ValueError("ghost trace spans both loops")
        loop_sign[names.pop()] *= ghost_sign

    # symmetry factor from parallel identical gluon edges (independent of the route weight)
    sym = {"k1": 1, "k2": 1}
    groups = {}
    for name, es in loops.items():
        for e in es:
            if edge_kind(e["pdg"]) == "g":
                key = (name, tuple(sorted((e["source"], e["target"]))))
                groups[key] = groups.get(key, 0) + 1
    for (name, _), c in groups.items():
        for i in range(2, c + 1):
            sym[name] *= i

    # ---- branches over four-gluon colour structures
    branches = [([], {"k1": Expr.scalar(R(1)), "k2": Expr.scalar(R(1)), "tree": Expr.scalar(R(1))},
                 {"k1": complex(1), "k2": complex(1), "tree": complex(1)})]
    for where, alts in branch_alternatives:
        nb = []
        for cf, lor, c in branches:
            for acf, e, ac in alts:
                l2, c2 = dict(lor), dict(c)
                l2[where] = l2[where] * e
                c2[where] = c2[where] * ac
                nb.append((cf + acf, l2, c2))
        branches = nb

    result = []
    scaleless = False
    for cf, extra, bconst in branches:
        loops_out = {}
        for name in ("k1", "k2"):
            num = lorentz[name] * extra[name]
            if name in trace_massive and closed_mass:
                res, sl = massive_integrator(num, "l" + name[1], shifts[name], fvars[name])
            else:
                res, sl = integrator(num, "l" + name[1], shifts[name], fvars[name])
            scaleless |= sl
            loops_out[name] = {
                "expr": res,
                "const": const[name] * bconst[name] * loop_sign[name] / sym[name],
                "colour_factors": [f for f in colour_factors + cf if f[0] == name],
            }
        tree = (lorentz["tree"] * extra["tree"]).scale(1 / SF**n_tree_gluons)
        total = loops_out["k1"]["expr"] * loops_out["k2"]["expr"] * tree
        result.append({
            "colour": colour_tensor([f[1:] for f in colour_factors + cf]),
            "colour_factors": [f[1:] for f in colour_factors + cf],
            "const": const["tree"] * bconst["tree"] * loops_out["k1"]["const"] * loops_out["k2"]["const"],
            "expr": total,
            "loops": loops_out,
        })
    return {
        "branches": result,
        "gluon_at_top_vertex": gluon_at_top_vertex,
        "loop_sign": loop_sign["k1"] * loop_sign["k2"],
        "fermion_loops": fermion_loops,
        "ghost_loops": ghost_loops,
        "symmetry_factor": sym["k1"] * sym["k2"],
        "scaleless": scaleless,
        "loop_lines": [len(loops["k1"]), len(loops["k2"])],
        "tree_gluon_propagators": n_tree_gluons,
        "tree_gluon_edges": tree_edges,
        "top_gluon_vertex": top_gluon_vertex,
        "vertex_loop": vloop,
        "massive_loops": sorted(trace_massive),
    }


def loop_colour(factors, open_labels):
    """Colour tensor of one loop subgraph with the given open labels (in that order)."""
    return colour_tensor([f[1:] for f in factors], out_labels=open_labels)


def colour_tensor(factors, out_labels=("A", "B", "i", "j")):
    """Contract vertex colour tensors; open labels A, B (adjoint), i, j (fundamental)."""
    letters = iter("abcdefghklmnopqrstuvwxyzCDEFGHIKLMNOPQRSTUVWXYZ")
    lab = {}

    def L(x):
        if x not in lab:
            lab[x] = next(letters)
        return lab[x]

    for k in out_labels:
        L(k)
    ops, specs = [], []
    ffcount = 0
    for kind, labels in factors:
        if kind == "f":
            ops.append(F_ABC)
            specs.append("".join(L(x) for x in labels))
        elif kind == "T":
            g, o, i = labels
            ops.append(T)
            specs.append(L(g) + L(o) + L(i))
        elif kind == "ff":
            x, y, z, w = labels
            ffcount += 1
            e = f"__ff{ffcount}"
            ops += [F_ABC, F_ABC]
            specs += [L(x) + L(y) + L(e), L(z) + L(w) + L(e)]
        elif kind == "d":
            o, i = labels
            ops.append(np.eye(3))
            specs.append(L(o) + L(i))
        elif kind == "delta":
            pass
    out = "".join(L(k) for k in out_labels)
    return np.einsum(",".join(specs) + "->" + out, *ops)
