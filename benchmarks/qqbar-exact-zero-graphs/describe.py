"""Human-readable description of a route record, and the structural colour check C3.

C3 (explains the colour zeros, used as a third, structural check):  in the convention [T^a, T^b] = i f^{abc} T^c,
Tr(T^a T^b) = delta^{ab}/2, for every N

    f^{abc} T^b T^x T^c = -(i/4) delta^{ax} 1                                         (*)

(derivation in the README).  A quark line on which three consecutive gluon attachments T^b T^x T^c have their
two outer gluons b, c meeting at one three-gluon vertex f^{abc} (the "crossed" or non-planar vertex
sub-graph) therefore acts as a colour singlet in the quark indices.  If the middle gluon x and the third leg
a of that vertex then meet at a second three-gluon vertex, the colour tensor contains delta^{ax} f^{axg} = 0
and vanishes entirely; if x and a end on the other quark line, that line receives the singlet delta^{ax} 1
and the graph is pure colour singlet in the q qbar channel, orthogonal to the octet Born.
"""
from routes import CANONICAL, EXTERNAL_NAMES, PARTICLE, line_basis_coeff, momentum_string, vertex_legs
import colour_traces as C2

FIELD = {1: "d quark", 6: "top quark", 21: "gluon", 9000005: "ghost", 25: "Higgs"}


def _vertex_kind(legs):
    F = [x for x in legs if x[1] == "F"]
    A = [x for x in legs if x[1] == "A"]
    S = [x for x in legs if x[1] == "S"]
    if len(F) == 2 and len(A) == 1:
        return "quark-quark-gluon, colour (T^a)_{out,in}"
    if len(F) == 2 and len(S) == 1:
        return "top-top-Higgs, colour delta"
    if len(A) == 3:
        return "three-gluon or ghost-ghost-gluon, colour f^{abc}"
    if len(A) == 4:
        return "four-gluon, colour sum of three f f structures"
    return "?"


def describe(route):
    q, qb, t, tb, h = route["external_vertices"]
    ext = {}
    for name, v in zip(EXTERNAL_NAMES, route["external_vertices"]):
        ext.setdefault("v%d" % v, []).append(name)
    lines = []
    for e in route["edges"]:
        p = e["pdg"]
        name = FIELD[abs(p)]
        if abs(p) in (1, 6):
            arrow = "fermion arrow v%d -> v%d" % ((e["source"], e["target"]) if p > 0 else (e["target"], e["source"]))
        elif abs(p) == 9000005:
            arrow = "ghost arrow v%d -> v%d" % ((e["source"], e["target"]) if p > 0 else (e["target"], e["source"]))
        else:
            arrow = "undirected"
        lines.append({"line": "e%d" % e["edge"], "field": name, "mass": e["mass"],
                      "from_to": "v%d -> v%d" % (e["source"], e["target"]),
                      "momentum_from_to": momentum_string(e["coeff"]), "arrow": arrow,
                      "in_loop": bool(e["coeff"][0] or e["coeff"][1])})
    verts = []
    for v, legs in sorted(vertex_legs(route).items()):
        verts.append({"vertex": "v%d" % v, "rule": route["vertices"][str(v)], "kind": _vertex_kind(legs),
                      "legs": [x[0] for x in legs], "external_legs": ext.get("v%d" % v, [])})
    T = route["transform"]["new_from_native"]
    dens = []
    for p, n in zip(route["family"]["propagators"], route["powers"]):
        line_basis = line_basis_coeff(p["coeff"], T)
        on_it = ["e%d" % e["edge"] for e in route["edges"]
                 if e["coeff"] == line_basis or e["coeff"] == [-c for c in line_basis]]
        assert len(on_it) == n, (route["name"], p, on_it, n)
        dens.append({"momentum_in_line_basis": momentum_string(line_basis),
                     "momentum_in_family_basis": momentum_string(p["coeff"], CANONICAL),
                     "mass": p["mass"], "lines_on_it": n, "lines": on_it})
    transform = {"l1": momentum_string(T[0]), "l2": momentum_string(T[1]),
                 "note": "family loop momenta l1, l2 of the record's integral family, in the line basis (k1, k2, p1, "
                         "p2, pt, ptbar) of 'lines'; a denominator a*l1 + b*l2 + q is the line momentum "
                         "a*(l1) + b*(l2) + q with these substituted (record field transform.new_from_native)"}
    light, top, loops, gauge = C2.read_graph(route)
    word = lambda w: " ".join("T^{%s}" % x.replace("g", "e") for x in w) or "1"
    colour = "(%s)_{dbar,d} (%s)_{t,tbar}" % (word(light), word(top))
    for g in gauge:
        labels = ",".join(x.replace("g", "e") for x in g)
        colour += (" f^{%s}" % labels) if len(g) == 3 else (" V4[%s]" % labels)
    return {"external_legs": ext, "lines": lines, "vertices": verts, "loop_denominators": dens,
            "family_loop_momenta": transform,
            "colour_tensor": colour,
            "colour_convention": "line labels e<n> double as colour indices; words are arrow-ordered products "
                                 "(leftmost = last attachment before the arrow leaves the line); f legs in "
                                 "increasing edge number; V4 = the four-gluon colour structures"}


def crossed_substructure(route):
    """C3: find three consecutive attachments b x c on a quark line whose outer gluons b, c meet at one
    three-gluon vertex with third leg a; classify what x and a do."""
    light, top, loops, gauge = C2.read_graph(route)
    three = [g for g in gauge if len(g) == 3]
    found = []
    for line_name, w in (("light", light), ("top", top)):
        for i in range(len(w) - 2):
            b, x, c = w[i], w[i + 1], w[i + 2]
            for g in three:
                if b in g and c in g and b != c:
                    a = [y for y in g if y not in (b, c)][0]
                    if any(x in h and a in h for h in three if h is not g):
                        fate = "zero-tensor: x and a meet at a second three-gluon vertex, delta^{ax} f^{ax.} = 0"
                    elif len(w) == 3:
                        fate = ("singlet-line: b x c is the whole %s line, which is therefore proportional to the "
                                "unit matrix; the octet (Born) projection vanishes" % line_name)
                    else:
                        fate = "other (not used by the claim)"
                    found.append({"line": line_name, "outer": [b.replace("g", "e"), c.replace("g", "e")],
                                  "middle": x.replace("g", "e"), "third_leg": a.replace("g", "e"), "consequence": fate})
    return found
