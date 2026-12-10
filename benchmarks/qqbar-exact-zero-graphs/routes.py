"""Reading of native routed graph records (the JSON produced by the pp_tth route generator).

A route record describes one fixed-label two-loop graph of d(p1) dbar(p2) -> t(pt) tbar(ptbar) H(pH):

* ``external_vertices`` = [vertex of d(p1), of dbar(p2), of t(pt), of tbar(ptbar), of H(pH)];
  the external legs are edges 0..4 in the same order.
* ``edges``: internal lines.  ``pdg`` is the PDG code of the particle flowing from ``source`` to
  ``target`` (21 gluon, 9000005 ghost, 1 down quark, 6 top, 25 Higgs; a negative code is the
  antiparticle, i.e. the fermion arrow points from target to source).  ``coeff`` = the signed
  source-to-target momentum in the basis [k1, k2, p1, p2, pt, ptbar] (k1, k2 the native loop momenta;
  pH = p1 + p2 - pt - ptbar).  ``mass`` is zero, top or higgs.
* ``family.propagators``: the distinct loop-momentum-dependent denominators of the record's integral family,
  written in the family loop momenta l1, l2 (coefficients over [l1, l2, p1, p2, pt, ptbar]), each with its
  mass; ``powers`` gives how many lines of the graph sit on each denominator.  ``transform.new_from_native``
  gives l1, l2 in the line basis: l_i = sum_j T[i][j] (k1, k2, p1, p2, pt, ptbar)_j (``line_basis_coeff``).
* ``vertices``: vertex id -> vertex rule name of the embedded Standard Model (only used for display;
  colour is derived from the attached fields).

Standard library only.
"""
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIGHT = {1, 2, 3, 4, 5}
TOP, GLUON, GHOST, HIGGS = 6, 21, 9000005, 25
MOMENTA = ["k1", "k2", "p1", "p2", "pt", "ptbar"]
CANONICAL = ["l1", "l2", "p1", "p2", "pt", "ptbar"]   # loop momenta of the record's integral family
EXTERNAL_NAMES = ["d(p1)", "dbar(p2)", "t(pt)", "tbar(ptbar)", "H(pH)"]
PARTICLE = {1: "d", -1: "dbar", 6: "t", -6: "tbar", 21: "g", 9000005: "ghost", -9000005: "antighost", 25: "H"}


def load_routes(path=HERE / "fixtures" / "routes.json.gz"):
    with gzip.open(path, "rt") as fh:
        doc = json.load(fh)
    return doc, {r["id"]: r for r in doc["routes"]}


def momentum_string(coeff, names=MOMENTA):
    out = []
    for c, name in zip(coeff, names):
        if c == 0:
            continue
        sign = "-" if c < 0 else "+"
        mag = "" if abs(c) == 1 else "%d*" % abs(c)
        out.append("%s %s%s" % (sign, mag, name))
    if not out:
        return "0"
    s = " ".join(out)
    return s[2:] if s.startswith("+ ") else "-" + s[2:]


def line_basis_coeff(coeff, new_from_native):
    """a family denominator a*l1 + b*l2 + q (coefficients over l1, l2, p1, p2, pt, ptbar) rewritten in the line basis
    (k1, k2, p1, p2, pt, ptbar), with l_i = sum_j new_from_native[i][j] * (k1, k2, p1, p2, pt, ptbar)_j"""
    out = [0, 0] + list(coeff[2:])
    for i in (0, 1):
        for j in range(6):
            out[j] += coeff[i] * new_from_native[i][j]
    return out


def vertex_legs(route):
    """vertex -> list of legs (label, kind, flow); kind F (colour triplet line) / A (adjoint) / S (colour singlet);
    flow for F legs is 'out' if the fermion arrow leaves the vertex along this leg, 'in' otherwise."""
    q, qb, t, tb, h = route["external_vertices"]
    legs = {int(v): [] for v in route["vertices"]}
    legs[q].append(("q", "F", "in"))      # incoming quark: arrow enters the vertex
    legs[qb].append(("qb", "F", "out"))   # incoming antiquark: arrow leaves the vertex
    legs[t].append(("t", "F", "out"))     # outgoing top: arrow leaves the vertex
    legs[tb].append(("tb", "F", "in"))    # outgoing antitop: arrow enters the vertex
    legs[h].append(("H", "S", None))
    for e in route["edges"]:
        lab, p, a, b = "e%d" % e["edge"], e["pdg"], e["source"], e["target"]
        if abs(p) in LIGHT or abs(p) == TOP:
            src, dst = (a, b) if p > 0 else (b, a)
            legs[src].append((lab, "F", "out"))
            legs[dst].append((lab, "F", "in"))
        elif abs(p) in (GLUON, GHOST):
            legs[a].append((lab, "A", None))
            legs[b].append((lab, "A", None))
        elif p == HIGGS:
            legs[a].append((lab, "S", None))
            legs[b].append((lab, "S", None))
        else:
            raise ValueError("unknown field %s" % p)
    return legs


def n_quartic(route):
    return sum(1 for legs in vertex_legs(route).values() if sum(1 for x in legs if x[1] == "A") == 4)


def edge_number(label):
    return int(label[1:]) if label.startswith("e") else -1
