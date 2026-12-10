"""Write graphs.json and controls.json from selection.json and fixtures/routes.json.gz (deterministic; verify.py
rebuilds both and requires identical files).   python3 -B build.py
"""
import gzip
import hashlib
import json
from pathlib import Path

import mechanism as M

HERE = Path(__file__).resolve().parent
BASIS = ["k1", "k2", "p1", "p2", "pt", "ptbar"]
FIELD = {1: "d quark", 2: "u quark", 3: "s quark", 4: "c quark", 5: "b quark", 6: "top quark", 21: "gluon",
         9000005: "ghost", 25: "Higgs"}
EXT = ["g(p1)", "g(p2)", "t(pt)", "tbar(ptbar)", "H(pH)"]


def load_routes():
    with gzip.open(HERE / "fixtures" / "routes.json.gz", "rt") as fh:
        doc = json.load(fh)
    return doc, {r["id"]: r for r in doc["routes"]}


def route_sha(r):
    return hashlib.sha256(json.dumps(r, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def mom(c):
    s = " ".join(("- " if v < 0 else "+ ") + ("" if abs(v) == 1 else "%d " % abs(v)) + n
                 for v, n in zip(c, BASIS) if v)
    return (s[2:] if s.startswith("+ ") else "-" + s[2:]) if s else "0"


def describe(r):
    ext = {}
    for name, v in zip(EXT, r["external_vertices"]):
        ext.setdefault("v%d" % v, []).append(name)
    lines = []
    for e in r["edges"]:
        p = e["pdg"]
        if abs(p) in (1, 2, 3, 4, 5, 6, 9000005):
            arrow = "arrow v%d -> v%d" % ((e["source"], e["target"]) if p > 0 else (e["target"], e["source"]))
        else:
            arrow = "undirected"
        lines.append({"line": "e%d" % e["edge"], "field": FIELD[abs(p)], "mass": e["mass"],
                      "between": "v%d -> v%d" % (e["source"], e["target"]),
                      "momentum": mom(e["coeff"]), "arrow": arrow, "loop_line": bool(e["coeff"][0] or e["coeff"][1])})
    word, loops, gauge = M._structure(r)
    return {"external_legs": ext, "lines": lines,
            "vertex_rules": {"v" + k: v for k, v in sorted(r["vertices"].items(), key=lambda kv: int(kv[0]))},
            "colour_reading": {"open_top_line_word": word, "closed_quark_loop_words": loops,
                               "gauge_vertices": {"v%d" % v: legs for v, legs in sorted(gauge.items())}},
            "conventions": "momenta from the first to the second vertex of 'between', in the basis k1, k2 (native loop "
                           "momenta of this record), p1, p2, pt, ptbar; pH = p1 + p2 - pt - ptbar. Words list the "
                           "gluon labels met along the fermion arrow (a1, a2 = the external gluons)."}


def build():
    sel = json.load(open(HERE / "selection.json"))
    doc, R = load_routes()
    head = {"process": "g(p1) g(p2) -> t(pt) tbar(ptbar) H(pH), two-loop QCD, Feynman gauge with ghosts, fixed-label "
                       "graphs of generate_full_gg(5, Labelled)",
            "source": doc["source"]["file"] + " at " + doc["source"]["commit"]}
    graphs = []
    for g in sel["graphs"]:
        r = R[g["id"]]
        assert r["name"] == g["name"]
        graphs.append(dict(g, route_sha256=route_sha(r), mechanism_detail=M.find(r), description=describe(r)))
    controls = []
    for c in sel["controls"]:
        r = R[c["id"]]
        assert r["name"] == c["name"]
        controls.append(dict(c, route_sha256=route_sha(r), description=describe(r)))
    return dict(head, graphs=graphs), dict(head, controls=controls)


def dumps(o):
    return json.dumps(o, indent=1) + "\n"


if __name__ == "__main__":
    g, c = build()
    (HERE / "graphs.json").write_text(dumps(g))
    (HERE / "controls.json").write_text(dumps(c))
    print("graphs.json (%d), controls.json (%d)" % (len(g["graphs"]), len(c["controls"])))
