"""Connectivity census of the 56 coupled one-flavour q qbar routes: which ones are primitive corrections of
the incoming q qbar -> g* vertex, and their five-flavour copies.

Criteria (own code; the flavour-blind structural key is imported from the public census for the 5-flavour map):
  * 'incoming-side only': no loop-dependent edge touches a top-line vertex (V_137/V_141) and the top line is
    tree level; exactly one gluon (g*) joins the incoming side to the top line.
  * 'current self-energy': the external q and qbar share one vertex (the loops dress the s-channel gluon) ->
    excluded (radiative gluon self-energy / s-channel vacuum polarisation, separately established).
  * 'vertex correction': q and qbar attach at different vertices; sub-classified by the closed light loop
    (2 edges: dressed internal gluon; 3 edges with three gluon legs: closed light triangle) and by the
    presence of a g g g vertex.
  python -B census.py OUT.json

Ported from the producer's census_incoming.py; additions: pinned inputs (compressed and decoded), the
explicit role of every incoming-vertex graph (release / calibration / control), and per-copy flavours.
"""
import collections
import gzip
import json
import sys

from common import ONE, FIVE, ROOT, sha_bytes, sha_decoded, require_pins

sys.path.insert(0, str(ROOT / "benchmarks/qqbar-bridge-partners"))
import census_partners as CP  # noqa: E402  (shared: analyse() 'coupled' flag and norm_key only)

TOPV = ("V_137", "V_141")


def classify(r):
    q, qb, t, tb, H = r["external_vertices"]
    top = {int(v) for v, n in r["vertices"].items() if n in TOPV}
    ld = lambda e: bool(e["coeff"][0] or e["coeff"][1])
    loop_on_top = any(ld(e) and (e["source"] in top or e["target"] in top) for e in r["edges"])
    if loop_on_top:
        return "top-side loop (not incoming vertex)", None
    gstar = [e for e in r["edges"] if e["pdg"] == 21 and (e["source"] in top or e["target"] in top)]
    if len(gstar) != 1:
        return "other", None
    if q == qb:
        return "current self-energy (excluded)", None
    closed = [f for f in r["fermions"] if not f["external"]]
    nggg = sum(1 for n in r["vertices"].values() if n == "V_36")
    if len(closed) != 1:
        return "other incoming", None
    ne = len(closed[0]["edges"])
    if ne == 2 and nggg == 0:
        return "incoming vertex: Abelian, dressed exchanged gluon (C_F - C_A/2) T_F", None
    if ne == 2 and nggg == 1:
        return "incoming vertex: g g g, one dressed internal gluon (CLASS)", "dressed"
    if ne == 3 and nggg == 0:
        return "incoming vertex: closed light triangle (CLASS)", "triangle"
    return "incoming vertex: other", None


ROLE = {"D032": "release", "D034": "release", "D037": "release", "D039": "release",
        "D096": "release", "D097": "release", "D104": "release", "D105": "release",
        "D030": "calibration (released 12-partner g g g vertex x light bubble)",
        "D035": "calibration (released 12-partner g g g vertex x light bubble)",
        "D094": "calibration (released 12-partner Abelian vertex x light bubble)",
        "D102": "calibration (released 12-partner Abelian vertex x light bubble)",
        "D098": "control (Abelian dressed exchange, (C_F - C_A/2) T_F; published historic series)",
        "D106": "control (Abelian dressed exchange, (C_F - C_A/2) T_F; published historic series)"}


def main(outp):
    require_pins()
    A = json.loads(gzip.open(ONE).read())
    F = json.loads(gzip.open(FIVE).read())
    rows = []
    for r in A["routes"]:
        a = CP.analyse(r)
        if a["class"] != "coupled":
            continue
        c, sub = classify(r)
        hb = "H next to t" if r["external_vertices"][4] == r["external_vertices"][2] else "H next to tbar"
        rows.append({"name": r["name"], "id": r["id"], "class": c, "sub": sub, "born_diagram": hb,
                     "weight": r["weight"]})
    by_key1 = {CP.norm_key(r): r["id"] for r in A["routes"]}
    five = collections.defaultdict(list)
    for r in F["routes"]:
        p = by_key1.get(CP.norm_key(r))
        fl = sorted({abs(f["pdg"]) for f in r["fermions"] if not f["external"] and abs(f["pdg"]) in CP.LIGHT})
        five[p].append({"id": r["id"], "name": r["name"], "closed_flavours": fl})
    cls = [x for x in rows if x["sub"]]
    out = {"schema": "qqbar-coupled-incoming-census/1",
           "input_sha256": {"one_gz_bytes": sha_bytes(ONE), "one_decoded": sha_decoded(ONE),
                            "five_gz_bytes": sha_bytes(FIVE), "five_decoded": sha_decoded(FIVE)},
           "roles": {r["name"]: {"id": r["id"], "role": ROLE[r["name"]], "census_class": CP.analyse(r)["class"],
                                 "born_diagram": "H next to t" if r["external_vertices"][4] == r["external_vertices"][2] else "H next to tbar"}
                     for r in A["routes"] if r["name"] in ROLE},
           "incoming_vertex_routes": sorted(x["name"] for x in rows if x["class"].startswith("incoming vertex")),
           "coupled_one_flavour": len(rows),
           "counts": dict(collections.Counter(x["class"] for x in rows)),
           "rows": rows,
           "class_one_flavour": [x["id"] for x in cls],
           "class_five_flavour": {x["id"]: five[x["id"]] for x in cls},
           "class_five_flavour_count": sum(len(five[x["id"]]) for x in cls),
           "five_flavour_routes": len(F["routes"])}
    json.dump(out, open(outp, "w"), indent=1)
    print(json.dumps(out["counts"], indent=1))
    for x in rows:
        if "incoming" in x["class"] or "self-energy" in x["class"]:
            print(x["name"], x["id"], x["born_diagram"], "|", x["class"])
    print("class five-flavour copies:", out["class_five_flavour_count"],
          {k: sorted(f for y in v for f in y["closed_flavours"]) for k, v in out["class_five_flavour"].items()})


if __name__ == "__main__":
    main(sys.argv[1])
