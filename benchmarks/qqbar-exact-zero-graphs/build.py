"""Write graphs.json (the list of the 24 graphs with self-contained descriptions) and controls.json from
selection.json and fixtures/routes.json.gz.  Deterministic; verify.py rebuilds both in memory and requires them
to be identical to the shipped files.

    python3 -B build.py            # rewrite graphs.json and controls.json
"""
import hashlib
import json
from pathlib import Path

import describe as DS
from routes import load_routes

HERE = Path(__file__).resolve().parent


def route_sha(route):
    return hashlib.sha256(json.dumps(route, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def build():
    sel = json.load(open(HERE / "selection.json"))
    doc, routes = load_routes()
    graphs = []
    for g in sel["graphs"]:
        r = routes[g["id"]]
        assert r["name"] == g["name"], (g, r["name"])
        graphs.append({
            "id": g["id"], "name": g["name"], "class": g["class"], "type": g["type"],
            "inventory_family": g["inventory_family"], "trace_class": r["trace_class"],
            "route_sha256": route_sha(r),
            "claim": ("the bare graph vanishes in dimensional regularisation (scaleless integral), "
                      "hence also its two-loop x Born interference" if g["class"] == "scaleless" else
                      "its colour factor projected on the octet Born colour tensor vanishes for every N, "
                      "hence its two-loop x Born interference vanishes"),
            "topology": sel["types"][g["type"]]["topology"],
            "description": DS.describe(r),
            "crossed_substructure": DS.crossed_substructure(r) if g["class"] == "colour" else None,
        })
    controls = []
    for c in sel["controls"]:
        r = routes[c["id"]]
        assert r["name"] == c["name"], (c, r["name"])
        row = {"id": c["id"], "name": c["name"], "control_for": c["control_for"],
               "inventory_family": c["inventory_family"], "trace_class": r["trace_class"],
               "route_sha256": route_sha(r), "why": c["why"]}
        if "expected_failure" in c:          # the independent reviewer's own controls (D387, D378)
            row.update(source=c["source"], expected_failure=c["expected_failure"])
        controls.append(dict(row, description=DS.describe(r)))
    head = {"schema": "qqbar-exact-zero-graphs/list/1",
            "process": "d(p1) dbar(p2) -> t(pt) tbar(ptbar) H(pH), pH = p1 + p2 - pt - ptbar; two-loop QCD, no "
                       "closed quark loop (n_l^0, no closed top loop); Feynman gauge; ghosts included",
            "interference": "2 Re <Born|two-loop graph>, colour summed, Born = the tree q qbar -> g* -> t tbar H "
                            "graphs, colour tensor sum_g (T^g)_{dbar,d} (T^g)_{t,tbar}",
            "generator": "pp_tth generate_qcd(Channel::Qqbar, 2, tt_h_model(), &[1], GenerationOptions::default()) "
                         "via generate_full_qqbar(model, 1) of generator/inventory-full-qqbar.patch; example "
                         "generator/qqbar_full_inventory.rs, invoked as `qqbar_full_inventory 1 OUT.json`",
            "census": doc["census"]}
    return dict(head, graphs=graphs), dict(head, schema="qqbar-exact-zero-graphs/controls/1", controls=controls)


def dumps(obj):
    return json.dumps(obj, indent=1, sort_keys=False) + "\n"


if __name__ == "__main__":
    g, c = build()
    (HERE / "graphs.json").write_text(dumps(g))
    (HERE / "controls.json").write_text(dumps(c))
    print("wrote graphs.json (%d) and controls.json (%d)" % (len(g["graphs"]), len(c["controls"])))
