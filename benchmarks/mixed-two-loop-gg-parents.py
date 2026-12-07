"""Make a stable-id manifest of gg diagrams with one closed light and one
closed top quark. Use the linear one-flavour file and optional full gg file.
"""

import argparse
import json
from collections import Counter
from pathlib import Path


def vertices(graph, component):
    return {
        v
        for e in graph["edges"]
        if e["edge"] in component["edges"]
        for v in (e["source"], e["target"])
    }


BRIDGES = {
    "K": (0, 0, 1, 1),
    "S": (1, 1, 0, 0),
    "R1": (0, 1, -1, -1),
    "R2": (1, 0, -1, -1),
}


def bridge_name(shift):
    return next(
        k for k, v in BRIDGES.items() if tuple(shift) in (v, tuple(-x for x in v))
    )


def parent(graph):
    closed = [c for c in graph["fermions"] if not c["external"]]
    if sorted(c["pdg"] for c in closed) != [1, 6]:
        return None
    light = next(c for c in closed if c["pdg"] == 1)
    top = next(c for c in closed if c["pdg"] == 6)
    opened = next(
        c for c in graph["fermions"] if c["external"] == [2, 3] and c["pdg"] == 6
    )
    locations = {
        name: vertices(graph, component)
        for name, component in [
            ("closed_light", light),
            ("closed_top", top),
            ("open_top", opened),
        ]
    }
    higgs = graph["external_vertices"][4]
    attachments = [
        next((name for name, vs in locations.items() if v in vs), "gluon_vertex")
        for v in graph["external_vertices"][:2]
    ]
    on = [name for name, vs in locations.items() if higgs in vs]
    assert len(on) == 1 and on[0] in ("closed_top", "open_top")
    l, t = len(light["edges"]), len(top["edges"])
    if on[0] == "open_top":
        grouping = {
            (2, 2): "open_H_double_bubble",
            (2, 3): "open_H_heavy_triangle_light_bubble",
            (3, 2): "open_H_light_triangle_heavy_bubble",
        }[l, t]
    elif (l, t) == (2, 4):
        grouping = "closed_H_top_box_light_bubble"
    elif (l, t) == (3, 3):
        grouping = (
            "closed_H_double_triangle_both_beams_on_light"
            if attachments.count("closed_light") == 2
            else "closed_H_double_triangle_one_beam_on_each"
        )
    else:
        assert (l, t) == (2, 3)
        grouping = {
            (
                "closed_top",
                "gluon_vertex",
            ): "closed_H_top_triangle_light_bubble_other_beam_on_gluon",
            ("closed_top", "open_top"): "closed_H_top_triangle_light_bubble_Compton",
            (
                "gluon_vertex",
                "gluon_vertex",
            ): "closed_H_top_triangle_light_bubble_both_beams_on_gluon",
        }[tuple(sorted(attachments))]
    row = {
        "graph": graph["name"],
        "id": graph["id"],
        "class": grouping,
        "higgs_fermion_line": on[0],
        "higgs_vertex": higgs,
        "higgs_vertex_rule": graph["vertices"][str(higgs)],
        "beam_attachments": attachments,
        "beam_vertices": graph["external_vertices"][:2],
        "closed_light_trace_edges": light["edges"],
        "closed_top_trace_edges": top["edges"],
        "open_top_edges": opened["edges"],
        "native_weight": graph["weight"],
        "gluon_bridges": [
            {"edge": e["edge"], "shift": e["coeff"][2:]}
            for e in graph["edges"]
            if e["slot"] is None and e["pdg"] == 21
        ],
    }
    if on[0] == "closed_top":
        attached_to_top = [i for i, v in enumerate(attachments) if v == "closed_top"]
        if t == 4:
            massive = "Box"
            routing = "K"
        else:
            massive = "Compton" if "open_top" in attachments else "Triangle"
            routing = f"R{attached_to_top[0] + 1}" if attached_to_top else "S"
        bubble = None
        if l == 2:
            hits = [
                e
                for e in graph["edges"]
                if e["edge"] not in light["edges"]
                and (
                    e["source"] in locations["closed_light"]
                    or e["target"] in locations["closed_light"]
                )
            ]
            assert len(hits) == 2 and all(
                e["pdg"] == 21 and e["slot"] is None for e in hits
            )
            sides = {bridge_name(e["coeff"][2:]) for e in hits}
            assert len(sides) == 1
            bubble = sides.pop()
        row["massive_current"] = {
            "parent": massive,
            "routing": routing,
            "light_insertion": "vacuum" if bubble else "proper_triangle",
            "vacuum_bridge": bubble,
        }
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("one_light", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--full-five", type=Path)
    args = parser.parse_args()
    native = json.loads(args.one_light.read_text())
    assert native["channel"] == "gg" and native["active_light_flavours"] == 1
    rows = [r for g in native["routes"] if (r := parent(g))]
    assert len(rows) == len({r["id"] for r in rows}) == 50
    if args.full_five:
        full = json.loads(args.full_five.read_text())
        assert (
            full["channel"] == "gg"
            and full["selection"] == "full-labelled"
            and full["active_light_flavours"] == 5
        )
        by_id = {
            g["id"]: g
            for g in full["routes"]
            if sorted(c["pdg"] for c in g["fermions"] if not c["external"]) == [1, 6]
        }
        assert {r["id"] for r in rows} == by_id.keys()
        for row in rows:
            other = parent(by_id[row["id"]])
            assert all(v == other[k] for k, v in row.items() if k != "graph")
            row["full_five_flavour_graph"] = other["graph"]
    classes = Counter(r["class"] for r in rows)
    attachment = Counter(r["higgs_fermion_line"] for r in rows)
    assert attachment == {"open_top": 12, "closed_top": 38}
    doc = {
        "process": "Bare two-loop gg to ttbar H, coefficient of n_l n_h with one representative down flavour and one top.",
        "normalization": "Each listed diagram carries one closed light and one closed heavy trace. Multiply this one-flavour coefficient by n_l n_h. The open external top line has fixed labelled endpoints.",
        "selection": "Membership of the external Higgs vertex in the closed or open top edge set determines the Higgs attachment. Beams are [p1,p2]; bridge shifts are signed in [p1,p2,pt,ptbar].",
        "colour": "Each entry is a native labelled graph. A graph can contribute to multiple colour tensors, including the eight Compton parents.",
        "pinned_hepkit": "cd79757a5285b44dbe29feed37040a731ace795e",
        "groups": classes,
        "massive_current_momenta": BRIDGES,
        "closed_H_massive_current_counts": Counter(
            f"{p['parent']}_{p['routing']}_{p['light_insertion']}_{p['vacuum_bridge'] or 'no_bubble'}"
            for row in rows
            if (p := row.get("massive_current"))
        ),
        "higgs_attachment_counts": attachment,
        "parents": rows,
    }
    args.output.write_text(json.dumps(doc, indent=2) + "\n")


if __name__ == "__main__":
    main()
