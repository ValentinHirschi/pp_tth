"""Classify every signed native graph with two closed light-quark traces."""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path


def classify(graph, channel):
    closed = [f for f in graph["fermions"] if not f["external"]]
    if len(closed) != 2 or any(not 1 <= abs(f["pdg"]) <= 5 for f in closed):
        return None
    assert not graph["ghosts"]
    sign = 1 if channel == "gg" else -1
    assert graph["weight"] == f"ExternalFermionOrderingSign({sign})/AutG(1)"
    p1, p2, top, antitop, higgs = graph["external_vertices"]
    assert (higgs == top) != (higgs == antitop)
    attachment = "top" if higgs == top else "antitop"
    edges = {e["edge"]: e for e in graph["edges"]}
    gluons = [e for e in edges.values() if e["pdg"] == 21]
    for edge in gluons:
        assert edge["slot"] is None
        assert tuple(edge["coeff"]) in ((0, 0, 1, 1, 0, 0), (0, 0, -1, -1, 0, 0))
    sizes = sorted(len(f["edges"]) for f in closed)
    if sizes == [2, 2]:
        assert p1 == p2 and len(gluons) == 3
        bridges = [e for e in gluons if p1 in (e["source"], e["target"])]
        assert len(bridges) == 1
        bridge = bridges[0]
        near_beam = bridge["target"] if bridge["source"] == p1 else bridge["source"]
        near = [
            f
            for f in closed
            if any(
                near_beam in (edges[i]["source"], edges[i]["target"])
                for i in f["edges"]
            )
        ]
        assert len(near) == 1
        other = next(f for f in closed if f is not near[0])
        flavours = (near[0]["pdg"], other["pdg"])
        return f"bubble-near-beams/bubble-near-top,H-{attachment}", flavours
    assert channel == "gg" and sizes == [2, 3] and len(gluons) == 2 and p1 != p2
    bubble, triangle = sorted(closed, key=lambda f: len(f["edges"]))
    direct = [
        edges[i]
        for i in triangle["edges"]
        if {edges[i]["source"], edges[i]["target"]} == {p1, p2}
    ]
    assert len(direct) == 1
    edge = direct[0]
    sign = (edge["source"] == p1) == (edge["pdg"] > 0)
    orientation = "1-to-2" if sign else "2-to-1"
    return f"triangle-{orientation}/bubble,H-{attachment}", (
        triangle["pdg"],
        bubble["pdg"],
    )


def audit(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    assert data["generation"]["completed"]
    channel = data["channel"]
    assert channel in ("gg", "qqbar")
    nf = data["active_light_flavours"]
    labels = range(1, nf + 1)
    expected = {(i, j) for i in labels for j in labels}
    shapes = defaultdict(Counter)
    representatives = {}
    ids = set()
    for graph in data["routes"]:
        match = classify(graph, channel)
        if match is None:
            continue
        shape, pair = match
        assert graph["id"] not in ids
        ids.add(graph["id"])
        shapes[shape][pair] += 1
        if pair == (1, 1):
            representatives[shape] = {
                "native_name": graph["name"],
                "native_id": graph["id"],
            }
    assert len(shapes) == (6 if channel == "gg" else 2)
    assert all(
        set(counts) == expected and set(counts.values()) == {1}
        for counts in shapes.values()
    )
    assert not (ids & set(data["singular_sectors"]["proven_scaleless_ids"]))
    assert not (ids & set(data["singular_sectors"]["external_insertions"]))
    return {
        "channel": channel,
        "active_light_flavours": nf,
        "selection": data["selection"],
        "source": path.name,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "native_retained_process_graphs": data["generation"]["retained_count"],
        "selected_double_light_graphs": len(ids),
        "native_automorphism_denominator": 1,
        "native_external_fermion_ordering_sign": 1 if channel == "gg" else -1,
        "identified_external_self_insertions": 0,
        "identified_scaleless": 0,
        "s_channel_bridge_momentum": "±(p1+p2)",
        "first_flavour_in_order": "beam-side bubble or oriented triangle",
        "templates": [
            {
                "shape": s,
                "count": sum(counts.values()),
                "ordered_flavour_pairs": len(counts),
                "graphs_per_ordered_flavour_pair": 1,
                "down_down": representatives[s],
            }
            for s, counts in sorted(shapes.items())
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path, nargs="+")
    args = parser.parse_args()
    print(
        json.dumps(
            {
                "schema": "pp-tth-double-light-directed-graph-census-v1",
                "inventories": [audit(p) for p in args.inventory],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
