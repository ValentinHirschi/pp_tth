"""Match the two massless s-channel currents to generated HEPKit diagrams.

Run with the JSON-lines output of the one-light qq two-loop inventory.
Uses graph incidence, flavour and propagator momenta independently of the
displayed D-numbers. Output contains the matching native graph identifiers.
"""
import argparse
import collections
import hashlib
import json
from pathlib import Path


def endpoints(edge):
    return {v for v in (edge["source"], edge["target"]) if v is not None}


def classify(graph):
    cycle_ids = graph["closed_quark_edges"]
    if len(cycle_ids) != 1 or len(graph["closed_quark_flavours"]) != 1:
        return None
    edges = {e["edge"]: e for e in graph["edges"]}
    cycle = [edges[i] for i in cycle_ids[0]]
    if any(not e["massless"] or not 1 <= abs(e["pdg"]) <= 5 for e in cycle):
        return None
    attached = {
        e["external_index"]: next(iter(endpoints(e))) for e in edges.values()
        if e["external"] and len(endpoints(e)) == 1
    }
    if len(attached) != 5 or attached[4] not in (attached[2], attached[3]):
        return None
    gluons = [e for e in edges.values() if not e["external"] and e["pdg"] == 21]
    loop_vertices = set().union(*(endpoints(e) for e in cycle))
    if len(cycle) == 4 and attached[0] == attached[1]:
        interior = [e for e in gluons if endpoints(e) <= loop_vertices]
        if len(interior) != 1:
            return None
        # Adjacent attachments on the quark trace decorate one propagator;
        # opposite vertices generate the exchanged-gluon five-line corner.
        same_leg = any(endpoints(e) == endpoints(interior[0]) for e in cycle)
        role = "radiative_self_energy" if same_leg else "radiative_vertex"
        propagators = cycle + interior
    elif len(cycle) == 2 and attached[0] != attached[1]:
        dressing = [e for e in gluons if len(endpoints(e) & loop_vertices) == 1]
        if len(dressing) != 2:
            return None
        ends = set().union(*(endpoints(e) - loop_vertices for e in dressing))
        if ends != {attached[0], attached[1]}:
            return None
        outer = [e for e in edges.values() if not e["external"] and e not in cycle
                 and abs(e["pdg"]) <= 5 and e["massless"]]
        if len(outer) != 2 or not (endpoints(outer[0]) & endpoints(outer[1])):
            return None
        role = "incoming_vertex_with_light_bubble"
        propagators = cycle + dressing + outer
    else:
        return None
    colours = {
        "radiative_self_energy": {
            "full_graph": "C_F T_F", "SU3": "2/3",
            "included_in_radiative_Abelian_current": "C_F T_F", "residual": "0"},
        "radiative_vertex": {
            "full_graph": "(C_F-C_A/2) T_F", "SU3": "-1/12",
            "included_in_radiative_Abelian_current": "C_F T_F", "included_SU3": "2/3",
            "residual": "-C_A T_F/2", "residual_SU3": "-3/4",
            "residual_Ward_pmu_pnu_over_sS": "2 C_A T_F (D-2)/3",
            "residual_completion": "remaining non-Abelian vacuum graphs"},
        "incoming_vertex_with_light_bubble": {
            "full_graph": "(C_F-C_A/2) T_F", "SU3": "-1/12",
            "included_in_incoming_octet_vertex": "full bare physical colour",
            "subtraction": "MS-bar light vacuum subdivergence in this vertex"},
    }
    return {
        "role": role, "graph_name": graph["name"], "native_id": graph["id"],
        "colour": colours[role],
        "open_H_attachment": "top" if attached[4] == attached[2] else "antitop",
        "closed_flavour_pdg": graph["closed_quark_flavours"][0],
        "loop_quark_edges": cycle_ids[0],
        "propagators": [{k: e[k] for k in ("edge", "pdg", "loops", "shift", "source", "target")}
                        for e in propagators],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path)
    source = parser.parse_args().inventory
    raw = source.read_bytes()
    records = [json.loads(line) for line in raw.splitlines() if line.strip()]
    if not records or any(r["channel"] != "qqbar" for r in records):
        raise ValueError("a nonempty qqbar graph inventory is required")
    ids = {r["graph"]["id"] for r in records}
    if len(ids) != len(records):
        raise ValueError("duplicate native graph identifier")
    matches = [m for row in records if (m := classify(row["graph"])) is not None]
    counts = collections.Counter((m["role"], m["open_H_attachment"]) for m in matches)
    expected = {(role, h): n for role, n in (
        ("radiative_self_energy", 2), ("radiative_vertex", 1),
        ("incoming_vertex_with_light_bubble", 1)) for h in ("top", "antitop")}
    if counts != expected:
        raise ValueError(f"incomplete or ambiguous current matching: {counts!r}")
    print(json.dumps({"inventory_sha256": hashlib.sha256(raw).hexdigest(),
                      "input_graphs": len(records), "matches": matches}, indent=2))


if __name__ == "__main__":
    main()
