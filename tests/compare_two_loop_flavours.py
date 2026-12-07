"""Check independent HEPKit generations at one and two or more light flavours.

  two_loop_family_inventory qqbar 1 /tmp/qq1.json
  two_loop_family_inventory qqbar 2 /tmp/qq2.json
  python -B tests/compare_two_loop_flavours.py /tmp/qq1.json /tmp/qq2.json

A closed d can be relabelled u without changing the external down-quark line.
The comparison retains charge arrows, Higgs and beam attachments, all other
vertex identities, the exact denominator family, and the native graph weight.
"""

import argparse
import json
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path


def shape(graph, channel):
    lines = [c for c in graph["fermions"] if not c["external"] and c["pdg"] < 6]
    assert len(lines) == 1, "linear sector has one closed light trace"
    closed = lines[0]
    trace = set(closed["edges"])
    external_quarks = sorted(
        (c["pdg"], c["external"]) for c in graph["fermions"] if c["external"]
    )
    expected = [(1, [0, 1]), (6, [2, 3])] if channel == "qqbar" else [(6, [2, 3])]
    assert external_quarks == expected, (graph["name"], external_quarks)

    vertices = {int(i): name for i, name in graph["vertices"].items()}
    for e in graph["edges"]:
        if e["edge"] in trace:
            for v in (e["source"], e["target"]):
                vertices[v] = "closed light quark-gluon rule"
    nodes = defaultdict(list)
    for v, name in vertices.items():
        legs = tuple(
            i for i, attach in enumerate(graph["external_vertices"]) if attach == v
        )
        nodes[name, legs].append(v)
    ordered = sorted(nodes)
    candidates = []
    for classes in product(*(permutations(nodes[colour]) for colour in ordered)):
        order = {v: i for i, v in enumerate(v for cls in classes for v in cls)}
        edges = []
        for e in graph["edges"]:
            pdg = e["pdg"]
            a, b = order[e["source"]], order[e["target"]]
            if abs(pdg) in (21, 25):
                a, b = sorted((a, b))
            elif pdg < 0:
                a, b = b, a
            species = "light-trace" if e["edge"] in trace else str(abs(pdg))
            edges.append((species, a, b))
        candidates.append(tuple(sorted(edges)))
    classes = tuple((c, len(nodes[c])) for c in ordered)
    family = tuple(
        (p["mass"], tuple(p["coeff"])) for p in graph["family"]["propagators"]
    )
    return closed["pdg"], (classes, min(candidates), family, graph["weight"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("many", type=Path)
    args = parser.parse_args()
    one, many = [json.loads(p.read_text()) for p in (args.one, args.many)]
    assert one["channel"] == many["channel"] and one["active_light_flavours"] == 1
    assert one.get("selection", "linear") == "linear" and many.get(
        "selection", "linear"
    ) in (
        "linear",
        "full-labelled",
    )
    n = many["active_light_flavours"]
    assert 2 <= n <= 5
    reference = Counter(shape(g, one["channel"])[1] for g in one["routes"])
    by_flavour = defaultdict(Counter)
    for graph in many["routes"]:
        if (
            many.get("selection", "linear") == "full-labelled"
            and sum(not c["external"] and c["pdg"] < 6 for c in graph["fermions"]) != 1
        ):
            continue
        flavour, key = shape(graph, many["channel"])
        by_flavour[flavour][key] += 1
    assert sorted(by_flavour) == list(range(1, n + 1))
    for flavour, result in by_flavour.items():
        if result != reference:
            raise ValueError(
                f"flavour {flavour}: {sum((result - reference).values())} extra, "
                f"{sum((reference - result).values())} missing labelled graphs"
            )
    print(
        json.dumps(
            {
                "channel": one["channel"],
                "explicit_flavours": n,
                "comparison_generation": many.get("selection", "linear"),
                "matched_graphs_per_flavour": sum(reference.values()),
                "matched_oriented_topologies": len(reference),
                "raw_closed_quark_multiplicities": {
                    tag: {
                        "one_flavour": count,
                        "explicit_flavours": many["trace_multiplicities"][tag],
                    }
                    for tag, count in one["trace_multiplicities"].items()
                },
                "compared": [
                    "external flavour endpoints",
                    "closed flavour trace edges",
                    "signed fermion/ghost arrows",
                    "full loop family",
                    "native graph weight",
                ],
            }
        )
    )


if __name__ == "__main__":
    main()
