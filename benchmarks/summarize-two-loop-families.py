"""Write a compact joint report from two native two_loop_family_inventory runs.

python -B benchmarks/summarize-two-loop-families.py gg.json qq.json summary.json
"""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path


def square(r):
    a, b, c, d = r
    return (
        (c + d) * (a + b + c + d),
        c * d,
        a * b - c * d,
        -a * c - c * d,
        -a * d - c * d,
        -b * c - c * d,
        -b * d - c * d,
    )


def singular_bridge(edge):
    if edge["slot"] is not None:
        return False
    polynomial = list(square(edge["coeff"][2:]))
    if edge["mass"] == "top":
        polynomial[0] -= 1
    elif edge["mass"] == "higgs":
        polynomial[1] -= 1
    return not any(polynomial)


def zero_intervals(shifts):
    return all(
        not any(square(tuple(x - y for x, y in zip(a, b))))
        for a, b in combinations(shifts, 2)
    )


def sector_type(family):
    groups = defaultdict(list)
    for mass, coeff in family:
        # Canonical signed loop rows are already primitive and oriented.
        groups[coeff[:2]].append((mass, coeff[2:]))
    if len(groups) == 2:
        zero = any(
            all(m == "zero" for m, _ in lines) and zero_intervals([r for _, r in lines])
            for lines in groups.values()
        )
        return "factorized", zero
    if len(groups) != 3:
        raise ValueError(
            f"unexpected two-loop graphic matroid directions: {list(groups)}"
        )
    shifts = [(0, 0, 0, 0)] + [coeff[2:] for _, coeff in family]
    zero = all(m == "zero" for m, _ in family) and zero_intervals(shifts)
    return "coupled", zero


def family_key(graph):
    return tuple((p["mass"], tuple(p["coeff"])) for p in graph["family"]["propagators"])


def external_insertions(graph):
    """Cut potential on-shell bridges and count loops on the external side."""
    all_vertices = {int(v) for v in graph["vertices"]}
    particles = [21, 21, 6, 6, 25]
    for component in graph["fermions"]:
        for leg in component["external"]:
            particles[leg] = component["pdg"]
    insertions = []
    for edge in filter(singular_bridge, graph["edges"]):
        neighbours = defaultdict(set)
        for e in graph["edges"]:
            if e != edge:
                neighbours[e["source"]].add(e["target"])
                neighbours[e["target"]].add(e["source"])
        side = {edge["source"]}
        stack = list(side)
        while stack:
            new = neighbours[stack.pop()] - side
            side.update(new)
            stack.extend(new)
        if edge["target"] in side:
            continue
        for vertices in (side, all_vertices - side):
            legs = [
                i for i, v in enumerate(graph["external_vertices"]) if v in vertices
            ]
            if len(legs) != 1 or particles[legs[0]] != abs(edge["pdg"]):
                continue
            loops = (
                1
                - len(vertices)
                + sum(
                    e["source"] in vertices and e["target"] in vertices
                    for e in graph["edges"]
                )
            )
            if loops:
                insertions.append((edge["edge"], legs[0], loops))
    return sorted(insertions)


def amputation_report(data, sectors):
    counts = Counter()
    by_trace = defaultdict(Counter)
    examples = {}
    external_legs = Counter()
    physical = set()
    independent = data.get("singular_sectors")
    if independent:
        certified_zero = set(independent["proven_scaleless_ids"])
        certified_legs = independent["external_insertions"]
    for graph in data["routes"]:
        key = family_key(graph)
        zero = sectors[key][2]
        poles = {e["edge"] for e in graph["edges"] if singular_bridge(e)}
        insertions = external_insertions(graph)
        if independent:
            assert (graph["id"] in certified_zero) == zero
            native = [
                (e["bridge"], e["external_index"], e["loops"])
                for e in certified_legs.get(graph["id"], [])
            ]
            assert sorted(native) == insertions
        if {e for e, _, _ in insertions} != poles:
            category = "unexplained_on_shell_bridge"
        elif insertions:
            category = "external_insertion"
        else:
            category = "amputated"
        category += "_proven_scaleless" if zero else "_scale_present"
        counts[category] += 1
        closed = [c["pdg"] for c in graph["fermions"] if not c["external"]]
        tag = (
            sum(p < 6 for p in closed),
            closed.count(6),
            len(graph.get("ghosts", [])),
        )
        by_trace[f"light{tag[0]}_top{tag[1]}_ghost{tag[2]}"][category] += 1
        for _, leg, loops in insertions:
            external_legs[f"leg{leg}_loops{loops}"] += 1
        if category == "amputated_scale_present":
            physical.add(key)
        elif category not in examples:
            examples[category] = {
                "name": graph["name"],
                "id": graph["id"],
                "external_insertions": insertions,
            }
    return {
        "graph_partition": dict(counts),
        "amputated_scale_present_families": len(physical),
        "external_leg_and_loop_count": dict(external_legs),
        "examples": examples,
    }, by_trace


def report(data):
    tags = Counter()
    supports = Counter()
    ranks = Counter()
    bridges = Counter()
    higgs = Counter()
    sectors = {}
    witnesses = {}
    for graph in data["routes"]:
        closed = [c for c in graph["fermions"] if not c["external"]]
        if sum(c["pdg"] < 6 for c in closed) != 1:
            raise ValueError("unexpected number of light traces")
        hs = graph["external_vertices"][4]
        closed_top = {e for c in closed if c["pdg"] == 6 for e in c["edges"]}
        on_trace = any(
            e["edge"] in closed_top and hs in (e["source"], e["target"])
            for e in graph["edges"]
        )
        higgs["closed_top" if on_trace else "open_top"] += 1
        key = family_key(graph)
        if key not in sectors:
            sector, zero = sector_type(key)
            sectors[key] = (graph["rank"], sector, zero)
        rank, sector, zero = sectors[key]
        tags[sector] += 1
        supports["detected_scaleless" if zero else "scale_present"] += 1
        bridges[
            "identically_on_shell"
            if any(map(singular_bridge, graph["edges"]))
            else "ordinary"
        ] += 1
        ranks[f"{len(key)}_rank{rank}"] += 1
        light = next(c for c in closed if c["pdg"] < 6)
        core = [e for e in graph["edges"] if e["slot"] is not None]
        label = None
        if len(closed) == 2 and len(light["edges"]) == 2 and len(closed_top) == 2:
            label = "heavy_and_light_double_bubble"
        elif (
            len(closed) == 2
            and len(light["edges"]) == 2
            and len(closed_top) == 3
            and on_trace
        ):
            label = "light_bubble_closed_higgs_top_triangle"
        elif len(closed) == 1 and len(light["edges"]) == 4 and len(core) == 5:
            exchange = next(
                (e for e in core if e["edge"] not in light["edges"] and e["pdg"] == 21),
                None,
            )
            if exchange:
                endpoints = {exchange["source"], exchange["target"]}
                if all(
                    {e["source"], e["target"]} != endpoints
                    for e in core
                    if e["edge"] in light["edges"]
                ):
                    label = "massless_exchanged_gluon_kite"
        if zero and len(key) == 3:
            label = "massless_two_loop_vacuum"
        if label and label not in witnesses:
            witnesses[label] = {
                "name": graph["name"],
                "id": graph["id"],
                "native_loop_edges": [
                    {k: e[k] for k in ("edge", "pdg", "coeff")} for e in core
                ],
            }
    amputation, _ = amputation_report(data, sectors)
    return {
        "labelled_graphs": len(data["routes"]),
        "canonical_families": len(sectors),
        "non_scaleless_graphs": supports["scale_present"],
        "non_scaleless_families": sum(not zero for _, _, zero in sectors.values()),
        "graph_denominator_count_and_rank": dict(sorted(ranks.items())),
        "family_denominator_count_and_rank": data["families_by_denominators_rank"],
        "graph_loop_coupling": dict(tags),
        "family_loop_coupling": dict(Counter(t for _, t, _ in sectors.values())),
        "native_total_closed_quark_classes": data["trace_multiplicities"],
        "gluon_and_vacuum_support": dict(supports),
        "bridge_poles": dict(bridges),
        "amputation_and_scale": amputation,
        "higgs_yukawa_location": dict(higgs),
        "generation": data["generation"],
        "example_graphs": witnesses,
    }, sectors


def full_report(data, reference=None):
    sectors = {}
    by_trace = defaultdict(list)
    witnesses = {}
    field_classes = Counter()
    quadratic_trace_lengths = Counter()
    for graph in data["routes"]:
        closed = [c for c in graph["fermions"] if not c["external"]]
        light = sum(c["pdg"] < 6 for c in closed)
        heavy = sum(c["pdg"] == 6 for c in closed)
        ghosts = len(graph["ghosts"])
        if light == 2:
            quadratic_trace_lengths[str(sorted(len(c["edges"]) for c in closed))] += 1
        tag = f"light{light}_top{heavy}_ghost{ghosts}"
        key = family_key(graph)
        if key not in sectors:
            category, zero = sector_type(key)
            sectors[key] = (graph["rank"], category, zero)
        open_edges = {i for c in graph["fermions"] if c["external"] for i in c["edges"]}
        core = [e for e in graph["edges"] if e["slot"] is not None]
        if all(abs(e["pdg"]) == 21 for e in core):
            field_class = "only_gluons_on_loop_edges"
        elif any(e["edge"] in open_edges for e in core):
            field_class = "open_top_line_on_loop_edges"
        else:
            field_class = "closed_matter_or_ghost_without_open_top_on_loop_edges"
        field_classes[field_class] += 1
        by_trace[tag].append((key, any(map(singular_bridge, graph["edges"]))))
        if tag not in witnesses and not sectors[key][2]:
            witnesses[tag] = {
                "name": graph["name"],
                "id": graph["id"],
                "loop_edge_field_class": field_class,
                "denominator_rank": graph["rank"],
                "native_loop_edges": [
                    {k: e[k] for k in ("edge", "pdg", "coeff")} for e in core
                ],
            }
    amputation, amputated_by_trace = amputation_report(data, sectors)
    classes = {}
    for tag, entries in sorted(by_trace.items()):
        keys = [k for k, _ in entries]
        rank_histogram = Counter(f"{len(k)}_rank{sectors[k][0]}" for k in keys)
        family_histogram = Counter(f"{len(k)}_rank{sectors[k][0]}" for k in set(keys))
        classes[tag] = {
            "graph_representatives": len(keys),
            "canonical_families": len(set(keys)),
            "proven_scaleless_graphs": sum(sectors[k][2] for k in keys),
            "proven_scaleless_families": sum(sectors[k][2] for k in set(keys)),
            "identically_on_shell_bridges": sum(v for _, v in entries),
            "amputation_and_scale": dict(amputated_by_trace[tag]),
            "graph_denominator_count_and_rank": dict(sorted(rank_histogram.items())),
            "family_denominator_count_and_rank": dict(sorted(family_histogram.items())),
        }
    result = {
        "selection": data["selection"],
        "active_light_flavours": data["active_light_flavours"],
        "generation": data["generation"],
        "group_source_count": data["group_source_count"],
        "graph_representatives": len(data["routes"]),
        "canonical_families": len(sectors),
        "proven_scaleless_graphs": sum(
            c["proven_scaleless_graphs"] for c in classes.values()
        ),
        "proven_scaleless_families": sum(zero for _, _, zero in sectors.values()),
        "field_classes_on_loop_edges": dict(field_classes),
        "amputation_and_scale": amputation,
        "graph_denominator_count_and_rank": data["graphs_by_denominators_rank"],
        "family_denominator_count_and_rank": data["families_by_denominators_rank"],
        "closed_trace_classes": classes,
        "two_light_trace_edge_counts": dict(quadratic_trace_lengths),
        "examples": witnesses,
    }
    if reference is not None:
        missing = reference - sectors.keys()
        added = sectors.keys() - reference
        result["independent_grouped_one_flavour_geometry_check"] = {
            "reference_families": len(reference),
            "common_fixed_label_families": len(reference & sectors.keys()),
            "reference_only": len(missing),
            "reference_only_proven_scaleless": sum(sector_type(k)[1] for k in missing),
            "native_only": len(added),
            "native_only_proven_scaleless": sum(sectors[k][2] for k in added),
            "native_only_families": [
                {
                    "propagators": k,
                    "graph_representatives": len(graphs),
                    "with_external_insertions": sum(
                        bool(external_insertions(g)) for g in graphs
                    ),
                    "proven_scaleless": sectors[k][2],
                    "example": {"name": graphs[0]["name"], "id": graphs[0]["id"]},
                }
                for k in sorted(added)
                if (graphs := [g for g in data["routes"] if family_key(g) == k])
            ],
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gg", type=Path)
    parser.add_argument("qqbar", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--full",
        action="store_true",
        help="use labelled and symmetrized five-flavour gg files instead of the two linear channels",
    )
    parser.add_argument(
        "--grouped",
        type=Path,
        help="optional additional HEPKit scalar-numerator-grouped full gg inventory",
    )
    parser.add_argument(
        "--reference-family-keys",
        type=Path,
        help="optional independent fixed-label family list, each with lines [mass PDG, six integer momentum coefficients]",
    )
    parser.add_argument(
        "--external-orbits",
        type=Path,
        help="optional result of the native orbits command on the same full inputs",
    )
    args = parser.parse_args()
    if args.full:
        paths = [args.gg, args.qqbar] + ([args.grouped] if args.grouped else [])
        reference = None
        if args.reference_family_keys:
            masses = {0: "zero", 6: "top", 25: "higgs"}
            reference = {
                tuple((masses[m], tuple(c)) for m, c in item["lines"])
                for item in json.loads(args.reference_family_keys.read_text())
            }
        reports = [
            full_report(json.loads(path.read_text()), reference) for path in paths
        ]
        modes = [r["selection"] for r in reports]
        assert modes[:2] == ["full-labelled", "full-symmetrized"]
        assert all(r["active_light_flavours"] == 5 for r in reports)
        output = {
            "hepkit_revision": "cd79757a5285b44dbe29feed37040a731ace795e",
            "physics": "Full gg to ttbar H ordinary two-loop QCD, six strong powers and one top Yukawa, five massless flavours and one massive top. Fixed-label generation retains each flavour without an additional multiplicity.",
            "zero_test": "Only a scale-free massless whole integral or an independent scale-free massless one-loop factor is classified as a proven zero. Ordinary finite-scale sectors may have additional numerator or colour cancellations.",
            "geometry": "Integral families quotient common unimodular loop changes and external translations, at fixed labelled momenta. Their rank counts independent scalar products in the denominators, not IBP masters.",
            "grouping": "External symmetrization enables initial/final/left-right plus allowed external fermion permutations; optional scalar grouping also samples numerator equivalence. Symmetry representatives are not a fixed-label amplitude sum without their weights and permutations.",
            "modes": dict(zip(modes, reports)),
        }
        if args.external_orbits:
            output["geometry_recovery_from_external_representatives"] = json.loads(
                args.external_orbits.read_text()
            )
        args.output.write_text(json.dumps(output, indent=2) + "\n")
        return

    data = [json.loads(path.read_text()) for path in (args.gg, args.qqbar)]
    if [d["channel"] for d in data] != ["gg", "qqbar"] or any(
        d["active_light_flavours"] != 1 for d in data
    ):
        raise ValueError(
            "report expects one representative light flavour in both labelled channels"
        )
    (gg, fg), (qq, fq) = map(report, data)
    common = fg.keys() & fq.keys()
    overlap = Counter(f"{len(k)}_rank{fg[k][0]}" for k in common)
    doc = {
        "hepkit_revision": "cd79757a5285b44dbe29feed37040a731ace795e",
        "convention": "One representative per explicit closed down trace. Five equivalent light species give 5 times this coefficient. The top multiplicity is one.",
        "selection": "QCD^6 times one top Yukawa, zero widths, fixed positive-energy external labels. Native labelled graph generation requires one or two closed quark traces, and the reported linear subset has exactly one light trace.",
        "generation_filters": "The generator requests the self-loop, zero-flow and external-self-energy vetoes. An independent on-shell bridge cut tests any surviving external insertions. External labels stay fixed and numerator grouping is disabled.",
        "denominator_rank_order": [
            "k^2",
            "2k.l",
            "l^2",
            "2k.p1",
            "2k.p2",
            "2k.pt",
            "2k.ptbar",
            "2l.p1",
            "2l.p2",
            "2l.pt",
            "2l.ptbar",
        ],
        "counts_are": "Distinct affine propagator geometries and linear ranks; no two-loop IBP master-rank inference.",
        "gg": gg,
        "qqbar": qq,
        "shared_canonical_families": len(common),
        "shared_non_scaleless_families": sum(not fg[k][2] for k in common),
        "shared_family_denominator_count_and_rank": dict(sorted(overlap.items())),
    }
    args.output.write_text(json.dumps(doc, indent=2) + "\n")


if __name__ == "__main__":
    main()
