"""Identify identical gluon-fusion graph contributions under relabelling of massless flavours."""
import argparse
import ast
import gzip
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PDG_TO_FIELD = {1: "d", 2: "u", 3: "s", 4: "c", 5: "b"}
DEFAULTS = {
    "full": "checks/two-loop-gg-full-labelled.json",
    "one": "checks/two-loop-gg.json",
    "two": "checks/two-loop-gg-two-flavours.json",
    "vertices": "checks/oracle/MG5/models/sm/vertices.py",
}


def light_vertices(source):
    vertices = {}
    tree = ast.parse(source)
    for stmt in tree.body:
        if not isinstance(stmt, ast.Assign) or not isinstance(stmt.value, ast.Call):
            continue
        fields = {kw.arg: kw.value for kw in stmt.value.keywords}
        particles = fields.get("particles")
        if not isinstance(particles, ast.List) or len(particles.elts) != 3:
            continue
        tags = [getattr(node, "attr", "") for node in particles.elts]
        for pdg, name in PDG_TO_FIELD.items():
            if tags != [name + "__tilde__", name, "g"]:
                continue
            colours = ast.literal_eval(fields["color"])
            lorentz = [node.attr for node in fields["lorentz"].elts]
            couplings = {ast.literal_eval(k): v.attr for k, v in zip(fields["couplings"].keys, fields["couplings"].values, strict=True)}
            if colours != ["T(3,2,1)"] or lorentz != ["FFV1"] or couplings != {(0, 0): "GC_11"}:
                raise ValueError(f"Changed light-quark gluon interaction for {name}")
            if pdg in vertices:
                raise ValueError(f"More than one light-quark gluon vertex for {name}")
            vertices[pdg] = ast.literal_eval(fields["name"])
    if vertices.keys() != PDG_TO_FIELD.keys():
        raise ValueError("Missing light-quark gluon vertex")
    return vertices


def encode(obj):
    return json.dumps(obj, ensure_ascii=True, separators=(",", ":"), sort_keys=True).encode()


def identify(g, light_rules):
    traces = sorted((c for c in g["fermions"] if not c["external"] and c["pdg"] in PDG_TO_FIELD),
                    key=lambda c: sorted(c["edges"]))
    trace_edges = {edge: c["pdg"] for c in traces for edge in c["edges"]}
    vertices = g["vertices"].copy()
    edges = []
    for e in g["edges"]:
        edge, pdg = e["edge"], e["pdg"]
        if edge in trace_edges:
            flavour = trace_edges[edge]
            if abs(pdg) != flavour or e["mass"] != "zero":
                raise ValueError(f"Wrong flavour or mass for {g['id']} edge {edge}")
            for v in (str(e["source"]), str(e["target"])):
                if g["vertices"][v] != light_rules[flavour]:
                    raise ValueError(f"Unexpected interaction on light trace in {g['id']}")
                vertices[v] = "light_antiquark_quark_gluon"
            pdg = 1 if pdg > 0 else -1
        edges.append(dict(e, pdg=pdg))
    normalised = dict(g)
    for key in ("name", "id"):
        normalised.pop(key)
    # The generator enumerates fermion components in species-dependent order.
    # The edge sets distinguish the two traces even when their species coincide.
    components = [dict(c, pdg=1) if not c["external"] and c["pdg"] in PDG_TO_FIELD else c
                  for c in g["fermions"]]
    normalised.update(edges=edges, vertices=vertices, fermions=sorted(components, key=lambda c: c["edges"]))
    return encode(normalised), tuple(c["pdg"] for c in traces)


def classify(inputs):
    hashes = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in inputs.items()}
    rules = light_vertices(inputs["vertices"].read_text())
    full, one, two = (json.loads(inputs[name].read_bytes()) for name in ("full", "one", "two"))
    if full["selection"] != "full-labelled" or any(d["channel"] != "gg" or d["active_light_flavours"] != nf
                                                   for d, nf in ((full, 5), (one, 1), (two, 2))):
        raise ValueError("Expected fixed-external-label gluon fusion at one, two and five active flavours")
    orbits = defaultdict(dict)
    identifiers = {}
    for g in full["routes"]:
        key, species = identify(g, rules)
        if species in orbits[key] or g["id"] in identifiers:
            raise ValueError("Repeated graph or flavour assignment")
        orbits[key][species] = g
        identifiers[g["id"]] = (key, species)
    names_one = {}
    checks = {}
    for nf, other in ((1, one), (2, two)):
        flavours = set(range(1, nf + 1))
        expected = {gid for gid, (_, species) in identifiers.items() if len(species) == 1 and species[0] in flavours}
        observed = set()
        for g in other["routes"]:
            if g["id"] in observed or identifiers.get(g["id"]) != identify(g, rules):
                raise ValueError(f"Independent {nf}-flavour record differs for {g['name']}")
            observed.add(g["id"])
            if nf == 1:
                names_one[g["id"]] = g["name"]
        if expected != observed:
            raise ValueError(f"Independent {nf}-flavour generation has a different set of diagrams")
        checks[str(nf)] = len(observed)
    counts, raw, classes = Counter(), Counter(), Counter()
    groups = []
    for key, assignments in orbits.items():
        power = len(next(iter(assignments)))
        if set(assignments) != set(itertools.product(PDG_TO_FIELD, repeat=power)):
            raise ValueError("Flavour orbit is incomplete")
        counts[power] += 1
        raw[power] += len(assignments)
        g = assignments[(1,) * power]
        if power:
            heavy = sum(not c["external"] and c["pdg"] == 6 for c in g["fermions"])
            ghost = len(g["ghosts"])
            classes[f"light{power}_top{heavy}_ghost{ghost}"] += 1
            groups.append({"canonical_graph_sha256": hashlib.sha256(key).hexdigest(), "representative_id": g["id"],
                           "name_in_linear_one_flavour_run": names_one.get(g["id"]),
                           "light_trace_count": power, "closed_heavy_trace_count": heavy, "ghost_trace_count": ghost,
                           "loop_dependent_denominators": len(g["family"]["propagators"]),
                           "members": [{"ordered_light_pdgs": list(species), "id": g2["id"], "name_in_full_run": g2["name"]}
                                       for species, g2 in sorted(assignments.items())]})
    if sum(raw.values()) != full["selected_count"]:
        raise ValueError("Incomplete graph inventory")
    return {"schema": "ttH-gg-fixed-label-light-flavour-assignments-v1", "input_sha256": hashes,
            "scope": "Two-loop gg, fixed beam and top labels, one massive top and five degenerate light quarks. Integral evaluation and kinematic crossings are separate.",
            "independent_linear_inventory_checks": checks, "light_quark_gluon_vertices": rules,
            "labelled_graphs_by_light_power": raw, "graphs_per_coefficient_before_scaleless_removal": counts,
            "one_representative_per_flavour_assignment": classes,
            "groups_with_light_traces": sorted(groups, key=lambda row: row["representative_id"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, default in DEFAULTS.items():
        parser.add_argument("--" + key, type=Path, default=ROOT / default)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--output", type=Path)
    target.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = classify({key: getattr(args, key) for key in DEFAULTS})
    payload = encode(result)
    if args.check:
        if gzip.decompress(args.check.read_bytes()) != payload:
            raise ValueError("Rebuilt gluon-fusion graph groups differ from the fixture")
    else:
        args.output.write_bytes(gzip.compress(payload, mtime=0))
    print(json.dumps({k: result[k] for k in ("labelled_graphs_by_light_power", "graphs_per_coefficient_before_scaleless_removal",
                                            "independent_linear_inventory_checks", "one_representative_per_flavour_assignment")}, sort_keys=True))
