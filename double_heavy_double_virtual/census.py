"""Classify the directed, amputated two-closed-top ttH diagrams at two loops."""

import argparse
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "fixtures/directed_routes.json.gz"
GOLDEN = HERE / "fixtures/census.json"
BRIDGES = {(0, 0, 1, 1): "K", (1, 1, 0, 0): "s", (0, 1, -1, -1): "r1", (1, 0, -1, -1): "r2"}
EXPECTED = {
    "qqbar": {"open_H_vacuum_pair|s": 2, "closed_H_qq_triangle_s|K": 2, "closed_H_qq_triangle_s|s": 2},
    "gg": {
        "open_H_vacuum_pair|s": 2,
        "open_H_massive_triangle_and_vacuum|s": 4,
        "closed_H_box|K": 6,
        "closed_H_compton_r1|r1": 4,
        "closed_H_compton_r2|r2": 4,
        **{f"closed_H_triangle_{x}|{bridge}": 2 for x in ("s", "r1", "r2") for bridge in ("K", x)},
        **{f"closed_H_triangle_{x}_massive_vertex|vertex": 4 for x in ("s", "r1", "r2")},
    },
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        return json.load(f)


def bridge(coeff):
    require(coeff[:2] == [0, 0], "bridge has a loop momentum")
    momentum = tuple(coeff[2:])
    name = BRIDGES.get(momentum) or BRIDGES.get(tuple(-x for x in momentum))
    require(name is not None, f"unexpected external or unfixed gluon bridge {momentum}")
    return name


def connected(vertices, edges):
    neighbours = defaultdict(set)
    for left, right in edges:
        neighbours[left].add(right)
        neighbours[right].add(left)
    seen = set()
    todo = [next(iter(vertices))]
    while todo:
        vertex = todo.pop()
        if vertex not in seen:
            seen.add(vertex)
            todo.extend(neighbours[vertex] - seen)
    return seen == vertices


def classify(route, channel):
    name = route["name"]
    edges = {e["edge"]: e for e in route["edges"]}
    require(len(edges) == len(route["edges"]), f"{name}: duplicated edge")
    require(
        route["weight"] == f"ExternalFermionOrderingSign({1 if channel == 'gg' else -1})/AutG(1)",
        f"{name}: graph weight",
    )
    closed = [f for f in route["fermions"] if not f["external"]]
    require(
        len(closed) == 2 and all(abs(f["pdg"]) == 6 for f in closed) and not route["ghosts"],
        f"{name}: closed traces",
    )
    external = route["external_vertices"]
    contracted = {int(v): int(v) for v in route["vertices"]}
    tree = [e for e in edges.values() if e["slot"] is None]
    gluons = [e for e in tree if e["pdg"] == 21]
    top_tree = sum(abs(e["pdg"]) == 6 for e in tree)
    require(len(tree) == len(gluons) + top_tree, f"{name}: unexpected tree particle")
    loop_edges = set()
    loops = []
    loop_directions = set()
    for number, cycle in enumerate(closed, 1):
        cycle_ids = set(cycle["edges"])
        es = [edges[j] for j in cycle_ids]
        verts = {v for e in es for v in (e["source"], e["target"])}
        require(
            2 <= len(es) == len(cycle["edges"]) == len(verts) and loop_edges.isdisjoint(cycle_ids),
            f"{name}: repeated/self-loop edge",
        )
        require(
            all(e["mass"] == "top" and abs(e["pdg"]) == 6 and e["slot"] is not None for e in es),
            f"{name}: non-massive trace",
        )
        oriented = [
            (e["source"], e["target"]) if e["pdg"] == 6 else (e["target"], e["source"]) for e in es
        ]
        require(
            connected(verts, oriented)
            and Counter(a for a, _ in oriented) == Counter(verts) == Counter(b for _, b in oriented),
            f"{name}: fermion line does not form a directed cycle",
        )
        directions = {tuple(e["coeff"][:2]) for e in es}
        require(len(directions) == 1, f"{name}: mixed cycle momenta")
        loop_directions.update(directions)
        loop_edges.update(cycle_ids)
        for v in verts:
            require(contracted[v] == v, f"{name}: intersecting traces")
            contracted[v] = -number
        ports = sorted(
            bridge(e["coeff"]) for e in gluons if e["source"] in verts or e["target"] in verts
        )
        loops.append({"size": len(es), "higgs": external[4] in verts, "bridges": ports})
    require(
        loop_edges == {e["edge"] for e in edges.values() if e["slot"] is not None}
        and loop_directions == {(1, 0), (0, 1)}
        and all(p == 1 for p in route["powers"]),
        f"{name}: two cycle support",
    )
    reduced = [(contracted[e["source"]], contracted[e["target"]]) for e in tree]
    vertices = set(contracted.values())
    require(
        len(reduced) == len(vertices) - 1 and connected(vertices, reduced),
        f"{name}: quotient is not a tree",
    )
    for lp in loops:
        if lp["size"] == 2:
            require(len(set(lp["bridges"])) == 1, f"{name}: vacuum bridge momenta")
    heavy_h = [lp for lp in loops if lp["higgs"]]
    require(len(heavy_h) <= 1, f"{name}: double Higgs placement")
    labels = sorted({bridge(e["coeff"]) for e in gluons})
    sizes = sorted(lp["size"] for lp in loops)
    if not heavy_h:
        name_class = {(2, 2): "open_H_vacuum_pair", (2, 3): "open_H_massive_triangle_and_vacuum"}[
            tuple(sizes)
        ]
        require(labels == ["s"], f"{name}: open-H bridge")
        dressing = "s"
    else:
        h = heavy_h[0]
        other = next(lp for lp in loops if not lp["higgs"])
        if other["size"] == 2:
            dressing = other["bridges"][0]
            if h["size"] == 4:
                require(dressing == "K" and top_tree == 0, f"{name}: closed-H box")
                name_class = "closed_H_box"
            elif top_tree == 1:
                require(h["size"] == 3 and dressing in ("r1", "r2"), f"{name}: Compton assignment")
                name_class = "closed_H_compton_" + dressing
            else:
                legs = set(h["bridges"]) - {"K"}
                require(h["size"] == 3 and len(legs) == 1, f"{name}: Hgg bridge")
                name_class = (
                    "closed_H_qq_triangle_" if channel == "qqbar" else "closed_H_triangle_"
                ) + legs.pop()
        else:
            common = set(h["bridges"]) & set(other["bridges"])
            require(
                h["size"] == other["size"] == 3 and len(common) == 1, f"{name}: proper-vertex bridge"
            )
            name_class = "closed_H_triangle_" + common.pop() + "_massive_vertex"
            dressing = "vertex"
    return {
        "id": route["id"],
        "name": name,
        "weight": route["weight"],
        "class": name_class,
        "dressing": dressing,
        "higgs_on_closed_cycle": bool(heavy_h),
        "cycle_sizes": sizes,
        "open_line_top_propagators": top_tree,
        "gluon_bridges": labels,
        "loop_propagators": len(route["family"]["propagators"]),
        "denominator_powers": route["powers"],
    }


def check(routes):
    out = {}
    for channel, classes in EXPECTED.items():
        data = routes[channel]
        rs = [classify(r, channel) for r in data["routes"]]
        expected = sum(classes.values())
        key = "light0_top2_ghost0" if channel == "gg" else "light0_top2"
        require(
            data["channel"] == channel
            and data["active_light_flavours"] == 5
            and data["closed_trace_counts"][key] == expected,
            f"{channel}: input selection",
        )
        require(
            sum(data["closed_trace_counts"].values())
            == data["generated"]
            == (5678 if channel == "gg" else 647),
            f"{channel}: full count",
        )
        if channel == "gg":
            require(
                data["generation"]["completed"]
                and data["generation"]["retained_count"] == data["generated"],
                "incomplete gg generation",
            )
        found = Counter(r["class"] + "|" + r["dressing"] for r in rs)
        require(
            len(rs) == len({r["id"] for r in rs}) == len({r["name"] for r in rs}) == expected
            and found == classes,
            f"{channel}: missing, duplicated or misassigned graph",
        )
        out[channel] = {
            "generated": data["generated"],
            "classes": dict(sorted(found.items())),
            "graphs": sorted(rs, key=lambda r: r["id"]),
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qqbar", type=Path, help="fresh labelled quark census from the native example")
    parser.add_argument("--gg", type=Path, help="fresh labelled gluon census from the native example")
    parser.add_argument("--out", type=Path, help="write the validated directed classification")
    args = parser.parse_args()
    frozen = load(FIXTURE)
    classified = check(frozen)
    stored = load(GOLDEN)
    require(classified == stored["channels"], "directed ID census changed")
    require(
        hashlib.sha256(FIXTURE.read_bytes()).hexdigest() == stored["directed_routes_sha256"],
        "frozen route digest",
    )
    for ch, path in [("qqbar", args.qqbar), ("gg", args.gg)]:
        if path:
            fresh = load(path)
            reference = frozen[ch]

            def lookup(data):
                return {r["id"]: r for r in data["routes"]}

            require(
                fresh["closed_trace_counts"] == reference["closed_trace_counts"]
                and lookup(fresh) == lookup(reference),
                f"{ch}: regenerated directed route differs",
            )
            require(check({**frozen, ch: fresh}) == classified, f"{ch}: regenerated graph census")
    if args.out:
        args.out.write_text(json.dumps(classified, indent=2, sort_keys=True) + "\n")
    print(
        "6/6 qqbar and 44/44 gg directed double-heavy graphs, with two massive cycles and a tree of fixed-momentum bridges."
    )


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, TypeError, IndexError, StopIteration) as exc:
        raise SystemExit(f"census check failed: {exc}")
