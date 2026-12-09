"""Resolve the factorized top-current selection against native routes and the published flavour orbits."""
import gzip
import hashlib
import importlib.util
import json
import math
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "fixtures"
BENCH = HERE.parent
KIND = {"V_141": "ttH", "V_137": "ttg", "V_74": "qqg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}
LIGHT = {1, 2, 3, 4, 5}
SHARED = {"95b3acea69a4d6edaabfbe274766e614", "9d73d589e5637b3bc5c2351dac9f701e"}
# Generator labels in the published six-box benchmark. Join by the value.
BOX_IDS = {
    "D0934": "f8fce767abf4d63bd9fe92c28543fa48",
    "D0935": "e26bb2660b441d25e5fef862ae66dfea",
    "D0936": "4dbcee7904ba33e77d7ae9513a15d880",
    "D0937": "9c3ea7907140e0a1bf78134d2919657a",
    "D0938": "c7fcfef6d831c71dd760f7f6d1aba5ee",
    "D0939": "93d3e33e72a58a17083dcf44f8afdd64",
}
BOX_PAIR = {"03d24d5e579365973675dfdb14728450", "09d61eb8e4f5d5d7225f895b9c4d5ddc"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    path = Path(path)
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as source:
        return json.load(source)


def write(path, data):
    encoded = (json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n").encode()
    if path.suffix == ".gz":
        encoded = gzip.compress(encoded, mtime=0)
    path.write_bytes(encoded)


def by_id(rows, key="id"):
    result = {}
    for row in rows:
        graph = row[key]
        require(graph not in result, f"Duplicate graph {graph}")
        result[graph] = row
    return result


def inventory(kind, digest):
    data = gzip.decompress((FIXTURES / f"native-{kind}.json.gz").read_bytes())
    require(hashlib.sha256(data).hexdigest() == digest, f"Native {kind}-flavour inventory disagrees with the published orbit digest")
    return by_id(json.loads(data)["routes"])


def factorizes(edges):
    """Two primitive loop directions must span an integer basis with determinant ±1."""
    directions = set()
    for edge in edges:
        k, l = edge["coeff"][:2]
        divisor = math.gcd(k, l)
        if divisor:
            sign = 1 if k > 0 or (k == 0 and l > 0) else -1
            directions.add((sign*k//divisor, sign*l//divisor))
    if len(directions) != 2:
        return False
    (a, b), (c, d) = directions
    return abs(a*d - b*c) == 1


def published_module(filename):
    spec = importlib.util.spec_from_file_location(filename.replace("-", "_"), BENCH / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def select():
    orbits = read(BENCH / "two-loop-gg-flavour-orbits.json.gz")
    groups = by_id(orbits["groups_with_light_traces"], "representative_id")
    routes = inventory("one", orbits["input_sha256"]["one"])
    full = inventory("five", orbits["input_sha256"]["full"])
    original = read(BENCH / "two-loop-gg-short-light-union.json.gz")
    identify = published_module("check-two-loop-flavour-orbits.py").identify
    light_rules = {int(k): v for k, v in orbits["light_quark_gluon_vertices"].items()}
    selected = []
    single_count = 0
    for graph, group in groups.items():
        if (group["light_trace_count"], group["closed_heavy_trace_count"], group["ghost_trace_count"]) != (1, 0, 0):
            continue
        single_count += 1
        route = routes[graph]
        loops = [e for e in route["edges"] if any(e["coeff"][:2])]
        if not any(abs(e["pdg"]) == 6 for e in loops) or not factorizes(loops):
            continue
        light_len = sum(1 <= abs(e["pdg"]) <= 5 for e in loops)
        require(light_len in (2, 3), "Unexpected light trace")
        members = group["members"]
        require([m["ordered_light_pdgs"] for m in members] == [[i] for i in range(1, 6)], f"Missing or permuted flavour for {graph}")
        require(members[0]["id"] == graph, "Down-flavour representative required")
        canonical, pdgs = identify(route, light_rules)
        require(pdgs == (1,) and hashlib.sha256(canonical).hexdigest() == group["canonical_graph_sha256"],
                "Changed one-flavour routing, mass, vertex, weight or orientation")
        for member in members:
            signature, species = identify(full[member["id"]], light_rules)
            require(signature == canonical and species == tuple(member["ordered_light_pdgs"]),
                    f"Distinct physical graph after flavour substitution for {member['id']}")
        selected.append({"name": route["name"], "id": graph, "members": [m["id"] for m in members],
                         "weight": route["weight"], "light": "bubble" if light_len == 2 else "triangle",
                         "top_lines": len(loops)-light_len})
    selected.sort(key=lambda row: row["id"])
    ids = {row["id"] for row in selected}
    old = original["factorized"].keys() | original["short"].keys()
    physical = {mid for row in selected for mid in row["members"]}
    require(single_count == 381 and len(ids) == 33 and len(physical) == 165, "Incomplete native 3 x 11 selection")
    require(len(old) == 70 and ids & old == SHARED, "Wrong overlap with the published 70-graph union")
    require(len(physical & {m["id"] for g in old for m in groups[g]["members"]}) == 10, "Wrong overlap across five flavours")
    protected = set(BOX_IDS.values()) | BOX_PAIR
    require(not physical.intersection({m["id"] for g in protected for m in groups[g]["members"]}), "Overlap with a box benchmark")
    require(not ids.intersection(original["factorized"]), "Overlap with the ghost/pure-gluon release")
    for row in selected:
        row["new"] = row["id"] not in SHARED
    require(Counter((r["light"], r["top_lines"]) for r in selected if r["new"]) ==
            {("bubble", 3): 6, ("bubble", 4): 3, ("triangle", 2): 4, ("triangle", 3): 12, ("triangle", 4): 6},
            "Incorrect split by light topology and open-top propagators")
    return selected


if __name__ == "__main__":
    print(json.dumps(select(), indent=2))
