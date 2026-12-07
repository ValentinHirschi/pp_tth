"""Check the triangle IBP on all native eight-line graphs, allowing a transfer
to equal a propagating denominator or to vanish by an external mass shell.

python -B benchmarks/verify-two-loop-on-shell-triangles.py FULL.json RESULT.json
"""

import argparse
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path


def external_square(c):
    """Coefficients in mt²,mH²,s12,t13,t14,t23,t24, with pH=p1+p2-pt-ptbar."""
    a, b, t, u = c
    return [
        (t + u) * (a + b + t + u),
        t * u,
        a * b - t * u,
        -a * t - t * u,
        -a * u - t * u,
        -b * t - t * u,
        -b * u - t * u,
    ]


def signed(coeff, sign):
    return tuple(sign * x for x in coeff)


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def candidates(graph):
    by_slot = {e["slot"]: e for e in graph["edges"] if e["slot"] is not None}
    edges = list(by_slot.values())
    seen = set()
    for outer, anchor in product(edges, repeat=2):
        if anchor["mass"] != "zero":
            continue
        r = anchor["coeff"]
        q = outer["coeff"]
        det = determinant(r, q)
        if abs(det) != 1:
            continue
        rest = [(e, determinant(e["coeff"], q) // det) for e in edges if e != anchor]
        adjacent = [(e, s) for e, s in rest if s]
        if len(adjacent) != 2 or any(abs(s) != 1 for e, s in adjacent):
            continue
        transfers = []
        for e, s in adjacent:
            delta = tuple(s * x - y for x, y in zip(e["coeff"], r))
            line = next(
                (
                    (o, t)
                    for o, k in rest
                    if not k and o["mass"] == e["mass"]
                    for t in [-1, 1]
                    if signed(o["coeff"], t) == delta
                ),
                None,
            )
            if line:
                o, t = line
                transfers.append(
                    {
                        "target_edge": o["edge"],
                        "slot": o["slot"],
                        "sign": t,
                        "coeff": delta,
                        "mass": e["mass"],
                    }
                )
                continue
            if delta[:2] != (0, 0):
                break
            polynomial = external_square(delta[2:])
            if e["mass"] == "top":
                polynomial[0] -= 1
            elif e["mass"] == "higgs":
                polynomial[1] -= 1
            if any(polynomial):
                break
            transfers.append(
                {
                    "target_edge": None,
                    "slot": None,
                    "coeff": delta,
                    "mass": e["mass"],
                    "inverse_propagator_external_coefficients": polynomial,
                }
            )
        if len(transfers) != 2:
            continue
        slots = [t["slot"] for t in transfers if t["slot"] is not None]
        if len(set(slots)) != len(slots):
            continue
        inner = [
            {
                "edge": e["edge"],
                "slot": e["slot"],
                "sign": s,
                "coeff": signed(e["coeff"], s),
                "mass": e["mass"],
            }
            for e, s in [(anchor, 1), *adjacent]
        ]
        key = tuple(x["slot"] for x in inner)
        if key in seen:
            continue
        seen.add(key)
        yield {
            "inner_and_outer_loops_in_native": [r, q],
            "inner": inner,
            "transfers": transfers,
        }


def gram(seed):
    """Twice all scalar products; the four physical external vectors obey the fixed mass shells."""
    mt, mh, s = 100 + seed, 53 + seed, 730 + seed
    ts = [-89 + seed, -98 - 2 * seed, -106 - 3 * seed, -84 + 2 * seed]
    g = [[0] * 6 for _ in range(6)]
    for i in range(2):
        for j in range(i, 6):
            g[i][j] = g[j][i] = 17 + 19 * i + 13 * j + seed * (j + 2) * (i + 1)
    g[2][3] = g[3][2] = s
    g[4][4] = g[5][5] = 2 * mt
    for (i, j), t in zip([(2, 4), (2, 5), (3, 4), (3, 5)], ts):
        g[i][j] = g[j][i] = mt - t
    g[4][5] = g[5][4] = mh - s + 2 * mt - sum(ts)
    return g, {"zero": 0, "top": mt, "higgs": mh}


def indices(rule, powers, degree):
    a, b, c = [e["slot"] for e in rule["inner"]]
    terms = []
    for raised, transfer in zip([b, c], rule["transfers"]):
        for lowered, weight in [
            (a, powers[raised]),
            (transfer["slot"], -powers[raised]),
        ]:
            if lowered is None:
                continue
            terms.append(
                {"weight": weight, "raised_slot": raised, "lowered_slot": lowered}
            )
    return degree - 2 * powers[a] - powers[b] - powers[c], terms


def check(rule, seed, degree):
    g, masses = gram(seed)

    def dot(a, b):
        return sum(x * y * g[i][j] for i, x in enumerate(a) for j, y in enumerate(b))

    def inverse(line):
        return dot(line["coeff"], line["coeff"]) - 2 * masses[line["mass"]]

    inner = rule["inner"]
    transfers = rule["transfers"]
    d = [inverse(e) for e in inner]
    t = [inverse(e) for e in transfers]
    for i, (e, q) in enumerate(zip(inner[1:], transfers)):
        assert 2 * dot(inner[0]["coeff"], e["coeff"]) == d[0] + d[i + 1] - t[i]
        if q["slot"] is None:
            assert t[i] == 0
    values = {e["slot"]: v for e, v in zip(inner, d)}
    values.update({q["slot"]: v for q, v in zip(transfers, t) if q["slot"] is not None})
    assert all(values.values())
    a, b, c = [e["slot"] for e in inner]
    downward = {a, *[q["slot"] for q in transfers if q["slot"] is not None]}
    nchecks = 0
    for prop in product((1, 2, 3), repeat=len(values)):
        powers = [2] * 8
        for i, v in zip(values, prop):
            powers[i] = v
        off, terms = indices(rule, powers, degree)
        rhs = 0
        for line in terms:
            raised, lowered = line["raised_slot"], line["lowered_slot"]
            assert lowered in downward and raised not in downward
            rhs += line["weight"] * values[lowered] * (d[2] if raised == b else d[1])
        dim = 4 + seed
        direct = (dim + degree - 2 * powers[a]) * d[1] * d[2]
        direct -= 2 * powers[b] * dot(inner[0]["coeff"], inner[1]["coeff"]) * d[2]
        direct -= 2 * powers[c] * dot(inner[0]["coeff"], inner[2]["coeff"]) * d[1]
        assert direct == (dim + off) * d[1] * d[2] - rhs
        nchecks += 1
    return nchecks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    native = json.loads(args.input.read_text())
    assert native["channel"] == "gg" and native["selection"] == "full-labelled"
    counts = Counter()
    families = defaultdict(set)
    classes = defaultdict(Counter)
    extras = []
    checks = 0
    for graph in native["routes"]:
        family = tuple(
            (p["mass"], tuple(p["coeff"])) for p in graph["family"]["propagators"]
        )
        if len(family) != 8:
            continue
        matches = list(candidates(graph))
        if not matches:
            key = "unclassified"
        else:
            rule = min(
                matches, key=lambda r: sum(e["slot"] is None for e in r["transfers"])
            )
            missing = sum(e["slot"] is None for e in rule["transfers"])
            key = f"on_shell_transfers_{missing}"
            if missing:
                proofs = sum(
                    check(rule, seed, h) for seed, h in [(2, 0), (3, 2), (5, 5)]
                )
                checks += proofs
                normalized, terms = indices(rule, [1] * 8, 0)
                extras.append(
                    {
                        "graph": graph["name"],
                        "id": graph["id"],
                        "rule": rule,
                        "unit_dimensional_offset": normalized,
                        "unit_terms": terms,
                        "dot_checks": proofs,
                    }
                )
        counts[key] += 1
        families[key].add(family)
        closed = [c for c in graph["fermions"] if not c["external"]]
        tag = f"light{sum(c['pdg'] < 6 for c in closed)}_top{sum(c['pdg'] == 6 for c in closed)}_ghost{len(graph['ghosts'])}"
        classes[key][tag] += 1
    assert counts == {
        "on_shell_transfers_0": 156,
        "on_shell_transfers_1": 40,
        "unclassified": 349,
    }
    doc = {
        "method": "Exact signed native loop changes. For an identically on-shell transfer X, omit the −X/B term of the dimensional triangle IBP. Inverse-propagator external polynomial order is mt²,mH²,s12,t13,t14,t23,t24.",
        "dotted_identity": "(D+h−2a−b−c)I = b I[(A−X)/B] + c I[(A−Y)/C]. A missing on-shell transfer equals zero. Each term reduces the sum of the anchor and available transfer powers.",
        "scope": "Each graph is counted once, preferring the two-propagating-transfer certificate when available. Additional ranks of unclassified sectors remain undetermined.",
        "graph_counts": counts,
        "fixed_label_family_counts": {k: len(v) for k, v in families.items()},
        "closed_trace_classes": classes,
        "exact_dotted_checks_on_new_graphs": checks,
        "new_on_shell_witnesses": extras,
    }
    args.output.write_text(json.dumps(doc, indent=2) + "\n")


if __name__ == "__main__":
    main()
