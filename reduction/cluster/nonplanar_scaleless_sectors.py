"""Certify every scale-free direct sector of the canonical D0937/D0496 graph routing."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path
from time import perf_counter

from three_line_sunsets import EDGES, F, ROOT, LINES, add, check_routing, scale
from verify_d0409_scaleless import check_polynomials, external_gram, scaling, symanzik


def momentum_reason(slots):
    groups = {
        name: [LINES[i] for i in slots if LINES[i][0] == name]
        for name in ("l", "k", "k-l")
    }
    active = [v for v in groups.values() if v]
    if len(active) == 1:
        return "free_loop"
    if len(active) == 2:
        # Their two loop-flow vectors have determinant ±1; each factor can be shifted independently.
        for lines in sorted(active, key=len):
            if len(lines) == 1 and not lines[0][2]:
                return "massless_tadpole_factor"
            if len(lines) == 2 and lines[0][0] in ("k", "k-l"):
                a, b = lines
                delta = add(a[1], scale(b[1], -1))
                if (
                    any(delta[2:])
                    or sum(bool(v) for v in delta[:2]) != 1
                    or a[2]
                    or b[2]
                ):
                    raise ValueError("two-line factor is not a null massless bubble")
                return "null_bubble_factor"
        raise ValueError("unclassified factorized two-loop sector")
    if any(LINES[i][2] for i in slots):
        return None
    # After translating both loops by the first independent shifts, the
    # surviving external shifts in a null sector are multiples of one beam.
    rk = groups["k"][0][1]
    rl = groups["l"][0][1]
    shifts = {"k": scale(rk, -1), "l": scale(rl, -1), "k-l": add(rl, scale(rk, -1))}
    residual = [add(LINES[i][1], shifts[LINES[i][0]]) for i in slots]
    for j in (0, 1):
        if all(all(n == 0 for i, n in enumerate(r) if i != j) for r in residual):
            return f"only_null_beam_{j + 1}"
    return None


def generic_polynomials(edges):
    # F is affine in the six chart entries. Seven determining charts recover
    # the coefficients for every symbolic monomial, also at a fixed rational h.
    coords = [[0] * 6] + [[int(i == j) for i in range(6)] for j in range(6)]
    fs = []
    total = 0
    for q in coords:
        gram = external_gram(q)
        u, f = symanzik(edges, gram)
        total += check_polynomials(edges, gram, u, f)
        fs.append(f)
    terms = set().union(*fs)
    coefficients = {
        m: (fs[0].get(m, 0), *(p.get(m, 0) - fs[0].get(m, 0) for p in fs[1:]))
        for m in sorted(terms)
    }
    return u, coefficients, total


def census():
    start = perf_counter()
    check_routing()
    path = ROOT / "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json"
    data = json.loads(path.read_bytes())
    edges = sorted(
        data["native_loop_edge_momenta"], key=lambda e: EDGES.index(e["edge"])
    )
    u, f, checks = generic_polynomials(edges)
    endpoints = []
    for name in (
        "two-loop-D0937-planar-daughters.json",
        "two-loop-D0937-fixed-mass-paper1-T1.json",
    ):
        chart = list(
            map(
                Q,
                json.loads((ROOT / "benchmarks" / name).read_bytes())["native_event"][
                    "coordinates"
                ],
            )
        )
        fixed = {m for m, c in f.items() if c[0] + chart[0] * c[1] or any(c[2:])}
        fu, ff = symanzik(edges, external_gram(chart))
        expect = {
            m: sum(x * y for x, y in zip(c, [1, *chart], strict=True))
            for m, c in f.items()
        }
        if set(f) != fixed or fu != u or ff != expect:
            raise ValueError(
                "specialized Symanzik support differs or affine reconstruction failed"
            )
        checks += check_polynomials(edges, external_gram(chart), fu, ff)
        endpoints.append({"file": name, "rational_mass_ratio": str(chart[0])})
    built = perf_counter()
    sectors = []
    for n in range(2, 9):
        for slots in combinations(range(8), n):
            first = [m for m in u if set(m) <= set(slots)]
            second = [m for m in f if set(m) <= set(slots)]
            weights = scaling(first + second, list(slots)) if first else None
            reason = momentum_reason(slots)
            if (not first or weights is not None) != (reason is not None):
                raise ValueError(
                    f"momentum and parametric scale tests disagree in {slots}"
                )
            sectors.append(
                {
                    "mask": sum(1 << i for i in slots),
                    "lines": n,
                    "scaleless_reason": reason,
                    "loop_rank_deficient": not bool(first),
                    "scaling_weights": list(map(str, weights))
                    if weights is not None
                    else None,
                }
            )
    classified = perf_counter()
    graphs = {}
    for graph in ("d0937", "d0496"):
        native = F / f"two-loop-gg-{graph}-complete-native-physical.json.gz"
        compressed = native.read_bytes()
        d = json.loads(gzip.decompress(compressed))
        if (d["helicity"], d["colour"], tuple(d["native_edge_order"])) != (
            11,
            2,
            EDGES,
        ):
            raise ValueError("unexpected graph projection or routing")
        rows = d["exact_uncut"]["uncut_physical_laurent"][
            "top_and_proper_laurent_weights_binary64"
        ]
        counts = Counter()
        for w, _ in rows:
            if len(w) != 11 or any(i > 0 for i in w[8:]):
                raise ValueError(
                    "expected polynomial numerator in the three extra scalar products"
                )
            counts[sum(1 << i for i, n in enumerate(w[:8]) if n > 0)] += 1
        if set(counts) != {s["mask"] for s in sectors}:
            raise ValueError("unexpected occupied sector support")
        stats = {}
        for n in range(2, 9):
            members = [s for s in sectors if s["lines"] == n]
            stats[n] = {
                "words": sum(counts[s["mask"]] for s in members),
                "scaleless_words": sum(
                    counts[s["mask"]] for s in members if s["scaleless_reason"]
                ),
                "scaleless_sectors": sum(
                    s["scaleless_reason"] is not None for s in members
                ),
            }
        for s in sectors:
            s.setdefault("words", {})[graph] = counts[s["mask"]]
        graphs[graph] = {
            "source_sha256": sha256(compressed).hexdigest(),
            "total_words": len(rows),
            "scaleless_words": sum(v["scaleless_words"] for v in stats.values()),
            "by_lines": stats,
        }
    out = {
        "schema": "ttH-native-nonplanar-scaleless-v1",
        "chart": ["1", "h", "s", "t13", "t14", "t23", "t24"],
        "canonical_edges": EDGES,
        "routing_source_sha256": sha256(path.read_bytes()).hexdigest(),
        "scope": "All occupied direct sectors in both native H11 singlet projections. The scaling witnesses cover all polynomial numerator insertions in these sectors.",
        "generic_U": [[[i + 1 for i in m], str(v)] for m, v in sorted(u.items())],
        "generic_F": [[[i + 1 for i in m], list(map(str, c))] for m, c in f.items()],
        "matching_endpoint_supports": endpoints,
        "square_completion_checks": checks,
        "graphs": graphs,
        "sectors": sectors,
    }
    times = {
        "symbolic_construction_and_polynomial_checks_seconds": built - start,
        "sector_certification_seconds": classified - built,
        "source_census_seconds": perf_counter() - classified,
    }
    return out, times


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    start = perf_counter()
    out, times = census()
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    print(
        json.dumps(
            {
                **times,
                "end_to_end_seconds": perf_counter() - start,
                "graphs": out["graphs"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
