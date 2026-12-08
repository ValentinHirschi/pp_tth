"""Reduce every three-propagator word in the direct D0937 and D0496 projections."""

import argparse
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
F = ROOT / "reduction/fixtures"
CHART = ("1", "h", "s", "t13", "t14", "t23", "t24")
P1, P2, T, TB = (tuple(int(j == i) for j in range(4)) for i in range(4))
ZERO = (0, 0, 0, 0)
UNIT = (1, 0, 0, 0, 0, 0, 0)
NIL = (0,) * 7
# q_i^2-m_i^2 with q_i=l+r, k-l+r or k+r. The canonical loop orientation
# in the sunset is positive for l and k-l and negative for k.
LINES = (
    ("l", (-1, -1, 0, 0), 0), ("l", ZERO, 0),
    ("k-l", ZERO, 0), ("k-l", P2, 0), ("k", (-1, 0, 0, 0), 0), ("k", ZERO, 0),
    ("l", (-1, -1, 0, 1), 1), ("l", (0, 0, -1, 0), 1),
)
EDGES = (7, 8, 9, 10, 12, 11, 5, 6)


def add(*terms):
    return tuple(map(sum, zip(*terms, strict=True)))


def scale(v, factor):
    return tuple(factor * x for x in v)


def dot(a, b):
    # Coefficients of a.b in the symbolic four-vector Gram matrix.
    out = []
    for j in range(7):
        m, h, s, v13, v14, v23, v24 = (int(i == j) for i in range(7))
        tt = 2 * m + h - s - v13 - v14 - v23 - v24
        twice = ((0, s, m-v13, m-v14), (s, 0, m-v23, m-v24),
                 (m-v13, m-v23, 2*m, tt), (m-v14, m-v24, tt, 2*m))
        out.append(Q(sum(a[i] * b[k] * twice[i][k] for i in range(4) for k in range(4)), 2))
    return tuple(out)


def check_routing():
    data = json.loads((ROOT / "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json").read_bytes())
    match = data["canonical_D0937_family"]
    if match["basis"] != ["k_can = l_native", "l_can = k_native+p1+p2"] or tuple(match["ordered_inverse_propagator_native_edges"]) != EDGES:
        raise ValueError("unrecognized canonical crossing")
    by_id = {e["edge"]: e for e in data["native_loop_edge_momenta"]}
    for edge, (direction, shift, mass) in zip(EDGES, LINES, strict=True):
        item = by_id[edge]
        a, b = item["loops"]
        native = (b, a, *add(item["shift"], (-a, -a, 0, 0)))
        canonical = (*{"k": (1, 0), "l": (0, 1), "k-l": (1, -1)}[direction], *shift)
        if native not in (canonical, scale(canonical, -1)) or int(not item["massless"]) != mass:
            raise ValueError(f"wrong affine routing or mass for native edge {edge}")


def source(graph):
    path = F / f"two-loop-gg-{graph}-complete-native-physical.json.gz"
    raw = path.read_bytes()
    document = json.loads(gzip.decompress(raw))
    if tuple(document["native_edge_order"]) != EDGES or (document["helicity"], document["colour"]) != (11, 2):
        raise ValueError("incompatible native graph projection")
    data = document["exact_uncut"]["uncut_physical_laurent"]
    rows = {}
    for w, coefficients in data["top_and_proper_laurent_weights_binary64"]:
        if sum(n > 0 for n in w[:8]) != 3:
            continue
        if (sum(abs(n) for n in w if n < 0) > 1 or max(w) != 1 or max(w[8:]) > 0
            or len(w) != 11 or tuple(w) in rows):
            raise ValueError(f"unexpected three-line word {w}")
        weights = dict(enumerate(coefficients, data["min_laurent_order"]))
        if any(any(c) for p, c in weights.items() if p < 0) or max(weights) < 2:
            raise ValueError("the signed finite part requires more scalar or numerator orders")
        rows[tuple(w)] = weights
    return document, rows, hashlib.sha256(raw).hexdigest()


def topology(support):
    selected = {LINES[i][0]: LINES[i] for i in support}
    if len(selected) == 1:
        return "free_loop", None
    if len(selected) == 2:
        lone = next(i for i in support if sum(LINES[i][0] == LINES[j][0] for j in support) == 1)
        if LINES[lone][2] == 0:
            return "massless_tadpole_factor", None
        # The other two lines are k,k-p1 or k-l,k-l+p2. Their interval is null.
        a, b = [i for i in support if i != lone]
        delta = add(LINES[a][1], scale(LINES[b][1], -1))
        if LINES[a][2] or LINES[b][2] or any(dot(delta, delta)):
            raise ValueError("expected a null massless bubble multiplying the massive tadpole")
        return "null_bubble_factor", None
    q = add(selected["l"][1], scale(selected["k"][1], -1), selected["k-l"][1])
    mass = selected["l"][2]
    if not mass and not any(dot(q, q)):
        return "null_massless_sunset", None
    return ("one_mass_sunset" if mass else "massless_sunset"), (q, selected)


def rule(word, kinematics):
    # Return A,B such that the integral is A*J + B*V, with <q_l>=Q*V
    # and <q_k>=<q_c>=Q*(J-V)/2. A cancelled line gives a massless tadpole.
    if kinematics is None:
        return NIL, NIL
    total, selected = kinematics
    indices = [i for i, n in enumerate(word) if n < 0]
    if not indices:
        return UNIT, NIL
    i, = indices
    if i < 8:
        kind, offset, mass = LINES[i]
        _, origin, kept_mass = selected[kind]
        diff = add(offset, scale(origin, -1))
        constant = add(dot(diff, diff), scale(UNIT, kept_mass - mass))
        momentum = scale(dot(total, diff), -2 if kind == "k" else 2)
    else:
        kind, vector = [("k", T), ("k", TB), ("l", P2)][i-8]
        origin = selected[kind][1]
        constant = scale(dot(origin, vector), -1)
        momentum = scale(dot(total, vector), -1 if kind == "k" else 1)
    if kind == "l":
        return constant, momentum
    return add(constant, scale(momentum, Q(1, 2))), scale(momentum, Q(-1, 2))


def build():
    start = perf_counter()
    check_routing()
    graphs = {g: source(g) for g in ("d0937", "d0496")}
    loaded = perf_counter()
    grouped = defaultdict(list)
    for w in sorted(set().union(*(v[1] for v in graphs.values()))):
        grouped[tuple(i for i, n in enumerate(w[:8]) if n == 1)].append(w)
    sectors = []
    for support, words in sorted(grouped.items()):
        classification, kinematics = topology(support)
        entries = []
        for w in words:
            a, b = rule(w, kinematics)
            entries.append({"word": w, "J": list(map(str, a)), "V": list(map(str, b))})
        sectors.append({"mask": sum(1 << i for i in support), "classification": classification,
                        "Q": kinematics[0] if kinematics else None, "entries": entries})
    census = {}
    for name, (doc, weights, digest) in graphs.items():
        counts = Counter()
        for sector in sectors:
            counts[sector["classification"]] += sum(tuple(row["word"]) in weights for row in sector["entries"])
        census[name] = {"stable_id": doc["source_graph"], "source_sha256": digest,
                        "words": len(weights), "words_by_class": dict(sorted(counts.items()))}
    result = {"schema": "ttH-direct-three-propagator-sunset-reduction-v1",
              "coefficients_in_order": CHART, "canonical_edges": EDGES,
              "definition": "A*J+B*V with J the scalar sunset and <q_l>=Q*V. All invariants are in units of m_t²; the first coefficient multiplies 1.",
              "scope": "Direct three-propagator terms in the native D0937 and D0496 H11 singlet projections. Higher sectors can contribute additional weights.",
              "graphs": census, "sectors": sectors}
    return result, {"source_and_routing_seconds": loaded-start, "symbolic_build_seconds": perf_counter()-loaded}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    result, timing = build()
    raw = (json.dumps(result, indent=2) + "\n").encode()
    args.output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    print(json.dumps({**timing, "build_and_write_seconds": perf_counter()-start,
                      "sectors": len(result["sectors"]), "graphs": result["graphs"],
                      "uncompressed_sha256": hashlib.sha256(raw).hexdigest()}, indent=2))


if __name__ == "__main__":
    main()
