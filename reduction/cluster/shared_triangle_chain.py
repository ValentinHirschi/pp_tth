"""Build the ordered ordinary IBP equations for two native H11 singlets."""

import gzip
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q

from shared_nonplanar_requests import SOURCES, mask
from three_line_sunsets import EDGES, ROOT, F, check_routing

SIX = (95, 159, 221)
FIVE = (31, 93, 157)


def read_gzip(path):
    compressed = path.read_bytes()
    return json.loads(gzip.decompress(compressed)), hashlib.sha256(
        compressed
    ).hexdigest()


def native_weights(native):
    """Reconstruct the complex numerator coefficients from both binary64 components."""
    weights = {}
    seen = set()
    for row in native["rows"]:
        word = tuple(row["powers"])
        high, low = row["epsilon_coefficients"], row["epsilon_coefficients_low"]
        if len(word) != 11 or word in seen or len(high) != len(low) or not high:
            raise ValueError("malformed or repeated native numerator word")
        seen.add(word)
        pairs = [
            tuple(Q(h) + Q(l) for h, l in zip(a, b, strict=True))
            for a, b in zip(high, low, strict=True)
        ]
        if any(len(p) != 2 for p in pairs):
            raise ValueError("malformed complex numerator coefficient")
        if any(any(p) for p in pairs):
            weights[word] = pairs
    return weights


def load_sources(graphs=SOURCES):
    check_routing()
    sources, metadata = [], {}
    chart, upper_rows = None, None
    for graph, flavour in graphs:
        native, native_sha = read_gzip(
            ROOT
            / "benchmarks"
            / f"two-loop-{graph.upper()}-uncut-scalar-numerator.json.gz"
        )
        upper, upper_sha = read_gzip(
            F / f"two-loop-gg-{graph}-complete-native-physical.json.gz"
        )
        if (
            native["native_id"],
            native["helicity_index"],
            native["ordered_colour_index"],
        ) != (upper["source_graph"], 11, 2):
            raise ValueError("unexpected helicity, colour or native graph")
        if (
            (upper["helicity"], upper["colour"]) != (11, 2)
            or tuple(upper["native_edge_order"]) != EDGES
            or tuple(native["physical_edge_order"]) != EDGES
        ):
            raise ValueError("incompatible native ordering or upper projection")
        if native["input_chart"]["chart_coordinates"] != upper[
            "chart"
        ] or chart not in (None, upper["chart"]):
            raise ValueError("graphs have different kinematics")
        chart = upper["chart"]
        rules = upper["exact_uncut"]["raw_uncut_ordinary_equations"]
        if upper_rows is not None and rules != upper_rows:
            raise ValueError("the two graphs require different eight-line equations")
        upper_rows = rules
        sources.append(native_weights(native))
        metadata[flavour] = {
            "graph": graph,
            "native_id": native["native_id"],
            "raw_numerator_sha256": native_sha,
            "upper_equations_file_sha256": upper_sha,
        }
    upper = []
    for row in upper_rows:
        seed = tuple(row["target"])
        terms = {}
        for w, (a, b) in row["terms"]:
            w = tuple(w)
            if w in terms:
                raise ValueError("repeated ordinary equation term")
            a, b = Q(a), Q(b)
            terms[w] = (a + 4 * b, -2 * b)
        upper.append((seed, terms))
    return sources, chart, upper, metadata


def triangle_equation(word, chart):
    # Divergence of (k-l+p2) in the inner loop. Coefficients are in epsilon.
    a, b, c = word[2:5]
    r, x, y = -word[5], -word[8], -word[9]
    if word[0] <= 0 or min(a, b, c) <= 0 or min(r, x, y, -word[10]) < 0:
        raise ValueError("unsupported triangle word")
    shifts = defaultdict(int)

    def term(raised, lowered, coefficient):
        if coefficient:
            index = list(word)
            index[raised] += 1
            if lowered is not None:
                index[lowered] -= 1
            shifts[tuple(index)] += coefficient

    term(2, 3, -a)
    term(4, 3, -c)
    term(4, 0, c)
    term(5, 3, r)
    term(5, 1, -r)
    term(5, 10, 2 * r)
    term(8, None, x * (1 - chart[4]) / 2)
    term(8, 7, Q(x, 2))
    term(8, 1, Q(-x, 2))
    term(9, None, -y * (1 - chart[3]) / 2)
    term(9, 0, Q(y, 2))
    term(9, 6, Q(-y, 2))
    return {
        word: (4 + r + x + y - a - 2 * b - c, -2),
        **{k: (v, 0) for k, v in shifts.items() if v},
    }


def triangle_order(w):
    return (w[0] + w[3], -w[5] - w[8] - w[9], w)


def chain(sources, chart, upper, sectors=(223, *SIX)):
    labels = set.union(*(set(weights) for weights in sources))
    for seed, row in upper:
        if seed in labels:
            labels.remove(seed)
            labels.update(w for w in row if w != seed)
    equations = list(upper)
    counts, daughters = {}, {}
    chart = tuple(map(Q, chart))
    for sector in sectors:
        requested = {w for w in labels if mask(w) == sector}
        todo = list(requested)
        rows, terminal = {}, set()
        while todo:
            seed = todo.pop()
            if seed in rows:
                continue
            row = rows[seed] = triangle_equation(seed, chart)
            for w in row:
                if w == seed:
                    continue
                if mask(w) == sector:
                    if triangle_order(w) >= triangle_order(seed):
                        raise ValueError("IBP does not lower this integral")
                    todo.append(w)
                elif mask(w).bit_count() == sector.bit_count() - 1:
                    terminal.add(w)
                else:
                    raise ValueError("unexpected daughter sector")
        equations.extend(
            (w, rows[w]) for w in sorted(rows, key=triangle_order, reverse=True)
        )
        daughters[sector] = terminal
        counts[sector] = {
            "physical_input_union": len(requested),
            "triangular_equations": len(rows),
            "daughters": len(terminal),
        }
        labels.difference_update(requested)
        labels.update(terminal)
    return equations, daughters, counts


def path_denominator(equations):
    """Maximum multiplicity of each linear pivot on any downstream path."""
    bounds = {}
    overall = Counter()
    seeds = {w for w, _ in equations}
    if len(seeds) != len(equations):
        raise ValueError("duplicate IBP pivot")
    for w, row in reversed(equations):
        a, b = row[w]
        bound = Counter()
        for k in row:
            if k != w and k in seeds:
                if k not in bounds:
                    raise ValueError("IBP source reappears after elimination")
                bound |= bounds[k]
        if not b:
            raise ValueError("expected an affine dimension pivot")
        bound[Q(-a, b)] += 1
        bounds[w] = bound
        overall |= bound
    return sorted(overall.items())
