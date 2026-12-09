"""Test the weight-five obstruction for every native spin and cross-check column."""

from fractions import Fraction as Q

from field_check import (
    NF,
    PRIME,
    apply_weights,
    denominators,
    interpolation_weights,
    regulator_points,
)
from ordinary import FLAVOURS, ROOT, gz, mod, pivots, require


def input_columns(words, upper, plan, p):
    """Columns 0–15 are helicities, 16 is Born, and 17–19 are the producer's diagnostics."""
    seeds = {w for w, _ in upper}
    keep = seeds | {tuple(plan["words"][i]) for i in plan["targets"]}
    bench = ROOT / "benchmarks"
    single = gz(bench / "two-loop-D0496-all-helicity-numerator.json.gz")
    pair = gz(bench / "two-loop-D0937-D0939-all-helicity-numerator.json.gz")
    diff = gz(bench / "two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz")
    require(single["chart"] == pair["chart"] == diff["chart"] == words["chart"], "regulator sources chart")

    def dyadic(cells, b):
        z = pow(2, -b, p)
        return tuple(x * z % p for x in cells)

    def project(rows, factors):
        out = [0] * 4
        for cell, (u, v) in zip(rows, factors, strict=True):
            for i in (0, 2):
                x, y = cell[i : i + 2]
                out[i] += u * x - v * y
                out[i + 1] += u * y + v * x
        return tuple(v % p for v in out)

    colours = ((-6, -6, 1), (0, 0, 1))
    factors = [
        [
            tuple(sum(mod(Q(row[j][k]), p) * mix[j] for j in range(3)) % p for k in (0, 1))
            for row in single["component_projectors_conj_B_G"]
        ]
        for mix in colours
    ]

    def decode(packet):
        return {
            tuple(w): [dyadic(c[4 * h : 4 * h + 4], b) for h in range(16)]
            for w, b, c in packet["words"]
            if tuple(w) in keep
        }

    plus, minus = decode(pair), decode(diff)
    left, right = {}, {}
    for w, c in plus.items():
        d = minus[w]
        dd = [tuple(((x + s * y) * pow(2, -1, p)) % p for x, y in zip(c[11], d[11])) for s in (-1, 1)]
        left[w] = c + [project(c, factors[0]), *dd, project(d, factors[0])]
    for w, c in single["words"]:
        w = tuple(w)
        if w in keep:
            col = [dyadic(c[i + 1 : i + 5], c[i]) for i in range(0, len(c), 5)]
            right[w] = [*col[:16], project(col[:16], factors[1]), *col[16:]]
    require(
        all(len(c) == 20 for data in (left, right) for c in data.values()), "native diagnostic column count"
    )
    return (left, right), seeds


def dual(plan, upper, leading, words, p, e, mutated_index):
    """Apply the transpose of both ordinary reductions once per leading canonical row."""
    daughters = list(map(tuple, words["words"]))
    labels = list(map(tuple, plan["words"]))
    ids = {w: i for i, w in enumerate(labels)}
    outputs = [[0] * len(labels) for _ in leading]
    for k, (_, (den, sparse)) in enumerate(leading.items()):
        inverse = pow(den, -1, p)
        for i, num in sparse.items():
            outputs[k][ids[daughters[i]]] = num * inverse % p
    # This extra functional detects deletion of one contributing word in every nonzero source pole tested.
    outputs.append([0] * len(labels))
    outputs[-1][ids[daughters[mutated_index]]] = 1
    piv = pivots(plan, p, e)
    active = sorted(piv)
    for v in outputs:
        for lead in active:
            v[lead] = -sum(c * v[j] for j, c in piv[lead].items()) % p
    targets = set(plan["targets"])
    vals = {w: [v[i] for v in outputs] for w, i in ids.items() if i in targets}
    for seed, row in reversed(upper):
        a, b = row[seed]
        inv = -pow(mod(a, p) + e * mod(b, p), -1, p)
        acc = [0] * len(outputs)
        for w, (a, b) in row.items():
            if w in vals:
                scale = (mod(a, p) + e * mod(b, p)) % p
                for i, x in enumerate(vals[w]):
                    acc[i] += scale * x
        vals[seed] = [v * inv % p for v in acc]
    return vals


def check(words, upper, plan, leading, grouped):
    p = PRIME
    raw, seeds = input_columns(words, upper, plan, p)
    rows = {r: v for r, v in leading.items() if v[1]}
    require(set(rows) == {37, 45, 47, 49, 51, 80, 81}, "nonzero leading map row set")
    probe = next(i for i in rows[80][1] if i in grouped["n_l^1"]["total"][0][0][1])
    points = regulator_points()[:14]
    data = []
    for e in points:
        duals = dual(plan, upper, rows, words, p, e, probe)
        accum = {}
        for f, source in zip(FLAVOURS, raw, strict=True):
            for label in ("direct", "induced"):
                acc = [[0] * 8 for _ in range(40)]
                for w, cols in source.items():
                    if (w in seeds) != (label == "induced"):
                        continue
                    v = duals[w]
                    for col, (a, b, c, d) in enumerate(cols):
                        for h, weight in enumerate(((a + e * c) % p, (b + e * d) % p)):
                            dest = acc[col * 2 + h]
                            for j, x in enumerate(v):
                                dest[j] += weight * x
                accum[f, label] = [[v % p for v in row] for row in acc]
        data.append(accum)
    _, fit, hold = interpolation_weights(points, 10, denominators(NF, p), p, -1)
    nonzero_mutations = 0
    for f in FLAVOURS:
        for label in ("direct", "induced", "total"):
            for k in range(40):
                for j in range(8):
                    if label == "total":
                        vals = [(s[f, "direct"][k][j] + s[f, "induced"][k][j]) % p for s in data]
                    else:
                        vals = [s[f, label][k][j] for s in data]
                    require(apply_weights(hold, vals[:10], p) == vals[10:], "all-column regulator holdout")
                    pole = apply_weights(fit, vals[:10], p)[0]
                    if j < 7:
                        require(
                            pole == 0,
                            f"weight-five obstruction at {f}/{label}/column {k // 2}/component {k % 2}",
                        )
                    else:
                        nonzero_mutations += int(pole != 0)
    require(nonzero_mutations > 0, "dropped-word control fails to expose a leading coefficient")
    return {
        "prime": p,
        "columns_per_flavour": 20,
        "classes": 3,
        "canonical_rows": 28,
        "real_valued_obstructions": 2 * 20 * 3 * 28 * 2,
        "nonzero_obstructions": 0,
        "source_projections_changed_by_dropping_probe_word": nonzero_mutations,
    }
