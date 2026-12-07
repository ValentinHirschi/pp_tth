"""Portable, independent uncut D0409 sector-215 row and physical-weight verifier."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import time

ACTIVE = (0, 1, 2, 4, 5, 6)
ISP = (3, 7, 8, 9, 10)
CORNER = tuple(int(i in ACTIVE) for i in range(11))


def read(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def residue(s, p):
    v = Fraction(s)
    return v.numerator * pow(v.denominator, -1, p) % p


def inverse(a, p):
    n = len(a)
    a = [list(row) + [int(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        j = next(j for j in range(i, n) if a[j][i] % p)
        a[i], a[j] = a[j], a[i]
        s = pow(a[i][i], -1, p)
        a[i] = [v * s % p for v in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                s = a[j][i]
                a[j] = [(x - s * y) % p for x, y in zip(a[j], a[i])]
    return [row[n:] for row in a]


def add(row, k, a, p):
    c = (row.get(k, 0) + a) % p
    if c:
        row[k] = c
    else:
        row.pop(k, None)


def axpy(dst, src, a, p):
    for k, v in src.items():
        add(dst, k, v * a, p)


def change(n, *shifts):
    a = list(n)
    for i, v in shifts:
        a[i] += v
    return tuple(a)


def degree(n):
    return sum(n[i] - 1 for i in ACTIVE), -sum(n[i] for i in ISP)


def on_cut(n):
    return all(n[i] > 0 for i in ACTIVE)


def seeds(dots, rank):
    def bounded(n, dims, cap, sign):
        if not dims:
            yield n
        else:
            for a in range(cap + 1):
                yield from bounded(
                    change(n, (dims[0], sign * a)), dims[1:], cap - a, sign
                )

    items = [
        k for n in bounded(CORNER, ACTIVE, dots, 1) for k in bounded(n, ISP, rank, -1)
    ]
    return sorted(items, key=lambda n: (sum(degree(n)), *degree(n), n))


def ordinary(edges, chart, p, d):
    h, s, a, b, c, f = chart
    half = pow(2, -1, p)
    g = [
        [0, s, 1 - a, 1 - b],
        [s, 0, 1 - c, 1 - f],
        [1 - a, 1 - c, 2, h + 2 - s - a - b - c - f],
        [1 - b, 1 - f, h + 2 - s - a - b - c - f, 2],
    ]
    g = [[half * v % p for v in row] for row in g]
    mapping, constants = [], []
    for edge in edges:
        k, l = edge["loops"]
        r = edge["shift"]
        mapping.append([k * k, l * l, k * l] + [k * v for v in r] + [l * v for v in r])
        constants.append(
            (
                sum(r[i] * r[j] * g[i][j] for i in range(4) for j in range(4))
                - int(not edge["massless"])
            )
            % p
        )
    for i in range(8, 11):
        mapping.append([int(j == i) for j in range(11)])
        constants.append(0)
    inv = inverse(mapping, p)

    def deriv(k, l, r, v, scalar):
        metric = [[scalar[0], half * scalar[2]], [half * scalar[2], scalar[1]]]
        kp, lp = [half * x for x in scalar[3:7]], [half * x for x in scalar[7:11]]
        if v < 2:
            ext = (kp, lp)[v]
            return 2 * (
                k * metric[v][0] + l * metric[v][1] + sum(x * y for x, y in zip(ext, r))
            )
        i = v - 2
        return 2 * (k * kp[i] + l * lp[i] + sum(x * y for x, y in zip(g[i], r)))

    def sample(denoms, op, j):
        scalar = [
            sum(x * (y - z) for x, y, z in zip(row, denoms, constants)) % p
            for row in inv
        ]
        v, loop = divmod(op, 2)
        if j < 8:
            k, l = edges[j]["loops"]
            return (k, l)[loop] * deriv(k, l, edges[j]["shift"], v, scalar) % p
        return (
            (loop == 1)
            * deriv(0, 0, [int(i == j - 7) for i in range(4)], v, scalar)
            % p
        )

    offsets = [[0] * 11] + [[int(i == j) for i in range(11)] for j in range(11)]
    table = []
    for op in range(12):
        cols = []
        for j in range(11):
            y = [sample(x, op, j) for x in offsets]
            cols.append(
                [
                    (k, v)
                    for k, v in enumerate([(v - y[0]) % p for v in y[1:]] + [y[0]])
                    if v
                ]
            )
        table.append(cols)

    def row(n, op):
        out = {}
        if op in (0, 3):
            add(out, n, d, p)
        for j, cols in enumerate(table[op]):
            if n[j]:
                for i, v in cols:
                    t = change(n, (j, 1), *((i, -1),) if i < 11 else ())
                    add(out, t, -n[j] * v, p)
        return out

    # External Gram projection of k, including proper sectors from all three spectator quadratics.
    kg = [
        {7: 1, 3: -1},
        {2: 1, 7: -1, 11: -s},
        {1: 1, 3: -1},
        {2: 1, 0: -1, 11: b + f - 2},
    ]
    ginv = inverse(g, p)
    base = change(CORNER, (6, 1))
    mu = {change(base, (3, -1)): 1}
    for i in range(4):
        for j in range(4):
            for v, cv in kg[i].items():
                for w, cw in kg[j].items():
                    t = change(base, *[(u, -1) for u in (v, w) if u < 11])
                    add(mu, t, -half * half * ginv[i][j] * cv * cw, p)
    return row, mu


def run(args):
    start = time.perf_counter()
    p = args.prime
    e = residue(args.epsilon, p)
    d = (4 - 2 * e) % p
    plan = read(args.plan)
    bank = read(args.weights)
    source = read(args.source)
    if source["physical_point"]["coordinates"] != bank["event"]:
        raise ValueError("source point and physics weights differ")
    if p < 3 or any(
        p % i == 0
        for i in itertools.takewhile(lambda i: i * i <= p, itertools.count(2))
    ):
        raise ValueError("supply an odd prime")
    allseeds = seeds(plan["dots"], plan["isp_degree"])
    edges = sorted(
        (e for e in source["native_graph"]["edges"] if not e["external"]),
        key=lambda e: e["edge"],
    )
    row, mu = ordinary(edges, [residue(s, p) for s in bank["event"]], p, d)
    # Negative master labels are symbolic and never enter physical-index ordering.
    m0, mm = -1, -2
    raw = {0: {CORNER: 1, m0: p - 1}, 1: dict(mu)}
    raw[1][mm] = p - 1
    for sid in plan["selected_sources"]:
        if sid >= 2:
            idx, op = divmod(sid - 2, 12)
            raw[sid] = row(allseeds[idx], op)
    targets = [r for r in bank["terms"] if r["paper_sector"] == 215]
    top = {tuple(t["powers"]) for t in targets}
    top.update(n for r in raw.values() for n in r if isinstance(n, tuple) and on_cut(n))
    ordered = sorted(top, key=lambda n: (*degree(n), n), reverse=True)
    idx = {n: i for i, n in enumerate(ordered)}
    idx[m0] = len(ordered)
    idx[mm] = len(ordered) + 1
    pivots = {}
    steps = {}
    rankorder = []
    for sid, r in raw.items():
        a = {idx[k]: v for k, v in r.items() if k in idx}
        old = []
        while a:
            j = min(a)
            v = a[j]
            if j not in pivots:
                scale = pow(v, -1, p)
                pivots[j] = {k: s * scale % p for k, s in a.items()}
                steps[j] = (sid, scale, old)
                rankorder.append(j)
                break
            old.append((j, v))
            axpy(a, pivots[j], -v, p)
    if len(pivots) != len(raw):
        raise ValueError("singular specialized source subset")

    def reduce(identity):
        a = {idx[n]: v for n, v in identity.items()}
        trace = {}
        for j in sorted(pivots):
            if j in a:
                v = a[j]
                trace[j] = v
                axpy(a, pivots[j], -v, p)
        if any(j < len(ordered) for j in a):
            raise ValueError("six-line integral unresolved")
        cert = {}
        for j in reversed(rankorder):
            if j in trace:
                sid, scale, old = steps[j]
                value = trace[j] * scale % p
                cert[sid] = value
                for k, v in old:
                    add(trace, k, -value * v, p)
        # Sum original uncut ordinary derivatives, canonical definitions and original target.
        full = {n: -v % p for n, v in identity.items()}
        canonical = [a.get(idx[m], 0) for m in (m0, mm)]
        for m, v in zip((m0, mm), canonical):
            add(full, m, v, p)
        for sid, v in cert.items():
            axpy(full, raw[sid], v, p)
        if any(isinstance(n, int) or on_cut(n) for n in full):
            raise ValueError(
                "full ordinary row certificate has a nonzero six-line residual"
            )
        return (
            canonical,
            sorted((n, p - v) for n, v in full.items()),
            sorted(cert.items()),
        )

    def digest(x):
        return hashlib.sha256(json.dumps(x, separators=(",", ":")).encode()).hexdigest()

    individual = []
    weighted = [{}, {}]
    unions = set()
    for t in targets:
        n = tuple(t["powers"])
        a, l, c = reduce({n: 1})
        unions.update(i for i, _ in l)
        individual.append(
            {"target": n, "canonical": a, "proper_terms": l, "raw_row_multipliers": c}
        )

        def v(poly):
            f = 0
            for s in reversed(poly):
                f = (f * e + residue(s, p)) % p
            return f

        inv = pow(v(t["denominator"]), -1, p)
        for z, k in zip(weighted, ("real_numerator", "imaginary_numerator")):
            add(z, n, inv * v(t[k]), p)
    phys = []
    full_weights = []
    for w in weighted:
        a, l, c = reduce(w)
        phys.append(
            {
                "canonical": a,
                "proper_terms": len(l),
                "proper_sha256": digest(l),
                "raw_equations": len(c),
                "proper_sector_masks": dict(
                    Counter(sum(1 << i for i in ACTIVE if n[i] > 0) for n, _ in l)
                ),
            }
        )
        full_weights.append(
            {"canonical": a, "proper_terms": l, "raw_row_multipliers": c}
        )
    output = {
        "schema": "pp-tth.d0409.sector215.independent-worker.v1",
        "prime": p,
        "epsilon": args.epsilon,
        "d_residue": d,
        "raw_equations_with_two_definitions": len(raw),
        "rank": len(pivots),
        "individual_uncut_certificates": len(individual),
        "individual_proper_union": len(unions),
        "individual_canonical_sha256": digest(
            [(v["target"], v["canonical"]) for v in individual]
        ),
        "physical_components_real_imag": phys,
        "seconds": time.perf_counter() - start,
    }
    if args.coefficients:
        payload = json.dumps(
            {
                "prime": p,
                "epsilon": args.epsilon,
                "individual": individual,
                "physical": full_weights,
            },
            separators=(",", ":"),
        ).encode()
        Path(args.coefficients).write_bytes(gzip.compress(payload, mtime=0))
        output["detailed_uncompressed_sha256"] = hashlib.sha256(payload).hexdigest()
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "weights", "plan"):
        cli.add_argument(key)
    cli.add_argument("--prime", type=int, required=True)
    cli.add_argument("--epsilon", required=True)
    cli.add_argument(
        "--coefficients",
        help="write all 90 signed uncut coefficient maps and both physical sums as gzip JSON",
    )
    print(json.dumps(run(cli.parse_args()), separators=(",", ":")))
