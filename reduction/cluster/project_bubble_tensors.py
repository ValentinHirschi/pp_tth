"""Project all four massive bubble-insertion sectors onto their unit four-line integral and sunset."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import inputs
from evaluate_massless_four_line import jet_mul, signed, unit_jet
from evaluate_three_line_sunsets import POINTS, text_pair
from on_shell_four_line import coincident, off_shell_jet
from sunset_integrals import number, sunset
from three_line_sunsets import LINES, P2, TB, UNIT, ZERO, F, T, add, dot, scale


def minus(a, b):
    return add(a, scale(b, -1))


def factor(index, order, q):
    _, b, k, _ = order
    rb, rk = LINES[b][1], LINES[k][1]
    rc = minus(rk, rb)
    if index < 8:
        kind, shift, mass = LINES[index]
        origin = {"l": rb, "k": rk, "k-l": rc}[kind]
        delta = minus(shift, origin)
        c = add(dot(delta, delta), scale(UNIT, -mass))
        x = scale(delta, {"l": 2, "k": 0, "k-l": -2}[kind])
        y = scale(delta, 0 if kind == "l" else 2)
        w = int(kind == "l")
    else:
        is_outer = index == 10
        vec = (T, TB, P2)[index - 8]
        c = scale(dot(rb if is_outer else rk, vec), -1)
        x, y = (vec, ZERO) if is_outer else (ZERO, vec)
        w = 0
    longitudinal = add(x, scale(y, Q(1, 2)))
    return (
        {
            "constant": list(map(str, c)),
            "w": w,
            "Q_dot_L": list(map(str, dot(q, longitudinal))),
            "Q_dot_Y": list(map(str, dot(q, y))),
        },
        longitudinal,
        y,
    )


def build():
    start = perf_counter()
    cases = coincident()
    graphs, targets = inputs(set(cases))
    prepared = perf_counter()
    sectors = []
    for mask, (slots, order, z) in cases.items():
        a, b, _, _ = order
        q = minus(LINES[a][1], LINES[b][1])
        rows = []
        markers = set()
        pairs = set()
        for word in sorted(targets[slots]):
            ids = tuple(i for i, n in enumerate(word) for _ in range(max(0, -n)))
            if len(ids) > 2 or any(n > 1 for n in word):
                raise ValueError(
                    f"two-factor, unit-denominator projector cannot integrate {word}"
                )
            markers.update(ids)
            if len(ids) == 2:
                pairs.add(ids)
            rows.append({"word": word, "factors": ids})
        data = {i: factor(i, order, q) for i in sorted(markers)}
        pair_values = [
            {
                "pair": (i, j),
                "L_dot_L": list(map(str, dot(data[i][1], data[j][1]))),
                "Y_dot_Y": list(map(str, dot(data[i][2], data[j][2]))),
            }
            for i, j in sorted(pairs)
        ]
        sectors.append(
            {
                "mask": mask,
                "z": list(map(str, z)),
                "factors": {str(i): v[0] for i, v in data.items()},
                "pairs": pair_values,
                "rows": rows,
            }
        )
    doc = {
        "schema": "ttH-two-master-four-line-transverse-projector-v1",
        "chart": ["1", "h", "s", "t13", "t14", "t23", "t24"],
        "masters": [
            "undotted four-line insertion",
            "three-line one-mass sunset obtained by cancelling the outer massless line",
        ],
        "scope": "Closed symbolic two-master projector for 144 direct scalar or tensor words at z nonzero, with mt²=1.",
        "graphs": {g: r[1] for g, r in graphs.items()},
        "sectors": sectors,
    }
    return doc, {
        "read_inputs_seconds": prepared - start,
        "symbolic_projector_seconds": perf_counter() - prepared,
    }


def surface(sect, chart):
    def form(v):
        return sum(Q(a) * b for a, b in zip(v, chart, strict=True))

    z = form(sect["z"])
    if not z:
        raise ValueError(
            "transverse projector requires nonzero Q²; the parameter representation also covers z=0"
        )
    a = ((1 - z) / (2 * z), -1 / (2 * z), 0)
    a2 = jet_mul(a, a)
    w = (0, 1, 0)
    transverse = minus(w, scale(a2, z))
    by_factor = {}
    for i, data in sect["factors"].items():
        ql = form(data["Q_dot_L"])
        by_factor[int(i)] = (
            add((form(data["constant"]), Q(data["w"]), 0), scale(a, ql)),
            ql,
            form(data["Q_dot_Y"]),
        )
    pair_values = {
        tuple(pair["pair"]): (form(pair["L_dot_L"]), form(pair["Y_dot_Y"]))
        for pair in sect["pairs"]
    }
    polys = {}
    zero = (0, 0, 0)
    for row in sect["rows"]:
        indices = tuple(row["factors"])
        if not indices:
            polys[tuple(row["word"])] = ((1, 0, 0), zero, zero)
        elif len(indices) == 1:
            polys[tuple(row["word"])] = (by_factor[indices[0]][0], zero, zero)
        else:
            (A, C, Y), (B, E, V) = (by_factor[i] for i in indices)
            ll, yy = pair_values[indices]
            # Rows are ordered by powers 0,1,2 of 1/(D-1); columns by w^0,w^1,w^2.
            polys[tuple(row["word"])] = (
                jet_mul(A, B),
                add(
                    scale(transverse, ll - C * E / z),
                    scale(minus(scale(a2, Y * V), scale(w, yy)), Q(1, 4)),
                ),
                scale(transverse, (yy - Y * V / z) / 4),
            )
    return z, polys


def coefficients_at(poly, z, e):
    d = 3 - 2 * e
    w = [sum(Q(poly[j][k]) / d**j for j in range(3)) for k in range(3)]
    return (
        w[0] + w[2] * e * (1 - z) ** 2 / (3 * (1 - e)),
        w[1] + w[2] * (1 + z) * (3 - 4 * e) / (3 * (1 - e)),
    )


def coefficients(poly, z):
    # Taylor jets of (D-1)^(-m), D=4-2epsilon. Retaining through
    # epsilon² suffices because both masters have at most a double pole.
    w = [
        tuple(
            sum(Q(poly[m][k], 3**m) * c for m, c in enumerate(basis))
            for basis in [(1, 1, 1), (0, Q(2, 3), Q(4, 3)), (0, Q(4, 9), Q(4, 3))]
        )
        for k in range(3)
    ]
    c = (1 - z) ** 2 / 3
    a = (0, c, c)
    b = (1 + z, -(1 + z) / 3, -(1 + z) / 3)
    return add(w[0], jet_mul(w[2], a)), add(w[1], jet_mul(w[2], b))


def point_kernels(doc, chart):
    masters = {}
    kernels = {}
    for sec in doc["sectors"]:
        z, polys = surface(sec, chart)
        if z not in masters:
            v = number(z)
            masters[z] = (
                unit_jet("A²", 1) if z == 1 else off_shell_jet(v),
                sunset(v, True)[0],
            )
        i0, i1 = masters[z]
        for word, poly in polys.items():
            c0, c1 = coefficients(poly, z)
            kernels[word] = add(
                jet_mul(tuple(map(number, c0)), i0),
                jet_mul(tuple(map(number, c1)), i1),
            )
    return masters, kernels


def evaluate(doc):
    mp.mp.dps = 80
    start = perf_counter()
    graphs, _ = inputs({s["mask"] for s in doc["sectors"]})
    previous = json.loads(
        (F / "two-loop-gg-coincident-four-line-physical.json").read_bytes()
    )
    for g, r in graphs.items():
        if doc["graphs"][g] != r[1]:
            raise ValueError("two-master numerator provenance mismatch")
    times = {"read_inputs_seconds": perf_counter() - start}
    out = {
        "schema": "ttH-four-line-two-master-physical-v1",
        "laurent_orders": [-2, -1, 0],
        "points": {},
        "signed_graphs_at_500_GeV": {},
    }
    for name, path in POINTS:
        before = perf_counter()
        chart = (
            Q(1),
            *map(Q, json.loads(path.read_bytes())["native_event"]["coordinates"]),
        )
        masters, kernels = point_kernels(doc, chart)
        times[name + "_evaluation_seconds"] = perf_counter() - before
        out["points"][name] = {
            "native_chart": list(map(str, chart[1:])),
            "shared_scalar_masters": {
                str(z): [list(map(text_pair, i0)), list(map(text_pair, i1))]
                for z, (i0, i1) in masters.items()
            },
            "evaluated_scalar_words": len(kernels),
        }
        if name == "500_GeV":
            before = perf_counter()
            for graph, (coords, _, weights) in graphs.items():
                if tuple(map(Q, coords)) != chart[1:]:
                    raise ValueError("graph and scalar chart differ")
                record = signed(weights, kernels)
                record["included_direct_words"] = record.pop(
                    "all_massless_four_line_words"
                )
                ref = previous["signed_graphs_at_500_GeV"][graph]
                diff = [
                    abs(mp.mpc(*a) - mp.mpc(*b))
                    for a, b in zip(
                        record["signed_laurent"], ref["signed_laurent"], strict=True
                    )
                ]
                if max(diff) > mp.mpf("1e-26"):
                    raise ValueError("two-master and direct signed results disagree")
                record["absolute_difference_from_18_function_result"] = [
                    mp.nstr(v, 12) for v in diff
                ]
                out["signed_graphs_at_500_GeV"][graph] = record
            times["signed_convolution_seconds"] = perf_counter() - before
    return out, times


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["build", "evaluate", "probe", "point"])
    p.add_argument("table", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--chart",
        metavar="h,s,t13,t14,t23,t24",
        help="six comma-separated rational coordinates",
    )
    p.add_argument("--epsilon", type=Q)
    args = p.parse_args()
    start = perf_counter()
    if args.action == "build":
        doc, times = build()
        raw = (json.dumps(doc, indent=2) + "\n").encode()
        args.table.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    elif args.action in ("probe", "point"):
        if args.chart is None or args.output is None:
            p.error("a point or probe requires --chart and --output")
        if args.action == "probe" and args.epsilon is None:
            p.error("a rational probe requires --epsilon")
        raw = gzip.decompress(args.table.read_bytes())
        coordinates = args.chart.split(",")
        if len(coordinates) != 6:
            p.error("--chart requires h,s,t13,t14,t23,t24")
        chart = (Q(1), *map(Q, coordinates))
        doc = json.loads(raw)
        result = {
            "chart": coordinates,
            "projector_sha256": hashlib.sha256(raw).hexdigest(),
        }
        if args.action == "point":
            mp.mp.dps = 80
            _, kernels = point_kernels(doc, chart)
            result["laurent_orders"] = [-2, -1, 0]
            rows = [
                {"word": word, "values": list(map(text_pair, jet))}
                for word, jet in kernels.items()
            ]
        else:
            result["epsilon"] = str(args.epsilon)
            rows = []
            for sec in doc["sectors"]:
                z, polys = surface(sec, chart)
                rows.extend(
                    {
                        "mask": sec["mask"],
                        "word": word,
                        "coefficients": list(
                            map(str, coefficients_at(poly, z, args.epsilon))
                        ),
                    }
                    for word, poly in polys.items()
                )
        result["rows"] = rows
        args.output.write_text(json.dumps(result, indent=2) + "\n")
        times = {"words": len(rows), "chart": coordinates}
        if args.action == "probe":
            times["epsilon"] = str(args.epsilon)
    else:
        if not args.output:
            p.error("evaluate requires --output")
        raw = gzip.decompress(args.table.read_bytes())
        doc, times = evaluate(json.loads(raw))
        doc["uncompressed_projector_sha256"] = hashlib.sha256(raw).hexdigest()
        args.output.write_text(json.dumps(doc, indent=2) + "\n")
    print(json.dumps({**times, "overall_seconds": perf_counter() - start}, indent=2))


if __name__ == "__main__":
    main()
