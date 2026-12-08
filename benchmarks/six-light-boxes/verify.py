"""Reconstruct the six-light-box Born subtotal and its overlaps using exact rational arithmetic."""

import argparse
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ORDERS = tuple(range(-4, 1))
LIGHT = ("D0934", "D0935", "D0936", "D0937", "D0938", "D0939")
CROSSED = ("D0935", "D0936")
CONTROL = "D0496"
PRIOR_GRAPHS = ("D0934", "D0938", "D0937", "D0939", CONTROL)
BASE = "C1513"
NEW = "N_new_factorised_kernels"
ZERO = (Q(0), Q(0))
EULER_GAMMA = 0.57721566490153286061
FILES = {
    "canonical": (
        BENCH / "two-loop-D0937-planar-daughters.json",
        "54cf9b888f2d9091421b1e398b5b40379e756a00bd64592d3066cc2363be3528",
    ),
    "corners": (
        BENCH.parent
        / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json",
        "32fcb1da9b6f6465aee559af476affc9fd45e695bdf3d2576b5abdae1aebd442",
    ),
    "sector213": (
        BENCH.parent / "reduction/fixtures/two-loop-gg-sector213-scalars-500.json.gz",
        "8a2375a964f225ee9e74db87874280da8df9b0a9331716c5b4e4ece1596add6a",
    ),
    "sector87": (
        BENCH.parent / "reduction/fixtures/two-loop-gg-sector87-scalars-500.json.gz",
        "8123b5bd0bbf77cae687df943700f3ec571c62c6f5d2e8c19f7a794196b50d54",
    ),
    "weights": (
        HERE / "weights-and-kernels.json.gz",
        "d7c003874aaf529a720a5fda32c836e4312a0a7cd831d73400909e57ec8774da",
    ),
    "census": (
        HERE / "census.json.gz",
        "d8e33d988de8cfbde27958776c8aae04d90662ce736b4018cbe38b9517a2feb6",
    ),
    "overlap": (
        HERE / "overlap.json.gz",
        "b4864d738fd0d5de180eed631c96c54502e7b953934fdf41862a8d2ea8715a63",
    ),
    "prior": (
        BENCH / "two-loop-family-born-union-extension-fixture.json.gz",
        "a2ae7d7efab3a62fe62c8b862e215af4c0ee0e25e92f9b8073de0df1033cf3cc",
    ),
    "born": (
        BENCH.parent / "reduction/fixtures/two-loop-gg-light-box-born.json",
        "c28853eaeef6390d4cc7d43f3e20c6bbc994775cc57e8f5fa216a86535c8e5f1",
    ),
}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def checked_input(name):
    path, expected = FILES[name]
    payload = path.read_bytes()
    require(
        hashlib.sha256(payload).hexdigest() == expected,
        f"Digest mismatch for {path.name}",
    )
    return json.loads(gzip.decompress(payload) if path.suffix == ".gz" else payload)


def pair(z):
    a, b = z
    return Q(a), Q(b)


def plus(x, y, scale=1):
    return x[0] + scale * y[0], x[1] + scale * y[1]


def times(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def empty():
    return dict.fromkeys(ORDERS, ZERO)


def read_series(data):
    return {int(k): pair(z) for k, z in data.items()}


def combine(a, b, scale=1):
    return {o: plus(a[o], b[o], scale) for o in ORDERS}


def sum_series(items):
    result = empty()
    for item in items:
        result = combine(result, item)
    return result


def convolve(weights, kernel):
    out = empty()
    for n, weight in enumerate(weights):
        for k, scalar in kernel.items():
            order = k + n
            if order in out:
                out[order] = plus(out[order], times(weight, scalar))
    return out


def physical(series, mt):
    # Real part after applying the native phase -i and the two loop factors.
    norm = 2 / ((16 * math.pi**2) ** 2 * mt)
    raw = {o: norm * float(z[1]) for o, z in series.items()}
    finite = math.fsum(
        raw[o] * (2 * EULER_GAMMA) ** (-o) / math.factorial(-o) for o in ORDERS
    )
    return {"raw_GeV_minus2": raw, "finite_with_exp_2gammaE_epsilon_GeV_minus2": finite}


def check_event(fx, prior, tree):
    coords = fx["kinematic_chart"]
    require(
        coords == prior["kinematic_chart"] and prior["event"] == tree["point"],
        "Inconsistent event",
    )
    require(
        fx["top_mass_GeV"] == prior["event"]["top_mass_GeV"] == 173.3,
        "Wrong mass normalization",
    )
    require(
        [coords[i] for i in (0, 1, 4, 5, 2, 3)] == fx["sigma_P_chart"],
        "Wrong beam swap",
    )
    h, s, t13, t14, t23, t24 = map(Q, coords)
    cross = [(1 - t) / 2 for t in (t13, t14, t23, t24)]
    a, b, c, d = cross
    tt = (h - s) / 2 - 1 + sum(cross)
    gram = ((0, s / 2, a, b), (s / 2, 0, c, d), (a, c, 1, tt), (b, d, tt, 1))
    factors = fx["new_kernel_invariants"]["factorised"]
    sectors = {f"{r['target']}:{r['mask']}" for r in fx["requests"] if r["set"] == NEW}
    require(set(factors) == sectors, "Missing factorised sector invariants")
    for key, loops in factors.items():
        require(len(loops) == 2, f"{key} must factor into two loops")
        for loop in loops:
            shifts = [list(map(Q, r)) for r, _ in loop["line_shifts_masses"]]
            squares = []
            for i, u in enumerate(shifts):
                for v in shifts[i + 1 :]:
                    z = [x - y for x, y in zip(u, v, strict=True)]
                    squares.append(
                        sum(
                            z[j] * z[k] * gram[j][k] for j in range(4) for k in range(4)
                        )
                    )
            require(
                squares == list(map(Q, loop["pairwise_invariants_exact"])),
                f"Wrong invariants in {key}",
            )


def check_membership(fx, census):
    graphs = {*LIGHT, CONTROL}
    require(tuple(fx["orders"]) == ORDERS, "Wrong regulator orders")
    require(
        len(fx["graphs"]) == len(graphs) and set(fx["graphs"]) == graphs,
        "Wrong graph inventory",
    )
    require(
        fx["flavour_blocks"]["n_l^0"] == [CONTROL]
        and sorted(fx["flavour_blocks"]["n_l^1"]) == list(LIGHT)
        and set(fx["flavour_blocks"]) == {"n_l^0", "n_l^1"},
        "Wrong flavour assignment",
    )
    rows = {(r["target"], tuple(r["word"])): r for r in fx["requests"]}
    require(len(rows) == len(fx["requests"]), "Duplicate physical request")
    require(
        census["columns"]
        == ["chart", "word", "lines", "mask", "graphs", "status", "set"],
        "Census columns differ",
    )
    indexed = {}
    for target, word, lines, mask, label, status, group in census["rows"]:
        key = target, tuple(word)
        actual_mask = sum(1 << i for i, p in enumerate(word[:8]) if p > 0)
        require(
            key not in indexed and mask == actual_mask and lines == mask.bit_count(),
            f"Invalid census row {key}",
        )
        indexed[key] = status
        if status.startswith("kernel:"):
            row = rows.get(key)
            require(row is not None, f"Missing physical request {key}")
            require(
                (row["set"], row["status"], row["lines"], row["mask"])
                == (group, status, lines, mask),
                f"Request classification differs at {key}",
            )
            nz = {
                g
                for g, w in row["born_weights"].items()
                if any(Q(x) for z in w for x in z)
            }
            require(
                nz
                and nz == set(label.split("+")) == row["born_weights"].keys()
                and nz <= graphs,
                f"Graph membership differs at {key}",
            )
        else:
            require(
                group == "-"
                and key not in rows
                and status.startswith(("zero:", "no_kernel:")),
                f"Unclassified {key}",
            )
    require(
        rows.keys() <= indexed.keys() and len(indexed) == 14393, "Incomplete census"
    )
    require(
        Counter(r["set"] for r in rows.values()) == {BASE: 1490, NEW: 187},
        "Wrong kernel coverage",
    )
    return rows, indexed


def contract_requests(fx, rows):
    keys = fx["graphs"]
    by_set = {s: {g: empty() for g in keys} for s in fx["sets"]}
    merged = empty()
    kernels, weights = {}, {}
    graph_cells = Counter()
    for key, r in rows.items():
        kernel = read_series(r["kernel"])
        kernels[key] = kernel
        weights[key] = {g: tuple(map(pair, w)) for g, w in r["born_weights"].items()}
        collected = [ZERO, ZERO]
        for g, w in weights[key].items():
            require(len(w) == 2, f"Wrong spin-fit order at {key}")
            block = by_set[r["set"]]
            block[g] = combine(block[g], convolve(w, kernel))
            if g in LIGHT:
                graph_cells[g] += 1
                collected = [plus(v, z) for v, z in zip(collected, w, strict=True)]
        merged = combine(merged, convolve(collected, kernel))
    expect = fx["expected"]
    totals = {}
    for g in keys:
        for s, subtotal in by_set.items():
            require(
                subtotal[g] == read_series(expect["per_set_per_graph"][s][g]),
                f"Wrong contraction {s}/{g}",
            )
        totals[g] = sum_series(part[g] for part in by_set.values())
        require(
            totals[g] == read_series(expect["per_graph"][g]), f"Wrong total for {g}"
        )
    require(
        merged
        == sum_series(totals[g] for g in LIGHT)
        == read_series(expect["six_box_n_l1"]),
        "Six-box sum disagrees with the graph-by-graph calculation",
    )
    return by_set, totals, merged, kernels, weights, graph_cells


def check_old_four(fx, prior, overlap, rows, kernels, weights, base):
    moves = {
        (t, tuple(w)): image
        for t, w, image in overlap["earlier_1513_nonidentity_images"]
    }
    require(
        fx["published_1513"]["fixture_sha256"] == FILES["prior"][1],
        "Prior fixture reference differs",
    )
    projected = defaultdict(dict)
    seen = set()
    for r in prior["requests"]:
        k = (r["target"], tuple(r["word"]))
        seen.add(k)
        image = moves.get(k, [(k[0], k[1], "1")])
        require(len(image) == 1, f"Earlier key has a multi-term image {k}")
        target, word, factor = image[0]
        dest = (target, tuple(word))
        scale = Q(factor)
        require(
            dest in rows and rows[dest]["set"] == BASE,
            f"Prior key maps outside the base {k}",
        )
        old_kernel = read_series(r["kernel"])
        for order in set(kernels[dest]) | set(old_kernel):
            require(
                old_kernel.get(order, ZERO)
                == plus(ZERO, kernels[dest].get(order, ZERO), scale),
                f"Changed prior kernel {k}",
            )
        for g, w in r["born_weights"].items():
            old = projected[dest].get(g, (ZERO, ZERO))
            projected[dest][g] = tuple(
                plus(z, pair(v), scale) for z, v in zip(old, w, strict=True)
            )
    require(
        moves.keys() <= seen
        and len(moves) == 23
        and len(seen) == 1513
        and projected.keys() == {k for k, r in rows.items() if r["set"] == BASE},
        "The earlier canonical images do not cover the common set",
    )
    for k, gs in projected.items():
        for g in PRIOR_GRAPHS:
            require(
                gs.get(g, (ZERO, ZERO)) == weights[k].get(g, (ZERO, ZERO)),
                f"Changed prior weight {k} {g}",
            )
    for g in PRIOR_GRAPHS:
        expected = sum_series(
            read_series(prior["expected"][s][g]) for s in prior["sets"]
        )
        require(base[g] == expected, f"Original projection differs for {g}")


def nearby(a, b, relative):
    size = max(1, abs(a[0]), abs(a[1]), abs(b[0]), abs(b[1]))
    return max(abs(a[0] - b[0]), abs(a[1] - b[1])) <= relative * size


def check_crossed_sunsets(tree, overlap, kernels, rows, census):
    # The two nonzero ordered Born components overlap all three two-loop colours.
    metric = ((Q(16, 3), Q(-2, 3), Q(4)), (Q(-2, 3), Q(16, 3), Q(4)))
    require(overlap["born_sha256"] == FILES["born"][1], "Born reference differs")
    projectors = {}
    for row in tree["helicities"]:
        h = sum((sign > 0) << (3 - i) for i, sign in enumerate(row["helicities"]))
        for c in range(3):
            z = ZERO
            for b, gram_row in zip(row["ordered"], metric, strict=True):
                z = plus(z, (Q(b["re"]), -Q(b["im"])), gram_row[c])
            projectors[f"h{h}-c{c}"] = z
    total = empty()
    for g in CROSSED:
        records = overlap["crossed_pair"][g]
        prior = empty()
        require(
            len(projectors) == 48
            and projectors.keys() == records["prior_helicity_colour_sums"].keys(),
            f"Missing earlier helicity or colour for {g}",
        )
        for hc, values in records["prior_helicity_colour_sums"].items():
            for o, z in zip((-2, -1, 0), values, strict=True):
                prior[o] = plus(prior[o], times(projectors[hc], pair(z)))
        mapped = empty()
        words = set()
        for r in records["words"]:
            word = tuple(r["word"])
            require(word not in words, f"Duplicate earlier sunset for {g}")
            words.add(word)
            kernel = empty()
            for target, tw, factor in r["image"]:
                key = target, tuple(tw)
                status = census[key]
                if status == "zero:certified_scaleless":
                    continue
                require(
                    status == "kernel:table_3_line" and rows[key]["set"] == BASE,
                    f"Unsupplied sunset image {key}",
                )
                for o, z in kernels[key].items():
                    kernel[o] = plus(kernel[o], z, Q(factor))
            for o, val in zip((-2, -1, 0), r["sigma_P_sunset"], strict=True):
                require(
                    nearby(kernel[o], pair(val), Q("1e-32")),
                    f"Crossed sunset kernel differs for {g} {word}",
                )
            mapped = combine(
                mapped, convolve(tuple(map(pair, r["born_weights"])), kernel)
            )
        require(len(words) == 40, f"Wrong number of earlier native sunsets for {g}")
        require(
            all(nearby(mapped[o], prior[o], Q("1e-13")) for o in ORDERS),
            f"Earlier Born sum differs for {g}",
        )
        total = combine(total, mapped)
    return total


def replay(fx, census, prior, tree, overlap):
    check_event(fx, prior, tree)
    rows, classifications = check_membership(fx, census)
    by_set, totals, six, kernels, weights, cells = contract_requests(fx, rows)
    base = by_set[BASE]
    check_old_four(fx, prior, overlap, rows, kernels, weights, base)
    known_sunsets = check_crossed_sunsets(tree, overlap, kernels, rows, classifications)
    require(totals[CONTROL] == base[CONTROL], "The zero-light control changed")
    old_four = sum_series(base[g] for g in PRIOR_GRAPHS if g != CONTROL)
    crossed_base = sum_series(base[g] for g in CROSSED)
    new_kernels = sum_series(by_set[NEW][g] for g in LIGHT)
    gain = combine(six, old_four, -1)
    require(
        gain == combine(crossed_base, new_kernels),
        "Increments do not reproduce the six-box total",
    )
    parts = {
        "six_boxes": six,
        "four_boxes_1513": old_four,
        "gain_over_four_boxes": gain,
        "crossed_pair_on_existing_kernels": crossed_base,
        "all_six_on_new_kernels": new_kernels,
        "earlier_40_native_sunsets_per_crossed_graph": known_sunsets,
        "gain_over_four_boxes_and_crossed_sunsets": combine(gain, known_sunsets, -1),
        "D0496_zero_light_control": totals[CONTROL],
    }
    return {
        "kinematics": "500 GeV, HV, bare, unit couplings, mu=mt=173.3 GeV",
        "light_box_graph_cells": dict(sorted(cells.items())),
        "unique_evaluated_requests": len(rows),
        "finite_and_poles": {
            name: physical(block, fx["top_mass_GeV"]) for name, block in parts.items()
        },
        "per_graph": {
            g: physical(block, fx["top_mass_GeV"]) for g, block in totals.items()
        },
    }


def five_line_precision(fx):
    selected = {
        (tuple(row["word"])): row
        for row in fx["requests"]
        if row["status"].startswith("kernel:table_5_line")
    }
    if len(selected) != 132:
        raise ValueError("Incomplete five-line precision inputs")
    t1 = checked_input("canonical")
    reference = checked_input("corners")["points"]["500_GeV"]
    if (
        t1["native_event"]["coordinates"] != fx["kinematic_chart"]
        or reference["T1_transport_sha256"] != FILES["canonical"][1]
    ):
        raise ValueError("Five-line reference chart differs")
    canonical = {r["published_row"]: r["coefficients"] for r in t1["canonical"]}
    # Published unit insertions: rows 39,41,43 carry (1-2eps)*eps^3*sqrt(G);
    # rows 47,49,51 carry eps^4 times a rational invariant.
    v12, v23, v34, v45, v15, m, h = map(Q, t1["top_crossed_paper_chart"])
    norms = {
        39: math.sqrt(v12**2 - 4 * m * h),
        41: math.sqrt((h + v23 - v45) ** 2 - 4 * m * v45),
        43: math.sqrt((h + v12 - v45) ** 2 - 4 * m * v45),
        47: abs(h + v12 + v15 - v34),
        49: abs(v15 + v45),
        51: abs(-h - v12 + v34 + v45),
    }
    tables = {}
    for r in reference["two_boundary_scalar_integrals"]:
        word = tuple(r["word"])
        if word not in selected:
            continue
        index = r["T1_row"]
        orders = range(r["first_order"], r["last_order"] + 1)
        bounds = []
        for j, o in enumerate(orders):
            coeffs = canonical[index]
            require(
                [v["weight"] for v in coeffs] == list(range(5)),
                "Incomplete canonical error table",
            )
            if index in (39, 41, 43):
                e = math.fsum(
                    2 ** (j - i) * float(coeffs[i]["primary_error"])
                    for i in range(j + 1)
                )
            else:
                e = float(coeffs[j]["primary_error"])
            bounds.append(e / float(norms[index]))
        tables[word] = (orders, r["s4"], r["s0"], bounds)
    require(len(tables) == 6, "Missing published T1 corners")
    for mask in (87, 213):
        packet = checked_input(f"sector{mask}")
        require(
            packet["chart"] == fx["kinematic_chart"], f"Wrong chart for sector {mask}"
        )
        for r in packet["words"]:
            word = tuple(r["word"])
            if word in selected and word not in tables:
                tables[word] = (
                    packet["scalar_orders"],
                    r["s4"]["laurent"],
                    r["s0"]["laurent"],
                    r["s4"]["L1_transport_error"],
                )
    require(tables.keys() == selected.keys(), "Missing transport errors")
    output = {}
    for label, graphs in (("six_light_boxes", LIGHT), ("D0496_zero_light", (CONTROL,))):
        shift, bounds = empty(), dict.fromkeys(ORDERS, 0.0)
        for word, r in selected.items():
            orders, primary, alternate, errors = tables[word]
            stored = read_series(r["kernel"])
            combined = [ZERO, ZERO]
            for g in graphs:
                for e, z in enumerate(r["born_weights"].get(g, [])):
                    combined[e] = plus(combined[e], pair(z))
            for k, s4, s0, err in zip(orders, primary, alternate, errors, strict=True):
                x, y = pair(s4), pair(s0)
                require(
                    k not in ORDERS or nearby(x, stored.get(k, ZERO), Q("1e-80")),
                    f"Transport central value differs for {word} at {k}",
                )
                delta = plus(x, y, -1)
                for e, weight in enumerate(combined):
                    o = k + e
                    if o in shift:
                        shift[o] = plus(shift[o], times(weight, delta))
                        bounds[o] += math.hypot(*weight) * float(err)
        scale = 2 / ((16 * math.pi**2) ** 2 * fx["top_mass_GeV"])
        output[label] = {
            "s4_minus_s0": physical(shift, fx["top_mass_GeV"]),
            "s4_transport_abs_error_GeV_minus2": {
                o: u * scale for o, u in bounds.items()
            },
            "s4_finite_with_exp_transport_abs_error_GeV_minus2": scale
            * math.fsum(
                u * (2 * EULER_GAMMA) ** (-o) / math.factorial(-o)
                for o, u in bounds.items()
            ),
        }
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--controls",
        action="store_true",
        help="also exercise the numerical and accounting checks",
    )
    args = parser.parse_args()
    data = [checked_input(k) for k in ("weights", "census", "prior", "born", "overlap")]
    result = replay(*data)
    result["five_line_transport"] = five_line_precision(data[0])
    if args.controls:
        import copy

        fx, census, prior, tree, overlap = data

        def rejected(name, check, *inputs):
            try:
                check(*inputs)
            except ValueError:
                return name
            raise RuntimeError(f"Accepted negative control {name}")

        wrong = dict(fx, kinematic_chart=fx["sigma_P_chart"])
        checks = [
            rejected("beam-swapped analysis event", check_event, wrong, prior, tree)
        ]
        wrong = dict(fx, flavour_blocks={**fx["flavour_blocks"], "n_l^0": ["D0935"]})
        checks.append(
            rejected("wrong zero-light graph", check_membership, wrong, census)
        )
        for name in (
            "D0935 sign",
            "D0936 removed",
            "kernels interchanged",
            "prior class changed",
        ):
            wrong = copy.deepcopy(fx)
            a = next(r for r in wrong["requests"] if "D0935" in r["born_weights"])
            if name == "D0935 sign":
                z = a["born_weights"]["D0935"][0]
                z[0] = str(-Q(z[0]) or 1)
            elif name == "D0936 removed":
                for r in wrong["requests"]:
                    r["born_weights"].pop("D0936", None)
            elif name == "kernels interchanged":
                b = wrong["requests"][-1]
                a["kernel"], b["kernel"] = b["kernel"], a["kernel"]
            else:
                a["set"] = NEW
            checks.append(rejected(name, replay, wrong, census, prior, tree, overlap))
        bad_overlap = copy.deepcopy(overlap)
        bad_overlap["crossed_pair"]["D0935"]["words"][0]["born_weights"][0] = ["0", "0"]
        checks.append(
            rejected(
                "earlier sunset weight dropped",
                replay,
                fx,
                census,
                prior,
                tree,
                bad_overlap,
            )
        )
        result["negative_controls_rejected"] = checks
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
