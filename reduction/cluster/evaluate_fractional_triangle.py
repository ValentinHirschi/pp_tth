"""Evaluate all 576 scalar tensors, their signed projection and the complete direct four-line sum."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

import mpmath as mp
from build_massless_four_line import inputs
from evaluate_massless_four_line import jet_mul, signed
from evaluate_three_line_sunsets import POINTS, text_pair
from fractional_triangle_four_line import KERNELS
from fractional_triangle_kernels import amplitude_prefactors, gauss_nodes, integrate
from null_pair_four_line import form
from null_pair_tensor import polynomial
from sunset_integrals import number
from three_line_sunsets import F

RATIONAL_H = Q(125) ** 2 / Q("173.3") ** 2


def endpoint(table, chart, order=48, power=8):
    if tuple(map(tuple, table["K_jn"])) != KERNELS:
        raise ValueError("unexpected scalar kernel order")
    nodes = gauss_nodes(order)
    prefactors = [amplitude_prefactors(*k) for k in KERNELS]
    inverse_dim = (Q(1, 48), Q(7, 288), Q(37, 1728))
    result = {}
    for sec in table["sectors"]:
        geometry = tuple(form(x, (1, *chart)) for x in sec["u2_v2_interval"])
        coeffs = [polynomial(row, chart) for row in sec["rows"]]
        needed = {(f, t) for row in coeffs for f, _, t in row}
        raw = integrate(
            sec["outer_masses_squared"],
            geometry,
            KERNELS,
            needed,
            nodes,
            power,
            prefactors,
        )
        jets = {
            key: jet_mul(tuple(map(number, inverse_dim)), val)
            for key, val in raw.items()
        }
        for row, poly in zip(sec["rows"], coeffs, strict=True):
            val = [mp.mpc(0)] * 3
            for (fn, e, tp), v in poly.items():
                factor = number(v)
                for j in range(e, 3):
                    val[j] += factor * jets[fn, tp][j - e]
            result[tuple(row["word"])] = val
    return result


def point_charts():
    original, paper = [
        tuple(map(Q, json.loads(p.read_bytes())["native_event"]["coordinates"]))
        for _, p in POINTS
    ]
    if original[0] != Q(2343056035488559, 4503599627370496) or paper[0] != RATIONAL_H:
        raise ValueError("archived endpoint mass changed")
    return {
        "500_GeV": original,
        "rational_mass_500_GeV": (RATIONAL_H, *original[1:]),
        "fixed_mass_paper1": paper,
    }


def complete_four_line(graphs, new):
    groups = {
        "all_massless": "two-loop-gg-direct-four-line-massless-physical.json",
        "coincident": "two-loop-gg-coincident-four-line-physical.json",
        "null_pair": "two-loop-gg-null-pair-complete-physical.json",
    }
    prior = {}
    for label, filename in groups.items():
        path = F / filename
        prior[label] = json.loads(path.read_bytes())["signed_graphs_at_500_GeV"]
    cen = json.loads((F / "two-loop-gg-d0937-d0496-scaleless.json").read_bytes())[
        "sectors"
    ]
    result = {}
    for g in graphs:
        pieces = {name: doc[g] for name, doc in prior.items()}
        pieces["fractional_triangle"] = new[g]
        nonzero = {
            a["mask"]
            for a in cen
            if a["mask"].bit_count() == 4 and not a["scaleless_reason"]
        }
        seen = set()
        for part in pieces.values():
            masks = {int(x) for x in part["by_sector"]}
            if not masks.isdisjoint(seen):
                raise ValueError("overlap between signed four-line groups")
            seen.update(masks)
        if seen != nonzero:
            raise ValueError("incomplete signed four-line coverage")
        zero = sum(
            x["words"][g]
            for x in cen
            if x["mask"].bit_count() == 4 and x["scaleless_reason"]
        )
        covered = sum(part["words_in_nonzero_sectors"] for part in pieces.values())
        if covered + zero != sum(
            x["words"][g] for x in cen if x["mask"].bit_count() == 4
        ):
            raise ValueError("inconsistent four-line native census")
        result[g] = {
            "four_line_words": covered + zero,
            "zero_sector_words": zero,
            "nonzero_sector_words": covered,
            "four_line_sectors": sum(x["mask"].bit_count() == 4 for x in cen),
            "nonzero_four_line_sectors": len(seen),
            "signed_laurent": [
                text_pair(
                    sum(mp.mpc(*part["signed_laurent"][k]) for part in pieces.values())
                )
                for k in range(3)
            ],
            "parts": {name: part["signed_laurent"] for name, part in pieces.items()},
        }
    return result


def evaluate(table, order, power):
    mp.mp.dps = 60
    start = perf_counter()
    graphs, _ = inputs({s["mask"] for s in table["sectors"]})
    if {g: d[1] for g, d in graphs.items()} != table["graph_input_sha256"]:
        raise ValueError("wrong graph weights")
    charts = point_charts()
    times = {"read_inputs_seconds": perf_counter() - start}
    doc = {
        "schema": "ttH-fractional-triangle-four-line-physical-v1",
        "laurent_orders": [-2, -1, 0],
        "quadrature": {
            "legendre_order": order,
            "endpoint_substitution_power": power,
            "working_digits": mp.mp.dps,
        },
        "points": {},
    }
    for name, chart in charts.items():
        tic = perf_counter()
        ks = endpoint(table, chart, order, power)
        times[name + "_point_seconds"] = perf_counter() - tic
        doc["points"][name] = {
            "chart": list(map(str, chart)),
            "tensors": [
                {"word": w, "laurent": [text_pair(x) for x in jet]}
                for w, jet in ks.items()
            ],
        }
        if name == "500_GeV":
            tic = perf_counter()
            totals = {}
            for g, (coords, _, weights) in graphs.items():
                if tuple(map(Q, coords)) != chart or set(weights) != set(ks):
                    raise ValueError("signed event or sector coverage differs")
                outcome = signed(weights, ks)
                outcome["direct_words"] = outcome.pop("all_massless_four_line_words")
                totals[g] = outcome
            doc["signed_graphs_at_500_GeV"] = totals
            times["both_signed_contractions_seconds"] = perf_counter() - tic
            doc["all_direct_four_line_at_500_GeV"] = complete_four_line(graphs, totals)
    return doc, times


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--order", type=int, default=48)
    p.add_argument("--power", type=int, default=8)
    p.add_argument(
        "--chart", help="evaluate a single rational h,s,t13,t14,t23,t24 chart"
    )
    args = p.parse_args()
    start = perf_counter()
    if args.order < 4 or args.power < 1:
        p.error(
            "quadrature order must be at least four and substitution power positive"
        )
    raw = gzip.decompress(args.table.read_bytes())
    data = json.loads(raw)
    if args.chart:
        mp.mp.dps = 60
        chart = tuple(map(Q, args.chart.split(",")))
        if len(chart) != 6:
            p.error("expected six chart coordinates")
        tic = perf_counter()
        ks = endpoint(data, chart, args.order, args.power)
        times = {"point_seconds": perf_counter() - tic}
        doc = {
            "chart": list(map(str, chart)),
            "tensors": [
                {"word": w, "laurent": list(map(text_pair, j))} for w, j in ks.items()
            ],
        }
    else:
        doc, times = evaluate(data, args.order, args.power)
    doc["symbolic_table_sha256"] = hashlib.sha256(raw).hexdigest()
    output = (json.dumps(doc, indent=2) + "\n").encode()
    args.output.write_bytes(
        gzip.compress(output, mtime=0) if args.output.suffix == ".gz" else output
    )
    print(
        json.dumps({**times, "including_io_seconds": perf_counter() - start}, indent=2)
    )
