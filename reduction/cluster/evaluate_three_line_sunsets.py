"""Integrate the direct three-line terms of two native 500 GeV helicity/colour projections."""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import mpmath as mp

from three_line_sunsets import CHART, F, ROOT, dot, source
from sunset_integrals import number, sunset

TABLE = F / "two-loop-gg-direct-three-line-sunsets.json.gz"
POINTS = (
    ("500_GeV", ROOT / "benchmarks/two-loop-D0937-planar-daughters.json"),
    ("fixed_mass_paper1", ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"),
)


def numeric_form(form, chart):
    return sum(Fraction(c)*v for c, v in zip(form, chart, strict=True))


def text_pair(z):
    return [mp.nstr(x, 38) if x else "0" for x in (mp.re(z), mp.im(z))]


def point_kernels(table, coords):
    chart = tuple(Fraction(c) for c in [1, *coords])
    cache, kernels, labels = {}, {}, {}
    for sector in table["sectors"]:
        if sector["Q"] is None:
            continue
        z = numeric_form(dot(sector["Q"], sector["Q"]), chart)
        massive = sector["classification"] == "one_mass_sunset"
        key = (z, massive)
        if key not in cache:
            cache[key] = sunset(number(z), massive)
        jv = cache[key]
        mask = sector["mask"]
        labels[mask] = {"Q_squared": str(z), "massive": massive,
                        "J": list(map(text_pair, jv[0])), "V": list(map(text_pair, jv[1]))}
        for row in sector["entries"]:
            a, b = (number(numeric_form(row[k], chart)) for k in ("J", "V"))
            kernels[tuple(row["word"])] = tuple(a*j + b*v for j, v in zip(*jv, strict=True))
    return labels, kernels


def contract(table, graph, sources, chart, kernels):
    doc, weights, digest = sources
    if doc["chart"] != chart or digest != table["graphs"][graph]["source_sha256"]:
        raise ValueError("graph weight provenance or physical chart mismatch")
    totals = [mp.mpc(0) for _ in range(3)]
    binary = [0j] * 3
    by_sector = {}
    count = active = 0
    for sector in table["sectors"]:
        values = [mp.mpc(0) for _ in range(3)]
        sector_count = 0
        for row in sector["entries"]:
            word = tuple(row["word"])
            if word not in weights:
                continue
            count += 1
            if word not in kernels or not any(kernels[word]):
                continue
            active += 1
            sector_count += 1
            for target in range(3):
                for order in range(target+1):
                    re, im = weights[word][order]
                    # mp.mpf(float) retains the exact stored binary64 number at 80 digits.
                    scalar = kernels[word][target-order]
                    values[target] += mp.mpc(re, im)*scalar
                    binary[target] += complex(re, im)*complex(scalar)
        if sector["Q"] is not None:
            by_sector[sector["mask"]] = {"nonzero_integral_words": sector_count,
                                          "signed_laurent": list(map(text_pair, values))}
        totals = [a+b for a, b in zip(totals, values, strict=True)]
    if count != len(weights) or count != table["graphs"][graph]["words"]:
        raise ValueError("incomplete graph support")
    return {"light_flavour_power": 1 if graph == "d0937" else 0, "source_sha256": digest,
            "all_direct_graph_words": len(doc["exact_uncut"]["uncut_physical_laurent"]["top_and_proper_laurent_weights_binary64"]),
            "three_line_words": count, "nonzero_integral_words": active,
            "signed_laurent": list(map(text_pair, totals)), "sectors": by_sector,
            "binary64_reaccumulation_absolute_difference":
                [mp.nstr(abs(i-j), 10) for i, j in zip(totals, binary, strict=True)]}


def evaluate(table_path):
    mp.mp.dps = 80
    start = perf_counter()
    raw = gzip.decompress(table_path.read_bytes())
    table = json.loads(raw)
    if table["coefficients_in_order"] != list(CHART) or len(table["sectors"]) != 56:
        raise ValueError("invalid three-line coefficient basis or sector count")
    graphs = {g: source(g) for g in table["graphs"]}
    times = {"table_and_numerators_seconds": perf_counter()-start}
    output = {"schema": "ttH-direct-three-line-sunset-physical-v1",
              "table_uncompressed_sha256": hashlib.sha256(raw).hexdigest(), "laurent_powers": [-2,-1,0],
              "helicity": 11, "ordered_colour": 2, "measure": "d^Dk/(i pi^(D/2)) per loop, mt²=mu²=1, physical +i0, no exp(EulerGamma*epsilon)",
              "scope": "Direct native three-propagator words only. Signs are the archived bare graph weights. Only the 500 GeV point has numerator weights.",
              "points": {}, "signed_graphs_at_500_GeV": {}}
    for name, path in POINTS:
        data = path.read_bytes()
        doc = json.loads(data)
        coords = doc["native_event"]["coordinates"]
        if doc["native_event"]["chart"] != list(CHART[1:]) or len(coords) != 6:
            raise ValueError("unknown native kinematic chart")
        now = perf_counter()
        labels, kernels = point_kernels(table, coords)
        times[name+"_evaluate_all_rules_seconds"] = perf_counter()-now
        output["points"][name] = {"native_event": doc["native_event"], "chart_source_sha256": hashlib.sha256(data).hexdigest(),
                                  "sunsets_by_sector": labels}
        if name == "500_GeV":
            now = perf_counter()
            output["signed_graphs_at_500_GeV"] = {g: contract(table, g, inputs, coords, kernels) for g, inputs in graphs.items()}
            times["signed_convolution_seconds"] = perf_counter()-now
    return output, times


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--table", type=Path, default=TABLE)
    args = parser.parse_args()
    start = perf_counter()
    output, times = evaluate(args.table)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({**times, "evaluation_and_write_seconds": perf_counter()-start,
                      "signed": {g: v["signed_laurent"] for g,v in output["signed_graphs_at_500_GeV"].items()}}, indent=2))


if __name__ == "__main__":
    main()
