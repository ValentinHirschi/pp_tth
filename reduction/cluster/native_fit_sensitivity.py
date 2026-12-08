"""Measure the signed contribution of each numerator degree and regulator order at fixed input."""

import argparse
import json
from pathlib import Path

import mpmath as mp


def diagnostic(weights, kernels):
    accum = {}
    for word, regulator in weights.items():
        if word not in kernels:
            continue
        degree = sum(1 - p for p in word[:8]) - sum(word[8:])
        group = accum.setdefault(
            degree,
            {
                "words": 0,
                "maximum_absolute_weight": [mp.mpf(0)] * 3,
                "signed_by_weight_order": [[mp.mpc(0)] * 3 for _ in range(3)],
            },
        )
        group["words"] += 1
        for k in range(3):
            weight = mp.mpc(*regulator[k])
            group["maximum_absolute_weight"][k] = max(
                group["maximum_absolute_weight"][k], abs(weight)
            )
            for i in range(k, 3):
                group["signed_by_weight_order"][k][i] += weight * kernels[word][i - k]

    def pair(z):
        return [mp.nstr(mp.re(z), 24), mp.nstr(mp.im(z), 24)]

    groups = {}
    for k, rec in sorted(accum.items()):
        totals = list(map(sum, zip(*rec["signed_by_weight_order"], strict=True)))
        groups[k] = {
            "words_in_nonzero_sectors": rec["words"],
            "maximum_absolute_weight": list(
                map(lambda x: mp.nstr(x, 12), rec["maximum_absolute_weight"])
            ),
            "signed_laurent": list(map(pair, totals)),
            "signed_by_weight_order": [
                list(map(pair, row)) for row in rec["signed_by_weight_order"]
            ],
        }
    return {
        "definition": "F=sum(1-a_i) on the first eight slots minus the sum of the three ISP powers; weight and Laurent indices are epsilon^(0,1,2) and epsilon^(-2,-1,0), respectively.",
        "scope": "The signed subtotal by fitted degree measures sensitivity to those stored coefficients. It is not a bound on the upstream fit error.",
        "by_factor_count": groups,
    }


def main():
    import gzip
    from evaluate_three_line_sunsets import F, POINTS, TABLE, point_kernels
    from three_line_sunsets import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    mp.mp.dps = 80
    coords = json.loads(POINTS[0][1].read_bytes())["native_event"]["coordinates"]
    table = json.loads(gzip.decompress(TABLE.read_bytes()))
    _, kernels = point_kernels(table, coords)
    reference = json.loads(
        (F / "two-loop-gg-direct-three-line-physical.json").read_bytes()
    )
    result = {}
    for graph, raw in reference["signed_graphs_at_500_GeV"].items():
        doc, weights, digest = source(graph)
        if digest != raw["source_sha256"] or coords != doc["chart"]:
            raise ValueError("numerator provenance mismatch")
        info = diagnostic(weights, kernels)
        for i, pair in enumerate(raw["signed_laurent"]):
            added = sum(
                mp.mpc(*g["signed_laurent"][i])
                for g in info["by_factor_count"].values()
            )
            if abs(added - mp.mpc(*pair)) > mp.mpf("1e-20") * max(1, abs(added)):
                raise ValueError("degree subtotals do not reassemble the signed sum")
        result[graph] = {"source_sha256": digest, **info}
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
