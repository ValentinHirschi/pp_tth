"""Direct three- and four-propagator contributions to a light-box numerator."""

import gzip
import json
from fractions import Fraction

import mpmath as mp
from evaluate_massless_four_line import endpoint
from evaluate_three_line_sunsets import point_kernels as sunset_kernels
from evaluate_three_line_sunsets import text_pair
from project_bubble_tensors import point_kernels as bubble_kernels
from shared_nonplanar_requests import mask
from sunset_integrals import number
from three_line_sunsets import F


def fixture(name):
    path = F / ("two-loop-gg-" + name)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def low_sector_kernels(chart):
    """Evaluate existing scalar rules, checking all four-line sectors are disjoint."""
    census = fixture("d0937-d0496-scaleless.json")
    zeros = {s["mask"] for s in census["sectors"] if s["scaleless_reason"]}
    _, three = sunset_kernels(fixture("direct-three-line-sunsets.json.gz"), chart)
    _, _, four = endpoint(
        fixture("direct-four-line-massless.json.gz"),
        {"native_event": {"coordinates": chart}},
    )
    _, coincident = bubble_kernels(
        fixture("coincident-two-master.json.gz"), (Fraction(1), *map(Fraction, chart))
    )
    parts = [coincident]
    for file in (
        "null-pair-complete-physical.json",
        "fractional-triangle-four-line-physical.json.gz",
    ):
        doc = fixture(file)
        point = doc["points"]["500_GeV"]
        if point["chart"] != chart or doc["laurent_orders"] != [-2, -1, 0]:
            raise ValueError("incompatible physical tensor table")
        rows = {
            tuple(r["word"]): [mp.mpc(*v) for v in r["laurent"]]
            for r in point["tensors"]
        }
        if len(rows) != len(point["tensors"]):
            raise ValueError("duplicate four-line tensor")
        parts.append(rows)
    seen = set(map(mask, four))
    for part in parts:
        masks = set(map(mask, part))
        if masks & seen:
            raise ValueError("overlapping four-line sectors")
        four.update(part)
        seen.update(masks)
    expected = {
        s["mask"]
        for s in census["sectors"]
        if s["lines"] == 4 and not s["scaleless_reason"]
    }
    if seen != expected:
        raise ValueError("missing four-line sectors")
    return zeros, {3: three, 4: four}


def direct_contributions(weights, zeros, kernels):
    sums = {n: [mp.mpc(0)] * 3 for n in kernels}
    counts = {n: {"integrated": 0, "scaleless": 0} for n in kernels}
    for word, columns in sorted(weights.items()):
        sector = mask(word)
        lines = sector.bit_count()
        if lines not in kernels:
            continue
        if sector in zeros:
            counts[lines]["scaleless"] += 1
            continue
        scalar = kernels[lines][word]
        counts[lines]["integrated"] += 1
        for order, (re, im) in enumerate(columns[:3]):
            coefficient = mp.mpc(number(re), number(im))
            for index in range(3 - order):
                sums[lines][order + index] += coefficient * scalar[index]
    return {
        n: {**counts[n], "laurent": list(map(text_pair, value))}
        for n, value in sums.items()
    }
