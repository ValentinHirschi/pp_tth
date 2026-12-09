"""Exact mass shells, crossing and physical-region checks before evaluating the official library."""

import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
MT2 = Q(1733, 10) ** 2
KEYS = ("v12", "v23", "v34", "v45", "v15", "mt²", "q²")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum(
        (-1) ** j * z * determinant([r[:j] + r[j + 1 :] for r in a[1:]])
        for j, z in enumerate(a[0])
    )


def physical(v):
    a, b, c, s, d, m, h = v
    require(
        m > 0
        and 0 < h < 4 * m
        and min(a, b) > 0
        and min(a * a, b * b) > 4 * m * h
        and max(c, d) < 0,
        "Outside the published ttH mass or crossing domain",
    )
    gap = s - 4 * m - h
    require(gap > 0 and gap * gap > 16 * m * h, "Below the three-particle threshold")
    # Twice the all-incoming Gram matrix. The nonadjacent entries follow from sum p_i=0.
    g = [
        [2 * m, a, s - a - b - 2 * m - h, h + b - s - d, d],
        [a, 2 * h, b, d - h - b - c, c - h - d - a],
        [s - a - b - 2 * m - h, b, 2 * m, c, h + a - c - s],
        [h + b - s - d, d - h - b - c, c, 0, s],
        [d, c - h - d - a, h + a - c - s, s, 0],
    ]
    require(all(sum(row) == 0 for row in g), "Momentum conservation failed")
    minors = {
        n: [
            determinant([[g[i][j] for j in indices] for i in indices])
            for indices in itertools.combinations(range(5), n)
        ]
        for n in (3, 4)
    }
    require(
        min(minors[3]) > 0 and max(minors[4]) < 0, "Physical Gram conditions failed"
    )
    require(
        g[0][2] > 0 and all(g[i][j] < 0 for i in range(3) for j in (3, 4)),
        "Initial/final signs differ",
    )
    return {
        "smallest_three_line_Gram_times_8": str(min(minors[3])),
        "four_line_Gram_times_16": str(minors[4][0]),
        "q2_over_mt2": str(h / m),
    }


def from_native(event, crossed):
    h, s, t13, t14, t23, t24 = event
    v = [s + t13 + t23 - h - 2, s + t14 + t24 - h - 2, t13 - 1, s, t24 - 1, Q(1), h]
    if not crossed:
        v = [v[1], v[0], t14 - 1, s, t23 - 1, Q(1), h]
    return v


def points():
    stored = {}
    for label, name in [
        ("archived", "two-loop-D0937-planar-daughters.json"),
        ("paper1", "two-loop-D0937-fixed-mass-paper1-T1.json"),
    ]:
        bank = json.loads((ROOT / "benchmarks" / name).read_bytes())
        event = list(map(Q, bank["native_event"]["coordinates"]))
        require(
            tuple(bank["ordering"]) == KEYS
            and bank["native_routing_witness"]["top_exchange"]
            and not bank["native_routing_witness"]["beam_exchange"],
            "Unexpected basis/leg ordering",
        )
        for crossed, field in (
            (True, "top_crossed_paper_chart"),
            (False, "native_paper_chart"),
        ):
            v = from_native(event, crossed)
            require(
                v == list(map(Q, bank[field])),
                "Exact published chart disagrees with channel map",
            )
        require(
            event[0]
            == (
                Q.from_float(125.0**2 / 173.3**2)
                if label == "archived"
                else Q(125) ** 2 / MT2
            ),
            "Incorrect Higgs ratio",
        )
        stored[label] = {
            "native": event,
            "chart": from_native(event, True),
            "scale": MT2,
        }
        stored[label + "_uncrossed"] = {
            "native": event,
            "chart": from_native(event, False),
            "scale": MT2,
        }
        if label == "archived":
            a, b, c, s, d, m, h = from_native(event, True)
            stored["archived_Z"] = {
                "native": event,
                "chart": [b, a, d, s, c, m, h],
                "scale": MT2,
            }
            stored["archived_half_scale"] = {
                "native": event,
                "chart": from_native(event, True),
                "scale": MT2 / 2,
            }
            stored["archived_unit_top"] = {
                "native": event,
                "chart": from_native(event, True),
                "scale": Q(1),
            }
    # New rational phase-space coordinates, with the same physical masses as fixed-mass paper1.
    event = [Q(125) ** 2 / MT2, Q(167, 20), Q(-7, 4), Q(-4, 3), Q(-21, 10), Q(-11, 4)]
    stored["fresh"] = {"native": event, "chart": from_native(event, True), "scale": MT2}
    stored["s4"] = {
        "chart": list(map(Q, (73781, 74098, -82315, 307009, -76978, 29929, 15625))),
        "scale": Q(1),
    }
    for point in stored.values():
        point["physical"] = physical(point["chart"])
        point["input"] = [str(v * point["scale"]) for v in point["chart"]]
    return stored


if __name__ == "__main__":
    print(json.dumps(points(), indent=2, default=str))
