"""Check the fixed physical event against the original momenta or its exact five-invariant chart."""

from fractions import Fraction
from pathlib import Path

from census import read
from projection import near, require

HERE = Path(__file__).resolve().parent


def check(key, event):
    k = "500" if key == "500mu1" else key
    if k in ("500", "1000"):
        if k == "500":
            old = next(
                x
                for x in read(HERE.parent / "two-loop-complete-mixed-gg.json")["points"]
                if x["point"] == "archived"
            )
        else:
            old = next(
                x
                for x in read(
                    HERE.parents[1]
                    / "double_heavy_double_virtual/fixtures/fixed_events.json.gz"
                )["events"]
                if x["event"] == "authors"
            )
            old = {
                **old,
                "mt_GeV": old["top_mass_GeV"],
                "mh_GeV": old["higgs_mass_GeV"],
            }
    else:
        filename = {
            "640": HERE.parent / "gg-factorized-top-current/fixtures/le4-point.json",
            "700": HERE.parent / "gg-factorized-top-current/fixtures/q5zr-point.json",
            "680": HERE / "fixtures/holdout-680.json",
        }[k]
        old = read(filename)
    require(
        all(old[a] == event[a] for a in ("momenta_GeV", "mt_GeV", "mh_GeV")),
        "physical event source mismatch",
    )
    p = event["momenta_GeV"]

    def dot(x, y):
        return x[0] * y[0] - sum(a * b for a, b in zip(x[1:], y[1:], strict=True))

    for i, mass in enumerate(
        (0.0, 0.0, event["mt_GeV"], event["mt_GeV"], event["mh_GeV"])
    ):
        near(dot(p[i], p[i]), mass**2, "event mass shell", atol=1e-8)
    for i in range(4):
        near(
            sum(v[i] for v in p[:2]),
            sum(v[i] for v in p[2:]),
            "momentum conservation",
            atol=2e-12,
        )
    x = (
        2 * dot(p[0], p[1]),
        2 * dot(p[0], p[2]),
        2 * dot(p[1], p[2]),
        2 * dot(p[0], p[3]),
        2 * dot(p[1], p[3]),
    )
    if "rational_inputs" in old:
        for value, label in zip(x, ("s", "y13", "y23", "y14", "y24"), strict=True):
            near(
                value,
                float(Fraction(old["rational_inputs"][label])),
                "exact rational chart",
                atol=2e-9,
            )
    return x


def colour_residuals(spin, members):
    from projection import T1, T2, contract

    ratios = []
    for n in (-1, 0, 1, 2):
        pair = [
            (complex(*a.get(str(n), (0, 0))), complex(*b.get(str(n), (0, 0))))
            for h, rows in spin["closed"][T1]["vectors"].items()
            for a, b in zip(rows, spin["closed"][T2]["vectors"][h], strict=True)
        ]
        ratios.append(max(abs(a + b) for a, b in pair) / max(abs(a) for a, b in pair))
    d, _ = contract(spin, members, only_colour="d")
    return {
        "orientation_reverse_relative_order_minus1_to_2": ratios,
        "largest_directed_abs_BstarM_d_finite": max(abs(v[4]) for v in d.values()),
        "largest_directed_abs_2Re_d_finite": max(
            abs(2 * v[4].real) for v in d.values()
        ),
    }
