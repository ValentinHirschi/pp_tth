"""Integrate a scalar on the frozen chart, from the value-free geometry and ordinary NumPy source."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import secdec1l as sd
from replay import POWERS, as_series, read, require


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--column", type=int, default=38, choices=(38, 41, 44, 45, 70, 71, 72, 74, 75)
    )
    parser.add_argument("--point", choices=("archived", "1tev"), default="archived")
    parser.add_argument(
        "--method", choices=("direct", "circle", "recurrence"), default="direct"
    )
    parser.add_argument(
        "--budget",
        type=int,
        default=100_000,
        help="Approximate maximum evaluations per sector",
    )
    parser.add_argument(
        "--shifted-budget",
        type=int,
        help="D+2 budget for the recurrence; defaults to --budget",
    )
    parser.add_argument("--deformation", type=float, default=2.0)
    parser.add_argument("--tolerance", type=float, default=1e-9)
    parser.add_argument(
        "--check-small",
        action="store_true",
        help="Run the archived 500 GeV box-38 smoke test and three triangle anchors.",
    )
    args = parser.parse_args()
    records = read("records.json.gz")
    defs = (
        "frozen/definitions.json"
        if args.point == "archived"
        else "frozen/definitions_1tev.json"
    )
    channel = json.loads(records[defs])["channels"]["gg"]
    master = channel["masters"][str(args.column)]
    geom = sd.master_from_definition(master, channel["point"], f"gg{args.column}")
    if args.check_small:
        require(
            (
                args.point,
                args.column,
                args.method,
                args.budget,
                args.deformation,
                args.tolerance,
            )
            == ("archived", 38, "direct", 100000, 2.0, 1e-9),
            "--check-small uses default archived box-38 settings",
        )
    if args.method == "recurrence":
        b, B = geom.recurrence_b()
        parts = [
            geom.pinch(i).laurent_adaptive(
                args.deformation, args.tolerance, args.budget
            )
            for i in range(geom.N)
        ]
        high, info = geom.shifted(6).laurent_adaptive(
            args.deformation, args.tolerance, args.shifted_budget or args.budget
        )
        values = {
            p: (
                -sum(float(w) * v[p] for w, (v, _) in zip(b, parts, strict=True))
                + float(B) * ((geom.N - 5) * high[p] + 2 * high.get(p - 1, 0))
            )
            / 2
            for p in POWERS
        }
        evals = info["evals"] + sum(detail["evals"] for _, detail in parts)
    elif args.method == "circle":
        values, info = geom.laurent_adaptive_circle(
            args.deformation, 0.15, 24, args.tolerance, args.budget
        )
        evals = info["evals"]
    else:
        values, info = geom.laurent_adaptive(
            args.deformation, args.tolerance, args.budget
        )
        evals = info["evals"]
    out = {
        "point": args.point,
        "gg_column": args.column,
        "method": args.method,
        "evaluations": evals,
        "laurent": {p: [v.real, v.imag] for p, v in values.items()},
    }
    if args.check_small:
        # Open the held-out reference only after the fresh box integration.
        frozen = as_series(
            read("freeze-1.json")["masters"]["gg:38:archived"]["laurent"]
        )
        difference = {p: abs(values[p] - frozen[p]) for p in POWERS}
        require(
            all(
                difference[p] < t
                for p, t in zip(POWERS, (1e-5, 1e-5, 1e-4, 1e-3, 3e-3), strict=True)
            ),
            "Reduced-budget box smoke check failed",
        )
        out["box_abs_difference_from_frozen_high_budget"] = difference
        sys.path.insert(0, str(HERE.parent))
        from anchor_squared import anchor

        checks = {}
        for j, kind in ((21, "euclidean"), (24, "euclidean"), (31, "timelike_00s_ttt")):
            m = channel["masters"][str(j)]
            I = sd.master_from_definition(m, channel["point"])
            ref = anchor(m, channel["point"], kind)
            for mode in ("expand", "circle"):
                val, _ = I.laurent(
                    "ts", 90, lam=2.0, mode=mode, radius=0.15, npts_circle=24
                )
                worst = max(abs(val[p] - ref[p]) for p in (0, 1, 2))
                pole_limit = 0.0 if mode == "expand" else 5e-13
                require(
                    max(abs(val[-2]), abs(val[-1])) <= pole_limit and worst < 1e-9,
                    "Triangle analytic anchor differs",
                )
                checks[f"gg{j}_{mode}"] = worst
        out["max_difference_from_independent_triangle_anchors"] = checks
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
