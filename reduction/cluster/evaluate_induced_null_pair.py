"""Build and evaluate the shared five-invariant reductions for native sectors 92 and 156."""

import argparse
from fractions import Fraction
import gzip
import json
from pathlib import Path
from time import perf_counter

import mpmath as mp
from evaluate_fractional_triangle import point_charts
from induced_null_pair import MASKS, ORDERS, build_symbolic, evaluate_point, requests
from project_undotted_daughters import archived_kernels
from light_box_direct import fixture
from verify_three_line_sunsets import relative


def previous_results(point, chart, sectors):
    scalar = fixture("five-line-dotted-null-pair-scalars.json.gz")
    key = "500_GeV" if point == "rational_mass_500_GeV" else point
    if list(map(Fraction, scalar["points"][key]["chart"][1:])) != list(chart[1:]):
        raise ValueError("scalar references do not share the five invariants")
    old_scalar = {
        tuple(x["word"]): x["laurent"] for x in scalar["points"][key]["scalars"]
    }
    undotted = {
        tuple(x["word"])
        for sec in sectors.values()
        for x in sec["words"]
        if max(x["word"]) == 1
    }
    old_tensor = archived_kernels(point, chart, undotted)
    gaps = {"numerator_free": [], "unit_power": []}
    for sec in sectors.values():
        for row in sec["words"]:
            w = tuple(row["word"])
            for label, stored, offset in (
                ("numerator_free", old_scalar, 0),
                ("unit_power", old_tensor, 2),
            ):
                if w in stored:
                    refs = stored[w]
                    gaps[label].extend(
                        relative(mp.mpc(*z), mp.mpc(*old))
                        for z, old in zip(
                            row["laurent"][offset : offset + len(refs)],
                            refs,
                            strict=True,
                        )
                    )
    if (
        len(gaps["numerator_free"]) != 84
        or len(gaps["unit_power"]) != 168
        or any(max(g) > mp.mpf("2e-34") for g in gaps.values())
    ):
        raise ValueError(
            (
                "archived scalar or tensor regression",
                [(k, len(v), mp.nstr(max(v), 8)) for k, v in gaps.items()],
            )
        )
    return {
        k: {"comparisons": len(v), "maximum_scaled_difference": mp.nstr(max(v), 13)}
        for k, v in gaps.items()
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["build", "point"])
    p.add_argument("output", type=Path)
    p.add_argument("--point", choices=tuple(point_charts()), default="500_GeV")
    p.add_argument("--chart", help="h,s,t13,t14,t23,t24 as six rational numbers")
    p.add_argument(
        "--table", type=Path, help="use the compiled table at its fixed Higgs mass"
    )
    a = p.parse_args()
    start = perf_counter()
    words, digest = requests()
    if a.action == "build":
        result, times = build_symbolic(words)
        result["five_to_four_weights_logical_sha256"] = digest
        result["schema"] = "pp-tth-null-pair-five-invariant-Schwinger-sources-v1"
        raw = json.dumps(result, separators=(",", ":")).encode()
        a.output.write_bytes(gzip.compress(raw, mtime=0))
    else:
        known = point_charts()
        chart = tuple(map(Fraction, a.chart.split(","))) if a.chart else known[a.point]
        if len(chart) != 6:
            raise ValueError("expected six chart coordinates")
        label = next((n for n, c in known.items() if chart == c), "custom")
        table = json.loads(gzip.decompress(a.table.read_bytes())) if a.table else None
        if table is not None and table["five_to_four_weights_logical_sha256"] != digest:
            raise ValueError("the fixed-mass table describes different source weights")
        entries, times = {}, {}
        for sec in MASKS:
            entries[str(sec)], times[str(sec)] = evaluate_point(
                sec, chart, words[sec], table
            )
        checks = previous_results(label, chart, entries) if label in known else None
        result = {
            "schema": "pp-tth-null-pair-714-scalar-Laurent-v1",
            "point": label,
            "chart": list(map(str, chart)),
            "scalar_orders": ORDERS,
            "source_weights_digest": digest,
            "sectors": entries,
            "reference_checks": checks,
        }
        a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    times["end_to_end_in_process_seconds"] = perf_counter() - start
    print(json.dumps(times, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
