"""Compare both orientations of the Wang 2 TeV event, including complex interferences."""

import argparse
import json
import math
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
from pathlib import Path

BENCHMARKS = Path(__file__).resolve().parents[1] / "benchmarks"
DATA = BENCHMARKS / "renormalization"
PARITY_TOLERANCE = 1e-8


def determinant(rows):
    total = 0
    for order in permutations(range(4)):
        inversions = sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])
        total += (-1) ** inversions * math.prod(rows[i][j] for i, j in enumerate(order))
    return total


def published_and_gram_volumes(point):
    events = json.loads(
        (BENCHMARKS / "oracle/two_loop_gg/boosted_born.json").read_text()
    )["events"]
    event = next(e for e in events if e["point"] == "boost1")
    momenta = [
        [Fraction(str(x)) / event["mt_GeV"] for x in p]
        for p in event["momenta_E_px_py_pz_GeV"][:4]
    ]
    published = float(determinant(momenta))
    s, t13, t14, t23, t24 = map(Fraction, point["coordinates"])
    tu = (Fraction(point["h"]) + 2 - s - t13 - t14 - t23 - t24) / 2
    gram = [
        [0, s / 2, (1 - t13) / 2, (1 - t14) / 2],
        [s / 2, 0, (1 - t23) / 2, (1 - t24) / 2],
        [(1 - t13) / 2, (1 - t23) / 2, 1, tu],
        [(1 - t14) / 2, (1 - t24) / 2, tu, 1],
    ]
    magnitude = math.sqrt(-determinant(gram))
    if published <= 0 or not math.isclose(published, magnitude, rel_tol=1e-12):
        raise ValueError(
            "the saved scalar chart and the published Wang momenta disagree"
        )
    return published, magnitude


def signed(value):
    if isinstance(value, dict):
        return complex(value["re"], value["im"])
    return complex(value)


def observables(report):
    values = {}
    for scheme in ("hv", "cdr"):
        for field in (
            "born",
            "fourth",
            "third",
            "double",
            "double_without_finite_one_loop",
            "single",
            "single_without_one_loop",
        ):
            values[f"{scheme}.{field}"] = signed(report[scheme][field])
    hard = report["hard"]
    for field in ("hv_hard_epsilon_one", "cdr_hard_epsilon_one"):
        values[field] = signed(hard[field])
    powers = hard["bare"]["epsilon_powers"]
    if powers != [-2, -1, 0, 1]:
        raise ValueError("incomplete extra-polarization Laurent series")
    for field, series in (
        ("bare", hard["bare"]["signed"]),
        ("uv", hard["ultraviolet_shift"]),
        ("ir", hard["minimal_ir_shift"]),
        ("hard", hard["hard_difference"]),
    ):
        for k, z in zip(powers, series, strict=True):
            values[f"extra_polarizations.{field}[{k}]"] = signed(z)
    scales = report["off_scale_direct_assemblies"]
    if sorted(row["mu_over_mt"] for row in scales) != [0.5, 2.0]:
        raise ValueError("both displaced scales are required")
    for row in scales:
        values[f"cdr.single.mu_over_mt={row['mu_over_mt']}"] = signed(row["signed"])
    return values


def compare(original, reflected, scalar):
    if (original["point"], reflected["point"], scalar["event"]) != ("boost1",) * 3:
        raise ValueError("the reflection check requires the Wang 2 TeV event")
    common = original["scalar_source"]
    if (
        common != reflected["scalar_source"]
        or original["scheme"] != reflected["scheme"]
    ):
        raise ValueError(
            "the two evaluations use different scalar inputs or conventions"
        )
    for key in (
        "source",
        "graphs",
        "master_count",
        "highest_master_power",
        "mu_squared",
    ):
        if original["hard"]["bare"][key] != reflected["hard"]["bare"][key]:
            raise ValueError(f"the bare contractions disagree on {key}")
    if (
        common["masters"] != len(scalar["masters"])
        or common["masters"] != 82
        or common["epsilon_range"] != [scalar["first_power"], scalar["last_power"]]
        or common["epsilon_range"] != [-2, 2]
        or any(common[k] != scalar["point"][k] for k in ("h", "coordinates"))
    ):
        raise ValueError("the scalar source does not match the physical contractions")
    published, magnitude = published_and_gram_volumes(scalar["point"])
    reflection = reflected["parity_reflection"]
    volume = reflection["signed_four_volume_over_mt4"]
    if (
        "parity_reflection" in original
        or reflection["heldout_helicities_reversed"] is not True
        or not math.isclose(volume, -magnitude, rel_tol=1e-12)
    ):
        raise ValueError(
            "the second evaluation must reverse the four-volume and all helicities"
        )
    controls = []
    for report in (original, reflected):
        count = report["independent_signed_lower_loop_coefficients"]
        worst = report["lower_loop_max_component_difference_over_its_born"]
        if count != 102 or not math.isfinite(worst) or worst < 0:
            raise ValueError("the signed lower-loop controls are incomplete or invalid")
        controls.append(
            {"count": count, "max_component_difference_over_its_born": worst}
        )
    first, second = observables(original), observables(reflected)
    born = original["cdr"]["born"]
    differences = {}
    for field, a in first.items():
        b = second[field]
        diff = abs(a - b)
        scaled = diff / max(1, born, abs(a), abs(b))
        if not math.isfinite(scaled):
            raise ValueError(
                f"{field} has a non-finite difference between orientations"
            )
        differences[field] = {"absolute": diff, "scaled": scaled}
    if not math.isclose(
        original["paper_5F"], reflected["paper_5F"], rel_tol=0, abs_tol=1e-11
    ):
        raise ValueError("the independent published reference has changed")
    passed = all(
        row["scaled"] <= PARITY_TOLERANCE for row in differences.values()
    ) and all(row["max_component_difference_over_its_born"] <= 1e-6 for row in controls)
    return {
        "event": "Wang 2 TeV, five active light flavours and one massive top",
        "published_four_volume_over_mt4": published,
        "absolute_four_volume_from_gram": magnitude,
        "reflected_four_volume_over_mt4": volume,
        "lower_loop_controls_original_reflected": controls,
        "signed_comparisons": len(first),
        "scale_in_denominator": "max(1, B, abs(original), abs(reflected))",
        "scaled_parity_tolerance": PARITY_TOLERANCE,
        "passed": passed,
        "max_scaled_difference": max(row["scaled"] for row in differences.values()),
        "max_absolute_difference": max(row["absolute"] for row in differences.values()),
        "differences": differences,
        "real_published_simple_pole": original["paper_5F"],
        "simple_poles_original_reflected": [
            r["cdr"]["single"] for r in (original, reflected)
        ],
        "publication_checks_passed": [
            r["within_numerical_and_printing_allowance"] for r in (original, reflected)
        ],
        "assembly_seconds_original_reflected": [
            r["seconds"] for r in (original, reflected)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--original", type=Path, default=DATA / "full-gluon-cdr-boost1.json"
    )
    parser.add_argument(
        "--reflected", type=Path, default=DATA / "full-gluon-cdr-boost1-mirrored.json"
    )
    parser.add_argument(
        "--scalar",
        type=Path,
        default=BENCHMARKS / "transport/one-loop-boost1-solution.json",
    )
    args = parser.parse_args()
    inputs = [
        path.read_bytes() for path in (args.original, args.reflected, args.scalar)
    ]
    result = compare(*(json.loads(raw) for raw in inputs))
    result["input_sha256_original_reflected_scalar"] = [
        sha256(raw).hexdigest() for raw in inputs
    ]
    print(json.dumps(result, indent=2))
    if not result["passed"]:
        raise SystemExit(
            "a parity comparison or lower-loop control exceeds its tolerance"
        )
