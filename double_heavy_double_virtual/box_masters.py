"""Replace the six-box scalar inputs with regulator-boundary and transported masters."""

import argparse
import csv
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

from check import FIX, ROOT, load
from reconstruct import c, inner, near, require, sc, z_h
from vertex_pv import dot

COLUMNS = (0, 8, 9, 10, 11, 12, 31, 32, 33, 34, 35, 67, 68, 69)
BOXES = (67, 68, 69)
POWERS = (-2, -1, 0, 1)
TAGS = ("m2", "m1", "0", "p1")


def csv_by_column(path, event):
    with (ROOT / path).open() as f:
        return {
            int(r["column"]): r for r in csv.DictReader(f) if r["point"] == event and r["channel"] == "gg"
        }


def parts(z):
    return [z.real, z.imag]


def result(e, transported, anchor, keys):
    ev = e["event"]
    name = "authors" if ev == "authors" else "archived"
    require(ev == name, "unexpected box event")
    sol = transported["channels"]["gg"]["solution"]
    require(
        sol["event"] == "archived"
        and sol["source_fit"]["original_sha256"] == anchor["original_sha256"]
        and transported["boundary"]["files_sha256"] == anchor["original_sha256"],
        "common published eight-regulator boundary",
    )
    require(
        sol["source_point"] == {"h": anchor["h"], "coordinates": anchor["coordinates"]}, "source chart"
    )
    target = sol["point"] if ev == "archived" else sol["source_point"]
    mt = e["top_mass_GeV"]
    p1, p2, pt, pa, _ = e["momenta_GeV"]
    physical = [
        (e["higgs_mass_GeV"] / mt) ** 2,
        2 * dot(p1, p2) / mt**2,
        *(1 - 2 * dot(beam, top) / mt**2 for beam in (p1, p2) for top in (pt, pa)),
    ]
    rational = tuple(map(Fraction, [target["h"], *target["coordinates"]]))
    chart_difference = max(
        abs(x - float(y)) / max(1, abs(x)) for x, y in zip(physical, rational, strict=True)
    )
    require(chart_difference < 7e-14, "box packet physical dimensionless chart")
    require("Feynman +i0" in sol["normalization"] and "Feynman +i0" in anchor["scheme"], "scalar sheet")
    require(
        sol["values_field_order"]
        == ["real", "imaginary", "total_absolute_error", "transport_absolute_error"],
        "transport value layout",
    )
    require(abs(float(Fraction(anchor["mt_squared_GeV2"])) - 175**2) < 2e-7, "published top mass")

    lower = csv_by_column("benchmarks/oracle/ordered_scalar_bank.csv", ev)
    lower_err = csv_by_column("benchmarks/oracle/ordered_scalar_errors.csv", ev)
    elementary = csv_by_column("benchmarks/oracle/ordered_elementary_positive.csv", ev)
    higher = csv_by_column("benchmarks/closed-higgs-positive-masters.csv", ev)
    g = e["gg"]
    weight_rows = g["sewing_inputs"]["box_spin_sum_master_weights"]
    require([r["column"] for r in weight_rows] == list(COLUMNS), "six-box native scalar support")
    pol = sc(g["checks"]["assembly"]["polarizations"]["K2"], -1, 1)
    z = z_h(mt, e["mu_squared_GeV2"])
    bare_coefficients = {p: 0j for p in (0, 1)}
    alternative = bare_coefficients.copy()
    direct_differences = bare_coefficients.copy()
    positive = []
    box_delta = 0j
    scalar_allowance = {p: 0.0 for p in (0, 1)}
    lx = 0.5772156649015329 + math.log(e["mu_squared_GeV2"] / mt**2)
    scale = [-1 / (16 * math.pi**2 * mt) * lx**i / math.factorial(i) for i in range(4)]
    for row in weight_rows:
        col = row["column"]
        w = [c(r) for r in row["raw_weight_eps0_to_eps3"]]
        require(len(w) == 4, "six-box reduction powers")
        key = keys[col]
        digest = hashlib.sha256(
            json.dumps(key, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        upper = elementary[col] if col in COLUMNS[:6] else higher[col]
        require(
            anchor["master_rows"][col]["key"] == key == sol["masters"][col]
            and lower[col]["key_sha256"] == lower_err[col]["key_sha256"] == upper["key_sha256"] == digest,
            "master identity including ordering and all corner masses",
        )
        require(key["masses"] == ["top"] * len(key["masses"]), "six-box internal masses")
        normalized = [sum(w[j] * scale[i - j] for j in range(i + 1)) for i in range(4)]
        for p, tag in zip(POWERS, TAGS, strict=True):
            main = upper if p == 1 else lower[col]
            central = complex(float(main[f"raw_{tag}_re"]), float(main[f"raw_{tag}_im"]))
            ec = float((upper if p == 1 else lower_err[col])["err_" + tag])
            if ev == "archived":
                re, im, err, _ = sol["values"][p - sol["first_power"]][col]
            else:
                cell = next(c for c in anchor["master_rows"][col]["coefficients"] if c["power"] == p)
                re, im, err = (cell[k] for k in ("re", "im", "absolute_error"))
            ref = complex(float(re), float(im))
            err = float(err)
            diff = ref - central
            if p == 1 and col in higher:
                require(abs(diff) <= ec + err, f"{ev} independently measured raw eps1 column {col}")
                positive.append(
                    {
                        "column": col,
                        "raw_contour": parts(central),
                        "raw_reference": parts(ref),
                        "reference_minus_contour": parts(diff),
                        "contour_error": ec,
                        "reference_error": err,
                    }
                )
                if col in BOXES:
                    box_delta += pol[-1] * normalized[0] * diff
            for n in (0, 1):
                if p > n:
                    continue
                t = normalized[n - p]
                bare_coefficients[n] += t * central
                alternative[n] += t * ref
                direct_differences[n] += t * diff
                scalar_allowance[n] += abs(t) * (ec + err)
    parent = next(p for p in g["sewing_inputs"]["parents"] if p["class"] == "Box")
    measured = {}
    for n, helicities in enumerate(parent["ordered_eps0_eps1"]):
        measured[n] = sum(
            2 * inner([c(x) for x in b["born_ordered"]] + [0j], [c(x) for x in a])
            for b, a in zip(g["helicities"], helicities, strict=True)
        )
        near(bare_coefficients[n], measured[n], f"{ev} native six-box reduction eps{n}", 4e-10, 2e-18)
        require(
            abs(direct_differences[n]) <= scalar_allowance[n] + 3e-22,
            f"{ev} independent complete box master replacement eps{n}",
        )
    expect = next(p for p in g["checks"]["assembly"]["classes"] if p["class"] == "Box")
    finite = sc(expect["interference_2M0M2"], -2, 0)[0]
    dressing = lambda m: pol[0] * m[0] + pol[-1] * m[1]
    near(dressing(bare_coefficients), finite, "bare six-box finite", 4e-10, 2e-18)
    uv_positive = (pol[-1] + z[-1]) * direct_differences[1]
    near(pol[-1] + z[-1], 0, "no positive-order UV box response", rtol=0, atol=8e-17)
    return {
        "physical_chart_max_scaled_difference": chart_difference,
        "raw_eps1_massive_triangles_and_boxes": positive,
        "spin_summed_native_parent_eps0_eps1": [parts(measured[k]) for k in (0, 1)],
        "spin_summed_reference_parent_eps0_eps1_shared_reduction": [
            parts(alternative[k]) for k in (0, 1)
        ],
        "signed_reference_minus_native_parent_from_scalar_deltas": [
            parts(direct_differences[k]) for k in (0, 1)
        ],
        "sum_abs_propagated_two_scalar_source_errors_parent_eps0_eps1": list(scalar_allowance.values()),
        "bare_six_box_finite_native": parts(finite),
        "bare_six_box_finite_reference_shared_reduction": parts(dressing(alternative)),
        "bare_finite_change_three_raw_box_eps1_cells": parts(box_delta),
        "bare_finite_change_all_14_scalar_columns_all_orders": parts(dressing(direct_differences)),
        "bare_finite_sum_abs_two_scalar_source_errors": abs(pol[0]) * scalar_allowance[0]
        + abs(pol[-1]) * scalar_allowance[1],
        "uv_finite_change_from_all_positive_order_cells": parts(uv_positive),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", type=Path, default=FIX)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    stored = ROOT / "one_loop_squared/fixtures"
    tr = load(stored / "squared_transport_500gev.json.gz")
    anchor = load(stored / "squared_masters_gg_1tev.json.gz")
    events = load(args.check)["events"]
    require([e["event"] for e in events] == ["archived", "authors"], "both six-box events")
    keys = load(ROOT / "benchmarks/master-bank-keys.json")["gg"]
    report = {e["event"]: result(e, tr, anchor, keys) for e in events}
    if args.report:
        args.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    for ev, v in report.items():
        mx = max(
            abs(complex(*r["reference_minus_contour"]))
            for r in v["raw_eps1_massive_triangles_and_boxes"]
            if r["column"] in BOXES
        )
        print(
            f"{ev}: 14 six-box scalar columns, max raw box epsilon^1 difference {mx:.3e}, "
            f"bare finite change from all scalar inputs {complex(*v['bare_finite_change_all_14_scalar_columns_all_orders']):+.5e} GeV^-2"
        )


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, TypeError, AssertionError) as exc:
        sys.exit(f"six-box scalar check failed: {exc}")
