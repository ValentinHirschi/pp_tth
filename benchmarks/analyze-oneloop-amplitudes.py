#!/usr/bin/env python3
"""Export signed real and imaginary residuals from full_oneloop JSON Lines."""

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path


COLUMNS = (
    "point", "channel", "helicity", "scheme", "epsilon", "part", "reference", "computed",
    "difference", "absolute_error", "relative_error", "reference_resolution", "resolved",
    "born", "absolute_over_born", "classification", "spin_sum_fraction",
    "reference_sum_closure", "computed_sum_closure", "uv_cancellation_fraction",
)


def analyse_event(event):
    rows = []
    helicities = event["madloop"]["helicities"]
    if len(helicities) != 17 or len({h["helicity"] for h in helicities}) != 17:
        raise ValueError(f"Incomplete helicity list at {event['point']}/{event['channel']}")
    for h in helicities:
        label = h["helicity"]
        selection_zero = event["channel"] == "qqbar" and label != "sum" and label[0] == label[1]
        born_scale = max(h["computed_born"], 1e-12 * event["born_sum"])
        for term in h["residuals"]:
            ref = term["reference"]
            scale = max(h["reference_born"], 1e-12 * event["born_sum"], math.hypot(*ref))
            resolution = 64 * sys.float_info.epsilon * scale
            for i, part in enumerate(("real", "imag")):
                observed = term["computed"][i]
                expected = ref[i]
                delta = observed - expected
                if delta != term["difference"][i] or not math.isfinite(delta):
                    raise ValueError("Stored component residual differs from the recorded coefficients")
                if selection_zero:
                    kind = "massless-quark selection zero"
                elif part == "imag" and term["epsilon"] == -2:
                    kind = "universal double-pole imaginary zero"
                else:
                    kind = "ordinary"
                rows.append({
                    "point": event["point"], "channel": event["channel"], "helicity": label,
                    "scheme": term["scheme"], "epsilon": term["epsilon"], "part": part,
                    "reference": expected, "computed": observed, "difference": delta,
                    "absolute_error": abs(delta),
                    "relative_error": abs(delta / expected) if expected != 0 else None,
                    "reference_resolution": resolution, "resolved": abs(expected) > resolution,
                    "born": h["computed_born"], "absolute_over_born": abs(delta) / born_scale,
                    "classification": kind,
                })
    by_component = {(r["helicity"], r["scheme"], r["epsilon"], r["part"]): r for r in rows}
    for r in (x for x in rows if x["scheme"] == "ren"):
        bare = by_component[r["helicity"], "bare", r["epsilon"], r["part"]]["reference"]
        counterterm = r["reference"] - bare
        scale = abs(bare) + abs(counterterm)
        r["uv_cancellation_fraction"] = abs(r["reference"]) / scale if scale else None
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["scheme"], row["epsilon"], row["part"]].append(row)
    for group in grouped.values():
        sum_row, = (r for r in group if r["helicity"] == "sum")
        separate = [r for r in group if r["helicity"] != "sum"]
        ref_sum = math.fsum(r["reference"] for r in separate)
        absolute_sum = math.fsum(abs(r["reference"]) for r in separate)
        sum_row["spin_sum_fraction"] = abs(ref_sum) / absolute_sum if absolute_sum else None
        sum_row["reference_sum_closure"] = sum_row["reference"] - ref_sum
        sum_row["computed_sum_closure"] = sum_row["computed"] - math.fsum(r["computed"] for r in separate)
    return rows


def label(row):
    return f"{row['point']}/{row['channel']}/{row['helicity']}/{row['scheme']}/ε^{row['epsilon']}/{row['part']}"


def summary(events, rows):
    compare_floor = "The component resolution is $64\\,\\epsilon_{\\rm mach}\\max(B_h,10^{-12}B_{\\rm sum},|V_{\\rm ref}|)$, using the binary64 machine epsilon and the modulus of the complex reference at the same order. Relative error means $|x-x_{\\rm ref}|/|x_{\\rm ref}|$ for a single real or imaginary component. The CSV includes that quotient at every nonzero reference and leaves it undefined at an exactly zero reference. The table reports the maximum relative error above the resolution and the maximum absolute error below it. The pass criterion continues to use the complex error divided by the Born square."
    out = ["## Real and imaginary components", "", compare_floor, "", "| Scheme | Power | Part | Resolved | Max. relative error | Max. absolute, GeV$^{-2}$ | Below floor | Max. absolute below floor, GeV$^{-2}$ |", "|---|---:|---|---:|---:|---:|---:|---:|"]
    for scheme in ("bare", "ren"):
        for order in sorted({r["epsilon"] for r in rows}):
            for part in ("real", "imag"):
                group = [r for r in rows if (r["scheme"], r["epsilon"], r["part"]) == (scheme, order, part)]
                resolved = [r for r in group if r["resolved"]]
                unresolved = [r for r in group if not r["resolved"]]
                rel = f"{max(r['relative_error'] for r in resolved):.3g}" if resolved else "—"
                abs_err = f"{max(r['absolute_error'] for r in unresolved):.3g}" if unresolved else "—"
                out.append(f"| {scheme} | {order} | {part} | {len(resolved)} | {rel} | {max(r['absolute_error'] for r in group):.3g} | {len(unresolved)} | {abs_err} |")
    resolved = [r for r in rows if r["resolved"]]
    if resolved:
        worst = max(resolved, key=lambda r: r["relative_error"])
        out += ["", f"The largest resolved relative error is {worst['relative_error']:.5g} at `{label(worst)}`. Its signed reference, native coefficient and absolute error are {worst['reference']:.12g}, {worst['computed']:.12g} and {worst['absolute_error']:.5g} GeV$^{{-2}}$. The ratio of the absolute reference to the same Born square is {abs(worst['reference']) / max(worst['born'], sys.float_info.min):.5g}."]
        if worst["classification"] == "universal double-pole imaginary zero":
            out[-1] += " This is the imaginary part of the universal double pole, whose analytic interference is zero."
    ordinary = [r for r in resolved if r["classification"] == "ordinary"]
    if ordinary:
        for part in ("real", "imag"):
            choices = [r for r in ordinary if r["part"] == part]
            if choices:
                w = max(choices, key=lambda r: r["relative_error"])
                out += ["", f"For physically nonzero {'real' if part == 'real' else 'imaginary'} components above the floor, the largest relative error is {w['relative_error']:.5g} at `{label(w)}`. The signed reference is {w['reference']:.12g} and the absolute difference is {w['absolute_error']:.5g} GeV$^{{-2}}$."]
    for kind, interpretation in (("massless-quark selection zero", "Equal incoming quark helicities have a vanishing massless vector-current Born amplitude."), ("universal double-pole imaginary zero", "The universal double pole is a real multiple of the Born amplitude, so its imaginary interference vanishes.")):
        zeros = [r for r in rows if r["classification"] == kind]
        if zeros:
            out += ["", f"{interpretation} The {len(zeros)} corresponding components have maximum absolute native value {max(abs(r['computed']) for r in zeros):.3g}, absolute MadLoop value {max(abs(r['reference']) for r in zeros):.3g} and absolute difference {max(r['absolute_error'] for r in zeros):.3g} GeV$^{{-2}}$."]
    sums = [r for r in rows if r["helicity"] == "sum"]
    regular_sums = [r for r in sums if r["classification"] == "ordinary" and r["spin_sum_fraction"] is not None]
    if regular_sums:
        small = min(regular_sums, key=lambda r: r["spin_sum_fraction"])
        out += ["", f"The strongest ordinary cancellation in a spin sum occurs at `{label(small)}`. The magnitude of its signed helicity sum is {small['spin_sum_fraction']:.5g} times the sum of the absolute helicity components. The maximum absolute closure error between a printed sum and the sum of its 16 signed helicities is {max(abs(r['reference_sum_closure']) for r in sums):.3g} GeV$^{{-2}}$ for MadLoop and {max(abs(r['computed_sum_closure']) for r in sums):.3g} GeV$^{{-2}}$ for the native calculation."]
    uv = [r for r in rows if r["classification"] == "ordinary" and r.get("uv_cancellation_fraction") is not None and r["resolved"]]
    if uv:
        w = min(uv, key=lambda r: r["uv_cancellation_fraction"])
        out += ["", f"The strongest cancellation between a resolved bare component and its UV counterterm occurs at `{label(w)}`. Its renormalized magnitude is {w['uv_cancellation_fraction']:.5g} times the sum of the absolute bare and counterterm components. Its absolute error is {w['absolute_error']:.5g} GeV$^{{-2}}$."]
    out += ["", "The following signed spin sums give the native finite coefficient and its native-minus-MadLoop difference in GeV$^{-2}$. Each pair lists the real component followed by the imaginary component. The component CSV includes the independent references and the signed sums at both pole orders.", "", "| Event | Channel | Bare finite | Bare difference | Ren. finite | Ren. difference |", "|---|---|---:|---:|---:|---:|"]
    for event in events:
        finite = {(r["scheme"], r["part"]): r for r in sums if r["point"] == event["point"] and r["channel"] == event["channel"] and r["epsilon"] == 0}
        if not finite:
            continue
        def pair(scheme, field, digits):
            return ", ".join(f"{finite[(scheme, part)][field]:+.{digits}e}" for part in ("real", "imag"))
        out.append(f"| {event['point']} | {event['channel']} | {pair('bare', 'computed', 6)} | {pair('bare', 'difference', 2)} | {pair('ren', 'computed', 6)} | {pair('ren', 'difference', 2)} |")
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("events", type=Path, help="JSON Lines written by the full_oneloop example")
    parser.add_argument("--route", choices=("real", "complex"), help="read this route from a full_published_transport JSON report")
    parser.add_argument("--components", required=True, type=Path, help="output component CSV")
    parser.add_argument("--summary", type=Path, help="optional human-readable Markdown summary")
    args = parser.parse_args()
    with args.events.open() as f:
        if args.route is None:
            events = [json.loads(line) for line in f if line.startswith("{")]
        else:
            report = json.load(f)
            events = [{"point": target["point"], "channel": ch["channel"],
                       "status": "compared", "born_sum": ch["born"],
                       "madloop": {"helicities": ch[f"{args.route}_signed_helicities"]}}
                      for target in report["events"] for ch in target["channels"]]
    if not events or len({(e['point'], e['channel']) for e in events}) != len(events):
        raise ValueError("Missing events or duplicate event/channel in full_oneloop output")
    if any(e["status"] not in ("compared", "mismatch") for e in events):
        raise ValueError("Input includes an event without a complete comparison")
    events.sort(key=lambda e: (e['point'], e['channel']))
    rows = [row for event in events for row in analyse_event(event)]
    with args.components.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if args.summary:
        args.summary.write_text(summary(events, rows))
    print(f"{len(events)} channel-events, {len(rows)} signed components, {sum(r['helicity'] == 'sum' for r in rows)} signed sum components")


if __name__ == "__main__":
    main()
