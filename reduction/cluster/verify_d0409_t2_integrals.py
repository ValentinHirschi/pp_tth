"""Reconcile the selected e9 massless gamma integrals and massive on-shell beta integral with ordinary T2 rows."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess

from replay_d0409_lower import polynomial
from replay_d0409_sector215 import read, residue
from verify_d0409_s95 import bubble_ratio


def verify(ordinary, plan, massless, massive, executable, work):
    src = read(ordinary)
    massless = read(massless)
    massive = read(massive)
    if (
        src["event"] != massless["event"]
        or src["event"] != massive["event"]["coordinates"]
        or src["name"] != "physical-edge10"
    ):
        raise ValueError(
            "e9 ordinary source and gamma or beta benchmarks use different physical inputs"
        )
    expected = []
    for r in massless["outer_terms"]:
        if r["branch"] == "D5-e9":
            expected.append(
                (
                    r["powers"],
                    "S50_unit",
                    r["rational_numerator"],
                    r["rational_denominator"],
                )
            )
    m = massive["signed_master_ratio"]
    expected.append(
        (massive["outer_word"], "S56_unit", m["numerator"], m["denominator"])
    )
    if len(expected) != 7:
        raise ValueError(
            "expected five nonzero massless tensors, one null integral and the massive on-shell word"
        )
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    zero = {"numerator": [], "denominator": ["1"]}
    for t in src["terms"]:
        t["coefficient"] = [zero, zero]
    rows = {tuple(t["powers"]): t for t in src["terms"]}
    counts = []
    for p, ep in [(1210039931, "13/41"), (1201000061, "17/53")]:
        e = residue(ep, p)
        h = (1 - 3 * e) * (2 - 3 * e) * (1 - 2 * e) % p
        s = residue(src["event"][1], p)
        scalar = {
            "S50_unit": -2 * h * e * pow(s, -1, p) % p,
            "S56_unit": h * e**2 * pow((1 - 4 * e) % p, -1, p) % p,
        }
        for k, (word, key, n, d) in enumerate(expected):
            c, a, b, f, g = word
            indices = (a, b, f, min(0, c), 0, 1 + max(0, c), 1, g, 0, 0, 0)
            w = 1 / bubble_ratio(max(c, 0), Fraction(ep))
            rows[indices]["coefficient"] = [
                {"numerator": [str(w)], "denominator": ["1"]},
                zero,
            ]
            rowfile = work / "individual.json"
            rowfile.write_text(json.dumps(src, separators=(",", ":")) + "\n")
            path = work / "result.json"
            subprocess.run(
                [executable, "at", str(rowfile), str(plan), str(p), ep, str(path)],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            z = read(path)
            target = (
                polynomial(n, e, p) * pow(polynomial(d, e, p), -1, p) * scalar[key] % p
            )
            if (
                len(z["names"]) != 19
                or any(
                    a != (target if label == key else 0)
                    for label, a in zip(z["names"], z["weights_real_imaginary"][0::2])
                )
                or any(z["weights_real_imaginary"][1::2])
            ):
                raise ValueError(
                    f"independent scalar formula disagrees for e9 word {word} at {p} and epsilon={ep}"
                )
            counts.append(
                {
                    "fractional_word": word,
                    "native_word": indices,
                    "raw_master": key,
                    "prime": p,
                    "epsilon": ep,
                    "predicted_and_measured_residue": target,
                }
            )
            rows[indices]["coefficient"] = [zero, zero]
    return {
        "event": src["event"],
        "integral_regulator_assignments": len(counts),
        "verified_nontrivial_raw_lane_slots": 19 * len(counts),
        "controls": counts,
        "normalization": "The massless benchmark has common gamma factor -2*T1[4]=-2*T2[1]; its native undotted sunset is S50. For the massive case use K=k+pt,L=l+p1. The three active quadratic forms K^2-1,L^2,(K+L-pt)^2 coincide with T1[1]=T2[4] in the paper normalizations.",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for a in ("ordinary", "plan", "massless", "massive", "executable", "work"):
        p.add_argument(a)
    a = p.parse_args()
    print(
        json.dumps(
            verify(a.ordinary, a.plan, a.massless, a.massive, a.executable, a.work),
            indent=2,
        )
    )
