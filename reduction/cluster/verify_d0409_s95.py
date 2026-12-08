"""Compare the restored ordinary two-loop family with the independent massless Feynman-parameter integrals."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess

from replay_d0409_lower import polynomial
from replay_d0409_sector215 import read, residue


def native(n):
    c, a, b, f, g = n
    return (a, b, f, g, 1 + max(c, 0), 0, 1, min(c, 0), 0, 0, 0)


def bubble_ratio(c, ep):
    r = Fraction(1)
    for j in range(c):
        r *= (2 * ep + j - 1) / (j + 1)
    return r


def verify(plan, ordinary_source, gamma, executable, output):
    source = read(ordinary_source)
    gamma = read(gamma)
    if source["event"] != gamma["event"] or source["dotted_native_edge"] != 9:
        raise ValueError(
            "the massless subfamily control needs the native e9-dot embedding at the matched event"
        )
    controls = [r for r in gamma["outer_terms"] if r["branch"] == "D8-e12-95"]
    if len(controls) != 21 or sum(row["scaleless"] for row in controls) != 8:
        raise ValueError(
            "the analytic source must contain thirteen nonzero and eight scaleless integrals"
        )
    normal = next(row for row in controls if row["powers"] == [0, 0, 0, 1, 1])
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    zero = {"numerator": [], "denominator": ["1"]}
    source = {
        "event": source["event"],
        "terms": [
            {"powers": t["powers"], "coefficient": [zero, zero]}
            for t in source["terms"]
        ],
    }
    index = {tuple(t["powers"]): t for t in source["terms"]}
    observations = []
    for prime, eps in [(1210039931, "13/41"), (1201000061, "17/53")]:

        def analytic(row):
            e = residue(eps, prime)
            num = polynomial(row["rational_numerator"], e, prime)
            den = polynomial(row["rational_denominator"], e, prime)
            return num * pow(den, -1, prime) % prime

        unit = analytic(normal)
        for start in range(0, len(controls), 2):
            pair = controls[start : start + 2]
            for lane, row in enumerate(pair):
                c = row["powers"][0]
                weight = 1 / bubble_ratio(max(0, c), Fraction(eps))
                index[native(row["powers"])]["coefficient"][lane] = {
                    "numerator": [str(weight)],
                    "denominator": ["1"],
                }
            filename = output / "individual-input.json"
            filename.write_text(json.dumps(source, separators=(",", ":")) + "\n")
            result = output / "individual-field.json"
            subprocess.run(
                [
                    executable,
                    "at",
                    str(filename),
                    str(plan),
                    str(prime),
                    eps,
                    str(result),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            field = read(result)
            for lane, row in enumerate(pair):
                expected = analytic(row) * pow(unit, -1, prime) % prime
                weights = field["weights_real_imaginary"][lane::2]
                named = dict(zip(field["names"], weights))
                if any(
                    value != (expected if name == "S89_unit" else 0)
                    for name, value in named.items()
                ):
                    raise ValueError(
                        f"massless normalization failure at {row['powers']}, p={prime}"
                    )
                observations.append(
                    {
                        "fractional_word": row["powers"],
                        "native_e9_form": native(row["powers"]),
                        "prime": prime,
                        "epsilon": eps,
                        "predicted_S89_unit_weight": expected,
                        "ordinary_S89_unit_weight": named["S89_unit"],
                        "all_17_raw_directions_match": True,
                    }
                )
                index[native(row["powers"])]["coefficient"][lane] = zero
    return {
        "schema": "pp-tth.d0409.s95.massless-integral-controls.v1",
        "event": source["event"],
        "fractional_integrals": len(controls),
        "nonzero_massless_gamma_integrals": 13,
        "null_bubble_scaleless_integrals": 8,
        "compared_field_coefficients": 17 * len(observations),
        "controls": observations,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("plan")
    p.add_argument("ordinary_source")
    p.add_argument("massless_fixture")
    p.add_argument("native_binary")
    p.add_argument("output_directory")
    a = p.parse_args()
    print(
        json.dumps(
            verify(
                a.plan,
                a.ordinary_source,
                a.massless_fixture,
                a.native_binary,
                a.output_directory,
            ),
            separators=(",", ":"),
        )
    )
