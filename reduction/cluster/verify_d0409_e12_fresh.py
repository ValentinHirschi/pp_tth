"""Recompute the two D0409 edge-12 daughter projections in a held-out prime field."""

import argparse
import json
from pathlib import Path

from replay_d0409_deep import check_fit, read, require_held_out_prime, verify


def check(fixtures, exchanged_dot):
    prime, epsilon = 1_300_000_003, "11/37"
    graph = read(fixtures / "two-loop-gg-d0409-source.json")
    s95 = read(fixtures / "two-loop-gg-d0409-complete-95-ordinary.json.gz")
    s215 = read(fixtures / "two-loop-gg-d0409-complete-215-ordinary.json.gz")
    s215_difference = read(fixtures / "two-loop-gg-d0409-complete-215-affine-ordinary.json.gz")
    require_held_out_prime(prime, s95["difference_fit"])
    require_held_out_prime(prime, s215_difference["fit"])
    earlier_fields = {s95["plan"]["prime"], s215["plan"]["prime"], s215_difference["plan"]["prime"]}
    earlier_fields.update(row["pinned_dot9"]["prime"] for row in s95["controls"])
    earlier_fields.update(s215[key]["prime"] for key in ("original_field", "reversed_field"))
    if prime in earlier_fields:
        raise ValueError("the field already occurs in an ordinary plan or a dot-exchange check")

    daughters = {}
    inputs = (
        ("95", s95, exchanged_dot, 34),
        ("215", s215, fixtures / "two-loop-gg-d0409-below215-exact.json.gz", 32),
    )
    for sector, archive, source, expected_count in inputs:
        result = verify(graph, read(source), archive["plan"], prime, epsilon, reverse=True)
        check_fit(result, archive["fit"], require_unused_prime=True)
        if result["verified_exact_regulator_coefficients"] != expected_count:
            raise ValueError(f"daughter {sector} has an unexpected number of coefficients")
        daughters[sector] = {
            key: result[key] for key in ("source_targets", "names", "weights_real_imaginary")
        }
    return {
        "prime": prime,
        "epsilon": epsilon,
        "reverse_source_order": True,
        "prime_absent_from_both_daughters_pinned_and_difference_fits_and_controls": True,
        "verified_pinned_coefficients": sum(len(row["weights_real_imaginary"]) for row in daughters.values()),
        "daughters": daughters,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("exchanged_dot", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.fixtures, args.exchanged_dot), indent=2))
