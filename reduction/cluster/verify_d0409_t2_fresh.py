"""Differentiate and reduce the four D0409 edge-9 sources at a held-out field point."""

import argparse
import json
from pathlib import Path

from replay_d0409_deep import check_fit, read, verify


def check(graph, directory):
    prime, epsilon = 1_300_000_003, "11/37"
    plan = read(directory / "new-plan.json")
    if prime == plan["prime"] or any(
        prime == read(directory / f"pinned-check{i}.json")["prime"] for i in (0, 1)
    ):
        raise ValueError("the field already occurs in the ordinary plan or a dot-exchange check")
    inputs = {
        "pinned": "pinned/physical-edge11.json",
        "affine": "affine/physical-edge11.json",
        "difference": "difference/physical-edge11.json",
        "mu": "pinned/mu-edge11.json",
    }
    weights = {}
    counts = {}
    names = None
    for label, filename in inputs.items():
        result = verify(
            graph, read(directory / filename), plan, prime, epsilon, reverse=True
        )
        check_fit(result, read(directory / f"new-{label}-fit.json"), require_unused_prime=True)
        if names is None:
            names = result["names"]
        if (
            result["names"] != names
            or result["verified_exact_regulator_coefficients"] != 38
        ):
            raise ValueError(f"{label} has an unexpected set of master coefficients")
        weights[label] = result["weights_real_imaginary"]
        counts[label] = result["source_targets"]

    for pinned, change, affine in zip(
        weights["pinned"], weights["difference"], weights["affine"], strict=True
    ):
        if (pinned + change) % prime != affine:
            raise ValueError(
                "the affine source differs from the sum at the fresh field point"
            )
    return {
        "prime": prime,
        "epsilon": epsilon,
        "reverse_source_order": True,
        "prime_absent_from_all_four_fits_and_their_controls": True,
        "source_target_counts": counts,
        "raw_masters": names,
        "weights_real_imaginary": weights,
        "verified_exact_regulator_coefficients": sum(map(len, weights.values())),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("regenerated_directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(read(args.graph), args.regenerated_directory), indent=2))
