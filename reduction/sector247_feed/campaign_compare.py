"""Compare regenerated historical JSON while retaining all scientific checks."""

import json
import sys
from pathlib import Path

# Production records named seconds contain only clock measurements.
TIMING = {"seconds", "replay_two_points_seconds", "engine_seconds"}
DEGREE_TIMING = {"engine_grouped", "engine_individual", "weight_eval"}
ENGINE_TIMING = {
    "wall_seconds",
    "forward_seconds_per_point",
    "reduce_seconds_per_point",
}


def stable(x):
    if isinstance(x, dict):
        result = {k: stable(v) for k, v in x.items() if k not in TIMING}
        if "engine_receipt" in x:
            receipt = json.loads(x["engine_receipt"])
            result["engine_receipt"] = {
                k: v for k, v in receipt.items() if k not in ENGINE_TIMING
            }
        return result
    if isinstance(x, list):
        return [stable(v) for v in x]
    return x


def native(result):
    for name, entry in result["A_native_replay"].items():
        tail = entry.pop("tail")
        direction = str(entry["reversed_equations"]).lower()
        if (
            not entry["passed"]
            or f'"reverse_source_order":{direction}' not in tail
            or '"matched_full_Rust_probe":true' not in tail
            or '"verified_exact_regulator_coefficients":34' not in tail
        ):
            raise ValueError(f"Incomplete independent native replay at {name}")
    error = result["C_mutations"]["one_e11_source_sign_flipped"]
    message = error["message"].splitlines()[-1]
    if (
        not error["detected"]
        or message
        != "ValueError: independent comparison failed for weights_real_imaginary"
    ):
        raise ValueError(
            "The native sign mutation did not fail its independent comparison"
        )
    error["message"] = message


def compare(ref, output):
    a, b = (json.loads(p.read_bytes()) for p in (ref, output))
    if ref.name == "degree247.json":
        a, b = (
            {k: v for k, v in row.items() if k not in DEGREE_TIMING} for row in (a, b)
        )
    if ref.name == "native-checks.json":
        native(a)
        native(b)
    if stable(a) != stable(b):
        raise ValueError(f"Regenerated result differs from {ref.name}")


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
