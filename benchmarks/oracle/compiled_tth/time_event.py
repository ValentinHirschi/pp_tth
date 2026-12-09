"""Time an entire physical event and the map from its 211 official functions to 745 coefficients."""

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from born import born
from comparison import gz, mp, native_differences, points, projected, transport
from regenerate import evaluate


def measure(executable, event, precision, workers):
    start = time.perf_counter()
    geometry = points()
    chart = geometry[event]
    converted = time.perf_counter()
    rules = gz(HERE / "public-basis.json.gz")
    loaded = time.perf_counter()
    record = evaluate(
        executable,
        event,
        precision,
        workers,
        1,
        False,
        geometry=geometry,
        validation_seconds=converted - start,
    )
    evaluated = time.perf_counter()
    masters = projected(record, rules, chart["scale"])
    mapped = time.perf_counter()
    signed = (
        born(chart["native"], masters, record, chart["scale"])
        if event == "archived"
        else {}
    )
    contracted = time.perf_counter()
    native = (
        transport(geometry).get(event, {}) if event in ("archived", "paper1") else {}
    )
    native_max = {}
    if native:
        for bound, idx in [("s4", 0), ("s0", 1)]:
            pairs = native_differences(masters, native, idx).values()
            native_max[bound] = mp.nstr(
                max(abs(z - target) / max(1, abs(target)) for z, target in pairs), 9
            )
    end = time.perf_counter()
    return {
        "point": event,
        "precision": precision,
        "workers": workers,
        "function_count": len(record["functions"]),
        "signed_root_count": len(record["roots"]),
        "canonical_coefficients": sum(map(len, masters.values())),
        "signed_raw_finite_GeV_minus2": {
            flavour: entries["total"]["raw_eps_minus4_to_zero"][-1]
            for flavour, entries in signed.items()
        },
        "native_compared_per_boundary": 5 * len(native),
        "native_max_scaled_difference": native_max,
        "wall_seconds": {
            "event_registry_exact_conversion_and_physical_validation": converted
            - start,
            "published_formula_packet_load": loaded - converted,
            "single_compiled_process_with_io_and_result_parsing": evaluated - loaded,
            "library_full_vector_inside_compiled_process": record["timings_seconds"][
                "full_0"
            ],
            "function_to_master_substitution_and_scale": mapped - evaluated,
            "fixed_Born_weights_read_and_projection": contracted - mapped
            if signed
            else None,
            "event_to_all_masters": mapped - start,
            "event_to_signed_subtotal": contracted - start if signed else None,
            "all_native_input_loading_and_fixed_point_comparison": end - contracted,
            "event_through_last_check": end - start,
        },
        "child_seconds": record["timings_seconds"],
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("executable", type=Path)
    ap.add_argument("event", choices=["s4", "archived", "paper1", "fresh"])
    ap.add_argument("--precision", choices=["dp", "dd", "qd"], default="dp")
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()
    print(
        json.dumps(
            measure(args.executable, args.event, args.precision, args.workers),
            sort_keys=True,
            indent=2,
        )
    )
