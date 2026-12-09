"""Assemble the release records from a completed run (release-time tool; not needed to use the maps).

Inputs in WORK: validate3.json, physical3.json, bench3.json (benchmark3.py) and crt-audit.json.
Writes data/evidence/{validate3,physical3,bench3}.json, data/physical3-reference.json,
data/costs3.json, data/review3.json (from --review) and finally data/release-manifest.sha256.

usage: python -B make_release.py WORK --review rank3-independent.json
"""

import argparse
import hashlib
import json
import shutil
from pathlib import Path

from shared3 import DATA, HERE, MASKS, PRODUCER, read_json, write_json

UNMEASURED = "not measured"


def memtime(name):
    d = read_json(PRODUCER / "out/dense" / name)
    return {
        "wall_seconds": d["wall_seconds"],
        "cpu_seconds": d["cpu_user_seconds"] + d["cpu_sys_seconds"],
        "peak_rss_largest_child_MB": d["peak_rss_largest_child_MB"],
    }


def costs(work):
    val, phys, bench = (read_json(work / f) for f in ("validate3.json", "physical3.json", "bench3.json"))
    crt = read_json(DATA / "crt-audit.json")
    A, B = "w0_1_2_1_2_0_m1_1_0_0_m2", "w0_1_1_1_3_0_m2_1_0_m1_0"
    return {
        "schema": "ttH-rank3-costs-v1",
        "machine": "shared Linux login node, 384 logical CPUs, load averages roughly 150-700 during all runs",
        "matched_single_word_dense_vs_sparse_158_prime_2147482951_8_workers": {
            "B": {
                "dense_original_variables": {"probe_points": 1747200, **memtime(f"memtime-{B}-2147482951.json")},
                "sparse_adapted_lower_set": {"probe_points": 124362, "holdout_points": 40,
                                             **memtime(f"memtime-sparse-{B}-2147482951.json")},
                "identical_expanded_coefficients": 310294,
            },
            "A": {
                "dense_original_variables": {"probe_points": 26880, **memtime(f"memtime-{A}-2147482951.json")},
                "sparse_adapted_lower_set": {"probe_points": 2432, "holdout_points": 40,
                                             **memtime(f"memtime-sparse-{A}-2147482951.json")},
                "identical_expanded_coefficients": 6446,
            },
            "source": "producer/out/dense/memtime-*.json, crosscheck-*.json",
        },
        "block_reconstruction_producer": {
            "158": {"union_probe_points_per_prime": 429136, "block_dense_points_per_prime_not_run": 3628800,
                    "block_dense_value_array_GB_not_run": 39.57, "primes": 4,
                    "cpu_seconds_per_prime": [2159, 3452], "peak_rss_GB": 1.8,
                    "probe_wall_seconds_per_prime_total": [202, 221], "lift_all_words_seconds": 225,
                    "two_holdout_primes_seconds": [87, 143]},
            "94": {"union_probe_points_per_prime": 878550, "block_dense_points_per_prime_not_run": 7418880,
                   "block_dense_value_array_GB_not_run": 91.22, "primes": 6,
                   "cpu_seconds_per_prime": [4593, 7565], "peak_rss_GB": [2.4, 4.05],
                   "probe_wall_seconds_per_prime_total": [460, 925], "lift_all_words_seconds": 923,
                   "two_holdout_primes_seconds": 378},
            "probe_cost_per_point_ms": 4.7,
            "source": "producer/README.md sections 6-8, independent review",
        },
        "validation": {
            "producer_all_words_cpu_seconds": {"158": 4257, "94": 9927},
            "this_release_held_out": {
                m: {
                    "block_load_seconds": val["masks"][m]["block_load_seconds"],
                    "fresh_field": {k: {x: v[x] for x in ("points", "seconds_oracle", "seconds_map_mod_p")}
                                    for k, v in val["masks"][m]["fresh_field"].items()},
                    "exact_Q": {k: {x: v[x] for x in ("seconds_oracle", "seconds_map")}
                                for k, v in val["masks"][m]["exact_Q"].items()},
                }
                for m in val["masks"]
            },
            "crt_audit_both_masks_12_processes_seconds": crt["seconds"],
        },
        "fresh_point_map_use_single_thread": bench["masks"],
        "fixed_chart_500GeV_controls": {m: phys["masks"][m]["seconds"] for m in phys["masks"]},
        "master_transport_new_event": {
            "status": UNMEASURED + " in this release",
            "inherited": "rank <= 2 release, data/master-transport.json: both boundary solves and bank construction "
            "84.89 s at 500 GeV and 28.52 s at paper1 (shared T1 bank)",
        },
        "numerator_weights_new_event": {"status": UNMEASURED, "note": "500 GeV fold uses the archived Born weights"},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("--review", type=Path, required=True)
    a = ap.parse_args()
    ev = DATA / "evidence"
    ev.mkdir(exist_ok=True)
    for f in ("validate3.json", "physical3.json", "bench3.json"):
        shutil.copyfile(a.work / f, ev / f)
    phys = read_json(a.work / "physical3.json")
    write_json(
        DATA / "physical3-reference.json",
        {m: {f: v["finite_Born_GeV^-2"] for f, v in phys["masks"][m]["block"].items()} for m in phys["masks"]},
    )
    write_json(DATA / "costs3.json", costs(a.work))
    raw = a.review.read_bytes()
    rev = json.loads(raw)
    write_json(
        DATA / "review3.json",
        {
            "source": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/rank3-independent.json "
            "(producing workspace, not in this archive)",
            "sha256": hashlib.sha256(raw).hexdigest(),
            **{k: rev[k] for k in ("verdict", "verdict_summary", "reviewed_utc", "frozen_inputs_verified",
                                   "object_inventory", "independent_checks", "actionable_items_before_public_release")},
        },
    )
    lines = []
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and p.name != "release-manifest.sha256" and "__pycache__" not in p.parts:
            with open(p, "rb") as f:
                lines.append(f"{hashlib.file_digest(f, 'sha256').hexdigest()}  {p.relative_to(HERE)}")
    (DATA / "release-manifest.sha256").write_text("\n".join(lines) + "\n")
    print(f"{len(lines)} files in data/release-manifest.sha256; masks {MASKS}")


if __name__ == "__main__":
    main()
