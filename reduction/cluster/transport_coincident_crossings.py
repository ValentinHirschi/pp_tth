"""Transport T1 from both published boundaries at the complementary top crossing for mask 102."""

import argparse
import fcntl
import hashlib
import json
import os
import subprocess
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
ENDPOINTS = {
    "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
}


def transport(args):
    out = args.new_directory
    out.mkdir(exist_ok=False, parents=True)
    compact = {
        "schema": "ttH-coincident-four-line-complementary-T1-crossing-v1",
        "points": {},
    }
    timings = {}
    queued = perf_counter()
    with open(f"/tmp/pp-tth-symbolica-{os.getuid()}.lock", "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        admitted = perf_counter()
        for name, original in ENDPOINTS.items():
            source = json.loads(original.read_bytes())
            h, s, t13, t14, t23, t24 = source["native_event"]["coordinates"]
            crossed = [h, s, t14, t13, t24, t23]
            point = out / (name + "-coordinates.json")
            point.write_text(
                json.dumps(
                    {
                        "native_id": source["graph_stable_id"],
                        "mt2_normalized_chart_h_s_t13_t14_t23_t24": crossed,
                    },
                    indent=2,
                )
                + "\n"
            )
            full = out / (name + "-38-masters.json")
            start = perf_counter()
            with full.open("w") as handle, (out / (name + ".log")).open("w") as log:
                subprocess.run(
                    [
                        args.master_bank.resolve(),
                        "d0937-daughters",
                        args.ancillaries.resolve(),
                        point.resolve(),
                        ROOT / "benchmarks/two-loop-eight-line-classification.json",
                    ],
                    cwd=ROOT,
                    stdout=handle,
                    stderr=log,
                    check=True,
                    env={
                        **os.environ,
                        "RAYON_NUM_THREADS": "1",
                        "SYMBOLICA_HIDE_BANNER": "1",
                    },
                )
            elapsed = perf_counter() - start
            data = json.loads(full.read_bytes())
            if (
                not data["mass_shell_and_chart_checked"]
                or data["top_crossed_paper_chart"] != source["native_paper_chart"]
                or data["native_paper_chart"] != source["top_crossed_paper_chart"]
                or data["native_event"]["coordinates"] != crossed
                or len(data["canonical"]) != 38
                or {
                    b["source"]
                    for b in data["sources"]
                    if b["all_physical_destination_sheets_checked"]
                }
                != {"s0", "s4"}
            ):
                raise ValueError(f"{name} T1 crossing or boundary validation failed")
            compact["points"][name] = {
                "original_endpoint_sha256": hashlib.sha256(
                    original.read_bytes()
                ).hexdigest(),
                "complementary_native_event": data["native_event"],
                "top_crossed_paper_chart": data["top_crossed_paper_chart"],
                "canonical": [
                    r for r in data["canonical"] if r["published_row"] in (1, 2, 3)
                ],
                "sources": [
                    {
                        k: b[k]
                        for k in (
                            "source",
                            "source_file",
                            "source_coordinates",
                            "positive_threshold_height",
                            "accepted_charts",
                            "verified_digits",
                            "all_physical_destination_sheets_checked",
                        )
                    }
                    for b in data["sources"]
                ],
            }
            timings[name] = {
                "process_seconds": elapsed,
                "boundaries": [
                    {
                        k: b[k]
                        for k in ("source", "preparation_seconds", "transport_seconds")
                    }
                    for b in data["sources"]
                ],
            }
    (out / "two-loop-gg-coincident-crossed-T1.json").write_text(
        json.dumps(compact, indent=2) + "\n"
    )
    timings["total_after_admission_seconds"] = perf_counter() - admitted
    timings["queue_seconds"] = admitted - queued
    print(json.dumps(timings, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new_directory", type=Path)
    parser.add_argument("ancillaries", type=Path)
    parser.add_argument(
        "--master-bank", type=Path, default=ROOT / "target/release/examples/master_bank"
    )
    transport(parser.parse_args())
