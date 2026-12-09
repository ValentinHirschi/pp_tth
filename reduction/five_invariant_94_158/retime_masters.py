"""Independently solve both T1 endpoint paths from published boundary files using master_bank."""

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

from shared import ROOT, read_json, sha256, write_json

sys.path.insert(0, str(ROOT / "reduction/examples"))
from replay_d0937_five_invariant import verify_endpoint


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--master-bank", type=Path, required=True, help="built master_bank executable")
    ap.add_argument("--ancillaries", type=Path, required=True, help="2312.08131v2 anc/ directory")
    a = ap.parse_args()
    work = a.out.resolve()
    work.mkdir(parents=True, exist_ok=True)
    binary = a.master_bank.resolve()
    anc = a.ancillaries.resolve()
    report = {"binary_sha256": sha256(binary), "worker_threads": 1, "charts": {}}
    for tag, name in (("500_GeV", "planar-daughters"), ("paper1", "fixed-mass-paper1-T1")):
        reference = ROOT / f"benchmarks/two-loop-D0937-{name}.json"
        stored = read_json(reference)
        point = work / f"{tag}-point.json"
        write_json(
            point,
            {
                "native_id": stored["graph_stable_id"],
                "mt2_normalized_chart_h_s_t13_t14_t23_t24": stored["native_event"]["coordinates"],
            },
        )
        output = work / f"{tag}-bank.json"
        start = time.perf_counter()
        with output.open("w") as out, (work / f"{tag}.log").open("w") as log:
            subprocess.run(
                [
                    ROOT / "benchmarks/with-symbolica",
                    binary,
                    "d0937-daughters",
                    anc,
                    point,
                    ROOT / "benchmarks/two-loop-eight-line-classification.json",
                ],
                stdout=out,
                stderr=log,
                check=True,
                cwd=ROOT,
                env=dict(os.environ, RAYON_NUM_THREADS="1", SYMBOLICA_HIDE_BANNER="1"),
            )
        elapsed = time.perf_counter() - start
        fresh = read_json(output)
        compared = verify_endpoint(fresh, stored)
        for src, ref in zip(fresh["sources"], stored["sources"], strict=True):
            for key in (
                "source",
                "source_file",
                "source_coordinates",
                "positive_threshold_height",
                "rank",
                "root_labels",
            ):
                if src[key] != ref[key]:
                    raise ValueError(f"boundary or sheet metadata differs for {tag}: {key}")
        report["charts"][tag] = {
            "process_seconds": elapsed,
            "compared_complex_coefficients": compared,
            "committed_bank_sha256": sha256(reference),
            "sources": fresh["sources"],
        }
    write_json(work / "master-transport.json", report)
    print("both boundaries matched the 38-row, five-weight canonical bank at both physical endpoints")


if __name__ == "__main__":
    main()
