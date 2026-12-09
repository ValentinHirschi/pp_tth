#!/usr/bin/env python3
"""Hash inputs, sources and products of the CDR gluon cross release, or check them."""

import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UPSTREAM = (
    "mixed_light_heavy_double_virtual/fixtures/gg-positive-cross.json",
    "mixed_light_heavy_double_virtual/fixtures/results.json",
    "mixed_light_heavy_double_virtual/fixtures/cdr.json",
    "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json",
    "benchmarks/oracle/two_loop_gg/closed_higgs_boxes.csv",
    "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json",
    "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
)
SOURCES = ("cdr_cross.py", "light_tensor.py", "replay_routes.py", "manifest.py", "test_cdr_cross.py", "regenerate.sh", "README.md",
           "routes/step2_clifford_20graphs.py", "routes/step3_box_6graphs.py", "routes/step4_native_preibp_crosscheck.py",
           "routes/step5_assemble_and_verify.py")
FIXTURES = ("gg-cdr-positive-cross.json", "light-tensor.json", "replay-times.json",
            "producer/step2_nonbox_20graphs.json", "producer/step3_box_6graphs.json", "producer/step4_native_preibp_crosscheck.json",
            "producer/step5_full_cdr_eps1_report.json", "producer/native_preibp_archived_500gev.jsonl",
            "producer/native_preibp_authors_1tev.jsonl", "producer/native_preibp_timings.json", "producer/event_500gev_chart.json",
            "producer/event_1tev_chart.json", "producer/pinned_inputs.json")
PROVENANCE = {
    "producer_handoff": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-cdr-positive-evanescent-cross.json (not in Git)",
    "producer_handoff_sha256": "eb3ea539018b179581a3ca82ddc7f4499e48e7a492a0678e856c170577a1ea2c",
    "producer_public_pin": "e75807f0d4bee63b72c9d979485fed31a96f1fb8",
    "hv_release": "2e1eae1a09ddd9ff419bdefd5d22c4bcfe069a78",
    "route_edits": "routes/*.py equal the producer scripts except the repository/work-directory roots in step 2 and the native-export directory in step 4",
    "producer_route_sha256": {
        "step2_clifford_20graphs.py": "f1fb09c0f510c3ab81152a52fbe52e9adca696e768ed247ceb478f4dd225e0da",
        "step3_box_6graphs.py": "304a9fa8459d492504f8f6f8b5c902daf3ab7c347ab3b302a01ab861eef27dc6",
        "step4_native_preibp_crosscheck.py": "fecaad1eb371facfe1007b36fbb5c27b76ebcf907c38ac868924507d04261313",
        "step5_assemble_and_verify.py": "8482a8452cb5583287712c7a22539725b5090629c11ebda6bae9e7e4d5a83f16",
    },
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def blob(raw):
    return hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()


def build():
    return {
        "schema": "pp_tth.mixed_light_heavy_double_virtual.gg_cdr_cross.manifest/1",
        "provenance": PROVENANCE,
        "upstream": {p: {"sha256": digest(ROOT / p), "git_blob_sha1": blob((ROOT / p).read_bytes())} for p in UPSTREAM},
        "sources_sha256": {p: digest(HERE / p) for p in SOURCES},
        "fixtures_sha256": {p: digest(HERE / "fixtures" / p) for p in FIXTURES},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    path = HERE / "fixtures" / "manifest.json"
    now = build()
    if args.check:
        was = json.loads(path.read_text())
        bad = [k for k in sorted(was.keys() | now.keys()) if was.get(k) != now.get(k)]
        if not bad:
            bad = [f"{k}/{p}" for k in ("upstream", "sources_sha256", "fixtures_sha256") for p in was[k] if was[k][p] != now[k].get(p)]
        print("Manifest", "PASS" if not bad else "DIFFERS " + str(bad))
        return 3 if bad else 0
    path.write_text(json.dumps(now, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
