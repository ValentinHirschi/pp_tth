#!/usr/bin/env python3
"""Hash the pins, sources and fixtures of the HV eps^2 numerator-holdout release, or check them."""

import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UPSTREAM = (
    "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json",
    "benchmarks/renormalization/gg-heavy-mass-insertion/prepare_native.py",
    "benchmarks/renormalization/gg-heavy-mass-insertion/manifest.json",
    "mixed_light_heavy_double_virtual/fixtures/gg-positive-cross.json",
    "mixed_light_heavy_double_virtual/gg_cdr_cross/fixtures/gg-cdr-positive-cross.json",
    "double_heavy_double_virtual/fixtures/fixed_events.json.gz",
    "one_loop_squared/fixtures/squared_amplitudes_500gev.json",
    "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
    "one_loop_squared/fixtures/squared_transport_500gev.json.gz",
    "mixed_light_heavy_double_virtual/gg_cdr_cross/fixtures/producer/step2_nonbox_20graphs.json",
    "mixed_light_heavy_double_virtual/gg_cdr_cross/fixtures/producer/step3_box_6graphs.json",
)
SOURCES = ("README.md", "holdout_check.py", "extract_evidence.py", "manifest.py", "verify_archive.py", "test_holdout.py",
           "regenerate.sh", "source/v2_holdout.rs", "source/patch_source.py", "source/specs/native.json",
           "source/specs/refits.json", "source/specs/controls.json")
FIXTURES = ("evidence.json", "evidence-colour.json", "v2-holdout.json", "replay-times.json")
PROVENANCE = {
    "producer_receipt": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/gg-hv-heavy-v2-numerator-holdout.json (not in Git)",
    "producer_receipt_sha256": "1d555e70548ae3213e99b2a411cc72cb106f493fb4b3ee47f9b3107fa2686b73",
    "producer_repository_head": "016a91a2c167a5ae3b07b06cbf6d618f01206904",
    "archived_source_commit": "da81c794dbfd6441147e799793e6ec6e8f5ca956",
    "archived_source_paths": "src data Cargo.toml Cargo.lock benchmarks/master-bank.json benchmarks/one-loop-families.json benchmarks/one-loop-probes.json",
    "patched_files_sha256": {
        "src/contraction/polynomial.rs": "a2240a270c65cd58cb680f6445aa58f2f44cb506e0aa8c32317ebb8b71d97f32",
        "src/contraction.rs": "2cddf2e26350988d5dc4f7208ae8c29dff70996bd47da156a4f3001e41b8ed3d",
        "Cargo.toml": "8f8bdfd01483651fb0bfb76e2d648b1d6e5f23980e93fc86ba8c6b9cae14ace7",
    },
    "producer_source_diff_sha256": "376bf9b55d7ac34b71f9854be915df7705dc8fbe5415d3fed8984df70664b63a",
    "producer_binary_sha256": "9ad6d6b91a95461fdca44220378f8832dc7b8d34e002676272cf551ca966df72",
    "producer_run_outputs_sha256": {
        "native.json": "c93cce2c03b44feb84863f62eab99bb871f52c3e560a7be64ecba9fecb98a322",
        "refits.json": "02ecd51e43da1e77e2bb3d7b8cf47d4b67f07c2fa87558e4c61522bf960721a1",
        "controls.json": "3db2ab01e4f9095f00438aed9ee5b900e6da2ab8e5600078504d840d40dd1f85",
        "native_generation_order.json": "200121bcb8a061d19cde86d662d9f3ce544eb15f26975faf23e102f85443dc92",
    },
    "hv_release": "2e1eae1a09ddd9ff419bdefd5d22c4bcfe069a78",
    "cdr_release": "40f257e1b16fa9adc83b5e2a04abdbae18350718",
    "authors_measurements": "https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow",
    "source_edits": "source/* are the producer's files byte for byte (their 'PRIVATE DIAGNOSTIC' labels are kept so the digests match the receipt)",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def blob(raw):
    return hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()


def build(root=ROOT, here=HERE):
    return {
        "schema": "pp_tth.mixed_light_heavy_double_virtual.gg_hv_v2_holdout.manifest/1",
        "provenance": PROVENANCE,
        "upstream": {p: {"sha256": digest(root / p), "git_blob_sha1": blob((root / p).read_bytes())} for p in UPSTREAM},
        "sources_sha256": {p: digest(here / p) for p in SOURCES},
        "fixtures_sha256": {p: digest(here / "fixtures" / p) for p in FIXTURES},
    }


def check(root=ROOT, here=HERE):
    was = json.loads((here / "fixtures" / "manifest.json").read_text())
    now = build(root, here)
    bad = [f"{k}/{p}" for k in ("upstream", "sources_sha256", "fixtures_sha256")
           for p in sorted(was[k].keys() | now[k].keys()) if was[k].get(p) != now[k].get(p)]
    bad += [k for k in ("schema", "provenance") if was.get(k) != now.get(k)]
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        bad = check()
        print("Manifest", "PASS" if not bad else "DIFFERS " + str(bad))
        return 3 if bad else 0
    (HERE / "fixtures" / "manifest.json").write_text(json.dumps(build(), indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
