"""Write or verify reduction/fixtures/two-loop-gg-sector126-manifest.json.

  python -B sector126_manifest.py write REPLAY_DIR   record digests from a finished replay
  python -B sector126_manifest.py verify             check tracked inputs and fixtures

The manifest pins (1) the tracked inputs the release reads, (2) the sector-126
fixtures, (3) the regenerated outputs that are too large to track (the lossless
rational maps, physical.json, scalars.json), and (4) provenance digests of the
pinned ancillary sources and of the local campaign.  Standard library only.
"""

import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import sector126_checks  # noqa: E402
import sector126_pinned  # noqa: E402

MANIFEST = ROOT / "reduction/fixtures/two-loop-gg-sector126-manifest.json"
TRACKED_INPUTS = [
    "reduction/fixtures/two-loop-gg-s126-complete-inner.json.gz",
    "reduction/fixtures/two-loop-gg-d0937-mask223-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0496-mask223-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0937-complete-native-physical.json.gz",
    "reduction/fixtures/two-loop-gg-d0496-complete-native-physical.json.gz",
    "reduction/fixtures/two-loop-gg-s126-two-word-physical.json",
    "benchmarks/two-loop-D0937-planar-daughters.json",
    "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
    "benchmarks/two-loop-D0409-subsector-roots.json",
    "reduction/cluster/reduce_s126_tensor_triangle.py",
    "reduction/cluster/s126_sources.py",
]
FIXTURES = ["pinned-inputs.json.gz", "plan.json.gz", "rows.json", "summary.json", "checks.json",
            "mutations.json", "conversion.json"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fixture(name):
    return f"reduction/fixtures/two-loop-gg-sector126-{name}"


def write(replay):
    replay = Path(replay)
    doc = {
        "schema": "ttH-sector126-release-manifest-v1",
        "replay": "reduction/cluster/replay_sector126.sh OUTDIR [WORKERS] [CAMPAIGN_DIR]",
        "scope": "native mask 222 (published T1 sector 126), D0937 (n_l^1, 532 words) and D0496 (n_l^0, "
                 "533 words), H11 singlet, 500 GeV event; direct native + mask-223 induced weights; "
                 "mask-254 feeddown NOT included",
        "tracked_inputs_sha256": {n: sha(ROOT / n) for n in TRACKED_INPUTS},
        "fixture_sha256": {fixture(n): sha(ROOT / fixture(n)) for n in FIXTURES},
        "regenerated_sha256": {
            "map-500GeV.json.gz": sha(replay / "map-500GeV.json.gz"),
            "map-paper1.json.gz": sha(replay / "map-paper1.json.gz"),
            "physical.json": sha(replay / "physical.json"),
            "scalars.json": hashlib.sha256(gzip.decompress((replay / "scalars.json.gz").read_bytes())).hexdigest(),
        },
        "regenerated_bytes": {n: (replay / n).stat().st_size
                              for n in ("map-500GeV.json.gz", "map-paper1.json.gz", "physical.json", "scalars.json.gz")},
        "pinned_ancillary_source_sha256": sector126_pinned.load()["source_sha256"],
        "campaign_provenance": {
            "directory": "checks/native-campaign/s126-outer-next-xy (local, untracked)",
            "trusted_pickles_sha256": {k: v["pickle_sha256"] for k, v in sector126_checks.CAMPAIGN.items()},
            "receipt_summary_json_sha256": {k: v["summary_json_sha256"] for k, v in sector126_checks.CAMPAIGN.items()},
            "outputs_sha256": sector126_checks.CAMPAIGN_OUTPUTS,
            "byte_identical_release_outputs": ["physical.json", "rows.json", "summary.json", "scalars.json.gz (payload)",
                                               "plan-default.json.gz"],
        },
    }
    MANIFEST.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"manifest": str(MANIFEST), "sha256": sha(MANIFEST)}))


def verify():
    doc = json.loads(MANIFEST.read_text())
    bad = [n for n, d in {**doc["tracked_inputs_sha256"], **doc["fixture_sha256"]}.items() if sha(ROOT / n) != d]
    if bad:
        sys.exit(f"digests differ: {bad}")
    print("manifest ok", len(doc["tracked_inputs_sha256"]) + len(doc["fixture_sha256"]))


if __name__ == "__main__":
    write(sys.argv[2]) if sys.argv[1] == "write" else verify()
