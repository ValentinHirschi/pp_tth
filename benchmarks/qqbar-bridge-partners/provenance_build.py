"""Write provenance.json: the frozen producer pins and the sha256 of every shipped file.  Standard library only.

  python -B provenance_build.py PRODUCER_DIR MILESTONE_JSON PRIOR_DIR
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SKIP = {"provenance.json"}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main(prod, mile, prior):
    prod, mile, prior = Path(prod), Path(mile), Path(prior)
    pk = {}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name not in SKIP:
            pk[str(p.relative_to(HERE))] = sha(p.read_bytes())
    unz = lambda p: sha(gzip.open(p).read())  # noqa: E731
    fixtures = {
        "fixtures/census-partners.json": "census/census-partners.json",
        "fixtures/archived-point.json": "fixtures/archived-point.json",
        "fixtures/authors1tev-point.json": "fixtures/authors1tev-point.json",
        "fixtures/madloop-partners.json": "fixtures/madloop-partners.json",
        "fixtures/run-analytic.json.gz": "runs/analytic.json",
        "fixtures/run-archived-one.json.gz": "runs/archived-one.json",
        "fixtures/run-authors1tev-one.json.gz": "runs/authors1tev-one.json",
        "fixtures/run-archived-five.json.gz": "runs/archived-five.json",
        "fixtures/run-authors1tev-five.json.gz": "runs/authors1tev-five.json",
        "fixtures/run-controls-archived.json.gz": "runs/controls-archived.json",
        "fixtures/run-controls-authors1tev.json.gz": "runs/controls-authors1tev.json",
        "fixtures/run-madloop-comparison.json.gz": "runs/madloop-comparison.json",
    }
    fx = {}
    for mine, theirs in fixtures.items():
        a = unz(HERE / mine) if mine.endswith(".gz") else sha((HERE / mine).read_bytes())
        b = sha((prod / theirs).read_bytes())
        if a != b:
            raise SystemExit(f"fixture {mine} does not match producer {theirs}")
        fx[mine] = {"producer_path": theirs, "sha256_uncompressed": a}
    for mine, theirs in {"fixtures/qqbar-native-one.json.gz": "census/qqbar-native-one.json",
                         "fixtures/qqbar-native-five.json.gz": "census/qqbar-native-five.json"}.items():
        a, b = unz(HERE / mine), sha((prior / theirs).read_bytes())
        if a != b:
            raise SystemExit(f"inventory {mine} does not match {theirs}")
        fx[mine] = {"producer_path": "qqbar-single-light-bridge-top-current-20261209/" + theirs, "sha256_uncompressed": a}
    code = {}
    for f in ("analytic.py", "partners.py", "controls.py", "census_partners.py", "compare_madloop.py", "madloop_partners.py"):
        code[f] = {"producer_sha256": sha((prod / f).read_bytes()), "package_sha256": pk[f]}
    code["qq_bridge.py"] = {"producer_path": "qqbar-single-light-bridge-top-current-20261209/qq_bridge.py",
                            "producer_sha256": sha((prior / "qq_bridge.py").read_bytes()), "package_sha256": pk["qq_bridge.py"]}
    doc = {
        "schema": "pp-tth/qqbar-bridge-partners/provenance/1",
        "producer": {
            "campaign": "checks/native-campaign/qqbar-bridge-partners-20261209 (git-ignored; frozen)",
            "milestone": "checks/native-campaign/post-maintenance-20261209T0909Z/milestones/qqbar-bridge-partners.json",
            "milestone_sha256": sha(mile.read_bytes()),
            "summary_sha256": sha((prod / "summary.json").read_bytes()),
            "manifest_sha256": sha((prod / "MANIFEST.sha256").read_bytes()),
        },
        "fixtures_vs_producer": fx,
        "code_vs_producer": code,
        "code_changes": ("Only import/fixture paths changed (ROOT = package parent; the eleven-graph helper qq_bridge.py is "
                         "vendored next to partners.py; analytic.py reads the 1 TeV event from fixtures/); census_partners.py "
                         "and partners.py read/hash .json.gz inventories by their uncompressed bytes.  Re-runs from this package "
                         "reproduce the producer's census byte for byte and its native and analytic runs bit for bit "
                         "(timings excepted)."),
        "tracked_dependencies": ["benchmarks/gg-factorized-top-current (engine, routes, kin, oneloop, generate, inventory)",
                                 "benchmarks/two-loop-complete-mixed-gg.json (archived event, via kin.load_point)",
                                 "benchmarks/oracle (MadLoop driver; only for madloop_partners.py)"],
        "package_sha256": pk,
    }
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1) + "\n")
    print("wrote provenance.json,", len(pk), "files pinned")


if __name__ == "__main__":
    main(*sys.argv[1:4])
