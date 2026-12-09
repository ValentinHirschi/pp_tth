"""Replay the complete portable archive into a fresh directory and time each stage."""

import argparse
import hashlib
import json
import subprocess
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut245 import HERE, read, value
from field_checks import value as evaluate


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def exported_functions(archive, sample):
    """Compare the full rational export to both independent two-plan point evaluations."""
    e = Q(sample["epsilon"])
    p = sample["prime"]
    q = value(e, p)
    if len(sample["word_kernels_UNIT_MU"]) != 549 or len(sample["signed_source"]) != 82:
        raise ValueError("Incomplete evaluated word or source export")
    for k, parts in archive["rows"].items():
        actual = [evaluate([n, archive["denominators"][i]], q, p) for n, i in parts]
        if actual != [value(z, p) for z in sample["signed_source"][k]]:
            raise ValueError(
                f"Fixed-basis rational export differs at {k}, epsilon={e}, prime={p}"
            )
    return sum(len(v) for v in archive["rows"].values())


def run(out, jobs):
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Choose an empty directory for archived outputs and receipts")
    start = time.perf_counter()
    stages = {}

    def stage(name, script, *args):
        t = time.perf_counter()
        cmd = [sys.executable, "-B", "-I", str(HERE / script), *map(str, args)]
        with (out / f"{name}.log").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        stages[name] = round(time.perf_counter() - t, 3)

    def same(name):
        digest = sha(out / name)
        if digest != sha(HERE / name):
            raise ValueError(f"Regenerated archive differs: {name}")
        return digest

    stage("physical", "release245.py", "--physics-only", "--output", out / "feed.json")
    hashes = {"feed.json": same("feed.json")}
    stage(
        "native_field",
        "release245.py",
        "--field-only",
        "--output",
        out / "field-checks.json",
    )
    stage(
        "rational_export",
        "release245.py",
        "--rational-output",
        out / "physical-coefficients.json.gz",
    )
    stage(
        "exact_point",
        "release245.py",
        "--exact-at",
        "23/79",
        "--output",
        out / "exact-point.json",
    )
    stage(
        "modular_point",
        "release245.py",
        "--field-at",
        "23/79",
        "1000000087",
        "--output",
        out / "modular-point.json",
    )
    forms = read(out / "physical-coefficients.json.gz")
    probe_counts = {
        f: exported_functions(forms, read(out / f))
        for f in ("exact-point.json", "modular-point.json")
    }
    stage(
        "all_helicities",
        "reconstruct245.py",
        "--jobs",
        jobs,
        "--output",
        out / "all-spins.json.gz",
    )
    hashes["all-spins.json.gz"] = same("all-spins.json.gz")
    stage("proper_remainders", "remainder245.py", "--output-dir", out)
    for name in ("lower-default.json.gz", "lower-alternate.json.gz"):
        hashes[name] = same(name)
    stage("regressions", "test_release245.py")
    extra = (
        "field-checks.json",
        "physical-coefficients.json.gz",
        "exact-point.json",
        "modular-point.json",
    )
    report = {
        "stage_seconds": stages,
        "total_seconds": round(time.perf_counter() - start, 3),
        "byte_identical": hashes,
        "export_sha256": {f: sha(out / f) for f in extra},
        "signed_fields": read(out / "field-checks.json"),
        "rational_export_scalar_probes": probe_counts,
        "rational_interpolation_workers": jobs,
        "regressions": 10,
    }
    (out / "receipt.json").write_text(
        json.dumps(report, sort_keys=True, indent=2) + "\n"
    )
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    run(args.output_dir.resolve(), args.jobs)
