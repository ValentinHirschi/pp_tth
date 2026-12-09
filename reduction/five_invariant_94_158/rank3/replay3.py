"""Verify the rank-3 release from a fresh Git archive.  All generated files go to OUTPUT.

Stages: release hashes (objects, producer snapshot, evidence); the fixed-chart predecessor (replayed,
or reused with --fixed and checked against its published digests); the documented example over Q
against the scalar oracle; held-out validation (validate3.py); 500 GeV projections (physical3.py)
against the stored reference; optionally (--producer) the CRT audit against the producer residues.

usage: python -B replay3.py OUTPUT [--fixed DIR] [--workers 8] [--producer DIR]
"""

import argparse
import hashlib
import os
import subprocess
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

from shared3 import DATA, HERE, PARENT, ROOT, read_json, write_json

sys.path.insert(0, str(PARENT))


def check_release():
    """data/release-manifest.sha256 lists every shipped file of this directory except itself."""
    manifest = DATA / "release-manifest.sha256"
    n = 0
    for line in manifest.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        with open(HERE / name, "rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"altered release file: {name}")
        n += 1
    inv = read_json(DATA / "inventory.json")
    for mask, d in inv["masks"].items():
        files = sorted((DATA / "objects" / mask).glob("*.json.gz"))
        if [f.name for f in files] != sorted(f"{w['wid']}.json.gz" for w in d["words"]) or len(files) != 171:
            raise ValueError(f"object set of mask {mask} differs from the inventory")
    # The producer's own campaign manifest, minus the five standalone A-E objects that are not shipped.
    producer = HERE / "producer"
    checked = 0
    for line in (producer / "out/manifest-campaign.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if name.startswith("out/obj/"):
            continue
        with open(producer / name, "rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"producer file differs from its manifest: {name}")
        checked += 1
    return {"release_files": n, "producer_manifest_files": checked}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--fixed", type=Path, help="reuse a completed reduction/cluster/replay_sector94_158.py output")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--producer", type=Path, help="frozen producer campaign with out*/res-grp, for the CRT audit")
    a = ap.parse_args()
    work = a.output.resolve()
    (work / "logs").mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.pop("S126_XY_ORDER", None)
    stages = {}
    started = time.perf_counter()

    def run(name, script, *args):
        t = time.perf_counter()
        with (work / "logs" / f"{name}.log").open("w") as log:
            rc = subprocess.run(
                [sys.executable, "-B", str(script), *map(str, args)], cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT
            ).returncode
        stages[name] = time.perf_counter() - t
        write_json(work / "stage-seconds.json", stages)
        if rc:
            raise SystemExit(f"{name} failed; see logs/{name}.log")
        print(f"{name}: {stages[name]:.1f} s", flush=True)

    t = time.perf_counter()
    counts = check_release()
    stages["release_hashes"] = time.perf_counter() - t
    print(f"release hashes: {counts}", flush=True)
    fixed = a.fixed.resolve() if a.fixed else work / "fixed"
    if a.fixed is None:
        run("fixed_chart_full_replay", ROOT / "reduction/cluster/replay_sector94_158.py", fixed, "--workers", a.workers)
    import replay  # rank <= 2 release: checks the fixed-chart digests and factor structure

    replay.check_fixed(fixed, read_json(PARENT / "data/inventory.json"))
    import probe

    examples = read_json(DATA / "examples3.json")
    for ex in examples:
        out = work / f"point-{ex['mask']}.json"
        run(f"point-{ex['mask']}", HERE / "point3.py", "--mask", ex["mask"], "--out", out)
        got = read_json(out)
        stored = {(tuple(w), r): v for w, r, v in got["coefficients_word_row_b"]}
        if {(tuple(w), r): v for w, r, v in ex["coefficients_word_row_b"]} != stored:
            raise ValueError("documented example differs from the evaluator output")
        chart = list(map(Q, got["chart_h_s_t13_t14_t23_t24"]))
        sol, _ = probe.exact(fixed, ex["mask"], chart, Q(got["epsilon"]), {w for w, _ in stored})
        ref = {(w, r): v for w, row in sol.items() for r, v in row.items() if v}
        if ref != {k: Q(v) for k, v in stored.items() if Q(v)}:
            raise ValueError("documented example differs from the exact scalar oracle")
    run("validate3", HERE / "validate3.py", work / "validate3.json", "--fixed", fixed)
    run(
        "physical3", HERE / "physical3.py", work / "physical3.json", "--fixed", fixed,
        "--reference", DATA / "physical3-reference.json",
    )  # fmt: skip
    if a.producer:
        run("crt_audit", HERE / "crt.py", a.producer, work / "crt-audit.json", "--workers", a.workers)
        if read_json(work / "crt-audit.json")["summary"] != read_json(DATA / "crt-audit.json")["summary"]:
            raise ValueError("CRT audit summary differs from the released record")
    write_json(
        work / "receipt.json",
        {
            "passed": True,
            "python": sys.version,
            "release_hashes": counts,
            "fixed_chart_source": "reused_and_verified" if a.fixed else "replayed_and_verified",
            "crt_audit_rerun": bool(a.producer),
            "stage_seconds": stages,
            "wall_seconds": time.perf_counter() - started,
        },
    )
    print(f"verified the rank-3 release; {work / 'receipt.json'}")


if __name__ == "__main__":
    main()
