"""Verify symbolic blocks from a fresh Git archive. All generated files go to OUTPUT."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import probe
from shared import (
    CLUSTER,
    DATA,
    HERE,
    MASKS,
    ROOT,
    features,
    object_path,
    read_json,
    residue_digest,
    sha256,
    structure_path,
    write_json,
)
from structure import assemble


def primitive_rows_digest(rows):
    digest = hashlib.sha256()
    for entry in rows:
        digest.update(json.dumps(entry, separators=(",", ":")).encode() + b"\n")
    return digest.hexdigest()


def check_objects(inventory):
    for file, expected in inventory["compact_evidence"].items():
        if sha256(DATA / file, logical=file.endswith(".gz")) != expected:
            raise ValueError(f"altered compact evidence: {file}")
    for file, expected in inventory["physical_bank_sha256"].items():
        if sha256(ROOT / file) != expected:
            raise ValueError(f"altered endpoint bank: {file}")
    result = {}
    for m in MASKS:
        path = object_path(m)
        ref = inventory["objects"]["2"][str(m)]
        if sha256(path) != ref["gzip_sha256"] or sha256(path, logical=True) != ref["logical_sha256"]:
            raise ValueError(f"symbolic object SHA-256 differs for {m}")
        doc = read_json(path)
        for rank in (1, 2):
            expected = inventory["objects"][str(rank)][str(m)]
            rows = [e for e in doc["entries"] if features(e[0], m)[2] <= rank]
            digest = primitive_rows_digest(rows)
            if digest != expected["primitive_entry_rows_sha256"] or len(rows) != expected["entries_count"]:
                raise ValueError(f"primitive entries differ for rank {rank}, mask {m}")
            result[f"rank{rank}-{m}"] = digest
        del doc, rows
    return result


def check_example(fixed, result):
    chart = list(map(Q, result["chart_h_s_t13_t14_t23_t24"]))
    stored = {(tuple(w), r): Q(value) for w, r, value in result["coefficients_word_row_b"]}
    exact, _ = probe.exact(fixed, result["mask"], chart, Q(result["epsilon"]), {w for w, _ in stored})
    reference = {(w, r): value for w, row in exact.items() for r, value in row.items() if value}
    if reference != {key: value for key, value in stored.items() if value}:
        raise ValueError("documented rational example differs from the exact scalar oracle")


def check_fixed(fixed, inventory):
    ref = read_json(ROOT / inventory["fixed_release_manifest"])
    for name, expect in ref["regenerated_sha256"].items():
        if sha256(fixed / name) != expect:
            raise ValueError(f"fixed-chart prerequisite digest differs: {name}")
    for m in MASKS:
        doc = read_json(fixed / f"structure-{m}-500.json")
        if (
            doc["unresolved"]
            or doc["denominator_factors_a_plus_b_eps_with_max_multiplicity"]
            != read_json(structure_path(m))["eps_lcm"]
        ):
            raise ValueError(f"fixed-chart denominator factors differ for {m}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--fixed", type=Path, help="reuse a completed replay_sector94_158.py output")
    ap.add_argument(
        "--workers", type=int, default=8, help="processes for the fixed-chart replay and grid probes"
    )
    ap.add_argument(
        "--discover",
        action="store_true",
        help="regenerate and compare the univariate factor and support evidence",
    )
    ap.add_argument(
        "--rebuild-rank",
        choices=(1, 2),
        type=int,
        help="regenerate the symbolic object to this rank from prime grids",
    )
    a = ap.parse_args()
    if a.workers < 1:
        ap.error("--workers must be positive")
    work = a.output.resolve()
    work.mkdir(parents=True, exist_ok=True)
    logs = work / "logs"
    logs.mkdir(exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.pop("S126_XY_ORDER", None)
    stages = {}
    started = time.perf_counter()

    def run(name, script, *args):
        with (logs / f"{name}.log").open("w") as log:
            t = time.perf_counter()
            rc = subprocess.run(
                [sys.executable, "-B", script, *map(str, args)],
                cwd=ROOT,
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        stages[name] = time.perf_counter() - t
        write_json(work / "stage-seconds.json", stages)
        if rc.returncode:
            raise SystemExit(f"{name} failed; see {log.name}")
        print(f"{name}: {stages[name]:.3f} s", flush=True)

    inventory = read_json(DATA / "inventory.json")
    t = time.perf_counter()
    digest = check_objects(inventory)
    stages["archive_hashes_and_nested_primitive_rows"] = time.perf_counter() - t
    fixed = a.fixed.resolve() if a.fixed else work / "fixed"
    if a.fixed is None:
        run("fixed_chart_full_replay", CLUSTER / "replay_sector94_158.py", fixed, "--workers", a.workers)
    check_fixed(fixed, inventory)
    for m in MASKS:
        run(f"new_rational_point-{m}", HERE / "point.py", "--mask", m, "--out", work / f"point-{m}.json")
        check_example(fixed, read_json(work / f"point-{m}.json"))
    run("support", HERE / "support.py", work / "support.json")
    run("independent", HERE / "independent.py", work / "independent.json", "--fixed", fixed)
    structures = {m: structure_path(m) for m in MASKS}
    if a.discover:
        for m in MASKS:
            products = {}
            for key, script, suffix in (
                ("axes", "discover_axes", ".json"),
                ("fit", "factorfit", ".json"),
                ("h", "hsurvey", ".json"),
                ("cert", "cert", ".json.gz"),
            ):
                out = work / f"{key}-{m}{suffix}"
                run(f"{key}-{m}", HERE / f"{script}.py", m, out, "--fixed", fixed)
                products[key] = read_json(out)
            fresh = assemble(products["cert"], products["h"], products["fit"], products["axes"])
            if fresh != read_json(structures[m]):
                raise ValueError(f"regenerated factor, degree or support evidence differs for mask {m}")
            structures[m] = work / f"structure-{m}.json.gz"
            write_json(structures[m], fresh)
    objects = {2: {m: object_path(m) for m in MASKS}}
    if a.rebuild_rank:
        rank = a.rebuild_rank
        grid = work / f"rank{rank}-residues"
        objects[rank] = {}
        for m in MASKS:
            ref = inventory["objects"][str(rank)][str(m)]
            for p in ref["primes_fit"] + ref["primes_holdout"]:
                run(
                    f"grid-r{rank}-{m}-{p}",
                    HERE / "recon.py",
                    m,
                    rank,
                    p,
                    grid,
                    "--workers",
                    a.workers,
                    "--chunk",
                    3000,
                    "--fixed",
                    fixed,
                    "--structure",
                    structures[m],
                )
                digest_prime = residue_digest(grid / f"res-{m}-{p}.npz")
                if digest_prime != ref["prime_residues"][str(p)]["primitive_sha256"]:
                    raise ValueError(f"primitive prime residues differ for rank {rank}, mask {m}, p={p}")
            out = work / f"block-r{rank}-hsym-{m}.json.gz"
            run(
                f"lift-r{rank}-{m}",
                HERE / "lift.py",
                m,
                grid,
                out,
                "--holdout",
                len(ref["primes_holdout"]),
                "--structure",
                structures[m],
            )
            if sha256(out, logical=True) != ref["logical_sha256"]:
                raise ValueError(f"regenerated symbolic object differs for rank {rank}, mask {m}")
            objects[rank][m] = out
    checks = {}
    for rank, files in sorted(objects.items()):
        checks[rank] = {}
        for m in MASKS:
            out = work / f"validate-r{rank}-{m}.json"
            run(
                f"validate-r{rank}-{m}", HERE / "validate.py", files[m], out, "--rank", rank, "--fixed", fixed
            )
            checks[rank][m] = read_json(out)
        run(
            f"physical-r{rank}",
            HERE / "physical.py",
            files[94],
            files[158],
            work / f"physical-r{rank}.json",
            "--rank",
            rank,
            "--fixed",
            fixed,
        )
    write_json(
        work / "receipt.json",
        {
            "passed": True,
            "python": sys.version,
            "workers": a.workers,
            "discover": a.discover,
            "rebuilt_rank": a.rebuild_rank,
            "primitive_rows_sha256": digest,
            "fixed_chart_source": "reused_and_verified" if a.fixed else "replayed_and_verified",
            "stage_seconds": stages,
            "wall_seconds": time.perf_counter() - started,
            "validation": checks,
        },
    )
    print(f"verified symbolic coefficients and both physical endpoint banks; {work / 'receipt.json'}")


if __name__ == "__main__":
    main()
