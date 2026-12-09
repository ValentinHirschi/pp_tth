"""Regenerate selected v8 scalar tables using the caller's local RustRed/Symbolica installation."""

import argparse
import hashlib
import json
import os
import subprocess
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

from common import HERE, digest, encoded, read, require, table_at
from identities import DUMP_POINTS, build_words


def write_manifest(path, value):
    raw = encoded(value)
    if path.exists():
        require(
            path.read_bytes() == raw, f"existing solver manifest differs: {path.name}"
        )
    else:
        path.write_bytes(raw)


def prepare(out, rank):
    m = read(HERE / "manifest-500.json.gz")
    m["targets"] = [w for w in m["targets"] if -sum(min(0, i) for i in w) <= rank]
    m["class"] = {
        **m["class"],
        "max_numerator_rank": rank,
        "words_in_class": len(m["targets"]),
    }
    _, _, _, _, cut, de, _ = build_words(m)
    out.mkdir(parents=True, exist_ok=True)
    manifests = [
        {**m, "dump_words": cut, "dump": DUMP_POINTS},
        {**m, "targets": de, "dump": DUMP_POINTS},
    ]
    for path, value in zip(("solver.json", "derivative.json"), manifests, strict=True):
        write_manifest(out / path, value)
    return m


def run(binary, out, rank, slices, workers):
    start = perf_counter()
    m = prepare(out, rank)
    if binary is None:
        return {
            "mode": "prepared",
            "rank": rank,
            "words": len(m["targets"]),
            "seconds": perf_counter() - start,
        }
    binary = binary.resolve(strict=True)
    ident = hashlib.sha256(binary.read_bytes()).hexdigest()
    checkpoint = out / "checkpoint"
    if checkpoint.exists() and not (out / "configuration.json").is_file():
        raise ValueError("checkpoint lacks the expected solver configuration")
    write_manifest(
        out / "configuration.json",
        {
            "binary_sha256": ident,
            "rank": rank,
            "slices": slices,
            "chart_and_selection_sha256": digest(read(out / "solver.json")),
        },
    )
    env = {
        **os.environ,
        "SYMBOLICA_HIDE_BANNER": "1",
        "RAYON_NUM_THREADS": str(workers),
        "PP_TTH_WORKERS": str(workers),
        "PP_TTH_EXTRA_S": "1",
        "PP_TTH_TRUNCATE": "0,-1",
        "PP_TTH_CHECKPOINT": str(checkpoint),
    }
    tables = [out / f"slice-{i}.json" for i in range(slices)]
    started = perf_counter()
    with ExitStack() as stack:
        jobs = []
        try:
            for i, t in enumerate(tables):
                log = stack.enter_context((out / f"slice-{i}.log").open("a"))
                jobs.append(
                    subprocess.Popen(
                        [binary, "table", out / "solver.json", t, "200"],
                        env={**env, "PP_TTH_SLICE": f"{i}/{slices}"},
                        stdout=log,
                        stderr=subprocess.STDOUT,
                    )
                )
            for job in jobs:
                code = job.wait()
                if code:
                    raise RuntimeError(
                        f"local solver exited {code}; checkpoints and logs retained"
                    )
        finally:
            for job in jobs:
                if job.poll() is None:
                    job.terminate()
                    job.wait()
    table_seconds = perf_counter() - started
    reference = table_at("500")
    targets = set(map(tuple, m["targets"]))
    expected = [r for r in reference["targets"] if tuple(r["word"]) in targets]
    full_control = read(HERE / "field-control.json.gz")

    def check_dump(new, old):
        require(new["T1_rows"] == old["T1_rows"], "fresh scalar basis")
        idx = {tuple(w): i for i, w in enumerate(old["targets"])}
        select = [idx[tuple(w)] for w in new["targets"]]
        require(len(new["points"]) == len(old["points"]) == 6, "fresh point count")
        for n, o in zip(new["points"], old["points"], strict=True):
            require(
                (n["prime"], n["epsilon"]) == (o["prime"], o["epsilon"])
                and n["values"] == [o["values"][i] for i in select],
                "fresh field values differ",
            )

    for t in tables:
        new = read(t)
        require(
            new["targets"] == expected and new["T1_rows"] == reference["T1_rows"],
            "fresh rational table differs",
        )
        check_dump(new["same_session_dump"], full_control["cut"])
    started = perf_counter()
    with (out / "derivative.log").open("a") as log:
        subprocess.run(
            [binary, "dump", out / "derivative.json", out / "derivative-dump.json"],
            stdout=log,
            stderr=subprocess.STDOUT,
            env=env,
            check=True,
        )
    check_dump(read(out / "derivative-dump.json"), full_control["derivative"])
    receipt = {
        "mode": "fresh_native",
        "rank": rank,
        "words": len(expected),
        "slices": slices,
        "workers_each": workers,
        "table_and_same_session_cut_seconds": table_seconds,
        "derivative_and_comparison_seconds": perf_counter() - started,
        "end_to_end_seconds": perf_counter() - start,
        "targets_sha256": digest(expected),
    }
    (out / "fresh-receipt.json").write_bytes(encoded(receipt))
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "output", type=Path, help="separate directory for this rank and binary"
    )
    p.add_argument("--rank", type=int, choices=(0, 5), required=True)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--prepare-only", action="store_true")
    group.add_argument(
        "--binary", type=Path, help="the compiled sector220_rank5_table example"
    )
    p.add_argument("--slices", type=int, choices=(1, 2), default=1)
    p.add_argument("--workers", type=int, default=2)
    a = p.parse_args()
    if a.workers < 1:
        p.error("worker count must be positive")
    print(
        json.dumps(
            run(a.binary, a.output.resolve(), a.rank, a.slices, a.workers), indent=2
        )
    )
