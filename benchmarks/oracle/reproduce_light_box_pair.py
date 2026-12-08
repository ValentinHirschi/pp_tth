"""Rebuild both light-box numerators, check their orientation, and integrate the common H11 projection."""

import argparse
import fcntl
import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
CLUSTER = ROOT / "reduction/cluster"
IDS = ("9c3ea7907140e0a1bf78134d2919657a", "93d3e33e72a58a17083dcf44f8afdd64")
NAMES = ("D0937", "D0939")


def fit(binary, out, name, graph_id):
    graph = out / (name + "-graph.jsonl")
    directory = out / name
    directory.mkdir()
    (directory / "dots").mkdir()
    (directory / "weights").mkdir()
    env = {
        **os.environ,
        "PP_TTH_POINT_INDEX": "0",
        "PP_TTH_TWO_LOOP_DOTS": str(directory / "dots"),
        "PP_TTH_TWO_LOOP_WEIGHTS": str(directory / "weights"),
        "RAYON_NUM_THREADS": "1",
        "SYMBOLICA_HIDE_BANNER": "1",
    }
    start = perf_counter()
    with Path(f"/tmp/pp-tth-symbolica-{os.getuid()}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        ready = perf_counter()
        with graph.open("w") as output:
            subprocess.run(
                [binary, "two-loop-gg", graph_id, "8000"],
                stdout=output,
                env=env,
                cwd=ROOT,
                check=True,
            )
    return (graph, directory / "weights" / (graph_id + ".jsonl")), {
        "wait_for_shared_solver": ready - start,
        "native_generation_and_fit_command": perf_counter() - ready,
    }


def json_command(command):
    result = subprocess.run(
        command, cwd=ROOT, capture_output=True, text=True, check=False
    )
    if result.returncode:
        raise RuntimeError(result.stderr or result.stdout)
    return json.loads(result.stdout)


def replay(binary, out, native):
    start = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    original = json.loads(
        gzip.decompress(
            (
                ROOT / "benchmarks/two-loop-D0937-uncut-scalar-numerator.json.gz"
            ).read_bytes()
        )
    )
    sources, timings = [], {}
    for i, (name, graph_id) in enumerate(zip(NAMES, IDS, strict=True)):
        if native:
            sources.append(tuple(native[2 * i : 2 * i + 2]))
        else:
            paths, elapsed = fit(binary, out, name, graph_id)
            sources.append(paths)
            timings[name] = elapsed
    (ga, ca), (gb, cb) = sources
    measured = perf_counter()
    controls = json_command(
        [sys.executable, "-B", CLUSTER / "verify_light_box_reversal.py", ga, gb, ca, cb]
    )
    (out / "native-checks.json").write_text(json.dumps(controls, indent=2) + "\n")
    timings["check_spin_colour_and_Cartesian_inputs"] = perf_counter() - measured
    for i, ((g, c), name, graph_id) in enumerate(zip(sources, NAMES, IDS, strict=True)):
        measured = perf_counter()
        spec = {**original["input_chart"], "native_id": graph_id}
        if i:
            spec["isp_forms"] = [
                [(-x if j in (2, 7, 8, 9, 10) else x) for j, x in enumerate(row)]
                for row in spec["isp_forms"]
            ]
        chart = out / (name + "-chart.json")
        chart.write_text(json.dumps(spec) + "\n")
        with (out / (name + "-scalar.json")).open("w") as stream:
            subprocess.run(
                [binary, "two-loop-scalar-requests", g, c, chart],
                env={**os.environ, "PP_TTH_POINT_INDEX": "0"},
                stdout=stream,
                cwd=ROOT,
                check=True,
            )
        doc = json.loads((out / (name + "-scalar.json")).read_bytes())
        if (doc["native_id"], doc["helicity_index"], doc["ordered_colour_index"]) != (
            graph_id,
            11,
            2,
        ):
            raise ValueError("unexpected graph or projection")
        if i == 0 and (
            doc["rows"] != original["rows"]
            or doc["exact_kinematic_chart"] != original["exact_kinematic_chart"]
        ):
            raise ValueError(
                "native D0937 run disagrees with the archived scalar numerator"
            )
        timings[name + "_scalar_conversion_and_readback"] = perf_counter() - measured
    # Keep machine-dependent timings in the receipt. The numerator contains the paired input identities.
    del doc["substitution_seconds"]
    doc["input_chart"] = spec
    doc["source_numerator_sha256"] = hashlib.sha256(cb.read_bytes()).hexdigest()
    native_archive = out / "two-loop-D0939-uncut-scalar-numerator.json.gz"
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    native_archive.write_bytes(gzip.compress(raw, mtime=0))
    timings["signed_projection"] = json_command(
        [
            sys.executable,
            "-B",
            CLUSTER / "project_light_box_pair.py",
            native_archive,
            out / "signed.json",
        ]
    )
    return {
        "from_existing_Cartesian_inputs": bool(native),
        "D0939_scalar_logical_sha256": hashlib.sha256(raw).hexdigest(),
        "phases_seconds": timings,
        "wall_seconds_including_io": perf_counter() - start,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory", type=Path)
    p.add_argument(
        "--binary", type=Path, default=ROOT / "target/release/examples/contract_graph"
    )
    p.add_argument(
        "--native-inputs",
        nargs=4,
        type=Path,
        metavar=("D0937_GRAPH", "D0937_CARTESIAN", "D0939_GRAPH", "D0939_CARTESIAN"),
    )
    args = p.parse_args()
    native = [p.resolve() for p in args.native_inputs] if args.native_inputs else None
    print(
        json.dumps(
            replay(args.binary.resolve(), args.new_directory.resolve(), native),
            indent=2,
        )
    )
