"""Time cold and warm specialization of the shipped rank-two blocks at two rational charts."""

import argparse
import json
import os
import subprocess
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

from shared import CHARTS, MASKS, object_path, write_json


def workload(mask, tag, action):
    from evalobj import load

    if tag == "simple":
        h, *x = map(Q, ("-19/37", "43/11", "-29/7", "17/13", "-31/19", "53/23"))
        eps = Q(-23, 97)
    else:
        h, *x = map(Q, CHARTS["500_GeV"])
        eps = Q(5, 37)
    start = time.perf_counter()
    obj = load(object_path(mask))
    load_seconds = time.perf_counter() - start

    def evaluate():
        if action == "at_Q":
            return obj.at_Q(eps, x, h)
        return obj.restrict(x, h)

    times = []
    for index in range(3):
        start = time.perf_counter()
        result = evaluate()
        times.append(time.perf_counter() - start)
        if len(result) != len(obj.entries):
            raise ValueError("incomplete benchmark result")
        if index == 0:
            print("complete", flush=True)
        del result
    return {
        "chart": list(map(str, (h, *x))),
        "epsilon_for_at_Q": str(eps),
        "mask": mask,
        "entries": len(obj.entries),
        "load_s": load_seconds,
        "first_action_s": times[0],
        "warm_action_s": times[1:],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", nargs="?", type=Path)
    ap.add_argument("--child", nargs=3, metavar=("MASK", "CHART", "ACTION"), help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.child:
        mask, tag, action = a.child
        print(json.dumps(workload(int(mask), tag, action)))
        return
    if not a.output:
        ap.error("an output receipt path is required")
    # Each first action uses a fresh interpreter and object. OS file caches are allowed.
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    report = {}
    for m in MASKS:
        for tag in ("simple", "500"):
            for action in ("at_Q", "restrict"):
                start = time.perf_counter()
                with subprocess.Popen(
                    [sys.executable, "-B", __file__, "--child", str(m), tag, action],
                    env=env,
                    text=True,
                    stdout=subprocess.PIPE,
                ) as proc:
                    if proc.stdout.readline().strip() != "complete":
                        raise RuntimeError("point benchmark failed before its first result")
                    cold = time.perf_counter() - start
                    remaining, _ = proc.communicate()
                    if proc.returncode:
                        raise subprocess.CalledProcessError(proc.returncode, proc.args)
                entry = json.loads(remaining)
                entry["cold_process_to_first_result_s"] = cold
                entry["process_all_three_s"] = time.perf_counter() - start
                report[f"{m}_{tag}_{action}"] = entry
                print(f"{m} {tag} {action}: {entry['warm_action_s']}", flush=True)
    write_json(a.output, {"rank": 2, "python": sys.version, "runs": report})


if __name__ == "__main__":
    main()
