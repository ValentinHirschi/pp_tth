#!/usr/bin/env python3
"""Replay the four producer routes (NumPy) into a separate directory and compare with the archive.

Routes: step 2 integer-D (D = 4..9) Clifford engine for the 20 non-box graphs; step 3 the six
boxes by analytic-xi Feynman-parameter integration; step 4 independent integration of the
archived native pre-IBP numerator polynomials; step 5 the four-dimensional Weyl route to
Delta C1, N = 200 box refinement, assembly and discriminators.  Every non-timing field must
equal the archived output exactly.  Each step runs as one process with one BLAS/OpenMP thread.
"""

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = (
    ("step2_clifford_20graphs.py", "step2_nonbox_20graphs.json"),
    ("step3_box_6graphs.py", "step3_box_6graphs.json"),
    ("step4_native_preibp_crosscheck.py", "step4_native_preibp_crosscheck.json"),
    ("step5_assemble_and_verify.py", "step5_full_cdr_eps1_report.json"),
)


def strip_times(obj):
    if isinstance(obj, dict):
        return {k: strip_times(v) for k, v in obj.items() if "seconds" not in k}
    if isinstance(obj, list):
        return [strip_times(v) for v in obj]
    return obj


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    out = args.out.resolve()
    if out == (HERE / "fixtures" / "producer").resolve():
        print("Use an output directory separate from the archived producer fixtures.", file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONPATH=str(HERE / "routes"), GG_CDR_CROSS_WORKDIR=str(out),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    timings = {}
    ok = True
    for script, product in STEPS:
        r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
        t0 = time.perf_counter()
        with (out / (script[:-3] + ".log")).open("w") as log:
            proc = subprocess.run([sys.executable, "-B", str(HERE / "routes" / script)], env=env, stdout=log, stderr=subprocess.STDOUT)
        wall = time.perf_counter() - t0
        r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        same = proc.returncode == 0 and strip_times(json.loads((out / product).read_text())) == strip_times(
            json.loads((HERE / "fixtures" / "producer" / product).read_text()))
        ok &= same
        timings[script] = {"wall_seconds": round(wall, 3), "user_seconds": round(r1.ru_utime - r0.ru_utime, 3),
                           "sys_seconds": round(r1.ru_stime - r0.ru_stime, 3), "max_rss_kib_any_child_so_far": r1.ru_maxrss,
                           "non_timing_fields_identical": same}
        print(f"{script}: {'identical' if same else 'DIFFERS'} ({wall:.1f} s wall)")
    (out / "route-timings.json").write_text(json.dumps(timings, indent=1, sort_keys=True) + "\n")
    print("routes", "PASS" if ok else "FAIL")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
