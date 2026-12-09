"""Converged contour variants and added controls (post-review, review finding ERR-1).

The independent review (milestones/t1-39-44-direct-review.json, ERR-1) showed that the
inherited theta = 0.35 variant at quadrature level 5 measures tanh-sinh under-convergence
near the pole u* = 1/(1+v45) of rows 41-44, not contour dependence: at level 6 it
collapses by 2e4-2.5e7.  This script re-runs both contour variants (theta = 0.35, 1.15) at
level 6, to be compared with the existing level-6 theta = 0.7 variant, for every evaluated
(chart, row) of receipts/direct.json and receipts/fresh_direct.json.  It also adds the
1e-6 kinematic controls the review found missing (row 43: v34; row 44: mTsq; row 41: v15 at
fresh) at the MAIN options.

This runs AFTER the references were read, so it is not blind.  It changes no main value; it
only changes the error model (revised_check.py).

  uv run --no-project --offline --with numpy --with mpmath python -B rescope.py --workers 4
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "receipts/rescope.json"
VARIANTS = {"theta_0.35_level6": dict(theta=0.35, level=6), "theta_1.15_level6": dict(theta=1.15, level=6)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(k, "1")
    sys.path.insert(0, str(HERE))
    import mpmath as mp
    import numpy as np

    import campaign as C

    jobs, ctrl = [], []
    srcs = {}
    for name in ("direct.json", "fresh_direct.json"):
        raw = (HERE / "receipts" / name).read_bytes()
        srcs[name] = hashlib.sha256(raw).hexdigest()
        d = json.loads(raw)
        for r in d["rows"]:
            if r["tag"] != "main":
                continue
            p = d["points"][r["point"]]
            v = {k: Q(x) for k, x in p["paper"].items()}
            for tag, over in VARIANTS.items():
                jobs.append((r["point"], r["row"], v, p["log_mu2"], dict(tag=tag, over=over)))
            if r["point"] in ("500_GeV", "fixed_mass_paper1", "fresh_500.774_GeV"):
                for row, key in ((43, "v34"), (44, "mTsq"), (41, "v15")):
                    if r["row"] == row and not (row == 41 and r["point"] != "fresh_500.774_GeV"):
                        ctrl.append((r["point"], row, C.perturbed(v, key, "1e-6"), p["log_mu2"], dict(tag=f"control_{key}_times_1+1e-6")))
    t0 = time.perf_counter()
    with get_context("fork").Pool(a.workers) as pool:
        rows = pool.map(C.job_row, jobs, chunksize=1)
        crows = pool.map(C.job_row, ctrl, chunksize=1)
    wall = time.perf_counter() - t0
    cpu = os.times()
    doc = dict(
        schema="ttH-t1-39-44-rescope-v1",
        description=__doc__.split("\n\n")[0],
        source_receipts=srcs,
        variants=VARIANTS,
        rows=rows,
        controls=crows,
        timing=dict(pool_wall=wall, workers=a.workers, children_user_cpu=cpu.children_user, children_system_cpu=cpu.children_system),
        environment=dict(python=platform.python_version(), numpy=np.__version__, mpmath=mp.__version__),
    )
    raw = json.dumps(doc, indent=1, sort_keys=True).encode() + b"\n"
    a.out.write_bytes(raw)
    print("rescope receipt", a.out.name, "sha256", hashlib.sha256(raw).hexdigest(), f"{len(rows)} variant jobs, {len(crows)} controls, wall {wall:.1f}s, user {cpu.children_user:.1f}s")


if __name__ == "__main__":
    main()
