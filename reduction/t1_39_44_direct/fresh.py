"""Direct evaluation of T1 rows 39-44 at the fresh 500.774 GeV chart (new, post-inheritance).

Uses the unchanged engine (box_direct.py) and job functions (campaign.py) of the
inherited campaign, with the same MAIN options and the same five error-scope
variants.  The chart is the exact rational `fresh` entry of
benchmarks/oracle/native_planar/events.json (commit e951f88): paper chart
(v12, v23, v34, v45, v15, mt^2, q^2) and native chart (h, s, t13, t14, t23, t24)
with h = (1250/1733)^2 exactly (not the binary64 h of the archived event).
routing.py checks that both charts describe the same boxes.

This script opens no T1 value: not the e951f88 bank, not the compiled values.
It writes receipts/fresh_direct.json; `freeze` appends its SHA-256 and UTC to
receipts/FROZEN_FRESH.sha256 before cross_check.py reads any reference.

  uv run --no-project --offline --with numpy --with mpmath python -B fresh.py run --workers 4
  python -B fresh.py freeze
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EVENTS = ROOT / "benchmarks/oracle/native_planar/events.json"
OUT = HERE / "receipts/fresh_direct.json"
FROZEN = HERE / "receipts/FROZEN_FRESH.sha256"
POINT = "fresh_500.774_GeV"


def chart():
    ev = json.loads(EVENTS.read_bytes())["fresh"]
    keys = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")
    return dict(zip(keys, map(Q, ev["chart"]))), [Q(x) for x in ev["native"]], ev["sqrt_s_GeV"]


def run(args):
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(k, "1")
    sys.path.insert(0, str(HERE))
    import mpmath as mp
    import numpy as np

    import campaign as C

    t0 = time.perf_counter()
    v, native, roots_s = chart()
    jobs, skipped = [], []
    for row in C.ROWS:
        why = C.admissible(row, v)
        if why:
            skipped.append(dict(point=POINT, row=row, reason=why))
            continue
        jobs.append((POINT, row, v, 0.0, dict(tag="main", lip=True)))
        for tag, over in C.VARIANTS.items():
            jobs.append((POINT, row, v, 0.0, dict(tag=tag, over=over)))
    controls = [(POINT, row, v, 0.0, dict(tag="control_other_lip_theta_-0.7", over=dict(theta=-0.7))) for row in C.ROWS]
    nat = []
    for sector in (87, 213, 151):
        for f in (0, 1):
            nat.append((POINT, sector, f, native, dict(tag="main")))
            nat.append((POINT, sector, f, native, dict(tag="quadrature_level6", over=dict(level=6))))
    t_setup = time.perf_counter() - t0
    t1 = time.perf_counter()
    with get_context("fork").Pool(args.workers) as pool:
        rows = pool.map(C.job_row, jobs, chunksize=1)
        ctrl = pool.map(C.job_row, controls, chunksize=1)
        natr = pool.map(C.job_native, nat, chunksize=1)
    wall = time.perf_counter() - t1
    cpu = os.times()
    doc = dict(
        schema="ttH-t1-box-direct-v1",
        description="Direct parameter-space evaluation of T1 rows 39-44 and native sector-87/213/151 words at the fresh 500.774 GeV chart (no T1 values read).",
        conventions="as receipts/direct.json: T1 eq. (3.1)-(3.2) of arXiv:2312.08131v2, Minkowski +i0, d^dl/(i pi^(d/2)) per loop, d=4-2eps, no exp(eps gamma_E), mt^2=mu^2=1, principal roots",
        chart_source=dict(path=str(EVENTS.relative_to(ROOT)), sha256=hashlib.sha256(EVENTS.read_bytes()).hexdigest(), key="fresh", sqrt_s_GeV=roots_s, commit="e951f88"),
        main_options=C.MAIN,
        variants=C.VARIANTS,
        scopes=C.SCOPES,
        points={POINT: dict(paper={k: str(x) for k, x in v.items()}, native=[str(x) for x in native], log_mu2=0.0, scale="1")},
        rows=rows,
        skipped=skipped,
        controls=ctrl,
        native=natr,
        timing=dict(points_setup=t_setup, pool_wall=wall, workers=args.workers, children_user_cpu=cpu.children_user, children_system_cpu=cpu.children_system),
        environment=dict(python=platform.python_version(), numpy=np.__version__, mpmath=mp.__version__, machine=platform.machine(), longdouble_eps=float(np.finfo(np.longdouble).eps)),
    )
    raw = json.dumps(doc, indent=1, sort_keys=True).encode() + b"\n"
    args.out.write_bytes(raw)
    print("fresh direct receipt", args.out, "sha256", hashlib.sha256(raw).hexdigest(), f"wall {wall:.1f}s, children user {cpu.children_user:.1f}s")


def freeze(args):
    d = hashlib.sha256(OUT.read_bytes()).hexdigest()
    if FROZEN.exists():
        print(FROZEN.read_text(), end="")
        raise SystemExit("already frozen")
    FROZEN.write_text(f"{d}  receipts/fresh_direct.json  frozen {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')} before any fresh T1 reference was read\n")
    print(FROZEN.read_text(), end="")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--workers", type=int, default=4)
    r.add_argument("--out", type=Path, default=OUT)
    sub.add_parser("freeze")
    a = ap.parse_args()
    (run if a.cmd == "run" else freeze)(a)


if __name__ == "__main__":
    main()
