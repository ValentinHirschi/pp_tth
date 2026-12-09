"""Campaign driver: direct T1 rows 39-44 and native sector-87/213/151 boxes.

  direct   compute everything from definitions (no T1 numbers are read; the
           repo bank files are opened only for their kinematic charts) and
           write receipts/direct.json; print its SHA-256.
  compare  only afterwards: compare the frozen direct receipt with the s4 and
           s0 transports of the two repo banks and with the published
           30-digit benchmarks s1..s4; write receipts/compare.json.

Run with:  uv run --offline --with numpy --with mpmath python -B campaign.py direct
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import sys
import time
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

import box_direct as bd  # noqa: E402
import kinematics as K  # noqa: E402

ROWS = (39, 40, 41, 42, 43, 44)
MAIN = dict(radius=0.15, npts=48, level=5, theta=0.7)
VARIANTS = {
    "quadrature_level6": dict(level=6),
    "circle_r0.09_n40": dict(radius=0.09, npts=40),
    "theta_0.35": dict(theta=0.35),
    "theta_1.15": dict(theta=1.15),
    "clongdouble": dict(cdtype="clongdouble"),
}
SCOPES = {  # variant -> error scope it measures
    "quadrature_level6": "quadrature_truncation",
    "circle_r0.09_n40": "cauchy_truncation",
    "theta_0.35": "contour",
    "theta_1.15": "contour",
    "clongdouble": "roundoff",
}


def points():
    out = {}
    for p in K.BANKS:
        paper, native = K.bank_chart(p)
        out[p] = dict(paper=paper, native=native, log_mu2=0.0, scale=Q(1))
    for name, v in K.published_points().items():
        m = v["mTsq"]
        scaled = {k: (x / m if k != "mTsq" else Q(1)) for k, x in v.items()}
        out[name] = dict(paper=scaled, native=None, log_mu2=math.log(m), scale=m)
    return out


def fl(v):
    """Exact Fractions: zero coefficients (light-like legs) stay exactly zero."""
    return dict(v)


def admissible(row, v):
    try:
        bd.setup(row, v, MAIN["theta"])
        return None
    except ValueError as exc:
        return str(exc)


def _cd(name):
    return np.clongdouble if name == "clongdouble" else np.complex128


def _rd(name):
    return np.longdouble if name == "clongdouble" else np.float64


def job_row(args):
    point, row, v, log_mu2, opts = args
    o = dict(MAIN, **opts.get("over", {}))
    t0 = time.perf_counter()
    st = bd.setup(row, v, o["theta"])
    t1 = time.perf_counter()
    lip = bd.lip_check(st) if opts.get("lip") else None
    t2 = time.perf_counter()
    cd = o.get("cdtype", "complex128")
    r = bd.evaluate_row(row, v, radius=o["radius"], npts=o["npts"], level=o["level"], theta=o["theta"], cdtype=_cd(cd), rdtype=_rd(cd), setup_doc=st, log_mu2=log_mu2)
    t3 = time.perf_counter()
    return dict(
        point=point,
        row=row,
        tag=opts["tag"],
        coefficients=[[c.real, c.imag] for c in r["coefficients"]],
        lines=[str(x) for x in st["lines"]],
        thetas=st["thetas"],
        sectors=len(st["sectors"]),
        lip=lip,
        seconds=dict(setup=t1 - t0, lip_check=t2 - t1, quadrature=t3 - t2),
        options={k: o[k] for k in ("radius", "npts", "level", "theta")} | {"cdtype": cd},
    )


def job_native(args):
    point, sector, f, chart, opts = args
    o = dict(MAIN, **opts.get("over", {}))
    t0 = time.perf_counter()
    mass, dist, box = K.native_box(chart, sector)
    st = bd.setup_box(mass, dist, box, f, o["theta"])
    t1 = time.perf_counter()
    eps = bd.circle(o["radius"], o["npts"])
    integ = bd.integral_on_circle(st, eps, o["level"])
    lau = bd.taylor(integ, eps, n=6, shift=-4)  # eps^-4 .. eps^1
    t2 = time.perf_counter()
    return dict(
        point=point,
        sector=sector,
        f=f,
        tag=opts["tag"],
        laurent_orders=list(range(-4, 2)),
        laurent=[[c.real, c.imag] for c in lau],
        lines=[str(x) for x in st["lines"]],
        seconds=dict(setup=t1 - t0, quadrature=t2 - t1),
        options={k: o[k] for k in ("radius", "npts", "level", "theta")},
    )


def perturbed(v, key, rel):
    w = dict(v)
    w[key] = w[key] * (1 + Q(rel))
    return w


def direct(args):
    t_start = time.perf_counter()
    pts = points()
    t_pts = time.perf_counter() - t_start
    jobs = []
    skipped = []
    for p, d in pts.items():
        v = fl(d["paper"])
        for row in ROWS:
            why = admissible(row, v)
            if why:
                (a, b), _, _ = bd.ROWS[row]
                skipped.append(dict(point=p, row=row, reason=why, qsq_over_mTsq=str(d["paper"]["qsq"]), note="q^2 > 4 mT^2: the Higgs-channel threshold lies in R; needs a genuine contour deformation not built here"))
                continue
            jobs.append((p, row, v, d["log_mu2"], dict(tag="main", lip=True)))
            for tag, over in VARIANTS.items():
                jobs.append((p, row, v, d["log_mu2"], dict(tag=tag, over=over)))
    # Direct-side negative controls at the two repo points
    controls = []
    for p in K.BANKS:
        v = fl(pts[p]["paper"])
        for row in ROWS:
            controls.append((p, row, v, 0.0, dict(tag="control_other_lip_theta_-0.7", over=dict(theta=-0.7))))
        for row, key in ((40, "v12"), (42, "v23"), (44, "v12"), (39, "v15"), (41, "v15")):
            controls.append((p, row, perturbed(v, key, "1e-6"), 0.0, dict(tag=f"control_{key}_times_1+1e-6")))
        for row in (40, 42):
            controls.append((p, row, perturbed(v, "mTsq", "1e-6"), 0.0, dict(tag="control_mTsq_times_1+1e-6")))
    native = []
    for p in K.BANKS:
        chart = pts[p]["native"]
        for sector in (87, 213, 151):
            for f in (0, 1):
                native.append((p, sector, f, chart, dict(tag="main")))
                native.append((p, sector, f, chart, dict(tag="quadrature_level6", over=dict(level=6))))
    t0 = time.perf_counter()
    with get_context("fork").Pool(args.workers) as pool:
        rows = pool.map(job_row, jobs, chunksize=1)
        ctrl = pool.map(job_row, controls, chunksize=1)
        nat = pool.map(job_native, native, chunksize=1)
    wall = time.perf_counter() - t0
    doc = dict(
        schema="ttH-t1-box-direct-v1",
        description="Direct parameter-space evaluation of T1 rows 39-44 (no T1 values read) and of the native sector-87/213/151 box words.",
        conventions="T1 eq. (3.1)-(3.2) of arXiv:2312.08131v2: Minkowski rho_i=q^2-m^2 with +i0, d^dl/(i pi^(d/2)) per loop, d=4-2eps, no exp(eps gamma_E); canonical rows = published insertion x integral; published points carry (mTsq)^(-2eps) relative to the mTsq=1 evaluation; roots principal (ROOT_SIGN=+1).",
        main_options=MAIN,
        variants=VARIANTS,
        scopes=SCOPES,
        points={p: dict(paper={k: str(x) for k, x in d["paper"].items()}, native=[str(x) for x in d["native"]] if d["native"] else None, log_mu2=d["log_mu2"], scale=str(d["scale"])) for p, d in pts.items()},
        rows=rows,
        skipped=skipped,
        controls=ctrl,
        native=nat,
        timing=dict(points_setup=t_pts, pool_wall=wall, workers=args.workers, total=time.perf_counter() - t_start),
        environment=dict(python=platform.python_version(), numpy=np.__version__, mpmath=mp.__version__, machine=platform.machine(), longdouble_eps=float(np.finfo(np.longdouble).eps)),
    )
    raw = json.dumps(doc, indent=1, sort_keys=True).encode() + b"\n"
    args.out.write_bytes(raw)
    print("direct receipt", args.out, "sha256", hashlib.sha256(raw).hexdigest(), f"wall {wall:.1f}s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("direct")
    d.add_argument("--out", type=Path, default=HERE / "receipts/direct.json")
    d.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    args = ap.parse_args()
    if args.cmd == "direct":
        direct(args)


if __name__ == "__main__":
    main()
