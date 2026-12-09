"""Portable replay of the independent review's blind fresh values (reuses the reviewer's solver).

review/step2_verify_1d_polylog.py is the reviewer's solver, shipped byte-identical (its
module-level campaign paths are used only under __main__ and are never touched here).
This driver re-evaluates, from the exact fresh chart of e951f88 events.json only:
  * rows 41-44 by the zero-rotation 1D analytic polylog split (45 digits, h = 1/20), and
  * optionally (--with-39-40, ~150 s CPU) rows 39/40 by the 2D exact-eps-series clongdouble
    method (level 6, theta = 0.75, tmax = 3.4 as in the reviewer's step 3),
and requires agreement with review/blind_fresh_freeze.json (frozen by the reviewer at
2026-12-09T11:48:08Z, SHA-256 d128e9eb...) within its recorded modelled error (41-44: 1e-35
absolute at the printed 38 digits; 39/40: the fixture's modelled error).

  uv run --no-project --offline --with numpy --with mpmath python -B review_replay.py [--with-39-40]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIX = HERE / "review/blind_fresh_freeze.json"
FIX_SHA = "d128e9eb29fa4696f3a075d206922f8ee6c697392301bb75952a587666c64f14"
KEYS = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--with-39-40", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, str(HERE / "review"))
    import mpmath as mp

    import step2_verify_1d_polylog as solv

    raw = FIX.read_bytes()
    if hashlib.sha256(raw).hexdigest() != FIX_SHA:
        raise SystemExit("blind fixture changed")
    fix = json.loads(raw)
    ev = json.loads((ROOT / "benchmarks/oracle/native_planar/events.json").read_bytes())["fresh"]
    if dict(zip(KEYS, ev["chart"])) != fix["fresh_chart"]:
        raise SystemExit("fixture chart differs from events.json")
    v = {k: Q(x) for k, x in zip(KEYS, ev["chart"])}
    fails = []
    for row in (41, 42, 43, 44):
        t0 = time.perf_counter()
        c = solv.eval_1d_41_44(row, v, h_inv=20, dps=45, n_weights=6, log_mu2=mp.mpf(0))
        dt = time.perf_counter() - t0
        with mp.workdps(45):
            ref = [mp.mpc(mp.mpf(x), mp.mpf(y)) for x, y in fix["rows"][str(row)]["coefficients_str"]]
            d = max(float(abs(c[k] - ref[k])) for k in range(6))
        print(f"row {row}: 1D polylog vs blind fixture max |diff| (weights 0-5) {d:.2e}  ({dt:.1f} s)")
        if d > 1e-35:
            fails.append(row)
    if a.with_39_40:
        orig = solv._ts_nodes_ld
        solv._ts_nodes_ld = lambda level, tmax=3.4: orig(level, tmax=tmax)
        for row in (39, 40):
            t0 = time.perf_counter()
            c = solv.eval_39_40_exact_series_ld(row, v, level=6, theta=0.75, n_weights=6, log_mu2=0.0)
            dt = time.perf_counter() - t0
            r = fix["rows"][str(row)]
            d = [abs(complex(c[k]) - complex(float(x), float(y))) for k, (x, y) in enumerate(r["coefficients_str"])]
            ok = all(dk <= max(1e-15, 1e-3 * e) for dk, e in zip(d[:5], r["modelled_error"][:5]))
            print(f"row {row}: 2D exact series vs blind fixture max |diff| (weights 0-4) {max(d[:5]):.2e}  ({dt:.1f} s)")
            if not ok:
                fails.append(row)
    if fails:
        raise SystemExit(f"review replay differs for rows {fails}")
    print("review replay passed")


if __name__ == "__main__":
    main()
