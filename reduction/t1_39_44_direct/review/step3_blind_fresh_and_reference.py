"""Step 3: Blind freeze of T1[39..44] (weights 0..5) at the `fresh` chart + 45-digit
independent 1D analytic polylog reference for T1[41..44] across all charts.

BLIND PROTOCOL: Reads ONLY `events.json` (pure kinematics) for `fresh`.
NEVER opens `bank-fresh.json.gz` or `compiled-values.json.gz`.
Uses at most 4 workers with single-threaded BLAS.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import mpmath as mp

REPO = Path("/shared/vhirschi/t3code/msgboard/pp_tth")
W = REPO / "checks/native-campaign/post-maintenance-20261209T0909Z"
OUT_DIR = W / "t1-39-44-direct-review"
sys.path.insert(0, str(OUT_DIR))

import step2_verify_1d_polylog as solv  # noqa: E402

KEYS = ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")


def _fmt_mpc(z, dps=38):
    with mp.workdps(dps + 5):
        return [mp.nstr(z.real, dps), mp.nstr(z.imag, dps)]


def _worker_1d(args):
    pt_name, row, v_str, log_mu2_str, h_main, h_ref, dps = args
    v = {k: Q(x) for k, x in v_str.items()}
    t0 = time.perf_counter()
    with mp.workdps(dps):
        lm = mp.log(mp.mpf(log_mu2_str.split("/")[0]) / mp.mpf(log_mu2_str.split("/")[1])) if "/" in log_mu2_str else mp.log(mp.mpf(log_mu2_str))
    c_main = solv.eval_1d_41_44(row, v, h_inv=h_main, dps=dps, n_weights=6, log_mu2=lm)
    t1 = time.perf_counter()
    c_ref = solv.eval_1d_41_44(row, v, h_inv=h_ref, dps=dps, n_weights=6, log_mu2=lm)
    t2 = time.perf_counter()
    with mp.workdps(dps):
        errs = [float(abs(c_ref[k] - c_main[k])) for k in range(6)]
    return {
        "point": pt_name,
        "row": row,
        "method": f"1D_analytic_polylog_split_exact_series_dps{dps}_h{h_ref}",
        "coefficients_str": [_fmt_mpc(z, 38) for z in c_ref],
        "h_refinement_diff": errs,
        "modelled_error": [max(10.0 * e, 1e-38) for e in errs],
        "seconds": {"h_main": t1 - t0, "h_ref": t2 - t1, "total": t2 - t0},
    }


def _worker_39_40(args):
    pt_name, row, v_str, log_mu2_str = args
    v = {k: Q(x) for k, x in v_str.items()}
    lm = 0.0
    if log_mu2_str != "1":
        q_scale = Q(log_mu2_str)
        lm = float(mp.log(mp.mpf(q_scale.numerator) / mp.mpf(q_scale.denominator)))
    # Use tmax=3.4 for clongdouble to balance truncation (<1e-20) and endpoint log^k roundoff (<1e-13)
    orig_ts = solv._ts_nodes_ld
    solv._ts_nodes_ld = lambda level, tmax=3.4: orig_ts(level, tmax=tmax)
    try:
        t0 = time.perf_counter()
        c_l5 = solv.eval_39_40_exact_series_ld(row, v, level=5, theta=0.75, n_weights=6, log_mu2=lm)
        t1 = time.perf_counter()
        c_th = solv.eval_39_40_exact_series_ld(row, v, level=5, theta=0.60, n_weights=6, log_mu2=lm)
        t2 = time.perf_counter()
        c_l6 = solv.eval_39_40_exact_series_ld(row, v, level=6, theta=0.75, n_weights=6, log_mu2=lm)
        t3 = time.perf_counter()
    finally:
        solv._ts_nodes_ld = orig_ts
    with mp.workdps(35):
        d_lvl = [float(abs(c_l6[k] - c_l5[k])) for k in range(6)]
        d_th = [float(abs(c_l5[k] - c_th[k])) for k in range(6)]
    return {
        "point": pt_name,
        "row": row,
        "method": "2D_nonprojective_exact_series_clongdouble_L6_th0.75",
        "coefficients_str": [_fmt_mpc(z, 22) for z in c_l6],
        "level5_vs_level6": d_lvl,
        "theta0.75_vs_0.60": d_th,
        "modelled_error": [max(10.0 * (a + b), 1e-18) for a, b in zip(d_lvl, d_th)],
        "seconds": {"L5_th0.75": t1 - t0, "L5_th0.60": t2 - t1, "L6_th0.75": t3 - t2, "total": t3 - t0},
    }


def main():
    t_wall0 = time.perf_counter()

    # ------------------------------------------------------------------
    # PART A: STRICTLY BLIND `fresh` FREEZE (reads ONLY events.json!)
    # ------------------------------------------------------------------
    events_path = REPO / "benchmarks/oracle/native_planar/events.json"
    events_sha = hashlib.sha256(events_path.read_bytes()).hexdigest()
    events = json.loads(events_path.read_text())
    fresh_v = dict(zip(KEYS, events["fresh"]["chart"]))

    fresh_1d_jobs = [("fresh", row, fresh_v, "1", 16, 20, 45) for row in (41, 42, 43, 44)]
    fresh_2d_jobs = [("fresh", row, fresh_v, "1") for row in (39, 40)]

    t_b0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as ex:
        fut_1d = [ex.submit(_worker_1d, j) for j in fresh_1d_jobs]
        fut_2d = [ex.submit(_worker_39_40, j) for j in fresh_2d_jobs]
        res_fresh_1d = [f.result() for f in fut_1d]
        res_fresh_2d = [f.result() for f in fut_2d]
    t_blind = time.perf_counter() - t_b0

    fresh_results = {str(r["row"]): r for r in (res_fresh_2d + res_fresh_1d)}
    freeze_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    blind_doc = {
        "schema": "ttH-t1-39-44-blind-fresh-freeze-v1",
        "frozen_utc": freeze_utc,
        "blind_attestation": "Computed solely from fresh chart kinematics in events.json; bank-fresh.json.gz and compiled-values.json.gz were NOT opened before this file was written and hashed.",
        "events_json_sha256": events_sha,
        "fresh_chart": fresh_v,
        "fresh_native_chart": events["fresh"]["native"],
        "weights_computed": [0, 1, 2, 3, 4, 5],
        "workers": 4,
        "wall_seconds": t_blind,
        "rows": fresh_results,
    }
    blind_bytes = (json.dumps(blind_doc, indent=2, sort_keys=True) + "\n").encode()
    blind_path = OUT_DIR / "blind_fresh_freeze.json"
    blind_path.write_bytes(blind_bytes)
    blind_sha = hashlib.sha256(blind_bytes).hexdigest()
    print(f"FROZE BLIND FRESH: {blind_path} sha256={blind_sha} utc={freeze_utc} wall={t_blind:.2f}s")
    for row in range(39, 45):
        r = fresh_results[str(row)]
        print(f"  fresh row {row}: w0={r['coefficients_str'][0][0][:14]}  max_err(w0..4)={max(r['modelled_error'][:5]):.2e}  t={r['seconds']['total']:.2f}s")

    # ------------------------------------------------------------------
    # PART B: 45-digit 1D analytic polylog reference for 41..44 across ALL charts
    # ------------------------------------------------------------------
    pins = json.loads((REPO / "reduction/t1_box_direct/published_pins.json").read_text())
    charts = {}
    for pt_name, rel_bank in [
        ("500_GeV", "benchmarks/two-loop-D0937-planar-daughters.json"),
        ("fixed_mass_paper1", "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"),
    ]:
        b = json.loads((REPO / rel_bank).read_text())
        charts[pt_name] = (dict(zip(KEYS, b["top_crossed_paper_chart"])), "1")
    for spt in ("s1", "s2", "s3", "s4"):
        raw_v = {k: Q(x) for k, x in pins["points"][spt].items()}
        m = raw_v["mTsq"]
        scaled = {k: str(x / m if k != "mTsq" else Q(1)) for k, x in raw_v.items()}
        charts[spt] = (scaled, str(m))

    ref_jobs = []
    for pt_name, (v_str, m_str) in charts.items():
        for row in (41, 42, 43, 44):
            ref_jobs.append((pt_name, row, v_str, m_str, 16, 20, 45))

    t_r0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as ex:
        ref_res = list(ex.map(_worker_1d, ref_jobs))
    t_ref = time.perf_counter() - t_r0

    ref_doc = {
        "schema": "ttH-t1-41-44-1d-analytic-reference-v1",
        "written_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "workers": 4,
        "wall_seconds": t_ref,
        "total_wall_seconds": time.perf_counter() - t_wall0,
        "results": ref_res,
    }
    ref_path = OUT_DIR / "independent_reference_41_44_all_charts.json"
    ref_path.write_text(json.dumps(ref_doc, indent=2, sort_keys=True) + "\n")
    print(f"WROTE 1D POLYLOG REFERENCE (24 jobs): {ref_path} wall={t_ref:.2f}s")
    for r in ref_res:
        print(f"  {r['point']:18s} row {r['row']}: max_h16_h20(w0..4)={max(r['h_refinement_diff'][:5]):.2e}  t={r['seconds']['total']:.2f}s")


if __name__ == "__main__":
    main()
