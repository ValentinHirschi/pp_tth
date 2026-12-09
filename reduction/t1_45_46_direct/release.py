"""Replay of the direct T1[45,46] control from repository inputs only.

Needs Python 3.11+ with mpmath and numpy (on the release host:
`uv run --offline --no-project --with numpy --with mpmath`).  From the repository root:

    python3 -B reduction/t1_45_46_direct/release.py [--work DIR] [--refreeze]

Stages (stdout is one JSON report; exit status 0 only if every stage passes):
  1. pins       SHA-256 of every repository input listed in provenance.json.
  2. map        derive_map.py re-derives the native-214 -> T1 sector-94 map and must
                reproduce receipts/derived_map.json byte for byte (the file the freeze records).
  3. freeze     receipts/FROZEN.sha256, the map digest inside the freeze, and the chronology
                (freeze written before the original comparison, no T1 value read before it).
  4. compare    compare_and_propagate.py re-runs every post-freeze comparison, negative control
                and fixed-coefficient two-row Born effect; all numbers must equal the receipt.
  5. results    summarize.py must reproduce results.json byte for byte.
  6. claims     every comparison within the combined modelled uncertainty, every control detected
                by > 1e8, and every two-row Born difference within its propagated uncertainty.
  7. refreeze   (optional, ~5 min on 8 workers) direct_eval.py recomputes all three methods at all
                three charts; Method A must agree with the freeze within its modelled uncertainty.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60

PKG = Path(__file__).resolve().parent
ROOT = PKG.parents[1]
REC = PKG / "receipts"
VOLATILE = ("compared_utc", "timings_s")


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(args, env_extra=None):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.update(env_extra or {})
    t0 = time.perf_counter()
    p = subprocess.run([sys.executable, "-B", *args], cwd=PKG, env=env, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"{args[0]} failed:\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}")
    return round(time.perf_counter() - t0, 2), p.stdout


def strip(d: dict) -> dict:
    return {k: v for k, v in d.items() if k not in VOLATILE}


def numbers_equal(a, b, path=""):
    """Exact structural equality, with renamed provenance keys allowed only under comparator_inputs_sha256."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return [f"{path}: keys {sorted(set(a) ^ set(b))}"]
        out = []
        for k in a:
            out += numbers_equal(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += numbers_equal(x, y, f"{path}[{i}]")
        return out
    return [] if a == b else [f"{path}: {a!r} != {b!r}"]


def stage_pins(prov):
    bad = {p: rec["sha256"] for p, rec in prov["inputs_sha256"].items() if sha(ROOT / p) != rec["sha256"]}
    if bad:
        raise AssertionError(f"input pins changed: {sorted(bad)}")
    up = json.loads((PKG / "upstream-paper-lines.json").read_bytes())
    tables = json.loads((ROOT / "reduction/sector247_common_five_line/paper-tables.json").read_bytes())
    assert tables["basis_sha256"] == up["T1_basis_m_sha256"] and tables["roots_sha256"] == up["roots_m_sha256"]
    return {"inputs_checked": len(prov["inputs_sha256"])}


def stage_map(work: Path):
    out = work / "derived_map.json"
    dt, _ = run(["derive_map.py", "--out", str(out)])
    same = out.read_bytes() == (REC / "derived_map.json").read_bytes()
    assert same, "re-derived map differs from receipts/derived_map.json"
    return {"seconds": dt, "byte_identical": same, "sha256": sha(out)}


def stage_freeze(prov):
    line = (REC / "FROZEN.sha256").read_text().splitlines()[0].split()
    assert line[1] == "frozen_reference.json" and sha(REC / "frozen_reference.json") == line[0], "freeze digest"
    frozen = json.loads((REC / "frozen_reference.json").read_bytes())
    orig = prov["original_review"]
    assert frozen["derived_map_sha256"] == sha(REC / "derived_map.json"), "freeze records another map"
    assert frozen["compared_against_any_T1_bank_or_compiled_value"] is False
    assert frozen["frozen_utc"] == orig["frozen_utc"] < orig["compared_utc"], "chronology"
    for name in orig["shipped_unchanged"]:
        assert sha(PKG / name) == orig["original_files_sha256"][Path(name).name], f"{name} is not the review's file"
    return {"frozen_reference_sha256": line[0], "frozen_utc": frozen["frozen_utc"],
            "original_compared_utc": orig["compared_utc"]}


def stage_compare(work: Path):
    dt, log = run(["compare_and_propagate.py"], {"T1_DIRECT_OUT": str(work)})
    new = json.loads((work / "post_freeze_comparison.json").read_bytes())
    ref = json.loads((REC / "post_freeze_comparison.json").read_bytes())
    diffs = numbers_equal(strip(new), strip(ref))
    assert not diffs, diffs[:10]
    return {"seconds": dt, "numerically_identical_to_receipt": True,
            "internal_timings_s": new["timings_s"]}


def stage_results(work: Path):
    out = work / "results.json"
    run(["summarize.py", "--output", str(out)])
    same = out.read_bytes() == (PKG / "results.json").read_bytes()
    assert same, "results.json is not reproduced"
    return {"byte_identical": same}


def stage_claims():
    res = json.loads((PKG / "results.json").read_bytes())
    worst = {ev: c["worst_ratio_to_combined_uncertainty"] for ev, c in res["charts"].items()}
    assert all(w < 1 for w in worst.values()), worst
    for ev, c in res["charts"].items():
        for name, per_row in c["comparisons_post_freeze"].items():
            assert all(r["all_within_uncertainty"] for r in per_row.values()), (ev, name)
    ctl = res["negative_controls_archived_500_GeV"]
    assert len(ctl) == 12 and all(c["detected"] and c["detection_factor_over_frozen_unc"] > 1e8 for c in ctl.values())
    born = res["two_row_fixed_coefficient_born_effects_500_GeV"]
    for feed, per in born.items():
        for fl, b in per.items():
            assert abs(b["direct_A_minus_s4_raw_finite"]) <= b["propagated_modelled_unc_raw_finite"], (feed, fl)
            assert abs(b["direct_A_minus_s4_exp_finite"]) <= b["propagated_modelled_unc_exp_finite"], (feed, fl)
    return {"worst_ratio_by_chart": worst,
            "min_control_factor": min(c["detection_factor_over_frozen_unc"] for c in ctl.values()),
            "max_abs_two_row_born_shift": max(abs(b["direct_A_minus_s4_raw_finite"]) for p in born.values() for b in p.values())}


def stage_refreeze(work: Path, workers: int):
    out = work / "refreeze"
    dt, _ = run(["direct_eval.py"], {"T1_DIRECT_OUT": str(out), "T1_DIRECT_WORKERS": str(workers)})
    new = json.loads((out / "frozen_reference.json").read_bytes())
    old = json.loads((REC / "frozen_reference.json").read_bytes())
    report = {"seconds": dt, "workers": workers, "charts": {}}
    for ev, oc in old["charts"].items():
        nc = new["charts"][ev]
        rep = {}
        for k in ("T1_45", "T1_46"):
            unc = oc["uncertainties"][f"{k}_weights_0_to_5"]["method_A_primary"]["frozen_abs_uncertainty"]
            ua_b = oc["uncertainties"][f"{k}_weights_0_to_5"]["method_B_cauchy"]["frozen_abs_uncertainty"]
            # 38-digit strings: compare at full precision (|dRe| + |dIm| bounds the modulus)
            da =[float(abs(Decimal(a[0]) - Decimal(b[0])) + abs(Decimal(a[1]) - Decimal(b[1]))) for a, b in
                  zip(nc["primary_frozen"][f"{k}_weights_0_to_4"], oc["primary_frozen"][f"{k}_weights_0_to_4"])]
            db = [math.hypot(float(a[0]) - float(b[0]), float(a[1]) - float(b[1])) for a, b in
                  zip(nc["method_B_cauchy_crosscheck"][f"{k}_weights_0_to_4"], oc["method_B_cauchy_crosscheck"][f"{k}_weights_0_to_4"])]
            assert all(d <= u for d, u in zip(da, unc)), (ev, k, da, unc)
            assert all(d <= u for d, u in zip(db, ua_b)), (ev, k, db, ua_b)
            rep[k] = {"method_A_max_abs_vs_freeze": max(da), "method_A_max_ratio_to_unc": max(d / u for d, u in zip(da, unc)),
                      "method_B_max_abs_vs_freeze": max(db)}
        c_old = oc["method_C_unreduced_3D_cheng_wu"]["level_4"]
        c_new = nc["method_C_unreduced_3D_cheng_wu"]["level_4"]
        rep["method_C_level4_rel_3D_vs_2D"] = {w: c_new[w]["rel_diff_3D_vs_2D"] for w in c_new}
        rep["method_C_level4_same_as_freeze"] = all(
            abs(c_new[w]["rel_diff_3D_vs_2D"] - c_old[w]["rel_diff_3D_vs_2D"]) < 1e-12 for w in c_old)
        report["charts"][ev] = rep
    report["total_wall_s"] = new["total_wall_s"]
    report["timings_s"] = new["timings_s"]
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, help="scratch directory (default: a fresh temporary directory)")
    ap.add_argument("--refreeze", action="store_true", help="also recompute the freeze (minutes)")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("T1_DIRECT_WORKERS", "8")))
    a = ap.parse_args()
    prov = json.loads((PKG / "provenance.json").read_bytes())
    work = a.work or Path(tempfile.mkdtemp(prefix="t1-45-46-direct-"))
    work.mkdir(parents=True, exist_ok=True)
    report = {"schema": "ttH-t1-45-46-direct-release-replay-v1", "work": str(work), "stages": {}}
    t0 = time.perf_counter()
    stages = [("pins", lambda: stage_pins(prov)), ("map", lambda: stage_map(work)),
              ("freeze", lambda: stage_freeze(prov)), ("compare", lambda: stage_compare(work)),
              ("results", lambda: stage_results(work)), ("claims", stage_claims)]
    if a.refreeze:
        stages.append(("refreeze", lambda: stage_refreeze(work, a.workers)))
    ok = True
    for name, fn in stages:
        try:
            report["stages"][name] = {"pass": True, **fn()}
        except Exception as e:  # noqa: BLE001 - report every failure, then exit non-zero
            ok = False
            report["stages"][name] = {"pass": False, "error": str(e)[-3000:]}
            break
    report["result"] = "PASS" if ok else "FAIL"
    report["total_seconds"] = round(time.perf_counter() - t0, 2)
    print(json.dumps(report, indent=1, sort_keys=True))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
